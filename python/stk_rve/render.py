"""Voxel pictures of the RVE. The time series rotates a few degrees per frame."""

from __future__ import annotations

import numpy as np
from PIL import Image, ImageDraw

COLORS = {
    0: (214, 196, 150),
    1: (214, 92, 42),
    2: (168, 64, 28),
    3: (36, 140, 86),
    4: (124, 58, 158),
    5: (42, 86, 176),
    6: (230, 210, 90),
    7: (210, 214, 220),
}


def render_view(phase: np.ndarray, parent: np.ndarray, azimuth_deg: float, elev_deg: float, size: int = 320) -> Image.Image:
    n = phase.shape[0]
    zz, yy, xx = np.mgrid[0:n, 0:n, 0:n]
    coords = np.stack([xx, yy, zz], axis=-1).astype(float) - (n - 1) / 2.0
    rotation = _camera(azimuth_deg, elev_deg)
    cam = coords @ rotation.T
    margin = 28
    scale = (size - 2 * margin) / (n * 1.35)
    px = np.rint(size / 2 + cam[..., 0] * scale).astype(int)
    py = np.rint(size / 2 - cam[..., 1] * scale).astype(int)
    valid = (px >= 0) & (px < size) & (py >= 0) & (py < size)
    colors = _volume_colors(phase, parent).reshape(-1, 3)
    image = np.full((size * size, 3), 28, dtype=np.uint8)
    image[:, 1] = 30
    image[:, 2] = 34
    depth = np.where(valid, cam[..., 2], -1e9).ravel()
    order = np.argsort(depth)
    order = order[depth[order] > -1e8]
    stamp = max(2, int(round(scale)) - 1)
    ys = py.ravel()[order]
    xs = px.ravel()[order]
    cols = colors[order]
    half = stamp // 2
    for dy in range(stamp):
        for dx in range(stamp):
            yy = np.clip(ys + dy - half, 0, size - 1)
            xx = np.clip(xs + dx - half, 0, size - 1)
            image[yy * size + xx] = cols
    return Image.fromarray(image.reshape(size, size, 3))


def render_slice(phase: np.ndarray, parent: np.ndarray, axis: int, size: int = 320) -> Image.Image:
    index = phase.shape[axis] // 2
    slab = np.take(phase, index, axis=axis)
    parents = np.take(parent, index, axis=axis)
    picture = np.zeros(slab.shape + (3,), dtype=np.uint8)
    for value, color in COLORS.items():
        mask = slab == value
        shade = 0.55 + 0.45 * ((parents * 17) % 7) / 6.0
        if value == 4:
            stripes = (np.indices(slab.shape).sum(axis=0) % 3) == 0
            shade = np.where(stripes, shade * 0.75, shade)
        for channel in range(3):
            picture[..., channel][mask] = np.clip(color[channel] * shade[mask], 0, 255)
    image = Image.fromarray(picture).resize((size, size), Image.Resampling.NEAREST)
    return image


def panel(phase, parent, azimuth, title: str) -> Image.Image:
    view = render_view(phase, parent, azimuth, 18.0, 300)
    slices = [render_slice(phase, parent, axis, 300) for axis in range(3)]
    canvas = Image.new("RGB", (1220, 360), (18, 18, 20))
    canvas.paste(view, (10, 40))
    for i, slab in enumerate(slices):
        canvas.paste(slab, (320 + i * 300, 40))
    draw = ImageDraw.Draw(canvas)
    draw.text((12, 8), title, fill=(240, 240, 240))
    draw.text((12, 332), "3D", fill=(180, 180, 180))
    for i, name in enumerate(("x slice", "y slice", "z slice")):
        draw.text((320 + i * 300, 332), name, fill=(180, 180, 180))
    return canvas


def _volume_colors(phase: np.ndarray, parent: np.ndarray) -> np.ndarray:
    picture = np.zeros(phase.shape + (3,), dtype=np.uint8)
    factor = 0.55 + 0.45 * ((parent.astype(np.int32) * 13) % 5) / 4.0
    stripes = (np.indices(phase.shape).sum(axis=0) % 3) == 0
    for value, color in COLORS.items():
        mask = phase == value
        shade = factor.copy()
        if value == 4:
            shade = np.where(stripes, shade * 0.7, shade)
        for channel in range(3):
            picture[..., channel][mask] = np.clip(color[channel] * shade[mask], 0, 255)
    return picture


def _shade(phase: int, parent: int, index: int) -> tuple:
    base = COLORS.get(phase, (200, 200, 200))
    factor = 0.78 + 0.22 * ((parent * 13) % 5) / 4.0
    if phase == 4 and (index % 3) == 0:
        factor *= 0.7
    return tuple(int(max(0, min(255, channel * factor))) for channel in base)


PHASE_LABELS = {
    0: "austenite",
    1: "allotriomorphic ferrite",
    2: "Widmanstatten ferrite",
    3: "bainite",
    4: "pearlite",
    5: "martensite",
    6: "retained austenite",
    7: "proeutectoid cementite",
}


def comparison(items: list, title: str = "Fe-0.40C final microstructures") -> Image.Image:
    """Four final microstructures. Each item is (phase, parent, title)."""
    cell_w, cell_h = 300, 560
    canvas = Image.new("RGB", (cell_w * 2 + 30, cell_h * 2 + 56), (18, 18, 20))
    draw = ImageDraw.Draw(canvas)
    draw.text((12, 8), title, fill=(240, 240, 240))
    for index, (phase, parent, title) in enumerate(items):
        column = index % 2
        row = index // 2
        left = 10 + column * cell_w
        top = 36 + row * cell_h
        view = render_view(phase, parent, 28.0 + 12.0 * index, 18.0, 280)
        slab = render_slice(phase, parent, 2, 250)
        canvas.paste(view, (left, top + 18))
        canvas.paste(slab, (left + 16, top + 304))
        draw.text((left, top), title, fill=(240, 240, 240))
        draw.text((left, top + 300), "3D", fill=(170, 170, 170))
        draw.text((left, top + 536), "mid-plane slice", fill=(170, 170, 170))
    return canvas


def stacked_bars(fractions: list, names: list, title: str = "Fe-0.40C phase fractions versus cooling path") -> Image.Image:
    """Phase-fraction stacked bars. fractions is a list of id -> fraction maps."""
    width, height = 980, 560
    canvas = Image.new("RGB", (width, height), (18, 18, 20))
    draw = ImageDraw.Draw(canvas)
    draw.text((16, 12), title, fill=(240, 240, 240))
    left, right, top, bottom = 70, 620, 48, 470
    plot_h = bottom - top
    draw.line((left, top, left, bottom), fill=(200, 200, 200))
    draw.line((left, bottom, right, bottom), fill=(200, 200, 200))
    for tick in range(0, 11, 2):
        y = bottom - int(round(plot_h * tick / 10.0))
        draw.line((left - 6, y, left, y), fill=(200, 200, 200))
        draw.text((16, y - 6), f"{tick / 10:.1f}", fill=(190, 190, 190))
    present = []
    for phase_id in range(8):
        if any(item.get(phase_id, 0.0) > 0.004 for item in fractions):
            present.append(phase_id)
    slot = (right - left) / max(len(names), 1)
    bar_w = min(70, int(slot * 0.45))
    for index, (name, item) in enumerate(zip(names, fractions)):
        x0 = int(left + slot * index + (slot - bar_w) / 2)
        y_cursor = bottom
        for phase_id in present:
            fraction = float(item.get(phase_id, 0.0))
            bar_h = int(round(plot_h * fraction))
            if bar_h <= 0:
                continue
            y1 = y_cursor - bar_h
            draw.rectangle((x0, y1, x0 + bar_w, y_cursor), fill=COLORS[phase_id])
            y_cursor = y1
        label = name.replace("_", " ")
        draw.text((x0 - 8, bottom + 12), label, fill=(220, 220, 220))
    legend_x = 660
    legend_y = 70
    for phase_id in present:
        draw.rectangle((legend_x, legend_y, legend_x + 18, legend_y + 18), fill=COLORS[phase_id])
        draw.text((legend_x + 26, legend_y + 2), PHASE_LABELS[phase_id], fill=(230, 230, 230))
        legend_y += 28
    return canvas


def _camera(azimuth_deg: float, elev_deg: float) -> np.ndarray:
    azimuth = np.deg2rad(azimuth_deg)
    elev = np.deg2rad(elev_deg)
    ca, sa = np.cos(azimuth), np.sin(azimuth)
    ce, se = np.cos(elev), np.sin(elev)
    yaw = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    pitch = np.array([[1, 0, 0], [0, ce, -se], [0, se, ce]])
    return pitch @ yaw

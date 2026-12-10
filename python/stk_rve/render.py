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


def _camera(azimuth_deg: float, elev_deg: float) -> np.ndarray:
    azimuth = np.deg2rad(azimuth_deg)
    elev = np.deg2rad(elev_deg)
    ca, sa = np.cos(azimuth), np.sin(azimuth)
    ce, se = np.cos(elev), np.sin(elev)
    yaw = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    pitch = np.array([[1, 0, 0], [0, ce, -se], [0, se, ce]])
    return pitch @ yaw

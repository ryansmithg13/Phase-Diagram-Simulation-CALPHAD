"""Wall-nucleated grains for a sand casting of the 1020 Scheil path.

A sand mold cools slowly relative to a metal chill. No sand-mold
heat-transfer coefficient is in the assessment, so the section is taken
as spatially isothermal. When a cooling rate is passed, time is
(T_liquidus - T) / rate. The rate used for the 1020 rerun is 0.5 K/s,
the low end of the 0.5-2.5 °C/s solidification rates calculated for a
small sand-mold steel crankshaft in M. E. Bauer, Development of
High-Performance Cast Crankshafts, U.S. DOE final technical report
DE-EE0006428 (Caterpillar Inc., 3 April 2017), OSTI 1349522. The report
prints the range; 0.5 K/s is that lower printed value, not an average.

No solidification kinetic coefficient is in the repository, and liquid
carbon diffusivity is not in the catalog, so the front is not a
diffusion length. The order-parameter update is the Fan-Chen Allen-Cahn
step already used for grain boundaries, with that step's dimensionless
parameters: mobility 1, kappa 0.55, and dt 0.06. The bulk tilt is 1
only while the solid area is below the Scheil solid fraction. It is not
a physical velocity times a Gibbs-energy difference. The assessed
partitionless driving force is positive on this path, so it is written
onto the solid that forms and is not used as a growth speed. New solid
takes the Scheil shell composition. The liquid is one composition, the
Scheil liquid, mixed with coefficient +inf. No austenite nucleation
rate was available, so austenite thickens the grains that nucleated on
the mold wall.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from PIL import Image

from mixing import SCHEIL_MIXING, LiquidMixer
from path import weight_percent_carbon

# Discrete gradient-flow parameters from stk_rve.grains.allen_cahn.
# They are not a solidification kinetic coefficient.
KAPPA = 0.55
MOBILITY = 1.0
DT = 0.06
N_SIDE = 128
N_PER_WALL = 6
NUCLEUS_RADIUS = 1
# Low end of the sand-mold solidification range in the DOE crankshaft report.
SAND_COOLING_RATE_K_S = 0.5


def solidify_section(records, seed: int = 1020, cooling_rate_k_s: float | None = None) -> dict:
    rng = np.random.default_rng(seed)
    eta = _wall_nuclei(N_SIDE, N_PER_WALL, NUCLEUS_RADIUS, rng)
    grain_of = np.full((N_SIDE, N_SIDE), -1, dtype=np.int16)
    x_carbon = np.full((N_SIDE, N_SIDE), records[0].x_liquid, dtype=np.float64)
    driving = np.full((N_SIDE, N_SIDE), np.nan, dtype=np.float64)
    phase = np.full((N_SIDE, N_SIDE), "LIQUID", dtype=object)
    mixer = LiquidMixer(SCHEIL_MIXING)
    frames = []
    wanted = (0.08, 0.25, 0.50, 0.70, 0.83, 0.95)
    want_index = 0
    steps_used = 0
    liquidus = records[0].temperature
    for record in _stages(records):
        eta, taken = _grow_to(eta, record.solid_fraction)
        steps_used += taken
        _assign_new_solid(eta, grain_of, x_carbon, driving, phase, record)
        _mix_liquid(x_carbon, phase, record.x_liquid, mixer)
        crossed = want_index < len(wanted) and record.solid_fraction + 1e-9 >= wanted[want_index]
        if crossed or record is records[-1]:
            frames.append(_snapshot(eta, record, liquidus, cooling_rate_k_s))
            while want_index < len(wanted) and record.solid_fraction + 1e-9 >= wanted[want_index]:
                want_index += 1
    final = frames[-1]
    if abs(final["solid_fraction"] - records[-1].solid_fraction) > 0.02:
        raise RuntimeError(
            f"Sand-casting solid fraction {final['solid_fraction']:.3f} "
            f"missed the Scheil value {records[-1].solid_fraction:.3f}."
        )
    return {
        "frames": frames,
        "grain": grain_of,
        "x_carbon": x_carbon,
        "driving": driving,
        "phase": phase,
        "steps": steps_used,
        "mobility": MOBILITY,
        "kappa": KAPPA,
        "dt": DT,
        "cooling_rate_k_s": cooling_rate_k_s,
    }


def save_figures(
    result: dict,
    directory: Path,
    still_name: str = "fe1020_sand_casting_grains.png",
    gif_name: str = "fe1020_sand_casting_grains.gif",
) -> tuple[Path, Path]:
    directory.mkdir(parents=True, exist_ok=True)
    still = directory / still_name
    gif = directory / gif_name
    _plot_final(result, still)
    _write_gif(result["frames"], gif)
    return still, gif


def _stages(records) -> list:
    chosen = []
    next_mark = 0.02
    for record in records[1:]:
        if record.solid_fraction + 1e-9 >= next_mark or record is records[-1]:
            chosen.append(record)
            while next_mark <= record.solid_fraction + 1e-9:
                next_mark += 0.02
    if chosen[-1] is not records[-1]:
        chosen.append(records[-1])
    return chosen


def _wall_nuclei(n: int, per_wall: int, radius: int, rng: np.random.Generator) -> np.ndarray:
    eta = np.zeros((per_wall * 4, n, n), dtype=np.float32)
    grain = 0
    jitter = max(n // 48, 1)
    for side in range(4):
        for index in range(per_wall):
            along = int((index + 0.5) * n / per_wall)
            along = int(np.clip(along + int(rng.integers(-jitter, jitter + 1)), 1, n - 2))
            if side == 0:
                center = (0, along)
            elif side == 1:
                center = (n - 1, along)
            elif side == 2:
                center = (along, 0)
            else:
                center = (along, n - 1)
            yy, xx = np.ogrid[:n, :n]
            mask = (yy - center[0]) ** 2 + (xx - center[1]) ** 2 <= radius ** 2
            eta[grain][mask] = 1.0
            grain += 1
    return eta


def _grow_to(eta: np.ndarray, target: float, max_steps: int = 2500) -> tuple[np.ndarray, int]:
    for step in range(max_steps):
        if _solid_fraction(eta) >= target - 1e-4:
            return eta, step
        eta = _allen_cahn(eta, tilt=1.0)
    if _solid_fraction(eta) + 0.01 < target:
        raise RuntimeError(
            f"Allen-Cahn did not reach solid fraction {target:.3f} "
            f"in {max_steps} steps with the existing mobility."
        )
    return eta, max_steps


def _allen_cahn(eta: np.ndarray, tilt: float) -> np.ndarray:
    """Fan-Chen step in two dimensions. Same bulk terms as grains.allen_cahn."""
    lap = _laplacian(eta)
    sum_sq = np.sum(eta * eta, axis=0, keepdims=True)
    other = sum_sq - eta * eta
    variation = eta ** 3 + eta * (2.0 * other - 1.0) - KAPPA * lap
    empty = np.clip(1.0 - sum_sq, 0.0, 1.0)
    updated = eta - DT * MOBILITY * variation + DT * MOBILITY * tilt * eta * empty
    np.clip(updated, 0.0, 1.0, out=updated)
    total = np.sum(updated, axis=0, keepdims=True)
    np.divide(updated, np.maximum(total, 1e-8), out=updated, where=total > 1.0)
    return updated


def _laplacian(eta: np.ndarray) -> np.ndarray:
    padded = np.pad(eta, ((0, 0), (1, 1), (1, 1)), mode="edge")
    return (
        padded[:, :-2, 1:-1]
        + padded[:, 2:, 1:-1]
        + padded[:, 1:-1, :-2]
        + padded[:, 1:-1, 2:]
        - 4.0 * padded[:, 1:-1, 1:-1]
    )


def _solid_fraction(eta: np.ndarray) -> float:
    return float(np.mean(np.sum(eta, axis=0)))


def _assign_new_solid(eta, grain_of, x_carbon, driving, phase, record) -> None:
    strength = np.max(eta, axis=0)
    winner = np.argmax(eta, axis=0)
    solid = strength >= 0.5
    newly_solid = solid & (phase == "LIQUID")
    grain_of[solid] = winner[solid]
    x_carbon[newly_solid] = record.x_solid
    driving[newly_solid] = record.dG_partitionless
    phase[newly_solid] = record.phase


def _mix_liquid(x_carbon, phase, x_liquid: float, mixer: LiquidMixer) -> None:
    liquid = phase == "LIQUID"
    mixed = mixer.mix(np.where(liquid, x_liquid, x_carbon), liquid)
    x_carbon[liquid] = mixed[liquid]


def _snapshot(eta, record, liquidus: float, cooling_rate_k_s: float | None) -> dict:
    strength = np.max(eta, axis=0)
    winner = np.argmax(eta, axis=0)
    grain = np.where(strength >= 0.5, winner, -1)
    time_s = None
    if cooling_rate_k_s:
        time_s = (liquidus - record.temperature) / cooling_rate_k_s
    return {
        "grain": grain.astype(np.int16),
        "temperature": record.temperature,
        "solid_fraction": _solid_fraction(eta),
        "phase_name": record.phase,
        "dG": record.dG_partitionless,
        "time_s": time_s,
    }


def _plot_final(result: dict, path: Path) -> None:
    last = result["frames"][-1]
    grain = result["grain"]
    carbon = weight_percent_carbon(result["x_carbon"])
    liquid = result["phase"] == "LIQUID"
    figure, axes = plt.subplots(1, 2, figsize=(11.2, 5.2))
    _draw_grains(axes[0], grain, "Grains at the last liquid")
    shown = np.ma.array(carbon, mask=liquid)
    image = axes[1].imshow(shown, cmap="cividis", interpolation="nearest")
    axes[1].imshow(np.ma.array(np.ones_like(carbon), mask=~liquid), cmap=ListedColormap(["#d6b040"]), interpolation="nearest")
    axes[1].set_title(
        f"Carbon frozen into the solid\npartitionless ΔG on the last solid {last['dG']:.0f} J/mol"
    )
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    figure.colorbar(image, ax=axes[1], fraction=0.046, pad=0.04, label="Carbon in the solid (wt%)")
    rate = result.get("cooling_rate_k_s")
    if rate and last.get("time_s") is not None:
        clock = f"{rate:g} K/s sand-mold cooling, {last['time_s']:.0f} s"
    else:
        clock = "isothermal Scheil cooling"
    figure.suptitle(
        f"1020 sand casting, 0.20 wt% C, {clock}\n"
        f"{last['temperature']:.1f} K, solid fraction {last['solid_fraction']:.3f}, "
        "before the graphite eutectic"
    )
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)


def _write_gif(frames: list[dict], path: Path) -> None:
    images = [_frame_image(frame, index, len(frames)) for index, frame in enumerate(frames)]
    images[0].save(
        path,
        save_all=True,
        append_images=images[1:],
        duration=450,
        loop=0,
    )


def _frame_image(frame: dict, index: int, count: int) -> Image.Image:
    figure, axis = plt.subplots(figsize=(5.2, 5.4))
    clock = ""
    if frame.get("time_s") is not None:
        clock = f"    {frame['time_s']:.0f} s"
    _draw_grains(
        axis,
        frame["grain"],
        f"{frame['temperature']:.0f} K{clock}    solid fraction {frame['solid_fraction']:.2f}",
    )
    figure.tight_layout()
    figure.canvas.draw()
    rgba = np.asarray(figure.canvas.buffer_rgba())
    plt.close(figure)
    image = Image.fromarray(rgba[:, :, :3])
    return image


def _draw_grains(axis, grain: np.ndarray, title: str) -> None:
    n_grains = int(grain.max()) + 1
    colors = plt.cm.tab20(np.linspace(0.0, 1.0, max(n_grains, 1)))
    listed = np.vstack(([[0.84, 0.69, 0.25, 1.0]], colors))
    shown = np.where(grain < 0, 0, grain + 1)
    axis.imshow(shown, cmap=ListedColormap(listed), interpolation="nearest", vmin=0, vmax=n_grains)
    axis.set_title(title)
    axis.set_xticks([])
    axis.set_yticks([])

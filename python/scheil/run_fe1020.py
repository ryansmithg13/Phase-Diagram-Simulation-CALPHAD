"""Scheil casting snapshot for Fe-0.20 wt% C (1020).

The half-thickness is an imposed section length so distance can be plotted
in millimetres. It is not a measured casting and not a CALPHAD coefficient.
The snapshot is the moment the remaining liquid sits at the assessed
graphite eutectic, before that liquid freezes.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from mixing import SCHEIL_MIXING, LiquidMixer  # noqa: E402
from path import (  # noqa: E402
    load_invariants,
    load_liquid_ties,
    mole_fraction_carbon,
    solid_diffusion_increment,
    solidify,
    weight_percent_carbon,
)
from sand_casting import save_figures, solidify_section  # noqa: E402

ROOT = HERE.parents[1]
TIES = ROOT / "matlab" / "examples" / "fe_c_liquid_solid_ties.csv"
INVARIANTS = ROOT / "matlab" / "examples" / "fe_c_solidification_invariants.csv"
OUT = ROOT / "matlab" / "examples" / "scheil"
WEIGHT_PERCENT = 0.20
HALF_THICKNESS_M = 0.010


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    x_alloy = mole_fraction_carbon(WEIGHT_PERCENT)
    mixer = LiquidMixer(SCHEIL_MIXING)
    records = solidify(
        load_liquid_ties(str(TIES)),
        load_invariants(str(INVARIANTS)),
        x_alloy,
        mixer,
    )
    # The solid flux is the Scheil value. The assessed diffusivity stays on the record.
    for record in records:
        if solid_diffusion_increment(record.diffusivity_solid, 0.0) != 0.0:
            raise SystemExit("Scheil solid diffusion was not zero.")
    last = records[-1]
    print(f"1020 steel  {WEIGHT_PERCENT:.2f} wt% C  x_C={x_alloy:.6f}")
    print(f"Liquidus {records[0].temperature:.1f} K  {records[0].phase}")
    print(
        f"Last liquid {last.temperature:.1f} K  fs={last.solid_fraction:.4f}  "
        f"x_L={last.x_liquid:.5f}  x_S={last.x_solid:.5f}  {last.phase}"
    )
    print(f"Mixing coefficient: {mixer.coefficient} (complete mixing in the liquid)")
    _write_path(records)
    microstructure = _microstructure(records)
    micro_path = OUT / "fe1020_last_liquid_microstructure.png"
    fraction_path = OUT / "fe1020_solid_fraction_vs_distance.png"
    carbon_path = OUT / "fe1020_carbon_vs_solid_fraction.png"
    _plot_microstructure(microstructure, last, micro_path)
    _plot_fraction(records, fraction_path)
    _plot_carbon(records, carbon_path)
    casting = solidify_section(records)
    still, gif = save_figures(casting, OUT)
    print(f"Sand casting Allen-Cahn steps: {casting['steps']}")
    print(f"Wrote {micro_path}")
    print(f"Wrote {fraction_path}")
    print(f"Wrote {carbon_path}")
    print(f"Wrote {still}")
    print(f"Wrote {gif}")


def _write_path(records) -> None:
    path = OUT / "fe1020_scheil_path.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "T_K", "solid_fraction", "x_liquid", "x_solid", "phase",
            "dG_partitionless_J_mol", "D_solid_m2_s",
        ])
        for record in records:
            writer.writerow([
                f"{record.temperature:.4f}",
                f"{record.solid_fraction:.6f}",
                f"{record.x_liquid:.8g}",
                f"{record.x_solid:.8g}",
                record.phase,
                f"{record.dG_partitionless:.8g}",
                f"{record.diffusivity_solid:.8g}",
            ])


def _microstructure(records) -> dict:
    n_x = 600
    n_y = 180
    distance = np.linspace(0.0, HALF_THICKNESS_M, n_x)
    front = records[-1].solid_fraction * HALF_THICKNESS_M
    frozen_fraction = np.clip(distance / HALF_THICKNESS_M, 0.0, None)
    image = np.zeros((n_y, n_x, 3), dtype=float)
    phase_row = []
    for column, fraction in enumerate(frozen_fraction):
        if distance[column] > front:
            color = _color("LIQUID", records[-1].x_liquid)
            image[:, column, :] = color
            phase_row.append("LIQUID")
            continue
        record = _record_at(records, fraction)
        color = _color(record.phase, record.x_solid)
        image[:, column, :] = color
        phase_row.append(record.phase)
    return {
        "image": image,
        "distance_m": distance,
        "front_m": front,
        "phase_row": phase_row,
    }


def _record_at(records, solid_fraction: float):
    chosen = records[1]
    for record in records[1:]:
        chosen = record
        if record.solid_fraction >= solid_fraction:
            break
    return chosen


def _color(phase: str, x_carbon: float) -> np.ndarray:
    # Carbon increases the lightness within a phase so the core-to-rim change is visible.
    scale = float(np.clip(x_carbon / 0.09, 0.0, 1.0))
    if phase == "BCC_A2":
        base = np.array([150, 62, 36])
    elif phase == "FCC_A1":
        base = np.array([36, 78, 150])
    elif phase == "LIQUID":
        base = np.array([214, 176, 64])
    else:
        base = np.array([120, 120, 120])
    shaded = base * (0.55 + 0.45 * scale)
    return np.clip(shaded, 0, 255) / 255.0


def _plot_microstructure(field: dict, last, path: Path) -> None:
    figure, axis = plt.subplots(figsize=(11.0, 4.2))
    distance_mm = field["distance_m"] * 1e3
    axis.imshow(
        field["image"],
        aspect="auto",
        extent=(distance_mm[0], distance_mm[-1], 0.0, 1.0),
        interpolation="nearest",
    )
    axis.axvline(field["front_m"] * 1e3, color="white", linewidth=1.5, linestyle="--")
    axis.set_xlabel("Distance from the chill surface (mm)")
    axis.set_yticks([])
    axis.set_title(
        "1020 steel, 0.20 wt% C, just before the last liquid freezes\n"
        f"Centerline pool at the graphite eutectic, {last.temperature:.1f} K, "
        f"liquid fraction {1.0 - last.solid_fraction:.3f}"
    )
    axis.legend(handles=[
        Patch(facecolor=np.array([150, 62, 36]) / 255.0, label="delta ferrite (bcc)"),
        Patch(facecolor=np.array([36, 78, 150]) / 255.0, label="austenite (fcc)"),
        Patch(facecolor=np.array([214, 176, 64]) / 255.0, label="last liquid"),
    ], loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)


def _plot_carbon(records, path: Path) -> None:
    solid_fraction = np.array([record.solid_fraction for record in records])
    liquid = weight_percent_carbon([record.x_liquid for record in records])
    shell = weight_percent_carbon([record.x_solid for record in records])
    peritectic = max(
        (record.solid_fraction for record in records if record.phase == "BCC_A2"),
        default=None,
    )
    figure, axis = plt.subplots(figsize=(8.2, 5.2))
    axis.plot(solid_fraction, liquid, color="#b8860b", linewidth=2.5, label="Liquid")
    axis.plot(solid_fraction, shell, color="#1f4e79", linewidth=2.5, label="Solid forming")
    if peritectic is not None:
        axis.axvline(peritectic, color="#8c4a32", linewidth=1.2, linestyle="--", label="Peritectic")
    axis.set_xlim(0.0, solid_fraction[-1])
    axis.set_xlabel("Solid fraction")
    axis.set_ylabel("Carbon (wt%)")
    axis.set_title(
        "1020 steel Scheil path, 0.20 wt% C\n"
        "Assessed Fe–C liquidus and solidus"
    )
    axis.grid(True, linewidth=0.4, alpha=0.5)
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)


def _plot_fraction(records, path: Path) -> None:
    distance_mm = np.linspace(0.0, HALF_THICKNESS_M * 1e3, 400)
    front_mm = records[-1].solid_fraction * HALF_THICKNESS_M * 1e3
    fraction = np.where(distance_mm <= front_mm, 1.0, 0.0)
    figure, axis = plt.subplots(figsize=(8.5, 5.0))
    axis.plot(distance_mm, fraction, color="#1f4e79", linewidth=2.5)
    axis.set_xlim(0.0, HALF_THICKNESS_M * 1e3)
    axis.set_ylim(-0.02, 1.05)
    axis.set_xlabel("Distance from the chill surface (mm)")
    axis.set_ylabel("Solid fraction")
    axis.set_title(
        "1020 steel solid fraction at the last liquid\n"
        f"Solid from the chill to {front_mm:.2f} mm; liquid still occupies the center"
    )
    axis.annotate(
        "last liquid",
        xy=(front_mm, 0.0),
        xytext=(front_mm - 2.2, 0.25),
        arrowprops={"arrowstyle": "->", "color": "#1f4e79"},
        color="#1f4e79",
    )
    axis.grid(True, linewidth=0.4, alpha=0.5)
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)


if __name__ == "__main__":
    main()

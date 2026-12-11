"""Cu K-alpha pattern and Laue pole figure of the saved 0.40 wt% C RVE.

The volume is matlab/examples/rve/rve_medium.npz. Orientations and phases
are the stored arrays. Wavelength is 1.54 Angstrom, the Cu K-alpha value
requested for this pattern.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from pattern import WAVELENGTH_A, diffract  # noqa: E402

ROOT = HERE.parents[1]
SOURCE = ROOT / "matlab" / "examples" / "rve" / "rve_medium.npz"
OUT = ROOT / "matlab" / "examples" / "diffraction"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    archive = np.load(SOURCE)
    pattern, poles = diffract(
        archive["orientation_matrix"], archive["phase"], archive["x_carbon"], WAVELENGTH_A,
    )
    bragg_path = OUT / "fe040_bragg_cu_ka.png"
    pole_path = OUT / "fe040_laue_poles.png"
    _plot_bragg(pattern, bragg_path)
    _plot_poles(poles, pole_path)
    for peak in pattern.peaks:
        h, k, ell = peak.hkl
        print(
            f"{peak.phase:3s} {h}{k}{ell}  d={peak.d_A:.4f} A  "
            f"2θ={peak.two_theta_deg:.2f}  q={peak.q_per_A:.3f} 1/A  "
            f"I={peak.intensity:.2f}"
        )
    if pattern.austenite_a_A is not None:
        print(
            f"austenite a = {pattern.austenite_a_A:.4f} A "
            f"at {pattern.austenite_wt_c:.3f} wt% C"
        )
    if pattern.omitted:
        print(pattern.omitted)
    else:
        print("No cementite voxels in this volume, so no cementite peaks.")


def _plot_bragg(pattern, path: Path) -> None:
    colors = {"bcc": "#1f4e79", "fcc": "#b45309", "cementite": "#6b3fa0"}
    names = {"bcc": "bcc ferrite", "fcc": "fcc austenite", "cementite": "cementite"}
    figure, axis = plt.subplots(figsize=(8.8, 5.2))
    q_values = []
    for phase_name in ("bcc", "fcc", "cementite"):
        chosen = [peak for peak in pattern.peaks if peak.phase == phase_name]
        if not chosen:
            continue
        q = [peak.q_per_A for peak in chosen]
        intensity = [peak.intensity for peak in chosen]
        q_values.extend(q)
        axis.vlines(q, 0.0, intensity, colors=colors[phase_name], linewidth=1.6, label=names[phase_name])
    axis.set_xlabel(r"$q = 4\pi\sin\theta / \lambda$ (Å$^{-1}$)")
    axis.set_ylabel("Intensity, strongest peak = 100")
    axis.set_yscale("log")
    axis.set_ylim(0.02, 200.0)
    if q_values:
        pad = 0.15
        axis.set_xlim(min(q_values) - pad, max(q_values) + pad)
    wavelength = pattern.wavelength_A

    def q_to_two_theta(q):
        sine = np.clip(np.asarray(q, dtype=float) * wavelength / (4.0 * np.pi), -1.0, 1.0)
        return np.degrees(2.0 * np.arcsin(sine))

    def two_theta_to_q(two_theta):
        return 4.0 * np.pi * np.sin(np.radians(np.asarray(two_theta, dtype=float)) / 2.0) / wavelength

    top = axis.secondary_xaxis("top", functions=(q_to_two_theta, two_theta_to_q))
    top.set_xlabel(r"2$\theta$ (degrees)")
    axis.grid(True, linewidth=0.4, alpha=0.5)
    axis.legend(frameon=False)
    carbon = "n/a" if pattern.austenite_wt_c is None else f"{pattern.austenite_wt_c:.2f} wt% C"
    lattice = "n/a" if pattern.austenite_a_A is None else f"{pattern.austenite_a_A:.4f} Å"
    axis.set_title(
        f"0.40 wt% C RVE, Cu Kα, λ = {wavelength:.2f} Å\n"
        f"bcc a = 2.8665 Å; retained austenite a = {lattice} at {carbon}"
    )
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _plot_poles(poles, path: Path) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(9.6, 5.2))
    _one_pole(axes[0], poles["110"], "{110} bcc poles")
    _one_pole(axes[1], poles["111"], "{111} austenite poles")
    figure.suptitle(
        "Laue white-beam texture of the stored orientations\n"
        "Stereographic projection; a continuous spectrum can diffract each pole"
    )
    figure.tight_layout(rect=(0.0, 0.0, 1.0, 0.88))
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _one_pole(axis, coordinates, title: str) -> None:
    x, y = coordinates
    if x.size == 0:
        axis.set_title(f"{title}\nno voxels")
        axis.set_aspect("equal")
        return
    histogram, x_edge, y_edge = np.histogram2d(x, y, bins=80, range=[[-1.05, 1.05], [-1.05, 1.05]])
    centers_x = 0.5 * (x_edge[:-1] + x_edge[1:])
    centers_y = 0.5 * (y_edge[:-1] + y_edge[1:])
    grid_x, grid_y = np.meshgrid(centers_x, centers_y, indexing="ij")
    histogram[grid_x ** 2 + grid_y ** 2 > 1.0] = np.nan
    image = axis.imshow(
        histogram.T,
        origin="lower",
        extent=(-1.05, 1.05, -1.05, 1.05),
        cmap="magma",
        interpolation="nearest",
    )
    circle = plt.Circle((0.0, 0.0), 1.0, fill=False, color="white", linewidth=0.8)
    axis.add_patch(circle)
    axis.set_aspect("equal")
    axis.set_xlim(-1.15, 1.15)
    axis.set_ylim(-1.15, 1.15)
    axis.set_xticks([])
    axis.set_yticks([])
    axis.set_title(f"{title}\n{x.size} poles")
    axis.figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04, label="Poles per cell")


if __name__ == "__main__":
    main()

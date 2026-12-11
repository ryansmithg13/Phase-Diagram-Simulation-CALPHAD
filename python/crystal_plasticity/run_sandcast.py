"""1020 sand-cast grains at a cited cooling rate, then Taylor slip.

Compositions stay on the existing Scheil path. The clock is 0.5 K/s, the
low end of the sand-mold solidification range in the DOE crankshaft report.
The last liquid does not carry stress: no eutectic growth law was read, so
those cells are not given a solid product.

The voxel spacing is the 2.5 micrometre spacing already used for the 0.40
wt% C section, so the Hall-Petch length has a unit. It is not a measured
casting width. One orientation is drawn per grain with the existing random
rotation and seed 1020.
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "python" / "scheil"))
sys.path.insert(0, str(ROOT / "python" / "stk_rve"))

from deform import (  # noqa: E402
    AUSTENITE,
    FERRITE,
    anneal,
    deform,
    dislocation_energy,
    finish_section,
    sequential_path,
    simultaneous_path,
    von_mises,
)
from fields import euler_bunge  # noqa: E402
from grains import random_rotation  # noqa: E402
from path import (  # noqa: E402
    load_invariants,
    load_liquid_ties,
    mole_fraction_carbon,
    solidify,
    weight_percent_carbon,
)
from mixing import SCHEIL_MIXING, LiquidMixer  # noqa: E402
from sand_casting import SAND_COOLING_RATE_K_S, save_figures, solidify_section  # noqa: E402

TIES = ROOT / "matlab" / "examples" / "fe_c_liquid_solid_ties.csv"
INVARIANTS = ROOT / "matlab" / "examples" / "fe_c_solidification_invariants.csv"
SCHEIL_OUT = ROOT / "matlab" / "examples" / "scheil"
PLASTIC_OUT = ROOT / "matlab" / "examples" / "plasticity"
SPACING_M = 2.5e-6
PREFIX = "fe1020_sandcast"


def main() -> None:
    SCHEIL_OUT.mkdir(parents=True, exist_ok=True)
    PLASTIC_OUT.mkdir(parents=True, exist_ok=True)
    records = solidify(
        load_liquid_ties(str(TIES)),
        load_invariants(str(INVARIANTS)),
        mole_fraction_carbon(0.20),
        LiquidMixer(SCHEIL_MIXING),
    )
    _plot_carbon(records, SCHEIL_OUT / f"{PREFIX}_carbon_vs_solid_fraction.png")
    casting = solidify_section(records, seed=1020, cooling_rate_k_s=SAND_COOLING_RATE_K_S)
    still, gif = save_figures(
        casting,
        SCHEIL_OUT,
        f"{PREFIX}_grains.png",
        f"{PREFIX}_grains.gif",
    )
    print(f"Wrote {still}")
    print(f"Wrote {gif}")
    structure = _structure_path(casting)
    print(f"Wrote {structure}")
    initial, schmid, grain = _section(casting)
    simultaneous = deform(copy.deepcopy(initial), schmid, simultaneous_path())
    sequential = deform(copy.deepcopy(initial), schmid, sequential_path())
    annealed_simultaneous = anneal(copy.deepcopy(simultaneous), schmid)
    annealed_sequential = anneal(copy.deepcopy(sequential), schmid)
    _report(simultaneous, sequential, annealed_simultaneous, annealed_sequential)
    _plot_pair(grain, simultaneous, PLASTIC_OUT / f"{PREFIX}_extrusion.png", "Extrusion-like, x and y together")
    _plot_pair(grain, sequential, PLASTIC_OUT / f"{PREFIX}_sequential.png", "X strain, then Y strain")
    _plot_anneal(grain, simultaneous, annealed_simultaneous, PLASTIC_OUT / f"{PREFIX}_annealed_extrusion.png", "extrusion")
    _plot_anneal(grain, sequential, annealed_sequential, PLASTIC_OUT / f"{PREFIX}_annealed_sequential.png", "sequential")
    _plot_five(
        grain,
        simultaneous,
        sequential,
        annealed_simultaneous,
        annealed_sequential,
        PLASTIC_OUT / f"{PREFIX}_combined.png",
    )
    for name, state in (
        ("extrusion", simultaneous),
        ("sequential", sequential),
        ("annealed_extrusion", annealed_simultaneous),
        ("annealed_sequential", annealed_sequential),
    ):
        path = PLASTIC_OUT / f"{PREFIX}_{name}.npz"
        _save_state(path, state, grain, casting)
        print(f"Wrote {path}")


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
        "1020 sand-cast Scheil path, 0.20 wt% C\n"
        f"Compositions unchanged; clock is {SAND_COOLING_RATE_K_S:g} K/s"
    )
    axis.grid(True, linewidth=0.4, alpha=0.5)
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _structure_path(casting: dict) -> Path:
    path = SCHEIL_OUT / f"{PREFIX}_structure.npz"
    phase_name = np.array(casting["phase"], dtype=str)
    np.savez_compressed(
        path,
        grain=casting["grain"],
        phase_name=phase_name,
        x_carbon=casting["x_carbon"].astype(np.float32),
        driving_J_mol=np.nan_to_num(casting["driving"], nan=0.0).astype(np.float32),
        cooling_rate_k_s=np.float64(SAND_COOLING_RATE_K_S),
        temperature_K=np.float64(casting["frames"][-1]["temperature"]),
        time_s=np.float64(casting["frames"][-1]["time_s"]),
        solid_fraction=np.float64(casting["frames"][-1]["solid_fraction"]),
    )
    return path


def _section(casting: dict):
    grain = casting["grain"].astype(np.int16)
    names = casting["phase"]
    phase = np.full(grain.shape, AUSTENITE, dtype=np.int16)
    phase[names == "BCC_A2"] = FERRITE
    carries = names != "LIQUID"
    rng = np.random.default_rng(1020)
    orientation = np.zeros(grain.shape + (3, 3), dtype=np.float64)
    orientation[..., :, :] = np.eye(3)
    for label in np.unique(grain):
        if int(label) < 0:
            continue
        orientation[grain == label] = random_rotation(rng)
    n_y, n_x = grain.shape
    energy = np.nan_to_num(casting["driving"], nan=0.0)
    state, schmid = finish_section(
        phase,
        np.where(carries, grain, -1),
        np.where(carries, grain, -1),
        casting["x_carbon"],
        orientation,
        np.zeros((n_y, n_x, 3, 3)),
        energy,
        np.zeros((n_y, n_x)),
        np.zeros((n_y, n_x, 3)),
        euler_bunge(orientation),
        SPACING_M,
        carries,
    )
    return state, schmid, grain


def _loaded_mean(values: np.ndarray, state) -> float:
    if state.carries_load is None:
        return float(values.mean())
    return float(values[state.carries_load].mean())


def _report(*states) -> None:
    labels = ("extrusion", "sequential", "annealed extrusion", "annealed sequential")
    for label, state in zip(labels, states):
        rho, energy = dislocation_energy(state)
        slip = np.sum(np.abs(state.slip), axis=-1)
        print(
            f"{label}: mean |slip| {_loaded_mean(slip, state):.4f}, "
            f"mean rho {_loaded_mean(rho, state):.3e} 1/m^2, "
            f"mean energy {_loaded_mean(energy, state):.3e} J/m^3, "
            f"mean von Mises {_loaded_mean(von_mises(state), state) / 1e6:.1f} MPa"
        )


def _plot_pair(grain, state, path: Path, title: str) -> None:
    slip = np.sum(np.abs(state.slip), axis=-1)
    by_system = np.mean(np.abs(state.slip), axis=(0, 1))
    figure, axes = plt.subplots(1, 3, figsize=(12.6, 4.4))
    _draw_grains(axes[0], grain, "Sand-cast grains")
    image = axes[1].imshow(slip, cmap="magma", interpolation="nearest")
    axes[1].set_title("Total slip intensity")
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    figure.colorbar(image, ax=axes[1], fraction=0.046, pad=0.04, label="Sum of |shear|")
    axes[2].bar(np.arange(1, 13), by_system, color="#1f4e79")
    axes[2].set_xlabel("Slip system")
    axes[2].set_ylabel("Mean |shear|")
    axes[2].set_title("Active systems")
    figure.suptitle(f"1020 sand-cast section, area factor 0.78\n{title}")
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _plot_anneal(grain, before, after, path: Path, which: str) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(9.4, 4.6))
    _draw_grains(axes[0], grain, "Grain structure, unchanged")
    stress = von_mises(after) / 1e6
    image = axes[1].imshow(stress, cmap="cividis", interpolation="nearest")
    before_mean = _loaded_mean(von_mises(before), before) / 1e6
    after_mean = _loaded_mean(stress * 1e6, after) / 1e6
    axes[1].set_title(f"Residual von Mises\nmean {after_mean:.0f} MPa, was {before_mean:.0f} MPa")
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    figure.colorbar(image, ax=axes[1], fraction=0.046, pad=0.04, label="MPa")
    figure.suptitle(f"Zero-load anneal of the {which} path")
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _plot_five(grain, simultaneous, sequential, annealed_x, annealed_y, path: Path) -> None:
    figure = plt.figure(figsize=(10.4, 18.6))
    grid = figure.add_gridspec(3, 2, height_ratios=[2.15, 1.0, 1.0])
    grains = figure.add_subplot(grid[0, :])
    _draw_grains(grains, grain, "Original grains")
    grains.set_box_aspect(1)
    _draw_slip(figure.add_subplot(grid[1, 0]), simultaneous, "Extrusion slip")
    _draw_slip(figure.add_subplot(grid[1, 1]), sequential, "X-then-Y slip")
    _draw_stress(figure.add_subplot(grid[2, 0]), annealed_x, "Annealed extrusion")
    _draw_stress(figure.add_subplot(grid[2, 1]), annealed_y, "Annealed sequential")
    figure.suptitle(
        "1020 sand casting: grains, both slip fields, both zero-load anneals\n"
        f"Area factor 0.78, cooling rate {SAND_COOLING_RATE_K_S:g} K/s"
    )
    figure.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _draw_grains(axis, grain: np.ndarray, title: str) -> None:
    n_grains = int(grain.max()) + 1
    colors = plt.cm.tab20(np.linspace(0.0, 1.0, max(n_grains, 1)))
    listed = np.vstack(([[0.84, 0.69, 0.25, 1.0]], colors))
    shown = np.where(grain < 0, 0, grain + 1)
    axis.imshow(shown, cmap=ListedColormap(listed), interpolation="nearest", vmin=0, vmax=n_grains)
    axis.set_title(title)
    axis.set_xticks([])
    axis.set_yticks([])


def _draw_slip(axis, state, title: str) -> None:
    slip = np.sum(np.abs(state.slip), axis=-1)
    image = axis.imshow(slip, cmap="magma", interpolation="nearest")
    axis.set_title(f"{title}\nmean {_loaded_mean(slip, state):.2f}")
    axis.set_xticks([])
    axis.set_yticks([])
    axis.figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)


def _draw_stress(axis, state, title: str) -> None:
    stress = von_mises(state) / 1e6
    image = axis.imshow(stress, cmap="cividis", interpolation="nearest")
    axis.set_title(f"{title}\nmean {_loaded_mean(stress * 1e6, state) / 1e6:.0f} MPa")
    axis.set_xticks([])
    axis.set_yticks([])
    axis.figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)


def _save_state(path: Path, state, grain, casting) -> None:
    rho, energy = dislocation_energy(state)
    np.savez_compressed(
        path,
        grain=grain,
        phase=state.phase,
        packet=state.packet,
        x_carbon=state.x_carbon.astype(np.float32),
        slip=state.slip.astype(np.float32),
        rho_plus=state.rho_plus.astype(np.float32),
        rho_minus=state.rho_minus.astype(np.float32),
        dislocation_density_per_m2=rho.astype(np.float32),
        dislocation_energy_J_m3=energy.astype(np.float32),
        von_mises_Pa=von_mises(state).astype(np.float32),
        carries_load=state.carries_load,
        cooling_rate_k_s=np.float64(SAND_COOLING_RATE_K_S),
        temperature_K=np.float64(casting["frames"][-1]["temperature"]),
        time_s=np.float64(casting["frames"][-1]["time_s"]),
        spacing_m=np.float64(SPACING_M),
    )


if __name__ == "__main__":
    main()

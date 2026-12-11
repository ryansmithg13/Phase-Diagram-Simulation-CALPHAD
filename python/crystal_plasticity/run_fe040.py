"""Two 22% x-y reductions of the saved 0.40 wt% C medium RVE, then a stress relief.

The section is the mid-plane of matlab/examples/rve/rve_medium.npz.
Area factor 0.78 is exp(epsilon_x + epsilon_y). The extrusion path applies
those strains together. The sequential path applies the x half first and
the y half second. Volume is held by an equal extension along z.
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from deform import (  # noqa: E402
    anneal,
    deform,
    dislocation_energy,
    prepare_section,
    sequential_path,
    simultaneous_path,
    von_mises,
)

ROOT = HERE.parents[1]
SOURCE = ROOT / "matlab" / "examples" / "rve" / "rve_medium.npz"
OUT = ROOT / "matlab" / "examples" / "plasticity"

PHASE_COLORS = {
    0: ("#9aa0a6", "austenite"),
    1: ("#c47b4a", "ferrite"),
    2: ("#e0b15a", "Widmanstatten"),
    3: ("#6b8f71", "bainite"),
    4: ("#3d6f9c", "pearlite"),
    5: ("#8c2f39", "martensite"),
    6: ("#d7d3c8", "retained austenite"),
    7: ("#222222", "cementite"),
}

OMISSION = (
    "Upper and lower yield points are omitted. Takeda, Nakada, Tsuchiyama, "
    "and Takaki, ISIJ Int. 48 (2008) 1122, give upper- and lower-yield "
    "Hall-Petch slopes for high-purity iron with about 11 ppm carbon. "
    "Takaki, J. Japan Inst. Met. Mater. 83 (2019) 107, describes the upper "
    "yield as Cottrell locking that exceeds the grain-boundary yield stress. "
    "Neither source gives that drop for this 0.40 wt% C ferrite, pearlite, "
    "and martensite mixture. Martensite interstitial strengthening is also "
    "omitted: the voxels are about 0.65 wt% C, outside the Cracknell-Petch "
    "ferrite solubility used here (0.02 wt%) and outside the Speich-Warlimont "
    "martensite fit (0.004-0.18 wt% C)."
)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    archive = np.load(SOURCE)
    z_index = archive["phase"].shape[0] // 2
    initial, schmid = prepare_section(archive, z_index)
    simultaneous = deform(copy.deepcopy(initial), schmid, simultaneous_path())
    sequential = deform(copy.deepcopy(initial), schmid, sequential_path())
    relieved = anneal(copy.deepcopy(sequential), schmid)
    _report(simultaneous, sequential, relieved)
    _plot_pair(simultaneous, OUT / "fe040_extrusion_simultaneous.png", "Extrusion-like, x and y together")
    _plot_pair(sequential, OUT / "fe040_sequential_xy.png", "X strain, then Y strain")
    _plot_annealed(sequential, relieved, OUT / "fe040_annealed.png")
    _plot_combined(simultaneous, sequential, relieved, OUT / "fe040_three_states.png")
    for name, state in (
        ("simultaneous", simultaneous),
        ("sequential", sequential),
        ("annealed", relieved),
    ):
        path = OUT / f"fe040_{name}.npz"
        _save(path, state, archive, z_index)
        print(f"Wrote {path}")


def _report(simultaneous, sequential, relieved) -> None:
    for label, state in ("simultaneous", simultaneous), ("sequential", sequential), ("annealed", relieved):
        rho, energy = dislocation_energy(state)
        slip = np.sum(np.abs(state.slip), axis=-1)
        print(
            f"{label}: mean |slip| {slip.mean():.4f}, "
            f"mean rho {rho.mean():.3e} 1/m^2, "
            f"mean energy {energy.mean():.3e} J/m^3, "
            f"mean von Mises {von_mises(state).mean() / 1e6:.1f} MPa"
        )


def _plot_pair(state, path: Path, title: str) -> None:
    slip = np.sum(np.abs(state.slip), axis=-1)
    by_system = np.mean(np.abs(state.slip), axis=(0, 1))
    figure, axes = plt.subplots(1, 3, figsize=(12.6, 4.4))
    _draw_phase(axes[0], state.phase, "Microstructure")
    image = axes[1].imshow(slip, cmap="magma", interpolation="nearest")
    axes[1].set_title("Total slip intensity")
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    figure.colorbar(image, ax=axes[1], fraction=0.046, pad=0.04, label="Sum of |shear|")
    axes[2].bar(np.arange(1, 13), by_system, color="#1f4e79")
    axes[2].set_xlabel("Slip system")
    axes[2].set_ylabel("Mean |shear|")
    axes[2].set_title("Active systems")
    figure.suptitle(f"Fe–0.40 wt% C section, area factor 0.78\n{title}")
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _plot_annealed(before, after, path: Path) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(9.4, 4.6))
    _draw_phase(axes[0], after.phase, "Grain structure, unchanged")
    stress = von_mises(after) / 1e6
    image = axes[1].imshow(stress, cmap="cividis", interpolation="nearest")
    axes[1].set_title(
        f"Residual von Mises after stress relief\n"
        f"mean {stress.mean():.0f} MPa, was {von_mises(before).mean() / 1e6:.0f} MPa"
    )
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    figure.colorbar(image, ax=axes[1], fraction=0.046, pad=0.04, label="MPa")
    figure.suptitle("Annealed sequential path: labels fixed, reverse slip only")
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _plot_combined(simultaneous, sequential, relieved, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(12.4, 4.4))
    _draw_slip(axes[0], simultaneous, "Extrusion slip")
    _draw_slip(axes[1], sequential, "X-then-Y slip")
    stress = von_mises(relieved) / 1e6
    image = axes[2].imshow(stress, cmap="cividis", interpolation="nearest")
    axes[2].set_title(f"Annealed residual stress\nmean {stress.mean():.0f} MPa")
    axes[2].set_xticks([])
    axes[2].set_yticks([])
    figure.colorbar(image, ax=axes[2], fraction=0.046, pad=0.04, label="MPa")
    figure.suptitle(
        "0.40 wt% C section: two slip fields and the stress-relieved state\n"
        "Phase and packet labels are the same in all three"
    )
    figure.tight_layout()
    figure.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(figure)
    print(f"Wrote {path}")


def _draw_slip(axis, state, title: str) -> None:
    slip = np.sum(np.abs(state.slip), axis=-1)
    image = axis.imshow(slip, cmap="magma", interpolation="nearest")
    axis.set_title(f"{title}\nmean {slip.mean():.2f}")
    axis.set_xticks([])
    axis.set_yticks([])
    axis.figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04, label="Sum of |shear|")


def _draw_phase(axis, phase: np.ndarray, title: str) -> None:
    present = [int(value) for value in np.unique(phase)]
    colors = [PHASE_COLORS[value][0] for value in present]
    remap = np.zeros_like(phase, dtype=np.int16)
    for index, value in enumerate(present):
        remap[phase == value] = index
    axis.imshow(remap, cmap=ListedColormap(colors), interpolation="nearest")
    axis.set_title(title)
    axis.set_xticks([])
    axis.set_yticks([])
    if title == "Microstructure" or title == "Grain structure, unchanged":
        axis.legend(
            handles=[Patch(facecolor=PHASE_COLORS[value][0], label=PHASE_COLORS[value][1]) for value in present],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.08),
            ncol=3,
            frameon=False,
        )


def _save(path: Path, state, archive, z_index: int) -> None:
    rho, energy = dislocation_energy(state)
    np.savez_compressed(
        path,
        phase=state.phase,
        parent_austenite=state.parent,
        packet=state.packet,
        variant=archive["variant"][z_index],
        x_carbon=state.x_carbon.astype(np.float32),
        formed_at_K=archive["formed_at_K"][z_index],
        energy_driving_force_J_mol=state.energy_driving_force.astype(np.float32),
        mu_C_J_mol=state.mu_c.astype(np.float32),
        diffusion_driving_force_J_mol_m=state.diffusion_driving_force.astype(np.float32),
        euler_bunge_rad=state.euler.astype(np.float32),
        orientation_matrix=state.orientation.astype(np.float32),
        nye_per_m=state.nye.astype(np.float32),
        length_m=archive["length_m"],
        x_alloy=archive["x_alloy"],
        spacing_m=np.float64(state.spacing_m),
        final_temperature_K=archive["final_temperature_K"],
        slip_shear=state.slip.astype(np.float32),
        dislocation_density_m2=rho.astype(np.float32),
        dislocation_energy_J_m3=energy.astype(np.float32),
        von_mises_Pa=von_mises(state).astype(np.float32),
        rho_plus_m2=state.rho_plus.astype(np.float32),
        rho_minus_m2=state.rho_minus.astype(np.float32),
        yield_upper_lower_omitted=np.array(OMISSION),
        plane_index=np.int16(z_index),
    )


if __name__ == "__main__":
    main()

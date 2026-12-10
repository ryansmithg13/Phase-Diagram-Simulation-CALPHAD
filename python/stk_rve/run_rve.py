"""Build one Voronoi austenite RVE and transform it on four thermal paths."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from cooling import PHASE_NAMES, Microstructure, cool, schedules  # noqa: E402
from driving import (  # noqa: E402
    ENERGY_NOTE,
    YIELD_OMISSION,
    yield_note_for,
    carbon_potential,
    diffusion_driving_force,
    energy_driving_force,
    load_driving_grid,
)
from fields import euler_bunge, nye_tensor, orientation_matrices  # noqa: E402
from grains import mean_lineal_intercept, voronoi_and_relax  # noqa: E402
from render import comparison, panel, render_view, stacked_bars  # noqa: E402
from thermo import load_thermo, weight_percent_carbon  # noqa: E402

ROOT = HERE.parents[1]
THERMO = ROOT / "matlab" / "examples" / "stk_thermo_fe04c.csv"
DRIVING = ROOT / "matlab" / "examples" / "stk_driving_force_fe04c.csv"
OUT = ROOT / "matlab" / "examples" / "rve"
N = 36
N_GRAINS = 14
LENGTH_M = 90e-6
SEED = 1050
FINAL_K = 300.0
TITLES = {
    "slow": "slow cool, 0.05 K/s",
    "medium": "medium rate, 1 K/s",
    "fast": "fast quench, 500 K/s",
    "oil_quench_hold": "oil quench and hold",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    table = load_thermo(str(THERMO))
    grid = load_driving_grid(str(DRIVING))
    _check_grid(grid, table)
    print(f"Fe-0.40C  x_C={table.x_alloy:.5f}  Ae1={table.ae1:.0f} K  Ae3={table.ae3:.0f} K")
    label, orientations = voronoi_and_relax(N, N_GRAINS, SEED)
    intercept = mean_lineal_intercept(label, LENGTH_M)
    print(f"Austenite grains: {len(np.unique(label))}, mean intercept {intercept * 1e6:.1f} um")
    austenite = Microstructure.from_austenite(label, orientations, LENGTH_M, table.x_alloy, 1180.0)
    paths = schedules(table)
    hold = float(paths.pop("hold_K"))
    print(f"Oil quench-and-hold: 30 K/s to {hold:.0f} K, hold 60 s, then 30 K/s to 300 K")
    frames = []
    azimuth = 22.0

    def remember(temperature, micro, force=False):
        nonlocal azimuth
        targets = {1180, 1100, 1040, 1000, 960, 920, 880, 840, 780, 720, 640, 560, 480, 400, 300}
        near = any(abs(temperature - target) <= 8 for target in targets)
        if not (force or near):
            return
        frames.append((micro.phase.copy(), micro.parent.copy(), azimuth, temperature))
        azimuth += 3.0

    remember(1180.0, austenite, force=True)
    results = {}
    for name, schedule in paths.items():
        print(f"Cooling: {name}")
        micro = austenite.copy()
        recorder = (lambda temperature, current: remember(temperature, current)) if name == "slow" else None
        cool(micro, table, schedule, record=recorder)
        results[name] = micro
        _report(name, micro)
        _save(name, micro, table, grid, hold)
        picture = panel(
            micro.phase,
            micro.parent,
            28.0,
            f"Fe-0.40C {TITLES[name]}  final at 300 K",
        )
        picture.save(OUT / f"final_{name}.png")
    _write_gif(frames)
    _write_summary(results, hold)
    _check(results, table, grid)
    print(f"Wrote {OUT}")
    print(f"Yield strength: {YIELD_OMISSION}")


def _report(name: str, micro: Microstructure) -> None:
    fractions = micro.fractions()
    parts = ", ".join(f"{key} {value:.3f}" for key, value in fractions.items() if value > 0.005)
    carbon = float(np.mean(micro.x_carbon))
    print(f"  {parts}")
    print(f"  mean carbon {carbon:.5f}  retained-austenite carbon {_phase_carbon(micro, 6):.5f}")


def _phase_carbon(micro: Microstructure, phase_id: int) -> float:
    mask = micro.phase == phase_id
    if not np.any(mask):
        return float("nan")
    return float(np.mean(micro.x_carbon[mask]))


def _save(name: str, micro: Microstructure, table, grid, hold: float, tag: str | None = None, yield_note: str | None = None) -> None:
    spacing = micro.length_m / micro.phase.shape[0]
    matrices = orientation_matrices(micro).astype(np.float32)
    euler = euler_bunge(matrices)
    nye = nye_tensor(matrices.astype(np.float64), spacing)
    energy = energy_driving_force(grid, micro.formed_at, micro.x_carbon)
    mu = carbon_potential(grid, micro.phase, FINAL_K, micro.x_carbon)
    diffusion = diffusion_driving_force(mu, spacing)
    note = YIELD_OMISSION if yield_note is None else yield_note
    np.savez_compressed(
        OUT / (f"rve_{tag}_{name}.npz" if tag else f"rve_{name}.npz"),
        phase=micro.phase,
        parent_austenite=micro.parent,
        packet=micro.packet,
        variant=micro.variant,
        x_carbon=micro.x_carbon,
        formed_at_K=micro.formed_at,
        energy_driving_force_J_mol=energy,
        mu_C_J_mol=mu,
        diffusion_driving_force_J_mol_m=diffusion,
        euler_bunge_rad=euler,
        orientation_matrix=matrices,
        nye_per_m=nye,
        length_m=np.float64(micro.length_m),
        x_alloy=np.float64(table.x_alloy),
        ae1_K=np.float64(table.ae1),
        ae3_K=np.float64(table.ae3),
        spacing_m=np.float64(spacing),
        final_temperature_K=np.float64(FINAL_K),
        oil_hold_K=np.float64(hold),
        weight_percent_C=np.float64(weight_percent_carbon(float(table.x_alloy))),
        energy_driving_force_note=np.array(ENERGY_NOTE),
        yield_strength_omitted=np.array(note),
    )


def _write_gif(frames, caption: str = "Fe-0.40C slow cool", filename: str = "slow_cool.gif") -> None:
    from PIL import ImageDraw

    images = []
    for phase, parent, azimuth, temperature in frames:
        view = render_view(phase, parent, azimuth, 18.0, 340)
        elapsed = (1180.0 - temperature) / 0.05
        draw = ImageDraw.Draw(view)
        draw.rectangle((0, 0, view.width, 22), fill=(18, 18, 20))
        draw.text(
            (8, 4),
            f"{caption}   {temperature:.0f} K   t = {elapsed:.0f} s",
            fill=(240, 240, 240),
        )
        images.append(view)
    path = OUT / filename
    images[0].save(
        path,
        save_all=True,
        append_images=images[1:],
        duration=160,
        loop=0,
    )
    print(f"GIF frames: {len(images)}  azimuth step 3 deg  temperatures: " +
          ", ".join(f"{frame[3]:.0f}" for frame in frames))


def _write_summary(results: dict, hold: float, title: str = "Fe-0.40C", tag: str | None = None, yield_note: str | None = None) -> None:
    order = ("slow", "medium", "fast", "oil_quench_hold")
    items = [
        (results[name].phase, results[name].parent, TITLES[name])
        for name in order
    ]
    comparison(items, f"{title} final microstructures").save(
        OUT / (f"comparison_{tag}.png" if tag else "comparison_microstructures.png")
    )
    fraction_rows = []
    for name in order:
        counts = {
            phase_id: float(np.count_nonzero(results[name].phase == phase_id) / results[name].phase.size)
            for phase_id in PHASE_NAMES
        }
        fraction_rows.append(counts)
    labels = [
        "slow 0.05 K/s",
        "medium 1 K/s",
        "fast 500 K/s",
        f"oil hold {hold:.0f} K",
    ]
    stacked_bars(fraction_rows, labels, f"{title} phase fractions versus cooling path").save(
        OUT / (f"phase_fractions_{tag}.png" if tag else "phase_fractions.png")
    )
    manifest = {
        "purpose": "Voxel fields for a later level-set mechanical homogenization.",
        "alloy": title,
        "files": [f"rve_{tag}_{name}.npz" if tag else f"rve_{name}.npz" for name in order],
        "grid_voxels": N,
        "length_m": LENGTH_M,
        "phase_ids": {str(key): value for key, value in PHASE_NAMES.items()},
        "arrays": {
            "phase": "uint8 phase id",
            "x_carbon": "carbon atom fraction",
            "energy_driving_force_J_mol": ENERGY_NOTE,
            "mu_C_J_mol": "carbon chemical potential of the voxel phase at 300 K",
            "diffusion_driving_force_J_mol_m": "periodic central gradient of mu_C, shape (N,N,N,3), J mol^-1 m^-1",
            "nye_per_m": "geometric Nye tensor, shape (N,N,N,3,3), 1/m",
            "orientation_matrix": "crystal orientation, shape (N,N,N,3,3)",
            "euler_bunge_rad": "Bunge angles in radians",
        },
        "yield_strength": YIELD_OMISSION if yield_note is None else yield_note,
        "pearlite_potential": "bcc carbon potential at the colony-average carbon",
    }
    manifest_name = f"levelset_fields_{tag}.json" if tag else "levelset_fields.json"
    (OUT / manifest_name).write_text(json.dumps(manifest, indent=2) + "\n")


def _check_grid(grid, table, thermo_path: Path | None = None) -> None:
    reference = None
    with (THERMO if thermo_path is None else thermo_path).open(newline="") as handle:
        import csv
        for row in csv.DictReader(handle):
            if abs(float(row["T_K"]) - 900.0) < 1e-6:
                reference = float(row["dG_diffusionless"])
                break
    if reference is None:
        raise SystemExit("Thermo table has no 900 K row.")
    sampled = float(energy_driving_force(grid, np.array(900.0), np.array(table.x_alloy)))
    if abs(sampled - reference) > 5.0:
        raise SystemExit(f"Driving-force grid disagrees with the thermo table at 900 K: {sampled} vs {reference}")


def _check(results: dict, table, grid, require_oil_ferrite: bool = True) -> None:
    slow = results["slow"].fractions()
    fast = results["fast"].fractions()
    oil = results["oil_quench_hold"]
    slow_diffusional = slow["allotriomorphic_ferrite"] + slow["pearlite"] + slow["widmanstatten_ferrite"] + slow["proeutectoid_cementite"]
    fast_diffusional = fast["allotriomorphic_ferrite"] + fast["pearlite"] + fast["widmanstatten_ferrite"] + fast["proeutectoid_cementite"]
    if slow_diffusional <= fast_diffusional:
        raise SystemExit("Slow cooling did not form more diffusional product than the fast quench.")
    if fast["martensite"] <= slow["martensite"]:
        raise SystemExit("Fast quench did not retain more martensite than slow cooling.")
    if len(np.unique(results["slow"].parent)) < 8:
        raise SystemExit("Voronoi relaxation collapsed the austenite grain structure.")
    oil_ferrite = float(np.count_nonzero(np.isin(oil.phase, (1, 2))) / oil.phase.size)
    fast_ferrite = fast["allotriomorphic_ferrite"] + fast["widmanstatten_ferrite"]
    if require_oil_ferrite and oil_ferrite <= fast_ferrite:
        raise SystemExit("Oil quench-and-hold did not form more ferrite than the fast quench.")
    for name, micro in results.items():
        mean_carbon = float(np.mean(micro.x_carbon))
        if abs(mean_carbon - table.x_alloy) / table.x_alloy > 0.02:
            raise SystemExit(f"{name} carbon drifted to {mean_carbon}")
        if not np.all(np.isfinite(micro.x_carbon)):
            raise SystemExit(f"{name} has a non-finite composition")
        energy = energy_driving_force(grid, micro.formed_at, micro.x_carbon)
        mu = carbon_potential(grid, micro.phase, FINAL_K, micro.x_carbon)
        diffusion = diffusion_driving_force(mu, micro.length_m / micro.phase.shape[0])
        nye = nye_tensor(orientation_matrices(micro), micro.length_m / micro.phase.shape[0])
        if energy.shape != micro.phase.shape or not np.all(np.isfinite(energy)):
            raise SystemExit(f"{name} energy driving force is not a finite voxel field")
        if diffusion.shape != micro.phase.shape + (3,) or not np.all(np.isfinite(diffusion)):
            raise SystemExit(f"{name} diffusion driving force is not a finite 3-vector field")
        if nye.shape != micro.phase.shape + (3, 3) or not np.all(np.isfinite(nye)):
            raise SystemExit(f"{name} Nye tensor is not a finite 3x3 field")
        if np.count_nonzero(micro.phase == 0):
            raise SystemExit(f"{name} still contains untransformed austenite")
    slow_phases = sum(value > 0.01 for value in slow.values())
    slow_gradient = float(np.mean(np.abs(diffusion_driving_force(
        carbon_potential(grid, results["slow"].phase, FINAL_K, results["slow"].x_carbon),
        results["slow"].length_m / N,
    ))))
    if slow_phases > 1 and slow_gradient <= 0.0:
        raise SystemExit("Slow-cool diffusion driving force is identically zero across a multiphase RVE.")
    retained = oil.phase == 6
    if np.any(retained) and oil.fractions()["proeutectoid_cementite"] < 0.01:
        enriched = float(np.mean(oil.x_carbon[retained]))
        if enriched + 1e-5 < table.x_alloy:
            raise SystemExit("Oil quench-and-hold austenite is not carbon-enriched.")
    print("RVE checks passed")


def _has_ferrite_austenite(table) -> bool:
    for phase_name, fraction in zip(table.phases, table.f_alpha):
        if "FCC" in phase_name and "BCC" in phase_name and "CEMENTITE" not in phase_name and fraction > 0.05:
            return True
    return False


def run_alloy(tag: str, title: str, thermo_name: str, proeutectoid_cementite: bool = False) -> None:
    """Same Voronoi RVE and four paths, written under filenames that include tag."""
    thermo_path = ROOT / "matlab" / "examples" / thermo_name
    table = load_thermo(str(thermo_path))
    grid = load_driving_grid(str(DRIVING))
    _check_grid(grid, table, thermo_path)
    weight = weight_percent_carbon(float(table.x_alloy))
    print(f"{title}  x_C={table.x_alloy:.8f}  {weight:.4f} wt% C  Ae1={table.ae1:.0f} K  Ae3={table.ae3:.0f} K")
    label, orientations = voronoi_and_relax(N, N_GRAINS, SEED)
    intercept = mean_lineal_intercept(label, LENGTH_M)
    print(f"Austenite grains: {len(np.unique(label))}, mean intercept {intercept * 1e6:.1f} um")
    austenite = Microstructure.from_austenite(label, orientations, LENGTH_M, table.x_alloy, 1180.0)
    if proeutectoid_cementite:
        # Mean intercept of a sphere is 4R/3, so R = 3/4 of the measured intercept.
        austenite.proeutectoid_cementite = True
        austenite.grain_radius_m = 0.75 * intercept
        print(f"Proeutectoid cementite shell, spherical radius {austenite.grain_radius_m * 1e6:.1f} um")
    paths = schedules(table)
    hold = float(paths.pop("hold_K"))
    print(f"Oil quench-and-hold: 30 K/s to {hold:.0f} K, hold 60 s, then 30 K/s to 300 K")
    frames = []
    azimuth = 22.0

    def remember(temperature, micro, force=False):
        nonlocal azimuth
        targets = {1180, 1100, 1040, 1000, 960, 920, 880, 840, 780, 720, 640, 560, 480, 400, 300}
        near = any(abs(temperature - target) <= 8 for target in targets)
        if not (force or near):
            return
        frames.append((micro.phase.copy(), micro.parent.copy(), azimuth, temperature))
        azimuth += 3.0

    remember(1180.0, austenite, force=True)
    results = {}
    note = yield_note_for(weight)
    for name, schedule in paths.items():
        print(f"Cooling: {name}")
        micro = austenite.copy()
        recorder = (lambda temperature, current: remember(temperature, current)) if name == "slow" else None
        cool(micro, table, schedule, record=recorder)
        results[name] = micro
        _report(name, micro)
        _save(name, micro, table, grid, hold, tag=tag, yield_note=note)
        picture = panel(
            micro.phase,
            micro.parent,
            28.0,
            f"{title} {TITLES[name]}  final at 300 K",
        )
        picture.save(OUT / f"final_{tag}_{name}.png")
    _write_gif(frames, caption=f"{title} slow cool", filename=f"slow_cool_{tag}.gif")
    _write_summary(results, hold, title=title, tag=tag, yield_note=note)
    _check(results, table, grid, require_oil_ferrite=_has_ferrite_austenite(table))
    print(f"Wrote {tag} under {OUT}")


def run_extra() -> None:
    run_alloy("fe_eutectoid", "Fe-0.766C eutectoid", "stk_thermo_fe_eutectoid.csv")
    run_alloy("fe_1p10c", "Fe-1.10C hypereutectoid", "stk_thermo_fe_1p10c.csv", proeutectoid_cementite=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--extra":
        run_extra()
    elif len(sys.argv) > 1 and sys.argv[1] == "--fe-1p10c":
        run_alloy(
            "fe_1p10c",
            "Fe-1.10C hypereutectoid",
            "stk_thermo_fe_1p10c.csv",
            proeutectoid_cementite=True,
        )
    else:
        main()

"""Build one austenite RVE and transform it on five thermal paths."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from cooling import Microstructure, cool, schedules  # noqa: E402
from fields import euler_bunge, nye_tensor, orientation_matrices  # noqa: E402
from grains import mean_lineal_intercept, nucleate_and_relax  # noqa: E402
from render import panel, render_view  # noqa: E402
from thermo import load_thermo  # noqa: E402

ROOT = HERE.parents[1]
THERMO = ROOT / "matlab" / "examples" / "stk_thermo_fe04c.csv"
OUT = ROOT / "matlab" / "examples" / "rve"
N = 36
N_GRAINS = 14
LENGTH_M = 90e-6
SEED = 1050


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    table = load_thermo(str(THERMO))
    print(f"Fe-0.40C  x_C={table.x_alloy:.5f}  Ae1={table.ae1:.0f} K  Ae3={table.ae3:.0f} K")
    label, orientations = nucleate_and_relax(N, N_GRAINS, SEED)
    intercept = mean_lineal_intercept(label, LENGTH_M)
    print(f"Austenite grains: {len(np.unique(label))}, mean intercept {intercept * 1e6:.1f} um")
    austenite = Microstructure.from_austenite(label, orientations, LENGTH_M, table.x_alloy, 1180.0)
    paths = schedules(table)
    hold = paths.pop("hold_K")
    print(f"Quench-and-partition hold: {hold:.0f} K for 60 s")
    frames = []
    azimuth = 22.0

    def remember(temperature, micro, force=False):
        nonlocal azimuth
        targets = {1180, 1100, 1040, 1000, 960, 920, 880, 840, 780, 720, 640, 560, 480, 400, 300}
        near = any(abs(temperature - target) <= 8 for target in targets)
        if not (force or near):
            return
        frames.append((micro.phase.copy(), micro.parent.copy(), azimuth, temperature))
        azimuth += 4.0

    remember(1180.0, austenite, force=True)
    results = {}
    for name, schedule in paths.items():
        print(f"Cooling: {name}")
        micro = austenite.copy()
        recorder = (lambda temperature, current: remember(temperature, current)) if name == "slow" else None
        cool(micro, table, schedule, record=recorder)
        results[name] = micro
        _report(name, micro)
        _save(name, micro, table)
        picture = panel(
            micro.phase,
            micro.parent,
            28.0,
            f"Fe-0.40C {name.replace('_', ' ')}  final at 300 K",
        )
        picture.save(OUT / f"final_{name}.png")
    _write_gif(frames)
    _check(results, table)
    print(f"Wrote {OUT}")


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


def _save(name: str, micro: Microstructure, table) -> None:
    spacing = micro.length_m / micro.phase.shape[0]
    matrices = orientation_matrices(micro)
    euler = euler_bunge(matrices)
    nye = nye_tensor(matrices, spacing)
    np.savez_compressed(
        OUT / f"rve_{name}.npz",
        phase=micro.phase,
        parent_austenite=micro.parent,
        packet=micro.packet,
        variant=micro.variant,
        x_carbon=micro.x_carbon,
        formed_at_K=micro.formed_at,
        euler_bunge_rad=euler,
        nye_per_m=nye,
        length_m=micro.length_m,
        x_alloy=table.x_alloy,
        ae1_K=table.ae1,
        ae3_K=table.ae3,
        spacing_m=spacing,
    )


def _write_gif(frames) -> None:
    images = []
    for phase, parent, azimuth, temperature in frames:
        view = render_view(phase, parent, azimuth, 18.0, 340)
        images.append(view)
    path = OUT / "slow_cool.gif"
    images[0].save(
        path,
        save_all=True,
        append_images=images[1:],
        duration=140,
        loop=0,
    )
    print(f"GIF frames: {len(images)}  azimuth step 4 deg  times: " +
          ", ".join(f"{frame[3]:.0f}" for frame in frames))


def _check(results: dict, table) -> None:
    slow = results["slow"].fractions()
    fast = results["fast"].fractions()
    qp = results["quench_partition"]
    slow_diffusional = slow["allotriomorphic_ferrite"] + slow["pearlite"] + slow["widmanstatten_ferrite"]
    fast_martensite = fast["martensite"]
    if slow_diffusional <= fast["allotriomorphic_ferrite"] + fast["pearlite"]:
        raise SystemExit("Slow cooling did not form more diffusional product than the fast quench.")
    if fast_martensite <= slow["martensite"]:
        raise SystemExit("Fast quench did not retain more martensite than slow cooling.")
    for name, micro in results.items():
        mean_carbon = float(np.mean(micro.x_carbon))
        if abs(mean_carbon - table.x_alloy) / table.x_alloy > 0.02:
            raise SystemExit(f"{name} carbon drifted to {mean_carbon}")
        if not np.all(np.isfinite(micro.x_carbon)):
            raise SystemExit(f"{name} has a non-finite composition")
    retained = qp.phase == 6
    if np.any(retained):
        enriched = float(np.mean(qp.x_carbon[retained]))
        if enriched + 1e-5 < table.x_alloy:
            raise SystemExit("Quench-and-partition austenite is not carbon-enriched.")
    print("RVE checks passed")


if __name__ == "__main__":
    main()

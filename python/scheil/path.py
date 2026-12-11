"""Scheil solidification on assessed liquid-solid tie-lines.

Fast diffusion in the liquid is the mixing term. Diffusion in the solid is
the Scheil limit of none: the assessed solid diffusivity is stored and the
solid flux is set to zero. Interface compositions are the tie-line.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from mixing import LiquidMixer

ATOMIC_MASS_C = 12.011
ATOMIC_MASS_FE = 55.845


def mole_fraction_carbon(weight_percent: float) -> float:
    weight = weight_percent / 100.0
    n_carbon = weight / ATOMIC_MASS_C
    n_iron = (1.0 - weight) / ATOMIC_MASS_FE
    return n_carbon / (n_carbon + n_iron)


def weight_percent_carbon(x_carbon) -> np.ndarray:
    """Weight percent from the same atomic weights used for the alloy."""
    x_carbon = np.asarray(x_carbon, dtype=float)
    mass = x_carbon * ATOMIC_MASS_C + (1.0 - x_carbon) * ATOMIC_MASS_FE
    return 100.0 * x_carbon * ATOMIC_MASS_C / mass


@dataclass
class ScheilRecord:
    temperature: float
    solid_fraction: float
    x_liquid: float
    x_solid: float
    phase: str
    dG_partitionless: float
    diffusivity_solid: float


def load_liquid_ties(path: str) -> list[dict]:
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            phase_left = row["phase_left"]
            phase_right = row["phase_right"]
            if phase_left == "LIQUID":
                solid = phase_right
                x_liquid = float(row["x_left"])
                x_solid = float(row["x_right"])
            elif phase_right == "LIQUID":
                solid = phase_left
                x_liquid = float(row["x_right"])
                x_solid = float(row["x_left"])
            else:
                continue
            if solid not in ("BCC_A2", "FCC_A1"):
                continue
            rows.append({
                "T": float(row["T_K"]),
                "phase": solid,
                "x_liquid": x_liquid,
                "x_solid": x_solid,
                "dG": _float_or_nan(row["dG_partitionless"]),
                "D": _float_or_nan(row["D_solid"]),
            })
    return rows


def load_invariants(path: str) -> list[dict]:
    found = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            found.append({
                "T": float(row["T_K"]),
                "kind": row["kind"],
                "name": row["name"],
                "x": (float(row["x1"]), float(row["x2"]), float(row["x3"])),
                "gap": float(row["gap_J_mol"]),
            })
    return found


def solidify(ties: list[dict], invariants: list[dict], x_alloy: float, mixer: LiquidMixer) -> list[ScheilRecord]:
    """Cool from the liquidus to the eutectic, leaving the last liquid in place."""
    peritectic = _one(invariants, "peritectic", "LIQUID")
    eutectic = _one(invariants, "eutectic", "LIQUID")
    # Composition order from binary_invariants: bcc, fcc, liquid.
    bcc = _curve(ties, "BCC_A2")
    fcc = _curve(ties, "FCC_A1")
    bcc = [point for point in bcc if point["T"] >= peritectic["T"] - 1e-6]
    bcc.append({
        "T": peritectic["T"],
        "phase": "BCC_A2",
        "x_liquid": peritectic["x"][2],
        "x_solid": peritectic["x"][0],
        "dG": _nearest(bcc, peritectic["T"], "dG"),
        "D": _nearest(bcc, peritectic["T"], "D"),
    })
    fcc = [point for point in fcc if point["T"] <= peritectic["T"] + 1e-6]
    fcc.append({
        "T": peritectic["T"],
        "phase": "FCC_A1",
        "x_liquid": peritectic["x"][2],
        "x_solid": peritectic["x"][1],
        "dG": _nearest(fcc, peritectic["T"], "dG"),
        "D": _nearest(fcc, peritectic["T"], "D"),
    })
    fcc.append({
        "T": eutectic["T"],
        "phase": "FCC_A1",
        "x_liquid": eutectic["x"][1],
        "x_solid": eutectic["x"][0],
        "dG": _nearest(fcc, eutectic["T"], "dG"),
        "D": _nearest(fcc, eutectic["T"], "D"),
    })
    primary = _sorted_unique(bcc)
    secondary = _sorted_unique(fcc)
    liquidus = _at_composition(primary, x_alloy)
    schedule = [point for point in primary if point["T"] <= liquidus["T"] + 1e-9]
    schedule.append(liquidus)
    schedule += [point for point in secondary if point["T"] < peritectic["T"] - 1e-6]
    schedule = _densify(sorted(schedule, key=lambda point: point["T"]))
    schedule = sorted(schedule, key=lambda point: -point["T"])
    # The first record is the liquidus: no solid yet, liquid still uniform.
    x_liquid = x_alloy
    solid_fraction = 0.0
    records = [ScheilRecord(
        temperature=liquidus["T"],
        solid_fraction=0.0,
        x_liquid=x_alloy,
        x_solid=liquidus["x_solid"],
        phase=liquidus["phase"],
        dG_partitionless=liquidus["dG"],
        diffusivity_solid=liquidus["D"],
    )]
    for point in schedule:
        if point["T"] >= records[-1].temperature - 1e-9:
            continue
        x_solid = point["x_solid"]
        x_next = point["x_liquid"]
        if x_next <= x_liquid or x_next <= x_solid:
            continue
        remaining = (1.0 - solid_fraction) * (x_liquid - x_solid) / (x_next - x_solid)
        remaining = float(np.clip(remaining, 0.0, 1.0 - solid_fraction))
        solid_fraction = 1.0 - remaining
        x_liquid = x_next
        # One liquid composition. The mixer is the Scheil average; with a
        # single liquid value it stays at the liquidus composition.
        mixed = mixer.mix(np.array([x_liquid]), np.array([True]))
        x_liquid = float(mixed[0])
        records.append(ScheilRecord(
            temperature=point["T"],
            solid_fraction=solid_fraction,
            x_liquid=x_liquid,
            x_solid=x_solid,
            phase=point["phase"],
            dG_partitionless=point["dG"],
            diffusivity_solid=point["D"],
        ))
    _check_conservation(records, x_alloy)
    return records


def solid_diffusion_increment(diffusivity: float, laplacian: float) -> float:
    """Scheil sets solid diffusion to zero. `diffusivity` is the assessed D."""
    del diffusivity, laplacian
    return 0.0


def _check_conservation(records: list[ScheilRecord], x_alloy: float) -> None:
    frozen = 0.0
    previous = 0.0
    for record in records[1:]:
        df = record.solid_fraction - previous
        frozen += df * record.x_solid
        previous = record.solid_fraction
    liquid = (1.0 - records[-1].solid_fraction) * records[-1].x_liquid
    total = frozen + liquid
    if abs(total - x_alloy) / x_alloy > 0.02:
        raise RuntimeError(f"Scheil carbon drifted to {total}, alloy is {x_alloy}")


def _curve(ties: list[dict], phase: str) -> list[dict]:
    return [dict(row) for row in ties if row["phase"] == phase]


def _sorted_unique(points: list[dict]) -> list[dict]:
    points = sorted(points, key=lambda point: point["T"])
    kept = []
    for point in points:
        if kept and abs(kept[-1]["T"] - point["T"]) < 1e-6:
            kept[-1] = point
        else:
            kept.append(point)
    return kept


def _at_composition(points: list[dict], x_liquid: float) -> dict:
    ordered = sorted(points, key=lambda point: point["x_liquid"])
    xs = [point["x_liquid"] for point in ordered]
    if x_liquid <= xs[0] or x_liquid >= xs[-1]:
        raise RuntimeError(f"Alloy carbon {x_liquid} is outside the {ordered[0]['phase']} liquidus.")
    for left, right in zip(ordered, ordered[1:]):
        if left["x_liquid"] <= x_liquid <= right["x_liquid"]:
            span = right["x_liquid"] - left["x_liquid"]
            weight = 0.0 if span == 0.0 else (x_liquid - left["x_liquid"]) / span
            return {
                "T": left["T"] + weight * (right["T"] - left["T"]),
                "phase": left["phase"],
                "x_liquid": x_liquid,
                "x_solid": left["x_solid"] + weight * (right["x_solid"] - left["x_solid"]),
                "dG": left["dG"] + weight * (right["dG"] - left["dG"]),
                "D": left["D"] + weight * (right["D"] - left["D"]),
            }
    raise RuntimeError("No liquidus bracket.")


def _densify(points: list[dict], step: float = 1.0) -> list[dict]:
    """One-kelvin samples along each phase, without blending across the peritectic."""
    if not points:
        return []
    dense = [points[0]]
    for left, right in zip(points, points[1:]):
        if left["phase"] != right["phase"] or right["T"] <= left["T"]:
            dense.append(right)
            continue
        count = max(int(round((right["T"] - left["T"]) / step)), 1)
        for index in range(1, count):
            dense.append(_blend(left, right, index / count))
        dense.append(right)
    return dense


def _blend(left: dict, right: dict, weight: float) -> dict:
    def mix(key: str) -> float:
        a = float(left[key])
        b = float(right[key])
        if not np.isfinite(a) or not np.isfinite(b):
            return float("nan")
        return a + weight * (b - a)
    return {
        "T": mix("T"),
        "phase": left["phase"],
        "x_liquid": mix("x_liquid"),
        "x_solid": mix("x_solid"),
        "dG": mix("dG"),
        "D": mix("D"),
    }


def _nearest(points: list[dict], temperature: float, key: str) -> float:
    if not points:
        return float("nan")
    nearest = min(points, key=lambda point: abs(point["T"] - temperature))
    return float(nearest[key])


def _one(invariants: list[dict], kind: str, token: str) -> dict:
    matches = [item for item in invariants if item["kind"] == kind and token in item["name"]]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one {kind} involving {token}, found {len(matches)}.")
    return matches[0]


def _float_or_nan(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return float("nan")

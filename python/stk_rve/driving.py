"""Per-voxel CALPHAD energy and diffusion driving forces.

The energy driving force is G_bcc - G_fcc at the voxel carbon content and
the temperature at which that voxel's phase was set. Negative means bcc has
the lower molar Gibbs energy. The table is the grid written by
matlab/export_stk_driving_force.m from the assessed Fe-C database.

The diffusion driving force is the gradient of the carbon chemical potential
of the voxel's phase at the finished temperature. That potential is
calphad.diffusion.carbon_potential, the same mu whose gradient enters the
DICTRA flux J = -M * y * (1-y) * d(mu)/dz. Pearlite is stored as one voxel
of colony-average carbon, and cementite has no interstitial-solution
potential in that routine, so a pearlite voxel uses the bcc potential.

Yield strength is not stored. Speich and Warlimont, J. Iron Steel Inst. 206
(1968) 385, as printed by Krauss, Mater. Sci. Eng. A 273-275 (1999) 40-57,
equation (2), give sigma_0.2 (MPa) = 413 + 1720 * (wt% C)**0.5 for Fe-C
martensite. Marder, PhD thesis, Lehigh University, 1968, states that this
fit covers 0.004-0.18 wt% C. This RVE is 0.40 wt% C, and Krauss notes that
above about 0.2 wt% C carbon is no longer fully segregated to dislocations,
so the low-carbon fit does not apply. Hall-Petch coefficients were not used:
the readable Bhadeshia notes give k only as a range, and they state that the
pile-up form does not apply to martensite, bainite, or Widmanstatten plates.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from cooling import BAINITE, FERRITE, MARTENSITE, PEARLITE, WIDMANSTATTEN

ENERGY_NOTE = (
    "G_bcc - G_fcc in J/mol at the voxel carbon content and the temperature "
    "at which that voxel's phase was set. Negative means bcc has the lower "
    "molar Gibbs energy. Pearlite stores the colony-average carbon, so this "
    "entry is the diffusionless gap at that average, not the ferrite-cementite "
    "common-tangent gap. The cementite tangent search in the assessed table "
    "did not return a root."
)

def yield_note_for(weight_percent: float) -> str:
    """Speich-Warlimont does not cover this carbon level, so no yield is stored."""
    return (
        "Omitted. Speich and Warlimont, J. Iron Steel Inst. 206 (1968) 385, "
        "as printed by Krauss, Mater. Sci. Eng. A 273-275 (1999) 40-57, eq. (2), "
        "give the 0.2% proof stress of Fe-C martensite as "
        "413 + 1720*(wt% C)**0.5 MPa. Marder (PhD thesis, Lehigh, 1968) limits "
        "that fit to 0.004-0.18 wt% C. "
        f"This alloy is {weight_percent:.3f} wt% C, outside that range, "
        "and Krauss notes that above about 0.2 wt% C the carbon is no "
        "longer fully segregated to dislocations. No other published yield "
        "equation with constants that could be read covers this binary, "
        "so the number is not stored."
    )


YIELD_OMISSION = (
    "Omitted. Speich and Warlimont, J. Iron Steel Inst. 206 (1968) 385, "
    "as printed by Krauss, Mater. Sci. Eng. A 273-275 (1999) 40-57, eq. (2), "
    "give the 0.2% proof stress of Fe-C martensite as "
    "413 + 1720*(wt% C)**0.5 MPa. Marder (PhD thesis, Lehigh, 1968) limits "
    "that fit to 0.004-0.18 wt% C. This alloy is 0.40 wt% C, outside that "
    "range, and Krauss notes that above about 0.2 wt% C the carbon is no "
    "longer fully segregated to dislocations. No other published yield "
    "equation with constants that could be read covers this binary at "
    "0.40 wt% C, so the number is not stored."
)


@dataclass
class DrivingGrid:
    temperature: np.ndarray
    x_carbon: np.ndarray
    dG: np.ndarray
    mu_fcc: np.ndarray
    mu_bcc: np.ndarray


def load_driving_grid(path: str) -> DrivingGrid:
    rows = np.genfromtxt(path, delimiter=",", names=True)
    temperature = np.unique(rows["T_K"])
    composition = np.unique(rows["x_C"])
    dG = np.empty((temperature.size, composition.size))
    mu_fcc = np.empty_like(dG)
    mu_bcc = np.empty_like(dG)
    t_index = {float(value): i for i, value in enumerate(temperature)}
    x_index = {float(value): i for i, value in enumerate(composition)}
    for row in rows:
        i = t_index[float(row["T_K"])]
        j = x_index[float(row["x_C"])]
        dG[i, j] = row["dG_J_mol"]
        mu_fcc[i, j] = row["mu_fcc"]
        mu_bcc[i, j] = row["mu_bcc"]
    if not np.all(np.isfinite(dG)) or not np.all(np.isfinite(mu_fcc)) or not np.all(np.isfinite(mu_bcc)):
        raise RuntimeError("Driving-force grid has a non-finite entry.")
    return DrivingGrid(temperature, composition, dG, mu_fcc, mu_bcc)


def energy_driving_force(grid: DrivingGrid, temperature: np.ndarray, x_carbon: np.ndarray) -> np.ndarray:
    """G_bcc - G_fcc, J/mol, at each voxel's carbon and formation temperature."""
    return _sample(grid.temperature, grid.x_carbon, grid.dG, temperature, x_carbon)


def carbon_potential(grid: DrivingGrid, phase: np.ndarray, temperature: float, x_carbon: np.ndarray) -> np.ndarray:
    """Carbon chemical potential, J/mol, of the phase that occupies the voxel."""
    bcc = np.isin(phase, (FERRITE, WIDMANSTATTEN, BAINITE, PEARLITE, MARTENSITE))
    temperature_field = np.full(x_carbon.shape, float(temperature))
    mu_fcc = _sample(grid.temperature, grid.x_carbon, grid.mu_fcc, temperature_field, x_carbon)
    mu_bcc = _sample(grid.temperature, grid.x_carbon, grid.mu_bcc, temperature_field, x_carbon)
    return np.where(bcc, mu_bcc, mu_fcc).astype(np.float32)


def diffusion_driving_force(mu: np.ndarray, spacing_m: float) -> np.ndarray:
    """Periodic central difference of mu, in J mol^-1 m^-1, shape (..., 3)."""
    gradient = np.empty(mu.shape + (3,), dtype=np.float32)
    for axis in range(3):
        forward = np.roll(mu, -1, axis=axis)
        backward = np.roll(mu, 1, axis=axis)
        gradient[..., axis] = (forward - backward) / (2.0 * spacing_m)
    return gradient


def _sample(grid_T, grid_x, values, temperature, x_carbon) -> np.ndarray:
    temperature = np.clip(np.asarray(temperature, dtype=float), grid_T[0], grid_T[-1])
    x_carbon = np.clip(np.asarray(x_carbon, dtype=float), grid_x[0], grid_x[-1])
    iT = np.clip(np.searchsorted(grid_T, temperature, side="right") - 1, 0, grid_T.size - 2)
    ix = np.clip(np.searchsorted(grid_x, x_carbon, side="right") - 1, 0, grid_x.size - 2)
    t1 = grid_T[iT]
    t2 = grid_T[iT + 1]
    x1 = grid_x[ix]
    x2 = grid_x[ix + 1]
    wt = (temperature - t1) / np.maximum(t2 - t1, 1e-9)
    wx = (x_carbon - x1) / np.maximum(x2 - x1, 1e-12)
    v00 = values[iT, ix]
    v01 = values[iT, ix + 1]
    v10 = values[iT + 1, ix]
    v11 = values[iT + 1, ix + 1]
    return ((1.0 - wt) * ((1.0 - wx) * v00 + wx * v01) + wt * ((1.0 - wx) * v10 + wx * v11)).astype(np.float32)

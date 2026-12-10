"""Fe-C table written by matlab/export_stk_thermo.m, plus the STK rate constants.

The constants are the ones printed by J. Chen, Modelling of Simultaneous
Transformations in Steels, PhD thesis, Cambridge, 2009
(http://www.phase-trans.msm.cam.ac.uk/2009/Thesis_Jiawen.pdf),
which collects the Jones-Bhadeshia simultaneous-transformation model:

  K1 = 3.049e-2 m^-2, multiplied by the attempt frequency nu = kT/h
  K2 = 9.481e4 J/mol
  K3 = 2540 J/mol
  K4 = 1.663e13 (dimensionless; Delta-t = (K4/nu) exp(...))
  K5 = 6.233e4 J/mol
  GN = 3.637 (T - 273.15) + 2540 J/mol
  Widmanstatten stored energy 50 J/mol
  Bainite stored energy 400 J/mol

Sub-unit volume: H. Matsuda and H. K. D. H. Bhadeshia, Proc. R. Soc. Lond. A
460 (2004) 1709, equation (3.8). Martensite fraction: Koistinen-Marburger,
1 - f = exp(-0.011 (Ms - T)), as printed by Bhadeshia,
http://www.phase-trans.msm.cam.ac.uk/2000/steels.html.
Ms(C) is the Fe-C reduction of Andrews' linear equation,
Ms(deg C) = 539 - 423 w_C, from the compilation at
https://www.eah-jena.de/fileadmin/user_upload/eah-jena.de/fachbereich/scitec/SciTec-Personen/Kunert_Maik/Overview_of_Ms_Equations.pdf.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

K_B = 1.380649e-23
H_PLANCK = 6.62607015e-34
R_GAS = 8.314462618
K1_M2 = 3.049e-2
K2 = 9.481e4
K3 = 2540.0
K4 = 1.663e13
K5 = 6.233e4
STORED_WIDMANSTATTEN = 50.0
STORED_BAINITE = 400.0
KOISTINEN_MARBURGER = 0.011
ATOMIC_MASS_C = 12.011
ATOMIC_MASS_FE = 55.845


def weight_percent_carbon(x_carbon: float) -> float:
    x = float(x_carbon)
    mass = x * ATOMIC_MASS_C + (1.0 - x) * ATOMIC_MASS_FE
    return 100.0 * x * ATOMIC_MASS_C / mass


def martensite_start_kelvin(x_carbon: float) -> float:
    """Andrews' linear Ms for Fe-C, returned in kelvin.

    Ms(deg C) = 539 - 423 w_C with w_C in weight percent, as cited in this
    module. weight_percent_carbon already returns that percent.
    """
    return 273.15 + 539.0 - 423.0 * weight_percent_carbon(x_carbon)


def attempt_frequency(temperature: float) -> float:
    return K_B * temperature / H_PLANCK


def universal_nucleation(temperature: float) -> float:
    """GN as printed by Chen (2009), in J/mol."""
    return 3.637 * (temperature - 273.15) + 2540.0


def subunit_volume(temperature: float) -> float:
    """Matsuda equation (3.8). The thickness fit is for 523-773 K."""
    scale = (temperature - 528.0) / 150.0
    if scale <= 0.05:
        return 0.0
    return 2.0e-17 * scale ** 3


@dataclass
class ThermoTable:
    T: np.ndarray
    x_alloy: float
    dG: np.ndarray
    dGm: np.ndarray
    x_alpha: np.ndarray
    x_gamma: np.ndarray
    f_alpha: np.ndarray
    x_cem: np.ndarray
    f_cem: np.ndarray
    x_gamma_eq: np.ndarray
    x_cem_eq: np.ndarray
    x_t0: np.ndarray
    x_t0p: np.ndarray
    diffusivity: np.ndarray
    phases: list
    ae1: float
    ae3: float

    def at(self, temperature: float) -> dict:
        T = float(np.clip(temperature, self.T[0], self.T[-1]))
        def interp(values):
            return float(np.interp(T, self.T, values))
        return {
            "T": T,
            "dG": interp(self.dG),
            "dGm": interp(self.dGm),
            "x_alpha": interp(self.x_alpha),
            "x_gamma": interp(self.x_gamma),
            "f_alpha": interp(self.f_alpha),
            "x_cem": interp(self.x_cem),
            "f_cem": interp(self.f_cem),
            "x_t0": interp(self.x_t0),
            "x_t0p": interp(self.x_t0p),
            "D": interp(np.log(np.maximum(self.diffusivity, 1e-30))),
        }


def load_thermo(path: str) -> ThermoTable:
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    def column(name):
        out = []
        for row in rows:
            text = row[name].strip()
            out.append(np.nan if text in ("", "NaN", "nan") else float(text))
        return np.asarray(out, dtype=float)
    temperature = column("T_K")
    order = np.argsort(temperature)
    temperature = temperature[order]
    phases = [rows[i]["phases_eq"] for i in order]
    f_alpha = column("f_alpha_fg")[order]
    # Ae1: warmest tabulated ferrite + cementite state, half a step above it.
    # Cementite coexisting with austenite is the cementite solvus, not Ae1.
    step = float(temperature[1] - temperature[0])
    cementite_rows = [
        temperature[i]
        for i, name in enumerate(phases)
        if "CEMENTITE" in name and "BCC" in name and "FCC" not in name
    ]
    if not cementite_rows:
        cementite_rows = [temperature[i] for i, name in enumerate(phases) if "CEMENTITE" in name]
    ferrite_rows = [temperature[i] for i, fraction in enumerate(f_alpha) if fraction > 0.02]
    ae1 = float(max(cementite_rows)) + 0.5 * step
    ae3 = float(max(ferrite_rows)) if ferrite_rows else ae1
    x_alpha = column("x_alpha_fg")[order]
    x_gamma = column("x_gamma_fg")[order]
    # Single-phase austenite rows store the alloy composition in the tie columns.
    for i, fraction in enumerate(f_alpha):
        if fraction <= 0.02:
            x_alpha[i] = np.nan
            x_gamma[i] = np.nan
    return ThermoTable(
        T=temperature,
        x_alloy=float(column("x_alloy")[order][0]),
        dG=column("dG_diffusionless")[order],
        dGm=column("dG_nucleation")[order],
        x_alpha=_filled(x_alpha),
        x_gamma=_filled(x_gamma),
        f_alpha=f_alpha,
        x_cem=_filled(column("x_cem_eq")[order], 0.25),
        f_cem=np.nan_to_num(column("f_cem_eq")[order], nan=0.0),
        x_gamma_eq=column("x_gamma_eq")[order],
        x_cem_eq=column("x_cem_eq")[order],
        x_t0=_filled(column("x_T0")[order]),
        x_t0p=_filled(column("x_T0p")[order]),
        diffusivity=column("D_gamma")[order],
        phases=phases,
        ae1=ae1,
        ae3=ae3,
    )


def _filled(values: np.ndarray, fallback: float | None = None) -> np.ndarray:
    good = np.isfinite(values)
    if not np.any(good):
        return np.zeros_like(values)
    if fallback is None:
        fallback = float(np.nanmean(values))
    out = values.copy()
    out[~good] = fallback
    return out


def state_at(table: ThermoTable, temperature: float) -> dict:
    """Interpolated row. Diffusivity is stored as ln D and exponentiated here."""
    raw = table.at(temperature)
    raw["D"] = float(np.exp(raw["D"]))
    raw["GN"] = universal_nucleation(temperature)
    raw["Ms"] = martensite_start_kelvin(table.x_alloy)
    return raw

"""Diffraction from a stored crystal volume.

The volume is the arrays already saved with an RVE or a generated
section: an orientation matrix per voxel, a phase id, and a carbon
fraction. A complete rotation of that polycrystal puts every stored
grain of a phase onto the powder rings. Peak positions come only from
Bragg's law and the lattices below. No temperature factor and no
anomalous dispersion (f', f'') are applied, because those corrections
were not read for Cu K-alpha.

Lattices
--------
Ferrite, and the other body-centred voxels (Widmanstatten, pearlite,
martensite): a = 2.8665 Angstrom at 25 C, space group Im-3m, Fe on 2a.
Printed by the AIST crystal-structure gallery from F. W. von Batchelder
and R. F. Raeuchle, Acta Cryst. 7 (1954) 464. Martensite is tetragonal
once carbon is trapped; a separate a and c were not read, so those
voxels stay on this cubic cell. Pearlite voxels stay on it too: the
saved phase is the colony, not a cementite orientation.

Retained austenite: a (Angstrom) = 3.555 + 0.044 * (wt% C), the
retained-austenite line Roberts fitted and that N. Ridley, H. Stuart,
and L. Zwell quote in their AIME communication "Lattice Parameters of
Fe-C Austenites at Room Temperature". The carbon is the mean of the
austenite voxels that are actually present.

Cementite: E. J. Fasiska and G. A. Jeffrey, Acta Cryst. 19 (1965)
463-471, give a = 5.0896, b = 6.7443, c = 4.5248 Angstrom, as printed
by J. H. Jang's thesis (POSTECH, 2009). The same table's fractional
coordinates are not labeled by Wyckoff site in the text that was read,
so a cementite structure factor is not evaluated. If the volume contains
cementite voxels, those voxels are omitted and the omission is reported.

Atomic form factor of neutral Fe, International Tables for
Crystallography, Vol. C, Table 6.1.1.4, as printed in the ESRF DABAX
file f0_InterTables.dat:
f = sum_i a_i exp(-b_i s^2) + c, s = sin(theta)/lambda.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

WAVELENGTH_A = 1.54
FERRITE_A_A = 2.8665
# Ridley, Stuart, and Zwell, quoting Roberts, retained austenite.
AUSTENITE_A0_A = 3.555
AUSTENITE_PER_WT = 0.044

# a1 a2 a3 a4 c b1 b2 b3 b4, neutral Fe.
FE_CROMER_MANN = np.array(
    [11.7695, 7.3573, 3.5222, 2.3045, 1.0369, 4.7611, 0.3072, 15.3535, 76.8805],
    dtype=np.float64,
)

BCC_PHASES = (1, 2, 3, 4, 5)  # ferrite, Widmanstatten, bainite, pearlite, martensite
FCC_PHASES = (0, 6)  # austenite, retained austenite
CEMENTITE = 7

M_C = 12.011
M_FE = 55.845


@dataclass
class Peak:
    phase: str
    hkl: tuple[int, int, int]
    d_A: float
    two_theta_deg: float
    q_per_A: float
    intensity: float


@dataclass
class Diffraction:
    peaks: list[Peak]
    omitted: str
    austenite_a_A: float | None
    austenite_wt_c: float | None
    wavelength_A: float


def iron_form_factor(sin_over_lambda: float) -> float:
    """Neutral-Fe f0. Valid for sin(theta)/lambda below 2 per Angstrom."""
    coeff = FE_CROMER_MANN
    s2 = float(sin_over_lambda) ** 2
    return float(
        coeff[0] * np.exp(-coeff[5] * s2)
        + coeff[1] * np.exp(-coeff[6] * s2)
        + coeff[2] * np.exp(-coeff[7] * s2)
        + coeff[3] * np.exp(-coeff[8] * s2)
        + coeff[4]
    )


def weight_percent(x_carbon: np.ndarray) -> np.ndarray:
    x = np.asarray(x_carbon, dtype=np.float64)
    return 100.0 * x * M_C / (x * M_C + (1.0 - x) * M_FE)


def rotation_bragg(
    phase: np.ndarray,
    x_carbon: np.ndarray,
    wavelength_a: float = WAVELENGTH_A,
) -> Diffraction:
    """Powder intensities after a complete rotation of the stored grains.

    Orientations do not move the rings: a full turn brings every plane
    through the Bragg condition. The Laue pole figure is the place those
    orientations are drawn. ``phase`` uses the RVE phase ids.
    """
    phase = np.asarray(phase)
    x_carbon = np.asarray(x_carbon, dtype=np.float64)
    if phase.shape != x_carbon.shape:
        raise ValueError("phase and x_carbon must have the same shape.")
    n_total = phase.size
    peaks: list[Peak] = []
    bcc = np.isin(phase, BCC_PHASES)
    if np.any(bcc):
        fraction = float(np.count_nonzero(bcc) / n_total)
        peaks.extend(_cubic_peaks("bcc", FERRITE_A_A, fraction, _bcc_allowed, wavelength_a))
    fcc = np.isin(phase, FCC_PHASES)
    austenite_a = None
    austenite_wt = None
    if np.any(fcc):
        austenite_wt = float(np.mean(weight_percent(x_carbon[fcc])))
        austenite_a = AUSTENITE_A0_A + AUSTENITE_PER_WT * austenite_wt
        fraction = float(np.count_nonzero(fcc) / n_total)
        peaks.extend(_cubic_peaks("fcc", austenite_a, fraction, _fcc_allowed, wavelength_a))
    omitted = ""
    n_cementite = int(np.count_nonzero(phase == CEMENTITE))
    if n_cementite:
        omitted = (
            f"{n_cementite} cementite voxels were omitted. Fasiska and Jeffrey "
            "lattice lengths were read, but the fractional coordinates in the "
            "table that was opened are not labeled by site, so the structure "
            "factor was not evaluated."
        )
    scale = max((peak.intensity for peak in peaks), default=1.0)
    for peak in peaks:
        peak.intensity *= 100.0 / scale
    peaks.sort(key=lambda peak: peak.two_theta_deg)
    return Diffraction(peaks, omitted, austenite_a, austenite_wt, wavelength_a)


def diffract(orientation: np.ndarray, phase: np.ndarray, x_carbon: np.ndarray, wavelength_a: float = WAVELENGTH_A):
    """Bragg rings and Laue poles for one stored volume.

    ``orientation`` has shape (..., 3, 3) and maps crystal vectors into the
    sample. A complete rotation makes the ring intensity depend on how many
    voxels have each phase, not on where each matrix points. The same
    matrices are the Laue pole figure.
    """
    pattern = rotation_bragg(phase, x_carbon, wavelength_a)
    poles = {
        "110": laue_poles(orientation, phase, "110"),
        "111": laue_poles(orientation, phase, "111"),
    }
    return pattern, poles


def laue_poles(orientation: np.ndarray, phase: np.ndarray, family: str) -> tuple[np.ndarray, np.ndarray]:
    """Stereographic poles of one cubic family. White radiation can satisfy
    Bragg for each of these planes at lambda = 2 d sin(theta), so the figure
    does not use a single wavelength.

    ``orientation`` maps crystal vectors into the sample, shape (..., 3, 3).
    """
    orientation = np.asarray(orientation, dtype=np.float64)
    phase = np.asarray(phase)
    if orientation.shape[-2:] != (3, 3):
        raise ValueError("orientation must end in 3x3 matrices.")
    if family == "110":
        mask = np.isin(phase, BCC_PHASES)
        crystal = _cubic_normals((1, 1, 0))
    elif family == "111":
        mask = np.isin(phase, FCC_PHASES)
        crystal = _cubic_normals((1, 1, 1))
    else:
        raise ValueError("family must be '110' or '111'.")
    matrices = orientation[mask]
    if matrices.size == 0:
        return np.zeros(0), np.zeros(0)
    sample = np.einsum("nij,mj->nmi", matrices, crystal)
    sample = sample.reshape(-1, 3)
    upper = sample[:, 2] < 0.0
    sample[upper] *= -1.0
    denom = 1.0 + sample[:, 2]
    return sample[:, 0] / denom, sample[:, 1] / denom


def _cubic_peaks(name, lattice_a, fraction, allowed, wavelength_a) -> list[Peak]:
    peaks = []
    limit = int(np.floor(lattice_a / (0.5 * wavelength_a))) + 1
    seen = set()
    for h in range(limit + 1):
        for k in range(h + 1):
            for ell in range(k + 1):
                if h == k == ell == 0 or not allowed(h, k, ell):
                    continue
                key = (h, k, ell)
                if key in seen:
                    continue
                seen.add(key)
                d_A = lattice_a / np.sqrt(h * h + k * k + ell * ell)
                sin_theta = wavelength_a / (2.0 * d_A)
                if sin_theta >= 1.0:
                    continue
                theta = np.arcsin(sin_theta)
                form = iron_form_factor(sin_theta / wavelength_a)
                amplitude = _structure_amplitude(name, h, k, ell, form)
                if amplitude == 0.0:
                    continue
                lorentz = (1.0 + np.cos(2.0 * theta) ** 2) / (np.sin(theta) ** 2 * np.cos(theta))
                intensity = fraction * _multiplicity(h, k, ell) * amplitude ** 2 * float(lorentz)
                peaks.append(
                    Peak(
                        phase=name,
                        hkl=key,
                        d_A=float(d_A),
                        two_theta_deg=float(np.degrees(2.0 * theta)),
                        q_per_A=float(4.0 * np.pi * sin_theta / wavelength_a),
                        intensity=float(intensity),
                    )
                )
    return peaks


def _structure_amplitude(name: str, h: int, k: int, ell: int, form: float) -> float:
    if name == "bcc":
        return 2.0 * form if (h + k + ell) % 2 == 0 else 0.0
    if name == "fcc":
        unmixed = (h % 2 == k % 2) and (k % 2 == ell % 2)
        return 4.0 * form if unmixed else 0.0
    raise ValueError(name)


def _bcc_allowed(h: int, k: int, ell: int) -> bool:
    return (h + k + ell) % 2 == 0


def _fcc_allowed(h: int, k: int, ell: int) -> bool:
    return (h % 2 == k % 2) and (k % 2 == ell % 2)


def _multiplicity(h: int, k: int, ell: int) -> int:
    signed = []
    for perm in _permutations((h, k, ell)):
        for signs in _sign_patterns(3):
            signed.append(tuple(sign * component for sign, component in zip(signs, perm)))
    return len(set(signed))


def _permutations(indices: tuple[int, int, int]):
    found = set()
    for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        found.add(tuple(indices[i] for i in order))
    return found


def _sign_patterns(n: int):
    patterns = [()]
    for _ in range(n):
        patterns = [pattern + (sign,) for pattern in patterns for sign in (-1, 1)]
    return patterns


def _cubic_normals(hkl: tuple[int, int, int]) -> np.ndarray:
    vectors = []
    for perm in _permutations(hkl):
        for signs in _sign_patterns(3):
            vector = np.array([sign * component for sign, component in zip(signs, perm)], dtype=np.float64)
            vector /= np.linalg.norm(vector)
            if not any(np.allclose(vector, old) for old in vectors):
                vectors.append(vector)
    return np.stack(vectors)

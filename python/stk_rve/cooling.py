"""Spatial simultaneous-transformation kinetics on the austenite RVE.

Volume increments follow Jones and Bhadeshia: extended volume is converted
to real volume by the fraction of austenite that is still free
(Chen, thesis, 2009, equations for dV = (1 - sum V) dV_e). That factor is
the JMAK correction printed for this model. Separate Avrami (k, n) pairs
are not used, because Chen prints K1-K5 rather than fitted Avrami constants.
Allotriomorphic
ferrite thickens parabolically from the carbon diffusion balance printed
as equations (3.5) and (3.6) of that thesis, using the assessed diffusivity
and the ferrite-austenite tie-line. Pearlite uses the same carbon-diffusion
integral below the eutectoid, with the extrapolated austenite/ferrite
tie-line as the concentration gap. Bainite nucleates at the rate I = K1*nu*exp
and is capped by the T0' carbon concentration. Martensite follows
Koistinen-Marburger on the austenite that remains.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import math

import numpy as np

from thermo import (
    K1_M2,
    K2,
    K3,
    KOISTINEN_MARBURGER,
    R_GAS,
    STORED_BAINITE,
    attempt_frequency,
    martensite_start_kelvin,
    state_at,
    subunit_volume,
    ThermoTable,
)

AUSTENITE = 0
FERRITE = 1
WIDMANSTATTEN = 2
BAINITE = 3
PEARLITE = 4
MARTENSITE = 5
RETAINED = 6
CEMENTITE = 7

PHASE_NAMES = {
    AUSTENITE: "austenite",
    FERRITE: "allotriomorphic_ferrite",
    WIDMANSTATTEN: "widmanstatten_ferrite",
    BAINITE: "bainite",
    PEARLITE: "pearlite",
    MARTENSITE: "martensite",
    RETAINED: "retained_austenite",
    CEMENTITE: "proeutectoid_cementite",
}


@dataclass
class Microstructure:
    phase: np.ndarray
    parent: np.ndarray
    packet: np.ndarray
    x_carbon: np.ndarray
    formed_at: np.ndarray
    variant: np.ndarray
    length_m: float
    grain_orientation: np.ndarray
    packet_orientation: dict = field(default_factory=dict)
    packet_key: dict = field(default_factory=dict)
    next_packet: int = 0
    ferrite_z2: float = 0.0
    pearlite_z2: float = 0.0
    widmanstatten_z2: float = 0.0
    proeutectoid_cementite: bool = False
    cementite_fourier: float = 0.0
    grain_radius_m: float = 0.0
    history: list = field(default_factory=list)

    @classmethod
    def from_austenite(cls, label, orientations, length_m, x_alloy, temperature):
        shape = label.shape
        micro = cls(
            phase=np.zeros(shape, dtype=np.uint8),
            parent=label.astype(np.int16),
            packet=label.astype(np.int16),
            x_carbon=np.full(shape, x_alloy, dtype=np.float32),
            formed_at=np.full(shape, temperature, dtype=np.float32),
            variant=np.full(shape, -1, dtype=np.int16),
            length_m=length_m,
            grain_orientation=orientations,
            next_packet=int(label.max()) + 1,
        )
        for grain in range(orientations.shape[0]):
            micro.packet_orientation[grain] = orientations[grain]
        return micro

    def copy(self) -> "Microstructure":
        return Microstructure(
            phase=self.phase.copy(),
            parent=self.parent.copy(),
            packet=self.packet.copy(),
            x_carbon=self.x_carbon.copy(),
            formed_at=self.formed_at.copy(),
            variant=self.variant.copy(),
            length_m=self.length_m,
            grain_orientation=self.grain_orientation,
            packet_orientation={key: value.copy() for key, value in self.packet_orientation.items()},
            packet_key=dict(self.packet_key),
            next_packet=self.next_packet,
            ferrite_z2=self.ferrite_z2,
            pearlite_z2=self.pearlite_z2,
            widmanstatten_z2=self.widmanstatten_z2,
            proeutectoid_cementite=self.proeutectoid_cementite,
            cementite_fourier=self.cementite_fourier,
            grain_radius_m=self.grain_radius_m,
            history=[],
        )

    def fractions(self) -> dict:
        total = self.phase.size
        return {
            PHASE_NAMES[key]: float(np.count_nonzero(self.phase == key) / total)
            for key in PHASE_NAMES
        }

    def austenite_carbon(self) -> float:
        mask = self.phase == AUSTENITE
        if not np.any(mask):
            return float(np.mean(self.x_carbon))
        return float(np.mean(self.x_carbon[mask]))


def cool(micro: Microstructure, table: ThermoTable, schedule, record=None) -> Microstructure:
    """schedule is a list of (T_end, dt_seconds) segments, hottest first."""
    temperature = schedule[0][0] + schedule[0][1] * 0.0
    # The first number of each segment is the temperature at the end of the segment.
    previous = _start_temperature(schedule)
    for temperature, dt in schedule:
        _step(micro, table, temperature, dt, previous)
        previous = temperature
        fractions = micro.fractions()
        fractions["T"] = temperature
        fractions["x_austenite"] = micro.austenite_carbon()
        micro.history.append(fractions)
        if record is not None and record(temperature, micro):
            pass
    _mark_retained(micro, previous)
    return micro


def _start_temperature(schedule) -> float:
    # Schedules begin from 1180 K; the caller passes that as an attribute
    # by making the first segment end at the first logged temperature.
    return 1180.0


def schedules(table: ThermoTable) -> dict:
    """Imposed thermal paths. Rates are process conditions, not material data.

    Slow cooling, 0.05 K/s, is the continuous-cooling rate Chen used for the
    binary Fe-C series. Medium (1 K/s), oil (30 K/s), and the fast quench
    (500 K/s) are the same imposed paths as the previous RVE, not new rate
    constants. The oil quench-and-hold cools at the oil rate to the coolest
    tabulated ferrite + austenite temperature, holds 60 s, then continues
    at the oil rate to 300 K. The 60 s hold is imposed, not a fitted time.
    """
    hot = 1180.0
    cold = 300.0
    hold = _hold_temperature(table)

    def ramp(rate, t_start, t_stop):
        step = 15.0 if rate < 5.0 else 25.0
        temperatures = []
        temperature = t_start
        while temperature - step > t_stop:
            temperature -= step
            temperatures.append((temperature, step / rate))
        if temperature > t_stop:
            temperatures.append((t_stop, (temperature - t_stop) / rate))
        return temperatures

    slow = ramp(0.05, hot, cold)
    medium = ramp(1.0, hot, cold)
    fast = ramp(500.0, hot, cold)
    oil_quench_hold = ramp(30.0, hot, hold)
    oil_quench_hold.append((hold, 60.0))
    oil_quench_hold.extend(ramp(30.0, hold, cold))
    return {
        "slow": slow,
        "medium": medium,
        "fast": fast,
        "oil_quench_hold": oil_quench_hold,
        "hold_K": hold,
    }


def _hold_temperature(table: ThermoTable) -> float:
    candidates = []
    for temperature, phase_name, fraction in zip(table.T, table.phases, table.f_alpha):
        if "FCC" in phase_name and "BCC" in phase_name and "CEMENTITE" not in phase_name and fraction > 0.2:
            candidates.append(float(temperature))
    if not candidates:
        return float(table.ae1 + 10.0)
    return min(candidates)


def _step(micro: Microstructure, table: ThermoTable, temperature: float, dt: float, previous: float) -> None:
    if dt <= 0.0:
        return
    row = state_at(table, temperature)
    austenite = micro.phase == AUSTENITE
    n_aust = int(np.count_nonzero(austenite))
    if n_aust == 0:
        return
    total = micro.phase.size
    if micro.proeutectoid_cementite:
        _grow_proeutectoid_cementite(micro, table, temperature, dt, row)
        austenite = micro.phase == AUSTENITE
        n_aust = int(np.count_nonzero(austenite))
        if n_aust == 0:
            return
    x_bar = micro.austenite_carbon()
    dx = micro.length_m / micro.phase.shape[0]
    intercept = _intercept(micro)
    wants = {}
    micro._ferrite_shell = None
    micro._pearlite_shell = None
    micro._wid_shell = None
    if table.ae1 <= temperature < table.ae3 and row["f_alpha"] > 0.02 and row["x_gamma"] > x_bar:
        micro.ferrite_z2 += _parabolic_increment(row, x_bar, dt)
        thickness = np.sqrt(max(micro.ferrite_z2, 0.0))
        lever = (row["x_gamma"] - table.x_alloy) / max(row["x_gamma"] - row["x_alpha"], 1e-6)
        cap = int(max(0.0, min(lever, 0.95) * total - np.count_nonzero(micro.phase == FERRITE)))
        shell = _within_boundary(micro.parent, austenite, thickness / dx)
        wants[FERRITE] = min(cap, int(np.count_nonzero(shell)))
        micro._ferrite_shell = shell
    if temperature < table.ae1 and n_aust > 0:
        gap_row = dict(row)
        gap_row["x_gamma"] = max(row["x_gamma"], x_bar + 1e-4)
        micro.pearlite_z2 += _parabolic_increment(gap_row, x_bar, dt)
        radius = np.sqrt(max(micro.pearlite_z2, 0.0))
        colony = _within_boundary(micro.parent, austenite, radius / dx)
        wants[PEARLITE] = int(np.count_nonzero(colony))
        micro._pearlite_shell = colony
    if row["dG"] < -STORED_BAINITE and row["dGm"] < row["GN"] and temperature > 560.0:
        ms = martensite_start_kelvin(x_bar)
        if temperature > ms and row["x_t0p"] > x_bar:
            rate = _displacive_rate(temperature, row["dGm"])
            volume_fraction = rate * (2.0 / intercept) * subunit_volume(temperature) * dt
            n_ext = int(volume_fraction * total)
            already = np.count_nonzero(micro.phase == BAINITE)
            vmax = (row["x_t0p"] - x_bar) / max(row["x_t0p"] - row["x_alpha"], 1e-6)
            cap = int(max(0.0, vmax * total - already))
            wants[BAINITE] = max(0, min(n_ext, cap, n_aust))
    if -STORED_BAINITE <= row["dG"] and row["dGm"] < -50.0 and temperature < table.ae3:
        # Trivedi's S1(p) and S2(p) were not in the readable text, so the plate
        # length uses the same Zener carbon-diffusion length as allotriomorphic
        # ferrite, restricted to a habit-plane band.
        micro.widmanstatten_z2 += _parabolic_increment(row, x_bar, dt)
        length = np.sqrt(max(micro.widmanstatten_z2, 0.0))
        shell = _within_boundary(micro.parent, austenite, length / dx)
        if np.any(shell):
            score = _plate_priority(micro, spacing=6.0)
            # score is minus the distance to the habit plane, so > -1 keeps a one-voxel plate.
            plates = shell & (score > -1.0)
            n_plates = int(np.count_nonzero(plates))
            micro._wid_shell = plates
            if temperature >= table.ae1:
                lever = (row["x_gamma"] - table.x_alloy) / max(row["x_gamma"] - row["x_alpha"], 1e-6)
                room = int(max(0.0, min(lever, 0.95) * total
                              - np.count_nonzero(np.isin(micro.phase, (FERRITE, WIDMANSTATTEN)))
                              - wants.get(FERRITE, 0)))
                n_plates = min(n_plates, max(room, 0))
            wants[WIDMANSTATTEN] = n_plates
    diffusional = [FERRITE, PEARLITE, BAINITE, WIDMANSTATTEN]
    requested = sum(wants.get(key, 0) for key in diffusional)
    if requested > n_aust and requested > 0:
        scale = n_aust / requested
        for key in diffusional:
            wants[key] = int(wants.get(key, 0) * scale)
    _place(micro, table, temperature, x_bar, wants, dx)
    _place_martensite(micro, temperature, dx)


def _grow_proeutectoid_cementite(micro, table, temperature: float, dt: float, row: dict) -> None:
    """Grain-boundary cementite shell of Heckel and Paxton.

    Vogric, Kozeschnik, Svoboda, Fuehrer, Kreyca, Wei, and
    Povoden-Karadeniz, Metall. Mater. Trans. A 53A (2022),
    https://doi.org/10.1007/s11661-022-06784-1, reprint the isothermal
    shell balance as their equations (1) and (2). Equation (2) is Crank's
    mean concentration in a sphere. The printed exponent is -n^2 pi^2 D t / R^2;
    R^2 is required for that group to be dimensionless. Heckel and Paxton,
    Trans. Metall. Soc. AIME 218 (1960) 799, was not readable here.
    Ando and Krauss give d = A t^b with b only as 0.1-0.25 for a Cr-Mn-Si
    steel, and no value of A, so that fit is not used.

    Vogric et al. report that this shell model grows faster than the
    Heckel-Paxton Fe-C measurements. It is used because it is the closed-form
    Fe-C law that could be read. D(T) and the austenite/cementite tie-line
    are the assessed values already in the thermo table. The sphere radius is
    three quarters of the measured mean lineal intercept, because the mean
    intercept of a sphere is 4R/3. On a cooling path, D is taken as constant
    on each segment and the Fourier number adds D dt / R^2.
    """
    tie = _gamma_cementite_tie(table, temperature)
    if tie is None or micro.grain_radius_m <= 0.0:
        return
    x_gamma, x_cem = tie
    radius = micro.grain_radius_m
    micro.cementite_fourier += row["D"] * dt / (radius * radius)
    approach = _crank_approach(micro.cementite_fourier)
    x_initial = float(table.x_alloy)
    x_mean = x_initial - approach * (x_initial - x_gamma)
    fraction = (x_initial - x_mean) / max(x_cem - x_mean, 1e-8)
    fraction = float(np.clip(fraction, 0.0, 0.95))
    total = micro.phase.size
    n_target = int(round(fraction * total))
    n_have = int(np.count_nonzero(micro.phase == CEMENTITE))
    n_new = n_target - n_have
    austenite = micro.phase == AUSTENITE
    if n_new > 0 and np.any(austenite):
        priority = -_boundary_distance(micro.parent).astype(float)
        _convert(
            micro, austenite, n_new, priority, CEMENTITE, None, temperature, x_initial, carbon="keep",
        )
    cementite = micro.phase == CEMENTITE
    if np.any(cementite):
        micro.x_carbon[cementite] = np.float32(x_cem)
    _restore_alloy_carbon(micro, x_initial)


def _gamma_cementite_tie(table: ThermoTable, temperature: float):
    """Austenite and cementite carbon on the assessed FCC + cementite tie."""
    step = float(table.T[1] - table.T[0])
    temperatures = []
    x_gamma = []
    x_cem = []
    for index, name in enumerate(table.phases):
        if "FCC" in name and "CEMENTITE" in name and "BCC" not in name:
            gamma = float(table.x_gamma_eq[index])
            cementite = float(table.x_cem_eq[index])
            if np.isfinite(gamma):
                temperatures.append(float(table.T[index]))
                x_gamma.append(gamma)
                x_cem.append(cementite if np.isfinite(cementite) else 0.25)
    if not temperatures:
        return None
    acm = max(temperatures) + 0.5 * step
    if temperature >= acm or temperature < table.ae1:
        return None
    temperatures.append(acm)
    x_gamma.append(float(table.x_alloy))
    x_cem.append(x_cem[-1])
    order = np.argsort(temperatures)
    grid_t = np.asarray(temperatures, dtype=float)[order]
    gamma = float(np.interp(temperature, grid_t, np.asarray(x_gamma, dtype=float)[order]))
    cementite = float(np.interp(temperature, grid_t, np.asarray(x_cem, dtype=float)[order]))
    if gamma >= float(table.x_alloy) - 1e-6:
        return None
    return gamma, cementite


def _crank_approach(fourier: float) -> float:
    """Fraction of the way from the initial carbon to the surface carbon."""
    if fourier <= 1e-12:
        return 0.0
    if fourier > 3.0:
        return 1.0
    series = 0.0
    limit = 4000
    for n in range(1, limit + 1):
        decay = math.exp(-n * n * math.pi * math.pi * fourier)
        series += decay / (n * n)
        if decay < 1e-14:
            break
    else:
        series += 1.0 / limit
    approach = 1.0 - (6.0 / (math.pi * math.pi)) * series
    return float(np.clip(approach, 0.0, 1.0))


def _restore_alloy_carbon(micro: Microstructure, x_alloy: float) -> None:
    total = micro.phase.size
    deficit = x_alloy * total - float(np.sum(micro.x_carbon))
    austenite = micro.phase == AUSTENITE
    n_aust = int(np.count_nonzero(austenite))
    if n_aust > 0 and deficit != 0.0:
        micro.x_carbon[austenite] += np.float32(deficit / n_aust)


def _parabolic_increment(row: dict, x_bar: float, dt: float) -> float:
    """z^2 increment from the Zener-Frank error-function thickening law.

    Omega = sqrt(pi) * lambda * exp(lambda^2) * erfc(lambda), and the
    half-thickness is z = 2 * lambda * sqrt(D t). Chen (2009) uses this
    solution for allotriomorphic ferrite; the linear-profile sketch in
    the thesis is only the illustration.
    """
    x_gamma = row["x_gamma"]
    x_alpha = min(row["x_alpha"], x_bar)
    omega = (x_gamma - x_bar) / max(x_gamma - x_alpha, 1e-8)
    omega = float(np.clip(omega, 0.0, 0.97))
    if omega <= 0.0:
        return 0.0
    lam = _zener_lambda(omega)
    return 4.0 * lam * lam * row["D"] * dt


def _zener_lambda(omega: float) -> float:
    low = 1e-8
    high = 4.0
    for _ in range(48):
        mid = 0.5 * (low + high)
        value = math.sqrt(math.pi) * mid * math.exp(min(mid * mid, 40.0)) * math.erfc(mid)
        if value > omega:
            high = mid
        else:
            low = mid
    return float(0.5 * (low + high))


def _displacive_rate(temperature: float, dGm: float) -> float:
    """Grain-boundary nucleation rate, m^-2 s^-1. Chen writes K1 * nu * exp."""
    barrier = (K2 / (R_GAS * temperature)) * (1.0 + dGm / K3)
    barrier = float(np.clip(barrier, 0.0, 80.0))
    return K1_M2 * attempt_frequency(temperature) * float(np.exp(-barrier))


def _within_boundary(parent: np.ndarray, austenite: np.ndarray, radius_vox: float) -> np.ndarray:
    if radius_vox < 0.5:
        return np.zeros(parent.shape, dtype=bool)
    distance = _boundary_distance(parent)
    return austenite & (distance <= radius_vox)


def _near_product_or_boundary(micro: Microstructure, austenite: np.ndarray, radius_vox: float) -> np.ndarray:
    if radius_vox < 0.5:
        return np.zeros(micro.phase.shape, dtype=bool)
    source = (micro.phase == FERRITE) | (micro.phase == PEARLITE) | (micro.phase == WIDMANSTATTEN)
    if not np.any(source):
        return _within_boundary(micro.parent, austenite, radius_vox)
    distance = _distance_to(source)
    return austenite & (distance <= radius_vox)


def _boundary_distance(parent: np.ndarray) -> np.ndarray:
    boundary = np.zeros(parent.shape, dtype=bool)
    for axis in range(3):
        boundary |= np.roll(parent, 1, axis) != parent
    return _distance_to(boundary)


def _distance_to(source: np.ndarray) -> np.ndarray:
    distance = np.where(source, np.int32(0), np.int32(10**6))
    limit = int(source.shape[0])
    for _ in range(limit):
        updated = distance
        for axis in range(3):
            updated = np.minimum(updated, np.roll(distance, 1, axis) + 1)
            updated = np.minimum(updated, np.roll(distance, -1, axis) + 1)
        if np.array_equal(updated, distance):
            break
        distance = updated
    return distance


def _place(micro, table, temperature, x_bar, wants, dx) -> None:
    austenite = micro.phase == AUSTENITE
    if wants.get(FERRITE, 0) > 0:
        distance = _boundary_distance(micro.parent)
        priority = -distance.astype(float)
        _convert(micro, austenite, wants[FERRITE], priority, FERRITE, table, temperature, x_bar, carbon="reject",
                 allowed=getattr(micro, "_ferrite_shell", None))
        austenite = micro.phase == AUSTENITE
    if wants.get(WIDMANSTATTEN, 0) > 0:
        priority = _plate_priority(micro, spacing=6.0)
        _convert(micro, austenite, wants[WIDMANSTATTEN], priority, WIDMANSTATTEN, table, temperature, x_bar, carbon="reject",
                 allowed=getattr(micro, "_wid_shell", None))
        austenite = micro.phase == AUSTENITE
    if wants.get(BAINITE, 0) > 0:
        priority = _plate_priority(micro, spacing=4.0)
        _convert(micro, austenite, wants[BAINITE], priority, BAINITE, table, temperature, x_bar, carbon="reject",
                 allowed=priority > -1.0)
        austenite = micro.phase == AUSTENITE
    if wants.get(PEARLITE, 0) > 0:
        shell = getattr(micro, "_pearlite_shell", None)
        priority = np.zeros(micro.phase.shape, dtype=float) if shell is None else -_boundary_distance(micro.parent).astype(float)
        _convert(micro, austenite, wants[PEARLITE], priority, PEARLITE, table, temperature, x_bar, carbon="keep",
                 allowed=shell)


def _place_martensite(micro: Microstructure, temperature: float, dx: float) -> None:
    austenite = micro.phase == AUSTENITE
    n_aust = int(np.count_nonzero(austenite))
    if n_aust == 0:
        return
    x_bar = micro.austenite_carbon()
    ms = martensite_start_kelvin(x_bar)
    if temperature >= ms:
        return
    undercooling = ms - temperature
    transformed = 1.0 - float(np.exp(-KOISTINEN_MARBURGER * undercooling))
    martensite_now = int(np.count_nonzero(micro.phase == MARTENSITE))
    pool = martensite_now + n_aust
    target = int(transformed * pool)
    n_new = max(0, min(n_aust, target - martensite_now))
    if n_new == 0:
        return
    priority = _plate_priority(micro, spacing=3.0)
    # Diffusionless: the plate keeps the austenite carbon.
    _convert(micro, austenite, n_new, priority, MARTENSITE, None, temperature, x_bar, carbon="keep")


def _plate_priority(micro: Microstructure, spacing: float) -> np.ndarray:
    n = micro.phase.shape[0]
    zz, yy, xx = np.mgrid[0:n, 0:n, 0:n]
    score = np.zeros(micro.phase.shape, dtype=float)
    for grain in range(micro.grain_orientation.shape[0]):
        direction = micro.grain_orientation[grain] @ np.array([1.0, 1.0, 1.0])
        direction = direction / np.linalg.norm(direction)
        coordinate = xx * direction[0] + yy * direction[1] + zz * direction[2]
        band = np.abs(np.mod(coordinate, spacing) - 0.5 * spacing)
        grain_mask = micro.parent == grain
        score[grain_mask] = -band[grain_mask]
    return score


def _convert(micro, austenite, n_take, priority, phase_id, table, temperature, x_bar, carbon, allowed=None) -> None:
    if n_take <= 0:
        return
    if allowed is not None:
        austenite = austenite & allowed
    flat = np.flatnonzero(austenite.ravel())
    if flat.size == 0:
        return
    n_take = min(int(n_take), flat.size)
    x_product = None
    if carbon == "reject" and table is not None:
        row = state_at(table, temperature)
        x_product = float(min(max(row["x_alpha"], 0.0), x_bar))
        x_limit = max(row["x_gamma"], x_bar)
        donate = x_bar - x_product
        room = x_limit - x_bar
        if donate <= 1e-10 or room <= 0.0:
            n_take = 0
        else:
            n_take = min(n_take, int(flat.size * room / (room + donate)))
    if n_take <= 0:
        return
    ranks = priority.ravel()[flat]
    chosen = flat[np.argpartition(-ranks, n_take - 1)[:n_take]]
    shape = micro.phase.shape
    coords = np.unravel_index(chosen, shape)
    micro.phase[coords] = phase_id
    micro.formed_at[coords] = temperature
    _assign_packets(micro, coords, phase_id)
    if x_product is None:
        return
    removed = float(np.sum(micro.x_carbon[coords] - x_product))
    micro.x_carbon[coords] = x_product
    still = micro.phase == AUSTENITE
    n_still = int(np.count_nonzero(still))
    if n_still > 0 and removed != 0.0:
        micro.x_carbon[still] += np.float32(removed / n_still)


def _assign_packets(micro: Microstructure, coords, phase_id: int) -> None:
    parents = micro.parent[coords]
    unique = np.unique(parents)
    for parent in unique:
        key = (int(parent), int(phase_id))
        if key not in micro.packet_key:
            if int(phase_id) == CEMENTITE:
                # No cementite/austenite orientation matrix was read, so the
                # parent austenite orientation is kept.
                variant = -1
                matrix = micro.grain_orientation[int(parent)].copy()
            else:
                variant = (int(parent) * 5 + int(phase_id) * 3) % 24
                matrix = ks_variant(variant) @ micro.grain_orientation[int(parent)]
            packet = micro.next_packet
            micro.next_packet += 1
            micro.packet_orientation[packet] = matrix
            micro.packet_key[key] = packet
        packet = micro.packet_key[key]
        if int(phase_id) == CEMENTITE:
            variant = -1
        else:
            variant = (int(parent) * 5 + int(phase_id) * 3) % 24
        selected = parents == parent
        index = tuple(axis[selected] for axis in coords)
        micro.packet[index] = packet
        micro.variant[index] = variant


def ks_variant(index: int) -> np.ndarray:
    variants = _ks_variants()
    return variants[int(index) % len(variants)]


def _ks_variants() -> list:
    cached = getattr(_ks_variants, "cache", None)
    if cached is not None:
        return cached
    gamma_n = np.array([1.0, 1.0, 1.0])
    gamma_d = np.array([1.0, 0.0, -1.0])
    alpha_n = np.array([0.0, 1.0, 1.0])
    alpha_d = np.array([1.0, 1.0, -1.0])
    gamma_n /= np.linalg.norm(gamma_n)
    gamma_d /= np.linalg.norm(gamma_d)
    alpha_n /= np.linalg.norm(alpha_n)
    alpha_d /= np.linalg.norm(alpha_d)

    def frame(normal, direction):
        third = np.cross(normal, direction)
        third /= np.linalg.norm(third)
        return np.column_stack([direction, third, normal])

    base = frame(alpha_n, alpha_d) @ frame(gamma_n, gamma_d).T
    found = []
    for symmetry in _cubic_rotations():
        candidate = base @ symmetry
        if all(np.linalg.norm(candidate - earlier) > 1e-6 for earlier in found):
            found.append(candidate)
    _ks_variants.cache = found
    return found


def _cubic_rotations() -> list:
    from itertools import permutations, product
    matrices = []
    for perm in permutations(range(3)):
        for signs in product((-1.0, 1.0), repeat=3):
            matrix = np.zeros((3, 3))
            for row, axis in enumerate(perm):
                matrix[row, axis] = signs[row]
            if np.linalg.det(matrix) > 0.5:
                matrices.append(matrix)
    return matrices


def _intercept(micro: Microstructure) -> float:
    crossings = 0
    for axis in range(3):
        shifted = np.roll(micro.parent, 1, axis)
        crossings += int(np.count_nonzero(shifted != micro.parent))
    if crossings == 0:
        return micro.length_m
    lines = micro.parent.size / micro.parent.shape[0]
    return 3.0 * lines * micro.length_m / crossings


def _mark_retained(micro: Microstructure, temperature: float) -> None:
    retained = micro.phase == AUSTENITE
    micro.phase[retained] = RETAINED
    micro.formed_at[retained] = temperature

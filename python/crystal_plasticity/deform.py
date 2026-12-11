"""Discrete Taylor crystal plasticity on one x-y section of the 0.40 wt% C RVE.

Numbers that enter the stress are taken from sources that were read.
No upper or lower yield drop is included: the readable upper- and
lower-yield slopes are for high-purity iron, not for this microstructure.

Takaki, J. Japan Inst. Met. Mater. 83 (2019) 107, prints, for bcc iron,
G = 80 GPa, b = 0.25 nm, M = 2.75 (Chin and Mammel, Trans. Metall. Soc.
AIME 239 (1967) 1400), a pure-iron friction stress of 0.05 GPa, and the
Bailey-Hirsch line Delta sigma [GPa] = 1.8e-8 * sqrt(rho). With those
G and b that coefficient is alpha = 0.9 in Delta sigma = alpha * G * b *
sqrt(rho). The same paper prints Delta sigma_0 [GPa] = 4.5 * (wt% C +
wt% N) for dissolved interstitials and attributes it to Cracknell and
Petch, Acta Metall. 3 (1955) 186. It also prints the Hall-Petch slope
0.6 GPa * um^1/2 once dissolved carbon is at least about 50 ppm
(Morrison, Trans. ASM 59 (1966) 824). The pile-up form is not applied
to martensite or Widmanstatten plates; the RVE notes already record that
limitation. Kim, Ghaffarian, Ryu, and Kang, Comput. Mater. Sci. 173
(2020) 109375, report a minimum in-plane shear resistance of about
380 MPa for the near-Bagaryatsky ferrite/cementite interface.

The line-energy factor uses the quantities that paper states for a mixed
dislocation: k = 0.85, core radius 3b, outer radius equal to the
dislocation spacing. The prefactor is (k/4 pi) ln(R/R0), which is the
isotropic line energy and is about 0.5 at the annealed density, the
textbook value they quote. Initial density is the annealed high-purity
value they print, 2e11 m^-2. Martensite is only given as the range
0.65e15 to 3e15 m^-2, so that range is not assigned. Storage is not
taken past 8e14 m^-2, the highest density at which that paper says the
Bailey-Hirsch line was checked for cold-rolled ferrite.

Bauschinger reversibility is the same Taylor stress split into a paired
forest and an excess-density backstress. Reverse slip removes the
opposite density before storing new length. No separate kinematic
modulus was read. No recovery activation energy was read, so the anneal
is a zero-load stress relief by that reverse slip, not a timed heat
treatment. Grain labels, phase, and carbon are left as they were.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

G_PA = 80.0e9
B_M = 0.25e-9
NU = 0.3
M_TAYLOR = 2.75
ALPHA_TENSILE = 0.9
ALPHA_SHEAR = ALPHA_TENSILE / M_TAYLOR
SIGMA_FRICTION_PA = 0.05e9
CARBON_PER_WT = 4.5e9  # Pa per wt% dissolved C, from 4.5 GPa per wt%
FERRITE_SOLUBILITY_WT = 0.02
KY_PA_SQRT_M = 0.6e6
PEARLITE_INTERFACE_PA = 380.0e6
RHO_ANNEALED = 2.0e11
# Bailey-Hirsch was read only up to about this density (10-80% cold rolling).
RHO_CHECKED = 8.0e14
LINE_K = 0.85
AREA_TO_LAMBDA = 1.128

AUSTENITE = 0
FERRITE = 1
WIDMANSTATTEN = 2
BAINITE = 3
PEARLITE = 4
MARTENSITE = 5
RETAINED = 6

BCC_PHASES = (FERRITE, WIDMANSTATTEN, BAINITE, PEARLITE, MARTENSITE)
FCC_PHASES = (AUSTENITE, RETAINED)
# Dissolved-carbon friction. Pearlite carbon is in cementite. Martensite
# at this RVE is about 0.65 wt% C, outside both the 0.02 wt% ferrite
# solubility and the Speich-Warlimont martensite fit (0.004-0.18 wt% C).
INTERSTITIAL_PHASES = (FERRITE, WIDMANSTATTEN, BAINITE)
HALL_PETCH_PHASES = (FERRITE, PEARLITE)
FERRITE_LIKE = (FERRITE, WIDMANSTATTEN, BAINITE, PEARLITE)

N_STEPS = 16
RELAX_ITERATIONS = 8
RELAX_FRACTION = 0.45
MAX_SHEAR = 0.03


@dataclass
class SectionState:
    phase: np.ndarray
    packet: np.ndarray
    parent: np.ndarray
    x_carbon: np.ndarray
    orientation: np.ndarray
    nye: np.ndarray
    energy_driving_force: np.ndarray
    mu_c: np.ndarray
    diffusion_driving_force: np.ndarray
    euler: np.ndarray
    spacing_m: float
    slip: np.ndarray
    rho_plus: np.ndarray
    rho_minus: np.ndarray
    elastic_strain: np.ndarray
    barrier_pa: np.ndarray
    carbon_pa: np.ndarray
    system_kind: np.ndarray
    carries_load: np.ndarray | None = None


def weight_percent(x_carbon: np.ndarray) -> np.ndarray:
    x_carbon = np.asarray(x_carbon, dtype=float)
    mass = x_carbon * 12.011 + (1.0 - x_carbon) * 55.845
    return 100.0 * x_carbon * 12.011 / mass


def bcc_systems() -> tuple[np.ndarray, np.ndarray]:
    planes = []
    for i in range(3):
        for j in range(i + 1, 3):
            for si in (-1.0, 1.0):
                for sj in (-1.0, 1.0):
                    normal = np.zeros(3)
                    normal[i] = si
                    normal[j] = sj
                    planes.append(normal / np.linalg.norm(normal))
    directions = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                directions.append(np.array([sx, sy, sz]) / np.sqrt(3.0))
    normals = []
    burgers = []
    for normal in planes:
        for direction in directions:
            if abs(np.dot(normal, direction)) < 1e-8:
                if not _already(normals, burgers, normal, direction):
                    normals.append(normal)
                    burgers.append(direction)
    return np.stack(burgers), np.stack(normals)


def fcc_systems() -> tuple[np.ndarray, np.ndarray]:
    plane_signs = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                plane_signs.append(np.array([sx, sy, sz]) / np.sqrt(3.0))
    raw_directions = [
        np.array([1.0, -1.0, 0.0]),
        np.array([1.0, 1.0, 0.0]),
        np.array([1.0, 0.0, -1.0]),
        np.array([1.0, 0.0, 1.0]),
        np.array([0.0, 1.0, -1.0]),
        np.array([0.0, 1.0, 1.0]),
    ]
    raw_directions = [vector / np.linalg.norm(vector) for vector in raw_directions]
    normals = []
    burgers = []
    for normal in plane_signs:
        for direction in raw_directions:
            if abs(np.dot(normal, direction)) < 1e-8 and not _already(normals, burgers, normal, direction):
                normals.append(normal)
                burgers.append(direction)
    return np.stack(burgers), np.stack(normals)


def _already(normals, burgers, normal, direction) -> bool:
    """A slip system and its opposite shear are the same system."""
    for old_n, old_b in zip(normals, burgers):
        same_plane = abs(float(np.dot(old_n, normal))) > 0.99
        same_direction = abs(float(np.dot(old_b, direction))) > 0.99
        if same_plane and same_direction:
            return True
    return False


def prepare_section(archive, z_index: int) -> SectionState:
    return finish_section(
        archive["phase"][z_index].astype(np.int16),
        archive["packet"][z_index].astype(np.int16),
        archive["parent_austenite"][z_index].astype(np.int16),
        archive["x_carbon"][z_index].astype(np.float64),
        archive["orientation_matrix"][z_index].astype(np.float64),
        archive["nye_per_m"][z_index].astype(np.float64),
        archive["energy_driving_force_J_mol"][z_index].astype(np.float64),
        archive["mu_C_J_mol"][z_index].astype(np.float64),
        archive["diffusion_driving_force_J_mol_m"][z_index].astype(np.float64),
        archive["euler_bunge_rad"][z_index].astype(np.float64),
        float(archive["spacing_m"]),
    )


def finish_section(
    phase,
    packet,
    parent,
    x_carbon,
    orientation,
    nye,
    energy,
    mu,
    diffusion,
    euler,
    spacing,
    carries_load=None,
) -> SectionState:
    phase = np.asarray(phase, dtype=np.int16)
    packet = np.asarray(packet, dtype=np.int16)
    parent = np.asarray(parent, dtype=np.int16)
    x_carbon = np.asarray(x_carbon, dtype=np.float64)
    orientation = np.asarray(orientation, dtype=np.float64)
    nye = np.asarray(nye, dtype=np.float64)
    energy = np.asarray(energy, dtype=np.float64)
    mu = np.asarray(mu, dtype=np.float64)
    diffusion = np.asarray(diffusion, dtype=np.float64)
    euler = np.asarray(euler, dtype=np.float64)
    bcc_b, bcc_n = bcc_systems()
    fcc_b, fcc_n = fcc_systems()
    if bcc_b.shape[0] != 12 or fcc_b.shape[0] != 12:
        raise RuntimeError(f"Expected 12 slip systems, found bcc {bcc_b.shape[0]} fcc {fcc_b.shape[0]}.")
    kind = np.where(np.isin(phase, FCC_PHASES), 1, 0).astype(np.int8)
    schmid_crystal = np.zeros((2, 12, 3, 3))
    schmid_crystal[0] = _schmid(bcc_b, bcc_n)
    schmid_crystal[1] = _schmid(fcc_b, fcc_n)
    sample = _rotate_schmid(orientation, kind, schmid_crystal)
    carbon = _carbon_friction(phase, x_carbon)
    barrier = _barriers(phase, packet, spacing)
    n_y, n_x = phase.shape
    zeros = np.zeros((n_y, n_x, 12), dtype=np.float64)
    rho0 = RHO_ANNEALED / 24.0
    return SectionState(
        phase=phase,
        packet=packet,
        parent=parent,
        x_carbon=x_carbon,
        orientation=orientation,
        nye=nye,
        energy_driving_force=energy,
        mu_c=mu,
        diffusion_driving_force=diffusion,
        euler=euler,
        spacing_m=spacing,
        slip=zeros.copy(),
        rho_plus=np.full((n_y, n_x, 12), rho0),
        rho_minus=np.full((n_y, n_x, 12), rho0),
        elastic_strain=np.zeros((n_y, n_x, 3, 3)),
        barrier_pa=barrier,
        carbon_pa=carbon,
        system_kind=kind,
        carries_load=None if carries_load is None else np.asarray(carries_load, dtype=bool),
    ), sample


def deform(state: SectionState, schmid: np.ndarray, strain_path: list[np.ndarray]) -> SectionState:
    for increment in strain_path:
        state.elastic_strain = state.elastic_strain + increment
        _clear_unloaded(state)
        _relax(state, schmid)
    return state


def anneal(state: SectionState, schmid: np.ndarray, passes: int = 12) -> SectionState:
    """Zero the mean stress, then let reverse slip relax what remains."""
    for _ in range(passes):
        stress = hooke(state.elastic_strain)
        if state.carries_load is None:
            mean = np.mean(stress, axis=(0, 1))
        else:
            loaded = stress[state.carries_load]
            mean = np.mean(loaded, axis=0) if loaded.size else np.zeros((3, 3))
        state.elastic_strain = state.elastic_strain - compliance(mean)
        _clear_unloaded(state)
        _relax(state, schmid)
    return state


def simultaneous_path(steps: int = N_STEPS) -> list[np.ndarray]:
    half = 0.5 * np.log(0.78) / steps
    return [_plane_strain(half, half) for _ in range(steps)]


def sequential_path(steps: int = N_STEPS) -> list[np.ndarray]:
    if steps % 2 != 0:
        raise ValueError("The sequential path uses equal x and y legs.")
    half_steps = steps // 2
    piece = 0.5 * np.log(0.78) / half_steps
    path = [_plane_strain(piece, 0.0) for _ in range(half_steps)]
    path += [_plane_strain(0.0, piece) for _ in range(half_steps)]
    return path


def dislocation_energy(state: SectionState) -> tuple[np.ndarray, np.ndarray]:
    rho = np.sum(state.rho_plus + state.rho_minus, axis=-1)
    rho_safe = np.maximum(rho, 1.0)
    radius = 1.0 / np.sqrt(np.pi * rho_safe)
    core = 3.0 * B_M
    beta = (LINE_K / (4.0 * np.pi)) * np.log(np.maximum(radius / core, 1.01))
    energy = beta * G_PA * B_M ** 2 * rho
    return rho, energy


def von_mises(state: SectionState) -> np.ndarray:
    stress = hooke(state.elastic_strain)
    hydrostatic = np.trace(stress, axis1=-2, axis2=-1) / 3.0
    deviator = stress - hydrostatic[..., None, None] * np.eye(3)
    return np.sqrt(1.5 * np.sum(deviator * deviator, axis=(-2, -1)))


def hooke(strain: np.ndarray) -> np.ndarray:
    trace = np.trace(strain, axis1=-2, axis2=-1)
    lame = 2.0 * G_PA * NU / (1.0 - 2.0 * NU)
    eye = np.eye(3)
    return lame * trace[..., None, None] * eye + 2.0 * G_PA * strain


def compliance(stress: np.ndarray) -> np.ndarray:
    young = 2.0 * G_PA * (1.0 + NU)
    trace = np.trace(stress)
    eye = np.eye(3)
    return ((1.0 + NU) / young) * stress - (NU / young) * trace * eye


def _plane_strain(ex: float, ey: float) -> np.ndarray:
    strain = np.zeros((3, 3))
    strain[0, 0] = ex
    strain[1, 1] = ey
    strain[2, 2] = -(ex + ey)
    return strain


def _clear_unloaded(state: SectionState) -> None:
    if state.carries_load is not None:
        state.elastic_strain[~state.carries_load] = 0.0


def _relax(state: SectionState, schmid: np.ndarray) -> None:
    for _ in range(RELAX_ITERATIONS):
        _clear_unloaded(state)
        stress = hooke(state.elastic_strain)
        resolved = np.einsum("yxij,yxsij->yxs", stress, schmid)
        rho_forest = 2.0 * np.minimum(state.rho_plus, state.rho_minus)
        excess = np.sqrt(np.maximum(state.rho_plus, 0.0)) - np.sqrt(np.maximum(state.rho_minus, 0.0))
        tau_back = ALPHA_SHEAR * G_PA * B_M * excess
        tau_forest = ALPHA_SHEAR * G_PA * B_M * np.sqrt(np.maximum(rho_forest, 0.0))
        tau_c = (SIGMA_FRICTION_PA + state.carbon_pa)[..., None] / M_TAYLOR
        tau_c = tau_c + state.barrier_pa[..., None] + tau_forest
        over = np.abs(resolved - tau_back) - tau_c
        active = over > 0.0
        if state.carries_load is not None:
            active = active & state.carries_load[..., None]
        shear = np.sign(resolved - tau_back) * np.minimum(over / G_PA * RELAX_FRACTION, MAX_SHEAR)
        shear = np.where(active, shear, 0.0)
        if not np.any(active):
            break
        state.slip = state.slip + shear
        _store(state, shear)
        plastic = np.einsum("yxs,yxsij->yxij", shear, schmid)
        state.elastic_strain = state.elastic_strain - plastic


def _store(state: SectionState, shear: np.ndarray) -> None:
    rho_system = state.rho_plus + state.rho_minus
    spacing = AREA_TO_LAMBDA / np.sqrt(np.maximum(rho_system, RHO_ANNEALED / 12.0))
    generated = np.abs(shear) / (B_M * spacing)
    positive = shear >= 0.0
    annihilate_minus = np.minimum(state.rho_minus, np.where(positive, generated, 0.0))
    annihilate_plus = np.minimum(state.rho_plus, np.where(~positive, generated, 0.0))
    state.rho_minus = state.rho_minus - annihilate_minus
    state.rho_plus = state.rho_plus - annihilate_plus
    state.rho_plus = state.rho_plus + np.where(positive, generated - annihilate_minus, 0.0)
    state.rho_minus = state.rho_minus + np.where(~positive, generated - annihilate_plus, 0.0)
    total = np.sum(state.rho_plus + state.rho_minus, axis=-1, keepdims=True)
    scale = np.minimum(1.0, RHO_CHECKED / np.maximum(total, 1.0))
    state.rho_plus = state.rho_plus * scale
    state.rho_minus = state.rho_minus * scale


def _carbon_friction(phase: np.ndarray, x_carbon: np.ndarray) -> np.ndarray:
    dissolved = np.minimum(weight_percent(x_carbon), FERRITE_SOLUBILITY_WT)
    use = np.isin(phase, INTERSTITIAL_PHASES)
    return np.where(use, CARBON_PER_WT * dissolved, 0.0)


def _barriers(phase: np.ndarray, packet: np.ndarray, spacing: float) -> np.ndarray:
    barrier = np.zeros(phase.shape, dtype=np.float64)
    for label in np.unique(packet):
        mask = packet == label
        if not np.any(mask):
            continue
        count = int(np.count_nonzero(mask))
        area = count * spacing * spacing
        diameter = np.sqrt(4.0 * area / np.pi)
        hall = KY_PA_SQRT_M / np.sqrt(diameter) / M_TAYLOR
        use = mask & np.isin(phase, HALL_PETCH_PHASES)
        barrier[use] += hall
    neighbor = _touches_other_phase(phase, PEARLITE)
    interface = neighbor & np.isin(phase, FERRITE_LIKE)
    barrier[interface] += PEARLITE_INTERFACE_PA
    return barrier


def _touches_other_phase(phase: np.ndarray, target: int) -> np.ndarray:
    touched = np.zeros(phase.shape, dtype=bool)
    for shift, axis in ((1, 0), (-1, 0), (1, 1), (-1, 1)):
        other = np.roll(phase, shift, axis=axis)
        touched |= (other == target) & (phase != target)
    return touched


def _schmid(burgers: np.ndarray, normals: np.ndarray) -> np.ndarray:
    systems = []
    for direction, normal in zip(burgers, normals):
        systems.append(0.5 * (np.outer(direction, normal) + np.outer(normal, direction)))
    return np.stack(systems)


def _rotate_schmid(orientation: np.ndarray, kind: np.ndarray, crystal: np.ndarray) -> np.ndarray:
    # v_sample = R @ v_crystal, matching the stored packet matrices.
    chosen = crystal[kind]
    rotated = np.einsum("yxij,yxsjk,yxlk->yxsil", orientation, chosen, orientation)
    return rotated

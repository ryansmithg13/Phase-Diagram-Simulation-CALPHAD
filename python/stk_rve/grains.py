"""Austenite grains: phase-field nucleation and growth, then curvature relaxation.

The free-energy functional of the multi-order-parameter grain model
(Fan and Chen, Acta Mater. 45 (1997) 611) is the Lagrangian. While a bulk
tilt is on, nuclei grow and impinge. With the tilt off, the Allen-Cahn
step is a gradient descent of that Lagrangian: curvature-driven grain-boundary
motion at the austenitizing temperature.
"""

from __future__ import annotations

import numpy as np


def random_rotation(rng: np.random.Generator) -> np.ndarray:
    u = rng.random(3)
    q = np.array([
        np.sqrt(1.0 - u[0]) * np.sin(2.0 * np.pi * u[1]),
        np.sqrt(1.0 - u[0]) * np.cos(2.0 * np.pi * u[1]),
        np.sqrt(u[0]) * np.sin(2.0 * np.pi * u[2]),
        np.sqrt(u[0]) * np.cos(2.0 * np.pi * u[2]),
    ])
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ], dtype=float)


def allen_cahn(eta: np.ndarray, kappa: float, mobility: float, dt: float, tilt: float) -> np.ndarray:
    """One explicit step. eta has shape (grains, nz, ny, nx)."""
    lap = (
        np.roll(eta, 1, 1) + np.roll(eta, -1, 1)
        + np.roll(eta, 1, 2) + np.roll(eta, -1, 2)
        + np.roll(eta, 1, 3) + np.roll(eta, -1, 3)
        - 6.0 * eta
    )
    sum_sq = np.sum(eta * eta, axis=0, keepdims=True)
    other = sum_sq - eta * eta
    variation = eta ** 3 + eta * (2.0 * other - 1.0) - kappa * lap
    empty = np.clip(1.0 - sum_sq, 0.0, 1.0)
    updated = eta - dt * mobility * variation + dt * mobility * tilt * eta * empty
    np.clip(updated, 0.0, 1.0, out=updated)
    total = np.sum(updated, axis=0, keepdims=True)
    np.divide(updated, np.maximum(total, 1e-8), out=updated, where=total > 1.0)
    return updated


def nucleate_and_relax(n: int, n_grains: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the grain-id volume and one orientation matrix per grain."""
    rng = np.random.default_rng(seed)
    eta = np.zeros((n_grains, n, n, n), dtype=np.float32)
    centers = []
    occupied = np.zeros((n, n, n), dtype=bool)
    zz, yy, xx = np.ogrid[0:n, 0:n, 0:n]
    attempts = 0
    while len(centers) < n_grains and attempts < n_grains * 40:
        attempts += 1
        center = rng.integers(0, n, size=3)
        dz = np.minimum(np.abs(zz - center[0]), n - np.abs(zz - center[0]))
        dy = np.minimum(np.abs(yy - center[1]), n - np.abs(yy - center[1]))
        dx = np.minimum(np.abs(xx - center[2]), n - np.abs(xx - center[2]))
        ball = (dz * dz + dy * dy + dx * dx) <= 4.0
        if np.any(occupied[ball]):
            continue
        eta[len(centers)][ball] = 1.0
        occupied[ball] = True
        centers.append(center)
    if len(centers) < n_grains:
        raise RuntimeError("Could not place non-overlapping austenite nuclei.")
    for _ in range(55):
        eta = allen_cahn(eta, kappa=0.55, mobility=1.0, dt=0.06, tilt=2.0)
    for _ in range(36):
        eta = allen_cahn(eta, kappa=0.55, mobility=1.0, dt=0.06, tilt=0.0)
    label = np.argmax(eta, axis=0).astype(np.int16)
    strength = np.max(eta, axis=0)
    if np.any(strength < 0.35):
        label = _fill_uncovered(label, strength < 0.35, np.asarray(centers))
    orientations = np.stack([random_rotation(rng) for _ in range(n_grains)], axis=0)
    return label, orientations


def _fill_uncovered(label: np.ndarray, gaps: np.ndarray, centers: np.ndarray) -> np.ndarray:
    n = label.shape[0]
    zz, yy, xx = np.mgrid[0:n, 0:n, 0:n]
    coords = np.stack([zz, yy, xx], axis=-1).astype(float)
    best = np.full(label.shape, np.inf)
    owner = label.copy()
    for grain, center in enumerate(centers):
        delta = np.abs(coords - center.reshape(1, 1, 1, 3))
        delta = np.minimum(delta, n - delta)
        distance = np.sum(delta * delta, axis=-1)
        closer = gaps & (distance < best)
        owner[closer] = grain
        best[closer] = distance[closer]
    return owner.astype(np.int16)


def mean_lineal_intercept(label: np.ndarray, length_m: float) -> float:
    """Mean intercept along the three periodic axes, in metres."""
    crossings = 0
    voxels = label.size
    for axis in range(3):
        shifted = np.roll(label, 1, axis)
        crossings += int(np.count_nonzero(shifted != label))
    if crossings == 0:
        return length_m
    # Three directions, each of length length_m, through every line of voxels.
    lines = label.size / label.shape[0]
    total_length = 3.0 * lines * length_m
    return total_length / crossings

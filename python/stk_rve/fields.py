"""Crystal orientation and the Nye tensor on the RVE.

The orientation of a product packet is a Kurdjumov-Sachs variant of its parent
austenite grain: (111) gamma parallel to (011) alpha and [10-1] gamma parallel
to [11-1] alpha, composed with the 24 proper cubic rotations.

The Nye tensor stored here is the geometric dislocation-density tensor
(units 1/m) from the lattice curvature between neighboring voxels,

    kappa_ij = d(theta_i) / d(x_j)
    alpha_ij = kappa_ji - delta_ij * trace(kappa)

where theta is the disorientation vector across the face. Dividing by a
Burgers vector is left to the homogenization step so this file does not
introduce a lattice parameter.
"""

from __future__ import annotations

import numpy as np


def orientation_matrices(micro) -> np.ndarray:
    shape = micro.phase.shape
    matrices = np.zeros(shape + (3, 3), dtype=np.float64)
    matrices[..., 0, 0] = 1.0
    matrices[..., 1, 1] = 1.0
    matrices[..., 2, 2] = 1.0
    for packet, matrix in micro.packet_orientation.items():
        mask = micro.packet == packet
        matrices[mask] = matrix
    return matrices


def euler_bunge(matrices: np.ndarray) -> np.ndarray:
    """Bunge angles (phi1, Phi, phi2) in radians, shape (..., 3)."""
    phi = np.arccos(np.clip(matrices[..., 2, 2], -1.0, 1.0))
    sin_phi = np.sin(phi)
    small = np.abs(sin_phi) < 1e-8
    phi1 = np.where(small, np.arctan2(matrices[..., 0, 1], matrices[..., 0, 0]),
                    np.arctan2(matrices[..., 2, 0], -matrices[..., 2, 1]))
    phi2 = np.where(small, 0.0, np.arctan2(matrices[..., 0, 2], matrices[..., 1, 2]))
    return np.stack([phi1, phi, phi2], axis=-1).astype(np.float32)


def nye_tensor(matrices: np.ndarray, spacing_m: float) -> np.ndarray:
    curvature = np.zeros(matrices.shape[:3] + (3, 3), dtype=np.float64)
    for axis in range(3):
        neighbor = np.roll(matrices, -1, axis=axis)
        relative = np.matmul(neighbor, np.swapaxes(matrices, -1, -2))
        theta = _rotation_vector(relative)
        curvature[..., :, axis] = theta / spacing_m
    trace = curvature[..., 0, 0] + curvature[..., 1, 1] + curvature[..., 2, 2]
    alpha = np.swapaxes(curvature, -1, -2).copy()
    for i in range(3):
        alpha[..., i, i] -= trace
    return alpha.astype(np.float32)


def _rotation_vector(rotation: np.ndarray) -> np.ndarray:
    trace = rotation[..., 0, 0] + rotation[..., 1, 1] + rotation[..., 2, 2]
    cosine = np.clip((trace - 1.0) * 0.5, -1.0, 1.0)
    angle = np.arccos(cosine)
    axis = np.stack([
        rotation[..., 2, 1] - rotation[..., 1, 2],
        rotation[..., 0, 2] - rotation[..., 2, 0],
        rotation[..., 1, 0] - rotation[..., 0, 1],
    ], axis=-1)
    norm = np.linalg.norm(axis, axis=-1, keepdims=True)
    axis = np.divide(axis, np.maximum(norm, 1e-12))
    angle = np.where(norm[..., 0] < 1e-8, 0.0, angle)
    return axis * angle[..., None]

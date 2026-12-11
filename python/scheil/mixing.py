"""Liquid mixing term with a replaceable coefficient.

A later CFD velocity or mixing field can replace `LiquidMixer.mix`.
This run uses one uniform coefficient: positive infinity, the Scheil
limit of complete mixing in the liquid. No liquid carbon diffusivity
is in the assessed catalog, so this coefficient is not a fitted D.
"""

from __future__ import annotations

import math

import numpy as np

# Complete mixing. A finite number would be a relaxation rate in 1/s,
# or a later caller can pass a field of the same shape as the liquid.
SCHEIL_MIXING = math.inf


class LiquidMixer:
    """Average the liquid, or relax it toward that average.

    `coefficient` is either +inf or a uniform rate in 1/s. A ndarray of
    the same shape as the composition is accepted and reserved for a CFD
    mixing field; this run does not pass one.
    """

    def __init__(self, coefficient: float = SCHEIL_MIXING):
        self.coefficient = coefficient

    def mix(self, composition: np.ndarray, liquid: np.ndarray, dt: float = 0.0) -> np.ndarray:
        updated = np.array(composition, dtype=float, copy=True)
        mask = np.asarray(liquid, dtype=bool) & np.isfinite(updated)
        if not np.any(mask):
            return updated
        mean = float(np.mean(updated[mask]))
        coefficient = self.coefficient
        if isinstance(coefficient, np.ndarray):
            raise NotImplementedError("A spatial mixing field is the CFD replacement, not this run.")
        if math.isinf(coefficient):
            updated[mask] = mean
            return updated
        if not np.isfinite(coefficient) or coefficient < 0.0:
            raise ValueError("The mixing coefficient must be non-negative or +inf.")
        # Uniform relaxation toward the liquid mean. Not used when coefficient is +inf.
        weight = 1.0 - math.exp(-float(coefficient) * max(dt, 0.0))
        updated[mask] = (1.0 - weight) * updated[mask] + weight * mean
        return updated

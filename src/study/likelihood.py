"""Rounding-aware likelihood of published Nomis death counts (stage 4).

Nomis NM_161_1 disclosure rule for one ICD group: a published 0 means the true count is in {0, 1, 2}, a published
5 means {3, 4, 5}, and any other published value is exact (6 or more). Stage 1 stores the set of each published
cell as deaths_lo and deaths_hi; for LRI (the sum of the groups J09-J18 and J20-J22) the bounds of the two groups
add, so a published 0 carries 0 to 4 and a 5 carries 3 to 7. The likelihood of a published cell with Poisson mean
mu is P(lo <= Y <= hi): the probability of its set, which is the pmf for an exact value. The sets are at most five
integers wide; for the Poisson,
    log P(lo <= Y <= hi) = lo log mu - mu - log lo! + log(sum over j = 0 .. hi - lo of mu^j lo! / (lo + j)!),
a polynomial with positive coefficients (no cancellation, stable for tiny and large mu).
Means below MU_FLOOR are raised to MU_FLOOR (a mean of 0 with a positive set would give minus infinity).

The negative binomial variant (mean mu, variance mu + alpha mu^2) uses the same sets.
"""
from __future__ import annotations

import numpy as np
from scipy.special import gammaln

MU_FLOOR = 1e-6


def nomis_round(y) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Published value, lower and upper bound of single-group counts y under the Nomis rule."""
    y = np.asarray(y, dtype=float)
    pub = np.where(y <= 2, 0.0, np.where(y <= 5, 5.0, y))
    lo = np.where(y <= 2, 0.0, np.where(y <= 5, 3.0, y))
    hi = np.where(y <= 2, 2.0, np.where(y <= 5, 5.0, y))
    return pub, lo, hi


class RoundedCells:
    """Published cells given by their integer sets [lo, hi]; loglik(mu) is log P(lo <= Y <= hi) per cell."""

    def __init__(self, lo, hi):
        lo = np.asarray(lo, dtype=float)
        hi = np.asarray(hi, dtype=float)
        if lo.shape != hi.shape or np.isnan(lo).any() or np.isnan(hi).any():
            raise ValueError("lo and hi must be complete arrays of the same shape")
        if (hi < lo).any() or (lo < 0).any() or (lo != np.round(lo)).any() or (hi != np.round(hi)).any():
            raise ValueError("sets must be non-negative integer ranges with lo <= hi")
        width = (hi - lo).astype(int)
        steps = np.arange((int(width.max()) if width.size else 0) + 1)[:, None]
        self.k = lo[None, :] + steps
        self.valid = steps <= width[None, :]
        self.lgk = gammaln(self.k + 1.0)
        self.lg_lo = gammaln(lo + 1.0)
        self.lo = lo
        self.coef = np.where(self.valid, np.exp(self.lg_lo[None, :] - self.lgk), 0.0)
        self.n = lo.size

    def loglik(self, mu, alpha: float | None = None) -> np.ndarray:
        mu = np.maximum(np.asarray(mu, dtype=float), MU_FLOOR)
        if alpha is None:
            poly = self.coef[-1]
            for j in range(len(self.coef) - 2, -1, -1):
                poly = poly * mu + self.coef[j]
            return self.lo * np.log(mu) - mu - self.lg_lo + np.log(poly)
        r = 1.0 / alpha
        terms = (gammaln(self.k + r) - gammaln(r) - self.lgk + r * np.log(r / (r + mu))
                 + self.k * np.log(mu / (r + mu)))
        terms = np.where(self.valid, terms, -np.inf)
        top = terms.max(axis=0)
        return top + np.log(np.exp(terms - top).sum(axis=0))

"""Nelson-Siegel (1987) and Svensson (1994) zero curves, and how to fit them.

    z(t) = b0 + b1 L(t/tau1) + b2 H(t/tau1) + b3 H(t/tau2)
    L(x) = (1 - exp(-x)) / x          (loading on the slope)
    H(x) = L(x) - exp(-x)             (a hump)

Nelson-Siegel is the first three terms. For fixed taus the model is linear in the betas,
so the fit is a grid over the taus with least squares inside, then a local refinement.

The Svensson model has a known weakness: when tau1 and tau2 are close, the two hump terms
are nearly the same function and the betas can take huge offsetting values with the same
curve. The Federal Reserve's published parameters show this on some days. `fit` keeps
tau2 at least `min_ratio` times tau1 so the two humps stay distinct.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares, lsq_linear


def _L(x):
    x = np.maximum(x, 1e-10)
    return -np.expm1(-x) / x


def _H(x):
    return _L(x) - np.exp(-np.maximum(x, 1e-10))


@dataclass
class NSS:
    b0: float
    b1: float
    b2: float
    b3: float = 0.0
    tau1: float = 1.0
    tau2: float = 10.0

    def zero(self, t):
        t = np.asarray(t, dtype=float)
        return self.b0 + self.b1 * _L(t / self.tau1) + self.b2 * _H(t / self.tau1) + self.b3 * _H(t / self.tau2)

    def df(self, t):
        t = np.asarray(t, dtype=float)
        return np.exp(-self.zero(t) * t)

    def inst_forward(self, t):
        t = np.asarray(t, dtype=float)
        x1, x2 = t / self.tau1, t / self.tau2
        return self.b0 + self.b1 * np.exp(-x1) + self.b2 * x1 * np.exp(-x1) + self.b3 * x2 * np.exp(-x2)


def _design(t, tau1, tau2, svensson):
    """Columns for (b0, s, b2, b3) where s = b0 + b1 is the instantaneous short rate.

    Written this way because b0 (the rate at infinite maturity) and s are the two quantities
    that should not be negative, and in this form both are simple bounds."""
    L = _L(t / tau1)
    cols = [1 - L, L, _H(t / tau1)]
    if svensson:
        cols.append(_H(t / tau2))
    return np.column_stack(cols)


def fit(t, z, svensson=True, weights=None, min_ratio=3.0, tau_range=(0.1, 30.0), nonneg=True) -> tuple[NSS, float]:
    """Fit to zero rates z at times t. Returns (model, root mean square error).

    nonneg=True keeps the long-run rate b0 and the short rate b0 + b1 at or above zero."""
    t, z = np.asarray(t, dtype=float), np.asarray(z, dtype=float)
    w = np.ones_like(t) if weights is None else np.sqrt(np.asarray(weights, dtype=float))
    lo, hi = tau_range

    k = 4 if svensson else 3
    bounds = ([0.0, 0.0] + [-np.inf] * (k - 2), [np.inf] * k) if nonneg else (-np.inf, np.inf)

    def solve(tau1, tau2):
        X = _design(t, tau1, tau2, svensson)
        beta = lsq_linear(X * w[:, None], z * w, bounds=bounds, method="bvls" if nonneg else "trf").x
        return beta, (X @ beta - z) * w

    taus = np.geomspace(lo, hi, 25)
    best = None
    for a in taus:
        for b in (taus[taus >= min_ratio * a] if svensson else [hi]):
            beta, r = solve(a, b)
            cost = r @ r
            if best is None or cost < best[0]:
                best = (cost, a, b)
    _, a0, b0 = best

    if svensson:
        # parametrise tau2 = tau1 * (min_ratio + exp(s)) so the constraint always holds
        def resid(p):
            t1 = np.exp(p[0])
            t2 = t1 * (min_ratio + np.exp(p[1]))
            return solve(t1, t2)[1]

        x0 = [np.log(a0), np.log(max(b0 / a0 - min_ratio, 1e-3))]
        sol = least_squares(resid, x0, bounds=([np.log(lo), -10], [np.log(hi), np.log(hi / lo)]))
        tau1 = float(np.exp(sol.x[0]))
        tau2 = float(tau1 * (min_ratio + np.exp(sol.x[1])))
    else:
        sol = least_squares(lambda p: solve(np.exp(p[0]), hi)[1], [np.log(a0)], bounds=([np.log(lo)], [np.log(hi)]))
        tau1, tau2 = float(np.exp(sol.x[0])), hi
    beta, r = solve(tau1, tau2)
    b0, short = beta[0], beta[1]
    rest = list(beta[2:]) + ([] if svensson else [0.0])
    model = NSS(float(b0), float(short - b0), float(rest[0]), float(rest[1]), tau1, tau2)
    rmse = float(np.sqrt(np.mean((model.zero(t) - z) ** 2)))
    return model, rmse

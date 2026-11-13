"""Risk of bonds and books on a zero curve: key rate durations, scenarios, PCA, historical VaR."""

from dataclasses import dataclass, field
from datetime import date

import numpy as np
import pandas as pd

from .bond import Bond
from .zero import ZeroCurve, bootstrap

KEYS = np.array([0.5, 1, 2, 3, 5, 7, 10, 20, 30], dtype=float)


def triangle(keys, i):
    """Bump of 1 at keys[i], falling linearly to 0 at the neighbouring keys; flat beyond the first and last."""
    def f(t):
        y = np.zeros(len(keys))
        y[i] = 1.0
        return np.interp(t, keys, y)
    return f


def bump_from(keys, moves):
    """A curve change given at the key tenors, interpolated linearly between them."""
    keys, moves = np.asarray(keys, dtype=float), np.asarray(moves, dtype=float)
    return lambda t: np.interp(t, keys, moves)


@dataclass
class Book:
    """Positions in face value (negative is short) in bonds valued off one curve."""
    bonds: list
    face: list
    settle: date
    names: list = field(default_factory=list)

    def value(self, curve: ZeroCurve) -> float:
        return float(sum(f / 100 * b.price_on_curve(curve, self.settle) for b, f in zip(self.bonds, self.face)))

    def values(self, curve: ZeroCurve) -> np.ndarray:
        return np.array([f / 100 * b.price_on_curve(curve, self.settle) for b, f in zip(self.bonds, self.face)])

    def dv01(self, curve: ZeroCurve, h=1e-4) -> float:
        """Value change for a 1 bp fall in every zero rate (positive for a long position)."""
        return (self.value(curve.shifted(lambda t: -h + 0 * t)) - self.value(curve.shifted(lambda t: h + 0 * t))) / 2

    def key_rate_dv01(self, curve: ZeroCurve, keys=KEYS, h=1e-4) -> np.ndarray:
        """Value change for a 1 bp fall in the zero rate around each key tenor."""
        out = []
        for i in range(len(keys)):
            f = triangle(keys, i)
            up = self.value(curve.shifted(lambda t, f=f: h * f(t)))
            dn = self.value(curve.shifted(lambda t, f=f: -h * f(t)))
            out.append((dn - up) / 2)
        return np.array(out)

    def convexity_value(self, curve: ZeroCurve, h=1e-4) -> float:
        """Second derivative of value in a parallel shift, per unit of rate squared."""
        v0 = self.value(curve)
        return (self.value(curve.shifted(lambda t: h + 0 * t)) + self.value(curve.shifted(lambda t: -h + 0 * t)) - 2 * v0) / h**2

    def pnl(self, curve: ZeroCurve, bump) -> float:
        return self.value(curve.shifted(bump)) - self.value(curve)


def scenarios(keys=KEYS) -> dict:
    """Standard curve shocks in decimals at the key tenors."""
    k = np.asarray(keys, dtype=float)
    pivot = np.interp(np.log(k), [np.log(0.5), np.log(30)], [-1.0, 1.0])     # -1 at the short end, +1 at the long end
    hump = 1 - np.abs(np.interp(np.log(k), [np.log(0.5), np.log(5), np.log(30)], [-1.0, 0.0, 1.0]))
    return {
        "parallel +100 bp": np.full(len(k), 0.01),
        "parallel -100 bp": np.full(len(k), -0.01),
        "parallel +200 bp": np.full(len(k), 0.02),
        "bear steepener (long end +50 bp)": 0.005 * (pivot + 1) / 2,
        "bull flattener (long end -50 bp)": -0.005 * (pivot + 1) / 2,
        "twist steepener (-25 / +25 bp)": 0.0025 * pivot,
        "belly up 25 bp (butterfly)": 0.0025 * hump,
    }


def zero_history(par: pd.DataFrame, keys=KEYS, interp="pchip") -> pd.DataFrame:
    """Zero rates at the key tenors on every day where the par curve reaches the longest key."""
    tenors = np.array([float(c) for c in par.columns])
    rows = {}
    for d, row in par.iterrows():
        y = row.to_numpy(dtype=float)
        if not np.isfinite(y[np.isclose(tenors, keys.max())]).all() or not np.isfinite(y[np.isclose(tenors, 0.5)]).all():
            continue
        try:
            rows[d] = bootstrap(tenors, y, interp).zero(keys)
        except ValueError:
            continue
    return pd.DataFrame.from_dict(rows, orient="index", columns=[f"{k:g}" for k in keys])


def pca(changes: pd.DataFrame, k=3) -> dict:
    """Principal components of daily curve changes. Loadings are scaled to unit length and signed so that
    the first is positive (level), the second rises with maturity (slope)."""
    x = changes.to_numpy()
    x = x - x.mean(axis=0)
    cov = x.T @ x / (len(x) - 1)
    val, vec = np.linalg.eigh(cov)
    order = np.argsort(val)[::-1]
    val, vec = val[order], vec[:, order]
    if vec[:, 0].sum() < 0:
        vec[:, 0] *= -1
    if vec[-1, 1] - vec[0, 1] < 0:
        vec[:, 1] *= -1
    if vec[len(vec) // 2, 2] < 0:
        vec[:, 2] *= -1
    return {"explained": val / val.sum(), "loadings": vec[:, :k], "sd": np.sqrt(val[:k]), "scores": x @ vec[:, :k]}


def historical_pnl(book: Book, curve: ZeroCurve, changes: pd.DataFrame, keys=KEYS) -> tuple[np.ndarray, np.ndarray]:
    """Full revaluation and key-rate (first order) P&L of the book for each historical daily curve change."""
    kr = book.key_rate_dv01(curve, keys)
    full, approx = [], []
    v0 = book.value(curve)
    for move in changes.to_numpy():
        full.append(book.value(curve.shifted(bump_from(keys, move))) - v0)
        approx.append(-(kr * move * 1e4).sum())
    return np.array(full), np.array(approx)


def var_es(pnl: np.ndarray, level=0.99) -> tuple[float, float]:
    loss = -np.asarray(pnl)
    var = float(np.quantile(loss, level))
    return var, float(loss[loss >= var].mean())

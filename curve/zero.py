"""Zero curves: bootstrap from par yields, discount factors, forwards, par yields, shifts.

Rates on the curve are continuously compounded. Time is in years.
"""

import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline


class ZeroCurve:
    """Continuously compounded zero rates at node times, flat beyond the ends.

    Between nodes:
      smooth=False  zero rates are linear. Simple, but the forward rate jumps at every node.
      smooth=True   -ln(df) = z t is a monotone cubic (PCHIP) through the nodes and through 0 at t = 0.
                    Its derivative, the instantaneous forward rate, is continuous.
    """

    def __init__(self, t, z, smooth=False):
        t, z = np.asarray(t, dtype=float), np.asarray(z, dtype=float)
        order = np.argsort(t)
        self.t, self.z, self.smooth = t[order], z[order], smooth
        if smooth:
            self._logdf = PchipInterpolator(np.r_[0.0, self.t], np.r_[0.0, self.z * self.t], extrapolate=False)

    def zero(self, t):
        t = np.asarray(t, dtype=float)
        lin = np.interp(t, self.t, self.z)
        if not self.smooth:
            return lin
        inside = (t > 0) & (t <= self.t[-1])
        with np.errstate(divide="ignore", invalid="ignore"):
            cub = self._logdf(np.clip(t, 1e-12, self.t[-1])) / np.clip(t, 1e-12, None)
        return np.where(inside & (t >= self.t[0]), cub, lin)

    def df(self, t):
        t = np.asarray(t, dtype=float)
        return np.exp(-self.zero(t) * t)

    def forward(self, t1, t2):
        """Continuously compounded forward rate between t1 and t2."""
        t1, t2 = np.asarray(t1, dtype=float), np.asarray(t2, dtype=float)
        return (self.zero(t2) * t2 - self.zero(t1) * t1) / (t2 - t1)

    def inst_forward(self, t, h=1e-4):
        t = np.asarray(t, dtype=float)
        return self.forward(np.maximum(t - h, 0.0), t + h)

    def par_yield(self, T, freq=2):
        """Coupon rate at which a bond maturing at T (a multiple of 1/freq) prices at par.

        Up to 6 months there is no coupon: the rate is the simple yield 1/df - 1 over T, which is
        how the Treasury quotes bill yields on its par curve (bond-equivalent basis)."""
        T = float(T)
        if T <= 1 / freq + 1e-9:
            return float((1 / self.df(T) - 1) / T)
        k = np.arange(1, int(round(T * freq)) + 1) / freq
        return float(freq * (1 - self.df(T)) / self.df(k).sum())

    def shifted(self, bump) -> "ZeroCurve":
        """A new curve with bump(t) added to the zero rate at every node."""
        return ZeroCurve(self.t, self.z + np.asarray(bump(self.t), dtype=float), self.smooth)


def bootstrap(tenors, par, interp="pchip", freq=2, smooth=True) -> ZeroCurve:
    """Zero curve that reprices every par bond on the curve.

    tenors in years and par yields in decimals (nan entries are dropped). Up to 6 months each
    yield is a simple-interest (bill) yield. Beyond that, the par yield at every coupon date is
    read off an interpolation of the quoted par yields, and the discount factors are solved one
    coupon date at a time:

        1 = c/f * sum_{k<n} df_k + (1 + c/f) df_n

    interp: "linear", "pchip" (monotone cubic) or "spline" (natural cubic), applied to par yields.
    """
    tenors, par = np.asarray(tenors, dtype=float), np.asarray(par, dtype=float)
    ok = np.isfinite(par)
    tenors, par = tenors[ok], par[ok]
    step = 1 / freq
    if not np.isclose(tenors, step).any():
        raise ValueError("needs a par yield at the first coupon date (6 months)")
    if interp == "linear":
        f = lambda x: np.interp(x, tenors, par)
    elif interp == "pchip":
        f = PchipInterpolator(tenors, par)
    elif interp == "spline":
        f = CubicSpline(tenors, par, bc_type="natural")
    else:
        raise ValueError(interp)
    short = tenors[tenors <= step + 1e-9]
    t_nodes = list(short)
    df_nodes = list(1 / (1 + par[tenors <= step + 1e-9] * short))
    grid = np.arange(2 * step, tenors.max() + 1e-9, step)
    annuity = df_nodes[-1]                              # df at 6 months
    for T in grid:
        c = float(f(T))
        d = (1 - c / freq * annuity) / (1 + c / freq)
        t_nodes.append(T)
        df_nodes.append(d)
        annuity += d
    t_nodes, df_nodes = np.array(t_nodes), np.array(df_nodes)
    if np.any(df_nodes <= 0):
        raise ValueError("bootstrap produced a non-positive discount factor")
    return ZeroCurve(t_nodes, -np.log(df_nodes) / t_nodes, smooth)

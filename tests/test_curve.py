from datetime import date

import numpy as np
import pandas as pd
import pytest

from curve import nss
from curve.bond import Bond
from curve.risk import KEYS, Book, bump_from, pca, triangle
from curve.zero import ZeroCurve, bootstrap

TENORS = np.array([1 / 12, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30])


def test_flat_curve_bootstraps_to_a_flat_zero_curve():
    # a flat 5% semiannual par curve is a flat zero curve at 2 ln(1.025) beyond six months
    c = bootstrap(TENORS[TENORS >= 0.5], np.full(9, 0.05), "linear")
    t = c.t[c.t >= 0.5]
    assert np.allclose(c.zero(t), 2 * np.log(1.025), atol=1e-12)


@pytest.mark.parametrize("interp", ["linear", "pchip", "spline"])
def test_bootstrap_reprices_every_par_bond(interp):
    par = np.array([0.041, 0.042, 0.044, 0.046, 0.048, 0.049, 0.050, 0.051, 0.052, 0.056, 0.055])
    c = bootstrap(TENORS, par, interp)
    for T, y in zip(TENORS, par):
        assert c.par_yield(T) == pytest.approx(y, abs=1e-12)
    # and a real coupon bond on a coupon date, priced off the curve, has its coupon as yield when the coupon is the par yield
    b = Bond(float(c.par_yield(7)), date(2033, 11, 12))
    assert b.price_on_curve(c, date(2026, 11, 12)) == pytest.approx(100.0, abs=0.02)   # act/365.25 time vs exact half years


def test_forward_rates_and_discounting():
    c = ZeroCurve([1, 2], [0.03, 0.04])
    assert c.forward(1, 2) == pytest.approx(0.05)
    assert c.df(2) == pytest.approx(np.exp(-0.08))
    assert c.zero(10) == pytest.approx(0.04) and c.zero(0.1) == pytest.approx(0.03)   # flat beyond the ends


def test_nelson_siegel_recovers_its_own_curve():
    true = nss.NSS(0.05, -0.02, 0.01, 0.015, 1.5, 8.0)
    t = np.linspace(0.1, 30, 80)
    m, rmse = nss.fit(t, true.zero(t))
    assert rmse < 1e-6
    assert np.allclose(m.zero(t), true.zero(t), atol=1e-6)
    assert m.tau2 >= 3 * m.tau1 - 1e-9
    ns = nss.NSS(0.05, -0.02, 0.01, 0.0, 2.0, 30.0)
    m, rmse = nss.fit(t, ns.zero(t), svensson=False)
    assert rmse < 1e-6 and m.tau1 == pytest.approx(2.0, rel=1e-3)
    # the forward curve integrates to the zero curve
    assert np.trapezoid(true.inst_forward(np.linspace(1e-9, 10, 20001)), dx=10 / 20000) / 10 == pytest.approx(true.zero(10), abs=1e-7)


def test_nonnegativity_constraint():
    t = np.linspace(0.1, 30, 60)
    z = 0.06 - 0.03 * t / 30                               # falls toward a negative long-run rate
    free, _ = nss.fit(t, z, nonneg=False)
    held, _ = nss.fit(t, z, nonneg=True)
    assert free.b0 < 0 and held.b0 >= -1e-12 and held.b0 + held.b1 >= -1e-12


def test_key_rate_dv01_adds_up_to_parallel_dv01():
    c = bootstrap(TENORS, np.array([0.041, 0.042, 0.044, 0.046, 0.048, 0.049, 0.050, 0.051, 0.052, 0.056, 0.055]))
    s = date(2026, 11, 12)
    book = Book([Bond(0.045, date(2028, 10, 31)), Bond(0.05, date(2036, 8, 15)), Bond(0.0525, date(2056, 8, 15))], [5e6, -2e6, 1e6], s)
    kr = book.key_rate_dv01(c)
    assert kr.sum() == pytest.approx(book.dv01(c), rel=1e-6)
    # a 2-year note has no exposure to the 20- and 30-year points
    two = Book([Bond(0.045, date(2028, 10, 31))], [1e6], s).key_rate_dv01(c)
    assert two[-2:] == pytest.approx([0, 0], abs=1e-9)
    # triangles sum to one everywhere: a parallel shift
    t = np.linspace(0, 40, 200)
    assert np.allclose(sum(triangle(KEYS, i)(t) for i in range(len(KEYS))), 1.0)


def test_book_pnl_second_order_approximation():
    c = ZeroCurve([0.5, 30], [0.04, 0.04])
    s = date(2026, 11, 12)
    book = Book([Bond(0.04, date(2046, 11, 12))], [1e6], s)
    dv01, conv = book.dv01(c), book.convexity_value(c)
    small = book.pnl(c, lambda t: 0.0025 + 0 * t)
    assert small == pytest.approx(-dv01 * 25 + 0.5 * conv * 0.0025**2, rel=5e-4)
    # at 100 bp the third-order term shows, but convexity still removes most of the error of duration alone
    big = book.pnl(c, lambda t: -0.01 + 0 * t)
    first, second = dv01 * 100, dv01 * 100 + 0.5 * conv * 1e-4
    assert abs(big - second) < 0.1 * abs(big - first)


def test_pca_finds_a_planted_level_factor():
    rng = np.random.default_rng(0)
    level = rng.normal(0, 0.0007, (3000, 1)) * np.ones((1, len(KEYS)))
    noise = rng.normal(0, 0.0001, (3000, len(KEYS)))
    p = pca(pd.DataFrame(level + noise))
    assert p["explained"][0] > 0.95
    assert np.allclose(p["loadings"][:, 0], 1 / np.sqrt(len(KEYS)), atol=0.02)


def test_bump_interpolation():
    f = bump_from([1, 10], [0.01, 0.03])
    assert f(np.array([0.5, 5.5, 20])).tolist() == pytest.approx([0.01, 0.02, 0.03])

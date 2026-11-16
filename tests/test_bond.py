from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from curve.bond import Bond, add_months, days_30_360, treasury_auction_price


def test_calendar_helpers():
    assert add_months(date(2026, 8, 31), -6, eom=True) == date(2026, 2, 28)
    assert add_months(date(2026, 2, 28), 6, eom=True) == date(2026, 8, 31)
    assert add_months(date(2026, 8, 15), -6) == date(2026, 2, 15)
    assert days_30_360(date(2026, 1, 31), date(2026, 7, 31)) == 180
    assert days_30_360(date(2026, 2, 28), date(2026, 8, 31)) == 183


def test_coupon_schedule_and_accrued():
    b = Bond(0.05, date(2030, 5, 15))
    prev, future = b.coupon_dates(date(2026, 8, 1))
    assert prev == date(2026, 5, 15) and future[0] == date(2026, 11, 15) and future[-1] == date(2030, 5, 15)
    assert len(future) == 8
    # 78 of 184 days of a 2.5 coupon
    assert b.accrued(date(2026, 8, 1)) == pytest.approx(2.5 * 78 / 184)
    assert b.accrued(date(2026, 5, 15)) == 0.0


def test_par_bond_on_a_coupon_date_and_round_trip():
    b = Bond(0.06, date(2036, 6, 30))
    s = date(2026, 6, 30)
    assert b.price(0.06, s) == pytest.approx(100.0, abs=1e-10)
    for conv in ("street", "treasury"):
        bc = Bond(0.04, date(2041, 2, 15), convention=conv)
        for y in (-0.005, 0.0, 0.03, 0.12):
            p = bc.price(y, date(2026, 9, 7))
            assert bc.yield_(p, date(2026, 9, 7)) == pytest.approx(y, abs=1e-12)


def test_zero_coupon_closed_form():
    b = Bond(0.0, date(2036, 3, 1))
    s = date(2026, 3, 1)
    assert b.price(0.05, s) == pytest.approx(100 / 1.025**20, rel=1e-13)


def test_thirty_360_for_indian_government_securities():
    # 7.18% GS 2033 style bond: half-yearly coupons, 30/360. Accrued from 14 Jan to 1 Mar is 47 days of 180
    b = Bond(0.0718, date(2033, 7, 14), daycount="30/360")
    assert b.accrued(date(2026, 3, 1)) == pytest.approx(3.59 * 47 / 180)
    p = b.price(0.0718, date(2026, 1, 14))
    assert p == pytest.approx(100.0, abs=1e-10)


def test_duration_and_convexity_against_finite_differences():
    for conv in ("street", "treasury"):
        b = Bond(0.045, date(2046, 8, 15), convention=conv)
        s, y, h = date(2026, 10, 2), 0.052, 1e-5
        r = b.risk(y, s)
        up, dn = b.dirty_price(y + h, s), b.dirty_price(y - h, s)
        assert r["modified"] == pytest.approx((dn - up) / (2 * h * r["dirty"]), rel=1e-6)
        assert r["convexity"] == pytest.approx((up + dn - 2 * r["dirty"]) / (h * h * r["dirty"]), rel=1e-4)
        assert r["dv01"] == pytest.approx(r["modified"] * r["dirty"] / 1e4)
    z = Bond(0.0, date(2036, 10, 2)).risk(0.05, date(2026, 10, 2))
    assert z["macaulay"] == pytest.approx(10.0, abs=1e-9)


def test_short_first_coupon():
    # dated after the previous scheduled date: accrual and the first coupon start at the dated date
    b = Bond(0.04, date(2029, 2, 15), dated=date(2026, 3, 2))
    amounts, _, _ = b.cash_flows(date(2026, 3, 2))
    assert amounts[0] == pytest.approx(2.0 * (date(2026, 8, 15) - date(2026, 3, 2)).days / 181)
    assert b.accrued(date(2026, 3, 2)) == 0.0


@pytest.mark.skipif(not Path("data/auctions.csv").exists(), reason="needs data/, run python -m curve.fetch")
def test_matches_published_treasury_auction_prices():
    a = pd.read_csv("data/auctions.csv")
    calc = np.array([treasury_auction_price(Bond.from_auction(r), r.high_yield / 100, date.fromisoformat(r.issue_date)) for _, r in a.iterrows()])
    pub = a.price_per100.to_numpy()
    assert len(a) > 900
    assert np.abs(calc - pub).max() < 1.0000001e-6                  # within one unit of the last published decimal
    assert (np.round(calc, 6) == np.round(pub, 6)).mean() > 0.98      # identical for almost all
    acc = a.dropna(subset=["accrued_int_per1000"])
    got = np.array([Bond.from_auction(r).accrued(date.fromisoformat(r.issue_date)) * 10 for _, r in acc.iterrows()])
    assert np.abs(got - acc.accrued_int_per1000.to_numpy()).max() < 1e-5

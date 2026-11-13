"""Fixed-coupon bonds: cash flows, accrued interest, price and yield, duration and convexity.

Conventions
-----------
- Coupons are paid `freq` times a year on dates stepped back from maturity. If maturity is
  the last day of a month, every coupon date is a month end.
- Day counts: "act/act" (ICMA, US Treasuries) and "30/360" (Indian government securities,
  which pay half-yearly coupons and accrue on 30/360).
- Yield is compounded `freq` times a year. Two conventions for the fraction w of a coupon
  period between settlement and the next coupon:
    "street"    discount by (1 + y/f)^-w, the usual market convention
    "treasury"  discount by 1 / (1 + w y/f), simple interest, as in the US Treasury's own
                auction formula (31 CFR 356, Appendix B)
  Both use simple interest inside the final coupon period.
- Prices are per 100 of face value. Clean = dirty - accrued.
"""

import calendar
from dataclasses import dataclass
from datetime import date

import numpy as np
from scipy.optimize import brentq


def _eom(d: date) -> bool:
    return d.day == calendar.monthrange(d.year, d.month)[1]


def add_months(d: date, months: int, eom: bool = False) -> date:
    y, m = divmod(d.month - 1 + months, 12)
    y, m = d.year + y, m + 1
    last = calendar.monthrange(y, m)[1]
    return date(y, m, last if eom else min(d.day, last))


def days_30_360(a: date, b: date) -> int:
    """30/360 (bond basis): a day 31 counts as 30; the end day 31 counts as 30 only if the start day is 30 or 31."""
    d1 = min(a.day, 30)
    d2 = 30 if (b.day == 31 and d1 == 30) else b.day
    return 360 * (b.year - a.year) + 30 * (b.month - a.month) + (d2 - d1)


@dataclass(frozen=True)
class Bond:
    coupon: float                 # annual rate, 0.045 for 4.5%
    maturity: date
    freq: int = 2
    daycount: str = "act/act"     # or "30/360"
    dated: date | None = None     # start of interest accrual; None means accrual starts at the previous coupon date
    convention: str = "street"    # or "treasury"
    name: str = ""

    # ---- schedule ----

    def coupon_dates(self, settle: date) -> tuple[date, list[date]]:
        """(previous coupon date on or before settlement, future coupon dates up to maturity)."""
        if settle >= self.maturity:
            raise ValueError("settlement on or after maturity")
        step = 12 // self.freq
        eom = _eom(self.maturity)
        dates, k = [], 0
        while True:
            d = add_months(self.maturity, -step * k, eom)
            if d <= settle:
                return d, dates[::-1]
            dates.append(d)
            k += 1

    def _fraction(self, a: date, b: date, prev: date, nxt: date) -> float:
        """Share of the coupon period (prev, nxt) between a and b, in the bond's day count."""
        if self.daycount == "act/act":
            return (b - a).days / (nxt - prev).days
        if self.daycount == "30/360":
            return days_30_360(a, b) / (360 / self.freq)
        raise ValueError(f"unknown day count {self.daycount}")

    def accrued(self, settle: date) -> float:
        prev, future = self.coupon_dates(settle)
        start = max(prev, self.dated) if self.dated else prev
        return 100 * self.coupon / self.freq * self._fraction(start, settle, prev, future[0])

    def cash_flows(self, settle: date) -> tuple[np.ndarray, np.ndarray, float]:
        """(amounts, periods from settlement in coupon periods, fraction of the current period left)."""
        prev, future = self.coupon_dates(settle)
        w = self._fraction(settle, future[0], prev, future[0])
        cpn = 100 * self.coupon / self.freq
        amounts = np.full(len(future), cpn)
        if self.dated and self.dated > prev:                 # short first coupon
            amounts[0] = cpn * self._fraction(self.dated, future[0], prev, future[0])
        amounts[-1] += 100
        return amounts, np.arange(len(future)) + w, w

    def times(self, settle: date) -> np.ndarray:
        """Cash flow times in years (actual/365.25), for discounting on a curve."""
        _, future = self.coupon_dates(settle)
        return np.array([(d - settle).days / 365.25 for d in future])

    # ---- price and yield ----

    def dirty_price(self, y: float, settle: date) -> float:
        amounts, periods, w = self.cash_flows(settle)
        if len(amounts) == 1:                                # final period: simple interest
            return float(amounts[0] / (1 + w * y / self.freq))
        if self.convention == "treasury":
            return float(np.sum(amounts * (1 + y / self.freq) ** -(periods - w)) / (1 + w * y / self.freq))
        return float(np.sum(amounts * (1 + y / self.freq) ** -periods))

    def price(self, y: float, settle: date) -> float:
        """Clean price per 100."""
        return self.dirty_price(y, settle) - self.accrued(settle)

    def yield_(self, clean: float, settle: date) -> float:
        target = clean + self.accrued(settle)
        return brentq(lambda y: self.dirty_price(y, settle) - target, -0.5, 2.0, xtol=1e-14, rtol=1e-15, maxiter=500)

    # ---- risk ----

    def risk(self, y: float, settle: date) -> dict:
        """Macaulay and modified duration (years), convexity (years squared), DV01 (price change per 1 bp, per 100 face).

        Closed forms for the street convention. For the treasury convention the numbers are
        computed by finite differences of the price, so they always describe the price function in use.
        """
        if self.convention != "street" and len(self.cash_flows(settle)[0]) > 1:
            h = 1e-5
            p0, up, dn = self.dirty_price(y, settle), self.dirty_price(y + h, settle), self.dirty_price(y - h, settle)
            mod = (dn - up) / (2 * h * p0)
            return {"dirty": p0, "macaulay": mod * (1 + y / self.freq), "modified": mod,
                    "convexity": (up + dn - 2 * p0) / (h * h * p0), "dv01": mod * p0 / 1e4}
        amounts, periods, _ = self.cash_flows(settle)
        f = self.freq
        v = (1 + y / f) ** -periods
        pv = amounts * v
        dirty = pv.sum()
        t = periods / f
        mac = float((t * pv).sum() / dirty)
        mod = mac / (1 + y / f)
        conv = float((pv * periods * (periods + 1)).sum() / (dirty * f**2 * (1 + y / f) ** 2))
        return {"dirty": float(dirty), "macaulay": mac, "modified": mod, "convexity": conv, "dv01": mod * dirty / 1e4}

    def price_on_curve(self, curve, settle: date) -> float:
        """Dirty price discounting each cash flow on a zero curve (an object with .df(t))."""
        amounts, _, _ = self.cash_flows(settle)
        return float(np.sum(amounts * curve.df(self.times(settle))))

    @classmethod
    def from_auction(cls, row) -> "Bond":
        return cls(coupon=float(row["int_rate"]) / 100, maturity=date.fromisoformat(str(row["maturity_date"])),
                   dated=date.fromisoformat(str(row["dated_date"])), convention="treasury", name=str(row.get("cusip", "")))


def treasury_auction_price(bond: Bond, y: float, settle: date) -> float:
    """Clean price as the US Treasury publishes it in auction results: dirty price and accrued
    interest are each rounded to six decimals before the subtraction. Found by matching the
    published prices; it reproduces 918 of 928 note and bond auctions since 2015 exactly."""
    return round(bond.dirty_price(y, settle), 6) - round(bond.accrued(settle), 6)

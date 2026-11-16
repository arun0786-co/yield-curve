# Yield curve and bond toolkit

Bond pricing that matches the US Treasury's published auction prices, a zero curve
bootstrapped from the Treasury par curve and checked against the Federal Reserve's,
Nelson-Siegel-Svensson fits, PCA of curve moves, and the P&L of a bond book under curve
shifts.

Results: [results/report.md](results/report.md)

## Data

All from official US sources, downloaded by `python -m curve.fetch` into `data/`:

- the Treasury's daily par yield curve, 2000 to 12 November 2026 (6,720 days)
- 928 Treasury note and bond auctions since 2015 with coupon, yield and official price
  (Fiscal Data API)
- the Federal Reserve's zero-coupon curve (Gurkaynak, Sack and Wright)

The plan was Indian government securities. FBIL, CCIL and RBI publish their curves only
through JavaScript pages with no plain download, so the data is American. The bond code
has the Indian convention built in (half-yearly coupons, 30/360 accrual) and is tested on it.

## Results

### Bond math, checked against the issuer

Pricing each auction at its winning yield reproduces the Treasury's published price to six
decimals for 918 of 928 auctions, and within 0.000001 for all 928. Getting there took two
discoveries. The Treasury discounts the part of the first coupon period with simple interest,
where the usual market formula uses compound interest; the market formula only matches 460 of
928 and is off by up to 0.8 cents per 100. And the Treasury rounds the dirty price and the
accrued interest to six decimals separately before subtracting.

### Bootstrap

Every interpolation choice reprices all 14 par bonds to 1e-11 bp, so the choice only shows up
in forward rates. Linear interpolation of par yields puts a spike and a two-point drop in the
forward curve at 20 years. Total variation of the forwards:

| Interpolation | Forward total variation |
|---|---|
| Linear par yields | 585 bp |
| Monotone cubic (PCHIP) par yields | 429 bp |
| Svensson fit, for reference | 308 bp |

### Against the Federal Reserve curve

5,722 days, zero rate here minus the Fed's:

| Maturity | 2y | 5y | 10y | 20y | 30y |
|---|---|---|---|---|---|
| Mean gap, bp | -1.3 | -2.2 | -9.9 | -1.8 | -4.8 |
| Mean absolute gap, bp | 2.7 | 2.8 | 10.1 | 7.6 | 13.1 |

The 10-year gap is the on-the-run premium. The Treasury's curve uses the newest 10-year
note, which trades rich; the Fed's excludes it.

### Svensson parameters

The Fed's published Svensson parameters are unreadable on 1,346 of 7,005 days: the two time
scales collide and the hump coefficients exceed 50 (in percent) with opposite signs, as on 6
November 2026 (+3,536 and -3,538). My fit keeps tau2 at least 3 times tau1 and keeps the
long-run and short rates non-negative. That costs 0.6 bp of fit (2.8 against 2.3 bp RMSE), and
the parameters keep their meaning.

### How the curve moves

Daily changes 2007 to 2026: level is 78.4% of the variance, slope 13.6%, curvature 4.4%.
Somewhat surprisingly, the level factor moves the 5 to 7 year part the most, more than the long
end.

### Bullet against barbell

100 million of the newest 10-year note against a 2-year and 30-year mix with the same value
and the same DV01 ($76,320 per bp):

| Scenario | Bullet | Barbell |
|---|---|---|
| Parallel +100 bp | -7.30m | -6.94m |
| Parallel -100 bp | +7.99m | +8.45m |
| Twist steepener (-25 / +25 bp) | -0.74m | -1.18m |
| Belly up 25 bp | -1.25m | -0.51m |
| 1-day VaR 99%, historical | 1.10m | 0.97m |

The barbell wins on parallel moves because its convexity is twice the bullet's, and loses when
the curve twists: the steepener costs it 0.44m more. Over 4,970 historical days the two come
out even, with the barbell ahead on 51% of days and a mean difference of $1,056 a day. Key-rate
DV01s predict a day's P&L well, with an approximation error under $22,000 on 99% of days.

## Layout

```
curve/bond.py     schedules, accrued interest, price and yield (street and Treasury conventions), duration, convexity
curve/zero.py     zero curve, bootstrap from par yields, forwards
curve/nss.py      Nelson-Siegel and Svensson, constrained fit
curve/risk.py     book valuation, key-rate DV01, scenarios, PCA, historical VaR
curve/fetch.py    data download
curve/report.py   results/
```

## Tests

19 tests, including:

- the calendar (end-of-month rule, 30/360 day count)
- a 30/360 example in the Indian G-sec style
- price-yield round trips under both conventions
- duration and convexity against finite differences
- all 928 Treasury auction prices and the published accrued interest
- the bootstrap repricing every par bond, flat in gives flat out
- Svensson recovering its own parameters, and the forward curve integrating to the zero curve
- key-rate DV01s adding up to the parallel DV01
- PCA finding a planted level factor

## Run it

```
uv venv && uv pip install -e ".[dev]"
.venv/bin/python -m curve.fetch    # downloads data/, about a minute
.venv/bin/python -m curve          # about 10 seconds
.venv/bin/python -m pytest
```

The downloads stop at the dates behind `results/` (set at the top of `curve/fetch.py`), so
a fresh download gives the same numbers. The data isn't kept in the repo; without it the
auction test is skipped and the rest run.

## Limits

- The Treasury's par curve is itself a model output (a monotone convex spline fitted to
  on-the-run securities), so bootstrapping it means bootstrapping a fitted curve. Fitting
  directly to individual bond prices needs end-of-day prices for every issue. TreasuryDirect
  refused automated requests for those, and I didn't try to get around that.
- Bonds are valued off the curve instead of at market prices. No repo, no specialness, no
  bid-ask.
- Bills are treated as simple-interest instruments up to six months.
- Key-rate DV01s leak slightly into neighbouring keys because the smooth interpolation isn't
  local: the 10-year note shows -$207 at the 20-year key, against $76,320 in total.
- Historical VaR applies past curve changes in basis points to today's book, without scaling
  the moves by the level of rates.

## References

- Code of Federal Regulations, 31 CFR Part 356, Appendix B: formulas for Treasury auction prices.
- Gurkaynak, R., Sack, B. and Wright, J. (2007). The U.S. Treasury yield curve: 1961 to the present. Journal of Monetary Economics 54(8). Data: https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv
- Nelson, C. and Siegel, A. (1987). Parsimonious modeling of yield curves. Journal of Business 60(4).
- Svensson, L. (1994). Estimating and interpreting forward interest rates. NBER Working Paper 4871.
- Hagan, P. and West, G. (2006). Interpolation methods for curve construction. Applied Mathematical Finance 13(2).
- US Treasury daily par yield curve: https://home.treasury.gov/resource-center/data-chart-center/interest-rates

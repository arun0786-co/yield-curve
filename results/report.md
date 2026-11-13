# Yield curve and bond toolkit: results

US Treasury par yields 2000-01-03 to 2026-11-12, Treasury auction results, and the Federal Reserve's zero-coupon curve. Valuation date 2026-11-12.

## 1. Bond prices against the Treasury's own

928 fixed-rate note and bond auctions, 2015-01-12 to 2026-10-08 (260 reopenings, 472 settling between coupon dates).

| method | identical to 6 decimals | within 0.000001 | largest difference, per 100 |
|---|---|---|---|
| Treasury convention (simple interest for the part period) | 918 of 928 | 928 of 928 | 0.0000010 |
| street convention (compound interest for the part period) | 460 of 928 | 466 of 928 | 0.00795 |

The two conventions agree whenever settlement falls on a coupon date and differ otherwise, by up to 0.8 cents per 100 here. The Treasury formula is the one in 31 CFR 356 Appendix B; the rounding rule (dirty price and accrued interest each rounded to six decimals) was found by matching. The ten auctions that still differ are one unit away in the sixth decimal.

## 2. Today's curve

Bootstrapped from the 14 par yields of 2026-11-12 with monotone cubic (PCHIP) interpolation of par yields. Zero and forward rates are continuously compounded.

| tenor | par yield | zero rate | instantaneous forward | repricing error, bp |
|---|---|---|---|---|
| 1m | 4.12% | 4.113% | 4.261% | -1.2e-11 |
| 1.5m | 4.18% | 4.169% | 4.375% | +2.8e-12 |
| 2m | 4.26% | 4.245% | 4.440% | -5.1e-12 |
| 3m | 4.32% | 4.297% | 4.393% | -3.2e-12 |
| 4m | 4.35% | 4.319% | 4.426% | -3.3e-12 |
| 6m | 4.42% | 4.372% | 4.617% | +1.4e-13 |
| 1y | 4.65% | 4.599% | 4.912% | +1.4e-13 |
| 2y | 4.86% | 4.808% | 4.981% | +1.4e-13 |
| 3y | 4.90% | 4.847% | 4.933% | +0.0e+00 |
| 5y | 4.95% | 4.898% | 5.054% | +1.4e-13 |
| 7y | 5.02% | 4.974% | 5.212% | -1.4e-13 |
| 10y | 5.10% | 5.064% | 5.431% | +1.4e-13 |
| 20y | 5.48% | 5.569% | 5.478% | +2.8e-13 |
| 30y | 5.43% | 5.404% | 4.830% | +6.9e-14 |

Every interpolation reprices the par bonds exactly, so the choice only shows in the forward curve. Total variation of the instantaneous forward rate between 6 months and 29.5 years (the sum of all its rises and falls; the forward curve's net change over that range is -23 bp):

| par yields interpolated by | zero curve between nodes | total variation of forwards, bp |
|---|---|---|
| linear | monotone cubic in z t | 585 |
| monotone cubic (PCHIP) | monotone cubic in z t | 429 |
| natural cubic spline | monotone cubic in z t | 457 |
| monotone cubic (PCHIP) | linear in z (my first version) | 597 |
| Svensson fit (does not reprice exactly) |  | 308 |

Linear par interpolation leaves a kink in the par curve at every quoted tenor, and the forward curve turns the kink at 20 years into a spike and a two-point drop. Linear zero rates between the half-year nodes add a step to the forward curve every six months. Both are artefacts of the method, not information in the market. The 20-to-30-year segment is the least certain under every method: the curve there rests on two quotes.

| model | b0 (long run) | b1 | b2 | b3 | tau1 | tau2 | RMSE on the zero curve, bp |
|---|---|---|---|---|---|---|---|
| Nelson-Siegel, b0 and short rate kept >= 0 | 0.0000 | 0.0435 | 0.1045 |  | 25.88 |  | 9.44 |
| Svensson, b0 and short rate kept >= 0 | 0.0000 | 0.0408 | 0.0498 | 0.1645 | 1.77 | 15.35 | 2.83 |
| Svensson, unconstrained | -0.0395 | 0.0806 | 0.0727 | 0.2731 | 2.31 | 16.34 | 2.27 |

The curve falls between 20 and 30 years, so a model whose long end flattens toward b0 is pushed to a long-run rate of zero or below. With the constraint the fit costs a fraction of a basis point more and the parameters keep their meaning.

![curve](curve_today.png)

## 3. Against the Federal Reserve's zero curve

The Fed curve (Gurkaynak, Sack and Wright) is a Svensson fit to off-the-run notes and bonds; it leaves out bills and the newest issues. Zero rate here minus the Fed's, 5,722 days from 2000-01-03, in basis points:

| maturity, years | 1 | 2 | 5 | 7 | 10 | 20 | 30 |
|---|---|---|---|---|---|---|---|
| mean | -3.9 | -1.3 | -2.2 | -1.8 | -9.9 | -1.8 | -4.8 |
| mean absolute | 5.1 | 2.7 | 2.8 | 3.2 | 10.1 | 7.6 | 13.1 |
| 95th percentile of absolute | 16.7 | 7.9 | 7.9 | 13.6 | 34.8 | 21.2 | 35.9 |

The gap is a few basis points except at 10 years, where this curve is 10 bp lower on average. The Treasury's par curve is built from the on-the-run 10-year note, the most traded bond in the world, which yields less than older notes of the same maturity. The Fed curve excludes it on purpose. That gap is the on-the-run (liquidity) premium, not an error in either curve.

The Fed's published Svensson parameters show the identification problem described in `curve/nss.py`: on 1,346 of 7,005 days since 2000 one of the hump coefficients exceeds 50 (in percent), with tau1 and tau2 nearly equal and the two humps cancelling. The zero rates are fine; the parameters cannot be read. Keeping tau2 at least three times tau1 avoids it.

## 4. How the curve moves

Daily changes of zero rates at 9 tenors, 2007-01-02 to 2026-11-12 (4,970 days). Principal components:

| component | share of variance | 1 standard deviation, bp (length of the move vector) | 0.5y loading | 1y loading | 2y loading | 3y loading | 5y loading | 7y loading | 10y loading | 20y loading | 30y loading |
|---|---|---|---|---|---|---|---|---|---|---|---|
| level | 78.4% | 14.3 | +0.12 | +0.18 | +0.31 | +0.35 | +0.40 | +0.42 | +0.39 | +0.36 | +0.33 |
| slope | 13.6% | 5.9 | -0.35 | -0.41 | -0.41 | -0.31 | -0.12 | +0.05 | +0.20 | +0.41 | +0.46 |
| curvature | 4.4% | 3.4 | -0.69 | -0.40 | +0.17 | +0.25 | +0.27 | +0.19 | +0.04 | -0.22 | -0.34 |

Three components explain 96.4% of daily variance. The level component is not flat: it moves the 2- to 7-year part of the curve most, because the short end is held by policy rates and the long end moves less.

The 10-year yield was below the 2-year on 1,009 of 6,719 days since 2000.

![history](history_pca.png)

## 5. A bond book under curve shifts: bullet against barbell

Two books with the same market value and the same DV01: 100 million face of the newest 10-year note, or the newest 2-year note and 30-year bond in the amounts that match both. Bonds are valued off the bootstrapped curve, not at market prices. DV01 and key-rate DV01 are dollars gained for a 1 bp fall in rates; convexity is dollars gained from the second-order term for a 1 bp move.

| book | positions | value | DV01 | convexity, $ per bp squared | KR 0.5y | KR 1y | KR 2y | KR 3y | KR 5y | KR 7y | KR 10y | KR 20y | KR 30y |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bullet | 100.0m 4.625% 2036-08 (91282CRF0) | 97,535,982 | 76,320 | 69 | 117 | 393 | 838 | 1,959 | 3,597 | 9,999 | 59,625 | -207 | 0 |
| barbell | 52.4m 4.750% 2028-09 (91282CRP8), 46.4m 5.125% 2056-08 (912810UW6) | 97,535,982 | 76,320 | 150 | 120 | 1,051 | 9,504 | 579 | 1,851 | 3,010 | 9,776 | 16,168 | 34,261 |

P&L in dollars, full revaluation and approximations. "Key rates" is the first-order estimate from the key-rate DV01s; "+ convexity" adds the second-order term, which is defined for parallel moves only.

| scenario | bullet: full | key rates | + convexity | barbell: full | key rates | + convexity |
|---|---|---|---|---|---|---|
| parallel +100 bp | -7,298,450 | -7,631,981 | -7,287,948 | -6,940,579 | -7,631,980 | -6,881,422 |
| parallel -100 bp | 7,987,028 | 7,631,981 | 7,976,014 | 8,450,298 | 7,631,980 | 8,382,538 |
| parallel +200 bp | -13,969,907 | -15,263,962 | -13,887,829 | -12,705,871 | -15,263,960 | -12,261,729 |
| bear steepener (long end +50 bp) | -2,612,455 | -2,655,715 |  | -2,969,878 | -3,130,546 |  |
| bull flattener (long end -50 bp) | 2,699,971 | 2,655,715 |  | 3,305,710 | 3,130,546 |  |
| twist steepener (-25 / +25 bp) | -743,694 | -747,720 |  | -1,184,922 | -1,222,551 |  |
| belly up 25 bp (butterfly) | -1,250,287 | -1,259,427 |  | -508,305 | -510,942 |  |
| PCA level +2 sd | -855,064 | -859,464 |  | -748,416 | -755,705 |  |
| PCA level -2 sd | 863,896 | 859,464 |  | 763,113 | 755,705 |  |
| PCA slope +2 sd | -128,380 | -128,543 |  | -234,218 | -236,156 |  |
| PCA slope -2 sd | 128,706 | 128,543 |  | 238,113 | 236,156 |  |
| PCA curvature +2 sd | -40,749 | -40,761 |  | 84,173 | 83,879 |  |
| PCA curvature -2 sd | 40,772 | 40,761 |  | -83,587 | -83,879 |  |

Historical simulation: each of the 4,970 daily curve changes since 2007 applied to today's curve, one-day horizon.

| book | VaR 99% | ES 99% | VaR 99%, key-rate approximation | ES 99%, key-rate approximation | 99th percentile of approximation error | largest approximation error |
|---|---|---|---|---|---|---|
| bullet | 1,095,744 | 1,364,635 | 1,102,918 | 1,376,441 | 10,390 | 96,549 |
| barbell | 968,900 | 1,206,319 | 985,575 | 1,230,721 | 21,918 | 82,957 |

Barbell minus bullet, daily: mean 1,056, standard deviation 129,167, barbell ahead on 51% of days. Matching DV01 removes the level risk but leaves the books exposed to slope and curvature, and those dominate their difference.

![barbell](barbell_bullet.png)

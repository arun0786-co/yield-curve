"""Everything in results/: the bond-math check, today's curve, history, PCA and a bond book under curve shifts."""

from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import nss
from .bond import Bond, treasury_auction_price
from .risk import KEYS, Book, bump_from, historical_pnl, pca, scenarios, var_es, zero_history
from .zero import bootstrap

ACCENT, DARK, GREY, LIGHT = "#b3261e", "#222222", "#8a8a8a", "#d9d9d9"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.bbox": "tight", "text.color": DARK, "axes.labelcolor": DARK,
                     "axes.edgecolor": DARK, "xtick.color": DARK, "ytick.color": DARK, "axes.titlesize": 9})
PCT = matplotlib.ticker.PercentFormatter(1.0, decimals=1)


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows])


def money(x):
    return f"{x:,.0f}"


def auction_check(a: pd.DataFrame) -> list:
    calc = np.array([treasury_auction_price(Bond.from_auction(r), r.high_yield / 100, date.fromisoformat(r.issue_date)) for _, r in a.iterrows()])
    street = np.array([Bond(r.int_rate / 100, date.fromisoformat(r.maturity_date), dated=date.fromisoformat(r.dated_date)).price(
        r.high_yield / 100, date.fromisoformat(r.issue_date)) for _, r in a.iterrows()])
    pub = a.price_per100.to_numpy()
    mid = a.issue_date != a.dated_date
    return [
        f"{len(a)} fixed-rate note and bond auctions, {a.auction_date.min()} to {a.auction_date.max()} "
        f"({int((a.reopening == 'Yes').sum())} reopenings, {int(mid.sum())} settling between coupon dates).", "",
        table(["method", "identical to 6 decimals", "within 0.000001", "largest difference, per 100"], [
            ["Treasury convention (simple interest for the part period)", f"{int((np.round(calc, 6) == np.round(pub, 6)).sum())} of {len(a)}",
             f"{int((np.abs(calc - pub) < 1.0000001e-6).sum())} of {len(a)}", f"{np.abs(calc - pub).max():.7f}"],
            ["street convention (compound interest for the part period)", f"{int((np.round(street, 6) == np.round(pub, 6)).sum())} of {len(a)}",
             f"{int((np.abs(street - pub) < 1.0000001e-6).sum())} of {len(a)}", f"{np.abs(street - pub).max():.5f}"],
        ]), "",
        "The two conventions agree whenever settlement falls on a coupon date and differ otherwise, by up to "
        f"{np.abs(street - pub)[mid.to_numpy()].max() * 100:.1f} cents per 100 here. The Treasury formula is the one in 31 CFR 356 Appendix B; "
        "the rounding rule (dirty price and accrued interest each rounded to six decimals) was found by matching. "
        "The ten auctions that still differ are one unit away in the sixth decimal.", ""]


def run(data="data", out_dir="results", log=print):
    out = Path(out_dir)
    out.mkdir(exist_ok=True)
    par = pd.read_csv(Path(data) / "par_yields.csv", index_col=0, parse_dates=True)
    gsw = pd.read_csv(Path(data) / "gsw_zero.csv", index_col=0, parse_dates=True)
    auctions = pd.read_csv(Path(data) / "auctions.csv")
    tenors = np.array([float(c) for c in par.columns])
    today = par.index[-1]
    settle = today.date()
    row = par.iloc[-1].to_numpy()
    md = ["# Yield curve and bond toolkit: results", "",
          f"US Treasury par yields {par.index[0].date()} to {today.date()}, Treasury auction results, and the Federal Reserve's zero-coupon curve. "
          f"Valuation date {today.date()}.", ""]

    # 1. bond math
    md += ["## 1. Bond prices against the Treasury's own", ""] + auction_check(auctions)

    # 2. today's curve
    curves = {m: bootstrap(tenors, row, m) for m in ("linear", "pchip", "spline")}
    c = curves["pchip"]
    fine = np.linspace(0.05, 30, 600)
    ns, ns_rmse = nss.fit(c.t, c.z, svensson=False)
    sv, sv_rmse = nss.fit(c.t, c.z, svensson=True)
    svf, svf_rmse = nss.fit(c.t, c.z, svensson=True, nonneg=False)
    rows = [[f"{t:g}y" if t >= 1 else f"{round(t * 12, 1):g}m", f"{y:.2%}", f"{c.zero(t):.3%}", f"{c.inst_forward(max(t, 0.1)):.3%}",
             f"{(c.par_yield(t) - y) * 1e4:+.1e}"] for t, y in zip(tenors, row) if np.isfinite(y)]
    md += ["## 2. Today's curve", "", f"Bootstrapped from the {int(np.isfinite(row).sum())} par yields of {today.date()} "
           "with monotone cubic (PCHIP) interpolation of par yields. Zero and forward rates are continuously compounded.", "",
           table(["tenor", "par yield", "zero rate", "instantaneous forward", "repricing error, bp"], rows), ""]
    grid = np.arange(0.5, 29.5, 0.01)
    tv = lambda f: float(np.abs(np.diff(f(grid))).sum()) * 1e4
    rough = curves["pchip"].__class__(curves["pchip"].t, curves["pchip"].z, smooth=False)
    md += ["Every interpolation reprices the par bonds exactly, so the choice only shows in the forward curve. "
           "Total variation of the instantaneous forward rate between 6 months and 29.5 years (the sum of all its rises and falls; "
           "the forward curve's net change over that range is "
           f"{(c.inst_forward(29.5) - c.inst_forward(0.5)) * 1e4:+.0f} bp):", "",
           table(["par yields interpolated by", "zero curve between nodes", "total variation of forwards, bp"],
                 [["linear", "monotone cubic in z t", f"{tv(curves['linear'].inst_forward):.0f}"],
                  ["monotone cubic (PCHIP)", "monotone cubic in z t", f"{tv(curves['pchip'].inst_forward):.0f}"],
                  ["natural cubic spline", "monotone cubic in z t", f"{tv(curves['spline'].inst_forward):.0f}"],
                  ["monotone cubic (PCHIP)", "linear in z (my first version)", f"{tv(rough.inst_forward):.0f}"],
                  ["Svensson fit (does not reprice exactly)", "", f"{tv(sv.inst_forward):.0f}"]]), "",
           "Linear par interpolation leaves a kink in the par curve at every quoted tenor, and the forward curve turns the kink at 20 years into a spike "
           "and a two-point drop. Linear zero rates between the half-year nodes add a step to the forward curve every six months. "
           "Both are artefacts of the method, not information in the market. The 20-to-30-year segment is the least certain under every method: "
           "the curve there rests on two quotes.", ""]
    md += [table(["model", "b0 (long run)", "b1", "b2", "b3", "tau1", "tau2", "RMSE on the zero curve, bp"], [
        ["Nelson-Siegel, b0 and short rate kept >= 0", f"{ns.b0:.4f}", f"{ns.b1:.4f}", f"{ns.b2:.4f}", "", f"{ns.tau1:.2f}", "", f"{ns_rmse * 1e4:.2f}"],
        ["Svensson, b0 and short rate kept >= 0", f"{sv.b0:.4f}", f"{sv.b1:.4f}", f"{sv.b2:.4f}", f"{sv.b3:.4f}", f"{sv.tau1:.2f}", f"{sv.tau2:.2f}", f"{sv_rmse * 1e4:.2f}"],
        ["Svensson, unconstrained", f"{svf.b0:.4f}", f"{svf.b1:.4f}", f"{svf.b2:.4f}", f"{svf.b3:.4f}", f"{svf.tau1:.2f}", f"{svf.tau2:.2f}", f"{svf_rmse * 1e4:.2f}"],
    ]), "", "The curve falls between 20 and 30 years, so a model whose long end flattens toward b0 is pushed to a long-run rate of zero or below. "
           "With the constraint the fit costs a fraction of a basis point more and the parameters keep their meaning.", ""]

    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.3))
    ok = np.isfinite(row)
    a.scatter(tenors[ok], row[ok], color=DARK, s=14, zorder=3, label="par yields (Treasury)")
    a.plot(fine, c.zero(fine), color=ACCENT, lw=1.3, label="zero rate, bootstrapped")
    a.plot(fine, sv.zero(fine), color=GREY, lw=1, ls="--", label="Svensson fit")
    a.set_title(f"US Treasury curve, {today.date()}", loc="left")
    a.set_xlabel("years")
    a.yaxis.set_major_formatter(PCT)
    a.legend(frameon=False, fontsize=8)
    for m, color, lw in (("linear", LIGHT, 1.0), ("spline", GREY, 0.9), ("pchip", ACCENT, 1.3)):
        b.plot(fine, curves[m].inst_forward(fine), color=color, lw=lw, label=f"{m} interpolation of par yields")
    b.plot(fine, sv.inst_forward(fine), color=DARK, lw=0.9, ls="--", label="Svensson")
    b.set_title("instantaneous forward rates: same par yields, different curves", loc="left")
    b.set_xlabel("years")
    b.yaxis.set_major_formatter(PCT)
    b.legend(frameon=False, fontsize=7)
    fig.savefig(out / "curve_today.png")
    plt.close(fig)
    md += ["![curve](curve_today.png)", ""]

    # 3. against the Federal Reserve curve
    ks = np.arange(1, 31)
    common = par.index.intersection(gsw.index)
    gaps, dates = [], []
    for d in common:
        y = par.loc[d].to_numpy()
        if not (np.isfinite(y[np.isclose(tenors, 30)]).all() and np.isfinite(y[np.isclose(tenors, 0.5)]).all()):
            continue
        g = gsw.loc[d, [f"SVENY{k:02d}" for k in ks]].to_numpy(dtype=float)
        gaps.append((bootstrap(tenors, y).zero(ks) - g) * 1e4)
        dates.append(d)
    gaps = pd.DataFrame(gaps, index=dates, columns=ks)
    show = [1, 2, 5, 7, 10, 20, 30]
    big_beta = int(((gsw.BETA2.abs() > 50) | (gsw.BETA3.abs() > 50)).sum())
    md += ["## 3. Against the Federal Reserve's zero curve", "",
           f"The Fed curve (Gurkaynak, Sack and Wright) is a Svensson fit to off-the-run notes and bonds; it leaves out bills and the newest issues. "
           f"Zero rate here minus the Fed's, {len(gaps):,} days from {dates[0].date()}, in basis points:", "",
           table(["maturity, years"] + [str(k) for k in show],
                 [["mean"] + [f"{gaps[k].mean():+.1f}" for k in show], ["mean absolute"] + [f"{gaps[k].abs().mean():.1f}" for k in show],
                  ["95th percentile of absolute"] + [f"{gaps[k].abs().quantile(0.95):.1f}" for k in show]]), "",
           f"The gap is a few basis points except at 10 years, where this curve is {abs(gaps[10].mean()):.0f} bp lower on average. The Treasury's par curve "
           "is built from the on-the-run 10-year note, the most traded bond in the world, which yields less than older notes of the same maturity. "
           "The Fed curve excludes it on purpose. That gap is the on-the-run (liquidity) premium, not an error in either curve.", "",
           f"The Fed's published Svensson parameters show the identification problem described in `curve/nss.py`: on {big_beta:,} of {len(gsw):,} days "
           "since 2000 one of the hump coefficients exceeds 50 (in percent), with tau1 and tau2 nearly equal and the two humps cancelling. "
           "The zero rates are fine; the parameters cannot be read. Keeping tau2 at least three times tau1 avoids it.", ""]

    # 4. history and PCA
    hist = zero_history(par)
    chg = hist.diff().dropna().loc["2007-01-01":]
    p = pca(chg)
    sd_bp = p["sd"] * 1e4
    md += ["## 4. How the curve moves", "",
           f"Daily changes of zero rates at {len(KEYS)} tenors, {chg.index[0].date()} to {chg.index[-1].date()} ({len(chg):,} days). Principal components:", "",
           table(["component", "share of variance", "1 standard deviation, bp (length of the move vector)"] + [f"{k:g}y loading" for k in KEYS],
                 [[n, f"{p['explained'][i]:.1%}", f"{sd_bp[i]:.1f}"] + [f"{v:+.2f}" for v in p["loadings"][:, i]]
                  for i, n in enumerate(["level", "slope", "curvature"])]), "",
           f"Three components explain {p['explained'][:3].sum():.1%} of daily variance. The level component is not flat: it moves the 2- to 7-year "
           "part of the curve most, because the short end is held by policy rates and the long end moves less.", ""]
    inv = (par["10.0000"] - par["2.0000"]).dropna()
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3), gridspec_kw={"width_ratios": [1.6, 1]})
    for col, color, lab in (("2.0000", GREY, "2 years"), ("10.0000", ACCENT, "10 years"), ("30.0000", DARK, "30 years")):
        a.plot(par.index, par[col], color=color, lw=0.8, label=lab)
    a.fill_between(inv.index, 0, 0.002, where=inv < 0, color=LIGHT, step="mid", label="10y below 2y")
    a.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    a.set_title("par yields since 2000", loc="left")
    a.legend(frameon=False, fontsize=7, ncol=2)
    for i, (color, lab) in enumerate(((ACCENT, "level"), (DARK, "slope"), (GREY, "curvature"))):
        b.plot(KEYS, p["loadings"][:, i], color=color, marker="o", ms=3, lw=1.1, label=f"{lab} ({p['explained'][i]:.0%})")
    b.axhline(0, color=LIGHT, lw=0.8)
    b.set_xscale("log")
    b.set_xticks([0.5, 1, 2, 5, 10, 30], ["0.5", "1", "2", "5", "10", "30"])
    b.minorticks_off()
    b.set_xlabel("maturity, years")
    b.set_title("principal components of daily changes", loc="left")
    b.legend(frameon=False, fontsize=7)
    fig.savefig(out / "history_pca.png")
    plt.close(fig)
    md += [f"The 10-year yield was below the 2-year on {int((inv < 0).sum()):,} of {len(inv):,} days since 2000.", "", "![history](history_pca.png)", ""]

    # 5. bond book: bullet against barbell
    orig = auctions[auctions.reopening == "No"]
    pick = {term: orig[orig.security_term == term].sort_values("issue_date").iloc[-1] for term in ("2-Year", "10-Year", "30-Year")}
    bonds = {t: Bond(r.int_rate / 100, date.fromisoformat(r.maturity_date), name=f"{r.int_rate:.3f}% {r.maturity_date[:7]} ({r.cusip})")
             for t, r in pick.items()}
    unit = {t: Book([b], [1e6], settle) for t, b in bonds.items()}
    v = {t: unit[t].value(c) for t in bonds}
    d = {t: unit[t].dv01(c) for t in bonds}
    bullet_face = 100e6
    target_v, target_d = bullet_face / 1e6 * v["10-Year"], bullet_face / 1e6 * d["10-Year"]
    A = np.array([[v["2-Year"], v["30-Year"]], [d["2-Year"], d["30-Year"]]])
    n2, n30 = np.linalg.solve(A, [target_v, target_d]) * 1e6
    books = {"bullet": Book([bonds["10-Year"]], [bullet_face], settle),
             "barbell": Book([bonds["2-Year"], bonds["30-Year"]], [n2, n30], settle)}
    rows = []
    for name, bk in books.items():
        kr = bk.key_rate_dv01(c)
        rows.append([name, ", ".join(f"{f / 1e6:,.1f}m {b.name}" for b, f in zip(bk.bonds, bk.face)), money(bk.value(c)), money(bk.dv01(c)),
                     money(bk.convexity_value(c) * 1e-8)] + [money(x) for x in kr])
    md += ["## 5. A bond book under curve shifts: bullet against barbell", "",
           "Two books with the same market value and the same DV01: 100 million face of the newest 10-year note, or the newest 2-year note and "
           "30-year bond in the amounts that match both. Bonds are valued off the bootstrapped curve, not at market prices. "
           "DV01 and key-rate DV01 are dollars gained for a 1 bp fall in rates; convexity is dollars gained from the second-order term for a 1 bp move.", "",
           table(["book", "positions", "value", "DV01", "convexity, $ per bp squared"] + [f"KR {k:g}y" for k in KEYS], rows), ""]

    rows = []
    sc = scenarios()
    for i, n in enumerate(["level", "slope", "curvature"]):
        for sgn in (1, -1):
            sc[f"PCA {n} {'+' if sgn > 0 else '-'}2 sd"] = sgn * 2 * p["sd"][i] * p["loadings"][:, i]
    for name, move in sc.items():
        r = [name]
        for bk in books.values():
            full = bk.pnl(c, bump_from(KEYS, move))
            kr = bk.key_rate_dv01(c)
            first = -(kr * move * 1e4).sum()
            par_shift = move.mean() if np.allclose(move, move[0]) else None
            second = first + 0.5 * bk.convexity_value(c) * par_shift**2 if par_shift is not None else None
            r += [money(full), money(first), money(second) if second is not None else ""]
        rows.append(r)
    md += ["P&L in dollars, full revaluation and approximations. \"Key rates\" is the first-order estimate from the key-rate DV01s; "
           "\"+ convexity\" adds the second-order term, which is defined for parallel moves only.", "",
           table(["scenario", "bullet: full", "key rates", "+ convexity", "barbell: full", "key rates", "+ convexity"], rows), ""]

    pnl = {k: historical_pnl(bk, c, chg) for k, bk in books.items()}
    rows = []
    for k, (full, approx) in pnl.items():
        var, es = var_es(full)
        va, ea = var_es(approx)
        err = np.abs(full - approx)
        rows.append([k, money(var), money(es), money(va), money(ea), money(np.quantile(err, 0.99)), money(err.max())])
    diff = pnl["barbell"][0] - pnl["bullet"][0]
    md += [f"Historical simulation: each of the {len(chg):,} daily curve changes since 2007 applied to today's curve, one-day horizon.", "",
           table(["book", "VaR 99%", "ES 99%", "VaR 99%, key-rate approximation", "ES 99%, key-rate approximation",
                  "99th percentile of approximation error", "largest approximation error"], rows), "",
           f"Barbell minus bullet, daily: mean {money(diff.mean())}, standard deviation {money(diff.std())}, "
           f"barbell ahead on {(diff > 0).mean():.0%} of days. Matching DV01 removes the level risk but leaves the books exposed to slope and curvature, "
           "and those dominate their difference.", ""]
    fig, ax = plt.subplots(figsize=(8, 2.8))
    bins = np.linspace(np.quantile(diff, 0.002), np.quantile(diff, 0.998), 40)
    ax.hist(diff, bins=bins, color=GREY)
    ax.axvline(0, color=DARK, lw=0.8)
    ax.set_title("daily P&L of the barbell minus the bullet, historical curve moves applied to today's books", loc="left")
    ax.set_xlabel("dollars")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{x / 1e3:,.0f}k"))
    fig.savefig(out / "barbell_bullet.png")
    plt.close(fig)
    md += ["![barbell](barbell_bullet.png)", ""]
    hist.round(6).to_csv(out / "zero_history.csv")
    (out / "report.md").write_text("\n".join(md))
    log(f"wrote {out}/report.md")


if __name__ == "__main__":
    run()

"""Download the data into data/.

    python -m curve.fetch

data/par_yields.csv   US Treasury daily par yield curve, 2000 to 12 Nov 2026 (home.treasury.gov)
data/auctions.csv     Treasury note and bond auctions, 2015 to 8 Oct 2026, with coupon, yield and price
                      (api.fiscaldata.treasury.gov)
data/gsw_zero.csv     Federal Reserve zero-coupon curve, 2000 to 6 Nov 2026 (federalreserve.gov, feds200628)

The end dates are the ones behind results/. Move them forward to bring the data up to date.

Both are official US Treasury publications. They are used because the Indian sources (FBIL,
CCIL, RBI DBIE) only serve their curves through JavaScript pages with no plain download.
"""

import io
import json
import time
import subprocess
from datetime import date
from pathlib import Path

import pandas as pd

UA = {"User-Agent": "yield-curve-toolkit/0.1"}
PAR_END, AUCTIONS_END, GSW_END = "2026-11-12", "2026-10-08", "2026-11-06"
COLS = {"1 Mo": 1 / 12, "1.5 Month": 1.5 / 12, "2 Mo": 2 / 12, "3 Mo": 0.25, "4 Mo": 4 / 12, "6 Mo": 0.5, "1 Yr": 1, "2 Yr": 2,
        "3 Yr": 3, "5 Yr": 5, "7 Yr": 7, "10 Yr": 10, "20 Yr": 20, "30 Yr": 30}


def get(url) -> bytes:
    """Fetch with curl, which verifies certificates against the system store. Python's own
    store rejected the chain for api.fiscaldata.treasury.gov on this machine."""
    r = subprocess.run(["curl", "-fsS", "--retry", "3", "-m", "120", "-A", UA["User-Agent"], url], capture_output=True, check=True)
    return r.stdout


def par_yields(first=2000, last=None) -> pd.DataFrame:
    last = last or date.today().year
    frames = []
    for y in range(first, last + 1):
        url = ("https://home.treasury.gov/resource-center/data-chart-center/interest-rates/daily-treasury-rates.csv/"
               f"{y}/all?type=daily_treasury_yield_curve&field_tdr_date_value={y}&page&_format=csv")
        frames.append(pd.read_csv(io.BytesIO(get(url))))
        time.sleep(0.5)
    df = pd.concat(frames)
    df["Date"] = pd.to_datetime(df["Date"], format="%m/%d/%Y")
    df = df.set_index("Date").sort_index()
    df = df[[c for c in COLS if c in df.columns]]
    df.columns = [f"{COLS[c]:.4f}" for c in df.columns]      # column name = tenor in years
    return df / 100


def auctions() -> pd.DataFrame:
    base = "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/accounting/od/auctions_query"
    fields = ("cusip,security_type,security_term,auction_date,issue_date,dated_date,maturity_date,first_int_payment_date,int_rate,high_yield,"
              "price_per100,accrued_int_per1000,reopening,inflation_index_security,floating_rate,total_accepted")
    rows, page = [], 1
    while True:
        url = (f"{base}?fields={fields}&filter=security_type:in:(Note,Bond),auction_date:gte:2015-01-01"
               f"&sort=-auction_date&page%5Bsize%5D=1000&page%5Bnumber%5D={page}")
        d = json.loads(get(url))
        rows += d["data"]
        if page >= d["meta"]["total-pages"]:
            break
        page += 1
    a = pd.DataFrame(rows).replace("null", pd.NA)
    for c in ("int_rate", "high_yield", "price_per100", "accrued_int_per1000", "total_accepted"):
        a[c] = pd.to_numeric(a[c], errors="coerce")
    # fixed-rate nominal notes and bonds only: no inflation-linked, no floating-rate notes
    a = a[(a.inflation_index_security != "Yes") & (a.floating_rate != "Yes")]
    return a.dropna(subset=["int_rate", "high_yield", "price_per100"])


def gsw(first="2000-01-01") -> pd.DataFrame:
    """Federal Reserve staff zero-coupon curve (Gurkaynak, Sack and Wright, 2007): zero yields 1 to 30 years
    and the Svensson parameters. Continuously compounded, in decimals."""
    raw = get("https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv")
    df = pd.read_csv(io.BytesIO(raw), skiprows=9, index_col=0, parse_dates=True)
    keep = [f"SVENY{k:02d}" for k in range(1, 31)] + ["BETA0", "BETA1", "BETA2", "BETA3", "TAU1", "TAU2"]
    df = df.loc[first:, keep]
    df[keep[:30]] = df[keep[:30]] / 100
    return df.round(6)


def main(out_dir="data"):
    out = Path(out_dir)
    out.mkdir(exist_ok=True)
    p = par_yields(last=int(PAR_END[:4])).loc[:PAR_END]
    p.round(5).to_csv(out / "par_yields.csv")
    print(f"par yields: {len(p)} days, {p.index[0].date()} to {p.index[-1].date()}")
    a = auctions()
    a = a[a.auction_date <= AUCTIONS_END]
    a.to_csv(out / "auctions.csv", index=False)
    g = gsw().loc[:GSW_END]
    g.to_csv(out / "gsw_zero.csv")
    print(f"gsw: {len(g)} days of Federal Reserve zero-coupon yields, {g.index[0].date()} to {g.index[-1].date()}")
    print(f"auctions: {len(a)} notes and bonds with a published price")


if __name__ == "__main__":
    main()

"""Command line: ``lfpspy data/*.mseed --out results.csv --figures figs``."""

from __future__ import annotations

import argparse
import logging
import sys

from . import __version__
from .pipeline import Settings, batch


def _pair(text: str) -> tuple:
    lo, hi = (float(v) for v in text.split(","))
    return (lo, hi)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="lfpspy", description="Batch LFPS processing.")
    p.add_argument("sources", nargs="+", help="files, folders or glob patterns")
    p.add_argument("--inventory", help="StationXML for response removal and coordinates")
    p.add_argument("--out", default="lfpspy_results.csv", help="CSV (or .xlsx) output table")
    p.add_argument("--figures", help="folder for per-station figures")
    p.add_argument("--window", type=float, default=60.0, help="window length in s (60)")
    p.add_argument("--overlap", type=float, default=0.5)
    p.add_argument("--filter-band", type=_pair, default=(0.5, 10.0), help="low,high Hz")
    p.add_argument("--vh-band", type=_pair, default=(1.0, 6.0), help="low,high Hz")
    p.add_argument("--psd-band", type=_pair, default=(1.0, 4.0), help="low,high Hz")
    p.add_argument("--n-vh", type=float, default=2.0)
    p.add_argument("--n-psd", type=float, default=2.0)
    p.add_argument("--no-reject", action="store_true")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("--version", action="version", version=f"lfpspy {__version__}")
    a = p.parse_args(argv)

    logging.basicConfig(level=logging.INFO if a.verbose else logging.WARNING,
                        format="%(levelname)s %(message)s")
    s = Settings(window_length=a.window, overlap=a.overlap, filter_band=a.filter_band,
                 vh_band=a.vh_band, psd_band=a.psd_band, n_vh=a.n_vh, n_psd=a.n_psd,
                 reject=not a.no_reject)
    sources = []
    from .pipeline import _expand

    for src in a.sources:
        sources.extend(_expand(src))
    df = batch(sources, inventory=a.inventory, settings=s, figures=a.figures, n_jobs=a.jobs)
    if a.out.lower().endswith(".xlsx"):
        df.to_excel(a.out, index=False)
    else:
        df.to_csv(a.out, index=False)
    failed = (df["error"] != "").sum()
    print(f"Wrote {len(df)} stations to {a.out} ({failed} failed)")
    return 1 if failed == len(df) else 0


if __name__ == "__main__":
    sys.exit(main())

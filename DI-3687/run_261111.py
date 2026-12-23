"""
One-off: search DNAnexus for the failed run 261111_A01295_0876_BHHN5VDMX2 (CEN), then count the samples with mate mapped
to a different chromosome flagged by the current raw count rule and by the proposed mean + 3 SD percentage threshold.

The run has no QC status file, so only the flagstat file is searched for. All samples, apart from controls, are counted.
The thresholds come from the included samples in output/plots/flagstat_with_pct.tsv (the usual dataset, which doesn't
contain this run). Everything is written to output/run_261111_0876/, nothing else in output/ is touched.
"""

import logging
from pathlib import Path

import pandas as pd

from dx_search import load_config, search
from flagstat_plot import add_pct_columns, split_by_qc
from flagstat_reader import gather_flagstats
from prepare_tables import add_project_sample_key, check_unique_sample_keys, remove_controls

CONFIG = Path("dx_search/configs/run_261111_flagstat.py")
OUTPUT = Path("output/run_261111_0876")
REFERENCE = Path("output/plots/flagstat_with_pct.tsv")

# Mate mapped to a different chromosome: raw count column, raw count threshold (reads, current rule), percentage column
NAME = "Mate mapped to a different chromosome"
COUNT_COL = "with mate mapped to a different chr_passed"
RAW_THRESHOLD = 1.32e6
PCT_COL = "mate_diff_chr_pct"


def main():
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    OUTPUT.mkdir(parents=True, exist_ok=True)

    df = gather_flagstats(search(load_config(CONFIG))["files"])
    run_df, _ = remove_controls(add_project_sample_key(df))
    check_unique_sample_keys(run_df, "flagstat")
    run_df = add_pct_columns(run_df)
    run_df.to_csv(OUTPUT / "flagstat_with_pct.tsv", sep="\t", index=False)

    # Thresholds from the usual dataset's included samples
    reference_included, _ = split_by_qc(pd.read_csv(REFERENCE, sep="\t"))
    if len(reference_included) < 2:
        raise SystemExit(
            "Need at least 2 included reference samples to calculate a standard deviation, "
            f"found {len(reference_included)}"
        )

    print(f"\nRun samples: {len(run_df)} (controls removed)")
    mean, std = reference_included[PCT_COL].mean(), reference_included[PCT_COL].std()
    threshold = round(mean + 3 * std, 2)
    raw = run_df[COUNT_COL] >= RAW_THRESHOLD
    pct = run_df[PCT_COL] >= threshold
    values = run_df[PCT_COL]
    print(f"\n**{NAME}**\n")
    print(
        f"| N samples | Raw count (≥ {RAW_THRESHOLD / 1e6:.2f}M reads) | Mean + 3 SD (≥{threshold}%) "
        "| Flagged by both | Raw count only | Mean + 3 SD only |"
    )
    print("|---|---|---|---|---|---|")
    print(
        f"| {len(run_df)} | {raw.sum()} | {pct.sum()} | {(raw & pct).sum()} | {(raw & ~pct).sum()} "
        f"| {(~raw & pct).sum()} |"
    )
    print(f"\nThis run: median {values.median():.2f}%, range {values.min():.2f} - {values.max():.2f}%")
    print(f"\nWritten to {OUTPUT}/")


if __name__ == "__main__":
    main()

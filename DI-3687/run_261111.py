"""
One-off: search DNAnexus for the failed run 261111_A01295_0876_BHHN5VDMX2 (CEN), then count the samples flagged by the
current raw count rules and by the proposed mean + 3 SD percentage thresholds.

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

# metric name, raw count column, raw count threshold (reads, current rule), percentage column
METRICS = [
    ("Supplementary alignments", "supplementary_passed", 0.65e6, "supplementary_pct"),
    (
        "Mate mapped to a different chromosome",
        "with mate mapped to a different chr_passed",
        1.32e6,
        "mate_diff_chr_pct",
    ),
]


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

    print(f"\nRun samples: {len(run_df)} (controls removed)")
    for name, count_col, raw_threshold, pct_col in METRICS:
        mean, std = reference_included[pct_col].mean(), reference_included[pct_col].std()
        threshold = round(mean + 3 * std, 2)
        raw = run_df[count_col] >= raw_threshold
        pct = run_df[pct_col] > threshold
        print(
            f"\n{name}: raw >= {raw_threshold / 1e6:.2f}M reads, mean + 3 SD > {threshold}% "
            f"(reference mean {mean:.4f}, SD {std:.4f})"
        )
        print(
            f"  raw {raw.sum()}, 3SD {pct.sum()}, both {(raw & pct).sum()}, raw only {(raw & ~pct).sum()}, "
            f"3SD only {(~raw & pct).sum()} of {len(run_df)}"
        )
        values = run_df[pct_col]
        print(f"  this run: median {values.median():.2f}%, range {values.min():.2f} - {values.max():.2f}%")
    print(f"\nWritten to {OUTPUT}/")


if __name__ == "__main__":
    main()

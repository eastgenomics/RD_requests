from pathlib import Path

import pandas as pd

from flagstat_plot import PLOT_METRICS, add_pct_columns, make_plot, validate_thresholds
from plot_thresholds import THRESHOLDS

OUTPUT = Path("output")


def make_plots(kept, thresholds=THRESHOLDS):
    """
    Write the percentage table and one plot per metric from the filtered flagstat table.

    Parameters
    ----------
    kept : pd.DataFrame
        Flagstat table with QC_Status joined on (see qc_status.add_qc_status)
    thresholds : list of dict
        Threshold lines to draw, each on the plot of its metric (default plot_thresholds.THRESHOLDS)

    Returns
    -------
    pd.DataFrame
        The table with the percentage columns added

    Raises
    ------
    ValueError
        If a threshold entry is not valid (see flagstat_plot.validate_thresholds)
    """
    validate_thresholds(thresholds)
    (OUTPUT / "plots").mkdir(parents=True, exist_ok=True)
    plot_df = add_pct_columns(kept)
    plot_df.to_csv(OUTPUT / "plots" / "flagstat_with_pct.tsv", sep="\t", index=False)
    for column, metric in PLOT_METRICS.items():
        metric_thresholds = [threshold for threshold in thresholds if threshold["metric"] == column]
        make_plot(plot_df, column, metric["title"], metric_thresholds).write_html(OUTPUT / "plots" / f"{column}.html")
    return plot_df


if __name__ == "__main__":
    # Replot from the saved output of run.py without searching DNAnexus
    make_plots(pd.read_csv(OUTPUT / "flagstat_qc_merged_filtered.tsv", sep="\t", parse_dates=["project_created"]))

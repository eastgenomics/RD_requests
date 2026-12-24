import textwrap

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

# QC statuses plotted as coloured dots and excluded from the statistics (boxes, mean and SD)
QC_COLOURS = {"FAIL": "red", "CANCELLED": "red", "WARNING": "orange"}

# Standard deviations from the mean to draw lines at
SD_LINES = (1, 2, 3)

# Colours of the statistics lines. Each is a legend entry that can be clicked on and off
MEDIAN_COLOUR = "blue"
MEAN_COLOUR = "green"
SD_COLOUR = "gray"

# Percentage columns to add and plot: name -> count column. Percentages are count / flagstat_total * 100,
# the same denominator MultiQC uses for its "Percentage of total" flagstat table.
PLOT_METRICS = {
    "supplementary_pct": {
        "count_column": "supplementary_passed",
        "title": "Supplementary alignments (% of total reads)",
    },
    "mate_diff_chr_pct": {
        "count_column": "with mate mapped to a different chr_passed",
        "title": "Mate mapped to a different chromosome (% of total reads)",
    },
    "mate_diff_chr_mapq5_pct": {
        "count_column": "with mate mapped to a different chr (mapQ >= 5)_passed",
        "title": "Mate mapped to a different chromosome, mapQ >= 5 (% of total reads)",
    },
}


def add_pct_columns(df, metrics=PLOT_METRICS):
    """
    Add each metric's percentage of flagstat_total as a new column.

    Parameters
    ----------
    df : pd.DataFrame
        Flagstat table with run, Sample, flagstat_total and each metric's count column
    metrics : dict
        Maps each new percentage column name to a dict with its count_column and title (default PLOT_METRICS)

    Returns
    -------
    pd.DataFrame
        Copy of df with one percentage column per metric

    Raises
    ------
    ValueError
        If a required column is missing, any value is missing or not finite (naming the run, sample and column),
        or flagstat_total is 0 or less
    """
    required = ["flagstat_total", *(metric["count_column"] for metric in metrics.values())]
    missing_columns = [column for column in required if column not in df.columns]
    if missing_columns:
        raise ValueError(f"Flagstat columns not found: {missing_columns}")

    # Blank cells, or a column absent from some runs' files, would otherwise become NaN percentages that the
    # mean/SD silently skip while the samples are still counted
    numeric = df[required].apply(pd.to_numeric, errors="coerce")
    invalid = numeric.isna() | numeric.isin([float("inf"), float("-inf")])
    if invalid.any().any():
        problems = [
            f"{df.at[index, 'run']} {df.at[index, 'Sample']}: {column}"
            for column in required
            for index in df.index[invalid[column]]
        ]
        raise ValueError(f"Missing or non-finite flagstat values ({len(problems)}): {problems[:20]}")

    if (numeric["flagstat_total"] <= 0).any():
        raise ValueError("flagstat_total must be greater than 0 for every sample")

    df = df.copy()
    for pct_column, metric in metrics.items():
        df[pct_column] = numeric[metric["count_column"]] / numeric["flagstat_total"] * 100
    return df


def split_by_qc(df):
    """
    Split a flagstat table into samples included in the statistics and samples excluded from them.

    Samples with a QC_Status in QC_COLOURS (failed, cancelled, warning) are excluded from the statistics (boxes,
    mean and SD).
    Samples with no status are kept in the statistics, as they can't be judged.

    Parameters
    ----------
    df : pd.DataFrame
        Flagstat table with a QC_Status column

    Returns
    -------
    included : pd.DataFrame
        Samples included in the statistics (boxes, mean and SD)
    excluded : pd.DataFrame
        Samples excluded from the statistics (failed, cancelled and warning), plotted as coloured dots only
    """
    is_excluded = df["QC_Status"].isin(QC_COLOURS)
    return df[~is_excluded], df[is_excluded]


def _hover_text(df, status, width=60):
    """
    Hover text for samples excluded from the statistics: the sample name, the QC status and, where there is one, the
    QC reason (wrapped so a long reason stays on screen).

    Parameters
    ----------
    df : pd.DataFrame
        Excluded samples with the same QC_Status, with Sample and (optionally) Reason columns
    status : str
        The QC_Status of these samples
    width : int
        Characters per line before the reason is wrapped

    Returns
    -------
    pd.Series
        Hover text for each row, using <br> for line breaks
    """
    text = df["Sample"] + " (" + status + ")"
    if "Reason" not in df.columns:
        return text
    reason = df["Reason"].fillna("").astype(str).str.strip()
    wrapped = reason.map(lambda r: "<br>Reason: " + textwrap.fill(r, width).replace("\n", "<br>") if r else "")
    return text + wrapped


def validate_thresholds(thresholds, metrics=PLOT_METRICS):
    """
    Check the threshold entries from plot_thresholds.THRESHOLDS before any plot is made. Only the keys used by the
    plots (metric, y, x) are checked, and any other keys in an entry are ignored.

    Parameters
    ----------
    thresholds : list of dict
        Each has a metric and either y or x, and optionally colour and label
    metrics : dict
        Metrics that can be plotted, keyed by percentage column name (default PLOT_METRICS)

    Raises
    ------
    ValueError
        If an entry has an unknown metric, or does not have exactly one of y and x
    """
    for number, threshold in enumerate(thresholds, start=1):
        if threshold.get("metric") not in metrics:
            raise ValueError(
                f"Threshold {number}: metric must be one of {list(metrics)}, got {threshold.get('metric')!r}"
            )
        if ("y" in threshold) == ("x" in threshold):
            raise ValueError(f"Threshold {number}: give exactly one of 'y' and 'x'")


def _add_line(fig, name, colour, y=None, x=None, label=None, dash="solid", legendgroup=None, visible=True, legend=True):
    """
    Add a horizontal (y) or vertical (x) line across the whole plot as a trace, so that clicking its legend entry
    shows or hides it.

    A horizontal line is drawn on a hidden overlay x axis (xaxis2) and a vertical line on a hidden overlay y axis
    (yaxis2), both running 0 to 1, so the line spans the full plot however the main axes are zoomed. make_plot
    defines those two axes.

    Parameters
    ----------
    fig : plotly.graph_objects.Figure
        Figure to add the line to
    name : str
        Legend text
    colour : str
        Line colour (any CSS colour name or hex value)
    y : float, optional
        Value of a horizontal line on the y axis
    x : str, optional
        Run name of a vertical line on the x axis
    label : str, optional
        Text written at the end of the line
    dash : str
        Plotly line dash style
    legendgroup : str, optional
        Lines with the same group are shown and hidden together (default: the line's own name)
    visible : bool or str
        True to show the line when the plot opens, "legendonly" to start hidden
    legend : bool
        False to leave the line out of the legend, so it only follows its legendgroup

    Raises
    ------
    ValueError
        If neither or both of y and x are given
    """
    if (y is None) == (x is None):
        raise ValueError("Give exactly one of y and x")
    if y is not None:
        position = {"x": [0, 1], "y": [y, y], "xaxis": "x2"}
        label_position = "middle right"
    else:
        position = {"x": [x, x], "y": [0, 1], "yaxis": "y2"}
        label_position = "top center"
    fig.add_trace(
        go.Scatter(
            **position,
            mode="lines+text",
            line={"color": colour, "dash": dash, "width": 2},
            text=["", label or ""],
            textposition=label_position,
            textfont={"color": colour},
            cliponaxis=False,
            name=name,
            legendgroup=legendgroup or name,
            showlegend=legend,
            visible=visible,
            hoverinfo="skip",
        )
    )


def make_plot(df, column, title, thresholds=()):
    """
    Box plot of a metric per run (ordered by project creation). The boxes, median, mean and SD use only the samples
    from split_by_qc's included set. Failed and cancelled samples are plotted as red dots and warning samples as
    orange dots on top.

    Each of these is a separate legend entry that can be clicked on and off: the red and orange dots, the median
    line and the +/-1, 2 and 3 SD lines (both shown when the plot opens), the mean line (hidden when it opens) and each
    threshold line.

    Parameters
    ----------
    df : pd.DataFrame
        Flagstat table with the percentage column, run, project_created, Sample, QC_Status and (optionally) Reason
    column : str
        Percentage column to plot
    title : str
        Plot title, followed by the sample and run counts
    thresholds : list of dict
        Threshold lines for this metric (see plot_thresholds.THRESHOLDS), each with y or x, and optionally colour
        and label

    Returns
    -------
    plotly.graph_objects.Figure

    Raises
    ------
    ValueError
        If a threshold's x is not the name of a run in df
    """
    run_order = df.sort_values(["project_created", "run"])["run"].unique().tolist()
    included, excluded = split_by_qc(df)

    fig = px.box(
        included,
        x="run",
        y=column,
        points="all",
        category_orders={"run": run_order},
        hover_data={"Sample": True, "run": True, column: ":.3f"},
    )

    for status, status_df in excluded.groupby("QC_Status"):
        fig.add_trace(
            go.Box(
                x=status_df["run"],
                y=status_df[column],
                name=status,
                hovertext=_hover_text(status_df, status),
                hoverinfo="text+y",
                boxpoints="all",
                pointpos=0,
                jitter=0.5,
                line_width=0,
                fillcolor="rgba(0,0,0,0)",
                marker={"color": QC_COLOURS[status], "size": 7},
                legendgroup=status,
                showlegend=False,
            )
        )
        # A box trace's legend symbol is its invisible box, so add a marker-only trace for a coloured legend dot
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                name=status,
                legendgroup=status,
                marker={"color": QC_COLOURS[status], "size": 9},
                showlegend=True,
            )
        )

    median = included[column].median()
    mean, std = included[column].mean(), included[column].std()
    _add_line(fig, f"Median {median:.3f}", MEDIAN_COLOUR, y=median, label=f"<b>Median: {median:.3f}</b>")
    _add_line(fig, f"Mean {mean:.3f}", MEAN_COLOUR, y=mean, label=f"<b>Mean: {mean:.3f}</b>", visible="legendonly")

    # The SD lines share a legend group, so one legend entry shows or hides all of them
    sd_lines = [(n_sd, sign) for n_sd in SD_LINES for sign in (1, -1)]
    for number, (n_sd, sign) in enumerate(sd_lines):
        value = mean + sign * n_sd * std
        _add_line(
            fig,
            f"+/-{'/'.join(str(n) for n in SD_LINES)} SD (SD {std:.3f})",
            SD_COLOUR,
            y=value,
            label=f"<b>{'+' if sign > 0 else '-'}{n_sd}SD: {value:.3f}</b>",
            dash="dot",
            legendgroup="sd",
            legend=number == 0,
        )

    for threshold in thresholds:
        axis = "y" if "y" in threshold else "x"
        value = threshold[axis]
        if axis == "x" and value not in run_order:
            raise ValueError(f"Threshold x must be the name of a run, got {value!r}")
        name = threshold.get("label", f"{axis} = {value}")
        _add_line(fig, name, threshold.get("colour", "black"), label=f"<b>{name}</b>", **{axis: value})

    excluded_text = f", {len(excluded)} warning/failed excluded from statistics" if len(excluded) else ""
    fig.update_xaxes(tickangle=45, title_text="Run")
    fig.update_yaxes(title_text="% of total reads")
    fig.update_layout(
        title_text=f"{title} - {len(included)} samples{excluded_text}, {len(run_order)} runs",
        title_x=0.5,
        boxmode="overlay",
        # Hidden overlay axes that the horizontal (x2) and vertical (y2) lines are drawn on, see _add_line
        xaxis2={"overlaying": "x", "range": [0, 1], "visible": False, "fixedrange": True},
        yaxis2={"overlaying": "y", "range": [0, 1], "visible": False, "fixedrange": True},
        # Room on the right for the line labels
        margin={"r": 140},
    )
    return fig

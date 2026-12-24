import pandas as pd

df = pd.read_csv("output/plots/flagstat_with_pct.tsv", sep="\t")
# Mean and SD from the included samples (not FAIL/CANCELLED/WARNING); flags counted over all samples
included = df[~df["QC_Status"].isin(["FAIL", "CANCELLED", "WARNING"])]
if len(included) < 2:
    raise SystemExit(f"Need at least 2 included samples to calculate a standard deviation, found {len(included)}")

threshold = round(included["supplementary_pct"].mean() + 3 * included["supplementary_pct"].std(), 2)
raw = df["supplementary_passed"] >= 1.5e6
pct = df["supplementary_pct"] >= threshold

print("**Supplementary alignments**\n")
print(
    f"| N samples | Raw count (≥ 1.5M reads) | Mean + 3 SD (≥{threshold}%) "
    "| Flagged by both | Raw count only | Mean + 3 SD only |"
)
print("|---|---|---|---|---|---|")
print(
    f"| {len(df):,} | {raw.sum()} | {pct.sum()} | {(raw & pct).sum()} | {(raw & ~pct).sum()} | {(~raw & pct).sum()} |"
)

# Total reads, worked back from count and %
df["total_reads"] = df["supplementary_passed"] / (df["supplementary_pct"] / 100)

# Which group each sample is in
df["group"] = "Not flagged"
df.loc[raw & pct, "group"] = "Flagged by both"
df.loc[raw & ~pct, "group"] = "Flagged by raw count only"
df.loc[~raw & pct, "group"] = "Flagged by % only"

# Depth where an average sample reaches the raw threshold
mean_pct = included["supplementary_pct"].mean()
cutoff = 1.5e6 / (mean_pct / 100)
cutoff_m = round(cutoff / 1e6)
print(f"\nAverage sample reaches 1.5M at ~{cutoff_m}M total reads\n")

# Total reads per group (in millions)
summary = df.groupby("group")["total_reads"].agg(["count", "min", "median", "max"])
summary[["min", "median", "max"]] = (summary[["min", "median", "max"]] / 1e6).round(1)


summary["Median %"] = df.groupby("group")["supplementary_pct"].median().round(2)

# Number (and %) above the cut-off
n_above = (df["total_reads"] > cutoff).groupby(df["group"]).sum()
summary["above"] = [
    f"{n} ({n / total * 100:.0f}%)" for n, total in zip(n_above, summary["count"])
]

# Page column names and row order
summary = summary.rename(columns={
    "count": "N samples",
    "min": "Min total reads (M)",
    "median": "Median total reads (M)",
    "max": "Max total reads (M)",
    "above": f"N above {cutoff_m}M reads",
})
summary.index.name = "Group"
order = ["Flagged by raw count only", "Flagged by both", "Flagged by % only", "Not flagged"]
summary = summary.reindex([g for g in order if g in summary.index])

print(summary.to_markdown())
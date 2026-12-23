import pandas as pd

df = pd.read_csv("output/plots/flagstat_with_pct.tsv", sep="\t")
# Mean and SD from the included samples (not FAIL/CANCELLED/WARNING); flags counted over all samples
included = df[~df["QC_Status"].isin(["FAIL", "CANCELLED", "WARNING"])]
if len(included) < 2:
    raise SystemExit(f"Need at least 2 included samples to calculate a standard deviation, found {len(included)}")

threshold = round(included["supplementary_pct"].mean() + 3 * included["supplementary_pct"].std(), 2)
raw = df["supplementary_passed"] >= 0.65e6
pct = df["supplementary_pct"] >= threshold

print("**Supplementary alignments**\n")
print(
    f"| N samples | Raw count (≥ 0.65M reads) | Mean + 3 SD (≥{threshold}%) "
    "| Flagged by both | Raw count only | Mean + 3 SD only |"
)
print("|---|---|---|---|---|---|")
print(
    f"| {len(df):,} | {raw.sum()} | {pct.sum()} | {(raw & pct).sum()} | {(raw & ~pct).sum()} | {(~raw & pct).sum()} |"
)

import pandas as pd

df = pd.read_csv("output/plots/flagstat_with_pct.tsv", sep="\t")
# Mean and SD from the included samples (not FAIL/CANCELLED/WARNING); flags counted over all samples
included = df[~df["QC_Status"].isin(["FAIL", "CANCELLED", "WARNING"])]
if len(included) < 2:
    raise SystemExit(f"Need at least 2 included samples to calculate a standard deviation, found {len(included)}")


def flag(col):
    threshold = round(included[col].mean() + 3 * included[col].std(), 2)
    return df[col] >= threshold, threshold


supp, supp_threshold = flag("supplementary_pct")
mate, mate_threshold = flag("mate_diff_chr_pct")

print(
    f"| N samples | Supplementary (≥{supp_threshold}%) | Mate diff chr (≥{mate_threshold}%) "
    "| Flagged by both | Supplementary only | Mate diff chr only | Neither |"
)
print("|---|---|---|---|---|---|---|")
print(
    f"| {len(df):,} | {supp.sum()} | {mate.sum()} | {(supp & mate).sum()} | {(supp & ~mate).sum()} "
    f"| {(~supp & mate).sum()} | {(~supp & ~mate).sum()} |"
)

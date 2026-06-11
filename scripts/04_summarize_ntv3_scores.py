#!/usr/bin/env python3
import argparse
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description="Summarize NTv3 citrus variant scores.")
    parser.add_argument("--scores", required=True)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.scores, sep="\t")
    success = df[df["NTv3_Status"].eq("success")].copy()
    success = success.sort_values("NTv3_REF_ALT_Euclidean", ascending=False)
    success["NTv3_Rank"] = range(1, len(success) + 1)
    success["NTv3_Percentile"] = success["NTv3_REF_ALT_Euclidean"].rank(pct=True)

    success.to_csv(args.out_prefix + "_all_ranked_variants.tsv", sep="\t", index=False)
    success.head(50).to_csv(args.out_prefix + "_top50_variants.tsv", sep="\t", index=False)

    trait_summary = success.groupby("Trait").agg(
        n_scored=("SNP", "count"),
        mean_ntv3_distance=("NTv3_REF_ALT_Euclidean", "mean"),
        median_ntv3_distance=("NTv3_REF_ALT_Euclidean", "median"),
        max_ntv3_distance=("NTv3_REF_ALT_Euclidean", "max"),
    ).reset_index().sort_values("max_ntv3_distance", ascending=False)
    trait_summary.to_csv(args.out_prefix + "_per_trait_summary.tsv", sep="\t", index=False)

    print("Scored variants:", len(success))
    print("NTv3 distance summary:")
    print(success["NTv3_REF_ALT_Euclidean"].describe())
    print("Saved summaries with prefix:", args.out_prefix)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3

"""
Description: this script uses as inputs:
- the PureCN log file (to collect warning of reliability of the purity estimate)
- PureCN purity csv file (to collect purity estimate)
- PureCN loh_file (all LOH calls from PureCN)
 and discards irrelevant CNV calls.
Delta MAF (minor allele frequency) between the modelled and the observed value is calculated, 
as well as the number of SNPs per Mb. 

Calls are kept if they:
  - have a non-empty / non-NA type, M.flagged == FALSE, observed MAF available
  - have >= snp_threshold supporting SNPs
  - are candidate CN-LOH / LOH events: numeric C and M, M == 0 and C >= 2

Additionally, for each retained call is added:
- calculated delta MAF 
- SNPs per Mb
- failed modelling flag
- contamination value from PureCN
- ploidy estimate from PureCN
- purity estimate from PureCN
the purity estimate and a warning if the purity estimate is unreliable are added to the final output table.

Usage:
filter_purecn_loh_output.py \
    --log_file <log_file> \
    --purity_file <purity_file> \
    --loh_file <loh_file> \
    --output_loh <output_filtered_loh.csv> \
    --snp_threshold <snp_threshold>
"""
import argparse

import numpy as np
import pandas as pd

LOH_REQUIRED_COLS = ["start", "end", "type", "C", "M", "num.snps", "M.flagged",
                     "maf.expected", "maf.observed"]
PURITY_REQUIRED_COLS = ["Purity", "Ploidy", "Contamination", "Failed", "Comment"]

def parse_args():
    parser = argparse.ArgumentParser(
        description="Creating final LOH output table"
    )

    parser.add_argument(
        '-l',
        '--log_file',
        help='log file to collect potential warning of purity estimate unreliability',
        required=True
    )

    parser.add_argument(
        '-p',
        '--purity_file',
        help='csv file where final selected purity estimate is indicated',
        required=True
    )

    parser.add_argument(
        '-i',
        '--loh_file',
        help='loh csv with all LOH calls to be filtered',
        required=True
    )

    parser.add_argument(
        '-o',
        '--output_loh',
        help='_loh_filtered.tsv containing candidate CN-LOH/LOH calls (M == 0, C >= 2) '
         'with informative SNPs, M.flagged == FALSE and type with no empty or NA values',
        required=True
    )


    parser.add_argument(
    '--snp_threshold',
    type=int,
    help='Minimum number of SNPs required to retain an LOH call',
    default=10
    )

    return parser.parse_args()

def check_columns(df, required, filename):
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing expected column(s) in {filename}: {missing}")

def read_log_warning(log_file):
    """Return 'unreliable' if PureCN flagged the purity estimate, else '.'"""
    with open(log_file, "r") as log_input:
        for line in log_input:
            if "No copy number alterations found, purity estimate unreliable." in line:
                print(f"From PureCN log: {line.strip()}")
                return "unreliable"
    return "."

def read_purity_info(purity_file):
    """Return a dict with purity, ploidy, contamination (%), failed_modelling and purecn_flag.
    Empty / NA values are returned as '.'."""
    df = pd.read_csv(purity_file, dtype=str, keep_default_na=False)
    check_columns(df, PURITY_REQUIRED_COLS, purity_file)
    if df.empty:
        raise ValueError(f"No sample row found in {purity_file}")

    if len(df) != 1:
        raise ValueError(f"Expected exactly one sample row in {purity_file}, found {len(df)}")
    row = df.iloc[0]

    def clean(value):
        value = value.strip()
        return "." if value in ("", "NA") else value

    info = {
        "purity": clean(row["Purity"]),
        "ploidy": clean(row["Ploidy"]),
        "contamination": clean(row["Contamination"]),
        "failed_modelling": clean(row["Failed"]),
        "purecn_flag": clean(row["Comment"]),
    }

    if info["ploidy"] != ".":
        info["ploidy"] = str(round(float(info["ploidy"]), 2))
    if info["contamination"] != ".":
        info["contamination"] = str(round(float(info["contamination"]) * 100, 2))

    return info


def main():

    args = parse_args()

    warning = read_log_warning(args.log_file)
    purity_info = read_purity_info(args.purity_file)

    loh = pd.read_csv(args.loh_file, dtype=str, keep_default_na=False)
    check_columns(loh, LOH_REQUIRED_COLS, args.loh_file)
    original_columns = list(loh.columns)

    start = pd.to_numeric(loh["start"], errors="coerce")
    end = pd.to_numeric(loh["end"], errors="coerce")
    snps = pd.to_numeric(loh["num.snps"], errors="coerce")
    major_cn = pd.to_numeric(loh["C"], errors="coerce")   # NA / empty -> NaN
    minor_cn = pd.to_numeric(loh["M"], errors="coerce")
    maf_exp = pd.to_numeric(loh["maf.expected"], errors="coerce")
    maf_obs = pd.to_numeric(loh["maf.observed"], errors="coerce")

    keep = (
        maf_obs.notna()
        & ~loh["type"].str.strip().isin(["", "NA"]) # ~ is the pandas NOT operator
        & (loh["M.flagged"].str.strip() == "FALSE")
        & (snps >= args.snp_threshold)
        # candidate CN-LOH / LOH: valid C and M, M == 0 and C >= 2
        & major_cn.notna()
        & minor_cn.notna()
        & (minor_cn == 0)
        & (major_cn >= 2)
    )

    out = loh.loc[keep, original_columns].copy()
    start, end, snps = start[keep], end[keep], snps[keep]
    maf_exp, maf_obs, major_cn = maf_exp[keep], maf_obs[keep], major_cn[keep]

    out["delta_maf"] = (maf_exp - maf_obs).abs().round(3)          # NaN where maf.expected is NA
    out["snp_per_mb"] = (snps / ((end - start) / 1e6)).round(2)
    out["failed_modelling"] = purity_info["failed_modelling"]
    out["perc_contamination"] = purity_info["contamination"]
    out["ploidy_purecn"] = purity_info["ploidy"]
    out["purity_purecn"] = purity_info["purity"]
    out["purity_warning"] = warning
    out["purecn_flag"] = purity_info["purecn_flag"]
    out["loh_class"] = np.where(major_cn == 2, "CN-LOH", "LOH")

    out.to_csv(args.output_loh, sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()


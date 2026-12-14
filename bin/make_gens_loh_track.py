#!/usr/bin/env python3
"""
make_gens_loh_track.py converts filtered PureCN CN-LOH / LOH calls into a Gens TSV track.

Input : <sample>_purecn_loh_filtered.tsv
Output: <sample>.gens_track.loh.tsv

Output columns:
chromosome, start, stop, name, color, comments

PureCN starts are 1-based inclusive.
Output starts are converted to 0-based coordinates.
LOH size is expressed in Mb (4 decimal places).

Include Comments with:
- C (CN major allele), 
- M (CN minor allele), 
- size_LOH, 
- snp_per_mb, 
- failed_modelling, 
- contamination (%), 
- ploidy, 
- purity, 
- purity_warning, 
- purity_flag, 
- delta_maf
"""

import argparse
import csv

GENS_COLORS = {
    "CN-LOH": "rgb(127,0,255)",
    "LOH": "rgb(204,153,0)",
}

COMMENT_COLUMNS = {
    "snp_per_mb": "snp_per_mb",
    "failed_modelling": "failed_modelling",
    "perc_contamination": "perc_contamination",
    "ploidy": "ploidy_purecn",
    "purity": "purity_purecn",
    "purity_warning": "purity_warning",
    "purecn_flag": "purecn_flag",
    "delta_maf": "delta_maf",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--loh_tsv",
        required=True,
        help="Filtered PureCN LOH TSV/CSV input"
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output Gens TSV file"
    )
    return parser.parse_args()

# coordinates from PureCN can be non-integer (e.g. 1.0), so we need to convert to int
def to_int(value, column, row_no):
    try:
        number = float(value)
    except (ValueError, TypeError) as err:
        raise ValueError(
            f"Non-numeric {column!r} on row {row_no}: {value!r}"
        ) from err

    if not number.is_integer():
        raise ValueError(
            f"Non-integer {column!r} on row {row_no}: {value!r}"
        )

    return int(number)


def chrom_sort_key(chrom):
    """Sort chromosomes 1..22 numerically, then X, Y, M and others."""
    chrom = chrom.removeprefix("chr")

    if chrom.isdigit():
        return (0, int(chrom), "")

    order = {"X": 1, "Y": 2, "M": 3, "MT": 3}

    if chrom in order:
        return (1, order[chrom], "")

    return (2, 0, chrom)


def format_comments(row, size_loh_mb):
    """Build the semicolon-separated comments field in the 6th column."""

    values = [
        f"CN major={row['C']}",
        f"CN minor={row['M']}",
        f"size_LOH={size_loh_mb:.4f} Mb",
    ]

    for label, column in COMMENT_COLUMNS.items():
        values.append(f"{label}={row[column]}")
    values.append(f"delta_maf={row['delta_maf']} (should be < 0.05-0.06)")

    return "; ".join(values)


def read_calls(path):
    calls = []

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required_columns = {
            "chr", "start", "end", "loh_class",
            *COMMENT_COLUMNS.values(),
            "C", "M"
        }

        missing = required_columns - set(reader.fieldnames or [])

        if missing:
            raise ValueError(
                f"Missing required input columns: {', '.join(sorted(missing))}"
            )

        for row_no, row in enumerate(reader, start=2):

            loh_class = row["loh_class"].strip()

            if loh_class not in GENS_COLORS:
                raise ValueError(
                    f"Unknown loh_class {loh_class!r} on row {row_no}"
                )

            chrom = row["chr"].strip()

            original_start = float(row["start"])
            original_end = float(row["end"])

            # Convert start to 0-based BED coordinate and integers
            start = int(original_start) - 1
            end = int(original_end)

            if original_start < 1 or original_end < original_start:
                raise ValueError(
                    f"Invalid coordinates on row {row_no}: "
                    f"{chrom}:{original_start}-{end}"
                )

            # Calculate size using original 1-based inclusive coordinates
            size_loh_mb = (original_end - original_start + 1) / 1_000_000

            # PureCN joins its flags with ";", which collides with the comments separator
            row["purecn_flag"] = row["purecn_flag"].strip().replace(";", " | ")

            # Explain the GoF threshold only when PureCN raised a GoF flag
            if "GOF" in purecn_flag.upper():
                purecn_flag += " (GoF expected > 80%)"

            row["purecn_flag"] = purecn_flag

            comments = format_comments(row, size_loh_mb)

            calls.append({
                "chromosome": chrom,
                "start": start,
                "stop": end,
                "name": loh_class,
                "color": GENS_COLORS[loh_class],
                "comments": comments,
            })

    return calls


def main():
    args = parse_args()

    calls = sorted(
        read_calls(args.loh_tsv),
        key=lambda c: (
            chrom_sort_key(c["chromosome"]),
            c["start"]
        )
    )

    columns = [
        "chromosome",
        "start",
        "stop",
        "name",
        "color",
        "comments",
    ]

    with open(args.out, "w", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(calls)


if __name__ == "__main__":
    main()

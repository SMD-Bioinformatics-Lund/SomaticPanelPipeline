#!/usr/bin/env python3
"""
Write a Gens case YAML (for `gens load case`) for one SPP case.

Fields follow the SPP `gens load sample` command: sample_id, baf, coverage,
sample_type, plus genome_build and case_id at the top. The tumor entry gets
the PureCN LOH track as sample_annotations when one is provided. Normal is
included only for paired cases.
"""

import argparse
import json
from pathlib import Path

ABSENT = {"", "none", "null", "false", "."}


def clean(value):
    """Return None for absent CLI values (empty, 'none', 'false', ...)."""
    if value is None:
        return None
    stripped = str(value).strip()
    return None if stripped.lower() in ABSENT else stripped


def access_path(accessdir, filename):
    """Build <accessdir>/<basename>, as create_gens_case_yaml.py does."""
    return f"{accessdir.rstrip('/')}/{Path(filename).name}"


def q(value):
    """YAML-safe quoted string."""
    return json.dumps(str(value))


def sample_block(sample_id, sample_type, baf, cov, accessdir, loh=None):
    lines = [
        f"  - sample_id: {q(sample_id)}",
        f"    baf: {q(access_path(accessdir, baf))}",
        f"    coverage: {q(access_path(accessdir, cov))}",
        f"    sample_type: {q(sample_type)}",
    ]
    if loh:
        lines += [
            "    sample_annotations:",
            f"      - file: {q(access_path(accessdir, loh))}",
            f"        name: {q('LOH')}",
        ]
    return lines


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--case_id", required=True,
                   help="Case ID as used by SPP (group, or group+'p' when paired)")
    p.add_argument("--gens_accessdir", required=True,
                   help="Access directory prefix, e.g. /access/<subdir>/gens")
    p.add_argument("--tumor_id", required=True)
    p.add_argument("--tumor_baf", required=True)
    p.add_argument("--tumor_cov", required=True)
    p.add_argument("--tumor_loh", default=None,
                   help="PureCN LOH track TSV (optional, tumor only)")
    p.add_argument("--normal_id", default=None, help="Omit for tumor-only cases")
    p.add_argument("--normal_baf", default=None)
    p.add_argument("--normal_cov", default=None)
    p.add_argument("--genome_build", default="38")
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()

    tumor_id = clean(args.tumor_id)
    if tumor_id is None:
        raise ValueError("tumor_id is required")

    normal_id = clean(args.normal_id)
    paired = normal_id is not None
    if paired and (clean(args.normal_baf) is None or clean(args.normal_cov) is None):
        raise ValueError("Paired case needs normal_baf and normal_cov")

    lines = [
        f"case_id: {q(args.case_id)}",
        f"genome_build: {int(args.genome_build)}",
        "samples:",
    ]
    lines += sample_block(
        tumor_id, "T", args.tumor_baf, args.tumor_cov,
        args.gens_accessdir, loh=clean(args.tumor_loh),
    )
    if paired:
        lines += sample_block(
            normal_id, "N", args.normal_baf, args.normal_cov,
            args.gens_accessdir,
        )

    Path(args.out).write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
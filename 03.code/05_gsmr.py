#!/usr/bin/env python3
"""
Test differences between control and salt GSMR effect estimates.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


INPUT = (Path(__file__).resolve().parent / "../../../../04.eqtl/04.smr/").resolve()
CONDITIONS = ("control", "salt")
KEY = ["Exposure", "Outcome"]
STATS = ["bxy", "se", "p", "nsnp"]


def bh(p):
    """Return Benjamini-Hochberg-adjusted P values in input order."""
    values = np.asarray(p, dtype=float)
    order = np.argsort(values, kind="stable")
    raw = values[order] * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.empty_like(values)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    return adjusted


def read_estimates(path):
    raw = pd.read_csv(path, sep=r"\s+", usecols=KEY + STATS)
    unique = raw.drop_duplicates(KEY, keep="first")
    unique = unique[unique.Exposure != unique.Outcome].dropna(subset=KEY + STATS).copy()
    invalid = (~np.isfinite(unique[STATS]).all(axis=1) | ~unique.p.between(0, 1)
               | (unique.se <= 0) | (unique.nsnp < 1))
    if invalid.any():
        raise ValueError(f"{path}: nonfinite statistic, invalid P/SE or instrument count")
    unique["q"] = bh(unique.p)
    return unique


def compare_effects(args):
    supported = {}
    for condition in CONDITIONS:
        estimates = read_estimates(getattr(args, condition))
        supported[condition] = estimates[estimates.q < args.alpha]
        print(f"{condition}: {len(estimates)} tested, {len(supported[condition])} supported")
    shared = supported["control"].merge(supported["salt"], on=KEY, suffixes=("_control", "_salt"), validate="1:1")
    shared["Z"] = (shared.bxy_salt - shared.bxy_control) / np.hypot(shared.se_salt, shared.se_control)
    shared["difference_P"] = 2 * norm.sf(np.abs(shared.Z))
    shared["difference_q"] = bh(shared.difference_P)
    shared["different"] = shared.difference_q < args.alpha
    shared.to_csv(args.out / "shared_effects.tsv", sep="\t", index=False)
    print(f"shared: {len(shared)}; different after BH: {int(shared.different.sum())}")


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for condition, stem in zip(CONDITIONS, ["ck", "sa"]):
        cli.add_argument(f"--{condition}", type=Path, default=INPUT / f"{stem}_gsmr_result.txt",
                         help="All GSMR estimates before significance filtering")
    cli.add_argument("--alpha", type=float, default=0.05)
    cli.add_argument("--out", required=True, type=Path, help="New or empty output directory")
    args = cli.parse_args()
    if not 0 < args.alpha < 1:
        cli.error("Require 0 < --alpha < 1")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        cli.error("Output directory must be empty to preserve existing results")
    compare_effects(args)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


PACKAGE = Path(__file__).resolve().parent.parent
TRAITS = {
    "STR-RDW": "RRDW", "STR-SDW": "RSDW", "STR-RL": "RRL", "STR-SL": "RSL",
    "STD-RDW": "DRDW", "STD-SDW": "DSDW", "STD-RL": "DRL", "STD-SL": "DSL",
    "SDS": "SSD", "STS-7": "SST-7",
}
PREFIX = "GWAS_FarmCPU_Results_chrall_"
FIELDS = ["SNP", "Chromosome", "Position", "P.value", "maf", "nobs", "effect"]

def summary_file(directory, trait):
    names = [trait, TRAITS[trait]]
    found = [directory / f"{PREFIX}{name}.txt" for name in names]
    present = [path for path in found if path.is_file()]
    if len(present) != 1:
        raise ValueError(f"{trait}: expected one GWAS file, found {present}")
    return present[0]


def summarize(args):
    hits, counts = [], []
    for trait in TRAITS:
        rows = 0
        kept = []
        path = summary_file(args.summary_dir, trait)
        for chunk in pd.read_csv(path, sep="\t", usecols=FIELDS, chunksize=100000,
                                 dtype={"SNP": str}):
            values = chunk["P.value"]
            if not values.dropna().between(0, 1).all():
                raise ValueError(f"Invalid P value in {path}")
            rows += len(chunk)
            kept.append(chunk.loc[values < args.p, FIELDS])
        selected = pd.concat(kept, ignore_index=True)
        selected.insert(0, "trait", trait)
        counts.append((trait, rows, len(selected)))
        hits.append(selected)

    hits = pd.concat(hits, ignore_index=True)
    hits["SNP"] = hits.SNP.map(lambda s: s if s.startswith("rs") else "rs" + s)
    if hits.duplicated(["trait", "SNP"]).any():
        raise ValueError("Repeated significant SNP in one trait")
    hits = hits.sort_values(["Chromosome", "Position", "trait"], kind="stable").reset_index(drop=True)
    anchor_chr, anchor_pos, number = None, None, 0
    group_ids = []
    for chrom, position in zip(hits.Chromosome, hits.Position):
        if chrom != anchor_chr or position - anchor_pos > args.distance:
            number += 1
            anchor_chr, anchor_pos = chrom, position
        group_ids.append(f"QTL{number}")
    hits.insert(0, "QTL", group_ids)
    hits["snp_window_start_bp"] = (hits.Position - args.distance).clip(lower=1)
    hits["snp_window_end_bp"] = hits.Position + args.distance
    qtls = []
    for name, group in hits.groupby("QTL", sort=False):
        lead = group.loc[group["P.value"].idxmin()]
        traits = sorted(set(group.trait))
        qtls.append([name, lead.Chromosome, min(group.Position), max(group.Position),
                     lead.SNP, lead.Position, lead["P.value"], lead.snp_window_start_bp,
                     lead.snp_window_end_bp, group.SNP.nunique(), len(traits), ";".join(traits)])
    qtl = pd.DataFrame(qtls, columns=[
        "QTL", "chromosome", "first_hit_bp", "last_hit_bp", "lead_SNP", "lead_bp", "lead_P",
        "lead_window_start_bp", "lead_window_end_bp", "n_distinct_SNPs", "n_traits", "traits"])
    totals = pd.DataFrame(counts, columns=["trait", "n_summary_rows", "n_significant"])
    for name, frame in [("significant_hits.tsv", hits), ("qtl.tsv", qtl),
                        ("trait_counts.tsv", totals)]:
        frame.to_csv(args.out / name, sep="\t", index=False)
    print(f"{len(hits)} significant SNP–trait associations; {len(qtl)} QTLs; "
          f"{(qtl.n_traits > 1).sum()} multi-trait QTLs.")


def main():
    parser = argparse.ArgumentParser(description="Summarize GWAS results for ten traits into significant SNP associations and QTLs.")
    parser.add_argument("--summary-dir", type=Path, default=PACKAGE / "02.GWAS")
    parser.add_argument("--p", type=float, default=1.77e-6)
    parser.add_argument("--distance", type=int, default=150000, help="Grouping distance and SNP window half-width (bp)")
    parser.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    args = parser.parse_args()
    if not 0 < args.p <= 1 or args.distance < 0:
        parser.error("Require 0 < --p <= 1 and a nonnegative --distance")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        parser.error("Output directory must be empty to preserve existing results")
    summarize(args)


if __name__ == "__main__":
    main()

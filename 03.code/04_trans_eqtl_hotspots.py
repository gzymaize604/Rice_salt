"""
Identify trans-eQTL hotspots under control and salt stress.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


STEP = 50_000
WIDTH = 300_000
INPUT = (Path(__file__).resolve().parent / "../../../../04.eqtl/02.trans/").resolve()


def read_target_bins(path):
    """Store each target gene once per 50-kb bin containing an associated SNP."""
    targets = defaultdict(set)
    last_position = defaultdict(int)
    with path.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not {"gene", "snp_list"}.issubset(rows.fieldnames or []):
            raise ValueError(f"{path} requires columns gene and snp_list")
        if "cluster_eQTLs" in rows.fieldnames:
            raise ValueError(f"{path} is an LD-clustered summary. Supply the pre-LD bin associations.")
        for row in rows:
            gene = row["gene"].strip()
            if not gene:
                raise ValueError(f"Missing gene in {path} at line {rows.line_num}")
            hit_bins = set()
            for snp in row["snp_list"].split("|"):
                chrom_text, position_text = snp.split("_")
                if not chrom_text.startswith("rs"):
                    raise ValueError(f"Invalid SNP ID {snp!r} in {path}")
                chrom, position = int(chrom_text[2:]), int(position_text)
                if not 1 <= chrom <= 12 or position < 1:
                    raise ValueError(f"Invalid rice SNP coordinate {snp!r} in {path}")
                # Count sites in (start, end], including the right boundary.
                hit_bins.add((chrom, (position - 1) // STEP))
                last_position[chrom] = max(last_position[chrom], position)
            for key in hit_bins:
                targets[key].add(gene)
    return targets, last_position


def scan_windows(control, salt, last_position):
    windows = []
    empty = set()
    for chrom, last in sorted(last_position.items()):
        for start in range(0, last - WIDTH + 1, STEP):
            bins = range(start // STEP, (start + WIDTH) // STEP)
            counts = [len(set().union(*(data.get((chrom, b), empty) for b in bins)))
                      for data in (control, salt)]
            windows.append((chrom, start, start + WIDTH, *counts))
    if not windows:
        raise ValueError("No complete 300-kb windows were found")
    return windows


def merge_windows(windows, column, cutoff, genes):
    merged = []
    for window in windows:
        chrom, start, end = window[:3]
        if window[column] < cutoff:
            continue
        if merged and chrom == merged[-1][0] and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([chrom, start, end])
    output = []
    for chrom, start, end in merged:
        targets = set().union(*(genes.get((chrom, i), set())
                                for i in range(start // STEP, end // STEP)))
        output.append((chrom, start, end, len(targets), "|".join(sorted(targets))))
    return output


def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--control-eqtls", type=Path, default=INPUT / "ck_trans_result_fin_3snp.txt",
                        help="Control trans-eQTL associations before LD merging")
    parser.add_argument("--salt-eqtls", type=Path, default=INPUT / "sa_trans_result_fin_3snp.txt",
                        help="Salt-stress trans-eQTL associations before LD merging")
    parser.add_argument("--threshold", type=float, default=0.95,
                        help="Quantile from 0 to 1 (default: 0.95, Q95). Keep windows at or "
                             "above this quantile of target counts in each condition.")
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    if not 0 <= args.threshold <= 1:
        parser.error("--threshold must be between 0 and 1 (e.g. 0.95 for Q95)")
    print(f"Control input: {args.control_eqtls}\nSalt input: {args.salt_eqtls}")
    control, ck_last = read_target_bins(args.control_eqtls)
    salt, sa_last = read_target_bins(args.salt_eqtls)
    last = {c: max(ck_last[c], sa_last[c]) for c in ck_last.keys() | sa_last.keys()}
    windows = scan_windows(control, salt, last)
    thresholds = np.quantile([w[3:] for w in windows], args.threshold, axis=0)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "window_counts.tsv",
              ["Chr", "Start", "End", "control_target_count", "salt_target_count"], windows)
    by_condition = {}
    for col, (condition, prefix, data, cutoff) in enumerate(
            zip(("control", "salt"), ("CHot", "SHot"), (control, salt), thresholds), 3):
        output = merge_windows(windows, col, cutoff, data)
        hotspots = [(f"{prefix}{i}", *row) for i, row in enumerate(output, 1)]
        by_condition[condition] = hotspots
        write_tsv(args.output_dir / f"{condition}_hotspots.tsv",
                  ["hotspot_id", "Chr", "Start", "End", "gene_num", "gene_ls"], hotspots)
        print(f"{condition}: Q{args.threshold * 100:g}={cutoff:g}, "
              f"minimum qualifying count={int(np.ceil(cutoff))}, "
              f"merged hotspots={len(output)}")
    comparison = []
    for condition, other in (("control", "salt"), ("salt", "control")):
        for hotspot, chrom, start, end, _, _ in by_condition[condition]:
            # As in the original comparison, a shared boundary alone has zero overlap.
            matches = [partner for partner, c, a, b, _, _ in by_condition[other]
                       if c == chrom and max(start, a) < min(end, b)]
            status = "overlaps other condition" if matches else f"detected only under {condition}"
            comparison.append((condition, hotspot, chrom, start, end, len(matches), "|".join(matches), status))
    write_tsv(args.output_dir / "cross_condition_hotspots.tsv",
              ["condition", "hotspot_id", "Chr", "Start", "End", "n_overlaps",
               "overlapping_hotspot_ids", "detection_status"], comparison)


if __name__ == "__main__":
    main()

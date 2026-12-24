import argparse
import csv
from itertools import zip_longest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests


DATA = Path(__file__).resolve().parents[1] / "01.data"


def compare_genes(control, salt):
    rows = []
    seen = set()
    with control.open(encoding="utf-8-sig", newline="") as c, salt.open(encoding="utf-8-sig", newline="") as s:
        ck = csv.reader(c, delimiter="\t")
        sa = csv.reader(s, delimiter="\t")
        ck_header, sa_header = next(ck), next(sa)
        accessions, salt_ids = ck_header[1:], sa_header[1:]
        if not accessions or len(set(accessions)) != len(accessions) or sorted(accessions) != sorted(salt_ids):
            raise ValueError("Both matrices must contain the same set of unique accession IDs.")
        positions = {name: i for i, name in enumerate(salt_ids)}
        salt_order = [positions[name] for name in accessions]

        for a, b in zip_longest(ck, sa):
            if not a or not b or len(a) != len(ck_header) or len(b) != len(sa_header):
                raise ValueError("The matrices have different row counts or a row has the wrong number of columns.")
            gene = a[0]
            if not gene or gene != b[0] or gene in seen:
                raise ValueError("Both matrices must list unique gene IDs in the same order. Check gene " + gene)
            seen.add(gene)
            x = np.array(a[1:], dtype=float)
            y = np.array(b[1:], dtype=float)[salt_order]
            if not (np.isfinite(x).all() and np.isfinite(y).all()) or min(x.min(), y.min()) < 0:
                raise ValueError("CPM values must be finite and nonnegative for gene " + gene)

            change = y - x
            n_same = np.count_nonzero(change == 0)
            p = 1.0 if n_same == len(x) else wilcoxon(
                change, zero_method="wilcox", alternative="two-sided", correction=False, method="approx"
            ).pvalue
            paired_logfc = np.log2((y + 1) / (x + 1)).round(4)
            rows.append((gene, len(x), x.mean(), y.mean(), (y.mean()+1)/(x.mean()+1), p,
                         np.median(paired_logfc), np.count_nonzero(change > 0),
                         np.count_nonzero(change < 0), n_same))
    return pd.DataFrame(rows, columns=["gene_id", "n", "mean_control_CPM", "mean_salt_CPM",
                                       "population_FC", "p", "median_paired_log2FC",
                                       "n_up", "n_down", "n_unchanged"])


def main():
    parser = argparse.ArgumentParser(description="Identify DEGs and classify salt responses using paired CPM matrices.")
    parser.add_argument("--control", type=Path, default=DATA / "expression_control_CPM.tsv")
    parser.add_argument("--salt", type=Path, default=DATA / "expression_salt-stress_CPM.tsv")
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    args = parser.parse_args()
    result = compare_genes(args.control, args.salt)
    result["adjusted_p"] = multipletests(result.p, method="fdr_bh")[1]
    up = (result.adjusted_p < 0.05) & (result.population_FC > 1.2)
    down = (result.adjusted_p < 0.05) & (result.population_FC < 1/1.2)
    result["population_direction"] = np.select([up, down], ["Up", "Down"], default="Not_DEG")
    result["cluster"] = "Not_DEG"
    result.loc[up | down, "cluster"] = "III"
    result.loc[down & (result.median_paired_log2FC < -np.log2(1.5)), "cluster"] = "I"
    result.loc[up & (result.median_paired_log2FC > np.log2(1.5)), "cluster"] = "II"
    excluded = (result.cluster == "III") & (2 * result.n_unchanged >= result.n)
    result.loc[excluded, "cluster"] = "Excluded"
    args.out.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out / "deg_and_response_clusters.tsv", sep="\t", index=False)
    print(result.cluster.value_counts().to_string())


if __name__ == "__main__":
    main()

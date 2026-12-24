"""Calculate Spearman correlations and significance for 10 phenotypes."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


DATA = Path(__file__).resolve().parents[1] / "01.data"
TRAITS = ["SDS", "STS-7", "STR-RDW", "STR-SDW", "STR-RL", "STR-SL",
          "STD-RDW", "STD-SDW", "STD-RL", "STD-SL"]


def correlations(data, out):
    # Preserve P values below 1e-308 using the incomplete beta function.
    mp.mp.dps = 60
    rows = []
    matrix = pd.DataFrame(np.eye(len(TRAITS)), index=TRAITS, columns=TRAITS)
    for a, b in combinations(TRAITS, 2):
        pair = data[[a, b]].dropna()
        if len(pair) < 3 or pair.nunique().min() < 2:
            raise ValueError(f"{a} and {b}: fewer than three paired observations or a constant phenotype.")
        rho = float(spearmanr(pair[a], pair[b]).statistic)
        p = mp.betainc(mp.mpf(len(pair)-2)/2, mp.mpf("0.5"), 0, 1-mp.mpf(rho)**2,
                       regularized=True)
        rows.append((a, b, len(pair), rho, p))
        matrix.loc[a, b] = matrix.loc[b, a] = rho

    order = sorted(range(len(rows)), key=lambda i: rows[i][4])
    q = [None] * len(rows)
    running = mp.mpf(1)
    for rank in range(len(order), 0, -1):
        i = order[rank-1]
        running = min(running, rows[i][4] * len(rows) / rank)
        q[i] = running
    with (out / "trait_correlations.tsv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["trait_1", "trait_2", "n", "spearman_rho", "p_two_sided", "adjusted_p"])
        for (a, b, n, rho, p), adjusted in zip(rows, q):
            writer.writerow([a, b, n, format(rho, ".16g"), mp.nstr(p, 16), mp.nstr(adjusted, 16)])
    matrix.to_csv(out / "spearman_matrix.tsv", sep="\t", index_label="trait")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phenotypes", type=Path, default=DATA / "phenotypes.tsv")
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    args = parser.parse_args()
    data = pd.read_csv(args.phenotypes, sep="\t", dtype={"accession_id": str})
    data = data.set_index("accession_id", verify_integrity=True)
    if data.index.isna().any():
        raise ValueError("Each row must have an accession ID.")
    data[TRAITS] = data[TRAITS].apply(pd.to_numeric, errors="raise")
    args.out.mkdir(parents=True, exist_ok=True)
    correlations(data, args.out)
    print(f"{len(data)} accessions; 45 phenotype pairs.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Agreement between the distance-based and the energy-based interface.

The distance criterion is already stored in results_7.5.csv as the column
interface_residue, and the per-residue energy as dG, so no structure is read
here: the two definitions are just two labellings of the same residues.

For each energy threshold T the energy-based interface is {|dG| >= T} and it
is compared with the 7.5 A set by

  Jaccard  |D & E| / |D | E|          how much the two sets overlap
  phi      Matthews correlation       the Pearson correlation of the two
                                      vectors of zeros and ones

Any choice of T is arbitrary, so two threshold-free measures are also given,
both taken over every residue of the chain pair:

  point-biserial r   Pearson correlation between |dG| and membership of the
                     distance set
  AUC                probability that a residue of the distance set has a
                     larger |dG| than one outside it (rank-based, so it is
                     not affected by the skew of the energy distribution)

Usage:
    python3 interface_correlation.py results_7.5.csv
    python3 interface_correlation.py results_7.5.csv --thresholds 0.05 0.25 1.0
"""

import argparse
import csv
import math
from collections import defaultdict

REAL_INTERFACES = ('A-B', 'A-C', 'B-D', 'C-D')
DEFAULT_T = (0.05, 0.10, 0.25, 0.50, 1.00, 2.00)
TRUE = ('1', 'True', 'true', 'yes')


def read(path):
    """Group the rows of the results file by interface."""
    rows = defaultdict(list)
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            rows[row['interface']].append(
                (row['chain'], row['resnum'],
                 row['interface_residue'] in TRUE,
                 abs(float(row['dG']))))
    return rows


def matthews(tp, tn, fp, fn):
    """Correlation between two binary labellings, from their 2x2 table."""
    denom = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    return (tp * tn - fp * fn) / math.sqrt(denom) if denom else float('nan')


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    den = math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))
    return num / den if den else float('nan')


def auc(labels, scores):
    """Area under the ROC curve, computed from the mean ranks (ties shared)."""
    order = sorted(range(len(scores)), key=lambda i: scores[i])
    ranks = [0.0] * len(scores)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and scores[order[j + 1]] == scores[order[i]]:
            j += 1
        shared = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = shared
        i = j + 1
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    if not n_pos or not n_neg:
        return float('nan')
    rank_sum = sum(r for r, lab in zip(ranks, labels) if lab)
    return (rank_sum - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('results', help='results_7.5.csv from interaction_en.py')
    parser.add_argument('--thresholds', type=float, nargs='+', default=list(DEFAULT_T),
                        help='energy thresholds T in kcal/mol')
    args = parser.parse_args()

    data = read(args.results)
    interfaces = [i for i in REAL_INTERFACES if i in data]

    print('Agreement between the 7.5 A interface and the energy-based one\n')
    header = f"{'T':>6}  " + '  '.join(f'{i:>22}' for i in interfaces)
    print(header)
    print(f"{'':>6}  " + '  '.join(f"{'residues  Jaccard   phi':>22}" for _ in interfaces))
    for threshold in args.thresholds:
        cells = []
        for interface in interfaces:
            rows = data[interface]
            distance = {(c, r) for c, r, in_set, _ in rows if in_set}
            energy = {(c, r) for c, r, _, dg in rows if dg >= threshold}
            true_pos = len(distance & energy)
            false_pos = len(energy - distance)
            false_neg = len(distance - energy)
            true_neg = len(rows) - true_pos - false_pos - false_neg
            jaccard = true_pos / len(distance | energy) if distance | energy else float('nan')
            phi = matthews(true_pos, true_neg, false_pos, false_neg)
            cells.append(f'{len(energy):>8}  {jaccard:>7.3f}  {phi:>+5.3f}')
        print(f'{threshold:>6.2f}  ' + '  '.join(f'{c:>22}' for c in cells))

    print('\nWithout a threshold (every residue of the chain pair)\n')
    print(f"{'interface':>10}  {'point-biserial r':>17}  {'AUC':>6}")
    for interface in interfaces:
        rows = data[interface]
        labels = [1 if in_set else 0 for _, _, in_set, _ in rows]
        scores = [dg for _, _, _, dg in rows]
        print(f'{interface:>10}  {pearson(labels, scores):>17.3f}  {auc(labels, scores):>6.3f}')


if __name__ == '__main__':
    main()

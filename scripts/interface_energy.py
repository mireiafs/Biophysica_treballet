#!/usr/bin/env python3
"""Define the interface from the interaction energy instead of from distance.

Optional task of step 2. A residue belongs to the energy-based interface when
its own contribution to the interaction energy is larger than a threshold:

    |dG(residue)| >= T

The script compares that definition with the distance-based one already in the
CSV, for a range of thresholds, and reports how much they overlap. It also
reports the smallest set of residues that accounts for a given fraction of the
total energy, which is the natural energy analogue of a cutoff distance.

Only the CSV written by interaction_en.py is needed.

Usage:
    python3 interface_energy.py results_7.5.csv interface_energy [--figure]
"""

import argparse
import csv
from collections import defaultdict

THRESHOLDS = (0.05, 0.10, 0.25, 0.50, 1.00, 2.00)
COVERAGES = (0.80, 0.90, 0.95, 0.99)


def read_rows(path):
    interfaces = defaultdict(list)
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            row['dG'] = float(row['dG'])
            row['distance_set'] = row['interface_residue'] == '1'
            row['label'] = f"{row['chain']}:{row['resname']}{row['resnum']}"
            interfaces[row['interface']].append(row)
    return interfaces


def jaccard(set_a, set_b):
    union = set_a | set_b
    return len(set_a & set_b) / len(union) if union else float('nan')


def coverage_set(rows, fraction):
    """Smallest set of residues reaching the given fraction of the total."""
    ordered = sorted(rows, key=lambda r: r['dG'])
    total = sum(r['dG'] for r in rows)
    if total == 0:
        return set()
    running = 0.0
    chosen = set()
    for row in ordered:
        if running / total >= fraction:
            break
        running += row['dG']
        chosen.add(row['label'])
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_file')
    parser.add_argument('output_prefix')
    parser.add_argument('--figure', action='store_true',
                        help='Also write <prefix>.png comparing the two definitions')
    args = parser.parse_args()

    interfaces = read_rows(args.csv_file)
    report = open(args.output_prefix + '.txt', 'w')
    report.write('Energy-based definition of the interface\n')
    report.write('========================================\n\n')
    report.write(f'Source: {args.csv_file}\n')
    report.write('A residue belongs to the energy-based interface when its own\n')
    report.write('contribution satisfies |dG| >= T. Energies in kcal/mol.\n')

    curves = {}
    for name, rows in sorted(interfaces.items()):
        total = sum(r['dG'] for r in rows)
        if abs(total) < 5.0:
            continue
        distance_set = {r['label'] for r in rows if r['distance_set']}
        report.write(f'\n\nInterface {name}\n')
        report.write('=' * 72 + '\n')
        report.write(f'Residues in the structure      : {len(rows)}\n')
        report.write(f'Distance-based interface       : {len(distance_set)}\n')
        report.write(f'Summed per-residue dG          : {total:9.2f}\n\n')

        report.write(f'{"T":>6s} {"n(energy)":>10s} {"shared":>8s} {"energy only":>12s} '
                     f'{"distance only":>14s} {"Jaccard":>8s} {"dG kept":>9s}\n')
        report.write('-' * 72 + '\n')
        points = []
        for threshold in THRESHOLDS:
            energy_set = {r['label'] for r in rows if abs(r['dG']) >= threshold}
            kept = sum(r['dG'] for r in rows if abs(r['dG']) >= threshold)
            shared = len(energy_set & distance_set)
            report.write(f'{threshold:6.2f} {len(energy_set):10d} {shared:8d} '
                         f'{len(energy_set - distance_set):12d} '
                         f'{len(distance_set - energy_set):14d} '
                         f'{jaccard(energy_set, distance_set):8.3f} '
                         f'{100.0 * kept / total:8.1f}%\n')
            points.append((threshold, len(energy_set),
                           jaccard(energy_set, distance_set), 100.0 * kept / total))
        curves[name] = (points, len(distance_set))

        report.write('\nSmallest set of residues reaching a fraction of the total energy\n')
        report.write('-' * 72 + '\n')
        for fraction in COVERAGES:
            chosen = coverage_set(rows, fraction)
            report.write(f'  {100 * fraction:4.0f}% of dG : {len(chosen):4d} residues, '
                         f'{len(chosen & distance_set):4d} of them also within the '
                         f'distance cutoff\n')

        strongest = sorted(rows, key=lambda r: r['dG'])[:10]
        outside = [r for r in strongest if not r['distance_set']]
        if outside:
            report.write('\nStrong contributors missed by the distance criterion:\n')
            for row in outside:
                report.write(f'  {row["label"]:>14s} {row["dG"]:8.2f}\n')
        else:
            report.write('\nEvery one of the ten strongest contributors is also inside\n')
            report.write('the distance-based interface.\n')
    report.close()
    print(f'Written {args.output_prefix}.txt')

    if args.figure:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        colors = ['#257de0', '#f47230', '#00b894', '#f2a600']
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0), dpi=200)
        for (name, (points, n_dist)), color in zip(sorted(curves.items()), colors):
            thresholds = [p[0] for p in points]
            ax1.plot(thresholds, [p[1] for p in points], color=color, lw=2,
                     marker='o', ms=5, label=name)
            ax1.axhline(n_dist, color=color, lw=1, ls=':')
            ax2.plot(thresholds, [p[2] for p in points], color=color, lw=2,
                     marker='o', ms=5, label=name)
        ax1.set_xscale('log')
        ax2.set_xscale('log')
        ax1.set_xlabel('energy threshold T (kcal/mol)')
        ax2.set_xlabel('energy threshold T (kcal/mol)')
        ax1.set_ylabel('residues in the energy-based interface')
        ax2.set_ylabel('Jaccard overlap with the distance interface')
        ax1.set_title('Size of the energy-based interface', fontsize=10, loc='left')
        ax2.set_title('Agreement between the two definitions', fontsize=10, loc='left')
        for ax in (ax1, ax2):
            for side in ('top', 'right'):
                ax.spines[side].set_visible(False)
            ax.grid(True, color='#e6e6e6', lw=0.6)
            ax.set_axisbelow(True)
            ax.tick_params(colors='#666666', labelsize=8)
        legend = ax1.legend(frameon=False, fontsize=8)
        for text in legend.get_texts():
            text.set_color('#191919')
        ax1.annotate('dotted: size of the distance-based interface', (0.02, 0.04),
                     xycoords='axes fraction', fontsize=7.5, color='#666666')
        fig.tight_layout()
        fig.savefig(args.output_prefix + '.png', facecolor='white')
        print(f'Written {args.output_prefix}.png')


if __name__ == '__main__':
    main()

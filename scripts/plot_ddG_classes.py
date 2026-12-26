#!/usr/bin/env python3
"""Alanine scanning grouped by the chemical nature of the residue.

The classes are the same ones used by ala_summary.py, so that this figure and
the class table of that script describe exactly the same groups. Alanine sits
inside the aliphatic class with ddG = 0 by construction, which lowers that
class's median; glycine is kept apart for the same reason.

Reads the CSV written by interaction_en.py, assigns every interface residue to
a chemical class, and draws the distribution of ddG for each class, with the
individual values overlaid and the hot spot threshold marked. Also prints the
statistics table that goes with the figure.

Usage:
    python3 plot_ddG_classes.py results_7.5.csv fig_ddG_by_class.png
"""

import argparse
import csv
import random
import statistics
from collections import defaultdict

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HOTSPOT = 2.0          # kcal/mol, classic cutoff for a protein-protein hot spot
BLUE, ORANGE = '#257de0', '#f47230'
MUTED, GRID, TEXT = '#666666', '#e6e6e6', '#191919'

CLASSES = {
    'Aliphatic': ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PRO', 'CYS', 'CYX'],
    'Aromatic': ['PHE', 'TRP', 'TYR'],
    'Acidic': ['ASP', 'GLU'],
    'Basic': ['LYS', 'ARG', 'HIS', 'HIE', 'HID', 'HIP'],
    'Polar': ['SER', 'THR', 'ASN', 'GLN'],
    'Glycine': ['GLY'],
}
CLASS_OF = {res: cls for cls, members in CLASSES.items() for res in members}


MIN_RESIDUES = 20      # chain pairs with fewer scanned residues are not interfaces


def read_values(path):
    """ddG of every interface residue, grouped by class and by residue name.

    Chain pairs with fewer than MIN_RESIDUES scanned residues are left out, as
    ala_summary.py does, so that both describe the same set of residues.
    """
    rows = []
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['interface_residue'] == '1' and row['ddG_ala']:
                rows.append(row)

    counts = defaultdict(int)
    for row in rows:
        counts[row['interface']] += 1
    kept = {name for name, n in counts.items() if n >= MIN_RESIDUES}
    skipped = sorted(set(counts) - kept)
    if skipped:
        print('Skipped (no real contact):', ', '.join(skipped), '\n')

    by_class = defaultdict(list)
    by_resname = defaultdict(list)
    for row in rows:
        if row['interface'] not in kept:
            continue
        value = float(row['ddG_ala'])
        by_class[CLASS_OF.get(row['resname'], 'Other')].append(value)
        by_resname[row['resname']].append(value)
    return by_class, by_resname


def print_table(by_class, by_resname):
    print(f'{"class":32s} {"n":>4s} {"mean":>7s} {"median":>7s} {"max":>7s} '
          f'{"hot":>4s} {"hot %":>6s}')
    print('-' * 72)
    for name, values in sorted(by_class.items(), key=lambda kv: -statistics.mean(kv[1])):
        hot = sum(1 for v in values if v > HOTSPOT)
        print(f'{name:32s} {len(values):4d} {statistics.mean(values):7.2f} '
              f'{statistics.median(values):7.2f} {max(values):7.2f} '
              f'{hot:4d} {100 * hot / len(values):5.1f}%')

    print('\nHighest mean ddG by residue type')
    print('-' * 72)
    for name, values in sorted(by_resname.items(),
                               key=lambda kv: -statistics.mean(kv[1]))[:8]:
        print(f'  {name:5s} n={len(values):3d}  mean {statistics.mean(values):6.2f}  '
              f'max {max(values):6.2f}')


def draw(by_class, out_path):
    order = sorted(by_class, key=lambda c: statistics.mean(by_class[c]))
    data = [by_class[c] for c in order]

    fig, ax = plt.subplots(figsize=(7.6, 4.2), dpi=200)
    ax.boxplot(data, orientation='horizontal', widths=0.6, patch_artist=True,
               showfliers=False,
               medianprops=dict(color=TEXT, lw=1.4),
               whiskerprops=dict(color=MUTED, lw=1),
               capprops=dict(color=MUTED, lw=1),
               boxprops=dict(facecolor='#dbe9fa', edgecolor=BLUE, lw=1))

    # individual residues, jittered so that overlapping points stay visible
    jitter = random.Random(0)
    for index, values in enumerate(data, start=1):
        ax.scatter(values, [index + jitter.uniform(-0.17, 0.17) for _ in values],
                   s=7, color=BLUE, alpha=0.35, linewidths=0)

    ax.axvline(HOTSPOT, color=ORANGE, lw=1.2, ls='--')
    ax.annotate('hot spot threshold', (HOTSPOT, len(order) + 0.52),
                color=ORANGE, fontsize=8, ha='left')
    ax.axvline(0, color=MUTED, lw=0.8)

    ax.set_yticks(range(1, len(order) + 1))
    ax.set_yticklabels([f'{c}  (n={len(by_class[c])})' for c in order], fontsize=9)
    ax.set_xlabel('$\\Delta\\Delta$G of mutation to Ala (kcal/mol)')
    ax.set_title('Alanine scanning by the nature of the residue',
                 fontsize=11, loc='left', pad=16)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    ax.xaxis.label.set_color(TEXT)
    ax.title.set_color(TEXT)
    ax.set_ylim(0.4, len(order) + 0.9)

    fig.tight_layout()
    fig.savefig(out_path, facecolor='white')
    print(f'\nWritten {out_path}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_file')
    parser.add_argument('out_png', nargs='?', default='fig_ddG_by_class.png')
    args = parser.parse_args()

    by_class, by_resname = read_values(args.csv_file)
    print_table(by_class, by_resname)
    draw(by_class, args.out_png)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""
Figures for the interaction energy analysis.

Reads the CSV and JSON written by interaction_en.py and produces:
  1. fig_totals.png          interaction energy of every interface, by term
  2. fig_residues_<X-Y>.png  per-residue contributions at each real interface
  3. fig_alascan_<X-Y>.png   alanine scanning ranking at each real interface
  4. fig_direct_vs_ala.png   direct contribution against the alanine scanning

Usage:
    python3 plots.py results_7.5.csv results_7.5.json figures/
"""

import argparse
import csv
import json
import os
from collections import defaultdict

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# categorical slots, validated for a white surface
ELEC, VDW, SOLV = '#257de0', '#f47230', '#00b894'
TOTAL = '#666666'
TEXT, MUTED, GRID = '#191919', '#666666', '#e6e6e6'

# an interface is kept when it carries real contacts
MIN_ABS_DG = 5.0
TOP_N = 25


def style(ax):
    ax.set_facecolor('white')
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8, length=3)
    ax.xaxis.label.set_color(TEXT)
    ax.yaxis.label.set_color(TEXT)
    ax.title.set_color(TEXT)


def read_rows(path):
    rows = defaultdict(list)
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            for key in ('elec', 'vdw', 'solv', 'dG'):
                row[key] = float(row[key])
            row['ddG_ala'] = float(row['ddG_ala']) if row['ddG_ala'] else None
            row['interface_residue'] = row['interface_residue'] == '1'
            rows[row['interface']].append(row)
    return rows


def signed_stack(ax, positions, parts, colors, labels, width=0.8):
    """Stacked bars where positive and negative segments stack apart."""
    up = [0.0] * len(positions)
    down = [0.0] * len(positions)
    for values, color, label in zip(parts, colors, labels):
        bottoms = [up[i] if v >= 0 else down[i] for i, v in enumerate(values)]
        ax.bar(positions, values, width=width, bottom=bottoms, color=color,
               label=label, linewidth=0.6, edgecolor='white')
        for i, v in enumerate(values):
            if v >= 0:
                up[i] += v
            else:
                down[i] += v


def fig_totals(totals, out_dir):
    pairs = sorted(totals)
    fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=200)
    positions = range(len(pairs))
    signed_stack(ax, list(positions),
                 [[totals[p]['elec'] for p in pairs],
                  [totals[p]['vdw'] for p in pairs],
                  [totals[p]['solv'] for p in pairs]],
                 [ELEC, VDW, SOLV],
                 ['electrostatic', 'van der Waals', 'solvation'], width=0.62)
    for i, pair in enumerate(pairs):
        total = totals[pair]['dG']
        ax.plot([i - 0.38, i + 0.38], [total, total], color=TOTAL, lw=2, solid_capstyle='round')
        offset = -14 if total < 0 else 10
        ax.annotate(f'{total:.0f}', (i, total), textcoords='offset points',
                    xytext=(0, offset), ha='center', fontsize=8, color=TEXT)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(list(positions))
    ax.set_xticklabels(pairs)
    ax.set_ylabel('energy (kcal/mol)')
    ax.set_title('Interaction energy of each chain pair', fontsize=11, loc='left', pad=26)
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    low, high = ax.get_ylim()
    ax.set_ylim(low - 0.10 * (high - low), high + 0.06 * (high - low))
    style(ax)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Line2D([0], [0], color=TOTAL, lw=2))
    labels.append('total \u0394G')
    legend = ax.legend(handles, labels, frameon=False, fontsize=8, ncol=4,
                       loc='lower left', bbox_to_anchor=(0, 1.0))
    for text in legend.get_texts():
        text.set_color(TEXT)
    fig.tight_layout()
    path = os.path.join(out_dir, 'fig_totals.png')
    fig.savefig(path, facecolor='white')
    plt.close(fig)
    return path


def fig_residues(pair, rows, out_dir):
    residues = [r for r in rows if r['interface_residue']]
    residues.sort(key=lambda r: r['dG'])
    residues = residues[:TOP_N]
    labels = [f"{r['chain']}:{r['resname']}{r['resnum']}" for r in residues]

    fig, ax = plt.subplots(figsize=(8.4, 4.4), dpi=200)
    positions = list(range(len(residues)))
    signed_stack(ax, positions,
                 [[r['elec'] for r in residues],
                  [r['vdw'] for r in residues],
                  [r['solv'] for r in residues]],
                 [ELEC, VDW, SOLV],
                 ['electrostatic', 'van der Waals', 'solvation'])
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_ylabel('contribution (kcal/mol)')
    ax.set_title(f'Interface {pair}: {TOP_N} most favourable residues',
                 fontsize=11, loc='left', pad=26)
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    style(ax)
    legend = ax.legend(frameon=False, fontsize=8, ncol=3,
                       loc='lower left', bbox_to_anchor=(0, 1.0))
    for text in legend.get_texts():
        text.set_color(TEXT)
    fig.tight_layout()
    path = os.path.join(out_dir, f'fig_residues_{pair}.png')
    fig.savefig(path, facecolor='white')
    plt.close(fig)
    return path


def fig_alascan(pair, rows, out_dir):
    scanned = [r for r in rows if r['ddG_ala'] is not None and r['ddG_ala'] != 0.0]
    if not scanned:
        return None
    scanned.sort(key=lambda r: -r['ddG_ala'])
    scanned = scanned[:TOP_N]
    labels = [f"{r['chain']}:{r['resname']}{r['resnum']}" for r in scanned]

    fig, ax = plt.subplots(figsize=(8.4, 4.0), dpi=200)
    positions = list(range(len(scanned)))
    ax.bar(positions, [r['ddG_ala'] for r in scanned], width=0.8, color=ELEC)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_ylabel('$\\Delta\\Delta$G of mutation to Ala (kcal/mol)')
    ax.set_title(f'Interface {pair}: alanine scanning, most destabilising first',
                 fontsize=11, loc='left')
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    style(ax)
    fig.tight_layout()
    path = os.path.join(out_dir, f'fig_alascan_{pair}.png')
    fig.savefig(path, facecolor='white')
    plt.close(fig)
    return path


def fig_direct_vs_ala(rows_by_pair, kept, out_dir):
    """Direct contribution against alanine scanning, by interface type."""
    groups = {'large interface (A-C, B-D)': [], 'small interface (A-B, C-D)': []}
    for pair in kept:
        key = ('large interface (A-C, B-D)'
               if pair in ('A-C', 'B-D') else 'small interface (A-B, C-D)')
        for row in rows_by_pair[pair]:
            if row['interface_residue'] and row['ddG_ala'] is not None:
                groups[key].append(row)

    fig, ax = plt.subplots(figsize=(5.6, 5.0), dpi=200)
    for (label, rows), color in zip(groups.items(), (ELEC, VDW)):
        if not rows:
            continue
        ax.scatter([r['dG'] for r in rows], [r['ddG_ala'] for r in rows],
                   s=26, color=color, alpha=0.75, linewidths=0.6,
                   edgecolors='white', label=label)
    ax.axhline(0, color=GRID, lw=0.8)
    ax.axvline(0, color=GRID, lw=0.8)
    ax.set_xlabel('direct contribution to $\\Delta$G (kcal/mol)')
    ax.set_ylabel('$\\Delta\\Delta$G of mutation to Ala (kcal/mol)')
    ax.set_title('Direct energy against alanine scanning', fontsize=11, loc='left')
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    style(ax)
    legend = ax.legend(frameon=False, fontsize=8, loc='upper left')
    for text in legend.get_texts():
        text.set_color(TEXT)
    fig.tight_layout()
    path = os.path.join(out_dir, 'fig_direct_vs_ala.png')
    fig.savefig(path, facecolor='white')
    plt.close(fig)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_file')
    parser.add_argument('json_file')
    parser.add_argument('out_dir')
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    rows_by_pair = read_rows(args.csv_file)
    with open(args.json_file) as handle:
        data = json.load(handle)
    totals = {'{}-{}'.format(*entry['chains']): entry['total']
              for entry in data['interfaces']}

    kept = [p for p in sorted(totals) if abs(totals[p]['dG']) >= MIN_ABS_DG]
    print('Interfaces with real contacts:', ', '.join(kept))

    written = [fig_totals(totals, args.out_dir)]
    for pair in kept:
        written.append(fig_residues(pair, rows_by_pair[pair], args.out_dir))
        path = fig_alascan(pair, rows_by_pair[pair], args.out_dir)
        if path:
            written.append(path)
    written.append(fig_direct_vs_ala(rows_by_pair, kept, args.out_dir))

    for path in written:
        print('  wrote', path)


if __name__ == '__main__':
    main()

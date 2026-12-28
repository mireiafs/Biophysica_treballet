#Compare the effect of variants on the interface energy: rigid model vs FoldX.

import argparse, glob, os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from compare_variants import parse as parse_rigid, variant_name, REAL_INTERFACES

BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'


def read_interaction(path):
    """Return {column name: float} of the data row of an Interaction_*_AC.fxout file."""
    lines = [l.rstrip('\n') for l in open(path)]
    for k, line in enumerate(lines):
        cells = [c.strip() for c in line.split('\t')]
        if 'Interaction Energy' in cells:
            for nxt in lines[k + 1:]:
                vals = [c.strip() for c in nxt.split('\t')]
                if len(vals) >= len(cells) - 1 and any(vals):
                    out = {}
                    off = len(vals) - len(cells)      # tolerate a missing/extra leading cell
                    for name, val in zip(cells, vals[off:] if off > 0 else vals):
                        try:
                            out[name] = float(val)
                        except ValueError:
                            pass
                    return out
    raise ValueError(f'No "Interaction Energy" header found in {path}')


def pick(d, *names):
    low = {k.lower(): v for k, v in d.items()}
    tot, found = 0.0, False
    for n in names:
        if n.lower() in low:
            tot += low[n.lower()]; found = True
    return tot if found else float('nan')


def terms(d):
    return dict(ie=pick(d, 'Interaction Energy'),
                hbond=pick(d, 'Backbone Hbond', 'Sidechain Hbond'),
                vdw=pick(d, 'Van der Waals'),
                elec=pick(d, 'Electrostatics'),
                solv=pick(d, 'Solvation Polar', 'Solvation Hydrophobic'),
                entr=pick(d, 'entropy sidechain', 'entropy mainchain'))


def style(ax):
    ax.grid(color=GRID, lw=0.6, axis='x'); ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color('#b0b0b0')
    ax.tick_params(colors=INK2, labelsize=8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rigid_wt')
    ap.add_argument('--rigid', nargs='+', required=True)
    ap.add_argument('--foldx-dir', default='.')
    ap.add_argument('--out', default='variants_foldx')
    a = ap.parse_args()

    wt = parse_rigid(a.rigid_wt)
    rows = []
    for path in a.rigid:
        v = variant_name(path)
        mut = parse_rigid(path)
        for p in REAL_INTERFACES:
            xy = p.replace('-', '')
            fm = os.path.join(a.foldx_dir, f'Interaction_{v}_mut_{xy}_AC.fxout')
            fw = os.path.join(a.foldx_dir, f'Interaction_{v}_wt_{xy}_AC.fxout')
            if p not in wt or p not in mut or not (os.path.exists(fm) and os.path.exists(fw)):
                print(f'(skipped {v} {p}: missing file)', file=sys.stderr); continue
            m, w = read_interaction(fm), read_interaction(fw)
            tm, tw = terms(m), terms(w)
            if np.isnan(tm['ie']):
                sys.exit(f'Columns found in {fm}: {list(m)}')
            rows.append(dict(v=v, p=p, rigid=mut[p]['all']['dG'] - wt[p]['all']['dG'],
                             fx=tm['ie'] - tw['ie'], **{k: tm[k] - tw[k] for k in ('hbond', 'vdw', 'elec', 'solv', 'entr')}))
    if not rows:
        sys.exit('Nothing to compare: check --foldx-dir and the file names.')

    print('ddG = E(mutant) - E(wild type), kcal/mol; positive = weaker interface')
    print('FoldX term changes: H-bonds (back+side), vdW, electrostatics, solvation (polar+hydrophobic), entropy (side+main)\n')
    head = f"{'variant':<8}{'interface':<10}{'rigid':>9}{'FoldX':>8} | {'Hbond':>7}{'vdW':>7}{'elec':>7}{'solv':>7}{'entr':>7}"
    print(head); print('-' * len(head))
    last = None
    for r in rows:
        if last and r['v'] != last:
            print()
        last = r['v']
        print(f"{r['v']:<8}{r['p']:<10}{r['rigid']:>9.2f}{r['fx']:>8.2f} | {r['hbond']:>7.2f}{r['vdw']:>7.2f}"
              f"{r['elec']:>7.2f}{r['solv']:>7.2f}{r['entr']:>7.2f}")
    print('\nLarge interfaces (A-C + B-D summed over both):')
    for v in dict.fromkeys(r['v'] for r in rows):
        S = [r for r in rows if r['v'] == v and r['p'] in ('A-C', 'B-D')]
        print(f"  {v:<7} rigid {sum(r['rigid'] for r in S):8.2f}   FoldX {sum(r['fx'] for r in S):7.2f}")

    variants = list(dict.fromkeys(r['v'] for r in rows))
    fig, axs = plt.subplots(4, 2, figsize=(9, 9.5))
    for row, p in zip(axs, REAL_INTERFACES):
        for ax, key, col, title in ((row[0], 'rigid', BLUE, 'rigid model'), (row[1], 'fx', ORANGE, 'FoldX')):
            style(ax)
            vals = [next((r[key] for r in rows if r['v'] == v and r['p'] == p), np.nan) for v in variants]
            lim = 60 if key == 'rigid' else None
            shown = [min(x, lim) if lim and not np.isnan(x) else x for x in vals]
            yy = np.arange(len(variants))[::-1]
            ax.barh(yy, shown, height=0.6, color=col)
            for y, x in zip(yy, vals):
                if lim and not np.isnan(x) and x > lim:
                    ax.text(lim, y, f' {x:.0f} (axis cut)', va='center', fontsize=7, color=INK2)
            ax.axvline(0, color='#b0b0b0', lw=0.8)
            ax.set_yticks(yy); ax.set_yticklabels(variants if ax is row[0] else [], fontsize=8, color=INK2)
            ax.set_title(f'{p}  {title}', fontsize=9.5, color=INK, loc='left')
            ax.set_xlabel('ddG (kcal/mol)', fontsize=8.5, color=INK2)
            if lim:
                ax.set_xlim(min(0, np.nanmin(shown)) - 2, lim * 1.35)
    fig.tight_layout()
    fig.savefig(a.out + '.png', dpi=200, facecolor='white')
    print(f'\nFigure written: {a.out}.png')


if __name__ == '__main__':
    main()
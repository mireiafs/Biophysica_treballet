import argparse, csv, os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

AAS = set('ACDEFGHIKLMNPQRSTVWY')
POS = re.compile(r'^([ACDEFGHIKLMNPQRSTVWY])([A-Z])(\d+)[A-Za-z]?$')
ONE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','HIE':'H','HID':'H','HIP':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M',
       'PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
CLASS = {**{a:'aromatic' for a in 'FWY'}, **{a:'aliphatic apolar' for a in 'VLIMCP'},
         **{a:'polar' for a in 'STNQ'}, **{a:'basic' for a in 'KRH'}, **{a:'acidic' for a in 'DE'}}
BLUE, ORANGE = '#257de0', '#f47230'          # categorical slots 1 and 2
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'


def parse_pssm(path):
    """Return {(chain, resnum): (wt_letter, ddG)} from a FoldX Pssm output file."""
    out, header, shown = {}, None, 0
    for line in open(path):
        tok = [t for t in re.split(r'[\s,;|]+', line.strip()) if t]
        if not tok:
            continue
        singles = [t for t in tok if len(t) == 1 and t in AAS]
        if len(singles) >= 5 and not any(POS.match(t) for t in tok):
            header = singles                       # column header with amino-acid letters
            continue
        i = next((k for k, t in enumerate(tok) if POS.match(t)), None)
        if i is None:
            continue
        wt, ch, num = POS.match(tok[i]).groups()[:3]
        vals = []
        for t in tok[i + 1:]:
            try:
                vals.append(float(t))
            except ValueError:
                pass
        if not vals:
            continue
        if header and len(vals) == len(header) and 'A' in header:
            v = vals[header.index('A')]
        else:
            v = vals[0]
        if shown < 2:
            print(f'   [{os.path.basename(path)}] parsed: "{line.strip()[:70]}" -> {wt}{ch}{num} ddG={v}')
            shown += 1
        out[(ch, int(num))] = (wt, v)
    return out


def ranks(x):
    x = np.asarray(x, float)
    order = np.argsort(x)
    r = np.empty(len(x))
    r[order] = np.arange(len(x))
    for v in np.unique(x):                          # average ties
        m = x == v
        r[m] = r[m].mean()
    return r


def corr(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if len(a) < 3 or a.std() == 0 or b.std() == 0:
        return float('nan'), float('nan')
    return float(np.corrcoef(a, b)[0, 1]), float(np.corrcoef(ranks(a), ranks(b))[0, 1])


def style(ax):
    ax.set_facecolor('white')
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color('#b0b0b0')
    ax.tick_params(colors=INK2, labelsize=8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv')
    ap.add_argument('pssm', nargs='+')
    ap.add_argument('--out', default='foldx_vs_rigid')
    a = ap.parse_args()

    ours = {}
    for r in csv.DictReader(open(a.csv)):
        if r['interface_residue'] == '1' and r['ddG_ala'].strip():
            ours[(r['interface'], r['chain'], int(r['resnum']))] = (r['resname'], float(r['ddG_ala']))

    data = {}
    print('Parsing FoldX files (check that the parsed rows look right):')
    for p in a.pssm:
        m = re.search(r'PSSM_([A-D])([A-D])', os.path.basename(p))
        if not m:
            sys.exit(f'Cannot infer the interface from the file name {p} (expected PSSM_AC.txt style)')
        iface = f'{m.group(1)}-{m.group(2)}'
        rows = []
        for (ch, num), (wt, fx) in parse_pssm(p).items():
            key = (iface, ch, num)
            if key not in ours:
                print(f'   WARNING {iface} {wt}{ch}{num}: not an interface residue in the CSV, skipped')
                continue
            rn, d = ours[key]
            if ONE.get(rn) != wt:
                print(f'   WARNING {iface} {ch}{num}: FoldX letter {wt} vs CSV {rn}')
            rows.append(dict(ch=ch, num=num, wt=wt, rn=rn, ours=d, fx=fx))
        data[iface] = rows
    ifaces = [i for i in ('A-B', 'A-C', 'B-D', 'C-D') if data.get(i)]
    if not ifaces:
        sys.exit('No residues could be matched; send me `head PSSM_AC.txt` and I will adapt the parser.')

    L = lambda r: f"{r['rn'].title()}{r['num']}({r['ch']})"
    print('\n' + '=' * 78 + '\n1. OVERVIEW PER INTERFACE (rigid Ala scan vs FoldX, kcal/mol)\n' + '=' * 78)
    print(f"{'interface':<9}{'n':>3}{'mean rigid':>12}{'mean FoldX':>12}{'Pearson':>9}{'Spearman':>10}"
          f"{'both>0':>8}{'top5 shared':>13}")
    allr = []
    for i in ifaces:
        R = data[i]; o = [r['ours'] for r in R]; f = [r['fx'] for r in R]
        pr, sp = corr(o, f)
        both = sum(1 for x, y in zip(o, f) if x > 0 and y > 0)
        k = min(5, len(R))
        t_o = set(np.argsort(o)[::-1][:k]); t_f = set(np.argsort(f)[::-1][:k])
        print(f'{i:<9}{len(R):>3}{np.mean(o):>12.2f}{np.mean(f):>12.2f}{pr:>9.2f}{sp:>10.2f}'
              f'{both:>6}/{len(R):<2}{len(t_o & t_f):>10}/{k}')
        allr += R
    o = [r['ours'] for r in allr]; f = [r['fx'] for r in allr]
    pr, sp = corr(o, f)
    print(f"{'ALL':<9}{len(allr):>3}{np.mean(o):>12.2f}{np.mean(f):>12.2f}{pr:>9.2f}{sp:>10.2f}")

    print('\n' + '=' * 78 + '\n2. PER-RESIDUE TABLE (sorted by rigid ddG; rank 1 = strongest)\n' + '=' * 78)
    for i in ifaces:
        R = sorted(data[i], key=lambda r: -r['ours'])
        rf = ranks([-r['fx'] for r in R]) + 1
        print(f'\nInterface {i}')
        print(f"{'residue':<12}{'rigid':>8}{'FoldX':>8}{'rank rigid':>12}{'rank FoldX':>12}")
        for n, (r, k) in enumerate(zip(R, rf), 1):
            print(f'{L(r):<12}{r["ours"]:>8.2f}{r["fx"]:>8.2f}{n:>12}{k:>12.0f}')
            r['rd'] = k - n

    print('\n' + '=' * 78 + '\n3. LARGEST DISAGREEMENTS (rank difference within the interface)\n' + '=' * 78)
    for i in ifaces:
        for r in data[i]:
            r['iface'] = i
    worst = sorted(allr, key=lambda r: -abs(r['rd']))[:8]
    for r in worst:
        print(f"  {r['iface']} {L(r):<12} rigid {r['ours']:6.2f}  FoldX {r['fx']:6.2f}  rank shift {r['rd']:+.0f}")
    neg = [r for r in allr if r['fx'] < 0]
    print(f'\nResidues with FoldX ddG < 0 (Ala would improve the interface): {len(neg)}')
    for r in neg:
        print(f"  {r['iface']} {L(r)}  FoldX {r['fx']:.2f}  rigid {r['ours']:.2f}")

    print('\n' + '=' * 78 + '\n4. BY AMINO-ACID CLASS (mean ddG)\n' + '=' * 78)
    print(f"{'class':<18}{'n':>3}{'rigid':>9}{'FoldX':>9}")
    for c in ('aromatic', 'aliphatic apolar', 'polar', 'basic', 'acidic'):
        S = [r for r in allr if CLASS.get(r['wt']) == c]
        if S:
            print(f"{c:<18}{len(S):>3}{np.mean([r['ours'] for r in S]):>9.2f}{np.mean([r['fx'] for r in S]):>9.2f}")

    # ---- figures
    plt.rcParams['font.family'] = 'DejaVu Sans'
    fig, axs = plt.subplots(2, 2, figsize=(9, 7.5))
    for ax, i in zip(axs.flat, ifaces + [None] * (4 - len(ifaces))):
        if i is None:
            ax.axis('off'); continue
        style(ax)
        R = data[i]; x = np.array([r['ours'] for r in R]); y = np.array([r['fx'] for r in R])
        ax.axhline(0, color='#b0b0b0', lw=0.8); ax.axvline(0, color='#b0b0b0', lw=0.8)
        ax.scatter(x, y, s=48, color=BLUE, edgecolor='white', linewidth=1.5, zorder=3)
        for r in R:
            ax.annotate(f"{r['wt']}{r['num']}{r['ch']}", (r['ours'], r['fx']), xytext=(4, 3),
                        textcoords='offset points', fontsize=7, color=INK2)
        pr, sp = corr(x, y)
        ax.set_title(f'{i}   Spearman {sp:.2f}, n = {len(R)}', fontsize=10, color=INK, loc='left')
        ax.set_xlabel('Rigid Ala scan ddG (kcal/mol)', fontsize=8.5, color=INK2)
        ax.set_ylabel('FoldX ddG (kcal/mol)', fontsize=8.5, color=INK2)
    fig.suptitle('Ala scan of the top hot spots: FoldX vs rigid side-chain removal (label = residue + chain)',
                 fontsize=10.5, color=INK, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(a.out + '_scatter.png', dpi=200, facecolor='white')

    fig, axs = plt.subplots(len(ifaces), 2, figsize=(9, 2.7 * len(ifaces)))
    axs = np.atleast_2d(axs)
    for row, i in zip(axs, ifaces):
        R = sorted(data[i], key=lambda r: r['ours'])        # strongest at top
        names = [L(r) for r in R]; yy = np.arange(len(R))
        for ax, key, col, title in ((row[0], 'ours', BLUE, 'rigid Ala scan'), (row[1], 'fx', ORANGE, 'FoldX')):
            style(ax)
            ax.barh(yy, [r[key] for r in R], height=0.6, color=col)
            ax.axvline(0, color='#b0b0b0', lw=0.8)
            ax.set_yticks(yy); ax.set_yticklabels(names if ax is row[0] else [], fontsize=8, color=INK2)
            ax.set_title(f'{i}  {title}', fontsize=9.5, color=INK, loc='left')
            ax.set_xlabel('ddG (kcal/mol)', fontsize=8.5, color=INK2)
    fig.tight_layout()
    fig.savefig(a.out + '_bars.png', dpi=200, facecolor='white')
    print(f'\nFigures written: {a.out}_scatter.png, {a.out}_bars.png')


if __name__ == '__main__':
    main()
#Summaries of the alanine scanning for interpretation.

import argparse
import csv
import math
import statistics as st
from collections import defaultdict

CLASSES = {
    'aliphatic': ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PRO', 'CYS', 'CYX'],
    'aromatic': ['PHE', 'TRP', 'TYR'],
    'acidic': ['ASP', 'GLU'],
    'basic': ['LYS', 'ARG', 'HIS', 'HIE', 'HID', 'HIP'],
    'polar': ['SER', 'THR', 'ASN', 'GLN'],
    'glycine': ['GLY'],
}
CLASS_OF = {res: cls for cls, members in CLASSES.items() for res in members}
EQUIVALENT = [('A-B', 'C-D'), ('A-C', 'B-D')]   # symmetry related interfaces


# statistics

def pearson(x, y):
    if len(x) < 3:
        return float('nan')
    mx, my = st.mean(x), st.mean(y)
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return float('nan')
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(sxx * syy)


def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def spearman(x, y):
    return pearson(ranks(x), ranks(y))


def fmt(value, width=8, decimals=2):
    return f'{value:{width}.{decimals}f}'


# input file reading (results_7.5.csv from alanine scanning)

def read_csv(path):
    by_pair = defaultdict(list)
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['interface_residue'] != '1' or row['ddG_ala'] == '':
                continue
            for key in ('elec', 'vdw', 'solv', 'dG', 'ddG_ala'):
                row[key] = float(row[key])
            row['resnum'] = int(row['resnum'])
            row['label'] = f"{row['chain']}:{row['resname']}{row['resnum']}"
            row['class'] = CLASS_OF.get(row['resname'], 'other')
            by_pair[row['interface']].append(row)
    return by_pair


def dominant_term(row):
    terms = {'electrostatic': row['elec'], 'vdW': row['vdw'], 'solvation': row['solv']}
    name = min(terms, key=terms.get)
    return name if terms[name] < 0 else 'none favourable'


def title(text):
    print('\n' + text)
    print('=' * len(text))


# sections

# If the binding energy difference is more than 2 kcal/mol after mutating a residue to an alanine, it is labeled as a hot spot. 
# Source: https://www.sciencedirect.com/science/article/abs/pii/S0079610714000455

def overview(pairs, threshold):
    title('1. Overview per interface')
    print(f'Hot spot = ddG >= {threshold:.1f} kcal/mol. Ala and Gly (ddG = 0 by construction) are counted as scanned but not as hot spots.\n')
    head = (f'{"interface":>9s} {"scanned":>8s} {"hot":>5s} {"hot %":>6s} {"ddG>0 %":>8s} '
            f'{"median":>7s} {"mean":>7s} {"max":>7s} {"top10 share":>12s}')
    print(head)
    print('-' * len(head))
    for pair, rows in pairs.items():
        values = [r['ddG_ala'] for r in rows]
        hot = [v for v in values if v >= threshold]
        positive = [v for v in values if v > 0]
        top10 = sorted(positive, reverse=True)[:10]
        share = 100 * sum(top10) / sum(positive) if positive else float('nan')
        print(f'{pair:>9s} {len(values):8d} {len(hot):5d} {100 * len(hot) / len(values):6.1f} '
              f'{100 * len(positive) / len(values):8.1f} {st.median(values):7.2f} '
              f'{st.mean(values):7.2f} {max(values):7.2f} {share:11.1f}%')
    print('\ntop10 share = fraction of the total positive ddG carried by the ten largest residues\n(high = a few hot spots dominate; low = diffuse interface).')


def top_residues(pairs, top):
    title(f'2. Top {top} residues per interface')
    for pair, rows in pairs.items():
        print(f'\nInterface {pair}')
        head = (f'{"residue":>10s} {"ddG":>7s} {"direct dG":>9s} {"elec":>7s} {"vdw":>7s} '
                f'{"solv":>7s}  dominant term')
        print(head)
        print('-' * (len(head) + 12))
        for r in sorted(rows, key=lambda r: -r['ddG_ala'])[:top]:
            print(f'{r["label"]:>10s} {fmt(r["ddG_ala"], 7)} {fmt(r["dG"], 9)} '
                  f'{fmt(r["elec"], 7)} {fmt(r["vdw"], 7)} {fmt(r["solv"], 7)}  '
                  f'{dominant_term(r)}')


def unfavourable(pairs, limit=-0.5):
    title(f'3. Side chains that are net unfavourable (ddG < {limit})')
    print('Repulsive electrostatics, desolvation larger than the gain, or a steric clash.\n')
    for pair, rows in pairs.items():
        bad = sorted((r for r in rows if r['ddG_ala'] < limit), key=lambda r: r['ddG_ala'])
        print(f'{pair}: {len(bad)} residues')
        for r in bad[:8]:
            print(f'    {r["label"]:>10s} ddG {fmt(r["ddG_ala"], 7)}   elec {fmt(r["elec"], 6)} '
                  f'vdw {fmt(r["vdw"], 6)} solv {fmt(r["solv"], 6)}')


def by_class(pairs, min_residues):
    title('4. Mean ddG per residue class')
    names = [c for c in CLASSES if c != 'glycine']
    head = f'{"interface":>9s} ' + ' '.join(f'{c:>14s}' for c in names)
    print('Entries are mean (n). Gly is 0 by construction and left out. Large side chains remove more atoms,\nso part of the class differences is just size.\n')
    print(head)
    print('-' * len(head))
    pooled = defaultdict(list)
    for pair, rows in pairs.items():
        cells = []
        for cls in names:
            values = [r['ddG_ala'] for r in rows if r['class'] == cls]
            cells.append(f'{st.mean(values):7.2f} ({len(values):3d})' if values else f'{"-":>14s}')
            if len(rows) >= min_residues:
                pooled[cls].extend(values)
        print(f'{pair:>9s} ' + ' '.join(f'{c:>14s}' for c in cells))
    cells = [f'{st.mean(pooled[c]):7.2f} ({len(pooled[c]):3d})' if pooled[c] else f'{"-":>14s}'
             for c in names]
    print(f'{"pooled":>9s} ' + ' '.join(f'{c:>14s}' for c in cells))


def correlation(pairs):
    title('5. Direct dG vs alanine scanning')
    print('Residues with ddG = 0 (Ala, Gly) are left out. ddG is minus the side-chain\n'
          'energy, so a strong negative correlation with dG is expected; "backbone" is\n'
          'dG + ddG, the part of the direct energy that Ala scanning does not see.\n')
    head = (f'{"interface":>9s} {"n":>5s} {"Pearson":>8s} {"Spearman":>9s} '
            f'{"backbone mean":>14s} {"backbone sd":>12s}')
    print(head)
    print('-' * len(head))
    for pair, rows in pairs.items():
        used = [r for r in rows if r['ddG_ala'] != 0.0]
        if len(used) < 3:
            continue
        direct = [r['dG'] for r in used]
        ddg = [r['ddG_ala'] for r in used]
        backbone = [r['dG'] + r['ddG_ala'] for r in used]
        print(f'{pair:>9s} {len(used):5d} {pearson(direct, ddg):8.2f} '
              f'{spearman(direct, ddg):9.2f} {st.mean(backbone):14.2f} '
              f'{st.pstdev(backbone):12.2f}')
    print('\nResidues where the two rankings disagree most (rank 1 = most stabilising):')
    for pair, rows in pairs.items():
        used = [r for r in rows if r['ddG_ala'] != 0.0]
        if len(used) < 20:
            continue
        r_direct = ranks([r['dG'] for r in used])        # 1 = most stabilising
        r_ddg = ranks([-r['ddG_ala'] for r in used])     # 1 = most stabilising
        diffs = sorted(zip(used, r_direct, r_ddg), key=lambda t: -abs(t[1] - t[2]))[:4]
        text = ', '.join(f'{r["label"]} (rank by dG {int(a)}, by ddG {int(b)})'
                         for r, a, b in diffs)
        print(f'    {pair}: {text}')


def symmetry(pairs):
    title('6. Symmetry checks')
    print('(a) Same residue on both chains of one interface. The interfaces are '
          'two-fold symmetric,\n    so the two values should agree.\n')
    for pair, rows in pairs.items():
        if len(rows) < 20:
            continue
        chain1, chain2 = pair.split('-')
        first = {(r['resnum'], r['resname']): r['ddG_ala'] for r in rows if r['chain'] == chain1}
        second = {(r['resnum'], r['resname']): r['ddG_ala'] for r in rows if r['chain'] == chain2}
        common = sorted(set(first) & set(second))
        if len(common) < 3:
            continue
        x = [first[k] for k in common]
        y = [second[k] for k in common]
        worst = sorted(common, key=lambda k: -abs(first[k] - second[k]))[:3]
        text = ', '.join(f'{k[1]}{k[0]} ({first[k]:.1f} vs {second[k]:.1f})' for k in worst)
        print(f'{pair}: {len(common)} shared residues, Pearson {pearson(x, y):.2f}; '
              f'largest differences: {text}')

    print('\n(b) Equivalent interfaces (residues matched by number; chain values '
          'averaged).\n    Large differences point to structural artefacts.\n')
    for left, right in EQUIVALENT:
        if left not in pairs or right not in pairs:
            continue

        def table(rows):
            grouped = defaultdict(list)
            for r in rows:
                grouped[(r['resnum'], r['resname'])].append(r['ddG_ala'])
            return {k: st.mean(v) for k, v in grouped.items()}

        a, b = table(pairs[left]), table(pairs[right])
        common = sorted(set(a) & set(b))
        if len(common) < 3:
            continue
        x = [a[k] for k in common]
        y = [b[k] for k in common]
        worst = sorted(common, key=lambda k: -abs(a[k] - b[k]))[:4]
        text = ', '.join(f'{k[1]}{k[0]} ({left} {a[k]:.1f} / {right} {b[k]:.1f})' for k in worst)
        print(f'{left} vs {right}: {len(common)} shared residues, Pearson '
              f'{pearson(x, y):.2f}, Spearman {spearman(x, y):.2f}')
        print(f'    largest differences: {text}')


def clashes(pairs, limit=5.0):
    title(f'7. Suspected steric clashes (residue vdW > +{limit} kcal/mol)')
    print('A favourable interface residue should have a negative vdW term; a large '
          'positive value means\natoms overlap in the model, and its ddG is then an '
          'artefact (side chain removal "removes the clash").\n')
    found = False
    for pair, rows in pairs.items():
        for r in sorted(rows, key=lambda r: -r['vdw']):
            if r['vdw'] > limit:
                found = True
                print(f'{pair:>9s} {r["label"]:>10s} vdw {fmt(r["vdw"], 7)}   ddG {fmt(r["ddG_ala"], 7)}')
    if not found:
        print('None.')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('csv_file')
    parser.add_argument('--threshold', type=float, default=2.0,
                        help='ddG threshold for a hot spot (default 2.0)')
    parser.add_argument('--top', type=int, default=10, help='residues listed per interface')
    parser.add_argument('--min-residues', type=int, default=20,
                        help='interfaces with fewer scanned residues are treated as '
                             'non-contacts (default 20)')
    args = parser.parse_args()

    pairs = read_csv(args.csv_file)
    skipped = [p for p, rows in pairs.items() if len(rows) < args.min_residues]
    pairs = {p: rows for p, rows in sorted(pairs.items()) if len(rows) >= args.min_residues}
    print(f'File: {args.csv_file}')
    print(f'Interfaces analysed: {", ".join(pairs)}')
    if skipped:
        print(f'Skipped (fewer than {args.min_residues} scanned residues, no real contact): '
              f'{", ".join(skipped)}')

    overview(pairs, args.threshold)
    top_residues(pairs, args.top)
    unfavourable(pairs)
    by_class(pairs, args.min_residues)
    correlation(pairs)
    symmetry(pairs)
    clashes(pairs)


if __name__ == '__main__':
    main()

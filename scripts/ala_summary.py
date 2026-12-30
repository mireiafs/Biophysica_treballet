# Summaries of the alanine scanning for interpretation.

import argparse
import csv
import math
import statistics as st
from collections import defaultdict

# classify amino acids according to their side-chain properties
CLASSES = {
    'aliphatic': ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PRO', 'CYS', 'CYX'],
    'aromatic': ['PHE', 'TRP', 'TYR'],
    'acidic': ['ASP', 'GLU'],
    'basic': ['LYS', 'ARG', 'HIS', 'HIE', 'HID', 'HIP'],
    'polar': ['SER', 'THR', 'ASN', 'GLN'],
    'glycine': ['GLY'],
}

# assign each amino acid to its corresponding class
CLASS_OF = {res: cls for cls, members in CLASSES.items() for res in members}

# pairs of interfaces that are equivalent due to the symmetry of the structure
EQUIVALENT = [('A-B', 'C-D'), ('A-C', 'B-D')]   # symmetry related interfaces


# statistics

# calculate the Pearson correlation coefficient between two sets of values
def pearson(x, y):
    # at least three values are needed to calculate the correlation
    if len(x) < 3:
        return float('nan')

    # calculate the mean of both sets
    mx, my = st.mean(x), st.mean(y)

    # calculate the sum of squared differences from the mean
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)

    # avoid division by zero if one set has no variation
    if sxx == 0 or syy == 0:
        return float('nan')

    # calculate and return the Pearson correlation coefficient
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(sxx * syy)


# assign ranks to the values, giving tied values the average rank
def ranks(values):
    # sort the indices according to their corresponding values
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0

    # go through the sorted values and assign their ranks
    while i < len(order):
        j = i

        # identify consecutive values that are equal
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1

        # assign the average rank to all values that are tied
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1

        i = j + 1
    return out


# calculate the Spearman correlation using the ranks instead of the original values
def spearman(x, y):
    return pearson(ranks(x), ranks(y))


# format numerical values with a fixed width and number of decimal places
def fmt(value, width=8, decimals=2):
    return f'{value:{width}.{decimals}f}'


# input file reading (results_7.5.csv from alanine scanning)

# read the alanine scanning results and organize residues by interface
def read_csv(path):
    by_pair = defaultdict(list)

    # read the CSV file row by row
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):

            # only keep residues that belong to the interface and have a calculated ddG
            if row['interface_residue'] != '1' or row['ddG_ala'] == '':
                continue

            # convert the energy values into floats and the residue number into an integer
            for key in ('elec', 'vdw', 'solv', 'dG', 'ddG_ala'):
                row[key] = float(row[key])
            row['resnum'] = int(row['resnum'])

            # create a residue label and assign its amino acid class
            row['label'] = f"{row['chain']}:{row['resname']}{row['resnum']}"
            row['class'] = CLASS_OF.get(row['resname'], 'other')

            # store the residue under its corresponding interface
            by_pair[row['interface']].append(row)
    return by_pair


# identify the energy contribution that is most favourable for each residue
def dominant_term(row):
    terms = {'electrostatic': row['elec'], 'vdW': row['vdw'], 'solvation': row['solv']}

    # find the term with the lowest energy value
    name = min(terms, key=terms.get)

    # only consider the term favourable if its energy is negative
    return name if terms[name] < 0 else 'none favourable'


# print a section title with a line underneath
def title(text):
    print('\n' + text)
    print('=' * len(text))


# sections

# If the binding energy difference is more than 2 kcal/mol after mutating a residue to an alanine, it is labeled as a hot spot.
# Source: https://www.sciencedirect.com/science/article/abs/pii/S0079610714000455

# summarize the number and distribution of hot spots in each interface
def overview(pairs, threshold):
    title('1. Overview per interface')

    # display the threshold used to identify hot spots
    print(f'Hot spot = ddG >= {threshold:.1f} kcal/mol. Ala and Gly (ddG = 0 by construction) are counted as scanned but not as hot spots.\n')

    # define the columns of the summary table
    head = (f'{"interface":>9s} {"scanned":>8s} {"hot":>5s} {"hot %":>6s} {"ddG>0 %":>8s} '
            f'{"median":>7s} {"mean":>7s} {"max":>7s} {"top10 share":>12s}')
    print(head)
    print('-' * len(head))

    # analyze the alanine scanning results for each interface
    for pair, rows in pairs.items():
        values = [r['ddG_ala'] for r in rows]

        # count the residues classified as hot spots and those with positive ddG
        hot = [v for v in values if v >= threshold]
        positive = [v for v in values if v > 0]

        # calculate the fraction of total positive ddG contributed by the ten largest values
        top10 = sorted(positive, reverse=True)[:10]
        share = 100 * sum(top10) / sum(positive) if positive else float('nan')

        # print the number of scanned residues and the main statistical values
        print(f'{pair:>9s} {len(values):8d} {len(hot):5d} {100 * len(hot) / len(values):6.1f} '
              f'{100 * len(positive) / len(values):8.1f} {st.median(values):7.2f} '
              f'{st.mean(values):7.2f} {max(values):7.2f} {share:11.1f}%')

    # explain the meaning of the top10 share
    print('\ntop10 share = fraction of the total positive ddG carried by the ten largest residues\n(high = a few hot spots dominate; low = diffuse interface).')


# display the residues with the highest ddG values in each interface
def top_residues(pairs, top):
    title(f'2. Top {top} residues per interface')

    # analyze each interface separately
    for pair, rows in pairs.items():
        print(f'\nInterface {pair}')

        # define the columns of the residue energy table
        head = (f'{"residue":>10s} {"ddG":>7s} {"direct dG":>9s} {"elec":>7s} {"vdw":>7s} '
                f'{"solv":>7s}  dominant term')
        print(head)
        print('-' * (len(head) + 12))

        # sort residues by ddG and display the highest values
        for r in sorted(rows, key=lambda r: -r['ddG_ala'])[:top]:
            print(f'{r["label"]:>10s} {fmt(r["ddG_ala"], 7)} {fmt(r["dG"], 9)} '
                  f'{fmt(r["elec"], 7)} {fmt(r["vdw"], 7)} {fmt(r["solv"], 7)}  '
                  f'{dominant_term(r)}')


# identify residues whose alanine substitution gives a negative ddG
def unfavourable(pairs, limit=-0.5):
    title(f'3. Side chains that are net unfavourable (ddG < {limit})')
    print('Repulsive electrostatics, desolvation larger than the gain, or a steric clash.\n')

    # analyze the residues in each interface
    for pair, rows in pairs.items():

        # select residues below the specified ddG threshold and sort them by ddG
        bad = sorted((r for r in rows if r['ddG_ala'] < limit), key=lambda r: r['ddG_ala'])
        print(f'{pair}: {len(bad)} residues')

        # display up to eight residues with their energy contributions
        for r in bad[:8]:
            print(f'    {r["label"]:>10s} ddG {fmt(r["ddG_ala"], 7)}   elec {fmt(r["elec"], 6)} '
                  f'vdw {fmt(r["vdw"], 6)} solv {fmt(r["solv"], 6)}')


# compare the mean ddG values between the different amino acid classes
def by_class(pairs, min_residues):
    title('4. Mean ddG per residue class')

    # exclude glycine because its ddG is zero by construction
    names = [c for c in CLASSES if c != 'glycine']

    # define the columns of the table
    head = f'{"interface":>9s} ' + ' '.join(f'{c:>14s}' for c in names)
    print('Entries are mean (n). Gly is 0 by construction and left out. Large side chains remove more atoms,\nso part of the class differences is just size.\n')
    print(head)
    print('-' * len(head))

    # store values from the interfaces that meet the minimum residue requirement
    pooled = defaultdict(list)

    # calculate the mean ddG for each amino acid class in every interface
    for pair, rows in pairs.items():
        cells = []
        for cls in names:
            values = [r['ddG_ala'] for r in rows if r['class'] == cls]

            # display the mean ddG and the number of residues in each class
            cells.append(f'{st.mean(values):7.2f} ({len(values):3d})' if values else f'{"-":>14s}')

            # collect values from interfaces with enough scanned residues
            if len(rows) >= min_residues:
                pooled[cls].extend(values)

        print(f'{pair:>9s} ' + ' '.join(f'{c:>14s}' for c in cells))

    # calculate and display the mean ddG using all the pooled interface values
    cells = [f'{st.mean(pooled[c]):7.2f} ({len(pooled[c]):3d})' if pooled[c] else f'{"-":>14s}'
             for c in names]
    print(f'{"pooled":>9s} ' + ' '.join(f'{c:>14s}' for c in cells))


# compare direct residue energies with the ddG obtained from alanine scanning
def correlation(pairs):
    title('5. Direct dG vs alanine scanning')
    print('Residues with ddG = 0 (Ala, Gly) are left out. ddG is minus the side-chain\n'
          'energy, so a strong negative correlation with dG is expected; "backbone" is\n'
          'dG + ddG, the part of the direct energy that Ala scanning does not see.\n')

    # define the columns for the correlation analysis
    head = (f'{"interface":>9s} {"n":>5s} {"Pearson":>8s} {"Spearman":>9s} '
            f'{"backbone mean":>14s} {"backbone sd":>12s}')
    print(head)
    print('-' * len(head))

    # calculate the correlations for each interface
    for pair, rows in pairs.items():

        # exclude alanine and glycine residues because their ddG is zero
        used = [r for r in rows if r['ddG_ala'] != 0.0]
        if len(used) < 3:
            continue

        # obtain the direct energy, alanine scanning ddG and estimated backbone contribution
        direct = [r['dG'] for r in used]
        ddg = [r['ddG_ala'] for r in used]
        backbone = [r['dG'] + r['ddG_ala'] for r in used]

        # display the Pearson and Spearman correlations and backbone statistics
        print(f'{pair:>9s} {len(used):5d} {pearson(direct, ddg):8.2f} '
              f'{spearman(direct, ddg):9.2f} {st.mean(backbone):14.2f} '
              f'{st.pstdev(backbone):12.2f}')

    print('\nResidues where the two rankings disagree most (rank 1 = most stabilising):')

    # identify residues with the largest differences between the two rankings
    for pair, rows in pairs.items():
        used = [r for r in rows if r['ddG_ala'] != 0.0]
        if len(used) < 20:
            continue

        # calculate the ranks according to direct energy and alanine scanning ddG
        r_direct = ranks([r['dG'] for r in used])        # 1 = most stabilising
        r_ddg = ranks([-r['ddG_ala'] for r in used])     # 1 = most stabilising

        # select the four residues with the largest ranking differences
        diffs = sorted(zip(used, r_direct, r_ddg), key=lambda t: -abs(t[1] - t[2]))[:4]
        text = ', '.join(f'{r["label"]} (rank by dG {int(a)}, by ddG {int(b)})'
                         for r, a, b in diffs)
        print(f'    {pair}: {text}')


# check whether equivalent residues and interfaces have similar alanine scanning results
def symmetry(pairs):
    title('6. Symmetry checks')
    print('(a) Same residue on both chains of one interface. The interfaces are '
          'two-fold symmetric,\n    so the two values should agree.\n')

    # compare the same residues in the two chains of each interface
    for pair, rows in pairs.items():
        if len(rows) < 20:
            continue

        # separate the two chains and their corresponding residue energies
        chain1, chain2 = pair.split('-')
        first = {(r['resnum'], r['resname']): r['ddG_ala'] for r in rows if r['chain'] == chain1}
        second = {(r['resnum'], r['resname']): r['ddG_ala'] for r in rows if r['chain'] == chain2}

        # identify residues present in both chains
        common = sorted(set(first) & set(second))
        if len(common) < 3:
            continue

        # compare the ddG values for the shared residues
        x = [first[k] for k in common]
        y = [second[k] for k in common]

        # find the three residues with the largest differences between chains
        worst = sorted(common, key=lambda k: -abs(first[k] - second[k]))[:3]
        text = ', '.join(f'{k[1]}{k[0]} ({first[k]:.1f} vs {second[k]:.1f})' for k in worst)
        print(f'{pair}: {len(common)} shared residues, Pearson {pearson(x, y):.2f}; '
              f'largest differences: {text}')

    print('\n(b) Equivalent interfaces (residues matched by number; chain values '
          'averaged).\n    Large differences point to structural artefacts.\n')

    # compare pairs of symmetry-related interfaces
    for left, right in EQUIVALENT:
        if left not in pairs or right not in pairs:
            continue

        # group residues by residue number and name, and calculate their mean ddG
        def table(rows):
            grouped = defaultdict(list)
            for r in rows:
                grouped[(r['resnum'], r['resname'])].append(r['ddG_ala'])
            return {k: st.mean(v) for k, v in grouped.items()}

        a, b = table(pairs[left]), table(pairs[right])

        # identify residues shared by both equivalent interfaces
        common = sorted(set(a) & set(b))
        if len(common) < 3:
            continue

        # compare the mean ddG values between the two interfaces
        x = [a[k] for k in common]
        y = [b[k] for k in common]

        # find the four residues with the largest differences
        worst = sorted(common, key=lambda k: -abs(a[k] - b[k]))[:4]
        text = ', '.join(f'{k[1]}{k[0]} ({left} {a[k]:.1f} / {right} {b[k]:.1f})' for k in worst)
        print(f'{left} vs {right}: {len(common)} shared residues, Pearson '
              f'{pearson(x, y):.2f}, Spearman {spearman(x, y):.2f}')
        print(f'    largest differences: {text}')


# identify residues with unusually high positive van der Waals energies
def clashes(pairs, limit=5.0):
    title(f'7. Suspected steric clashes (residue vdW > +{limit} kcal/mol)')
    print('A favourable interface residue should have a negative vdW term; a large '
          'positive value means\natoms overlap in the model, and its ddG is then an '
          'artefact (side chain removal "removes the clash").\n')

    # check all residues for unusually high positive vdW energy values
    found = False
    for pair, rows in pairs.items():
        for r in sorted(rows, key=lambda r: -r['vdw']):
            if r['vdw'] > limit:
                found = True
                print(f'{pair:>9s} {r["label"]:>10s} vdw {fmt(r["vdw"], 7)}   ddG {fmt(r["ddG_ala"], 7)}')

    # indicate if no possible steric clashes were identified
    if not found:
        print('None.')


# main function

def main():
    # define the command-line arguments and their default values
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

    # read the CSV file and organize the results by interface
    pairs = read_csv(args.csv_file)

    # identify interfaces with fewer scanned residues than the minimum required
    skipped = [p for p, rows in pairs.items() if len(rows) < args.min_residues]

    # keep only interfaces that meet the minimum residue requirement
    pairs = {p: rows for p, rows in sorted(pairs.items()) if len(rows) >= args.min_residues}

    # display the input file and the interfaces included in the analysis
    print(f'File: {args.csv_file}')
    print(f'Interfaces analysed: {", ".join(pairs)}')

    # display the interfaces that were excluded from the analysis
    if skipped:
        print(f'Skipped (fewer than {args.min_residues} scanned residues, no real contact): '
              f'{", ".join(skipped)}')

    # execute all the analysis sections
    overview(pairs, args.threshold)
    top_residues(pairs, args.top)
    unfavourable(pairs)
    by_class(pairs, args.min_residues)
    correlation(pairs)
    symmetry(pairs)
    clashes(pairs)


if __name__ == '__main__':
    # execute the main function when the script is run directly
    main()

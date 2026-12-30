
# Compare the effect of variants on the interface energy: rigid model vs FoldX.

import argparse, glob, os, re, sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from compare_variants import parse as parse_rigid, variant_name, REAL_INTERFACES

# Colours used to distinguish the rigid model and FoldX in the figures.
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'


def read_interaction(path):
    """Return {column name: float} of the data row of an Interaction_*_AC.fxout file."""
    # Read all lines from the FoldX interaction output file.
    lines = [l.rstrip('\n') for l in open(path)]

    # Search for the row containing the interaction energy column names.
    for k, line in enumerate(lines):
        cells = [c.strip() for c in line.split('\t')]
        if 'Interaction Energy' in cells:

            # The numerical values are expected in the following non-empty row.
            for nxt in lines[k + 1:]:
                vals = [c.strip() for c in nxt.split('\t')]
                if len(vals) >= len(cells) - 1 and any(vals):
                    out = {}

                    # Calculate the offset to tolerate a missing or extra leading cell.
                    off = len(vals) - len(cells)

                    # Associate each column name with its numerical value.
                    for name, val in zip(cells, vals[off:] if off > 0 else vals):
                        try:
                            out[name] = float(val)
                        except ValueError:
                            # Ignore cells that cannot be converted into numbers.
                            pass
                    return out

    # Raise an error if the interaction energy header cannot be found.
    raise ValueError(f'No "Interaction Energy" header found in {path}')


def pick(d, *names):
    # Convert the column names to lowercase to make the search case-insensitive.
    low = {k.lower(): v for k, v in d.items()}

    # Sum the values corresponding to the requested column names.
    tot, found = 0.0, False
    for n in names:
        if n.lower() in low:
            tot += low[n.lower()]
            found = True

    # Return NaN if none of the requested columns were found.
    return tot if found else float('nan')


def terms(d):
    # Extract the total interaction energy and the different energy contributions.
    # Some contributions combine multiple FoldX columns.
    return dict(ie=pick(d, 'Interaction Energy'),
                hbond=pick(d, 'Backbone Hbond', 'Sidechain Hbond'),
                vdw=pick(d, 'Van der Waals'),
                elec=pick(d, 'Electrostatics'),
                solv=pick(d, 'Solvation Polar', 'Solvation Hydrophobic'),
                entr=pick(d, 'entropy sidechain', 'entropy mainchain'))


def style(ax):
    # Add a grid to the x-axis and place it behind the plotted data.
    ax.grid(color=GRID, lw=0.6, axis='x')
    ax.set_axisbelow(True)

    # Remove the upper and right borders.
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

    # Set the colour of the remaining borders and axis labels.
    for s in ('left', 'bottom'):
        ax.spines[s].set_color('#b0b0b0')
    ax.tick_params(colors=INK2, labelsize=8)


def main():
    # Define the command-line arguments.
    ap = argparse.ArgumentParser()
    ap.add_argument('rigid_wt')                  # Rigid model results for the wild-type structure.
    ap.add_argument('--rigid', nargs='+', required=True)  # Rigid model results for the mutant variants.
    ap.add_argument('--foldx-dir', default='.')  # Directory containing the FoldX output files.
    ap.add_argument('--out', default='variants_foldx')  # Prefix for the output figure.
    a = ap.parse_args()

    # Read the rigid model results for the wild-type structure.
    wt = parse_rigid(a.rigid_wt)

    # Store the comparison results for all variants and interfaces.
    rows = []
    for path in a.rigid:
        # Identify the variant from its input filename.
        v = variant_name(path)

        # Read the rigid model results for the current mutant.
        mut = parse_rigid(path)

        # Compare each of the real interfaces.
        for p in REAL_INTERFACES:
            # Convert the interface name into the chain pair used in the FoldX filenames.
            xy = p.replace('-', '')

            # Construct the filenames for the mutant and wild-type FoldX interaction results.
            fm = os.path.join(a.foldx_dir, f'Interaction_{v}_mut_{xy}_AC.fxout')
            fw = os.path.join(a.foldx_dir, f'Interaction_{v}_wt_{xy}_AC.fxout')

            # Skip the comparison if the rigid results or FoldX files are missing.
            if p not in wt or p not in mut or not (os.path.exists(fm) and os.path.exists(fw)):
                print(f'(skipped {v} {p}: missing file)', file=sys.stderr)
                continue

            # Read the FoldX interaction energies for the mutant and wild type.
            m, w = read_interaction(fm), read_interaction(fw)

            # Extract the total interaction energy and individual energy contributions.
            tm, tw = terms(m), terms(w)

            # Stop if the total interaction energy could not be found in the mutant file.
            if np.isnan(tm['ie']):
                sys.exit(f'Columns found in {fm}: {list(m)}')

            # Calculate the energy difference between mutant and wild type.
            # Positive ddG means that the mutation weakens the interface.
            # Store the rigid model difference and the FoldX differences for each energy term.
            rows.append(dict(v=v, p=p, rigid=mut[p]['all']['dG'] - wt[p]['all']['dG'],
                             fx=tm['ie'] - tw['ie'], **{k: tm[k] - tw[k] for k in ('hbond', 'vdw', 'elec', 'solv', 'entr')}))

    # Stop if no valid comparisons were obtained.
    if not rows:
        sys.exit('Nothing to compare: check --foldx-dir and the file names.')

    # Print the sign convention and the energy contributions included in the comparison.
    print('ddG = E(mutant) - E(wild type), kcal/mol; positive = weaker interface')
    print('FoldX term changes: H-bonds (back+side), vdW, electrostatics, solvation (polar+hydrophobic), entropy (side+main)\n')

    # Define the column headers for the results table.
    head = f"{'variant':<8}{'interface':<10}{'rigid':>9}{'FoldX':>8} | {'Hbond':>7}{'vdW':>7}{'elec':>7}{'solv':>7}{'entr':>7}"
    print(head)
    print('-' * len(head))

    # Print the energy differences for each variant and interface.
    last = None
    for r in rows:
        # Add an empty line when moving to a different variant.
        if last and r['v'] != last:
            print()
        last = r['v']

        # Display the rigid model ddG, FoldX ddG and individual FoldX energy term changes.
        print(f"{r['v']:<8}{r['p']:<10}{r['rigid']:>9.2f}{r['fx']:>8.2f} | {r['hbond']:>7.2f}{r['vdw']:>7.2f}"
              f"{r['elec']:>7.2f}{r['solv']:>7.2f}{r['entr']:>7.2f}")

    # Sum the energy differences for the two large interfaces, A-C and B-D.
    print('\nLarge interfaces (A-C + B-D summed over both):')
    for v in dict.fromkeys(r['v'] for r in rows):
        # Select the results belonging to the current variant and the two large interfaces.
        S = [r for r in rows if r['v'] == v and r['p'] in ('A-C', 'B-D')]

        # Print the combined rigid and FoldX energy differences.
        print(f"  {v:<7} rigid {sum(r['rigid'] for r in S):8.2f}   FoldX {sum(r['fx'] for r in S):7.2f}")

    # Obtain the list of unique variants while preserving their original order.
    variants = list(dict.fromkeys(r['v'] for r in rows))

if __name__ == '__main__':
    # Run the main function when the script is executed directly.
    main()

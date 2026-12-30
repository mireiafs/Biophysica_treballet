
import argparse, csv, os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Use a non-interactive backend to save figures without opening a window.
import matplotlib.pyplot as plt

# Set of valid amino-acid one-letter codes.
AAS = set('ACDEFGHIKLMNPQRSTVWY')

# Regular expression to identify FoldX residue labels:
# wild-type amino acid + chain + residue number + optional insertion code.
POS = re.compile(r'^([ACDEFGHIKLMNPQRSTVWY])([A-Z])(\d+)[A-Za-z]?$')

# Dictionary to convert three-letter amino-acid codes into one-letter codes.
ONE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','HIE':'H','HID':'H','HIP':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M',
       'PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

# Group amino acids into chemical classes for the comparison.
CLASS = {**{a:'aromatic' for a in 'FWY'}, **{a:'aliphatic apolar' for a in 'VLIMCP'},
         **{a:'polar' for a in 'STNQ'}, **{a:'basic' for a in 'KRH'}, **{a:'acidic' for a in 'DE'}}

# Colours used for the two methods in the figures.
BLUE, ORANGE = '#257de0', '#f47230'          # categorical slots 1 and 2
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'


def parse_pssm(path):
    """Return {(chain, resnum): (wt_letter, ddG)} from a FoldX Pssm output file."""
    # Store the parsed residue information.
    out, header, shown = {}, None, 0

    # Read the PSSM file line by line.
    for line in open(path):
        # Split the line into tokens, accepting different possible separators.
        tok = [t for t in re.split(r'[\s,;|]+', line.strip()) if t]
        if not tok:
            continue

        # Identify lines containing amino-acid letters that may represent the column header.
        singles = [t for t in tok if len(t) == 1 and t in AAS]
        if len(singles) >= 5 and not any(POS.match(t) for t in tok):
            header = singles                       # column header with amino-acid letters
            continue

        # Find the token containing the residue identifier.
        i = next((k for k, t in enumerate(tok) if POS.match(t)), None)
        if i is None:
            continue

        # Extract the wild-type amino acid, chain and residue number.
        wt, ch, num = POS.match(tok[i]).groups()[:3]

        # Convert the remaining tokens into numerical values when possible.
        vals = []
        for t in tok[i + 1:]:
            try:
                vals.append(float(t))
            except ValueError:
                pass

        # Skip rows without numerical values.
        if not vals:
            continue

        # If the header matches the number of values, select the alanine column.
        # Otherwise, use the first numerical value.
        if header and len(vals) == len(header) and 'A' in header:
            v = vals[header.index('A')]
        else:
            v = vals[0]

        # Print the first two parsed rows to check that the parser is working correctly.
        if shown < 2:
            print(f'   [{os.path.basename(path)}] parsed: "{line.strip()[:70]}" -> {wt}{ch}{num} ddG={v}')
            shown += 1

        # Store the ddG value using chain and residue number as the key.
        out[(ch, int(num))] = (wt, v)

    return out


def ranks(x):
    # Convert the input values into a NumPy array.
    x = np.asarray(x, float)

    # Obtain the order of the values and assign an initial rank to each one.
    order = np.argsort(x)
    r = np.empty(len(x))
    r[order] = np.arange(len(x))

    # Assign the average rank to values that are tied.
    for v in np.unique(x):                          # average ties
        m = x == v
        r[m] = r[m].mean()

    return r


def corr(a, b):
    # Convert both datasets into NumPy arrays.
    a, b = np.asarray(a), np.asarray(b)

    # Correlation cannot be calculated reliably with fewer than three values
    # or when either dataset has no variation.
    if len(a) < 3 or a.std() == 0 or b.std() == 0:
        return float('nan'), float('nan')

    # Calculate Pearson correlation using the original values
    # and Spearman correlation using their ranks.
    return float(np.corrcoef(a, b)[0, 1]), float(np.corrcoef(ranks(a), ranks(b))[0, 1])


def style(ax):
    # Set the background colour and grid of the plot.
    ax.set_facecolor('white')
    ax.grid(color=GRID, lw=0.6)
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
    ap.add_argument('csv')                         # CSV file containing the rigid alanine scan results.
    ap.add_argument('pssm', nargs='+')              # One or more FoldX PSSM files.
    ap.add_argument('--out', default='foldx_vs_rigid')  # Prefix used for the output figures.
    a = ap.parse_args()

    # Read the rigid alanine scan results from the CSV file.
    # Only keep residues identified as interface residues and with a non-empty ddG value.
    ours = {}
    for r in csv.DictReader(open(a.csv)):
        if r['interface_residue'] == '1' and r['ddG_ala'].strip():
            # Use interface, chain and residue number to identify each residue.
            ours[(r['interface'], r['chain'], int(r['resnum']))] = (r['resname'], float(r['ddG_ala']))

    # Read the FoldX PSSM files and match their residues with the rigid scan results.
    data = {}
    print('Parsing FoldX files (check that the parsed rows look right):')
    for p in a.pssm:
        # Extract the two chains defining the interface from the PSSM filename.
        m = re.search(r'PSSM_([A-D])([A-D])', os.path.basename(p))
        if not m:
            sys.exit(f'Cannot infer the interface from the file name {p} (expected PSSM_AC.txt style)')

        # Format the interface identifier.
        iface = f'{m.group(1)}-{m.group(2)}'
        rows = []

        # Parse each residue and its corresponding FoldX ddG value.
        for (ch, num), (wt, fx) in parse_pssm(p).items():
            key = (iface, ch, num)

            # Skip residues that are not present in the rigid scan interface results.
            if key not in ours:
                print(f'   WARNING {iface} {wt}{ch}{num}: not an interface residue in the CSV, skipped')
                continue

            # Retrieve the three-letter amino-acid name and rigid scan ddG.
            rn, d = ours[key]

            # Check whether the wild-type amino acid agrees between the two methods.
            if ONE.get(rn) != wt:
                print(f'   WARNING {iface} {ch}{num}: FoldX letter {wt} vs CSV {rn}')

            # Store the information needed for the comparison.
            rows.append(dict(ch=ch, num=num, wt=wt, rn=rn, ours=d, fx=fx))

        data[iface] = rows

    # Keep the interfaces in the expected order, provided they contain matched residues.
    ifaces = [i for i in ('A-B', 'A-C', 'B-D', 'C-D') if data.get(i)]

    # Stop if no residues could be matched between the two methods.
    if not ifaces:
        sys.exit('No residues could be matched; send me `head PSSM_AC.txt` and I will adapt the parser.')

    # Define a short label for each residue, including its chain.
    L = lambda r: f"{r['rn'].title()}{r['num']}({r['ch']})"

    # 1. Compare the mean ddG values and correlations between methods.
    print('\n' + '=' * 78 + '\n1. OVERVIEW PER INTERFACE (rigid Ala scan vs FoldX, kcal/mol)\n' + '=' * 78)
    print(f"{'interface':<9}{'n':>3}{'mean rigid':>12}{'mean FoldX':>12}{'Pearson':>9}{'Spearman':>10}"
          f"{'both>0':>8}{'top5 shared':>13}")

    # Combine all matched residues from the different interfaces.
    allr = []
    for i in ifaces:
        R = data[i]
        o = [r['ours'] for r in R]
        f = [r['fx'] for r in R]

        # Calculate Pearson and Spearman correlations between the two methods.
        pr, sp = corr(o, f)

        # Count residues with positive ddG values in both methods.
        both = sum(1 for x, y in zip(o, f) if x > 0 and y > 0)

        # Compare the five residues with the highest ddG values in each method.
        k = min(5, len(R))
        t_o = set(np.argsort(o)[::-1][:k])
        t_f = set(np.argsort(f)[::-1][:k])

        # Print the summary statistics for the current interface.
        print(f'{i:<9}{len(R):>3}{np.mean(o):>12.2f}{np.mean(f):>12.2f}{pr:>9.2f}{sp:>10.2f}'
              f'{both:>6}/{len(R):<2}{len(t_o & t_f):>10}/{k}')

        allr += R

    # Calculate the overall correlations using all matched residues.
    o = [r['ours'] for r in allr]
    f = [r['fx'] for r in allr]
    pr, sp = corr(o, f)
    print(f"{'ALL':<9}{len(allr):>3}{np.mean(o):>12.2f}{np.mean(f):>12.2f}{pr:>9.2f}{sp:>10.2f}")

    # 2. Rank residues according to their ddG values in each method.
    print('\n' + '=' * 78 + '\n2. PER-RESIDUE TABLE (sorted by rigid ddG; rank 1 = strongest)\n' + '=' * 78)
    for i in ifaces:
        # Sort residues by decreasing rigid ddG.
        R = sorted(data[i], key=lambda r: -r['ours'])

        # Calculate FoldX ranks using decreasing ddG values.
        rf = ranks([-r['fx'] for r in R]) + 1

        print(f'\nInterface {i}')
        print(f"{'residue':<12}{'rigid':>8}{'FoldX':>8}{'rank rigid':>12}{'rank FoldX':>12}")

        # Print each residue and its rank in both methods.
        for n, (r, k) in enumerate(zip(R, rf), 1):
            print(f'{L(r):<12}{r["ours"]:>8.2f}{r["fx"]:>8.2f}{n:>12}{k:>12.0f}')

            # Store the difference between the FoldX and rigid ranks.
            r['rd'] = k - n

    # 3. Identify residues with the largest differences in rank.
    print('\n' + '=' * 78 + '\n3. LARGEST DISAGREEMENTS (rank difference within the interface)\n' + '=' * 78)

    # Add the interface identifier to each residue.
    for i in ifaces:
        for r in data[i]:
            r['iface'] = i

    # Select the eight residues with the largest absolute rank differences.
    worst = sorted(allr, key=lambda r: -abs(r['rd']))[:8]
    for r in worst:
        print(f"  {r['iface']} {L(r):<12} rigid {r['ours']:6.2f}  FoldX {r['fx']:6.2f}  rank shift {r['rd']:+.0f}")

    # Identify residues with negative FoldX ddG values.
    # These are residues for which alanine substitution would improve the interface according to FoldX.
    neg = [r for r in allr if r['fx'] < 0]
    print(f'\nResidues with FoldX ddG < 0 (Ala would improve the interface): {len(neg)}')
    for r in neg:
        print(f"  {r['iface']} {L(r)}  FoldX {r['fx']:.2f}  rigid {r['ours']:.2f}")

    # 4. Compare the mean ddG values for different amino-acid classes.
    print('\n' + '=' * 78 + '\n4. BY AMINO-ACID CLASS (mean ddG)\n' + '=' * 78)
    print(f"{'class':<18}{'n':>3}{'rigid':>9}{'FoldX':>9}")

    # Calculate the mean ddG for each amino-acid class.
    for c in ('aromatic', 'aliphatic apolar', 'polar', 'basic', 'acidic'):
        S = [r for r in allr if CLASS.get(r['wt']) == c]
        if S:
            print(f"{c:<18}{len(S):>3}{np.mean([r['ours'] for r in S]):>9.2f}{np.mean([r['fx'] for r in S]):>9.2f}")

    # ---- figures
    # Set the font used in the figures.
    plt.rcParams['font.family'] = 'DejaVu Sans'

    # FIGURE 1: Compare rigid alanine scan and FoldX ddG values for each interface.
    fig, axs = plt.subplots(2, 2, figsize=(9, 7.5))

    # Create one subplot per interface.
    for ax, i in zip(axs.flat, ifaces + [None] * (4 - len(ifaces))):
        if i is None:
            ax.axis('off'); continue

        style(ax)
        R = data[i]

        # Extract ddG values from both methods.
        x = np.array([r['ours'] for r in R])
        y = np.array([r['fx'] for r in R])

        # Add horizontal and vertical reference lines at ddG = 0.
        ax.axhline(0, color='#b0b0b0', lw=0.8)
        ax.axvline(0, color='#b0b0b0', lw=0.8)

        # Plot each residue as a point.
        ax.scatter(x, y, s=48, color=BLUE, edgecolor='white', linewidth=1.5, zorder=3)

        # Label each point with its amino acid, residue number and chain.
        for r in R:
            ax.annotate(f"{r['wt']}{r['num']}{r['ch']}", (r['ours'], r['fx']), xytext=(4, 3),
                        textcoords='offset points', fontsize=7, color=INK2)

        # Calculate the correlation and include Spearman's coefficient in the title.
        pr, sp = corr(x, y)
        ax.set_title(f'{i}   Spearman {sp:.2f}, n = {len(R)}', fontsize=10, color=INK, loc='left')

        # Set the axis labels.
        ax.set_xlabel('Rigid Ala scan ddG (kcal/mol)', fontsize=8.5, color=INK2)
        ax.set_ylabel('FoldX ddG (kcal/mol)', fontsize=8.5, color=INK2)

    # Add the overall title and save the scatter plot.
    fig.suptitle('Ala scan of the top hot spots: FoldX vs rigid side-chain removal (label = residue + chain)',
                 fontsize=10.5, color=INK, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(a.out + '_scatter.png', dpi=200, facecolor='white')

    # FIGURE 2: Compare the ddG values for each residue using both methods.
    fig, axs = plt.subplots(len(ifaces), 2, figsize=(9, 2.7 * len(ifaces)))
    axs = np.atleast_2d(axs)

    # Create two bar plots per interface, one for each method.
    for row, i in zip(axs, ifaces):
        # Sort residues by increasing ddG so the strongest residues appear at the top.
        R = sorted(data[i], key=lambda r: r['ours'])        # strongest at top
        names = [L(r) for r in R]
        yy = np.arange(len(R))

        # Plot the rigid alanine scan and FoldX values side by side.
        for ax, key, col, title in ((row[0], 'ours', BLUE, 'rigid Ala scan'), (row[1], 'fx', ORANGE, 'FoldX')):
            style(ax)
            ax.barh(yy, [r[key] for r in R], height=0.6, color=col)
            ax.axvline(0, color='#b0b0b0', lw=0.8)

            # Show residue labels only on the first plot of each interface.
            ax.set_yticks(yy)
            ax.set_yticklabels(names if ax is row[0] else [], fontsize=8, color=INK2)

            # Set the plot title and x-axis label.
            ax.set_title(f'{i}  {title}', fontsize=9.5, color=INK, loc='left')
            ax.set_xlabel('ddG (kcal/mol)', fontsize=8.5, color=INK2)

    # Adjust the layout and save the bar plots.
    fig.tight_layout()
    fig.savefig(a.out + '_bars.png', dpi=200, facecolor='white')

    # Print the names of the generated figures.
    print(f'\nFigures written: {a.out}_scatter.png, {a.out}_bars.png')


if __name__ == '__main__':
    # Run the main function when the script is executed directly.
    main()

#!/usr/bin/env python3
"""
Ranking: evidence tier first, then the number of inter-chain atom contacts of
the residue (how much it really takes part in the interface). The other
columns (predictors, change in charge and volume, direct dG) are there to help
choose between variants of the same tier.

Evidence tiers
  1  pathogenic / likely pathogenic, curated (UniProt source or linked to PK
     deficiency / CNSHA2)
  2  pathogenic / likely pathogenic, large-scale sources only
  3  variant of uncertain significance
  4  benign / likely benign (controls)
  5  no clinical annotation

"""

import argparse
import csv
import json
import re
from collections import defaultdict

import numpy as np

THREE = {'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS', 'E': 'GLU', 'Q': 'GLN',
         'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'L': 'LEU', 'K': 'LYS', 'M': 'MET', 'F': 'PHE',
         'P': 'PRO', 'S': 'SER', 'T': 'THR', 'W': 'TRP', 'Y': 'TYR', 'V': 'VAL'}
ONE = {v: k for k, v in THREE.items()}
# residue volumes in A^3 (Zamyatnin)
VOLUME = {'G': 60.1, 'A': 88.6, 'S': 89.0, 'C': 108.5, 'D': 111.1, 'P': 112.7, 'N': 114.1,
          'T': 116.1, 'E': 138.4, 'V': 140.0, 'Q': 143.8, 'H': 153.2, 'M': 162.9, 'I': 166.7,
          'L': 166.7, 'K': 168.6, 'R': 173.4, 'F': 189.9, 'Y': 193.6, 'W': 227.8}
CHARGE = {'D': -1, 'E': -1, 'K': 1, 'R': 1}
CONTACT_DIST = 4.5


def read_interface_txt(path):
    """{pair: {chain: {resnum: resname}}} from the Step 1 text file."""
    interfaces = {}
    pair = None
    for line in open(path):
        match = re.match(r'Interface ([A-Z])-([A-Z]):', line)
        if match:
            pair = (match.group(1), match.group(2))
            interfaces[pair] = {}
            continue
        match = re.match(r'\s+Chain ([A-Z]): (.+)$', line)
        if match and pair:
            chain = match.group(1)
            residues = {}
            for token in match.group(2).split():
                name, number = re.match(r'([A-Z]{3})(\d+)', token).groups()
                residues[int(number)] = name
            interfaces[pair][chain] = residues
        elif line.startswith('Chain ') and 'interface residues list' in line:
            pair = None          # per-chain summary section: stop reading pairs
    return interfaces


def read_structure(path):
    """{(chain, resnum): array of heavy atom coordinates} from a PDB file."""
    atoms = defaultdict(list)
    for line in open(path):
        if line.startswith('ATOM') and line[76:78].strip() != 'H':
            atoms[(line[21], int(line[22:26]))].append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {key: np.array(value) for key, value in atoms.items()}


def contacts_between(coords, chain, resnum, partner, partner_atoms):
    """Atom pairs below CONTACT_DIST between one residue and a partner chain."""
    mine = coords.get((chain, resnum))
    if mine is None:
        return 0
    diff = mine[:, None, :] - partner_atoms[None, :, :]
    return int((np.sqrt((diff ** 2).sum(-1)) < CONTACT_DIST).sum())


def read_direct_dg(path):
    """Most favourable Step 2 direct dG of each residue number at an interface."""
    values = {}
    if not path:
        return values
    for row in csv.DictReader(open(path, newline='')):
        if row['interface_residue'] == '1':
            number = int(row['resnum'])
            values[number] = min(values.get(number, 1e9), float(row['dG']))
    return values


def clinical(feature):
    return '; '.join(sorted(set(i.get('type', '') for i in feature.get('clinicalSignificances', [])
                                if i.get('type'))))


def diseases(feature):
    return '; '.join(sorted(set(i.get('name', '') for i in feature.get('association', [])
                                if i.get('disease') and i.get('name'))))


def predictor(feature, name):
    for item in feature.get('predictions', []):
        if item.get('predAlgorithmNameType') == name:
            return f"{item.get('predictionValType', '')} ({item.get('score', '')})"
    return ''


def tier(feature, clin, disease):
    text = clin.lower()
    pathogenic = 'pathogenic' in text and 'uncertain' not in text and 'benign' not in text
    curated = feature.get('sourceType') in ('uniprot', 'mixed') or \
        any(word in disease.lower() for word in ('hemolytic', 'pyruvate kinase'))
    if pathogenic and curated:
        return 1
    if pathogenic:
        return 2
    if 'uncertain' in text:
        return 3
    if 'benign' in text:
        return 4
    return 5


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('variants_json')
    parser.add_argument('interface_txt')
    parser.add_argument('structure_pdb')
    parser.add_argument('output_csv')
    parser.add_argument('--results-csv', help='Step 2 results CSV (adds the direct dG column)')
    args = parser.parse_args()

    interfaces = read_interface_txt(args.interface_txt)
    coords = read_structure(args.structure_pdb)
    chain_atoms = defaultdict(list)
    for (chain, _), xyz in coords.items():
        chain_atoms[chain].append(xyz)
    chain_atoms = {chain: np.vstack(parts) for chain, parts in chain_atoms.items()}
    direct = read_direct_dg(args.results_csv)

    # residue number -> list of (pair, chain, resname)
    membership = defaultdict(list)
    for (chain1, chain2), chains in interfaces.items():
        for chain, residues in chains.items():
            for number, name in residues.items():
                membership[number].append(((chain1, chain2), chain, name))

    rows, mismatches = [], []
    total = missense = 0
    for feature in json.load(open(args.variants_json))['features']:
        total += 1
        wt, mut = feature.get('wildType', ''), feature.get('mutatedType', '')
        if feature.get('consequenceType') != 'missense' or len(wt) != 1 or len(mut) != 1 \
                or mut == '*' or wt not in THREE:
            continue
        missense += 1
        pos = int(feature['begin'])
        entries = membership.get(pos)
        if not entries:
            continue
        if any(name != THREE[wt] for _, _, name in entries):
            mismatches.append((pos, wt, sorted({n for _, _, n in entries})))
            continue

        best, pairs = 0, set()
        for pair, chain, _ in entries:
            partner = pair[1] if chain == pair[0] else pair[0]
            n = contacts_between(coords, chain, pos, partner, chain_atoms[partner])
            best = max(best, n)
            pairs.add('-'.join(pair))
        clin, dis = clinical(feature), diseases(feature)
        rows.append({
            'tier': tier(feature, clin, dis),
            'variant': f'{wt}{pos}{mut}',
            'position': pos,
            'interfaces': ','.join(sorted(pairs)),
            'inter_chain_contacts': best,
            'direct_dG_step2': f'{direct[pos]:.2f}' if pos in direct else '',
            'delta_charge': CHARGE.get(mut, 0) - CHARGE.get(wt, 0),
            'delta_volume': f'{VOLUME[mut] - VOLUME[wt]:.0f}',
            'SIFT': predictor(feature, 'SIFT'),
            'PolyPhen': predictor(feature, 'PolyPhen'),
            'source': feature.get('sourceType', ''),
            'clinical_significance': clin,
            'disease': dis,
        })

    rows.sort(key=lambda r: (r['tier'], -r['inter_chain_contacts'], r['position']))
    with open(args.output_csv, 'w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    counts = defaultdict(int)
    for row in rows:
        counts[row['tier']] += 1
    print(f'features in file: {total}; single-residue missense: {missense}; '
          f'at interface residues (Step 1): {len(rows)}')
    print('by tier: ' + ', '.join(f'tier {t}: {counts[t]}' for t in sorted(counts)))
    if mismatches:
        print(f'wild-type letter mismatches (skipped): {mismatches}')
    print(f'written {args.output_csv}')


if __name__ == '__main__':
    main()
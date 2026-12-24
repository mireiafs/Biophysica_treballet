#!/usr/bin/env python3
"""
Identify and classify the individual contacts across a protein-protein interface.

For every pair of residues in contact across an interface the script computes
their interaction energy (electrostatic + van der Waals) and classifies the
atomic contacts between them:

  salt bridge   charged group of one residue within 4.0 A of an oppositely
                charged group of the other (Arg/Lys/His vs Asp/Glu)
  ion pair      the same, between 4.0 and 6.0 A: still electrostatic, but too
                far to count as a salt bridge
  hydrogen bond polar hydrogen within 2.7 A of an N or O acceptor, with a
                donor-H...acceptor angle above 120 degrees
  hydrophobic   side chain carbon within 4.5 A of another side chain carbon

The PDBQT is read directly, so only numpy is required.

Usage:
    python3 contacts.py 2vgb_fixed.pdbqt params/vdwprm_AD contacts_7.5 --top 20
"""

import argparse
import csv
import math
from collections import defaultdict
from itertools import combinations

import numpy as np

COULOMB = 332.16
SALT_BRIDGE_DIST = 4.0
HBOND_DIST = 2.7
HBOND_ANGLE = 120.0
HYDROPHOBIC_DIST = 4.5
ION_PAIR_DIST = 6.0
PAIR_DIST = 6.0          # residues closer than this are reported as contacts

POSITIVE = {('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('LYS', 'NZ'),
            ('HIS', 'ND1'), ('HIS', 'NE2')}
NEGATIVE = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2')}
BACKBONE = {'N', 'CA', 'C', 'O', 'OXT'}


def mehler_solmajer(r):
    return 86.9525 / (1.0 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525


def read_parameters(path):
    params = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.split()
            if fields:
                params[fields[0]] = (float(fields[1]), float(fields[2]))
    return params


def read_pdbqt(path, params):
    """Atoms grouped by chain, with everything the analysis needs."""
    chains = defaultdict(list)
    for line in open(path):
        if not line.startswith(('ATOM', 'HETATM')):
            continue
        atom_type = line[77:].strip()
        if atom_type not in params:
            raise SystemExit(f'#ERROR: atom type {atom_type} not in the parameter file')
        eps, sigma = params[atom_type]
        chains[line[21]].append({
            'name': line[12:16].strip(),
            'resname': line[17:20].strip(),
            'resnum': int(line[22:26]),
            'xyz': np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            'charge': float(line[69:76]),
            'eps': eps, 'sigma': sigma, 'type': atom_type,
        })
    return chains


def annotate(atoms):
    """Mark hydrogens, their donor heavy atom, acceptors, charges and carbons."""
    by_residue = defaultdict(list)
    for index, atom in enumerate(atoms):
        by_residue[(atom['resnum'], atom['resname'])].append(index)

    for atom in atoms:
        atom['is_h'] = atom['type'].startswith('H')
        element = atom['name'][0] if not atom['is_h'] else 'H'
        atom['acceptor'] = element in ('N', 'O') and not atom['is_h']
        atom['sidechain_c'] = element == 'C' and atom['name'] not in BACKBONE
        key = (atom['resname'], atom['name'])
        atom['formal'] = 1 if key in POSITIVE else (-1 if key in NEGATIVE else 0)
        atom['donor'] = None

    # a polar hydrogen is the one closest to an N or O of its own residue
    for indices in by_residue.values():
        heavy = [i for i in indices if not atoms[i]['is_h']]
        for i in indices:
            if not atoms[i]['is_h']:
                continue
            best, best_d = None, 1.4
            for j in heavy:
                d = float(np.linalg.norm(atoms[i]['xyz'] - atoms[j]['xyz']))
                if d < best_d:
                    best, best_d = j, d
            if best is not None and atoms[best]['name'][0] in ('N', 'O'):
                atoms[i]['donor'] = best
    return atoms


def angle(a, b, c):
    """Angle a-b-c in degrees."""
    v1, v2 = a - b, c - b
    cosine = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def analyse(atoms1, atoms2, clash_cutoff):
    """Per residue-pair energies and contact types between two chains."""
    xyz1 = np.array([a['xyz'] for a in atoms1])
    xyz2 = np.array([a['xyz'] for a in atoms2])
    q1 = np.array([a['charge'] for a in atoms1])
    q2 = np.array([a['charge'] for a in atoms2])
    e1 = np.array([a['eps'] for a in atoms1])
    e2 = np.array([a['eps'] for a in atoms2])
    s1 = np.array([a['sigma'] for a in atoms1])
    s2 = np.array([a['sigma'] for a in atoms2])
    h1 = np.array([a['is_h'] for a in atoms1])
    h2 = np.array([a['is_h'] for a in atoms2])

    pairs = defaultdict(lambda: {'elec': 0.0, 'vdw': 0.0, 'min_dist': None,
                                 'salt': 0, 'ionpair': 0, 'hbond': 0, 'phobic': 0})

    for start in range(0, len(atoms1), 300):
        stop = min(start + 300, len(atoms1))
        d = np.sqrt(((xyz1[start:stop, None, :] - xyz2[None, :, :]) ** 2).sum(-1))
        np.maximum(d, 1e-6, out=d)

        both_h = np.outer(h1[start:stop], h2)
        keep = ~(both_h & (d < clash_cutoff)) if clash_cutoff else np.ones_like(d, bool)
        d_eff = np.where(keep, d, np.inf)

        elec = COULOMB * np.outer(q1[start:stop], q2) / (mehler_solmajer(d_eff) * d_eff)
        eps_ij = np.sqrt(np.outer(e1[start:stop], e2))
        sigma_ij = 0.5 * (s1[start:stop][:, None] + s2[None, :])
        ratio6 = (sigma_ij / d_eff) ** 6
        vdw = 4.0 * eps_ij * (ratio6 * ratio6 - ratio6)
        elec = np.nan_to_num(elec, nan=0.0, posinf=0.0, neginf=0.0)
        vdw = np.nan_to_num(vdw, nan=0.0, posinf=0.0, neginf=0.0)

        close_i, close_j = np.nonzero(d < PAIR_DIST)
        for ci, cj in zip(close_i, close_j):
            i, j = start + int(ci), int(cj)
            a, b = atoms1[i], atoms2[j]
            key = ((a['resnum'], a['resname']), (b['resnum'], b['resname']))
            entry = pairs[key]
            distance = float(d[ci, cj])
            if entry['min_dist'] is None or distance < entry['min_dist']:
                entry['min_dist'] = distance

            # salt bridge
            if a['formal'] and b['formal'] and a['formal'] == -b['formal']:
                if distance <= SALT_BRIDGE_DIST:
                    entry['salt'] += 1
                elif distance <= ION_PAIR_DIST:
                    entry['ionpair'] += 1
            # hydrogen bond, in both directions
            for donor_atom, acceptor_atom in ((a, b), (b, a)):
                if (donor_atom['is_h'] and donor_atom['donor'] is not None
                        and acceptor_atom['acceptor'] and distance <= HBOND_DIST):
                    donor_list = atoms1 if donor_atom is a else atoms2
                    heavy = donor_list[donor_atom['donor']]['xyz']
                    if angle(heavy, donor_atom['xyz'], acceptor_atom['xyz']) >= HBOND_ANGLE:
                        entry['hbond'] += 1
            # hydrophobic
            if a['sidechain_c'] and b['sidechain_c'] and distance <= HYDROPHOBIC_DIST:
                entry['phobic'] += 1

        # energies for every residue pair in this block
        res1 = [(a['resnum'], a['resname']) for a in atoms1[start:stop]]
        res2 = [(b['resnum'], b['resname']) for b in atoms2]
        for ci in range(stop - start):
            row_e, row_v = elec[ci], vdw[ci]
            nonzero = np.nonzero((np.abs(row_e) > 1e-9) | (np.abs(row_v) > 1e-9))[0]
            for cj in nonzero:
                key = (res1[ci], res2[cj])
                if key in pairs:
                    pairs[key]['elec'] += float(row_e[cj])
                    pairs[key]['vdw'] += float(row_v[cj])
    return pairs


def classify(entry):
    kinds = []
    if entry['salt']:
        kinds.append('salt bridge')
    elif entry['ionpair']:
        kinds.append('ion pair')
    if entry['hbond']:
        kinds.append('H-bond')
    if entry['phobic'] >= 3:
        kinds.append('hydrophobic')
    return ' + '.join(kinds) if kinds else 'polar/vdW'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdbqt_file')
    parser.add_argument('vdwprm_file')
    parser.add_argument('output_prefix')
    parser.add_argument('--top', type=int, default=20,
                        help='Contacts listed per interface (default 20)')
    parser.add_argument('--clash-cutoff', type=float, default=2.0,
                        help='Leave out H...H pairs closer than this (default 2.0 A)')
    args = parser.parse_args()

    params = read_parameters(args.vdwprm_file)
    chains = {cid: annotate(atoms) for cid, atoms in read_pdbqt(args.pdbqt_file, params).items()}
    print('Chains:', ', '.join(sorted(chains)))

    report = open(args.output_prefix + '.txt', 'w')
    report.write('Contacts across the interfaces, by type\n')
    report.write('=======================================\n\n')
    report.write(f'Structure  : {args.pdbqt_file}\n')
    report.write(f'Parameters : {args.vdwprm_file}\n')
    report.write(f'Residue pairs within {PAIR_DIST} A; energies in kcal/mol\n')
    report.write(f'salt bridge <= {SALT_BRIDGE_DIST} A, ion pair <= {ION_PAIR_DIST} A, '
                 f'H-bond <= {HBOND_DIST} A and >= {HBOND_ANGLE} deg, '
                 f'hydrophobic <= {HYDROPHOBIC_DIST} A\n')

    csv_rows = []
    for chain1, chain2 in combinations(sorted(chains), 2):
        pairs = analyse(chains[chain1], chains[chain2], args.clash_cutoff)
        if not pairs:
            continue
        ranked = sorted(pairs.items(), key=lambda kv: kv[1]['elec'] + kv[1]['vdw'])
        total = sum(v['elec'] + v['vdw'] for v in pairs.values())
        if abs(total) < 5.0:
            continue
        print(f'{chain1}-{chain2}: {len(pairs)} residue pairs in contact')

        report.write(f'\n\nInterface {chain1}-{chain2}\n')
        report.write('=' * 74 + '\n')
        counts = defaultdict(int)
        for _, entry in ranked:
            counts[classify(entry)] += 1
        report.write('Contacts by type: '
                     + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())) + '\n\n')
        report.write(f'{"residue 1":>14s} {"residue 2":>14s} {"d":>5s} '
                     f'{"elec":>8s} {"vdw":>8s} {"total":>8s}  type\n')
        report.write('-' * 74 + '\n')
        for (r1, r2), entry in ranked[:args.top]:
            name1 = f'{chain1}:{r1[1]}{r1[0]}'
            name2 = f'{chain2}:{r2[1]}{r2[0]}'
            energy = entry['elec'] + entry['vdw']
            report.write(f'{name1:>14s} {name2:>14s} {entry["min_dist"]:5.2f} '
                         f'{entry["elec"]:8.2f} {entry["vdw"]:8.2f} {energy:8.2f}  '
                         f'{classify(entry)}\n')
        for (r1, r2), entry in ranked:
            csv_rows.append([f'{chain1}-{chain2}', f'{chain1}:{r1[1]}{r1[0]}',
                             f'{chain2}:{r2[1]}{r2[0]}', f'{entry["min_dist"]:.2f}',
                             f'{entry["elec"]:.4f}', f'{entry["vdw"]:.4f}',
                             f'{entry["elec"] + entry["vdw"]:.4f}',
                             entry['salt'], entry['ionpair'], entry['hbond'],
                             entry['phobic'],
                             classify(entry)])
    report.close()

    with open(args.output_prefix + '.csv', 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['interface', 'residue1', 'residue2', 'min_dist',
                         'elec', 'vdw', 'total', 'n_salt', 'n_ionpair',
                         'n_hbond', 'n_hydrophobic', 'type'])
        writer.writerows(csv_rows)
    print(f'Written {args.output_prefix}.txt and .csv')


if __name__ == '__main__':
    main()

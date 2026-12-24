#!/usr/bin/env python3
"""Interaction energy between protein chains across their interfaces.

    dG(A-B) = dG_elec(A-B) + dG_vdw(A-B)
              + dG_solv(AB) - dG_solv(A) - dG_solv(B)

Approximations (as set out in the project statement):
  - the 3D structure does not change between bound and unbound states, so
    intra-chain bonded and non-bonded terms cancel and are not computed
  - heteroatoms unrelated to the interface are neglected
  - solvation comes from a surface term over all atom types, not only apolar ones

For every pair of chains in contact the calculation is done twice: over all
atoms of both chains, and restricted to the interface residues from the distance
criterion, so the fraction of the energy captured by the interface can be
checked and the cutoff adjusted.

With --ala-scan the script also reports, for every interface residue, the change
in dG(A-B) on truncating it to alanine. Since the energy terms are pairwise
additive and the structure is kept rigid, this is obtained exactly by removing
the contributions of the atoms that alanine does not have.

Usage:
    python3 interaction_energy.py structure.pdbqt 4.5 results \\
        --vdw data/vdwprm_ADT --naccess NACCESS/naccess --ala-scan
"""

import argparse
import copy
import csv
import json
import os
import sys

import numpy as np

from Bio.PDB.NACCESS import NACCESS_atomic
from Bio.PDB.PDBParser import PDBParser

from forcefield import VdwParamset
from energies import interaction_terms, solvation_energy
from interface_chains_residue_list import get_interface, residue_label

ALA_ATOMS = {'N', 'CA', 'C', 'O', 'OXT', 'CB'}


# ---------------------------------------------------------------- structure

def load_structure(pdbqt_path, vdwprm_path):
    """Parse a PDBQT and attach charge, atom type and vdW parameters.

    Charges and types are taken from the PDBQT columns and matched to the
    Biopython atoms by (chain, residue id, atom name).
    """
    ff_params = VdwParamset(vdwprm_path)
    structure = PDBParser(QUIET=True).get_structure('STR', pdbqt_path)

    pdbqt_data = {}
    with open(pdbqt_path) as handle:
        for line in handle:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            key = (line[21], int(line[22:26]), line[26], line[12:16].strip())
            pdbqt_data[key] = (float(line[69:76]), line[77:].strip())

    total_charge = 0.0
    missing = 0
    for atom in structure[0].get_atoms():
        residue = atom.get_parent()
        key = (residue.get_parent().id, residue.id[1], residue.id[2], atom.get_id())
        if key not in pdbqt_data:
            missing += 1
            continue
        charge, atom_type = pdbqt_data[key]
        if atom_type not in ff_params.at_types:
            sys.exit(f'#ERROR: atom type {atom_type} not found in {vdwprm_path}')
        atom.xtra['charge'] = charge
        atom.xtra['atom_type'] = atom_type
        atom.xtra['vdw'] = ff_params.at_types[atom_type]
        total_charge += charge

    if missing:
        sys.exit(f'#ERROR: {missing} atoms had no charge/type in the PDBQT')
    print(f'Loaded {pdbqt_path}: total charge {total_charge:8.3f}')
    return structure


# ------------------------------------------------------------------- NACCESS

def accessible_surface(model, chain_ids, naccess_binary, include_hydrogens=False):
    """Atomic ASA of a sub-structure built from the given chains.

    Returns a dict keyed by (chain, resnum, icode, atom name). The model is
    copied before the chains are removed, so the input is left untouched.
    Hydrogens are left out of the NACCESS run by default: they are absent from
    the standard NACCESS radii, and their surface coefficient is zero in the
    ADT parameter set.
    """
    work = copy.deepcopy(model)
    for chain in list(work):
        if chain.id not in chain_ids:
            work.detach_child(chain.id)
    for residue in list(work.get_residues()):
        if residue.id[0] != ' ':
            residue.get_parent().detach_child(residue.id)
            continue
        if not include_hydrogens:
            for atom in [at for at in residue if at.element == 'H']:
                residue.detach_child(atom.get_id())

    NACCESS_atomic(work, naccess_binary=naccess_binary)

    surfaces = {}
    for atom in work.get_atoms():
        residue = atom.get_parent()
        key = (residue.get_parent().id, residue.id[1], residue.id[2], atom.get_id())
        surfaces[key] = float(atom.xtra.get('EXP_NACCESS', 0.0))
    return surfaces


def atom_label(atom):
    """Readable atom id, e.g. 'A:GLU347.HG2'."""
    residue = atom.get_parent()
    return (f"{residue.get_parent().id}:{residue.resname}{residue.id[1]}"
            f".{atom.get_id()}")


def atom_key(atom):
    residue = atom.get_parent()
    return (residue.get_parent().id, residue.id[1], residue.id[2], atom.get_id())


# -------------------------------------------------------------------- arrays

def atom_arrays(chain, skip_hetero=True):
    """Atom list and the numpy arrays the energy functions need."""
    atoms = []
    for residue in chain:
        if skip_hetero and residue.id[0] != ' ':
            continue
        atoms.extend(residue)
    data = {
        'coords': np.array([at.coord for at in atoms], dtype=float),
        'charge': np.array([at.xtra['charge'] for at in atoms], dtype=float),
        'eps': np.array([at.xtra['vdw'].eps for at in atoms], dtype=float),
        'sigma': np.array([at.xtra['vdw'].sig for at in atoms], dtype=float),
        'is_h': np.array([at.xtra['atom_type'].startswith('H') for at in atoms]),
    }
    return atoms, data


# ------------------------------------------------------------------ analysis

def analyse_pair(model, chain1, chain2, interface_data, naccess_binary,
                 free_surfaces, include_hydrogens, clash_cutoff=0.0):
    """Full interaction energy analysis for one chain pair."""
    atoms1, set1 = atom_arrays(model[chain1])
    atoms2, set2 = atom_arrays(model[chain2])

    (elec_total, vdw_total, elec1, vdw1, elec2, vdw2,
     clash_pairs) = interaction_terms(set1, set2, clash_cutoff=clash_cutoff)

    results_clashes = [
        {'atom1': atom_label(atoms1[i]), 'atom2': atom_label(atoms2[j]),
         'distance': d,
         'excluded': bool(clash_cutoff and d < clash_cutoff
                          and set1['is_h'][i] and set2['is_h'][j])}
        for i, j, d in clash_pairs[:25]
    ]

    # solvation: bound state is the isolated dimer of these two chains
    bound = accessible_surface(model, {chain1, chain2}, naccess_binary, include_hydrogens)

    results = {'chains': (chain1, chain2), 'per_atom': {}, 'residues': {},
               'clashes': results_clashes}
    solv_total = 0.0
    for atoms, elec, vdw, chain_id in ((atoms1, elec1, vdw1, chain1),
                                       (atoms2, elec2, vdw2, chain2)):
        free = free_surfaces[chain_id]
        for index, atom in enumerate(atoms):
            key = atom_key(atom)
            asa_bound = bound.get(key, 0.0)
            asa_free = free.get(key, 0.0)
            d_solv = solvation_energy(atom.xtra['vdw'].fsrf, asa_bound - asa_free)
            solv_total += float(d_solv)
            results['per_atom'][key] = {
                'chain': chain_id,
                'elec': float(elec[index]),
                'vdw': float(vdw[index]),
                'solv': float(d_solv),
                'asa_bound': asa_bound,
                'asa_free': asa_free,
            }

    results['total'] = {
        'elec': float(elec_total),
        'vdw': float(vdw_total),
        'solv': float(solv_total),
        'dG': float(elec_total + vdw_total + solv_total),
    }

    # per-residue decomposition
    for atoms, chain_id in ((atoms1, chain1), (atoms2, chain2)):
        for atom in atoms:
            residue = atom.get_parent()
            label = residue_label(residue)
            entry = results['residues'].setdefault(
                label, {'chain': chain_id, 'resnum': residue.id[1],
                        'resname': residue.resname, 'elec': 0.0, 'vdw': 0.0,
                        'solv': 0.0, 'interface': False})
            values = results['per_atom'][atom_key(atom)]
            entry['elec'] += values['elec']
            entry['vdw'] += values['vdw']
            entry['solv'] += values['solv']
    for entry in results['residues'].values():
        entry['dG'] = entry['elec'] + entry['vdw'] + entry['solv']

    # mark the interface residues from the distance criterion
    interface_labels = set()
    for chain_id, residues in interface_data['residues'].items():
        for residue in residues:
            interface_labels.add(residue_label(residue))
    for label in interface_labels:
        if label in results['residues']:
            results['residues'][label]['interface'] = True

    # interface-only totals: pair terms counted once (one side only),
    # solvation summed over both sides
    elec_if = sum(results['residues'][label]['elec'] for label in interface_labels
                  if results['residues'][label]['chain'] == chain1)
    vdw_if = sum(results['residues'][label]['vdw'] for label in interface_labels
                 if results['residues'][label]['chain'] == chain1)
    solv_if = sum(results['residues'][label]['solv'] for label in interface_labels)
    results['interface_only'] = {
        'n_residues': len(interface_labels),
        'elec': float(elec_if),
        'vdw': float(vdw_if),
        'solv': float(solv_if),
        'dG': float(elec_if + vdw_if + solv_if),
    }
    return results


def ala_scan(model, results):
    """Change in dG(A-B) on truncating each interface residue to alanine.

    Alanine's side chain is contained in every other residue except glycine, so
    no rebuilding is needed: the effect is minus the contribution of the atoms
    alanine does not have. Keeps the structure rigid and reuses the ASA of the
    remaining atoms, so it reports no relaxation and no change in burial of the
    neighbouring atoms.
    """
    scan = {}
    for chain_id in results['chains']:
        for residue in model[chain_id]:
            if residue.id[0] != ' ':
                continue
            label = residue_label(residue)
            entry = results['residues'].get(label)
            if entry is None or not entry['interface']:
                continue
            if residue.resname in ('ALA', 'GLY'):
                scan[label] = {'chain': chain_id, 'resname': residue.resname,
                               'resnum': residue.id[1], 'ddG': 0.0,
                               'note': 'no replacement needed'}
                continue
            removed = 0.0
            for atom in residue:
                if atom.get_id() in ALA_ATOMS:
                    continue
                if atom.element == 'H':
                    # side-chain hydrogens go with their heavy atom; alanine's
                    # own HB hydrogens are kept with CB
                    parent_heavy = atom.get_id()[1:2]
                    if parent_heavy == 'B':
                        continue
                values = results['per_atom'][atom_key(atom)]
                removed += values['elec'] + values['vdw'] + values['solv']
            scan[label] = {'chain': chain_id, 'resname': residue.resname,
                           'resnum': residue.id[1], 'ddG': float(-removed),
                           'note': ''}
    return scan


# -------------------------------------------------------------------- output

def write_report(path, all_results, scans, args):
    with open(path, 'w') as out:
        out.write('Interaction energy across protein-protein interfaces\n')
        out.write('====================================================\n\n')
        out.write(f'Structure       : {args.pdbqt_file}\n')
        out.write(f'Parameters      : {args.vdwprm_file}\n')
        out.write(f'Interface cutoff: {args.cutoff:.2f} A\n')
        out.write(f'ASA hydrogens   : {"included" if args.include_hydrogens else "excluded"}\n')
        out.write('Clash cutoff    : '
                  + (f'{args.clash_cutoff:.2f} A\n' if args.clash_cutoff else 'none\n'))
        out.write('Energies in kcal/mol, surfaces in A^2\n')

        for results in all_results:
            chain1, chain2 = results['chains']
            total = results['total']
            partial = results['interface_only']
            out.write(f'\n\nInterface {chain1}-{chain2}\n')
            out.write('=' * 40 + '\n\n')
            out.write(f'{"term":>12s} {"all atoms":>12s} {"interface":>12s} {"recovered":>11s}\n')
            out.write('-' * 50 + '\n')
            for term in ('elec', 'vdw', 'solv', 'dG'):
                fraction = (100.0 * partial[term] / total[term]) if total[term] else float('nan')
                out.write(f'{term:>12s} {total[term]:12.3f} {partial[term]:12.3f} {fraction:10.1f}%\n')
            out.write(f'\nInterface residues ({args.cutoff:.1f} A): {partial["n_residues"]}\n')

            residues = sorted(
                (entry for entry in results['residues'].values() if entry['interface']),
                key=lambda e: e['dG'])
            out.write('\nPer-residue contributions, most favourable first\n')
            out.write('-' * 64 + '\n')
            out.write(f'{"residue":>12s} {"elec":>10s} {"vdw":>10s} {"solv":>10s} {"total":>10s}\n')
            for entry in residues:
                name = f'{entry["chain"]}:{entry["resname"]}{entry["resnum"]}'
                out.write(f'{name:>12s} {entry["elec"]:10.3f} {entry["vdw"]:10.3f} '
                          f'{entry["solv"]:10.3f} {entry["dG"]:10.3f}\n')
            out.write('\nNote: pair terms are reported for each side of the interface, so\n')
            out.write('summing both chains doubles the electrostatic and vdW totals.\n')

            if results['clashes']:
                out.write('\n Short contacts below 1.7 A\n')
                out.write('-' * 56 + '\n')
                out.write(f'{"atom 1":>22s} {"atom 2":>22s} {"d":>6s}\n')
                for clash in results['clashes']:
                    flag = '  excluded' if clash['excluded'] else ''
                    out.write(f'{clash["atom1"]:>22s} {clash["atom2"]:>22s} '
                              f'{clash["distance"]:6.2f}{flag}\n')
                out.write('Overlapping atoms make the r**-12 term explode: a pair at\n')
                out.write('1.3 A can contribute hundreds of kcal/mol. --clash-cutoff\n')
                out.write('leaves out H...H pairs below the given distance; 2.0 A is a\n')
                out.write('safe value, since hydrogen bonds are H...O/N contacts.\n')
                out.write('Pairs listed without "excluded" are still in the energy.\n')

            scan = scans.get((chain1, chain2))
            if scan:
                out.write('\nAlanine scanning, most destabilising first\n')
                out.write('-' * 40 + '\n')
                out.write(f'{"residue":>12s} {"ddG":>10s}\n')
                for label, entry in sorted(scan.items(), key=lambda kv: -kv[1]['ddG']):
                    name = f'{entry["chain"]}:{entry["resname"]}{entry["resnum"]}'
                    out.write(f'{name:>12s} {entry["ddG"]:10.3f}  {entry["note"]}\n')


def write_csv(path, all_results, scans):
    with open(path, 'w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['interface', 'chain', 'resnum', 'resname', 'interface_residue',
                         'elec', 'vdw', 'solv', 'dG', 'ddG_ala'])
        for results in all_results:
            pair = '{}-{}'.format(*results['chains'])
            scan = scans.get(results['chains'], {})
            for label, entry in sorted(results['residues'].items(),
                                       key=lambda kv: (kv[1]['chain'], kv[1]['resnum'])):
                writer.writerow([
                    pair, entry['chain'], entry['resnum'], entry['resname'],
                    int(entry['interface']),
                    f'{entry["elec"]:.4f}', f'{entry["vdw"]:.4f}',
                    f'{entry["solv"]:.4f}', f'{entry["dG"]:.4f}',
                    f'{scan[label]["ddG"]:.4f}' if label in scan else '',
                ])


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('pdbqt_file', help='Input PDBQT with charges and atom types')
    parser.add_argument('cutoff', type=float, help='Interface cutoff distance in Angstrom')
    parser.add_argument('output_prefix', help='Prefix for the output files')
    here = os.path.dirname(os.path.abspath(__file__))
    parser.add_argument('--vdw', dest='vdwprm_file', default=os.path.join(here, 'data/vdwprm_ADT'),
                        help='vdW and surface parameter file')
    parser.add_argument('--naccess', dest='naccess_bin', default=os.path.join(here, 'NACCESS/naccess'),
                        help='Path to the NACCESS binary')
    parser.add_argument('--include-hydrogens', action='store_true',
                        help='Include hydrogens in the NACCESS surface calculation')
    parser.add_argument('--clash-cutoff', type=float, default=0.0,
                        help='Leave out H...H pairs closer than this distance in A '
                             '(2.0 removes overlapping hydrogens; hydrogen bonds are '
                             'H...O/N contacts and are never affected)')
    parser.add_argument('--ala-scan', action='store_true',
                        help='Also run the alanine scanning of the interface residues')
    args = parser.parse_args()

    # Biopython's run_naccess executes in a temporary directory, so a relative
    # path to the binary would not resolve there.
    args.naccess_bin = os.path.abspath(args.naccess_bin)
    if not os.path.isfile(args.naccess_bin):
        sys.exit(f'#ERROR: naccess not found at {args.naccess_bin}')

    structure = load_structure(args.pdbqt_file, args.vdwprm_file)
    model = structure[0]

    interface = get_interface(model, args.cutoff)
    if not interface:
        sys.exit(f'#ERROR: no chain contacts below {args.cutoff} A. Check that the '
                 'structure contains the biological assembly.')
    print(f'Interfaces in contact: ' +
          ', '.join(f'{c1}-{c2}' for c1, c2 in sorted(interface)))

    # unbound reference state: each chain isolated in solution
    free_surfaces = {}
    for chain in model:
        print(f'NACCESS on free chain {chain.id}')
        free_surfaces[chain.id] = accessible_surface(
            model, {chain.id}, args.naccess_bin, args.include_hydrogens)

    all_results = []
    scans = {}
    for (chain1, chain2), interface_data in sorted(interface.items()):
        print(f'Analysing interface {chain1}-{chain2}')
        results = analyse_pair(model, chain1, chain2, interface_data,
                               args.naccess_bin, free_surfaces, args.include_hydrogens,
                               clash_cutoff=args.clash_cutoff)
        if results['clashes']:
            worst = results['clashes'][0]
            state = 'excluded' if worst['excluded'] else 'INCLUDED, see --clash-cutoff'
            print(f"   {len(results['clashes'])} contact(s) below 1.7 A, "
                  f"closest {worst['distance']:.2f} A ({state})")
        all_results.append(results)
        total = results['total']
        print(f"   dG = {total['dG']:10.3f}  (elec {total['elec']:.3f}, "
              f"vdw {total['vdw']:.3f}, solv {total['solv']:.3f})")
        if args.ala_scan:
            scans[(chain1, chain2)] = ala_scan(model, results)

    write_report(args.output_prefix + '.txt', all_results, scans, args)
    write_csv(args.output_prefix + '.csv', all_results, scans)
    payload = [{'chains': list(r['chains']), 'total': r['total'],
                'interface_only': r['interface_only'],
                'residues': r['residues']} for r in all_results]
    with open(args.output_prefix + '.json', 'w') as out:
        json.dump({'cutoff': args.cutoff, 'interfaces': payload,
                   'ala_scan': {f'{k[0]}-{k[1]}': v for k, v in scans.items()}},
                  out, indent=2)
    print(f'Written {args.output_prefix}.txt, .csv and .json')


if __name__ == '__main__':
    main()

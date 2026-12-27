'''
The program defines the interface residues from each chain, both in pairs of contact and chain individually grouped

Usage:
    python3 interface_chains_residue_list.py pdb_file cutoff_dist output_file
'''

from Bio.PDB import NeighborSearch
from Bio.PDB import PDBParser
import argparse
from itertools import combinations


def get_interface(model, cutoff):
    # Extract atoms from each chain
    atoms = {chain.id: list(chain.get_atoms()) for chain in model}

    # Iterate through all possible chain combinations and search for nearby
    # atoms of one chain from the other chain below the cutoff
    # Count the number of contacts also for informative reasons and save minimum contact distance also
    interface = {}
    for chain1, chain2 in combinations(sorted(atoms.keys()), 2):
        ns = NeighborSearch(atoms[chain2])
        residues1 = set()
        residues2 = set()
        contacts = 0
        min_dist = None
        for atom in atoms[chain1]:
            nearby_atoms = ns.search(atom.coord, cutoff, level="A")
            if nearby_atoms:
                residues1.add(atom.get_parent())
                for atom2 in nearby_atoms:
                    residues2.add(atom2.get_parent())
                    distance = atom - atom2
                    contacts += 1
                    if min_dist is None or distance < min_dist:
                        min_dist = float(distance)
        if contacts:
            interface[(chain1, chain2)] = {
                'residues': {
                    chain1: sorted(residues1, key=lambda r: r.id[1]),
                    chain2: sorted(residues2, key=lambda r: r.id[1]),
                },
                'contacts': contacts,
                'min_dist': min_dist,
            }
    return interface


def chain_union(interface):
    union = {}
    # Go through all pair of residues and combine all equal chain residues into one 
    for pair_data in interface.values():
        # For each chains combination, create an empty set for the chain if not yet 
        # in union dictionary and update it with the corresponding residues
        for chain_id, residues in pair_data['residues'].items():
            union.setdefault(chain_id, set()).update(residues)
    return {k: sorted(v, key=lambda r: r.id[1]) for k, v in union.items()}


def main():
    parser = argparse.ArgumentParser(
        prog='residue_interface_list',
        description='The program define the list of interface residues below a cutoff distance on each chain')
    parser.add_argument('pdb_file', help='pdb input file to read structure')
    parser.add_argument('cutoff', help='Threshold distance', type=float)
    parser.add_argument('output_file', help='Name of output file')

    args = parser.parse_args()

    # Distance in A visually selected from PyMOL
    cutoff = args.cutoff

    # Extract chain structures
    structure_parser = PDBParser(PERMISSIVE=1)
    st = structure_parser.get_structure('STR', args.pdb_file)
    model = st[0]
    chains = {chain.id: chain for chain in model}
    n_chains = len(chains)

    # Get interface residues for each chains combination and each chain
    interface = get_interface(model, cutoff)
    interface_residues = chain_union(interface)

    with open(args.output_file, 'w') as out:
        out.write(f'Resulting interface list for residues with atoms distanced below {cutoff} A:\n')
        out.write(f'Total chains found: {n_chains}\n')

        # Write interfaces residues found, pair by pair
        for (chain1, chain2), data in sorted(interface.items()):
            n1 = len(data['residues'][chain1])
            n2 = len(data['residues'][chain2])
            out.write(f'\nInterface {chain1}-{chain2}: {data["contacts"]} atom pairs below cutoff, ')
            out.write(f'shortest distance {data["min_dist"]:.2f} A\n')
            out.write(f'  {n1} residues in chain {chain1}, {n2} residues in chain {chain2}\n')
            for chain_id in (chain1, chain2):
                residue_list = ' '.join(
                    f'{r.resname}{r.id[1]}' for r in data['residues'][chain_id])
                out.write(f'  Chain {chain_id}: {residue_list}\n')

        # Write interface residues of each chain, all together
        for chain in chains:
            out.write(f'\nChain {chain} interface residues list:\n')
            out.write('--------------------------------\n')
            for residue in interface_residues.get(chain, []):
                out.write(f'{residue.resname}\t{residue.id[1]}\n')

    print(f'Results written and saved in {args.output_file} generated output')


if __name__ == '__main__':
    main()

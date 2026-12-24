from Bio.PDB import NeighborSearch
from Bio.PDB import PDBParser
import argparse
from itertools import combinations

parser = argparse.ArgumentParser(prog = 'residue_interface_list', 
                                 description = 'The program define the list of interface residues below a cutoff distance on each chain')
parser.add_argument('pdb_file', help = 'pdb input file to read structure')
parser.add_argument('cutoff', help = 'Threshold distance', type = float)
parser.add_argument('output_file', help = 'Name of output file')

args = parser.parse_args()

# Distance in Å visually selected from PyMOL
cutoff = args.cutoff

# Extract chain structures
parser = PDBParser(PERMISSIVE=1)
st = parser.get_structure('STR', args.pdb_file)
model = st[0]
chains = {chain.id: chain for chain in model}
n_chains = len(chains)

# Extract atoms from each chain
atoms = {chain.id: list(chain.get_atoms()) for chain in model}

# Iterate through all possible chain combinations and search for nearby atoms of one chain from the other chain below the cutoff
interface_residues = {}
for chain1, chain2 in combinations(list(chains.keys()), 2):
    ns = NeighborSearch(atoms[chain2])
    if chain1 not in interface_residues:
        interface_residues[chain1] = set()
    if chain2 not in interface_residues:
        interface_residues[chain2] = set()
    for atom in atoms[chain1]:
        nearby_atoms = ns.search(atom.coord, cutoff, level="A")
        if nearby_atoms:
            interface_residues[chain1].add(atom.get_parent())
            for atom2 in nearby_atoms:
                interface_residues[chain2].add(atom2.get_parent())
        
with open(args.output_file, 'w') as out:
    out.write(f'Resulting interface list for residues with atoms distanced below {cutoff} Å:\n')
    out.write(f'Total chains found: {n_chains}\n')
    for chain in chains:
        out.write(f'\nChain {chain} interface residues list:\n')
        out.write('--------------------------------\n')
        for residue in interface_residues[chain]:
            out.write(f'{residue.resname}\t{residue.id[1]}\n')

print(f'Results written and saved in {args.output_file} generated output')

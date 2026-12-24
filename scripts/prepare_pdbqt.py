#!/usr/bin/env python3
"""Add hydrogens and partial charges to a fixed structure, and write a PDBQT.

Runs the steps left commented out at the end of the checking notebook:
hydrogens are rebuilt at pH 7 and ADT charges and atom types are assigned,
so the output can be read by the interaction energy script.

Usage:
    python3 prepare_pdbqt.py 2vgb_fixed.pdb 2vgb_fixed.pdbqt
"""

import argparse
import sys

import biobb_structure_checking
from biobb_structure_checking.constants import set_defaults
from biobb_structure_checking.structure_checking import StructureChecking


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_pdb', help='Fixed structure (PDB)')
    parser.add_argument('output_pdbqt', help='Output PDBQT with charges')
    parser.add_argument('--charges', default='ADT', choices=('ADT', 'CMIP'),
                        help='Charge set to assign (default ADT)')
    args_cli = parser.parse_args()

    base_dir_path = biobb_structure_checking.__path__[0]
    args = set_defaults(base_dir_path)
    args['no_network'] = False
    args['input_structure_path'] = args_cli.input_pdb
    args['output_structure_path'] = args_cli.output_pdbqt
    args['output_structure_path_charges'] = args_cli.output_pdbqt

    checking = StructureChecking(base_dir_path, args)

    # start from a clean slate of hydrogens, then rebuild them with charges
    checking.rem_hydrogen('yes')
    checking.add_hydrogen({'add_mode': 'auto', 'add_charges': args_cli.charges})

    args['output_format'] = 'pdbqt'
    checking.args['output_format'] = 'pdbqt'
    checking._save_structure(args_cli.output_pdbqt)

    print(f'\nWrote {args_cli.output_pdbqt} with {args_cli.charges} charges.')
    print('Use the matching parameter file: '
          + ('data/vdwprm_AD' if args_cli.charges == 'ADT' else 'vdwprm_CMIP'))


if __name__ == '__main__':
    main()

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




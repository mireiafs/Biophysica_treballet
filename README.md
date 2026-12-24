# Energy analysis of the PKLR interfaces (2VGB)

Interaction energy analysis of the protein–protein interfaces of the human
erythrocyte/liver pyruvate kinase tetramer (PDB 2VGB). The pipeline locates the
interface residues of every pair of chains, computes the interaction energy
across each interface, decomposes it per residue and performs an alanine
scanning.


## How to run

### Step 1 — Interface residues

```bash
python3 interface_chains_residue_list.py ../structures/2vgb_nocap.pdb 7.5 \
        ../results/step1/interface_7.5.txt
```

### Step 2 — Hydrogens, charges and atom types

```bash
python3 prepare_pdbqt.py ../structures/2vgb_nocap.pdb ../structures/2vgb_fixed.pdbqt
```

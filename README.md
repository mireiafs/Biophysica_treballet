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
### Step 3 — Interaction energies and alanine scanning

```bash
python3 interaction_en.py ../structures/2vgb_fixed.pdbqt 7.5 \
        ../results/step2/results_7.5 \
        --vdw ../data/vdwprm_AD --naccess $NACCESS --ala-scan --clash-cutoff 1.6
```
### Step 5 — Variants

```bash
python3 interface_variants.py ../data/P30613.json ../results/step2/interface_7.5.txt ../structure/2vgb_nocap.pdb ../results/step5/interface_variants.csv
head -n5 ../results/step5/interface_variants.csv > ../results/step5/top5_variants.csv
```



### Validation on 6m0j

```bash
python3 interaction_en.py ../structures/6m0j_fixed.pdbqt 7.5 \
        ../results/validation_6m0j/test_6m0j_75 \
        --vdw ../data/vdwprm_CMIP --naccess $NACCESS --ala-scan
```

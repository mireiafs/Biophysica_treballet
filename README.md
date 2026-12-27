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
        --vdw ../data/vdwprm_AD --naccess $NACCESS --ala-scan --clash-cutoff 2.0
```
### Step 5 — Variants

```bash
python3 interface_variants.py ../data/P30613.json ../results/step2/interface_7.5.txt ../structure/2vgb_nocap.pdb ../results/step5/interface_variants.csv
head -n5 ../results/step5/interface_variants.csv > ../results/step5/top5_variants.csv
```
#### Generate mutations for all top 5 variants
```bash
check_structure -i ../strucuture/2vgb_nocap.pdb -o E427A_tetramer.pdb mutateside --mut A:GLU427ALA,B:GLU427ALA,C:GLU427ALA,D:GLU427ALA
#repeat for other 4 variants
```
#### Generate pdbqt file for all top 5 variants and calculate interaction energy
```bash
python3 prepare_pdbqt.py E427A_tetramer.pdb E427A_tetramer.pdbqt
python3 interaction_en.py E427A_tetramer.pdbqt 7.5 \
        E427A_7.5 \
        --vdw ../data/vdwprm_AD --naccess $NACCESS --clash-cutoff 2.0
#repeat for other 4 variants
```
#### Compare the interaction energy of the mutations to the Wild Type
```bash
python3 compare_variants.py results_7.5.txt E427A_7.5.txt E427D_7.5.txt K348N_7.5.txt N566K_7.5.txt R385W_7.5.txt
```

### Validation on 6m0j

```bash
python3 interaction_en.py ../structures/6m0j_fixed.pdbqt 7.5 \
        ../results/validation_6m0j/test_6m0j_75 \
        --vdw ../data/vdwprm_CMIP --naccess $NACCESS --ala-scan
```

## Repeat for FoldX
### Step 1
```bash
./foldx_1_20270131.exe --command=RepairPDB --pdb=2vgb_nocap.pdb
```
### Step 2
```bash
for p in A,B A,C B,D C,D; do
  ./foldx_1_20270131.exe --command=AnalyseComplex --pdb=2vgb_nocap_Repair.pdb \
        --analyseComplexChains=$p --output-file=WT_${p/,/}
done
```

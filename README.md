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
### Step 4 — PyMOL Images
In PyMOL write:

        run your_path/PyMOL_images_step2.py
        visualize_interfaces 2vgb_fixed.pdbqt, 4, interface_7.5.txt, results_7.5.csv, contacts_7.5.csv, 2vgb_images_step2
        
        run your_path/PyMOL_images_step3.py
        visualize_hotspots 2vgb_fixed.pdbqt, 4, step3.txt, 2vgb_images_step3
        
        run your_path/PyMOL_images_foldX.py
        visualize_foldx_interfaces 2vgb_nocap_Repair, 4, Interface_Residues_WT_AB_AC.fxout Interface_Residues_WT_AC_AC.fxout Interface_Residues_WT_BD_AC.fxout Interface_Residues_WT_CD_AC.fxout, ala_scanning_comparison.txt, 2vgb_images_foldx

IMPORTANT!! - last two scripts must be in the same folder
### Step 5 — Variants

```bash
python3 interface_variants.py ../data/P30613.json ../results/step2/interface_7.5.txt ../structure/2vgb_nocap.pdb ../results/step5/interface_variants.csv
head -n6 ../results/step5/interface_variants.csv > ../results/step5/top5_variants.csv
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
### Step 3
```bash
./foldx_1_20270131.exe --command=Pssm --pdb=2vgb_nocap_Repair.pdb --analyseComplexChains=A,B --aminoacids=A --positions=VB570a,VA570a,VA454a,KA465a,MB568a,KB465a,MA568a,VB454a,IB457a,IA457a
mv PSSM_2vgb_nocap_Repair.txt PSSM_AB.txt

./foldx_1_20270131.exe --command=Pssm --pdb=2vgb_nocap_Repair.pdb --analyseComplexChains=A,C --aminoacids=A --positions=FC350a,FA350a,KC348a,LA70a,LC70a,KA348a,RA385a,EA427a,LC351a,LA351a
mv PSSM_2vgb_nocap_Repair.txt PSSM_AC.txt

./foldx_1_20270131.exe --command=Pssm --pdb=2vgb_nocap_Repair.pdb --analyseComplexChains=B,D --aminoacids=A --positions=KD348a,KB348a,FD350a,FB350a,RD385a,LB70a,LD70a,EB427a,RB385a,ED427a
mv PSSM_2vgb_nocap_Repair.txt PSSM_BD.txt

./foldx_1_20270131.exe --command=Pssm --pdb=2vgb_nocap_Repair.pdb --analyseComplexChains=C,D --aminoacids=A --positions=KD465a,VC570a,VD570a,VD454a,MC568a,KC465a,MD568a,ID457a,VC454a,IC457a
mv PSSM_2vgb_nocap_Repair.txt PSSM_CD.txt

python3 compare_ala_foldx.py results_7.5.csv     PSSM_AB.txt PSSM_AC.txt PSSM_BD.txt PSSM_CD.txt     --out foldx_vs_rigid | tee foldx_comparison.txt
```
### Step 5
```bash
./foldx_1_20270131.exe --command=BuildModel --pdb=2vgb_nocap_Repair.pdb --mutant-file=individual_list.txt

i=1
for v in R385W K348N E427A E427D N566K; do
  for p in A,B A,C B,D C,D; do
    ./foldx_1_20270131.exe --command=AnalyseComplex --pdb=2vgb_nocap_Repair_$i.pdb    --analyseComplexChains=$p --output-file=${v}_mut_${p/,/}
    ./foldx_1_20270131.exe --command=AnalyseComplex --pdb=WT_2vgb_nocap_Repair_$i.pdb --analyseComplexChains=$p --output-file=${v}_wt_${p/,/}
  done
  i=$((i+1))
done

python3 compare_variants_foldx.py results_7.5.txt     --rigid R385W_7.5.txt K348N_7.5.txt E427A_7.5.txt E427D_7.5.txt N566K_7.5.txt     --foldx-dir . --out variants_foldx | tee variants_foldx.txt
```

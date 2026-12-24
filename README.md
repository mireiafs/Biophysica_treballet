# How to run the different scripts

## Step 1 - Interface residues

```bash
python3 interface_chains_residue_list.py ../structures/2vgb_nocap.pdb 7.5 \
        ../results/step_1_interfaces/interface_7.5.txt \
        --json ../results/step_1_interfaces/interface_7.5.json
```
## Step 2

### First we prepare the Hydrogens, the charges and the atoms types

```bash
python3 prepare_pdbqt.py ../structures/2vgb_nocap.pdb ../structures/2vgb_fixed.pdbqt
```
### We calculate the interaction energies and we do the alanine scanning
```bash
python3 interaction_en.py ../structures/2vgb_fixed.pdbqt 7.5 \
        ../results/step_2_energies/results_7.5 \
        --vdw ../data/vdwprm_AD --naccess $NACCESS --ala-scan
```
### We also do a validation to check the implementation

```bash
python3 interaction_en.py ../structures/6m0j_fixed.pdbqt 7.5 \
        ../results/validation_6m0j/test_6m0j_75 \
        --vdw ../data/vdwprm_CMIP --naccess $NACCESS --ala-scan
```

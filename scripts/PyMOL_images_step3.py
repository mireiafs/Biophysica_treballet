from pymol import cmd
import os
import sys
from itertools import combinations
# We can reuse functions from previous PyMOL_images_step3.py script
# Get the folder where this script is located and add it to sys.path
script_dir = os.getcwd()
if script_dir not in sys.path:
    sys.path.insert(0, script_dir)
from PyMOL_images_step2 import residue_selection, image_energetic, energetic_colors

# Function to read energetic residues per chain and produce images at the same time (outside the other function to be reused in another script)
def energetic_read_and_image(energetic_file, chains, out_dir, format='normal'):
    with open(energetic_file, 'r') as file:
        # Skip until section 2 of the file ('2. Top 10 residues per interface')
        line = file.readline()
        while not line.startswith('2.'):
            line = file.readline()
        # Skip two lines
        file.readline()
        file.readline()
        # Repeat process for each interface
        prev_skipped = False
        for chain1, chain2 in combinations(chains, 2):                    
            # Initialize dictionary containing energetic residues
            energetic = {}
            # Pick interface and check if previous was skipped or not (read interface if not)
            if not prev_skipped:
                interface = file.readline().strip().split()[1]
            else:
                prev_skipped = False
            # If (chain1, chain2) combination skipped, move to next one setting skipped to True
            if {chain1, chain2} != {interface[0], interface[2]}: 
                prev_skipped = True
                continue
            # If not, initialize chain residues list
            energetic[chain1] = []
            energetic[chain2] = []
            if format == 'normal':
                # Skip two more lines
                file.readline()
                file.readline()
            elif format == 'foldX':
                # Skip one line
                file.readline()
            # Store the top 10 residues in the table
            for _ in range(10):
                line = file.readline().strip().split()
                # Check if table rank finished early
                if line == []:
                    break
                if format == 'normal':
                    chain = line[0][0]
                    resnum = line[0][5:]
                elif format == 'foldX':
                    chain = line[0][-2]
                    resnum = line[0][3:-3]
                energetic[chain].append(resnum)
            # Skip final empty line
            file.readline()

            image_energetic(energetic, chain1, chain2, out_dir)


def visualize_hotspots(pdb_file, n_chains, energetic_file, out_dir):
    # Check n_chains is not bigger than 8 (max. considered)
    n_chains = int(n_chains)
    if n_chains > 8:
        print('Too much chains for this case (> 8)')
        return
    alphabet = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    chains = alphabet[:n_chains]
    
    # Create output directory and load structure
    os.makedirs(out_dir, exist_ok=True)
    name = pdb_file.split(".")[0]
    cmd.load(pdb_file, name)

    # Global clean background and fast rendering
    cmd.bg_color('white')
    cmd.set('antialias', 0)
    cmd.set('depth_cue', 0)          
    cmd.set('cartoon_fancy_helices', 0)
    cmd.set('dash_width', 3.0)
    cmd.set('dash_gap', 0.35)

    # Improving label appearance for better readability
    cmd.set('label_size', 20)
    cmd.set('label_font_id', 7)
    cmd.set('label_outline_color', 'black')
    cmd.set('label_position', [1.5, 1.5, 15])

    # Call energetic_read_and_image function to read and produce hotspots images at the same time
    energetic_read_and_image(energetic_file, chains, out_dir)
    
    # Save the session
    cmd.save(os.path.join(out_dir, f'{name}_hotspots.pse'))
    print('Protein hotspots visualization completed! Images saved in:', out_dir)
    return

if __name__ in ('__main__', 'pymol'):
    print('Usage: visualize_hotspots pdb_file, number of chains, energetic_file, output directory')
    cmd.extend('visualize_hotspots', visualize_hotspots)
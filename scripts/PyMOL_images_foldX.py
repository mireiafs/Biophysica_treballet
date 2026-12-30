from pymol import cmd
import os
import sys
from itertools import combinations
# We can reuse functions from previous PyMOL_images_step3.py script
# Get the folder where this script is located and add it to sys.path
script_dir = os.getcwd()
if script_dir not in sys.path:
    sys.path.insert(0, script_dir)
from PyMOL_images_step3 import energetic_read_and_image, residue_selection

def visualize_foldx_interfaces(pdb_file, n_chains, interface_files, energetic_file, out_dir):
    # Check n_chains is not bigger than 8 (max. considered)
    n_chains = int(n_chains)
    if n_chains > 8:
        print('Too much chains for this case (> 8)')
        return
    alphabet = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    chains = alphabet[:n_chains]

    # Convert interface files string into a list
    interface_files = list(interface_files.split(' '))
    
    # Create output directory and load structure
    os.makedirs(out_dir, exist_ok=True)
    cmd.load(pdb_file, 'protein')

    # Color definitions for interface and energetic residues different for each chain
    interface_colors = {
        'A': 'lightblue',
        'B': 'salmon',
        'C': 'palegreen',
        'D': 'violet',
        'E': 'wheat',
        'F': 'palecyan',
        'G': 'lightpink',
        'H': 'sand'
    }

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

    # Read interface residues looping through all interface files and produce the image
    for i in range(len(interface_files)):
        with open(interface_files[i], 'r') as file:
            interface = {}
            # Read all lines of the file and extract interface information and residues
            lines = file.readlines()
            info_line = lines[-2].strip().split()
            chain1 = info_line[3]
            chain2 = info_line[5]
            residues = lines[-1].strip().split()

            # Append all residues to the interface dictionary
            interface[chain1] = []
            interface[chain2] = []
            for res in residues:
                chain = res[1]
                res_num = res[2:]
                interface[chain].append(res_num)

            # Create selection of each chain interface
            selected = []
            if interface[chain1]:
                cmd.select(f'interface_{chain1}', residue_selection(chain1, interface[chain1]))
                selected.append(f'interface_{chain1}')
            if interface[chain2]:
                cmd.select(f'interface_{chain2}', residue_selection(chain2, interface[chain2]))
                selected.append(f'interface_{chain2}')

            chain_sel = f'chain {chain1} or chain {chain2}'

            # Hide everything and show only selected chain pair in cartoon
            cmd.hide('everything')
            cmd.label('all', '""')
            cmd.show('cartoon', chain_sel)
            cmd.cartoon('automatic', chain_sel)
            cmd.set('cartoon_transparency', 0.0, chain_sel)
            cmd.color('gray85', chain_sel)
    
            # Show selected interface of each chain and color them
            int_sel = ' or '.join(selected)
            cmd.show('sticks', int_sel)
            if interface[chain1]:
                cmd.color(interface_colors[chain1], f'interface_{chain1}')
            if interface[chain2]:
                cmd.color(interface_colors[chain2], f'interface_{chain2}')
            cmd.set('stick_radius', 0.14, int_sel)
    
            # Save image
            cmd.orient(chain_sel)
            cmd.zoom(int_sel, 8)
            cmd.png(os.path.join(out_dir, f'interface_{chain1}{chain2}.png'),
                    width=2400,
                    height=1800,
                    dpi=300,
                    ray=1)

    # Reuse energetic_read_and_image function from PyMOL_images_step3.py using the energetic file from foldX (format='foldX')
    energetic_read_and_image(energetic_file, chains, out_dir, format='foldX')

    # Save an image with the residues in which a change for Ala would improve interface
    with open(energetic_file, 'r') as file:
        residues = {}
        # Skip until line starts with 'Residues'
        line = file.readline()
        while not line.startswith('Residues'):
            line = file.readline()
        # Extract how many residues are in the list
        n_residues = int(line.strip()[-1])
        if n_residues > 0:
            # Hide everything and show only selected chain pair in cartoon
            cmd.hide('everything')
            cmd.label('all', '""')
            cmd.show('cartoon', 'polymer.protein')
            cmd.cartoon('tube', 'polymer.protein')
            cmd.set('cartoon_tube_radius', 0.35, 'polymer.protein')
            cmd.set('cartoon_transparency', 0.5, 'polymer.protein')
            cmd.color('gray85', 'polymer.protein')

            # Read and highlight them labelled and colored in red to be easily detected
            for _ in range(n_residues):
                line = file.readline().strip().split()
                chain = line[1][-2]
                res_num = line[1][3:-3]
                selection = f'chain {chain} and polymer.protein and resi {res_num}'
                cmd.show('sticks', selection)
                cmd.color('red', selection)
                cmd.set('stick_radius', 0.14, selection)
                cmd.label(f'({selection}) and name CA', '"%s:%s%s" % (chain, resn, resi)')
                cmd.set('label_color', 'red', selection)

            # Save last image
            cmd.orient('polymer.protein')
            cmd.zoom('polymer.protein', 5)
            cmd.png(os.path.join(out_dir, 'residues_ala_improve.png'), width=2400, height=1800, dpi=300, ray=1)

    # Save the session
    cmd.save(os.path.join(out_dir, f'{pdb_file.split(".")[0]}_foldx_visualization.pse'))
    print('Protein FoldX analysis visualization completed! Images saved in:', out_dir)
    return

if __name__ in ('__main__', 'pymol'):
    print('Usage: visualize_foldx_interfaces pdb_file, number of chains, interface_files (separated by a space), energetic_file, output directory')
    cmd.extend('visualize_foldx_interfaces', visualize_foldx_interfaces)

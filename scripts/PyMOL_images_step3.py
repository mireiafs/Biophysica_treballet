from pymol import cmd, util
import os
import csv
from itertools import combinations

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
    cmd.load(pdb_file, 'protein')

    # Color definitions for energetic residues different for each chain
    energetic_colors = {
        'A': 'marine',
        'B': 'firebrick',
        'C': 'forest',
        'D': 'deeppurple',
        'E': 'orange',
        'F': 'teal',
        'G': 'magenta',
        'H': 'chocolate'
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
    cmd.set('label_color', 'black')
    cmd.set('label_outline_color', 'black')
    cmd.set('label_position', [1.5, 1.5, 15])

    # Function to create command for selecting residues
    def residue_selection(chain, residues):
        if not residues:
            return 'none'
        resi = "+".join(str(r) for r in residues)
        return f'chain {chain} and polymer.protein and resi {resi}'

    # Read top 5 energetic residues per chain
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
            # Skip two more lines
            file.readline()
            file.readline()
            # Store the top 10 residues in the table
            for _ in range(10):
                line = file.readline().strip().split()
                chain = line[0][0]
                resnum = line[0][5:]
                energetic[chain].append(resnum)
            # Skip final empty line
            file.readline()

            # Create selection for each chain energetic hotspot residues
            cmd.select(f'energetic_{chain1}', residue_selection(chain1, energetic[chain1]))
            cmd.select(f'energetic_{chain2}', residue_selection(chain2, energetic[chain2]))

            chain_sel = f'chain {chain1} or chain {chain2}'

            # Hide everythin and show cartoon in tubes (to gain space for labels). Add transparency for label visualization improvement
            cmd.hide('everything')
            cmd.show('cartoon', chain_sel)
            cmd.cartoon('tube', chain_sel)
            cmd.set('cartoon_tube_radius', 0.35, chain_sel)
            cmd.set('cartoon_transparency', 0.5, chain_sel)
            cmd.color('gray85', chain_sel)
    
            # Select hotspots and color according to chain
            hot_sel = f'energetic_{chain1} or energetic_{chain2}'
            cmd.show('sticks', hot_sel)
            cmd.color(energetic_colors[chain1], f'energetic_{chain1}')
            cmd.color(energetic_colors[chain2], f'energetic_{chain2}')
            cmd.set('stick_radius', 0.25, hot_sel)
    
            # Label the energetic residues and colour the labels with the same color as before
            cmd.label(f'({hot_sel}) and name CA', '"%s:%s%s" % (chain, resn, resi)')
            cmd.set('label_color', energetic_colors[chain1], f'energetic_{chain1}')
            cmd.set('label_color', energetic_colors[chain2], f'energetic_{chain2}')
    
            # Save image
            cmd.orient(hot_sel)
            cmd.zoom(hot_sel, 7)
            cmd.png(os.path.join(out_dir, f'hotspots_{chain1}{chain2}.png'),
                    width=2400,
                    height=1800,
                    dpi=300,
                    ray=1)

            cmd.delete(f'energetic_{chain1}')
            cmd.delete(f'energetic_{chain2}')

    # Save the session
    cmd.save(os.path.join(out_dir, f'{pdb_file.split(".")[0]}_hotspots.pse'))
    print('Protein hotspots visualization completed! Images saved in:', out_dir)
    return

print('Usage: visualize_hotspots pdb_file, number of chains, energetic_file, output directory')
cmd.extend('visualize_hotspots', visualize_hotspots)
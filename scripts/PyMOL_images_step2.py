from pymol import cmd, util
import os
import csv
from itertools import combinations

def visualize_interfaces(pdb_file, n_chains, interface_file, energetic_file, contacts_file, out_dir):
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

    # Read interface residues
    with open(interface_file, 'r') as file:
        interface = {}
        for i, line in enumerate(file):
            # Skip first part of chain pair interfaces and all non-informative lines
            if i < 33 or line.startswith('-') or not line.strip():
                continue
            if line.startswith('Chain'):
                chain_id = line.strip().split()[1]
                interface[chain_id] = []
            else:
                res_num = line.strip().split()[1]
                interface[chain_id].append(res_num)

    # Read top 5 energetic residues per chain
    with open(energetic_file, 'r') as file:
        data = list(csv.DictReader(file))

    energetic = {}
    for chain in chains:
        # Select rows from this chain, sort them by 'dG' energy and pick the first 5 residue numbers
        chain_data = sorted(
            [row for row in data if row['chain'] == chain],
            key=lambda x: float(x['dG'])
        )
        energetic[chain] = [row['resnum'] for row in chain_data[:5]]

    # Read top 10 strongest contacts
    with open(contacts_file, 'r') as file:
        data = list(csv.DictReader(file))
    # Sort and pick (residue1 chain_id, residue1 res_number, residue2 chain_id, residue2 res_number) for each contact
    data.sort(key=lambda x: float(x['total']))
    contacts = [(row['residue1'][0], row['residue1'][5:], row['residue2'][0], row['residue2'][5:]) for row in data[:10]]

    # Function to create command for selecting residues
    def residue_selection(chain, residues):
        if not residues:
            return 'none'
        resi = "+".join(str(r) for r in residues)
        return f'chain {chain} and polymer.protein and resi {resi}'

    # Create selection for each chain interface
    for chain, residues in interface.items():
        cmd.select(f'interface_{chain}', residue_selection(chain, residues))

    # Create selection for each chain important energetic residues
    for chain, residues in energetic.items():
        cmd.select(f'energetic_{chain}', residue_selection(chain, residues))

    # Function to highlight strong contacts
    def show_contacts(pair_contacts):
        res_sels = []
        created_objs = []
        for i, (c1, r1, c2, r2) in enumerate(pair_contacts):
            # Select the residues
            s1 = f'chain {c1} and polymer.protein and resi {r1}'
            s2 = f'chain {c2} and polymer.protein and resi {r2}'
            res_sels.extend([s1, s2])

            # Show the residues as sticks
            cmd.show('sticks', s1)
            cmd.color(energetic_colors[c1], s1)
            cmd.show('sticks', s2)
            cmd.color(energetic_colors[c2], s2)

            # Create the dashed line
            obj = f'contact_{c1}{c2}_{i}'
            cmd.distance(obj, f'{s1} and name CA', f'{s2} and name CA')
            cmd.hide('labels', obj)
            cmd.color('yellow', obj)
                        
            # Label the contacts drawn in the picture and color them
            cmd.label(f'({s1} or {s2}) and name CA', '"%s:%s%s" % (chain, resn, resi)')
            cmd.set('label_color', energetic_colors[c1], s1)
            cmd.set('label_color', energetic_colors[c2], s2)
            created_objs.append(obj)
        return res_sels, created_objs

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

    '''
    1: Overall protein picture
    '''
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer.protein')
    cmd.set('cartoon_transparency', 0.0)
    util.color_chains('(polymer.protein and elem C)', _self=cmd)
    cmd.orient('polymer.protein')
    cmd.zoom('polymer.protein', 5)
    cmd.png(os.path.join(out_dir, '01_overall_protein.png'), width=2400, height=1800, dpi=300, ray=1)

    '''
    2: Clean Chain Pair Interfaces
    '''
    for idx, (chain1, chain2) in enumerate(combinations(chains, 2), start=2):
        chain_sel = f'chain {chain1} or chain {chain2}'

        ### 1: Clean Overall Interface between the chain pair

        # Hide everything and show only selected chain pair in cartoon
        cmd.hide('everything')
        cmd.label('all', '""')
        cmd.show('cartoon', chain_sel)
        cmd.cartoon('automatic', f'chain {chain1} or chain {chain2}')
        cmd.set('cartoon_transparency', 0.0, f'chain {chain1} or chain {chain2}')
        cmd.color('gray85', chain_sel)

        # Show selected interface of each chain and color them
        int_sel = f'interface_{chain1} or interface_{chain2}'
        cmd.show('sticks', int_sel)
        cmd.color(interface_colors[chain1], f'interface_{chain1}')
        cmd.color(interface_colors[chain2], f'interface_{chain2}')
        cmd.set('stick_radius', 0.14, int_sel)

        # Save image
        cmd.orient(chain_sel)
        cmd.zoom(int_sel, 8)
        cmd.png(os.path.join(out_dir, f'0{idx}a_interface_{chain1}{chain2}.png'),
                width=2400,
                height=1800,
                dpi=300,
                ray=1)

        ### 2: Energetic Hotspots figure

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
        cmd.png(os.path.join(out_dir, f'0{idx}b_hotspots_{chain1}{chain2}.png'),
                width=2400,
                height=1800,
                dpi=300,
                ray=1)

        ### 3: Strongest Contacts figure
        
        # Hide everythin again and eliminate previous labels
        cmd.hide('everything')
        cmd.label('all', '""')
        # Compute chain1-chain2 strong contacts
        pair_contacts = [(c1, r1, c2, r2) for (c1, r1, c2, r2) in contacts if {c1, c2} == {chain1, chain2}]

        # Check if any contact has been found
        if pair_contacts:
            # If so, show selected chain pair in normal cartoon this time. Add again transparency for labels
            cmd.show('cartoon', chain_sel)
            cmd.cartoon('automatic', f'chain {chain1} or chain {chain2}')
            cmd.color('gray85', chain_sel)
            cmd.set('cartoon_transparency', 0.5, chain_sel)

            # Show, paint and label the contacts found drawing dahsed lines (cmd.distance) between the two residues in contact
            res_sels, created_objs = show_contacts(pair_contacts)

            # Save the image focusing on the contacts
            all_c = " or ".join(res_sels)
            cmd.orient(all_c)
            cmd.zoom(all_c, 6)
            cmd.png(os.path.join(out_dir, f'0{idx}c_contacts_{chain1}{chain2}.png'),
                    width=2400,
                    height=1800,
                    dpi=300,
                    ray=1)

            # Finally, delete the created contacts so they do not appear in next figure
            for obj in created_objs:
                cmd.delete(obj)

    # Save the session
    cmd.save(os.path.join(out_dir, f'{pdb_file.split(".")[0]}_visualization.pse'))
    print('Protein visualization completed! Images saved in:', out_dir)
    return

print('Usage: visualize_interfaces pdb_file, number of chains, interface_file, energetic_file, contacts_file, output directory')
cmd.extend('visualize_interfaces', visualize_interfaces)
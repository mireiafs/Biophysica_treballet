from pymol import cmd, util
import os
from itertools import combinations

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

# Function to create command for selecting residues
def residue_selection(chain, residues):
    if not residues:
        return 'none'
    resi = "+".join(str(r) for r in residues)
    return f'chain {chain} and polymer.protein and resi {resi}'

def image_interface(interface, chain1, chain2, out_dir):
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

def image_energetic(energetic, chain1, chain2, out_dir):
    # Create selection for each chain energetic hotspot residues
    selected = []
    if energetic[chain1]:
        cmd.select(f'energetic_{chain1}', residue_selection(chain1, energetic[chain1]))
        selected.append(f'energetic_{chain1}')
    if energetic[chain2]:
        cmd.select(f'energetic_{chain2}', residue_selection(chain2, energetic[chain2]))
        selected.append(f'energetic_{chain2}')

    chain_sel = f'chain {chain1} or chain {chain2}'

    # Hide everythin and show cartoon in tubes (to gain space for labels). Add transparency for label visualization improvement
    cmd.hide('everything')
    cmd.show('cartoon', chain_sel)
    cmd.cartoon('tube', chain_sel)
    cmd.set('cartoon_tube_radius', 0.35, chain_sel)
    cmd.set('cartoon_transparency', 0.5, chain_sel)
    cmd.color('gray85', chain_sel)

    # Select hotspots and color according to chain
    hot_sel = ' or '.join(selected)
    cmd.show('sticks', hot_sel)
    if energetic[chain1]:
        cmd.color(energetic_colors[chain1], f'energetic_{chain1}')
    if energetic[chain2]:
        cmd.color(energetic_colors[chain2], f'energetic_{chain2}')
    cmd.set('stick_radius', 0.25, hot_sel)

    # Label the energetic residues and colour the labels with the same color as before
    cmd.label(f'({hot_sel}) and name CA', '"%s:%s%s" % (chain, resn, resi)')
    if energetic[chain1]:
        cmd.set('label_color', energetic_colors[chain1], f'energetic_{chain1}')
    if energetic[chain2]:
        cmd.set('label_color', energetic_colors[chain2], f'energetic_{chain2}')

    # Save image
    cmd.orient(hot_sel)
    cmd.zoom(hot_sel, 7)
    cmd.png(os.path.join(out_dir, f'hotspots_{chain1}{chain2}.png'),
            width=2400,
            height=1800,
            dpi=300,
            ray=1)

# Function to highlight strong contacts
def image_contacts(contacts, chain1, chain2, out_dir):
    chain_sel = f'chain {chain1} or chain {chain2}'

    # Hide everythin again and eliminate previous labels
    cmd.hide('everything')
    cmd.label('all', '""')
    cmd.show('cartoon', chain_sel)
    cmd.cartoon('automatic', chain_sel)
    cmd.color('gray85', chain_sel)
    cmd.set('cartoon_transparency', 0.5, chain_sel)

    res_sels = []
    created_objs = []
    for i, (c1, r1, c2, r2) in enumerate(contacts):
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

    # Save the image focusing on the contacts
    all_c = " or ".join(res_sels)
    cmd.orient(all_c)
    cmd.zoom(all_c, 6)
    cmd.png(os.path.join(out_dir, f'contacts_{chain1}{chain2}.png'),
            width=2400,
            height=1800,
            dpi=300,
            ray=1)

    # Finally, delete the created contacts so they do not appear in next figure
    for obj in created_objs:
        cmd.delete(obj)

def visualize_interfaces(pdb_file, n_chains, interface_file, energetic_file, contacts_file, out_dir):
    # Check n_chains is not bigger than 8 (max. considered)
    n_chains = int(n_chains)
    if n_chains > 8:
        print('Too much chains for this case (> 8)')
        return
    alphabet = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    chains = alphabet[:n_chains]
    chain_pairs = list(combinations(chains, 2))
    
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

    # Overall protein image
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer.protein')
    cmd.set('cartoon_transparency', 0.0)
    util.color_chains('(polymer.protein and elem C)', _self=cmd)
    cmd.orient('polymer.protein')
    cmd.zoom('polymer.protein', 5)
    cmd.png(os.path.join(out_dir, 'overall_protein.png'), width=2400, height=1800, dpi=300, ray=1)

    # Read interface residues and image them
    with open(interface_file, 'r') as file:
        # Skip 3 lines
        for _ in range(3):
            file.readline()
        # Repeat process for each interface
        prev_skipped = False
        for chain1, chain2 in chain_pairs:
            # Initialize dictionary containing interface residues
            interface = {}
            # Pick interface and check if previous was skipped or not (read interface if not)
            if not prev_skipped:
                actual_interface = file.readline().strip().split()[1]
            else:
                prev_skipped = False
            # If (chain1, chain2) combination skipped, move to next one setting skipped to True
            if {chain1, chain2} != {actual_interface[0], actual_interface[2]}: 
                prev_skipped = True
                continue
            # Skip one line
            file.readline()
            # Read residues from both chains
            for _ in range(2):
                line = file.readline().strip().split()
                chain = line[1][0]
                res_numbers = map(lambda x: x[3:], line[2:])
                interface[chain] = res_numbers
            # Skip one final empty line
            file.readline()

            # Image interfaces with function defined above
            image_interface(interface, chain1, chain2, out_dir)
            
    # Read top 10 energetic residues per chain pair interface
    with open(energetic_file, 'r') as file:
        # Since there is an Interface starting line before tables start, we need to omit it
        line = file.readline()
        while not line.startswith('Interface') and line != '':
            line = file.readline()
        # Once omitted, repeat process for each interface
        prev_skipped = False
        for chain1, chain2 in chain_pairs:
            # Check if previous (chain1, chain2) combination was skipped (if not, read until next interface)
            if not prev_skipped:
                # Skip until Interface title line or end of file
                line = file.readline()
                while not line.startswith('Interface') and line != '':
                    line = file.readline()
                # Get out of the loop if end of file reached
                if line == '':
                    break
                actual_interface = line.strip().split()[1]
            else:
                prev_skipped = False
            # If (chain1, chain2) combination skipped, move to next one setting skipped to True
            if {chain1, chain2} != {actual_interface[0], actual_interface[2]}: 
                prev_skipped = True
                continue
            # If not, initialize chain residues list
            energetic = {}
            energetic[chain1] = []
            energetic[chain2] = []
            # Skip 14 lines
            for _ in range(14):
                file.readline()
            # Pick top 10 favourable energetic residues
            for _ in range(10):
                line = file.readline().strip().split()
                # Check if table rank finished early
                if line == []:
                    break
                chain = line[0][0]
                res_num = line[0][5:]
                energetic[chain].append(res_num)

            # Image energetic residues with the function defined above
            image_energetic(energetic, chain1, chain2, out_dir)
    
    # Read top 10 energetic residues per chain pair interface
    with open(contacts_file, 'r') as file:
        # Repeat process for each interface
        prev_skipped = False
        for chain1, chain2 in chain_pairs:
            # Chekc if previous (chain1, chain2) combination was skipped (if not, read until next interface)
            if not prev_skipped:
                # Skip until Interface title line or end of file
                line = file.readline()
                while not line.startswith('Interface') and line != '':
                    line = file.readline()
                # Get out of the loop if end of file reached
                if line == '':
                    break
                actual_interface = line.strip().split()[1]
            else:
                prev_skipped = False
            # If (chain1, chain2) combination skipped, move to next one setting skipped to True
            if {chain1, chain2} != {actual_interface[0], actual_interface[2]}: 
                prev_skipped = True
                continue
            # If not, initialize contacts list
            contacts = []
            # Skip 5 lines
            for _ in range(5):
                file.readline()
            # Pick top 4 strongest contacts
            for _ in range(4):
                line = file.readline().strip().split()
                # Check if table rank finished early
                if line == []:
                    break
                c1 = line[0][0]
                r1 = line[0][5:]
                c2 = line[1][0]
                r2 = line[1][5:]
                # Store in the form of (chain1, res_num1, chain2, res_num2)
                contacts.append((c1, r1, c2, r2))
    
            # Image contacts using the function defined above
            image_contacts(contacts, chain1, chain2, out_dir)

    # Save the session
    cmd.save(os.path.join(out_dir, f'{name}_visualization.pse'))
    print('Protein visualization completed! Images saved in:', out_dir)
    return

if __name__ in ('__main__', 'pymol'):
    print('Usage: visualize_interfaces pdb_file, number of chains, interface_file, energetic_file, contacts_file, output directory')
    cmd.extend('visualize_interfaces', visualize_interfaces)

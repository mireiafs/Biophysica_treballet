#Compare the interface energies of mutants with the wild type: ddG = dG(mutant) - dG(wild type) 

import argparse
import csv
import os
import re

TERMS = ('elec', 'vdw', 'solv', 'dG')
REAL_INTERFACES = ('A-B', 'A-C', 'B-D', 'C-D')
TERM_LINE = re.compile(r'^\s+(elec|vdw|solv|dG)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+-?[\d.]+%')
RES_LINE = re.compile(r'^\s+([A-Z]):([A-Z0-9]{3})(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+'
                      r'(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$')


def parse(path):
    """{pair: {'all': {term: value}, 'residues': {(chain, number): (name, elec, vdw, solv, total)}}}"""
    data, pair = {}, None
    for line in open(path):
        match = re.match(r'Interface ([A-Z]-[A-Z])\s*$', line)
        if match:
            pair = match.group(1)
            data[pair] = {'all': {}, 'residues': {}}
            continue
        if pair is None:
            continue
        match = TERM_LINE.match(line)
        if match:
            data[pair]['all'][match.group(1)] = float(match.group(2))
            continue
        match = RES_LINE.match(line)
        if match:
            chain, name, number = match.group(1), match.group(2), int(match.group(3))
            data[pair]['residues'][(chain, number)] = (name, *(float(match.group(i)) for i in range(4, 8)))
    return data


def variant_name(path):
    return os.path.basename(path).split('_')[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('wild_type')
    parser.add_argument('mutants', nargs='+')
    parser.add_argument('--site', type=int, help='residue number of the mutation, for the per-residue view')
    parser.add_argument('--neighbours', type=int, default=5,
                        help='how many residues with the largest change to list (default 5)')
    parser.add_argument('--csv', help='also write the interface table to this CSV file')
    args = parser.parse_args()

    wild = parse(args.wild_type)
    rows = []
    for path in args.mutants:
        name = variant_name(path)
        mutant = parse(path)
        print(f'\n=== {name}  (mutant {os.path.basename(path)} against {os.path.basename(args.wild_type)}) ===')
        header = f'{"interface":>9s} {"dG wt":>9s} {"dG mut":>9s} {"ddG":>8s} {"d elec":>8s} {"d vdw":>8s} {"d solv":>8s}'
        print(header)
        print('-' * len(header))
        for pair in REAL_INTERFACES:
            if pair not in wild or pair not in mutant:
                continue
            w, m = wild[pair]['all'], mutant[pair]['all']
            delta = {t: m[t] - w[t] for t in TERMS}
            print(f'{pair:>9s} {w["dG"]:9.2f} {m["dG"]:9.2f} {delta["dG"]:8.2f} '
                  f'{delta["elec"]:8.2f} {delta["vdw"]:8.2f} {delta["solv"]:8.2f}')
            rows.append({'variant': name, 'interface': pair, 'dG_wt': w['dG'], 'dG_mut': m['dG'],
                         'ddG': round(delta['dG'], 3), 'd_elec': round(delta['elec'], 3),
                         'd_vdw': round(delta['vdw'], 3), 'd_solv': round(delta['solv'], 3)})

        if args.site is None:
            continue
        for pair in REAL_INTERFACES:
            if pair not in wild or pair not in mutant:
                continue
            wr, mr = wild[pair]['residues'], mutant[pair]['residues']
            site = [key for key in wr if key[1] == args.site and key in mr]
            if not site:
                continue
            print(f'\n  Interface {pair}: residue {args.site} (energies of the residue: elec vdw solv total)')
            for key in sorted(site):
                for label, table in (('wt ', wr), ('mut', mr)):
                    name3, e, v, s, t = table[key]
                    print(f'    {key[0]}:{name3}{key[1]:<4d} {label}  {e:8.2f} {v:8.2f} {s:8.2f} {t:8.2f}')
            changes = sorted(((key, mr[key][4] - wr[key][4]) for key in wr
                              if key in mr and key[1] != args.site),
                             key=lambda item: -abs(item[1]))[:args.neighbours]
            print(f'  Residues with the largest change in their own total (other than {args.site}):')
            for key, change in changes:
                print(f'    {key[0]}:{wr[key][0]}{key[1]:<4d} {change:8.2f}')

    if args.csv and rows:
        with open(args.csv, 'w', newline='') as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f'\nwritten {args.csv}')


if __name__ == '__main__':
    main()
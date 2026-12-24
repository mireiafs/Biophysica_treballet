#!/usr/bin/env python3
"""Reusable energy terms for protein-protein interaction energy analysis.

All functions are vectorised over numpy arrays so they can be applied to whole
blocks of atom pairs at once. Distances in Angstrom, energies in kcal/mol,
charges in electron units, surfaces in square Angstrom.

Conventions
-----------
Van der Waals  : 12-6 Lennard-Jones, Lorentz-Berthelot combination rules,
                 eps_ij = sqrt(eps_i * eps_j), sigma_ij = (sigma_i + sigma_j) / 2
Electrostatics : Coulomb with the distance dependent Mehler-Solmajer dielectric
Solvation      : sum over atoms of sigma_srf(i) * ASA(i)
"""

import numpy as np

COULOMB = 332.16  # kcal*A/(mol*e^2)

# Mehler-Solmajer dielectric parameters
MS_A = 86.9525
MS_B = 7.7839
MS_LAMBDA = 0.3153
MS_K = 8.5525


def mehler_solmajer_dielectric(r):
    """Distance dependent relative dielectric constant.

    eps(r) = A / (1 + B * exp(-lambda * r)) - k
    Goes to about 1.3 at contact distances and plateaus near 78 beyond ~25 A.
    """
    return MS_A / (1.0 + MS_B * np.exp(-MS_LAMBDA * np.asarray(r, dtype=float))) - MS_K


def electrostatic_energy(charge_i, charge_j, r):
    """Coulomb interaction energy with the Mehler-Solmajer dielectric."""
    r = np.asarray(r, dtype=float)
    return COULOMB * np.outer(charge_i, charge_j) / (mehler_solmajer_dielectric(r) * r)


def vdw_energy(eps_i, eps_j, sigma_i, sigma_j, r):
    """12-6 Lennard-Jones energy with Lorentz-Berthelot combination rules."""
    r = np.asarray(r, dtype=float)
    eps_ij = np.sqrt(np.outer(eps_i, eps_j))
    sigma_ij = 0.5 * (sigma_i[:, None] + sigma_j[None, :])
    ratio6 = (sigma_ij / r) ** 6
    return 4.0 * eps_ij * (ratio6 * ratio6 - ratio6)


def solvation_energy(sigma_srf, asa):
    """Surface based solvation free energy, per atom.

    Returns the per-atom contributions; sum them for the total.
    """
    return np.asarray(sigma_srf, dtype=float) * np.asarray(asa, dtype=float)


def pair_distances(coords_i, coords_j):
    """Euclidean distance matrix between two sets of coordinates."""
    diff = np.asarray(coords_i, dtype=float)[:, None, :] - \
           np.asarray(coords_j, dtype=float)[None, :, :]
    return np.sqrt((diff * diff).sum(axis=-1))


def interaction_terms(set_i, set_j, block=400, clash_cutoff=0.0, report_below=1.7):
    """Electrostatic and van der Waals interaction between two atom sets.

    set_i, set_j are dicts of numpy arrays with keys
    'coords', 'charge', 'eps', 'sigma'.

    Returns (elec_total, vdw_total, elec_per_atom_i, vdw_per_atom_i,
             elec_per_atom_j, vdw_per_atom_j, clashes).
    Pair energies are accumulated onto both atoms of each pair, so summing the
    per-atom arrays of ONE set reproduces the total; summing both sets doubles it.

    clashes lists (index_i, index_j, distance) for every pair closer than
    report_below, so that steric overlaps can be reported.

    Hydrogen-hydrogen pairs closer than clash_cutoff are left out of the energy
    entirely; with the default of 0.0 nothing is excluded. Only H...H pairs are
    affected, because two hydrogens never approach below about 2.0 A in a
    relaxed structure, whereas a hydrogen bond is an H...O or H...N contact at
    1.8 A or less and must be kept. This matters because the r**-12 term is so
    steep that a single overlapping pair at 1.3 A contributes hundreds of
    kcal/mol. Atom sets without an 'is_h' entry fall back to excluding any pair
    below the cutoff.
    """
    n_i = len(set_i['coords'])
    n_j = len(set_j['coords'])
    elec_i = np.zeros(n_i)
    vdw_i = np.zeros(n_i)
    elec_j = np.zeros(n_j)
    vdw_j = np.zeros(n_j)

    clashes = []
    for start in range(0, n_i, block):
        stop = min(start + block, n_i)
        r = pair_distances(set_i['coords'][start:stop], set_j['coords'])
        np.maximum(r, 1e-6, out=r)  # guard against superposed atoms

        if report_below:
            close_i, close_j = np.nonzero(r < report_below)
            for ci, cj in zip(close_i, close_j):
                clashes.append((start + int(ci), int(cj), float(r[ci, cj])))
        if clash_cutoff:
            if 'is_h' in set_i and 'is_h' in set_j:
                both_h = np.outer(set_i['is_h'][start:stop], set_j['is_h'])
                r = np.where(both_h & (r < clash_cutoff), np.inf, r)
            else:
                r = np.where(r < clash_cutoff, np.inf, r)

        elec = electrostatic_energy(set_i['charge'][start:stop], set_j['charge'], r)
        vdw = vdw_energy(set_i['eps'][start:stop], set_j['eps'],
                         set_i['sigma'][start:stop], set_j['sigma'], r)
        elec = np.nan_to_num(elec, nan=0.0, posinf=0.0, neginf=0.0)
        vdw = np.nan_to_num(vdw, nan=0.0, posinf=0.0, neginf=0.0)
        elec_i[start:stop] = elec.sum(axis=1)
        vdw_i[start:stop] = vdw.sum(axis=1)
        elec_j += elec.sum(axis=0)
        vdw_j += vdw.sum(axis=0)

    clashes.sort(key=lambda c: c[2])
    return elec_i.sum(), vdw_i.sum(), elec_i, vdw_i, elec_j, vdw_j, clashes

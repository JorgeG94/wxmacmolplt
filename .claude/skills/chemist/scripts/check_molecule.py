#!/usr/bin/env python3
"""A chemist's first look at a file through the macmolplt package.

Prints what the program read (energy, geometry, bonds, vibrations, orbitals)
with sanity checks a chemist would make, and flags anything suspicious with
"CHECK:". Needs the package: `python -m pip install .` from the repo root.

    python check_molecule.py <file> [--frame N] [--grid-points N] [--no-grid]
"""
import argparse
import sys

import numpy as np

import macmolplt

HARTREE_TO_EV = 27.211386
BOHR_IN_ANGSTROM = 0.529177
SYMBOLS = ["X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na",
           "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca"]
# Covalent radii in Angstrom (Cordero et al. 2008); others default to 1.2.
COVALENT = {1: 0.31, 3: 1.28, 4: 0.96, 5: 0.84, 6: 0.76, 7: 0.71, 8: 0.66,
            9: 0.57, 11: 1.66, 12: 1.41, 13: 1.21, 14: 1.11, 15: 1.07,
            16: 1.05, 17: 1.02, 35: 1.20, 53: 1.39}


def symbol(z):
    return SYMBOLS[z] if 0 <= z < len(SYMBOLS) else "Z%d" % z


def radius(z):
    return COVALENT.get(int(z), 1.2)


def is_linear(coords):
    if len(coords) < 3:
        return True
    centred = coords - coords.mean(axis=0)
    singular = np.linalg.svd(centred, compute_uv=False)
    return singular[1] < 1e-3 * max(singular[0], 1e-12)


def check_geometry(frame):
    z = frame.atomic_numbers
    xyz = frame.coordinates
    n = len(z)
    print("atoms: %d  (%s)" % (n, " ".join(symbol(int(a)) for a in z)))
    bonded = set()
    print("bonds (Angstrom):")
    for i, j in frame.bonds:
        i, j = int(i), int(j)
        bonded.add((min(i, j), max(i, j)))
        d = float(np.linalg.norm(xyz[i] - xyz[j]))
        expected = radius(z[i]) + radius(z[j])
        flag = ""
        if d > 1.35 * expected or d < 0.7 * expected:
            flag = "   CHECK: covalent radii suggest about %.2f" % expected
        print("  %s%d-%s%d  %.4f%s" % (symbol(int(z[i])), i + 1, symbol(int(z[j])), j + 1, d, flag))
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            expected = radius(z[i]) + radius(z[j])
            if (i, j) not in bonded and d < 1.1 * expected:
                print("  CHECK: %s%d and %s%d are %.3f apart but not bonded"
                      % (symbol(int(z[i])), i + 1, symbol(int(z[j])), j + 1, d))
            if d < 0.5:
                print("  CHECK: %s%d and %s%d overlap (%.3f)"
                      % (symbol(int(z[i])), i + 1, symbol(int(z[j])), j + 1, d))
    return n


def check_vibrations(frame, n):
    vib = frame.vibrations
    if vib is None:
        print("vibrations: none")
        return
    linear = is_linear(frame.coordinates)
    expected = 3 * n - (5 if linear else 6)
    labels = list(vib.frequency_labels)
    imaginary = [l for l in labels if "i" in l.lower()]
    real = [f for f, l in zip(vib.frequencies, labels) if "i" not in l.lower()]
    vibrational = [f for f in real if f > 50.0]
    print("vibrations: %d modes listed; %s molecule expects %d vibrational"
          % (vib.num_modes, "linear" if linear else "non-linear", expected))
    print("  frequencies (cm^-1): %s" % " ".join(labels))
    if imaginary:
        print("  imaginary: %s  (a transition state has exactly one)" % " ".join(imaginary))
    if len(vibrational) + len(imaginary) != expected:
        print("  CHECK: %d real modes above 50 cm^-1 plus %d imaginary, expected %d"
              % (len(vibrational), len(imaginary), expected))


def check_orbitals(mol, frame, frame_index, grid_points):
    if not frame.orbital_sets:
        print("orbitals: none")
        return
    for k, orbs in enumerate(frame.orbital_sets):
        e = np.asarray(orbs.energies)
        nocc = orbs.num_occupied_alpha
        print("orbital set %d: %r, %s, %d orbitals, %d basis functions, occupied alpha %d beta %d"
              % (k, orbs.label, orbs.wavefunction, orbs.num_alpha,
                 orbs.num_basis_functions, nocc, orbs.num_occupied_beta))
        if 0 < nocc <= len(e):
            homo = e[nocc - 1]
            line = "  HOMO %.4f Eh (%.2f eV)" % (homo, homo * HARTREE_TO_EV)
            if nocc < len(e):
                lumo = e[nocc]
                line += ", LUMO %.4f Eh (%.2f eV), gap %.2f eV" % (
                    lumo, lumo * HARTREE_TO_EV, (lumo - homo) * HARTREE_TO_EV)
            print(line)
            if homo > 0:
                print("  CHECK: positive HOMO energy (unbound electron, anion, or misread)")
        if len(e) > 1 and np.any(np.diff(e[:orbs.num_alpha]) < -1e-6):
            print("  CHECK: alpha orbital energies are not in ascending order")
    if grid_points <= 0 or not mol.has_basis:
        return
    orbs = frame.orbital_sets[0]
    # Closed-shell sets report only alpha occupations (beta is 0 for RHF).
    closed_shell = orbs.num_occupied_beta == 0 and str(orbs.wavefunction).endswith(".RHF")
    electrons = (2 * orbs.num_occupied_alpha if closed_shell
                 else orbs.num_occupied_alpha + orbs.num_occupied_beta)
    if electrons == 0:
        return
    try:
        grid = mol.total_density_grid(points=grid_points, frame=frame_index)
    except macmolplt.Error as error:
        print("total density: %s" % error)
        return
    volume = float(np.prod(grid.spacing)) / BOHR_IN_ANGSTROM ** 3
    integral = float(grid.values.sum()) * volume
    print("total density on a %s grid integrates to %.3f electrons (occupations say %d)"
          % ("x".join(str(s) for s in grid.shape), integral, electrons))
    if abs(integral - electrons) > 0.05 * electrons:
        print("  CHECK: off by more than 5% (coarse grid or box too small can explain a little)")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file")
    parser.add_argument("--frame", type=int, default=-1)
    parser.add_argument("--grid-points", type=int, default=30)
    parser.add_argument("--no-grid", action="store_true")
    args = parser.parse_args()

    try:
        mol = macmolplt.read(args.file)
    except macmolplt.Error as error:
        print("cannot read %s: %s" % (args.file, error))
        return 1
    index = args.frame if args.frame >= 0 else mol.num_frames + args.frame
    frame = mol.frame(index)
    print("file: %s  frames: %d  showing frame %d" % (args.file, mol.num_frames, index))
    print("energy: %.10f Eh" % frame.energy)
    if mol.num_frames > 1:
        energies = [f.energy for f in mol.frames]
        print("energy over frames: first %.8f  last %.8f  lowest %.8f (frame %d)"
              % (energies[0], energies[-1], min(energies), int(np.argmin(energies))))
    if frame.gradient_max is not None:
        print("gradient: max %.6f  rms %.6f (Eh/bohr)" % (frame.gradient_max, frame.gradient_rms))
        if frame.gradient_rms < 0 or frame.gradient_max < 0 or frame.gradient_rms > frame.gradient_max:
            print("  CHECK: impossible values (negative, or RMS above maximum): an unset field?")
    n = check_geometry(frame)
    check_vibrations(frame, n)
    check_orbitals(mol, frame, index, 0 if args.no_grid else args.grid_points)
    return 0


if __name__ == "__main__":
    sys.exit(main())

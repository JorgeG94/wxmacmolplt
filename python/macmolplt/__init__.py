"""Read quantum chemistry output files and compute orbital, density and
electrostatic potential grids, using the wxMacMolPlt core library.

    >>> import macmolplt
    >>> mol = macmolplt.read("water.log")
    >>> frame = mol.frame(-1)
    >>> frame.energy, frame.coordinates.shape
    >>> homo = frame.orbital_sets[0].num_occupied_alpha - 1
    >>> grid = mol.orbital_grid(homo, points=40)
    >>> grid.values.shape, grid.origin, grid.spacing

Units: Angstrom for coordinates and grids, Hartree for energies, cm^-1 for
vibrational frequencies.
"""

from pathlib import Path as _Path

from ._core import (Basis, EnergyType, Error, Frame, Grid, Molecule,
                    OrbitalSet, OrbitalType, Shell, Vibrations,
                    WavefunctionType, initialize)

__all__ = ["read", "Molecule", "Frame", "OrbitalSet", "Vibrations", "Basis",
           "Shell", "Grid", "Error", "EnergyType", "WavefunctionType",
           "OrbitalType", "initialize"]

# The readers use the app's default preferences (atom radii, masses, bonding
# rules); they are installed next to this file.
initialize(str(_Path(__file__).with_name("MacMolPlt.Prefs.xml")))


def read(path):
    """Read a file (GAMESS log/input/IRC/DRC/TRJ, Molden, Molekel, MOPAC,
    XYZ, PDB, MDL mol, CML or MolPlt). Raises macmolplt.Error on failure."""
    return Molecule.read(str(path))

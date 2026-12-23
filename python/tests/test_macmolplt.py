"""The Python bindings give the same results as the app: values are checked
against the golden dumps in tests/golden/expected."""

import os
import re
from pathlib import Path

import numpy as np
import pytest

import macmolplt

SOURCE = Path(os.environ.get("MMP_SOURCE_DIR", Path(__file__).resolve().parents[2]))
EXPECTED = SOURCE / "tests" / "golden" / "expected"
WATER = SOURCE / "samples" / "water.log"


def golden(name):
    return (EXPECTED / f"{name}.dump").read_text()


def golden_floats(text, key, start=0):
    """The numbers after 'key: N' (N of them, possibly over several lines)."""
    m = re.compile(rf"^\s*{re.escape(key)}: (\d+)", re.M).search(text, start)
    assert m, key
    count = int(m.group(1))
    return np.array(text[m.end():].split()[:count], dtype=float)


def golden_grid(text, name):
    m = re.search(rf"^grid {name}: points (\d+) (\d+) (\d+)$", text, re.M)
    assert m, name
    shape = tuple(int(g) for g in m.groups())
    block = text[m.end():]
    origin = np.array(re.search(r"origin: (\S+) (\S+) (\S+)", block).groups(), dtype=float)
    spacing = np.array(re.search(r"increments: (\S+) (\S+) (\S+)", block).groups(), dtype=float)
    values = golden_floats(text, "values", m.end()).reshape(shape)
    return origin, spacing, values


@pytest.fixture(scope="module")
def water():
    return macmolplt.read(WATER)


def test_water_frame(water):
    text = golden("water.log")
    assert len(water) == 1
    frame = water.frame(0)
    assert frame.energy == pytest.approx(float(re.search(r"^energy: (\S+)", text, re.M).group(1)), abs=1e-12)
    atoms = re.search(r"^atoms: (\d+)\n((?:  .*\n)+)", text, re.M)
    rows = np.array([line.split() for line in atoms.group(2).splitlines()], dtype=float)
    np.testing.assert_array_equal(frame.atomic_numbers, rows[:, 0].astype(int))
    np.testing.assert_allclose(frame.coordinates, rows[:, 1:], rtol=0, atol=1e-6)
    assert frame.bonds.shape == (int(re.search(r"^bonds: (\d+)", text, re.M).group(1)), 2)


def test_water_orbitals(water):
    text = golden("water.log")
    orbs = water.frame(0).orbital_sets[0]
    np.testing.assert_allclose(orbs.energies, golden_floats(text, "energy_alpha"), rtol=1e-6)
    np.testing.assert_allclose(orbs.coefficients.ravel(), golden_floats(text, "vectors_alpha"),
                               rtol=1e-6, atol=1e-9)
    assert orbs.coefficients.shape == (orbs.num_alpha, orbs.num_basis_functions)
    assert water.basis.num_functions == orbs.num_basis_functions


def test_water_vibrations(water):
    vib = water.frame(0).vibrations
    assert vib is not None
    assert vib.normal_modes.shape == (vib.num_modes, 3, 3)
    assert len(vib.frequencies) == vib.num_modes


@pytest.mark.parametrize("name", ["homo", "total_density", "mep"])
def test_water_grids(water, name):
    origin, spacing, expected = golden_grid(golden("water.log"), name)
    points = 12  # what the golden dumps use (kGridPoints in GoldenDump.cpp)
    if name == "homo":
        grid = water.orbital_grid(water.frame(0).orbital_sets[0].num_occupied_alpha - 1, points=points)
    elif name == "total_density":
        grid = water.total_density_grid(points=points)
    else:
        grid = water.mep_grid(points=points)
    assert grid.values.shape == expected.shape
    np.testing.assert_allclose(grid.origin, origin, rtol=1e-6)
    np.testing.assert_allclose(grid.spacing, spacing, rtol=1e-6)
    np.testing.assert_allclose(grid.values, expected, rtol=1e-4, atol=1e-5)


def test_types(water):
    text = golden("water.log")
    frame = water.frame(0)
    expected = [(int(t), float(v)) for t, v in
                re.findall(r"^energy_value: type (\d+) value (\S+)", text, re.M)]
    assert [(int(t), v) for t, v in frame.energies] == pytest.approx(expected)
    assert all(isinstance(t, macmolplt.EnergyType) for t, _ in frame.energies)
    m = re.search(r"^orbital_set 0: .* wavefunction (\d+) type (\d+)", text, re.M)
    orbs = frame.orbital_sets[0]
    assert orbs.wavefunction == macmolplt.WavefunctionType(int(m.group(1)))
    assert orbs.orbital_type == macmolplt.OrbitalType(int(m.group(2)))
    assert macmolplt.EnergyType.CCSD_T == 11


def test_gradient_summary_is_derived_or_none():
    gamess = SOURCE / "tests/golden/inputs/gamess"
    # Printed by GAMESS (MAXIMUM GRADIENT / RMS GRADIENT lines).
    f = macmolplt.read(gamess / "exam02.log").frame(0)
    assert f.gradient_rms == pytest.approx(0.027589766, rel=1e-6)
    assert f.gradient_max == pytest.approx(0.057578167, rel=1e-6)
    # Hessian runs print only the vectors: RMS over all 3N components and the
    # largest absolute component, never the unset defaults (-1, 0).
    for path, rms, maximum in [
        (gamess / "exam10.log", 1.1909333e-7, 2.52e-7),
        (gamess / "exam18.log", 9.4686e-8, 1.64e-7),
        (WATER, 1.1909333e-7, 2.52e-7),  # GAMESS 2006 table without a units line
    ]:
        f = macmolplt.read(path).frame(-1)
        assert f.gradient is not None
        assert f.gradient_rms == pytest.approx(rms, rel=1e-6)
        assert f.gradient_max == pytest.approx(maximum, rel=1e-6)
        assert f.gradient_rms >= 0.0 and f.gradient_max >= f.gradient_rms
    # No gradient at all: everything is None.
    f = macmolplt.read(SOURCE / "tests/golden/inputs/ethanol.pdb").frame(0)
    assert f.gradient is None and f.gradient_rms is None and f.gradient_max is None


def test_multi_frame_xyz():
    mol = macmolplt.read(SOURCE / "tests/golden/inputs/ethanol_2frames.xyz")
    assert mol.num_frames == 2
    assert [f.num_atoms for f in mol.frames] == [9, 9]
    assert not mol.has_basis and mol.basis is None


def test_long_orbital_labels(tmp_path):
    labels = ["O1-H2_sigma", "x" * 40]
    text = "[Molden Format]\n[Atoms] Angs\nH 1 1 0.0 0.0 0.0\n[GTO]\n1 0\n p 1 1.00\n 0.8 1.0\n\n[MO]\n"
    for label in labels:
        text += f" Sym= {label}\n Ene= -1.0\n Spin= Alpha\n Occup= 1.0\n1 1.0\n2 0.0\n3 0.0\n"
    path = tmp_path / "labels.molden"
    path.write_text(text)
    orbs = macmolplt.read(path).frame(0).orbital_sets[0]
    assert list(orbs.symmetries) == ["O1-H2_sigma", "x" * 31]


def test_errors():
    with pytest.raises(macmolplt.Error, match="unable to read"):
        macmolplt.read(SOURCE / "tests/golden/inputs/molplt_no_atoms.txt")
    with pytest.raises(macmolplt.Error):
        macmolplt.read(SOURCE / "does-not-exist.log")
    mol = macmolplt.read(SOURCE / "tests/golden/inputs/ethanol.pdb")
    with pytest.raises(macmolplt.Error):
        mol.total_density_grid()
    with pytest.raises(macmolplt.Error):
        mol.frame(5)

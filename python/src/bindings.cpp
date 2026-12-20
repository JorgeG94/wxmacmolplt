// Python bindings for libmacmolplt (see src/core/api/MacMolPlt.h).

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/unique_ptr.h>

#include "MacMolPlt.h"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

namespace {

/// A NumPy array (owning a copy of v) with the given shape. Returned as a
/// finished Python object, since the array owns its data rather than
/// pointing into the C++ object it came from.
template <class Out, class In>
nb::object Array(const std::vector<In> & v, std::vector<size_t> shape) {
	Out * data = new Out[v.size() ? v.size() : 1];
	std::copy(v.begin(), v.end(), data);
	nb::capsule owner(data, [](void * p) noexcept { delete[] static_cast<Out *>(p); });
	return nb::cast(nb::ndarray<nb::numpy, Out>(data, shape.size(), shape.data(), owner),
					nb::rv_policy::take_ownership);
}

template <class In>
nb::object Doubles(const std::vector<In> & v) { return Array<double>(v, {v.size()}); }

/// rows x (size / rows) matrix of doubles, or None if v is empty.
nb::object Matrix(const std::vector<double> & v, size_t rows) {
	if (v.empty() || rows == 0) return nb::none();
	return Array<double>(v, {rows, v.size() / rows});
}

}  // namespace

NB_MODULE(_core, m) {
	m.doc() = "libmacmolplt: read quantum chemistry output files (GAMESS, Molden, "
			  "XYZ, PDB, ...) and compute orbital, density and MEP grids.";

	nb::exception<mmp::Error>(m, "Error");

	nb::enum_<mmp::EnergyType>(m, "EnergyType", nb::is_arithmetic(), "Kind of energy. PT2/PT4 are MP2/MP4; CCSD_T is CCSD(T).")
		.value("PLAIN", mmp::EnergyType::Plain)
		.value("RHF", mmp::EnergyType::RHF)
		.value("UHF", mmp::EnergyType::UHF)
		.value("ROHF", mmp::EnergyType::ROHF)
		.value("DFT", mmp::EnergyType::DFT)
		.value("PT2", mmp::EnergyType::PT2)
		.value("PT4", mmp::EnergyType::PT4)
		.value("GVB", mmp::EnergyType::GVB)
		.value("MCSCF", mmp::EnergyType::MCSCF)
		.value("MRMP2", mmp::EnergyType::MRMP2)
		.value("CCSD", mmp::EnergyType::CCSD)
		.value("CCSD_T", mmp::EnergyType::CCSD_T)
		.value("CI", mmp::EnergyType::CI)
		.value("G3MP2", mmp::EnergyType::G3MP2)
		.value("KINETIC", mmp::EnergyType::Kinetic)
		.value("TRANSLATIONAL_KE", mmp::EnergyType::TranslationalKE)
		.value("ROTATIONAL_KE", mmp::EnergyType::RotationalKE)
		.value("POTENTIAL", mmp::EnergyType::Potential);

	nb::enum_<mmp::WavefunctionType>(m, "WavefunctionType", nb::is_arithmetic(), "The wavefunction an orbital set comes from.")
		.value("UNKNOWN", mmp::WavefunctionType::Unknown)
		.value("RHF", mmp::WavefunctionType::RHF)
		.value("UHF", mmp::WavefunctionType::UHF)
		.value("ROHF", mmp::WavefunctionType::ROHF)
		.value("GVB", mmp::WavefunctionType::GVB)
		.value("MCSCF", mmp::WavefunctionType::MCSCF)
		.value("CI", mmp::WavefunctionType::CI)
		.value("RHFMP2", mmp::WavefunctionType::RHFMP2)
		.value("TDDFT", mmp::WavefunctionType::TDDFT)
		.value("EOM_CC", mmp::WavefunctionType::EOM_CC);

	nb::enum_<mmp::OrbitalType>(m, "OrbitalType", nb::is_arithmetic(), "What kind of orbitals a set holds.")
		.value("UNKNOWN", mmp::OrbitalType::Unknown)
		.value("OPTIMIZED", mmp::OrbitalType::Optimized)
		.value("NATURAL", mmp::OrbitalType::Natural)
		.value("LOCALIZED", mmp::OrbitalType::Localized)
		.value("RUEDENBERG_LOCALIZED", mmp::OrbitalType::RuedenbergLocalized)
		.value("BOYS_LOCALIZED", mmp::OrbitalType::BoysLocalized)
		.value("ORIENTED_LOCALIZED", mmp::OrbitalType::OrientedLocalized)
		.value("GUESS", mmp::OrbitalType::Guess)
		.value("DIABATIC_MOLECULAR", mmp::OrbitalType::DiabaticMolecular)
		.value("NON_ORTHOGONAL_SVD_LOCALIZED", mmp::OrbitalType::NonOrthogonalSVDLocalized)
		.value("PPA_SVD_LOCALIZED", mmp::OrbitalType::PPASVDLocalized)
		.value("SVD_EXTERNAL_LOCALIZED", mmp::OrbitalType::SVDExternalLocalized)
		.value("SPLIT_QA_EXTERNAL_LOCALIZED", mmp::OrbitalType::SplitQAExternalLocalized)
		.value("ORDERED_EXTERNAL_LOCALIZED", mmp::OrbitalType::OrderedExternalLocalized)
		.value("VB2000_VB", mmp::OrbitalType::VB2000VB)
		.value("VB2000_INITIAL", mmp::OrbitalType::VB2000Initial)
		.value("VB2000_LOCALIZED_MOLECULAR", mmp::OrbitalType::VB2000LocalizedMolecular)
		.value("VB2000_MOLECULAR", mmp::OrbitalType::VB2000Molecular);

	m.def("initialize", &mmp::Initialize, "default_preferences_file"_a,
		  "Load default preferences (atom radii, masses, bonding) from MacMolPlt.Prefs.xml.");

	nb::class_<mmp::Grid>(m, "Grid", "Values on a regular 3D grid (Angstrom).")
		.def_prop_ro("values", [](const mmp::Grid & g) {
			return Array<double>(g.values, {(size_t) g.nx, (size_t) g.ny, (size_t) g.nz}); },
			"Grid values, shape (nx, ny, nz).")
		.def_prop_ro("origin", [](const mmp::Grid & g) {
			return Doubles(std::vector<double>(g.origin, g.origin + 3)); })
		.def_prop_ro("spacing", [](const mmp::Grid & g) {
			return Doubles(std::vector<double>(g.spacing, g.spacing + 3)); })
		.def_ro("min", &mmp::Grid::min)
		.def_ro("max", &mmp::Grid::max)
		.def_prop_ro("shape", [](const mmp::Grid & g) { return nb::make_tuple(g.nx, g.ny, g.nz); });

	nb::class_<mmp::OrbitalSet>(m, "OrbitalSet")
		.def_ro("label", &mmp::OrbitalSet::label)
		.def_ro("wavefunction", &mmp::OrbitalSet::wavefunction)
		.def_ro("orbital_type", &mmp::OrbitalSet::orbital_type)
		.def_ro("num_alpha", &mmp::OrbitalSet::num_alpha)
		.def_ro("num_beta", &mmp::OrbitalSet::num_beta)
		.def_ro("num_occupied_alpha", &mmp::OrbitalSet::num_occupied_alpha)
		.def_ro("num_occupied_beta", &mmp::OrbitalSet::num_occupied_beta)
		.def_ro("num_basis_functions", &mmp::OrbitalSet::num_basis_functions)
		.def_prop_ro("energies", [](const mmp::OrbitalSet & o) { return Doubles(o.energies_alpha); },
					 "Alpha (or restricted) orbital energies, Hartree.")
		.def_prop_ro("energies_beta", [](const mmp::OrbitalSet & o) -> nb::object {
			return o.energies_beta.empty() ? nb::none() : (Doubles(o.energies_beta)); })
		.def_prop_ro("occupations", [](const mmp::OrbitalSet & o) -> nb::object {
			return o.occupations_alpha.empty() ? nb::none() : (Doubles(o.occupations_alpha)); })
		.def_prop_ro("occupations_beta", [](const mmp::OrbitalSet & o) -> nb::object {
			return o.occupations_beta.empty() ? nb::none() : (Doubles(o.occupations_beta)); })
		.def_ro("symmetries", &mmp::OrbitalSet::symmetry_alpha)
		.def_ro("symmetries_beta", &mmp::OrbitalSet::symmetry_beta)
		.def_prop_ro("coefficients", [](const mmp::OrbitalSet & o) {
			return Matrix(o.coefficients_alpha, (size_t) o.num_alpha); },
			"MO coefficients, shape (orbitals, basis functions), or None.")
		.def_prop_ro("coefficients_beta", [](const mmp::OrbitalSet & o) {
			return Matrix(o.coefficients_beta, (size_t) o.num_beta); });

	nb::class_<mmp::Vibrations>(m, "Vibrations")
		.def_ro("num_modes", &mmp::Vibrations::num_modes)
		.def_prop_ro("frequencies", [](const mmp::Vibrations & v) { return Doubles(v.frequencies); },
					 "cm^-1; imaginary frequencies are negative.")
		.def_ro("frequency_labels", &mmp::Vibrations::frequency_labels)
		.def_ro("symmetry", &mmp::Vibrations::symmetry)
		.def_prop_ro("intensities", [](const mmp::Vibrations & v) { return Doubles(v.intensities); })
		.def_prop_ro("reduced_mass", [](const mmp::Vibrations & v) { return Doubles(v.reduced_mass); })
		.def_prop_ro("raman_intensity", [](const mmp::Vibrations & v) { return Doubles(v.raman_intensity); })
		.def_prop_ro("depolarization", [](const mmp::Vibrations & v) { return Doubles(v.depolarization); })
		.def_prop_ro("normal_modes", [](const mmp::Vibrations & v) -> nb::object {
			if (v.normal_modes.empty() || v.num_modes == 0) return nb::none();
			size_t atoms = v.normal_modes.size() / 3 / (size_t) v.num_modes;
			return (Array<double>(v.normal_modes, {(size_t) v.num_modes, atoms, 3})); },
			"Displacements, shape (modes, atoms, 3).");

	nb::class_<mmp::Frame>(m, "Frame")
		.def_ro("energy", &mmp::Frame::energy, "Hartree.")
		.def_prop_ro("energies", [](const mmp::Frame & f) {
			nb::list out;
			for (const auto & e : f.energies) out.append(nb::make_tuple(e.type, e.value));
			return out; }, "All energies read for this frame, as (type, value).")
		.def_ro("time", &mmp::Frame::time)
		.def_ro("irc_point", &mmp::Frame::irc_point)
		.def_prop_ro("num_atoms", [](const mmp::Frame & f) { return f.atomic_numbers.size(); })
		.def_prop_ro("atomic_numbers", [](const mmp::Frame & f) {
			return Array<int32_t>(f.atomic_numbers, {f.atomic_numbers.size()}); })
		.def_prop_ro("coordinates", [](const mmp::Frame & f) {
			return Array<double>(f.coordinates, {f.coordinates.size() / 3, 3}); },
			"Shape (atoms, 3), Angstrom.")
		.def_prop_ro("bonds", [](const mmp::Frame & f) {
			return Array<int64_t>(f.bonds, {f.bonds.size() / 2, 2}); },
			"Atom index pairs, shape (bonds, 2).")
		.def_prop_ro("bond_orders", [](const mmp::Frame & f) {
			return Array<int32_t>(f.bond_orders, {f.bond_orders.size()}); })
		.def_prop_ro("gradient", [](const mmp::Frame & f) -> nb::object {
			if (f.gradient.empty()) return nb::none();
			return (Array<double>(f.gradient, {f.gradient.size() / 3, 3})); })
		.def_prop_ro("gradient_rms", [](const mmp::Frame & f) -> nb::object {
			return f.gradient_rms ? nb::cast(*f.gradient_rms) : nb::none(); })
		.def_prop_ro("gradient_max", [](const mmp::Frame & f) -> nb::object {
			return f.gradient_max ? nb::cast(*f.gradient_max) : nb::none(); })
		.def_prop_ro("vibrations", [](const mmp::Frame & f) -> nb::object {
			return f.has_vibrations ? nb::cast(f.vibrations) : nb::none(); })
		.def_ro("orbital_sets", &mmp::Frame::orbital_sets);

	nb::class_<mmp::Shell>(m, "Shell")
		.def_ro("type", &mmp::Shell::type, "0 = S, 1 = P, 2 = D, ...")
		.def_prop_ro("exponents", [](const mmp::Shell & s) { return Doubles(s.exponents); })
		.def_prop_ro("coefficients", [](const mmp::Shell & s) { return Doubles(s.coefficients); });

	nb::class_<mmp::Basis>(m, "Basis")
		.def_ro("shells", &mmp::Basis::shells)
		.def_ro("num_functions", &mmp::Basis::num_functions)
		.def_ro("num_functions_spherical", &mmp::Basis::num_functions_spherical)
		.def_prop_ro("shell_ranges", [](const mmp::Basis & b) {
			return Array<int64_t>(b.shell_ranges, {b.shell_ranges.size() / 2, 2}); },
			"Per atom: first and last shell index.")
		.def_prop_ro("nuclear_charges", [](const mmp::Basis & b) {
			return Array<int64_t>(b.nuclear_charges, {b.nuclear_charges.size()}); });

	nb::class_<mmp::Molecule>(m, "Molecule")
		.def_static("read", &mmp::Molecule::Read, "path"_a)
		.def_prop_ro("num_frames", &mmp::Molecule::NumFrames)
		.def("__len__", &mmp::Molecule::NumFrames)
		.def("frame", [](const mmp::Molecule & mol, long index) {
			if (index < 0) index += mol.NumFrames();
			return mol.GetFrame(index); }, "index"_a,
			"Frame data; negative indices count from the end.")
		.def_prop_ro("frames", [](const mmp::Molecule & mol) {
			std::vector<mmp::Frame> out;
			for (long i = 0; i < mol.NumFrames(); i++) out.push_back(mol.GetFrame(i));
			return out; })
		.def_prop_ro("has_basis", &mmp::Molecule::HasBasis)
		.def_prop_ro("basis", [](const mmp::Molecule & mol) -> nb::object {
			return mol.HasBasis() ? nb::cast(mol.GetBasis()) : nb::none(); })
		.def("orbital_grid", [](mmp::Molecule & mol, long orbital, long points, long frame,
								 long orbital_set, bool beta) {
			if (frame < 0) frame += mol.NumFrames();
			nb::gil_scoped_release release;
			return mol.OrbitalGrid(frame, orbital_set, orbital, points, beta); },
			"orbital"_a, "points"_a = 40, "frame"_a = -1, "orbital_set"_a = 0, "beta"_a = false,
			"Molecular orbital (0-based index) on a 3D grid around the molecule. points sets the "
			"grid density: the box fits the molecule, so the number of points per side varies "
			"around it (12 gives 10 x 14 x 10 for water).")
		.def("total_density_grid", [](mmp::Molecule & mol, long points, long frame) {
			if (frame < 0) frame += mol.NumFrames();
			nb::gil_scoped_release release;
			return mol.TotalDensityGrid(frame, points); },
			"points"_a = 40, "frame"_a = -1)
		.def("mep_grid", [](mmp::Molecule & mol, long points, long frame) {
			if (frame < 0) frame += mol.NumFrames();
			nb::gil_scoped_release release;
			return mol.MEPGrid(frame, points); },
			"points"_a = 40, "frame"_a = -1,
			"Molecular electrostatic potential on a 3D grid (see orbital_grid for points).");
}

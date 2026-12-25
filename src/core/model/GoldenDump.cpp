#include "Globals.h"
#include "GoldenDump.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BasisSet.h"
#include "Gradient.h"
#include "SurfaceTypes.h"
#include "Progress.h"
#include "Prefs.h"
#include "InputData.h"

#include <cstdio>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <system_error>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {

// Grids are only computed for small basis sets so the test suite stays fast.
const long kMaxGridBasisFunctions = 300;
const long kGridPoints = 12;

/// Creates an empty file with a name no other process or call can have, in the
/// temp directory, and returns its path (empty on failure). Parallel test runs
/// start many processes with identical allocator behaviour, so neither a
/// counter nor an address is unique; the process id, a random value and the
/// exclusive create ("x") are.
std::filesystem::path CreateUniqueTempFile() {
	std::error_code ec;
	const std::filesystem::path dir = std::filesystem::temp_directory_path(ec);
	if (ec) return std::filesystem::path();
#ifdef _WIN32
	const long pid = static_cast<long>(_getpid());
#else
	const long pid = static_cast<long>(getpid());
#endif
	std::random_device random;
	for (int attempt = 0; attempt < 100; attempt++) {
		std::filesystem::path path = dir / ("mmp_golden_" + std::to_string(pid) + "_" +
											std::to_string(random()) + ".inp");
		FILE * created = fopen(path.string().c_str(), "wbx");
		if (created) {
			fclose(created);
			return path;
		}
	}
	return std::filesystem::path();
}

void PrintFloats(FILE * out, const char * key, const float * v, long n) {
	fprintf(out, "%s: %ld", key, n);
	for (long i = 0; i < n; i++) fprintf(out, "%s%.9g", (i % 8) ? " " : "\n  ", v[i]);
	fprintf(out, "\n");
}

template <class T>
void PrintFloatVector(FILE * out, const char * key, const std::vector<T> & v) {
	fprintf(out, "%s: %ld", key, (long) v.size());
	for (size_t i = 0; i < v.size(); i++) fprintf(out, "%s%.9g", (i % 8) ? " " : "\n  ", (double) v[i]);
	fprintf(out, "\n");
}

void PrintLabels(FILE * out, const char * key, const std::vector<std::string> & labels, long n) {
	fprintf(out, "%s:", key);
	if (labels.empty()) {
		fprintf(out, " none\n");
		return;
	}
	for (long i = 0; i < n; i++) {
		fprintf(out, " ");
		for (char ch : labels[i]) fputc(ch == ' ' ? '_' : ch, out);
	}
	fprintf(out, "\n");
}

void DumpBasis(FILE * out, BasisSet * basis) {
	if (!basis) {
		fprintf(out, "basis: none\n");
		return;
	}
	fprintf(out, "basis: shells %ld funcs_cartesian %ld funcs_spherical %ld\n",
			basis->GetNumShells(), basis->GetNumBasisFuncs(false), basis->GetNumBasisFuncs(true));
	for (size_t i = 0; i < basis->Shells.size(); i++) {
		const BasisShell & s = basis->Shells[i];
		fprintf(out, "shell %ld: type %d prims %d\n", (long) i, s.ShellType, s.NumPrims);
		PrintFloatVector(out, "  exponents", s.Exponent);
		PrintFloatVector(out, "  norm_coefs", s.NormCoef);
		PrintFloatVector(out, "  input_coefs", s.InputCoef);
	}
	fprintf(out, "basis_map: %ld", (long) basis->BasisMap.size());
	for (size_t i = 0; i < basis->BasisMap.size(); i++) fprintf(out, " %ld", basis->BasisMap[i]);
	fprintf(out, "\n");
	fprintf(out, "nuclear_charge: %ld", (long) basis->NuclearCharge.size());
	for (size_t i = 0; i < basis->NuclearCharge.size(); i++) fprintf(out, " %ld", basis->NuclearCharge[i]);
	fprintf(out, "\n");
}

void DumpOrbitals(FILE * out, const OrbitalRec * o, long index) {
	fprintf(out, "orbital_set %ld: label \"%s\" wavefunction %d type %d\n", index, o->Label.c_str(),
			EnumValue(o->BaseWavefunction), EnumValue(o->OrbitalType));
	fprintf(out, "  counts: alpha %ld beta %ld occ_alpha %ld occ_beta %ld basis %ld offset %ld\n",
			o->NumAlphaOrbs, o->NumBetaOrbs, o->NumOccupiedAlphaOrbs, o->NumOccupiedBetaOrbs,
			o->NumBasisFunctions, o->StartingOffset);
	if (!o->Energy.empty()) PrintFloats(out, "  energy_alpha", o->Energy.data(), o->NumAlphaOrbs);
	if (!o->EnergyB.empty()) PrintFloats(out, "  energy_beta", o->EnergyB.data(), o->NumBetaOrbs);
	if (!o->OrbOccupation.empty()) PrintFloats(out, "  occupation_alpha", o->OrbOccupation.data(), o->NumAlphaOrbs);
	if (!o->OrbOccupationB.empty()) PrintFloats(out, "  occupation_beta", o->OrbOccupationB.data(), o->NumBetaOrbs);
	PrintLabels(out, "  symmetry_alpha", o->SymType, o->NumAlphaOrbs);
	if (!o->SymTypeB.empty()) PrintLabels(out, "  symmetry_beta", o->SymTypeB, o->NumBetaOrbs);
	if (!o->Vectors.empty()) PrintFloats(out, "  vectors_alpha", o->Vectors.data(), o->NumAlphaOrbs * o->NumBasisFunctions);
	if (!o->VectorsB.empty()) PrintFloats(out, "  vectors_beta", o->VectorsB.data(), o->NumBetaOrbs * o->NumBasisFunctions);
}

/// Nothing for a frame without them, so the dumps of the other programs' files do not change.
void DumpSpectra(FILE * out, const mmp::SpectrumData & spectra) {
	if (!spectra.states.empty()) {
		fprintf(out, "excited_states: %ld\n", (long)spectra.states.size());
		for (const mmp::ElectronicState & state : spectra.states)
			fprintf(out, "  %ld %s %.9g %.9g\n", state.number,
					state.spin.empty() ? "-" : state.spin.c_str(), state.energyEv,
					state.oscillatorStrength);
	}
	if (!spectra.shieldings.empty()) {
		fprintf(out, "nmr_shieldings: %ld\n", (long)spectra.shieldings.size());
		for (const mmp::NmrShielding & shielding : spectra.shieldings)
			fprintf(out, "  %.9g %.9g\n", shielding.isotropic, shielding.anisotropy);
	}
	if (!spectra.isotopes.empty()) {
		fprintf(out, "nmr_isotopes:");
		for (const std::string & isotope : spectra.isotopes)
			fprintf(out, " %s", isotope.empty() ? "-" : isotope.c_str());
		fprintf(out, "\n");
	}
	if (!spectra.couplings.empty()) {
		// couplings.size() is atoms squared (SpectrumData::FitsAtoms); one row per atom.
		size_t atoms = 0;
		while (atoms * atoms < spectra.couplings.size()) atoms++;
		fprintf(out, "nmr_couplings: %ld\n", (long)atoms);
		for (size_t i = 0; i < spectra.couplings.size(); i++)
			fprintf(out, "%s%.9g%s", i % atoms ? " " : "  ", spectra.couplings[i],
					i % atoms == atoms - 1 ? "\n" : "");
	}
}

/// Nothing for a frame without fragments, for the same reason.
void DumpFragments(FILE * out, const mmp::Fragmentation & fragmentation,
				   const std::vector<mpAtom> & atoms) {
	if (fragmentation.Empty()) return;
	fprintf(out, "fragments: %ld caps %s\n", (long)fragmentation.fragments.size(),
			fragmentation.hydrogenCaps ? "hydrogen" : "none");
	for (const mmp::Fragment & fragment : fragmentation.fragments) {
		std::vector<int> elements;
		for (long atom : fragment.atoms) elements.push_back(atoms[atom].GetType());
		fprintf(out, "  charge %ld multiplicity %ld formula %s atoms", fragment.charge,
				fragment.multiplicity, mmp::HillFormula(elements).c_str());
		for (long atom : fragment.atoms) fprintf(out, " %ld", atom);
		fprintf(out, "\n");
	}
	fprintf(out, "listed_bonds: %ld\n", (long)fragmentation.listedBonds.size());
	for (const mmp::AtomPair & bond : fragmentation.listedBonds)
		fprintf(out, "  %ld %ld\n", bond.first, bond.second);
}

}  // namespace

void GoldenDump::DumpGrid(FILE * out, const char * name, Surf3DBase * surf) {
	fprintf(out, "grid %s:", name);
	if (surf->Grid.empty()) {
		fprintf(out, " none\n");
		return;
	}
	fprintf(out, " points %ld %ld %ld\n", surf->NumXGridPoints, surf->NumYGridPoints, surf->NumZGridPoints);
	fprintf(out, "  origin: %.9g %.9g %.9g\n", surf->Origin.x, surf->Origin.y, surf->Origin.z);
	fprintf(out, "  increments: %.9g %.9g %.9g\n", surf->XGridInc, surf->YGridInc, surf->ZGridInc);
	fprintf(out, "  range: %.9g %.9g\n", surf->GridMin, surf->GridMax);
	PrintFloats(out, "  values", surf->Grid.data(),
				surf->NumXGridPoints * surf->NumYGridPoints * surf->NumZGridPoints);

	std::unique_ptr<Progress> progress(new Progress);
	surf->Contour3DGrid(progress.get());
	fprintf(out, "  contour: value %.9g vertices %ld triangles_pos %ld triangles_neg %ld\n",
			surf->ContourValue, surf->NumVertices, surf->NumPosContourTriangles,
			surf->NumNegContourTriangles);
}

void GoldenDump::DumpGrids(FILE * out, MoleculeData * data, WinPrefs * prefs) {
	Frame * frame = data->GetCurrentFramePtr();
	BasisSet * basis = data->GetBasisSet();
	if (!basis || frame->Orbs.empty()) {
		fprintf(out, "grids: none\n");
		return;
	}
	if (basis->GetNumBasisFuncs(false) > kMaxGridBasisFunctions) {
		fprintf(out, "grids: skipped (more than %ld basis functions)\n", kMaxGridBasisFunctions);
		return;
	}

	// HOMO and LUMO of the first orbital set.
	const OrbitalRec * orbs = frame->Orbs[0].get();
	const long homo = orbs->NumOccupiedAlphaOrbs - 1;
	const long targets[2] = {homo, homo + 1};
	const char * names[2] = {"homo", "lumo"};
	for (int i = 0; i < 2; i++) {
		if (targets[i] < 0 || targets[i] >= orbs->NumAlphaOrbs || orbs->Vectors.empty()) continue;
		Orb3DSurface surf(prefs);
		surf.SetNumGridPoints(kGridPoints);
		surf.SetTargetSet(0);
		surf.SetTargetOrb(targets[i]);
		std::unique_ptr<Progress> progress(new Progress);
		surf.CalculateMOGrid(data, progress.get());
		DumpGrid(out, names[i], &surf);
	}

	if (data->TotalDensityPossible()) {
		TEDensity3DSurface surf(prefs);
		surf.SetNumGridPoints(kGridPoints);
		std::unique_ptr<Progress> progress(new Progress);
		surf.CalculateMOGrid(data, progress.get());
		DumpGrid(out, "total_density", &surf);
	}

	if (data->MEPCalculationPossible()) {
		MEP3DSurface surf(prefs);
		surf.SetNumGridPoints(kGridPoints);
		std::unique_ptr<Progress> progress(new Progress);
		surf.CalculateMEPGrid(data, progress.get());
		DumpGrid(out, "mep", &surf);
	}
}

void GoldenDump::DumpGAMESSInput(FILE * out, MoleculeData * data, WinPrefs * prefs) {
	if (!data->InputOptions) {
		fprintf(out, "gamess_input: none\n");
		return;
	}
	// The deck writer takes a path, so go through a file in the temp directory.
	const std::filesystem::path path = CreateUniqueTempFile();
	std::error_code ec;
	if (path.empty() || !data->InputOptions->WriteInputFile(path.string(), data, prefs)) {
		if (!path.empty()) std::filesystem::remove(path, ec);
		fprintf(out, "gamess_input: failed\n");
		return;
	}
	fprintf(out, "gamess_input:\n");
	FILE * in = fopen(path.string().c_str(), "rb");
	if (in) {
		char line[1024];
		bool first = true;
		while (fgets(line, sizeof(line), in)) {
			// The first line names the program version; leave it out.
			if (first) { first = false; continue; }
			fprintf(out, "  | %s", line);
		}
		fclose(in);
	}
	std::filesystem::remove(path, ec);
}

void GoldenDump::Write(FILE * out, long openResult, MoleculeData * data, WinPrefs * prefs) {
	fprintf(out, "golden_dump_version: %d\n", kGoldenDumpVersion);
	fprintf(out, "open_result: %ld\n", openResult);
	if (openResult <= 0 || !data) return;

	fprintf(out, "num_frames: %ld\n", data->GetNumFrames());
	DumpBasis(out, data->GetBasisSet());

	for (long iframe = 0; iframe < data->GetNumFrames(); iframe++) {
		Frame * frame = data->GetFrame(iframe);
		fprintf(out, "\nframe %ld:\n", iframe);
		fprintf(out, "energy: %.15g\n", frame->Energy);
		for (size_t i = 0; i < frame->Energies.size(); i++) {
			fprintf(out, "energy_value: type %d value %.15g\n",
					(int) frame->Energies[i].type, frame->Energies[i].value);
		}
		fprintf(out, "time: %.9g irc_point: %ld\n", frame->time, frame->IRCPt);

		fprintf(out, "atoms: %ld\n", frame->GetNumAtoms());
		for (long i = 0; i < frame->GetNumAtoms(); i++) {
			const mpAtom & a = frame->Atoms[i];
			fprintf(out, "  %d %.9g %.9g %.9g\n", (int) a.GetType(),
					a.Position.x, a.Position.y, a.Position.z);
		}
		fprintf(out, "bonds: %ld\n", frame->GetNumBonds());
		for (long i = 0; i < frame->GetNumBonds(); i++) {
			const Bond & b = frame->Bonds[i];
			fprintf(out, "  %ld %ld %d\n", b.Atom1, b.Atom2, (int) b.Order);
		}

		if (frame->Gradient) {
			// "n/a" when neither the file nor the vectors give the value.
			char rms[32] = "n/a", maximum[32] = "n/a";
			if (frame->Gradient->HasRMS())
				snprintf(rms, sizeof rms, "%.9g", frame->Gradient->GetRMS());
			if (frame->Gradient->HasMaximum())
				snprintf(maximum, sizeof maximum, "%.9g", frame->Gradient->GetMaximum());
			fprintf(out, "gradient: rms %s max %s\n", rms, maximum);
			if (frame->Gradient->GradientVectorAvailable(frame->GetNumAtoms())) {
				for (long i = 0; i < frame->GetNumAtoms(); i++) {
					CPoint3D g;
					frame->Gradient->RetrieveAtomGradient(i, g);
					fprintf(out, "  %.9g %.9g %.9g\n", g.x, g.y, g.z);
				}
			}
		}

		if (frame->Vibs) {
			const VibRec * v = frame->Vibs.get();
			fprintf(out, "vibrations: modes %ld\n", v->NumModes);
			fprintf(out, "  frequencies:");
			for (size_t i = 0; i < v->Frequencies.size(); i++)
				fprintf(out, " %s", v->Frequencies[i].empty() ? "-" : v->Frequencies[i].c_str());
			fprintf(out, "\n  symmetry:");
			for (size_t i = 0; i < v->Symmetry.size(); i++)
				fprintf(out, " %s", v->Symmetry[i].empty() ? "-" : v->Symmetry[i].c_str());
			fprintf(out, "\n");
			PrintFloatVector(out, "  intensities", v->Intensities);
			PrintFloatVector(out, "  reduced_mass", v->ReducedMass);
			PrintFloatVector(out, "  raman_intensity", v->RamanIntensity);
			PrintFloatVector(out, "  depolarization", v->Depolarization);
			fprintf(out, "  normal_modes: %ld\n", (long) v->NormMode.size());
			for (size_t i = 0; i < v->NormMode.size(); i++)
				fprintf(out, "    %.9g %.9g %.9g\n", v->NormMode[i].x, v->NormMode[i].y, v->NormMode[i].z);
		}

		DumpFragments(out, frame->Fragments, frame->Atoms);
		DumpSpectra(out, frame->Spectra);

		fprintf(out, "orbital_sets: %ld\n", (long) frame->Orbs.size());
		for (size_t i = 0; i < frame->Orbs.size(); i++)
			DumpOrbitals(out, frame->Orbs[i].get(), (long)i);
	}

	fprintf(out, "\ncurrent_frame: %ld\n", data->GetCurrentFrame());
	DumpGrids(out, data, prefs);
	// Last: writing the deck prunes unused fragments from the data.
	DumpGAMESSInput(out, data, prefs);
}

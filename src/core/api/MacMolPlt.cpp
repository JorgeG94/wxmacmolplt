/*
 * The public API (MacMolPlt.h) on top of the internal classes. CoreAccess is
 * a friend of MoleculeData, Frame and Surf3DBase.
 */

#include "Globals.h"
#include "MacMolPlt.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BasisSet.h"
#include "Gradient.h"
#include "SurfaceTypes.h"
#include "Prefs.h"
#include "Progress.h"
#include "FileReader.h"

#include <cstdlib>

// The public enums mirror the internal ones.
static_assert(static_cast<int>(mmp::EnergyType::Plain) == EnumValue(TypeOfEnergy::PlainEnergy),
			  "EnergyType::Plain");
static_assert(static_cast<int>(mmp::EnergyType::RHF) == EnumValue(TypeOfEnergy::RHFEnergy),
			  "EnergyType::RHF");
static_assert(static_cast<int>(mmp::EnergyType::UHF) == EnumValue(TypeOfEnergy::UHFEnergy),
			  "EnergyType::UHF");
static_assert(static_cast<int>(mmp::EnergyType::ROHF) == EnumValue(TypeOfEnergy::ROHFEnergy),
			  "EnergyType::ROHF");
static_assert(static_cast<int>(mmp::EnergyType::DFT) == EnumValue(TypeOfEnergy::DFTEnergy),
			  "EnergyType::DFT");
static_assert(static_cast<int>(mmp::EnergyType::PT2) == EnumValue(TypeOfEnergy::PT2Energy),
			  "EnergyType::PT2");
static_assert(static_cast<int>(mmp::EnergyType::PT4) == EnumValue(TypeOfEnergy::PT4Energy),
			  "EnergyType::PT4");
static_assert(static_cast<int>(mmp::EnergyType::GVB) == EnumValue(TypeOfEnergy::GVBEnergy),
			  "EnergyType::GVB");
static_assert(static_cast<int>(mmp::EnergyType::MCSCF) == EnumValue(TypeOfEnergy::MCSCFEnergy),
			  "EnergyType::MCSCF");
static_assert(static_cast<int>(mmp::EnergyType::MRMP2) == EnumValue(TypeOfEnergy::MRMP2Energy),
			  "EnergyType::MRMP2");
static_assert(static_cast<int>(mmp::EnergyType::CCSD) == EnumValue(TypeOfEnergy::CCSDEnergy),
			  "EnergyType::CCSD");
static_assert(static_cast<int>(mmp::EnergyType::CCSD_T) == EnumValue(TypeOfEnergy::CCSDPTPEnergy),
			  "EnergyType::CCSD_T");
static_assert(static_cast<int>(mmp::EnergyType::CI) == EnumValue(TypeOfEnergy::CIEnergy),
			  "EnergyType::CI");
static_assert(static_cast<int>(mmp::EnergyType::G3MP2) == EnumValue(TypeOfEnergy::G3MP2Energy),
			  "EnergyType::G3MP2");
static_assert(static_cast<int>(mmp::EnergyType::Kinetic) == EnumValue(TypeOfEnergy::KineticEnergy),
			  "EnergyType::Kinetic");
static_assert(static_cast<int>(mmp::EnergyType::TranslationalKE) ==
				  EnumValue(TypeOfEnergy::TranslationalKE),
			  "EnergyType::TranslationalKE");
static_assert(static_cast<int>(mmp::EnergyType::RotationalKE) ==
				  EnumValue(TypeOfEnergy::RotationalKE),
			  "EnergyType::RotationalKE");
static_assert(static_cast<int>(mmp::EnergyType::Potential) ==
				  EnumValue(TypeOfEnergy::PotentialEnergy),
			  "EnergyType::Potential");
static_assert(static_cast<int>(mmp::WavefunctionType::Unknown) ==
				  EnumValue(TypeOfWavefunction::unknownWavefunction),
			  "WavefunctionType::Unknown");
static_assert(static_cast<int>(mmp::WavefunctionType::RHF) == EnumValue(TypeOfWavefunction::RHF),
			  "WavefunctionType::RHF");
static_assert(static_cast<int>(mmp::WavefunctionType::UHF) == EnumValue(TypeOfWavefunction::UHF),
			  "WavefunctionType::UHF");
static_assert(static_cast<int>(mmp::WavefunctionType::ROHF) == EnumValue(TypeOfWavefunction::ROHF),
			  "WavefunctionType::ROHF");
static_assert(static_cast<int>(mmp::WavefunctionType::GVB) == EnumValue(TypeOfWavefunction::GVB),
			  "WavefunctionType::GVB");
static_assert(static_cast<int>(mmp::WavefunctionType::MCSCF) ==
				  EnumValue(TypeOfWavefunction::MCSCF),
			  "WavefunctionType::MCSCF");
static_assert(static_cast<int>(mmp::WavefunctionType::CI) == EnumValue(TypeOfWavefunction::CI),
			  "WavefunctionType::CI");
static_assert(static_cast<int>(mmp::WavefunctionType::RHFMP2) ==
				  EnumValue(TypeOfWavefunction::RHFMP2),
			  "WavefunctionType::RHFMP2");
static_assert(static_cast<int>(mmp::WavefunctionType::TDDFT) ==
				  EnumValue(TypeOfWavefunction::TDDFT),
			  "WavefunctionType::TDDFT");
static_assert(static_cast<int>(mmp::WavefunctionType::EOM_CC) ==
				  EnumValue(TypeOfWavefunction::EOM_CC),
			  "WavefunctionType::EOM_CC");
static_assert(static_cast<int>(mmp::OrbitalType::Unknown) ==
				  EnumValue(TypeOfOrbital::unknownOrbitalType),
			  "OrbitalType::Unknown");
static_assert(static_cast<int>(mmp::OrbitalType::Optimized) ==
				  EnumValue(TypeOfOrbital::OptimizedOrbital),
			  "OrbitalType::Optimized");
static_assert(static_cast<int>(mmp::OrbitalType::Natural) ==
				  EnumValue(TypeOfOrbital::NaturalOrbital),
			  "OrbitalType::Natural");
static_assert(static_cast<int>(mmp::OrbitalType::Localized) ==
				  EnumValue(TypeOfOrbital::LocalizedOrbital),
			  "OrbitalType::Localized");
static_assert(static_cast<int>(mmp::OrbitalType::RuedenbergLocalized) ==
				  EnumValue(TypeOfOrbital::RuedenbergLocalizedOrbital),
			  "OrbitalType::RuedenbergLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::BoysLocalized) ==
				  EnumValue(TypeOfOrbital::BoysLocalizedOrbital),
			  "OrbitalType::BoysLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::OrientedLocalized) ==
				  EnumValue(TypeOfOrbital::OrientedLocalizedOrbital),
			  "OrbitalType::OrientedLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::Guess) == EnumValue(TypeOfOrbital::GuessOrbital),
			  "OrbitalType::Guess");
static_assert(static_cast<int>(mmp::OrbitalType::DiabaticMolecular) ==
				  EnumValue(TypeOfOrbital::DiabaticMolecularOrbital),
			  "OrbitalType::DiabaticMolecular");
static_assert(static_cast<int>(mmp::OrbitalType::NonOrthogonalSVDLocalized) ==
				  EnumValue(TypeOfOrbital::NonOrthogonalSVDLocalizedOrbital),
			  "OrbitalType::NonOrthogonalSVDLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::PPASVDLocalized) ==
				  EnumValue(TypeOfOrbital::PPASVDLocalizedOrbital),
			  "OrbitalType::PPASVDLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::SVDExternalLocalized) ==
				  EnumValue(TypeOfOrbital::SVDExternalLocalizedOrbital),
			  "OrbitalType::SVDExternalLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::SplitQAExternalLocalized) ==
				  EnumValue(TypeOfOrbital::SplitQAExternalLocalizedOrbital),
			  "OrbitalType::SplitQAExternalLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::OrderedExternalLocalized) ==
				  EnumValue(TypeOfOrbital::OrderedExternalLocalizedOrbital),
			  "OrbitalType::OrderedExternalLocalized");
static_assert(static_cast<int>(mmp::OrbitalType::VB2000VB) ==
				  EnumValue(TypeOfOrbital::VB2000VBOrbital),
			  "OrbitalType::VB2000VB");
static_assert(static_cast<int>(mmp::OrbitalType::VB2000Initial) ==
				  EnumValue(TypeOfOrbital::VB2000InitialOrbital),
			  "OrbitalType::VB2000Initial");
static_assert(static_cast<int>(mmp::OrbitalType::VB2000LocalizedMolecular) ==
				  EnumValue(TypeOfOrbital::VB2000LocalizedMolecularOrbital),
			  "OrbitalType::VB2000LocalizedMolecular");
static_assert(static_cast<int>(mmp::OrbitalType::VB2000Molecular) ==
				  EnumValue(TypeOfOrbital::VB2000MolecularOrbital),
			  "OrbitalType::VB2000Molecular");
static_assert(static_cast<int>(mmp::EnergyType::Potential) + 1 ==
				  EnumValue(TypeOfEnergy::NumberEnergyTypes),
			  "EnergyType count");
static_assert(static_cast<int>(mmp::WavefunctionType::EOM_CC) + 1 ==
				  EnumValue(TypeOfWavefunction::NumberWavefunctionTypes),
			  "WavefunctionType count");
static_assert(static_cast<int>(mmp::OrbitalType::VB2000Molecular) + 1 ==
				  EnumValue(TypeOfOrbital::NumOrbitalTypes),
			  "OrbitalType count");

class CoreAccess {
public:
	static ::Frame * GetFrame(MoleculeData * data, long index) {
		if (index < 0 || index >= data->GetNumFrames())
			throw mmp::Error("frame index " + std::to_string(index) + " out of range (" +
							 std::to_string(data->GetNumFrames()) + " frames)");
		::Frame * f = data->GetFrame(index);
		return f;
	}

	static const std::vector<std::unique_ptr<OrbitalRec>> & Orbitals(::Frame * f) {
		return f->Orbs;
	}

	static mmp::Frame Convert(::Frame * f) {
		mmp::Frame out;
		out.energy = f->Energy;
		for (const auto & e : f->Energies) out.energies.push_back({(mmp::EnergyType) e.type, e.value});
		out.time = f->time;
		out.irc_point = f->IRCPt;
		for (long i = 0; i < f->GetNumAtoms(); i++) {
			const mpAtom & a = f->Atoms[i];
			out.atomic_numbers.push_back(a.GetType());
			out.coordinates.push_back(a.Position.x);
			out.coordinates.push_back(a.Position.y);
			out.coordinates.push_back(a.Position.z);
		}
		for (long i = 0; i < f->GetNumBonds(); i++) {
			out.bonds.push_back(f->Bonds[i].Atom1);
			out.bonds.push_back(f->Bonds[i].Atom2);
			out.bond_orders.push_back((int) f->Bonds[i].Order);
		}
		if (f->Gradient) {
			out.has_gradient = true;
			if (f->Gradient->HasRMS()) out.gradient_rms = f->Gradient->GetRMS();
			if (f->Gradient->HasMaximum()) out.gradient_max = f->Gradient->GetMaximum();
			if (f->Gradient->GradientVectorAvailable(f->GetNumAtoms())) {
				for (long i = 0; i < f->GetNumAtoms(); i++) {
					CPoint3D g;
					f->Gradient->RetrieveAtomGradient(i, g);
					out.gradient.push_back(g.x);
					out.gradient.push_back(g.y);
					out.gradient.push_back(g.z);
				}
			}
		}
		if (f->Vibs) {
			const VibRec * v = f->Vibs.get();
			mmp::Vibrations & o = out.vibrations;
			out.has_vibrations = true;
			o.num_modes = v->NumModes;
			for (const std::string & s : v->Frequencies) {
				o.frequency_labels.push_back(s);
				double value = atof(s.c_str());
				if (!s.empty() && s.back() == 'i') value = -value;
				o.frequencies.push_back(value);
			}
			o.symmetry = v->Symmetry;
			o.intensities.assign(v->Intensities.begin(), v->Intensities.end());
			o.reduced_mass.assign(v->ReducedMass.begin(), v->ReducedMass.end());
			o.raman_intensity.assign(v->RamanIntensity.begin(), v->RamanIntensity.end());
			o.depolarization.assign(v->Depolarization.begin(), v->Depolarization.end());
			for (const CPoint3D & p : v->NormMode) {
				o.normal_modes.push_back(p.x);
				o.normal_modes.push_back(p.y);
				o.normal_modes.push_back(p.z);
			}
		}
		for (const auto & orb : f->Orbs) out.orbital_sets.push_back(Convert(orb.get()));
		return out;
	}

	static void Floats(std::vector<double> & out, const std::vector<float> & v, long n) {
		if (!v.empty()) out.assign(v.data(), v.data() + n);
	}

	static void Symmetries(std::vector<std::string> & out, const std::vector<char> & symbols, long n) {
		// Stored as fixed-width (5 char) blocks.
		if (symbols.empty()) return;
		const char * s = symbols.data();
		for (long i = 0; i < n; i++) {
			std::string label;
			for (int c = 0; c < 5 && s[5*i + c]; c++)
				if (s[5*i + c] != ' ') label += s[5*i + c];
			out.push_back(label);
		}
	}

	static mmp::OrbitalSet Convert(const OrbitalRec * o) {
		mmp::OrbitalSet out;
		out.label = o->Label;
		out.wavefunction = static_cast<mmp::WavefunctionType>(EnumValue(o->BaseWavefunction));
		out.orbital_type = static_cast<mmp::OrbitalType>(EnumValue(o->OrbitalType));
		out.num_alpha = o->NumAlphaOrbs;
		out.num_beta = o->NumBetaOrbs;
		out.num_occupied_alpha = o->NumOccupiedAlphaOrbs;
		out.num_occupied_beta = o->NumOccupiedBetaOrbs;
		out.num_basis_functions = o->NumBasisFunctions;
		Floats(out.energies_alpha, o->Energy, o->NumAlphaOrbs);
		Floats(out.energies_beta, o->EnergyB, o->NumBetaOrbs);
		Floats(out.occupations_alpha, o->OrbOccupation, o->NumAlphaOrbs);
		Floats(out.occupations_beta, o->OrbOccupationB, o->NumBetaOrbs);
		Symmetries(out.symmetry_alpha, o->SymType, o->NumAlphaOrbs);
		Symmetries(out.symmetry_beta, o->SymTypeB, o->NumBetaOrbs);
		Floats(out.coefficients_alpha, o->Vectors, o->NumAlphaOrbs * o->NumBasisFunctions);
		Floats(out.coefficients_beta, o->VectorsB, o->NumBetaOrbs * o->NumBasisFunctions);
		return out;
	}

	static mmp::Grid Convert(const Surf3DBase & s) {
		mmp::Grid out;
		if (s.Grid.empty()) throw mmp::Error("grid calculation failed or was canceled");
		out.nx = s.NumXGridPoints; out.ny = s.NumYGridPoints; out.nz = s.NumZGridPoints;
		out.origin[0] = s.Origin.x; out.origin[1] = s.Origin.y; out.origin[2] = s.Origin.z;
		out.spacing[0] = s.XGridInc; out.spacing[1] = s.YGridInc; out.spacing[2] = s.ZGridInc;
		out.min = s.GridMin; out.max = s.GridMax;
		const size_t count = (size_t) out.nx * (size_t) out.ny * (size_t) out.nz;
		if (count > s.Grid.size()) throw mmp::Error("grid size does not match its dimensions");
		out.values.assign(s.Grid.begin(), s.Grid.begin() + count);
		return out;
	}
};

namespace mmp {

/// The API's preferences: built-in values until Initialize reads a file.
static PreferenceSet & Preferences() {
	static PreferenceSet preferences;
	return preferences;
}

void Initialize(const std::string & defaultPreferencesFile) {
	if (!Preferences().Load(defaultPreferencesFile.c_str()))
		throw Error("unable to read the default preferences file " + defaultPreferencesFile);
}

static WinPrefs * Prefs() { return &Preferences().current; }

Molecule::Molecule() : data(new MoleculeData(NULL)) {}
Molecule::~Molecule() {}

std::unique_ptr<Molecule> Molecule::Read(const std::string & path) {
	std::unique_ptr<Molecule> mol(new Molecule());
	Progress progress;
	FileReader reader(mol->data.get(), Prefs(), &progress);
	if (reader.ReadFile(path) <= 0) {
		const char * why = reader.AbortMessage();
		throw Error("unable to read " + path + (why ? std::string(": ") + why : std::string()));
	}
	return mol;
}

long Molecule::NumFrames() const { return data->GetNumFrames(); }

Frame Molecule::GetFrame(long index) const {
	return CoreAccess::Convert(CoreAccess::GetFrame(data.get(), index));
}

bool Molecule::HasBasis() const { return data->GetBasisSet() != NULL; }

Basis Molecule::GetBasis() const {
	BasisSet * b = data->GetBasisSet();
	if (!b) throw Error("no basis set in this file");
	Basis out;
	for (const BasisShell & s : b->Shells) {
		Shell sh;
		sh.type = s.ShellType;
		sh.exponents.assign(s.Exponent.begin(), s.Exponent.end());
		sh.coefficients.assign(s.InputCoef.begin(), s.InputCoef.end());
		out.shells.push_back(sh);
	}
	out.num_functions = b->GetNumBasisFuncs(false);
	out.num_functions_spherical = b->GetNumBasisFuncs(true);
	out.shell_ranges.assign(b->BasisMap.begin(), b->BasisMap.end());
	out.nuclear_charges.assign(b->NuclearCharge.begin(), b->NuclearCharge.end());
	return out;
}

/// Makes frame (0-based) current, as the grid code uses the current frame.
static void UseFrame(MoleculeData * data, long frame, long points) {
	CoreAccess::GetFrame(data, frame);	// range check
	if (points < 10) throw Error("grids need at least 10 points per side");
	data->SetCurrentFrame(frame + 1);
}

Grid Molecule::OrbitalGrid(long frame, long orbitalSet, long orbital, long points, bool beta) {
	UseFrame(data.get(), frame, points);
	const std::vector<std::unique_ptr<OrbitalRec>> & orbs =
		CoreAccess::Orbitals(data->GetCurrentFramePtr());
	if (orbitalSet < 0 || orbitalSet >= (long) orbs.size()) throw Error("no such orbital set");
	const OrbitalRec * o = orbs[orbitalSet].get();
	long count = beta ? o->NumBetaOrbs : o->NumAlphaOrbs;
	if (orbital < 0 || orbital >= count) throw Error("no such orbital");
	if ((beta ? o->VectorsB : o->Vectors).empty()) throw Error("this orbital set has no coefficients");
	if (!HasBasis()) throw Error("no basis set in this file");
	Orb3DSurface surf(Prefs());
	surf.SetNumGridPoints(points);
	surf.SetTargetSet(orbitalSet);
	surf.SetTargetOrb(orbital);
	surf.UseBetaSet(beta);
	Progress progress;
	surf.CalculateMOGrid(data.get(), &progress);
	return CoreAccess::Convert(surf);
}

Grid Molecule::TotalDensityGrid(long frame, long points) {
	UseFrame(data.get(), frame, points);
	if (!data->TotalDensityPossible()) throw Error("total density needs a basis set and occupied orbitals");
	TEDensity3DSurface surf(Prefs());
	surf.SetNumGridPoints(points);
	Progress progress;
	surf.CalculateMOGrid(data.get(), &progress);
	return CoreAccess::Convert(surf);
}

Grid Molecule::MEPGrid(long frame, long points) {
	UseFrame(data.get(), frame, points);
	if (!data->MEPCalculationPossible()) throw Error("the MEP needs a basis set and occupied orbitals");
	MEP3DSurface surf(Prefs());
	surf.SetNumGridPoints(points);
	Progress progress;
	surf.CalculateMEPGrid(data.get(), &progress);
	return CoreAccess::Convert(surf);
}

}  // namespace mmp

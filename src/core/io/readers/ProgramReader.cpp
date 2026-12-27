/*
 * Puts the metalquicha, terco and GAMESS results files into the molecule data. The parsing is
 * done first, into a Document (ProgramData.h).
 */

#include "FileReader.h"

#include "BasisSet.h"
#include "Files.h"
#include "Frame.h"
#include "Globals.h"
#include "GlobalExceptions.h"
#include "Gradient.h"
#include "InputData.h"
#include "Messages.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "ProgramData.h"

#include <algorithm>
#include <cmath>

#if defined(WIN32)
#undef AddAtom
#endif

namespace {

std::vector<float> Floats(const std::vector<double> & values) {
	std::vector<float> result;
	result.reserve(values.size());
	for (double value : values) result.push_back(static_cast<float>(value));
	return result;
}

std::unique_ptr<BasisSet> MakeBasis(const mmp::program::BasisRecord & record) {
	auto basis = std::make_unique<BasisSet>(static_cast<long>(record.nuclearCharges.size()),
											static_cast<long>(record.shells.size()));
	for (const mmp::program::ShellRecord & from : record.shells) {
		BasisShell shell;
		shell.ShellType = static_cast<short>(from.sp ? LShell : from.l);
		shell.NumPrims = static_cast<short>(from.exponents.size());
		shell.Exponent = Floats(from.exponents);
		shell.InputCoef = Floats(from.coefficients);
		const std::vector<float> p = Floats(from.pCoefficients);
		shell.InputCoef.insert(shell.InputCoef.end(), p.begin(), p.end());
		shell.NormCoef.assign(shell.InputCoef.size(), 0.0f); // BasisSet::Normalize fills it
		const std::size_t atom = static_cast<std::size_t>(from.atom);
		if (basis->BasisMap[2 * atom + 1] < 0) basis->BasisMap[2 * atom] = basis->NumShells;
		basis->BasisMap[2 * atom + 1] = basis->NumShells;
		basis->NumFuncs += shell.GetNumFuncs(false);
		basis->NumShells++;
		basis->Shells.push_back(std::move(shell));
	}
	basis->Normalize(false, false);
	basis->NuclearCharge = record.nuclearCharges;
	basis->NuclearChargesAreValid(true);
	return basis;
}

std::unique_ptr<OrbitalRec> MakeOrbitals(const mmp::program::OrbitalSetRecord & from,
										 long functions) {
	auto set = std::make_unique<OrbitalRec>(static_cast<long>(from.alpha.count),
											static_cast<long>(from.beta.count), functions);
	set->setOrbitalWavefunctionType(from.wavefunction);
	set->setOrbitalType(from.type);
	set->Vectors = Floats(from.alpha.coefficients);
	set->VectorsB = Floats(from.beta.coefficients);
	set->Energy = Floats(from.alpha.energies);
	set->EnergyB = Floats(from.beta.energies);
	set->OrbOccupation = Floats(from.alpha.occupations);
	set->OrbOccupationB = Floats(from.beta.occupations);
	set->SymType = from.alpha.symmetries;
	set->SymTypeB = from.beta.symmetries;
	set->SetOrbitalOccupancy(from.alpha.occupied, from.beta.occupied);
	return set;
}

/// What the input builder starts from.
void SetRunOptions(const mmp::program::RunOptions & run, InputData & input) {
	input.Data->SetTitle(run.title);
	if (!run.runType.empty()) input.Control->SetRunType(run.runType);
	if (!run.scfType.empty()) input.Control->SetSCFType(run.scfType);
	if (!run.ciType.empty()) input.Control->SetCIType(run.ciType);
	if (!run.ccType.empty()) input.Control->SetCCType(run.ccType);
	input.Control->SetMPLevel(static_cast<short>(run.mpLevel));
	if (!run.functional.empty()) {
		if (input.DFT.SetFunctional(run.functional) > 0)
			input.Control->UseDFT(true);
		else
			LogMessage("Unknown functional %s, ignored.", run.functional.c_str());
	}
}

} // namespace

long FileReader::OpenProgramFile(BufferFile * Buffer, TextFileType type) {
	ProgressInd->ChangeText("Reading file...");
	std::string text(static_cast<size_t>(Buffer->GetFileLength()), '\0');
	Buffer->SetFilePos(0);
	Buffer->Read(text.data(), static_cast<long>(text.size()));
	try {
		if (type == kGamessResultsType)
			AddDocument(mmp::program::ReadGamessResults(text, *Prefs));
		else if (type == kTercoInputType || type == kTercoOutputType)
			AddDocument(mmp::program::ReadTerco(text, type, sourcePath, *Prefs));
		else
			AddDocument(mmp::program::ReadMqc(text, type, sourcePath, *Prefs));
	} catch (const std::bad_alloc &) {
		throw;
	} catch (const MemoryError &) { //ReadFile reports the core's own exceptions
		throw;
	} catch (const DataError &) {
		throw;
	} catch (const FileError &) {
		throw;
	} catch (const std::exception & e) {
		// Error, and whatever the parsers' libraries may throw.
		AbortOpen(e.what());
		return 0;
	}
	return 1;
}

void FileReader::AddDocument(const mmp::program::Document & document) {
	if (document.basis) MainData->Basis = MakeBasis(*document.basis);
	MainData->FragmentNames = document.effectiveFragmentNames;
	long index = 0;
	for (const mmp::program::FrameRecord & record : document.frames) {
		const long atoms = static_cast<long>(record.geometry.Atoms());
		Frame * frame = MainData->cFrame;
		if (index > 0)
			frame = MainData->AddFrame(atoms, 0);
		else if (!MainData->SetupFrameMemory(atoms, 0))
			throw MemoryError();
		frame->time = static_cast<float>(index++);

		for (long i = 0; i < atoms; i++) {
			const double * x = &record.geometry.coordinates[static_cast<size_t>(3 * i)];
			const CPoint3D position(static_cast<float>(x[0]), static_cast<float>(x[1]),
									static_cast<float>(x[2]));
			frame->AddAtom(record.geometry.elements[static_cast<size_t>(i)], position);
			MainData->MaxSize = std::max({MainData->MaxSize, std::fabs(position.x),
										  std::fabs(position.y), std::fabs(position.z)});
		}
		const long quantumAtoms = atoms - static_cast<long>(record.effectiveFragments.size());
		for (long i = quantumAtoms; i < atoms; i++)
			frame->Atoms[static_cast<size_t>(i)].SetFragmentNumber(
				record.effectiveFragments[static_cast<size_t>(i - quantumAtoms)]);
		if (Prefs->GetAutoBond()) frame->SetBonds(Prefs, false, ProgressInd);
		// The listed bonds need not be all of them (metalquicha names those
		// between fragments), so they amend the automatic ones.
		for (const mmp::program::ListedBond & bond : record.bonds) {
			const long existing = frame->BondExists(bond.first, bond.second);
			if (existing >= 0)
				frame->SetBondOrder(existing, bond.order);
			else
				frame->AddBond(bond.first, bond.second, bond.order);
		}

		// The readers check the sizes, so this does not fail.
		if (!frame->SetSpectrumData(record.spectra))
			throw mmp::program::Error("The spectrum data does not fit the atoms.");
		if (!frame->SetFragmentation(record.fragments))
			throw mmp::program::Error("The fragments do not fit the atoms.");
		for (const auto & [type, value] : record.typedEnergies) frame->SetEnergy(value, type);
		if (record.energy) frame->SetEnergy(*record.energy);

		if (!record.gradient.empty()) {
			std::vector<CPoint3D> vectors;
			for (size_t i = 0; i + 2 < record.gradient.size(); i += 3)
				vectors.emplace_back(static_cast<float>(record.gradient[i]),
									 static_cast<float>(record.gradient[i + 1]),
									 static_cast<float>(record.gradient[i + 2]));
			frame->Gradient = std::make_unique<GradientData>();
			frame->Gradient->SetVectors(std::move(vectors));
		}
		if (record.gradientRms) frame->SetRMSGradient(static_cast<float>(*record.gradientRms));
		if (record.gradientMaximum)
			frame->SetMaximumGradient(static_cast<float>(*record.gradientMaximum));

		if (record.vibrations) {
			const mmp::program::Vibrations & from = *record.vibrations;
			const long modes = static_cast<long>(from.frequencies.size());
			frame->Vibs = std::make_unique<VibRec>(modes, atoms);
			VibRec & to = *frame->Vibs;
			to.Frequencies = from.frequencies;
			to.Symmetry = from.symmetries;
			for (size_t i = 0; i < to.NormMode.size(); i++)
				to.NormMode[i] = CPoint3D(static_cast<float>(from.modes[3 * i]),
										  static_cast<float>(from.modes[3 * i + 1]),
										  static_cast<float>(from.modes[3 * i + 2]));
			auto copy = [](const std::vector<double> & source, std::vector<float> & target) {
				if (!source.empty()) target.assign(source.begin(), source.end());
			};
			copy(from.reducedMasses, to.ReducedMass);
			copy(from.irIntensities, to.Intensities);
			copy(from.ramanActivities, to.RamanIntensity);
			copy(from.depolarizations, to.Depolarization);
		}

		for (const mmp::program::OrbitalSetRecord & set : record.orbitals)
			frame->AddOrbitalSet(MakeOrbitals(set, MainData->Basis->GetNumBasisFuncs(false)));
	}
	InputData * input = MainData->GetInputData();
	if (document.run) SetRunOptions(*document.run, *input);
	input->Control->SetCharge(static_cast<short>(document.charge));
	input->Control->SetMultiplicity(static_cast<short>(document.multiplicity));
}

/*
 * Puts the metalquicha and terco files into the molecule data. The parsing is
 * done first, into a Document (ProgramData.h).
 */

#include "FileReader.h"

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

long FileReader::OpenProgramFile(BufferFile * Buffer, TextFileType type) {
	ProgressInd->ChangeText("Reading file...");
	std::string text(static_cast<size_t>(Buffer->GetFileLength()), '\0');
	Buffer->SetFilePos(0);
	Buffer->Read(text.data(), static_cast<long>(text.size()));
	try {
		const bool terco = type == kTercoInputType || type == kTercoOutputType;
		AddDocument(terco ? mmp::program::ReadTerco(text, type, sourcePath, *Prefs)
						  : mmp::program::ReadMqc(text, type, sourcePath, *Prefs));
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

		if (record.vibrations) {
			const mmp::program::Vibrations & from = *record.vibrations;
			const long modes = static_cast<long>(from.frequencies.size());
			frame->Vibs = std::make_unique<VibRec>(modes, atoms);
			VibRec & to = *frame->Vibs;
			to.Frequencies = from.frequencies;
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
	}
	InputData * input = MainData->GetInputData();
	input->Control->SetCharge(static_cast<short>(document.charge));
	input->Control->SetMultiplicity(static_cast<short>(document.multiplicity));
}

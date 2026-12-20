/*
 * Reads files with the core library alone (no app, no renderer, no UI)
 * and checks a few results against the golden dumps' values. Building this
 * test is what keeps libmacmolplt usable on its own: a core change that
 * needs app code fails to link here.
 *
 * Usage: core_reader_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "Scene.h"

#include <cmath>
#include <cstdio>
#include <string>

static int gFailures = 0;

class SceneBuilderTestAccess {
public:
	static void HideAtom(Frame & frame, long atomId) {
		frame.Atoms[atomId].SetInvisibility(true);
	}
};

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// Reads path the way MolDisplayWin::OpenFile does for these types.
static bool Read(const std::string & path, MoleculeData & data) {
	FILE * f = fopen(path.c_str(), "rb");
	if (!f) return false;
	long result = 0;
	{
		BufferFile buffer(f, false);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		switch (buffer.GetFileType(path.c_str())) {
			case kGAMESSlogType:	result = reader.OpenGAMESSlog(&buffer, false, 1, 0.0f); break;
			case kGAMESSInputType:	result = reader.OpenGAMESSInput(&buffer); break;
			case kXYZType:			result = reader.OpenXYZFile(&buffer); break;
			case kPDBType:			result = reader.OpenPDBFile(&buffer); break;
			case kMDLMolFile:		result = reader.OpenMDLMolFile(&buffer); break;
			default: break;
		}
		if (reader.Aborted()) result = 0;
	}
	fclose(f);
	return result > 0;
}

/// Checks the gradient of frame `frameIndex` (1-based, -1 for the last).
static void CheckGradientSummary(const std::string & path, long frameIndex,
								 double rms, double maximum) {
	MoleculeData data(NULL);
	if (!Read(path, data)) {
		Check(false, "gradient summary input reads: " + path);
		return;
	}
	data.SetCurrentFrame(frameIndex > 0 ? frameIndex : data.GetNumFrames());
	Frame * frame = data.GetCurrentFramePtr();
	Check(frame && frame->GradientVectorAvailable(), "gradient vectors read: " + path);
	if (!frame) return;
	Check(frame->HasRMSGradient() && frame->HasMaxGradient(),
		  "gradient summary is available: " + path);
	char expected[64];
	snprintf(expected, sizeof expected, "%.6g", rms);
	Check(std::fabs(frame->GetRMSGradient() - rms) <= 1e-6 * rms + 1e-12,
		  std::string("gradient RMS is ") + expected + ": " + path);
	snprintf(expected, sizeof expected, "%.6g", maximum);
	Check(std::fabs(frame->GetMaxGradient() - maximum) <= 1e-6 * maximum + 1e-12,
		  std::string("gradient maximum is ") + expected + ": " + path);
}

static void CheckFile(const std::string & dir, const char * file, long frames, long atoms,
					  double energy = 0.0) {
	MoleculeData data(NULL);
	std::string name(file);
	if (!Read(dir + "/" + file, data)) {
		Check(false, name + " reads");
		return;
	}
	Check(data.GetNumFrames() == frames, name + " frames == " + std::to_string(frames));
	data.SetCurrentFrame(1);
	Check(data.GetCurrentFramePtr()->GetNumAtoms() == atoms, name + " atoms == " + std::to_string(atoms));
	if (energy != 0.0)
		Check(fabs(data.GetCurrentFramePtr()->GetEnergy() - energy) < 1e-9,
			  name + " energy == " + std::to_string(energy));
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	Check(InitCorePreferences(argv[1]), "default preferences read");
	std::string src(argv[2]);
	CheckFile(src, "samples/water.log", 1, 3, -74.9659012171);
	CheckFile(src, "tests/golden/inputs/water_rhf.inp", 1, 3);
	CheckFile(src, "tests/golden/inputs/ethanol_2frames.xyz", 2, 9);
	CheckFile(src, "tests/golden/inputs/ethanol.pdb", 1, 9);
	CheckFile(src, "tests/golden/inputs/ethanol.mol", 1, 9);

	MoleculeData sceneData(NULL);
	if (!Read(src + "/tests/golden/inputs/ethanol.pdb", sceneData)) {
		Check(false, "scene input reads");
	} else {
		sceneData.SetCurrentFrame(1);
		Scene scene = SceneBuilder::Build(sceneData, *gPreferences);
		Scene molecularGeometry =
			SceneBuilder::BuildMolecularGeometry(sceneData, *gPreferences);
		Check(scene.atoms.size() == 9, "scene atoms == 9");
		Check(scene.bonds.size() >= 8, "scene bonds >= 8");
		Check(molecularGeometry.atoms.size() == scene.atoms.size() &&
			  molecularGeometry.bonds.size() == scene.bonds.size(),
			  "molecular geometry scene contains atoms and bonds");
		for (const SceneAtom & atom : scene.atoms) {
			Check(atom.visible && atom.drawnRadius >= 0.0f, "scene atom is drawable");
		}
		for (const SceneBond & bond : scene.bonds) {
			Check(bond.atom1 != bond.atom2 && bond.visible, "scene bond is drawable");
		}
		gPreferences->DrawWireFrame(true);
		Scene wireframe = SceneBuilder::Build(sceneData, *gPreferences);
		Check(wireframe.atomStyle == SceneAtomStyle::Wireframe,
			  "scene wireframe style");
		Check(wireframe.Dump().find("atom_style: wireframe") != std::string::npos,
			  "scene dump wireframe style");
		gPreferences->DrawWireFrame(false);
	}

	MoleculeData gradientData(NULL);
	if (!Read(src + "/tests/golden/inputs/gamess/exam02.log", gradientData)) {
		Check(false, "gradient scene input reads");
	} else {
		gradientData.SetCurrentFrame(1);
		Frame * frame = gradientData.GetCurrentFramePtr();
		if (!frame || frame->GetNumAtoms() == 0) {
			Check(false, "gradient scene has atoms");
		} else {
			SceneBuilderTestAccess::HideAtom(*frame, 0);
			gPreferences->DisplayGradient(true);
			Scene gradientScene = SceneBuilder::Build(gradientData, *gPreferences);
			bool hasGradient = false;
			bool includesHiddenAtom = false;
			bool hasArrowWidth = false;
			for (const SceneVector & vector : gradientScene.vectors) {
				hasGradient = true;
				includesHiddenAtom = includesHiddenAtom || vector.atomIndex == 0;
				hasArrowWidth = hasArrowWidth || vector.width > 0.0f;
			}
			Check(hasGradient, "gradient vectors are included in the scene");
			Check(!includesHiddenAtom, "hidden atoms do not emit gradient vectors");
			Check(hasArrowWidth, "gradient vectors include render width");
			gPreferences->DisplayGradient(false);
		}
	}

	// Gradient summary values: read when the log prints them, otherwise derived
	// from the vectors, and never reported as a number when neither is possible.
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam02.log", 1,
						 0.027589766, 0.057578167);	// as printed by GAMESS
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam10.log", -1,
						 1.1909333e-7, 2.52e-7);	// derived: no summary lines in the log
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam18.log", -1,
						 9.4686e-8, 1.64e-7);
	CheckGradientSummary(src + "/samples/water.log", -1,
						 1.1909333e-7, 2.52e-7);	// GAMESS 2006 table without a units line

	MoleculeData vibrationData(NULL);
	if (!Read(src + "/tests/golden/inputs/gamess/exam10.log", vibrationData)) {
		Check(false, "vibration scene input reads");
	} else {
		vibrationData.SetCurrentFrame(1);
		vibrationData.SetDrawMode(true);
		Frame * frame = vibrationData.GetCurrentFramePtr();
		if (!frame || frame->GetNumAtoms() == 0) {
			Check(false, "vibration scene has atoms");
		} else {
			SceneBuilderTestAccess::HideAtom(*frame, 0);
			Scene vibrationScene = SceneBuilder::Build(vibrationData, *gPreferences);
			bool hasModeVector = false;
			bool includesHiddenAtom = false;
			for (const SceneVector & vector : vibrationScene.vectors) {
				if (vector.kind == SceneVectorKind::Gradient) continue;
				hasModeVector = true;
				includesHiddenAtom = includesHiddenAtom || vector.atomIndex == 0;
			}
			Check(hasModeVector, "normal-mode vectors are included in the scene");
			Check(!includesHiddenAtom, "hidden atoms do not emit normal-mode vectors");
		}
		vibrationData.SetDrawMode(false);
	}
	return gFailures ? 1 : 0;
}

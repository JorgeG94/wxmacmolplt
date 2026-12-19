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
		Scene scene = SceneBuilder::Build(&sceneData, gPreferences);
		Check(scene.atoms.size() == 9, "scene atoms == 9");
		Check(scene.bonds.size() >= 8, "scene bonds >= 8");
		for (const SceneAtom & atom : scene.atoms) {
			Check(atom.visible && atom.radius >= 0.0f, "scene atom is drawable");
		}
		for (const SceneBond & bond : scene.bonds) {
			Check(bond.atom1 != bond.atom2 && bond.visible, "scene bond is drawable");
		}
		gPreferences->DrawWireFrame(true);
		Scene wireframe = SceneBuilder::Build(&sceneData, gPreferences);
		Check(wireframe.atomStyle == SceneAtomStyle::Wireframe,
			  "scene wireframe style");
		Check(wireframe.Dump().find("atom_style: wireframe") != std::string::npos,
			  "scene dump wireframe style");
		gPreferences->DrawWireFrame(false);
	}
	return gFailures ? 1 : 0;
}

/*
 * Checks the typed records of the scene: the enums that replaced integer
 * codes, and what the builder puts in them for a small model.
 *
 * Usage: core_scene_records_test <MacMolPlt.Prefs.xml> <input file>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"

#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	static void AddAnnotations(MoleculeData & data) {
		data.Annotations.push_back(new AnnotationMarker(0));
		data.Annotations.push_back(new AnnotationLength(0, 1));
		data.Annotations.push_back(new AnnotationAngle(0, 1, 2));
	}
};

static void CheckAnnotationTypes(MoleculeData & data) {
	Check(ToSceneAnnotationType(MP_ANNOTATION_MARKER) == SceneAnnotationType::Marker &&
		  ToSceneAnnotationType(MP_ANNOTATION_LENGTH) == SceneAnnotationType::Length &&
		  ToSceneAnnotationType(MP_ANNOTATION_ANGLE) == SceneAnnotationType::Angle &&
		  ToSceneAnnotationType(MP_ANNOTATION_DIHEDRAL) == SceneAnnotationType::Dihedral,
		  "annotation types convert one to one");
	Check(ToSceneAnnotationType(MP_ANNOTATION) == SceneAnnotationType::Unknown &&
		  ToSceneAnnotationType(99) == SceneAnnotationType::Unknown,
		  "the generic and unknown annotation types are Unknown");
	SceneBuilderTestAccess::AddAnnotations(data);
	const std::vector<SceneAnnotation> annotations =
		SceneBuilder::BuildAnnotations(data, *gPreferences);
	Check(annotations.size() == 3 &&
		  annotations[0].type == SceneAnnotationType::Marker &&
		  annotations[1].type == SceneAnnotationType::Length &&
		  annotations[2].type == SceneAnnotationType::Angle,
		  "built annotations carry their type");
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input>\n", argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) return 2;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(argv[2])) <= 0) return 3;
	if (!data.GetCurrentFramePtr() || data.GetCurrentFramePtr()->GetNumAtoms() < 3) return 3;

	CheckAnnotationTypes(data);

	std::printf("%s\n", gFailures == 0 ? "all checks passed" : "FAILED");
	return gFailures == 0 ? 0 : 1;
}

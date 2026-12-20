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
#include "SurfaceTypes.h"

#include <cstdio>
#include <string>
#include <variant>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	static General3DSurface * MakeTriangleSurface() {
		General3DSurface * surface = new General3DSurface(gPreferences);
		surface->SetLabel("triangle");
		surface->SetVisibility(true);
		surface->SolidSurface(true);
		surface->UseSurfaceNormals(false);
		surface->SetContourValue(0.5f);
		surface->NumVertices = 3;
		surface->ContourAllocation = 3;
		surface->ContourHndl = new CPoint3D[3]{
			CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(1.0f, 0.0f, 0.0f), CPoint3D(0.0f, 1.0f, 0.0f)};
		surface->NumPosContourTriangles = 1;
		surface->NumNegContourTriangles = 0;
		surface->VertexAllocation = 3;
		surface->VertexList = new long[3]{0, 1, 2};
		return surface;
	}
	static void AddAnnotations(MoleculeData & data) {
		data.Annotations.push_back(new AnnotationMarker(0));
		data.Annotations.push_back(new AnnotationLength(0, 1));
		data.Annotations.push_back(new AnnotationAngle(0, 1, 2));
	}
};


/// A 4 x 4 grid of f = x, contoured at 0.5.
class Fixture2D : public General2DSurface {
public:
	Fixture2D() : General2DSurface(gPreferences) {
		SetVisibility(true);
		NumGridPoints = 4;
		AllocateGrid(16);
		for (long i = 0; i < 4; i++)
			for (long j = 0; j < 4; j++) Grid[i * 4 + j] = static_cast<float>(i) / 3.0f;
		GridMin = 0.0f;
		GridMax = 1.0f;
		MaxContourValue = 0.5f;
		NumContours = 1;
		Origin = CPoint3D(0.0f, 0.0f, 0.0f);
		XInc = CPoint3D(1.0f, 0.0f, 0.0f);
		YInc = CPoint3D(0.0f, 1.0f, 0.0f);
	}
};

/// Five samples along the x axis.
class Fixture1D : public TEDensity1DSurface {
public:
	Fixture1D() : TEDensity1DSurface(gPreferences) {
		SetVisibility(true);
		NumGridPoints = 5;
		AllocateGrid(5);
		for (long i = 0; i < 5; i++) Grid[i] = 0.25f * static_cast<float>(i);
		GridMin = 0.0f;
		GridMax = 1.0f;
		MaxContourValue = 2.0f;
		Scale = 1.0f;
		Start = CPoint3D(0.0f, 0.0f, 0.0f);
		End = CPoint3D(4.0f, 0.0f, 0.0f);
	}
};

static void CheckSurfaceKinds(MoleculeData & data) {
	Frame * frame = data.GetCurrentFramePtr();
	General3DSurface * volume = SceneBuilderTestAccess::MakeTriangleSurface();
	frame->AppendSurface(volume);
	frame->AppendSurface(new Fixture2D);
	frame->AppendSurface(new Fixture1D);
	const Scene scene = SceneBuilder::Build(data, *gPreferences);
	Check(scene.surfaces.size() == 3, "all three surfaces are in the scene");
	if (scene.surfaces.size() != 3) return;

	const SceneSurface3D * mesh = std::get_if<SceneSurface3D>(&scene.surfaces[0]);
	const SceneSurface2D * lines = std::get_if<SceneSurface2D>(&scene.surfaces[1]);
	const SceneSurface1D * plot = std::get_if<SceneSurface1D>(&scene.surfaces[2]);
	Check(mesh && lines && plot, "records keep the model's order and each has its own kind");
	if (!mesh || !lines || !plot) return;
	Check(SurfaceDimensions(scene.surfaces[0]) == 3 && SurfaceDimensions(scene.surfaces[1]) == 2 &&
		  SurfaceDimensions(scene.surfaces[2]) == 1, "the dimension follows the kind");
	Check(mesh->type == SceneSurfaceType::General3D && lines->type == SceneSurfaceType::General2D &&
		  plot->type == SceneSurfaceType::TotalDensity1D, "the surface type is an enum");
	Check(SurfaceHeader(scene.surfaces[0]).label == "triangle" &&
		  SurfaceHeader(scene.surfaces[0]).visible &&
		  SurfaceHeader(scene.surfaces[0]).surfaceId == volume->GetUniqueID(),
		  "the shared header carries label, visibility and identity");
	Check(mesh->mesh.indices.size() == 3 && mesh->vertices.size() == 3,
		  "a 3D record holds the raw and the resolved mesh");
	Check(lines->gridPoints == 4 && lines->grid.size() == 16 && !lines->contourLines.empty(),
		  "a 2D record holds its grid and traced contour lines");
	Check(plot->gridPoints == 5 && plot->grid.size() == 5 && plot->profile.segments.size() == 4,
		  "a 1D record holds its grid and profile");
}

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
	CheckSurfaceKinds(data);

	std::printf("%s\n", gFailures == 0 ? "all checks passed" : "FAILED");
	return gFailures == 0 ? 0 : 1;
}

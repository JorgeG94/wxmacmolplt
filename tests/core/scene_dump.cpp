#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "SurfaceTypes.h"

#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

class SceneBuilderTestAccess {
public:
	static void AddParityFixture(MoleculeData & data, Frame & frame) {
		data.Annotations.push_back(new AnnotationMarker(0));
		data.Annotations.push_back(new AnnotationLength(0, 1));
		data.Annotations.push_back(new AnnotationAngle(0, 1, 2));
		data.Annotations.push_back(new AnnotationDihedral(0, 1, 2, 3));
		if (frame.NumAtoms > 2) frame.Atoms[2].SetInvisibility(true);

		General3DSurface * surface = new General3DSurface(gPreferences);
		surface->SetLabel("fixture mesh");
		surface->SetVisibility(true);
		surface->SolidSurface(true);
		surface->SetColorByValue(true);
		surface->UseSurfaceNormals(true);
		surface->SetContourBothPosNeg(true);
		surface->SetTransparency(12);
		surface->SetContourValue(0.5f);
		surface->SetMaxSurfaceValue(1.0f);
		surface->SetNumXGridPoints(2);
		surface->SetNumYGridPoints(2);
		surface->SetNumZGridPoints(2);
		surface->NumGridPoints = 8;
		surface->GridAllocation = 8;
		surface->Grid = new float[8]{0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f};
		surface->NumVertices = 3;
		surface->ContourAllocation = 3;
		surface->ContourHndl = new CPoint3D[3]{
			CPoint3D(0.0f, 0.0f, 0.0f),
			CPoint3D(1.0f, 0.0f, 0.0f),
			CPoint3D(0.0f, 1.0f, 0.0f)};
		surface->NumPosContourTriangles = 1;
		surface->NumNegContourTriangles = 0;
		surface->VertexAllocation = 3;
		surface->VertexList = new long[3]{0, 1, 2};
		surface->SNormAllocation = 3;
		surface->SurfaceNormals = new CPoint3D[3]{
			CPoint3D(0.0f, 0.0f, 1.0f),
			CPoint3D(0.0f, 0.0f, 1.0f),
			CPoint3D(0.0f, 0.0f, 1.0f)};
		surface->ListAllocation = 3;
		surface->List = new float[3]{0.2f, 0.5f, 0.8f};
		frame.AppendSurface(surface);
	}
};

int main(int argc, char ** argv) {
	if (argc != 4) {
		std::fprintf(stderr, "usage: %s <preferences> <input> <style>\n", argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) {
		std::fprintf(stderr, "scene_dump: unable to load preferences\n");
		return 2;
	}

	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(argv[2])) <= 0) {
		std::fprintf(stderr, "scene_dump: unable to read %s\n", argv[2]);
		return 3;
	}

	const std::string style(argv[3]);
	if (style == "wireframe") {
		gPreferences->DrawWireFrame(true);
	} else if (style == "labels") {
		gPreferences->ShowAtomicSymbolLabels(true);
		gPreferences->ShowAtomNumberLabels(true);
	} else if (style == "vibration") {
		data.SetDrawMode(true);
	} else if (style == "symmetry") {
		InputData *inputData = data.GetInputData();
		if (!inputData || !inputData->Data) {
			std::fprintf(stderr, "scene_dump: input has no symmetry data\n");
			return 3;
		}
		inputData->Data->SetPointGroup(GAMESS_CNV);
		inputData->Data->SetPointGroupOrder(2);
		gPreferences->ShowSymmetryOperators(true);
	} else if (style == "gradient") {
		gPreferences->DisplayGradient(true);
	} else if (style == "axes") {
		data.SetShowAxis(true);
	} else if (style == "scene-fixture") {
		Frame *frame = data.GetCurrentFramePtr();
		if (!frame) {
			std::fprintf(stderr, "scene_dump: fixture input has no frame\n");
			return 3;
		}
		SceneBuilderTestAccess::AddParityFixture(data, *frame);
		gPreferences->ShowAtomicSymbolLabels(true);
		gPreferences->ShowAtomNumberLabels(true);
	} else {
		if (style != "default") {
			std::fprintf(stderr, "scene_dump: unknown style '%s'\n", argv[3]);
			return 2;
		}
	}

	std::vector<SceneOverlay> overlays;
	if (style == "scene-fixture") {
		SceneOverlay overlay;
		overlay.id = 100;
		overlay.text = "fixture overlay";
		overlay.x = 12.0f;
		overlay.y = 34.0f;
		overlays.push_back(overlay);
	}
	data.UpdateSurfacesForDisplay();
	const Scene scene = overlays.empty()
		? SceneBuilder::Build(data, *gPreferences)
		: SceneBuilder::Build(data, *gPreferences, overlays);
	std::cout << scene.Dump();
	return std::cout.good() ? 0 : 4;
}

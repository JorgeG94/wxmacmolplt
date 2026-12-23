/*
 * Surfaces belong to the molecule: when a frame's coordinates are moved for
 * good (StickCoordinates, which makes the view permanent, and the least squares
 * fit of the frames) its line, plane and volume surfaces must keep their place
 * relative to the atoms, and its gradient must turn with them.
 *
 * Usage: core_surface_move_test <MacMolPlt.Prefs.xml> <water.log>
 */

#include "BFiles.h"
#include "FileReader.h"
#include "Frame.h"
#include "Gradient.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

class SceneBuilderTestAccess {
public:
	static void SetGradient(Frame & f, std::vector<CPoint3D> vectors) {
		f.Gradient = std::make_unique<GradientData>();
		f.Gradient->SetVectors(std::move(vectors));
	}
	static std::vector<CPoint3D> & Vertices(Surf3DBase & s) { return s.ContourHndl; }
};

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

const long kBoxPoints = 3;
const float kBoxInc = 0.4f;

/// The surfaces put on a frame (owned by the frame).
struct Surfaces {
	TEDensity1DSurface * line = nullptr;
	General2DSurface * plane = nullptr;
	General3DSurface * volume = nullptr;
};

/// Coordinates of a point in axes fixed to the first three atoms of the frame,
/// which a rigid motion of atoms and point leaves unchanged.
CPoint3D InMolecule(const Frame & frame, const CPoint3D & point) {
	CPoint3D atom[3];
	for (long i = 0; i < 3; i++) frame.GetAtomPosition(i, atom[i]);
	CPoint3D x = atom[1] - atom[0], y = atom[2] - atom[0], z;
	x *= 1.0f / x.Magnitude();
	y -= x * DotProduct3D(&x, &y);
	y *= 1.0f / y.Magnitude();
	CrossProduct3D(&x, &y, &z);
	const CPoint3D d = point - atom[0];
	return CPoint3D(DotProduct3D(&d, &x), DotProduct3D(&d, &y), DotProduct3D(&d, &z));
}

CPoint3D BoxCentre(const General3DSurface & volume) {
	CPoint3D centre;
	volume.GetOrigin(&centre);
	const float half = 0.5f * (kBoxPoints - 1);
	centre.x += half * volume.GetXGridInc();
	centre.y += half * volume.GetYGridInc();
	centre.z += half * volume.GetZGridInc();
	return centre;
}

Surfaces AddSurfaces(Frame & frame) {
	Surfaces s;
	s.line = frame.AppendSurface(std::make_unique<TEDensity1DSurface>(gPreferences));
	s.line->Start = CPoint3D(0.3f, -0.4f, 0.9f);
	s.line->End = CPoint3D(-1.1f, 0.6f, 0.2f);

	s.plane = frame.AppendSurface(std::make_unique<General2DSurface>(gPreferences));
	CPoint3D origin(-0.7f, 0.5f, 0.4f), xInc(0.1f, 0.02f, 0.0f), yInc(0.0f, 0.1f, 0.03f);
	s.plane->SetRotate2DMap(false);
	s.plane->SetOrigin(&origin);
	s.plane->SetXIncrement(&xInc);
	s.plane->SetYIncrement(&yInc);
	s.plane->AllocateGrid(4);

	s.volume = frame.AppendSurface(std::make_unique<General3DSurface>(gPreferences));
	CPoint3D corner(0.2f, 0.8f, -0.6f);
	s.volume->SetOrigin(&corner);
	s.volume->SetFixGrid(true);
	s.volume->SetNumXGridPoints(kBoxPoints);
	s.volume->SetNumYGridPoints(kBoxPoints);
	s.volume->SetNumZGridPoints(kBoxPoints);
	s.volume->SetXGridInc(kBoxInc);
	s.volume->SetYGridInc(kBoxInc);
	s.volume->SetZGridInc(kBoxInc);
	s.volume->AllocateGrid(kBoxPoints * kBoxPoints * kBoxPoints);
	SceneBuilderTestAccess::Vertices(*s.volume).assign(1, CPoint3D(0.5f, 0.5f, 0.5f));
	return s;
}

/// The points of the surfaces that are positions, in the molecule's own axes.
std::vector<CPoint3D> Places(const Frame & frame, const Surfaces & s) {
	CPoint3D origin, xInc, yInc;
	s.plane->GetOrigin(&origin);
	s.plane->GetXIncrement(&xInc);
	s.plane->GetYIncrement(&yInc);
	return {InMolecule(frame, s.line->Start), InMolecule(frame, s.line->End),
			InMolecule(frame, origin),        InMolecule(frame, origin + xInc),
			InMolecule(frame, origin + yInc), InMolecule(frame, BoxCentre(*s.volume))};
}

void CheckPlaces(const std::string & label, const std::vector<CPoint3D> & before,
				 const std::vector<CPoint3D> & after) {
	const char * names[] = {"line start",        "line end",          "plane origin",
							"plane x increment", "plane y increment", "volume centre"};
	for (std::size_t i = 0; i < before.size(); i++) {
		const float moved = (after[i] - before[i]).Magnitude();
		Check(moved < 1e-4f,
			  label + names[i] + " stays with the atoms (off by " + std::to_string(moved) + ")");
	}
}

/// Gives the frame a gradient with a different vector on every atom.
void AddGradient(Frame & frame) {
	std::vector<CPoint3D> vectors;
	for (long i = 0; i < frame.GetNumAtoms(); i++) {
		const float a = 0.01f * static_cast<float>(i + 1);
		vectors.emplace_back(a, -2.0f * a, 0.5f * a);
	}
	SceneBuilderTestAccess::SetGradient(frame, std::move(vectors));
}

/// The gradient vectors in the molecule's own axes. They are directions, so only
/// the turning of the molecule applies to them.
std::vector<CPoint3D> Gradients(const Frame & frame) {
	CPoint3D atom;
	frame.GetAtomPosition(0, atom);
	std::vector<CPoint3D> result;
	for (long i = 0; i < frame.GetNumAtoms(); i++) {
		CPoint3D gradient;
		if (frame.RetrieveAtomGradient(i, gradient))
			result.push_back(InMolecule(frame, atom + gradient));
	}
	return result;
}

void CheckGradients(const std::string & label, const Frame & frame,
					const std::vector<CPoint3D> & before) {
	const std::vector<CPoint3D> after = Gradients(frame);
	bool same = !before.empty() && after.size() == before.size();
	for (std::size_t i = 0; same && i < before.size(); i++)
		same = (after[i] - before[i]).Magnitude() < 1e-4f;
	Check(same, label + "the gradient turns with the atoms");
}

/// Makes the view permanent: with the molecule off centre and, optionally, turned.
void TestStick(const std::string & input, bool turned) {
	const std::string label = turned ? "stick a turned view: " : "stick a moved view: ";
	MoleculeData data(nullptr);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(input) <= 0) {
		Check(false, label + "read " + input);
		return;
	}
	Frame & frame = *data.GetCurrentFramePtr();
	Check(!frame.GetOrbitalSetVector().empty(), label + "the frame has orbitals");
	const Surfaces s = AddSurfaces(frame);
	const std::vector<CPoint3D> before = Places(frame, s);
	AddGradient(frame);
	const std::vector<CPoint3D> gradientsBefore = Gradients(frame);
	const CPoint3D vertexBefore = InMolecule(frame, SceneBuilderTestAccess::Vertices(*s.volume)[0]);
	const unsigned long long planeRevision = s.plane->GetMeshRevision();

	CPoint3D centre(0.8f, -1.3f, 0.6f);
	data.SetModelCenter(&centre);
	if (turned) {
		Matrix4D rotation;
		InitRotationMatrix(rotation);
		EulerAnglesToMatrix(rotation, 35.0f, 110.0f, -62.0f);
		data.SetRotationMatrix(rotation);
	}
	data.StickCoordinates();

	CheckPlaces(label, before, Places(frame, s));
	CheckGradients(label, frame, gradientsBefore);
	Check(s.plane->GridAvailable() && s.plane->GetMeshRevision() != planeRevision,
		  label + "the plane keeps its grid and reports a change");
	if (turned) {
		Check(!s.volume->GridAvailable() && !s.volume->ContourAvail(),
			  label + "the volume's grid, which cannot turn, is dropped");
	} else {
		Check(s.volume->GridAvailable() && s.volume->ContourAvail(),
			  label + "the volume keeps its grid and mesh");
		if (s.volume->ContourAvail())
			Check((InMolecule(frame, SceneBuilderTestAccess::Vertices(*s.volume)[0]) - vertexBefore)
						  .Magnitude() < 1e-4f,
				  label + "the mesh stays with the atoms");
	}
}

/// The fit turns and shifts the second frame onto the first; its surfaces go too.
void TestFit() {
	const std::vector<CPoint3D> water = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.96f, 0.0f, 0.0f),
										 CPoint3D(-0.24f, 0.93f, 0.0f)};
	const int types[] = {8, 1, 1};
	Matrix4D rotation;
	InitRotationMatrix(rotation);
	EulerAnglesToMatrix(rotation, 20.0f, 40.0f, -30.0f);

	MoleculeData data(nullptr);
	data.SetupFrameMemory(3, 0);
	for (std::size_t i = 0; i < water.size(); i++)
		data.GetCurrentFramePtr()->AddAtom(types[i], water[i]);
	Frame & second = *data.AddFrame(3, 0);
	for (std::size_t i = 0; i < water.size(); i++) {
		CPoint3D position;
		Rotate3DOffset(rotation, water[i], &position);
		second.AddAtom(types[i], position + CPoint3D(2.0f, -1.0f, 1.5f));
	}
	const Surfaces s = AddSurfaces(second);
	const std::vector<CPoint3D> before = Places(second, s);
	AddGradient(second);
	const std::vector<CPoint3D> gradientsBefore = Gradients(second);

	Progress progress;
	data.LinearLeastSquaresFit(&progress);

	CPoint3D oxygen;
	second.GetAtomPosition(0, oxygen);
	Check((oxygen - water[0]).Magnitude() < 0.01f, "fit: the second frame is moved onto the first");
	CheckPlaces("fit: ", before, Places(second, s));
	CheckGradients("fit: ", second, gradientsBefore);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: %s <preferences> <water.log>\n", argv[0]);
		return 2;
	}
	TestStick(argv[2], false);
	TestStick(argv[2], true);
	TestFit();
	if (gFailures) std::printf("%d failures\n", gFailures);
	return gFailures ? 1 : 0;
}

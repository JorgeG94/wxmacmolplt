#ifndef MACMOLPLT_SCENE_H
#define MACMOLPLT_SCENE_H

#include "Geometries.h"
#include "MyTypes.h"
#include "BondSites.h"
#include "ScenePick.h"

#include <cstdint>
#include <optional>
#include <string>
#include <variant>
#include <vector>

struct SceneColor {
	float r = 0.0f;
	float g = 0.0f;
	float b = 0.0f;
	float a = 1.0f;

	bool operator==(const SceneColor & other) const {
		return r == other.r && g == other.g && b == other.b && a == other.a;
	}
	bool operator!=(const SceneColor & other) const { return !(*this == other); }
};

enum class SceneAtomStyle {
	BallAndStick,
	Wireframe
};

/// State of the window that changes how the same model is drawn. Not part of
/// the model or the preferences, so the caller passes it to the builder.
struct SceneDisplayState {
	/// Some atoms or bonds are selected: draw the unselected ones subdued.
	bool highlightSelection = false;
	/// Editing symmetrically: atoms that are not symmetry unique are ghosts.
	bool symmetryEdit = false;
	/// Edit mode is on and the builder's bonding sites are shown: the scene
	/// holds a SceneBondSite for every free site of every drawn atom.
	bool showBondSites = false;
	/// Colour the atoms and bonds of each fragment (MoleculeData::
	/// GetFragmentation) and mark the bonds the fragmentation cuts. Atoms in
	/// no fragment keep their element colour, atoms in several are slate.
	bool colorByFragment = false;
	/// Indices of the fragments to look at alone, when colorByFragment: they
	/// keep their colours, everything else is light grey, and the cut ends of
	/// their union are capped. None shows all.
	std::vector<long> pickedFragments;
	/// Indices of the atoms to ring with a halo, such as those of the peak
	/// chosen in the NMR spectrum. Indices without a drawn atom are ignored.
	std::vector<long> haloAtoms;
	/// The colour of the halo of each of the first haloAtoms; the others get the usual one.
	std::vector<SceneColor> haloColors;
};

struct SceneAtom {
	/// Index of the atom in the model's frame (Frame::Atoms). Atoms of no type
	/// are left out of the scene, so this is not a position in Scene::atoms.
	long index = -1;
	long atomType = 0;
	CPoint3D position;
	/// The atom's display size: the element's radius times the atom scale
	/// preference, whatever the style. Bonds are laid out against it.
	float sphereRadius = 0.0f;
	/// The radius of what the renderer draws at the atom, after the style: the
	/// sphere radius in ball-and-stick; in wireframe the bond radius, which
	/// rounds the ends of the bonds (the atom itself is not drawn). Labels
	/// stand off from it and picking an atom uses it. The highlight and ghost
	/// outlines are drawn a hair (1%) outside it.
	float drawnRadius = 0.0f;
	/// A sphere of drawnRadius is drawn for the atom: it is visible, big
	/// enough to see, not left out as a wireframe EFP fragment, and the style
	/// is not wireframe.
	bool sphereDrawn = true;
	SceneColor color;
	bool visible = true;
	bool selected = false;
	bool symmetryUnique = true;
	bool effectiveFragment = false;
	short patternIndex = 0;
	std::string elementLabel;
	/// Highlighting is on and this atom is not selected.
	bool subdued = false;
	/// Symmetry editing is on and this atom is not symmetry unique: drawn as a
	/// stippled outline in the scene's foreground colour, not pickable.
	bool ghost = false;

	ScenePickId PickId() const {
		return index < 0 ? ScenePickId() : ScenePickId::Atom(static_cast<uint32_t>(index));
	}
	/// Clicking the atom picks it: its sphere is drawn and it is not a ghost.
	bool IsPickable() const {return sphereDrawn && !ghost;}
};

struct SceneBond {
	/// Index of the bond in the model's frame (Frame::Bonds).
	long index = -1;
	/// Model indices of the two atoms (SceneAtom::index).
	long atom1 = -1;
	long atom2 = -1;
	BondOrder order = BondOrder::kSingleBond;
	float radius = 0.0f;
	SceneColor color1;
	SceneColor color2;
	bool selected = false;
	bool visible = true;
	/// Highlighting is on and this bond is not selected.
	bool subdued = false;
	/// False when symmetry editing is on and an end atom is not symmetry unique.
	bool pickable = true;
	/// Colour of the sphere chain that draws hydrogen bonds and the dotted
	/// pipe of aromatic bonds.
	SceneColor sphereColor;
	/// Where along the bond (0 at atom1, 1 at atom2) color1 gives way to
	/// color2: the middle of the part not hidden inside the two atoms.
	float splitFraction = 0.5f;
	/// Close the end at atom1 / atom2 with a cap: that atom is not drawn as a
	/// sphere there (wireframe, symmetry ghost or EFP wireframe).
	bool capAtom1 = false;
	bool capAtom2 = false;
	/// The fragmentation severs the bond (only with colorByFragment): it is
	/// drawn as two closed stubs, color1 from atom1 up to gapStart and color2
	/// from gapEnd to atom2, both fractions of the way from atom1 to atom2.
	bool cut = false;
	float gapStart = 0.5f;
	float gapEnd = 0.5f;
	/// The halves differ in colour and are drawn so whatever colorBondHalves
	/// says. Only set with colorByFragment: a bond inside the picked union can
	/// join two fragments, or a shared atom.
	bool twoColors = false;

	ScenePickId PickId() const {
		return index < 0 ? ScenePickId() : ScenePickId::Bond(static_cast<uint32_t>(index));
	}
	/// Clicking the bond picks it: it is drawn and not between symmetry ghosts.
	bool IsPickable() const {return visible && pickable;}
};

/// A place on an atom where the builder can attach a bond, drawn as a short
/// red rod from the atom's centre. Only in edit mode (SceneDisplayState::
/// showBondSites); the sites of an atom follow from its coordination number,
/// lone pairs and the bonds it has. Atoms that are not drawn as spheres, and
/// symmetry ghosts, have none.
struct SceneBondSite {
	/// Index of the atom (SceneAtom::index).
	long atomIndex = -1;
	/// The site on the atom, counted from 0 (BondSite::site).
	int site = 0;
	/// The atom's centre, where the rod starts.
	CPoint3D position;
	/// Unit vector along the rod.
	CPoint3D direction;
	/// Length of the rod: it ends a diameter of the atom's sphere from the
	/// centre.
	float length = 0.0f;
	float radius = 0.0f;
	SceneColor color;

	ScenePickId PickId() const {
		return (atomIndex < 0 || site < 0)
			? ScenePickId()
			: ScenePickId::BondSite(static_cast<uint32_t>(atomIndex),
									static_cast<uint32_t>(site));
	}
};

/// The hydrogen that stands in for a cut bond of the picked fragments, drawn
/// as a small white sphere in the gap of the bond. It is a symbol, not the
/// position metalquicha gives the hydrogen (on the line to the atom that is
/// gone, at a distance it scales). It is not an atom: it has no index and is
/// not picked.
struct SceneFragmentCap {
	/// Index of the atom (SceneAtom::index) it caps.
	long atomIndex = -1;
	/// Index of the cut bond (SceneBond::index).
	long bondIndex = -1;
	CPoint3D position;
	float radius = 0.0f;
	SceneColor color;
};

/// A flat, unlit ring of one colour around an atom, to make it stand out:
/// the inside of a sphere larger than the atom, so the atom covers its middle
/// from every direction. It is not picked.
struct SceneAtomHalo {
	/// Index of the atom (SceneAtom::index) it rings.
	long atomIndex = -1;
	CPoint3D position;
	float radius = 0.0f;
	SceneColor color;
};

/// What a vector arrow shows.
enum class SceneVectorKind {
	NormalMode,
	Gradient
};

struct SceneVector {
	/// Index of the atom (SceneAtom::index) the arrow belongs to. Arrows are
	/// not picked.
	long atomIndex = -1;
	CPoint3D origin;
	CPoint3D direction;
	float width = 0.0f;
	SceneColor color;
	SceneVectorKind kind = SceneVectorKind::NormalMode;
	/// Distance along the direction from origin to where the arrow starts, to
	/// clear the atom's sphere (zero when no sphere is drawn, in wireframe).
	float startOffset = 0.0f;
};

/// The kind of measurement or mark an annotation draws. The values are those
/// of AnnotationType (MyTypes.h), which scene dumps print.
enum class SceneAnnotationType : int {
	Unknown = 0,
	Marker = 1,
	Length = 2,
	Angle = 3,
	Dihedral = 4
};

static_assert(
	EnumValue(SceneAnnotationType::Marker) == EnumValue(AnnotationType::MP_ANNOTATION_MARKER) &&
		EnumValue(SceneAnnotationType::Length) == EnumValue(AnnotationType::MP_ANNOTATION_LENGTH) &&
		EnumValue(SceneAnnotationType::Angle) == EnumValue(AnnotationType::MP_ANNOTATION_ANGLE) &&
		EnumValue(SceneAnnotationType::Dihedral) ==
			EnumValue(AnnotationType::MP_ANNOTATION_DIHEDRAL),
	"SceneAnnotationType must follow AnnotationType");

/// Converts the type of a model annotation; one this scene does not know is
/// Unknown.
SceneAnnotationType ToSceneAnnotationType(AnnotationType annotationType);

struct SceneAnnotation {
	/// Index in the model's list of annotations (MoleculeData::Annotations);
	/// invalid annotations are left out, so not a position in Scene::annotations.
	long index = -1;
	SceneAnnotationType type = SceneAnnotationType::Unknown;
	std::vector<long> atomIds;
	std::vector<CPoint3D> points;
	float value = 0.0f;
	float bondWidth = 0.0f;
	float bondOffset = 0.0f;
	float markerRadius = 0.0f;
	/// Width of the lines and dashes the annotation is drawn with.
	float lineWidth = 0.0f;
	/// Text scale of the value label.
	float labelSize = 0.0f;
	SceneColor color;

	ScenePickId PickId() const {
		return index < 0 ? ScenePickId() : ScenePickId::Annotation(static_cast<uint32_t>(index));
	}
};

struct SceneLineSegment {
	CPoint3D start;
	CPoint3D end;
};

/// Segments that share a colour and style: one contour level of a 2D surface.
struct SceneLineSet {
	SceneColor color;
	/// Thickness in scene units; 0 asks for a hairline of the backend's
	/// thinnest line.
	float width = 0.0f;
	/// Each segment is drawn as its first half only.
	bool dashed = false;
	std::vector<SceneLineSegment> segments;
};

struct SceneMeshVertex {
	CPoint3D position;
	CPoint3D normal;
	SceneColor color;
};

/// A triangle mesh with everything resolved for drawing: the lobes to show,
/// normals, colours (by value where requested) and alpha. A renderer uploads
/// the vertices and draws the indices; it makes no choices about them.
struct SceneMesh {
	std::vector<SceneMeshVertex> vertices;
	/// Three per triangle, each below vertices.size().
	std::vector<uint32_t> indices;
	/// Draw as lines instead of filled triangles, unlit, at lineWidth.
	bool wireframe = false;
	float lineWidth = 0.0f;
	/// Alpha below one in the vertices: draw after the opaque geometry,
	/// depth sorted.
	bool blended = false;
	/// Names the vertex and index data; changes whenever they do. Together
	/// with SceneSurfaceHeader::surfaceId and meshRevision it is a cache key that
	/// survives scene rebuilds.
	uint64_t contentKey = 0;
};

/// One piece of the curve of a 1D surface plot. The curve stands off the line
/// between the surface's origin and end by a height along the plot's "up"
/// direction, which is perpendicular to the line and faces the viewer, so the
/// renderer works it out from the camera (ProfileUpDirection); everything else
/// is resolved. A point of the segment is base + up * height.
struct SceneProfileSegment {
	CPoint3D baseStart;
	CPoint3D baseEnd;
	float heightStart = 0.0f;
	float heightEnd = 0.0f;
	SceneColor color;
};

/// A rod standing on the line at base, of the given height along up (negative
/// values point the other way), capped with a sphere.
struct SceneProfileStub {
	CPoint3D base;
	float height = 0.0f;
	SceneColor color;
};

/// A sphere on the line of a 1D plot.
struct SceneProfileMarker {
	CPoint3D position;
	SceneColor color;
};

/// What a 1D surface (a value plotted along a line) is drawn from. Empty when
/// the surface holds no usable grid. Radii are in scene units.
struct SceneProfile {
	/// Cylinders joining the curve's samples, in order along the line.
	std::vector<SceneProfileSegment> segments;
	/// Rods marking a non-zero value at the line's two ends.
	std::vector<SceneProfileStub> stubs;
	std::vector<SceneProfileMarker> markers;
	/// Spheres at the line's origin and end (pickable handles).
	float endpointRadius = 0.0f;
	/// Thin cylinder along the line itself.
	float axisRadius = 0.0f;
	float segmentRadius = 0.0f;
	float stubRadius = 0.0f;
	float markerRadius = 0.0f;
};

/// The kind of quantity a surface shows. The values are those of SurfaceType
/// (MyTypes.h), which scene dumps print.
enum class SceneSurfaceType : int {
	None = 0,
	Orbital3D,
	Orbital2D,
	TotalDensity3D,
	TotalDensity2D,
	Mep2D,
	Mep3D,
	Solvent3D,
	General2D,
	General3D,
	Orbital1D,
	TotalDensity1D,
	Mep1D,
	General1D
};

static_assert(
	EnumValue(SceneSurfaceType::Orbital3D) == EnumValue(SurfaceType::kOrb3DType) &&
		EnumValue(SceneSurfaceType::Orbital2D) == EnumValue(SurfaceType::kOrb2DType) &&
		EnumValue(SceneSurfaceType::TotalDensity3D) == EnumValue(SurfaceType::kTotalDensity3D) &&
		EnumValue(SceneSurfaceType::TotalDensity2D) == EnumValue(SurfaceType::kTotalDensity2D) &&
		EnumValue(SceneSurfaceType::Mep2D) == EnumValue(SurfaceType::kMEP2D) &&
		EnumValue(SceneSurfaceType::Mep3D) == EnumValue(SurfaceType::kMEP3D) &&
		EnumValue(SceneSurfaceType::Solvent3D) == EnumValue(SurfaceType::kSolventType3D) &&
		EnumValue(SceneSurfaceType::General2D) == EnumValue(SurfaceType::kGeneral2DSurface) &&
		EnumValue(SceneSurfaceType::General3D) == EnumValue(SurfaceType::kGeneral3DSurface) &&
		EnumValue(SceneSurfaceType::Orbital1D) == EnumValue(SurfaceType::kOrb1DType) &&
		EnumValue(SceneSurfaceType::TotalDensity1D) == EnumValue(SurfaceType::kTotalDensity1D) &&
		EnumValue(SceneSurfaceType::Mep1D) == EnumValue(SurfaceType::kMEP1D) &&
		EnumValue(SceneSurfaceType::General1D) == EnumValue(SurfaceType::kGeneral1D) &&
		EnumValue(SceneSurfaceType::General1D) + 1 == EnumValue(SurfaceType::NumSurfaceTypes),
	"SceneSurfaceType must follow SurfaceType");

/// Converts the type of a model surface; one this scene does not know is None.
SceneSurfaceType ToSceneSurfaceType(SurfaceType type);

/// What every kind of surface record carries. The kinds derive from it only to
/// share these fields: nothing deletes or handles a record through the base.
struct SceneSurfaceHeader {
	/// Position of the surface in the model's frame (Frame::GetSurface), which
	/// names it uniquely.
	long index = -1;
	/// The surface's id in the model (Surface::ID), which links the same
	/// surface across frames. Several surfaces can share one (it is often 0),
	/// so it does not identify a surface within the scene: use index.
	long id = -1;
	/// Identity of the underlying Surface object: the same across scene
	/// rebuilds, never reused by another surface. 0 means unknown.
	unsigned long long surfaceId = 0;
	/// Changes whenever the surface's grid or mesh may have changed. Together
	/// with surfaceId it names the mesh data, so renderers can cache on it
	/// instead of on addresses of vectors in the record (rebuilt every scene).
	unsigned long long meshRevision = 0;
	SceneSurfaceType type = SceneSurfaceType::None;
	std::string label;
	bool visible = true;
};

/// A value plotted along a line between two points.
struct SceneSurface1D : SceneSurfaceHeader {
	CPoint3D origin;
	CPoint3D end;
	long gridPoints = 0;
	bool contourBothPosNeg = false;
	float gridScale = 1.0f;
	float maxValue = 0.0f;
	float contourValue = 0.0f;
	float gridMinimum = 0.0f;
	float gridMaximum = 0.0f;
	SceneColor positiveColor;
	SceneColor negativeColor;
	std::vector<float> grid;
	/// The plot along the line, resolved.
	SceneProfile profile;
};

/// Values on a square grid in a plane, drawn as contour lines.
struct SceneSurface2D : SceneSurfaceHeader {
	CPoint3D origin;
	CPoint3D xIncrement;
	CPoint3D yIncrement;
	/// Points along each side of the (square) grid.
	long gridPoints = 0;
	long contourCount = 0;
	bool contourBothPosNeg = false;
	bool showZeroContour = false;
	bool showPlottingPlane = false;
	bool dashedContours = false;
	float maxValue = 0.0f;
	float contourValue = 0.0f;
	float gridMinimum = 0.0f;
	float gridMaximum = 0.0f;
	SceneColor positiveColor;
	SceneColor negativeColor;
	std::vector<float> grid;
	/// The contour lines, already traced and coloured. Empty when the contour
	/// settings give no valid levels.
	std::vector<SceneLineSet> contourLines;
};

/// An isosurface of a 3D grid: the raw contour mesh the model computed, and
/// the triangle mesh resolved from it for drawing.
struct SceneSurface3D : SceneSurfaceHeader {
	bool solid = true;
	bool colorByValue = false;
	bool useSurfaceNormals = false;
	bool contourBothPosNeg = false;
	bool rgbColoration = false;
	bool invertColoration = false;
	int transparency = 0;
	float contourValue = 0.0f;
	float maxValue = 0.0f;
	float gridMinimum = 0.0f;
	float gridMaximum = 0.0f;
	long targetOrb = -1;
	CPoint3D origin;
	float xIncrement = 0.0f;
	float yIncrement = 0.0f;
	float zIncrement = 0.0f;
	long xGridPoints = 0;
	long yGridPoints = 0;
	long zGridPoints = 0;
	long positiveTriangles = 0;
	long negativeTriangles = 0;
	SceneColor positiveColor;
	SceneColor negativeColor;
	std::vector<float> grid;
	std::vector<float> vertexValues;
	std::vector<CPoint3D> vertices;
	std::vector<CPoint3D> normals;
	std::vector<long> triangles;
	/// The resolved triangle mesh (empty when nothing is drawn).
	SceneMesh mesh;
};

/// One surface of the model, of whichever kind. Scene::surfaces keeps them in
/// the model's order.
using SceneSurface = std::variant<SceneSurface1D, SceneSurface2D, SceneSurface3D>;

/// The fields every kind shares.
inline const SceneSurfaceHeader & SurfaceHeader(const SceneSurface & surface) {
	return std::visit([](const auto & kind) -> const SceneSurfaceHeader & {return kind;},
					  surface);
}

/// A handle of a 1D surface: one of the spheres at its two ends, which can be
/// picked and dragged. The other surfaces have no handles.
inline ScenePickId SurfaceHandlePickId(const SceneSurface & surface, uint32_t handle) {
	const long index = SurfaceHeader(surface).index;
	return (index < 0 || !std::holds_alternative<SceneSurface1D>(surface) ||
			handle >= kSurfaceHandleCount)
		? ScenePickId()
		: ScenePickId::Surface(static_cast<uint32_t>(index), handle);
}

/// 1, 2 or 3: the number of dimensions of the surface's grid.
inline int SurfaceDimensions(const SceneSurface & surface) {
	return static_cast<int>(surface.index()) + 1;
}

struct SceneSymmetryElement {
	long id = -1;
	CPoint3D origin;
	CPoint3D xAxis;
	CPoint3D yAxis;
	CPoint3D zAxis;
};

struct SceneAxis {
	long id = -1;
	CPoint3D start;
	CPoint3D direction;
	float length = 0.0f;
	float width = 0.0f;
	std::string label;
};

enum class SceneSymmetryPrimitiveType {
	Plane,
	RotationAxis,
	InversionPoint
};

struct SceneSymmetryPrimitive {
	long id = -1;
	SceneSymmetryPrimitiveType type = SceneSymmetryPrimitiveType::Plane;
	CPoint3D origin;
	CPoint3D p1;
	CPoint3D p2;
	int order = 0;
};

enum class SceneOverlaySpace {
	Screen,
	World
};

struct SceneOverlay {
	long id = -1;
	/// The atom a label belongs to (SceneAtom::index): picking the label
	/// picks the atom. -1 for other overlays.
	long atomIndex = -1;
	SceneOverlaySpace space = SceneOverlaySpace::Screen;
	std::string text;
	float x = 0.0f;
	float y = 0.0f;
	CPoint3D origin;
	float offset = 0.0f;
	float scale = 0.0f;
	SceneColor color;
};

class Scene {
public:
	SceneAtomStyle atomStyle = SceneAtomStyle::BallAndStick;
	bool symbolLabels = false;
	bool numberLabels = false;
	bool showAtomPatterns = false;
	bool colorBondHalves = false;
	bool showEfpWireframe = false;
	bool showAxes = false;
	bool showSymmetryElements = false;
	/// Black or white, whichever contrasts with the background: axes,
	/// annotations and symmetry ghosts.
	SceneColor foreground;
	bool highlightSelection = false;
	bool symmetryEdit = false;
	bool showBondSites = false;
	bool colorByFragment = false;
	std::vector<long> pickedFragments;
	std::vector<SceneAtom> atoms;
	std::vector<SceneBond> bonds;
	/// Ascending by atom index; empty unless showBondSites.
	std::vector<SceneBondSite> bondSites;
	/// Empty unless colorByFragment with picked fragments of a fragmentation
	/// whose caps are hydrogens.
	std::vector<SceneFragmentCap> fragmentCaps;
	/// What SceneDisplayState::haloAtoms asked for.
	std::vector<long> haloAtoms;
	std::vector<SceneColor> haloColors;
	/// Ascending by atom index: the haloAtoms that are visible and no ghosts.
	std::vector<SceneAtomHalo> atomHalos;
	std::vector<SceneVector> vectors;
	std::vector<SceneAnnotation> annotations;
	std::vector<SceneSurface> surfaces;
	std::vector<SceneAxis> axes;
	std::vector<SceneSymmetryElement> symmetryElements;
	std::vector<SceneSymmetryPrimitive> symmetryPrimitives;
	std::vector<SceneOverlay> overlays;

	/// The atom with this model index, or null when the model's atom is not in
	/// the scene (untyped atoms are left out, so indices do not index `atoms`).
	/// Needs `atoms` in ascending order of index, as the builder makes it.
	const SceneAtom * FindAtom(long index) const;

	std::string Dump(void) const;
};

class MoleculeData;
class WinPrefs;
class Bond;
class mpAtom;
class Frame;
class DataGroup;
class Surface;
class Surf1DBase;
class Surf2DBase;
class Surf3DBase;

class SceneBuilder {
public:
	static Scene BuildMolecularGeometry(const MoleculeData & data, const WinPrefs & prefs,
										const SceneDisplayState & state = SceneDisplayState());
	/// A scene holding one bond and its two atoms (ids 0 and 1), for drawing a
	/// bond that is not part of a model, such as the builder preview.
	static Scene BuildBond(const Bond & bond, const mpAtom & atom1, const mpAtom & atom2,
						   const WinPrefs & prefs,
						   const SceneDisplayState & state = SceneDisplayState());
	/// The free bonding sites of an atom of the frame, for the builder: those
	/// its coordination number and lone pair count leave open given the bonds
	/// it has (hydrogen bonds do not count), and where each points. Empty for
	/// an atom with no coordination number or with all its bonds made. The
	/// atom must be a valid index of the frame, as must the atoms of its bonds.
	static std::vector<BondSite> BondSiteDirections(const Frame & frame, long atomIndex);
	/// The direction of one site of BondSiteDirections; none when the atom
	/// has no such free site.
	static std::optional<CPoint3D> BondSiteDirection(const Frame & frame, long atomIndex,
													 int site);
	/// The colour of each fragment of the molecule's fragmentation, as the
	/// scene paints its atoms.
	static std::vector<SceneColor> FragmentColors(const MoleculeData & data);
	static std::vector<SceneAnnotation> BuildAnnotations(const MoleculeData & data,
														 const WinPrefs & prefs);
	static Scene Build(const MoleculeData & data, const WinPrefs & prefs);
	static Scene Build(const MoleculeData & data, const WinPrefs & prefs,
					   const std::vector<SceneOverlay> & overlays);
	/// previous, when given, is the scene last built for the same model: 3D
	/// surfaces whose id, mesh revision and every setting that shapes the mesh
	/// are unchanged take their resolved mesh from it instead of resolving it
	/// again (see CanReuseSurfaceMesh). It is only read, and may be null.
	static Scene BuildForDisplay(const MoleculeData & data, const WinPrefs & prefs,
								 const SceneDisplayState & state = SceneDisplayState(),
								 const Scene * previous = nullptr);

private:
	static Scene BuildInternal(const MoleculeData & data, const WinPrefs & prefs,
							   const std::vector<SceneOverlay> & overlays,
							   const SceneDisplayState & state,
							   bool captureThreeDimensionalGrid,
							   const Scene * previous);
	static void AddBondSites(const Frame & frame, Scene & scene);
	static void ColorFragments(const MoleculeData & data, const Frame & frame, Scene & scene);
	static void AddAtomHalos(Scene & scene);
	static void AddAxes(const MoleculeData & data, Scene & scene);
	static void AddSymmetryPrimitives(const DataGroup & group, float maxSize,
									  Scene & scene);
	static void AddSymmetryElements(const MoleculeData & data, Scene & scene);
	static void AddAtomLabels(const MoleculeData & data, const WinPrefs & prefs,
							  Scene & scene);
	static void AddVibrationVectors(const MoleculeData & data, const WinPrefs & prefs,
									const Frame & frame, Scene & scene);
	static void AddGradientVectors(const WinPrefs & prefs, const Frame & frame,
								   Scene & scene);
	/// The record for one model surface; none for a surface of no known kind.
	static std::optional<SceneSurface> BuildSurface(const Surface & base, long index,
													const WinPrefs & prefs,
													bool captureThreeDimensionalGrid,
													const Scene * previous);
	static void FillSurface1D(const Surf1DBase & surface, SceneSurface1D & built);
	static void FillSurface2D(const Surf2DBase & surface, const WinPrefs & prefs,
							  SceneSurface2D & built);
	static void FillSurface3D(const Surf3DBase & surface, const Surface & base,
							  const WinPrefs & prefs, bool captureGrid,
							  const Scene * previous, SceneSurface3D & built);
};

#endif

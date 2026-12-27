#include "Scene.h"

#include "BondSites.h"
#include "Frame.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "SceneSurfaceGeometry.h"
#include "SurfaceTypes.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <utility>

namespace {

SceneColor FromRGB(const RGBColor & color, float alpha = 1.0f) {
	return SceneColor{
		color.red / 65535.0f,
		color.green / 65535.0f,
		color.blue / 65535.0f,
		alpha
	};
}

void DumpPoint(std::ostream & out, const CPoint3D & point) {
	out << point.x << " " << point.y << " " << point.z;
}

void DumpColor(std::ostream & out, const SceneColor & color) {
	out << color.r << " " << color.g << " " << color.b << " " << color.a;
}

/// Every field the dump prints for a surface, whichever kind it is. A kind
/// without a field prints the value a default-constructed record held before
/// the kinds were split, so the dump format did not change.
struct SurfaceDumpRow {
	const SceneSurfaceHeader * header = nullptr;
	int dimensions = 0;
	bool solid = true;
	bool colorByValue = false;
	bool normals = false;
	bool bothSigns = false;
	bool zeroContour = false;
	bool plottingPlane = false;
	bool dashedContours = false;
	bool rgbColoration = false;
	bool invertColoration = false;
	long targetOrb = -1;
	int transparency = 0;
	float contour = 0.0f;
	float gridScale = 1.0f;
	float maxValue = 0.0f;
	float gridMinimum = 0.0f;
	float gridMaximum = 0.0f;
	CPoint3D origin;
	CPoint3D end;
	CPoint3D xIncrement;
	CPoint3D yIncrement;
	float zIncrement = 0.0f;
	long xGridPoints = 0;
	long yGridPoints = 0;
	long zGridPoints = 0;
	long contourCount = 0;
	long positiveTriangles = 0;
	long negativeTriangles = 0;
	SceneColor positiveColor;
	SceneColor negativeColor;
	const std::vector<float> * grid = nullptr;
	const std::vector<float> * vertexValues = nullptr;
	const std::vector<CPoint3D> * vertices = nullptr;
	const std::vector<CPoint3D> * normalVectors = nullptr;
	const std::vector<long> * triangles = nullptr;
};

SurfaceDumpRow MakeDumpRow(const SceneSurface1D & surface) {
	SurfaceDumpRow row;
	row.header = &surface;
	row.dimensions = 1;
	row.bothSigns = surface.contourBothPosNeg;
	row.gridScale = surface.gridScale;
	row.maxValue = surface.maxValue;
	row.contour = surface.contourValue;
	row.gridMinimum = surface.gridMinimum;
	row.gridMaximum = surface.gridMaximum;
	row.origin = surface.origin;
	row.end = surface.end;
	row.xGridPoints = surface.gridPoints;
	row.positiveColor = surface.positiveColor;
	row.negativeColor = surface.negativeColor;
	row.grid = &surface.grid;
	return row;
}

SurfaceDumpRow MakeDumpRow(const SceneSurface2D & surface) {
	SurfaceDumpRow row;
	row.header = &surface;
	row.dimensions = 2;
	row.bothSigns = surface.contourBothPosNeg;
	row.zeroContour = surface.showZeroContour;
	row.plottingPlane = surface.showPlottingPlane;
	row.dashedContours = surface.dashedContours;
	row.maxValue = surface.maxValue;
	row.contour = surface.contourValue;
	row.gridMinimum = surface.gridMinimum;
	row.gridMaximum = surface.gridMaximum;
	row.origin = surface.origin;
	row.xIncrement = surface.xIncrement;
	row.yIncrement = surface.yIncrement;
	row.xGridPoints = surface.gridPoints;
	row.yGridPoints = surface.gridPoints;
	row.contourCount = surface.contourCount;
	row.positiveColor = surface.positiveColor;
	row.negativeColor = surface.negativeColor;
	row.grid = &surface.grid;
	return row;
}

SurfaceDumpRow MakeDumpRow(const SceneSurface3D & surface) {
	SurfaceDumpRow row;
	row.header = &surface;
	row.dimensions = 3;
	row.solid = surface.solid;
	row.colorByValue = surface.colorByValue;
	row.normals = surface.useSurfaceNormals;
	row.bothSigns = surface.contourBothPosNeg;
	row.rgbColoration = surface.rgbColoration;
	row.invertColoration = surface.invertColoration;
	row.targetOrb = surface.targetOrb;
	row.transparency = surface.transparency;
	row.contour = surface.contourValue;
	row.maxValue = surface.maxValue;
	row.gridMinimum = surface.gridMinimum;
	row.gridMaximum = surface.gridMaximum;
	row.origin = surface.origin;
	row.xIncrement.x = surface.xIncrement;
	row.yIncrement.y = surface.yIncrement;
	row.zIncrement = surface.zIncrement;
	row.xGridPoints = surface.xGridPoints;
	row.yGridPoints = surface.yGridPoints;
	row.zGridPoints = surface.zGridPoints;
	row.positiveTriangles = surface.positiveTriangles;
	row.negativeTriangles = surface.negativeTriangles;
	row.positiveColor = surface.positiveColor;
	row.negativeColor = surface.negativeColor;
	row.grid = &surface.grid;
	row.vertexValues = &surface.vertexValues;
	row.vertices = &surface.vertices;
	row.normalVectors = &surface.normals;
	row.triangles = &surface.triangles;
	return row;
}

template <class T>
void DumpList(std::ostream & out, const std::vector<T> * values) {
	out << (values ? values->size() : 0);
}

void DumpSurfaceRow(std::ostream & out, const SurfaceDumpRow & row) {
	const SceneSurfaceHeader & header = *row.header;
	const auto flag = [](bool value) {return value ? "true" : "false";};
	out << "surface " << header.id << " dimensions " << row.dimensions
		<< " type " << static_cast<int>(header.type)
		<< " label " << std::quoted(header.label)
		<< " visible " << flag(header.visible)
		<< " solid " << flag(row.solid)
		<< " color_by_value " << flag(row.colorByValue)
		<< " normals " << flag(row.normals)
		<< " both_signs " << flag(row.bothSigns)
		<< " zero_contour " << flag(row.zeroContour)
		<< " plotting_plane " << flag(row.plottingPlane)
		<< " dashed_contours " << flag(row.dashedContours)
		<< " rgb_coloration " << flag(row.rgbColoration)
		<< " invert_coloration " << flag(row.invertColoration)
		<< " target_orb " << row.targetOrb
		<< " transparency " << row.transparency
		<< " contour " << row.contour
		<< " grid_scale " << row.gridScale
		<< " max_value " << row.maxValue
		<< " grid_range " << row.gridMinimum << " " << row.gridMaximum
		<< " origin ";
	DumpPoint(out, row.origin);
	out << " end ";
	DumpPoint(out, row.end);
	out << " x_increment ";
	DumpPoint(out, row.xIncrement);
	out << " y_increment ";
	DumpPoint(out, row.yIncrement);
	out << " z_increment " << row.zIncrement
		<< " grid " << row.xGridPoints << " " << row.yGridPoints << " " << row.zGridPoints
		<< " contours " << row.contourCount
		<< " triangles " << row.positiveTriangles << " " << row.negativeTriangles
		<< " colors ";
	DumpColor(out, row.positiveColor);
	out << " ";
	DumpColor(out, row.negativeColor);
	out << "\n";
	out << "surface_grid " << header.id << " ";
	DumpList(out, row.grid);
	if (row.grid) for (float value : *row.grid) out << " " << value;
	out << "\n";
	out << "surface_vertex_values " << header.id << " ";
	DumpList(out, row.vertexValues);
	if (row.vertexValues) for (float value : *row.vertexValues) out << " " << value;
	out << "\n";
	out << "surface_vertices " << header.id << " ";
	DumpList(out, row.vertices);
	if (row.vertices) {
		for (const CPoint3D & point : *row.vertices) {
			out << " ";
			DumpPoint(out, point);
		}
	}
	out << "\n";
	out << "surface_normals " << header.id << " ";
	DumpList(out, row.normalVectors);
	if (row.normalVectors) {
		for (const CPoint3D & point : *row.normalVectors) {
			out << " ";
			DumpPoint(out, point);
		}
	}
	out << "\n";
	out << "surface_triangles " << header.id << " ";
	DumpList(out, row.triangles);
	if (row.triangles) for (long index : *row.triangles) out << " " << index;
	out << "\n";
}

void DumpSurfaceDetail(std::ostream & out, const SceneSurface1D & surface) {
	const SceneProfile & profile = surface.profile;
	out << "surface_profile " << surface.id
		<< " segments " << profile.segments.size()
		<< " stubs " << profile.stubs.size()
		<< " markers " << profile.markers.size()
		<< " radii " << profile.endpointRadius << " " << profile.axisRadius
		<< " " << profile.segmentRadius << " " << profile.stubRadius
		<< " " << profile.markerRadius << "\n";
	out << "profile_heights " << surface.id;
	for (const SceneProfileSegment & segment : profile.segments)
		out << " " << segment.heightStart;
	if (!profile.segments.empty()) out << " " << profile.segments.back().heightEnd;
	out << "\nprofile_reds " << surface.id;
	for (const SceneProfileSegment & segment : profile.segments)
		out << " " << segment.color.r;
	out << "\n";
	for (const SceneProfileStub & stub : profile.stubs) {
		out << "profile_stub " << surface.id << " base ";
		DumpPoint(out, stub.base);
		out << " height " << stub.height << "\n";
	}
	for (const SceneProfileMarker & marker : profile.markers) {
		out << "profile_marker " << surface.id << " at ";
		DumpPoint(out, marker.position);
		out << "\n";
	}
}

void DumpSurfaceDetail(std::ostream & out, const SceneSurface2D & surface) {
	out << "surface_contour_lines " << surface.id << " " << surface.contourLines.size() << "\n";
	for (const SceneLineSet & set : surface.contourLines) {
		out << "contour_set color ";
		DumpColor(out, set.color);
		out << " width " << set.width
			<< " dashed " << (set.dashed ? "true" : "false")
			<< " segments " << set.segments.size() << "\n";
	}
}

void DumpSurfaceDetail(std::ostream & out, const SceneSurface3D & surface) {
	// Counts and per-channel sums of the resolved mesh stand in for its
	// vertices; colours are summed in 1/65535 steps.
	unsigned long long sums[4] = {0, 0, 0, 0};
	for (const SceneMeshVertex & vertex : surface.mesh.vertices) {
		const float channels[4] = {vertex.color.r, vertex.color.g,
								   vertex.color.b, vertex.color.a};
		for (int k = 0; k < 4; k++) {
			sums[k] += static_cast<unsigned long long>(
				std::max(0.0f, std::min(channels[k], 1.0f)) * 65535.0f + 0.5f);
		}
	}
	out << "surface_mesh " << surface.id
		<< " vertices " << surface.mesh.vertices.size()
		<< " triangles " << surface.mesh.indices.size() / 3
		<< " wireframe " << (surface.mesh.wireframe ? "true" : "false")
		<< " blended " << (surface.mesh.blended ? "true" : "false")
		<< " line_width " << surface.mesh.lineWidth
		<< " color_sums " << sums[0] << " " << sums[1] << " " << sums[2]
		<< " " << sums[3] << "\n";
}

void DumpSurface(std::ostream & out, const SceneSurface & surface) {
	std::visit([&out](const auto & kind) {
		DumpSurfaceRow(out, MakeDumpRow(kind));
		DumpSurfaceDetail(out, kind);
	}, surface);
}

long SafeGridCount(long capacity, long x, long y = 1, long z = 1) {
	if (capacity <= 0 || x <= 0 || y <= 0 || z <= 0) return 0;
	if (x > capacity / y) return 0;
	const long xy = x * y;
	if (xy > capacity / z) return 0;
	return xy * z;
}

void CopyGrid(const float * grid, long count, std::vector<float> & target) {
	if (!grid || count <= 0) return;
	target.assign(grid, grid + count);
}

} // namespace

const SceneAtom * Scene::FindAtom(long index) const {
	// Atoms are in model order, so the indices ascend.
	const auto found = std::lower_bound(atoms.begin(), atoms.end(), index,
		[](const SceneAtom & atom, long wanted) {return atom.index < wanted;});
	return (found != atoms.end() && found->index == index) ? &*found : nullptr;
}

std::string Scene::Dump(void) const {
	std::ostringstream out;
	out << std::setprecision(9);
	out << "scene_version: 1\n";
	out << "atom_style: " << (atomStyle == SceneAtomStyle::Wireframe ? "wireframe" : "ball-and-stick") << "\n";
	out << "symbol_labels: " << (symbolLabels ? "true" : "false") << "\n";
	out << "number_labels: " << (numberLabels ? "true" : "false") << "\n";
	out << "show_atom_patterns: " << (showAtomPatterns ? "true" : "false") << "\n";
	out << "color_bond_halves: " << (colorBondHalves ? "true" : "false") << "\n";
	out << "show_efp_wireframe: " << (showEfpWireframe ? "true" : "false") << "\n";
	out << "show_axes: " << (showAxes ? "true" : "false") << "\n";
	out << "show_symmetry_elements: " << (showSymmetryElements ? "true" : "false") << "\n";
	out << "foreground: ";
	DumpColor(out, foreground);
	out << "\n";
	out << "highlight_selection: " << (highlightSelection ? "true" : "false") << "\n";
	out << "symmetry_edit: " << (symmetryEdit ? "true" : "false") << "\n";
	out << "atoms: " << atoms.size() << "\n";
	for (const SceneAtom & atom : atoms) {
		out << "atom " << atom.index << " type " << atom.atomType
			<< " pos " << atom.position.x << " " << atom.position.y << " " << atom.position.z
			<< " radius " << atom.drawnRadius
			<< " color " << atom.color.r << " " << atom.color.g << " " << atom.color.b
			<< " visible " << (atom.visible ? "true" : "false")
			<< " selected " << (atom.selected ? "true" : "false")
			<< " symmetry_unique " << (atom.symmetryUnique ? "true" : "false")
			<< " efp " << (atom.effectiveFragment ? "true" : "false")
			<< " pattern " << atom.patternIndex
			<< " label " << std::quoted(atom.elementLabel) << "\n";
	}
	out << "bonds: " << bonds.size() << "\n";
	for (const SceneBond & bond : bonds) {
		out << "bond " << bond.index << " " << bond.atom1 << " " << bond.atom2
			<< " order " << static_cast<int>(bond.order)
			<< " radius " << bond.radius
			<< " color1 " << bond.color1.r << " " << bond.color1.g << " " << bond.color1.b
			<< " color2 " << bond.color2.r << " " << bond.color2.g << " " << bond.color2.b
			<< " selected " << (bond.selected ? "true" : "false")
			<< " visible " << (bond.visible ? "true" : "false")
			<< " split " << bond.splitFraction
			<< " caps " << (bond.capAtom1 ? 1 : 0) << " " << (bond.capAtom2 ? 1 : 0)
			<< " sphere_color " << bond.sphereColor.r << " " << bond.sphereColor.g
			<< " " << bond.sphereColor.b << "\n";
	}
	out << "vectors: " << vectors.size() << "\n";
	for (const SceneVector & vector : vectors) {
		out << "vector " << vector.atomIndex << " kind " << (vector.kind == SceneVectorKind::Gradient ? "gradient" : "normal-mode")
			<< " origin ";
		DumpPoint(out, vector.origin);
		out << " direction ";
		DumpPoint(out, vector.direction);
		out << " width " << vector.width;
		out << " color ";
		DumpColor(out, vector.color);
		out << "\n";
	}
	out << "annotations: " << annotations.size() << "\n";
	for (const SceneAnnotation & annotation : annotations) {
		out << "annotation " << annotation.index << " type " << static_cast<int>(annotation.type)
			<< " atoms";
		for (long atomId : annotation.atomIds) out << " " << atomId;
		out << " points " << annotation.points.size();
		for (const CPoint3D & point : annotation.points) {
			out << " ";
			DumpPoint(out, point);
		}
		out << " value " << annotation.value
			<< " bond_width " << annotation.bondWidth
			<< " bond_offset " << annotation.bondOffset
			<< " marker_radius " << annotation.markerRadius
			<< " line_width " << annotation.lineWidth
			<< " label_size " << annotation.labelSize
			<< " color ";
		DumpColor(out, annotation.color);
		out << "\n";
	}
	out << "surfaces: " << surfaces.size() << "\n";
	for (const SceneSurface & surface : surfaces) DumpSurface(out, surface);
	out << "symmetry_elements: " << symmetryElements.size() << "\n";
	for (const SceneSymmetryElement & element : symmetryElements) {
		out << "symmetry " << element.id << " origin ";
		DumpPoint(out, element.origin);
		out << " x_axis ";
		DumpPoint(out, element.xAxis);
		out << " y_axis ";
		DumpPoint(out, element.yAxis);
		out << " z_axis ";
		DumpPoint(out, element.zAxis);
		out << "\n";
	}
	out << "axes: " << axes.size() << "\n";
	for (const SceneAxis & axis : axes) {
		out << "axis " << axis.id << " start ";
		DumpPoint(out, axis.start);
		out << " direction ";
		DumpPoint(out, axis.direction);
		out << " length " << axis.length << " width " << axis.width
			<< " label " << std::quoted(axis.label) << "\n";
	}
	out << "symmetry_primitives: " << symmetryPrimitives.size() << "\n";
	for (const SceneSymmetryPrimitive & primitive : symmetryPrimitives) {
		const char * type = "plane";
		switch (primitive.type) {
			case SceneSymmetryPrimitiveType::Plane: type = "plane"; break;
			case SceneSymmetryPrimitiveType::RotationAxis: type = "rotation_axis"; break;
			case SceneSymmetryPrimitiveType::InversionPoint: type = "inversion_point"; break;
		}
		out << "symmetry_primitive " << primitive.id << " type " << type
			<< " origin ";
		DumpPoint(out, primitive.origin);
		out << " p1 ";
		DumpPoint(out, primitive.p1);
		out << " p2 ";
		DumpPoint(out, primitive.p2);
		out << " order " << primitive.order << "\n";
	}
	out << "overlays: " << overlays.size() << "\n";
	for (const SceneOverlay & overlay : overlays) {
		out << "overlay " << overlay.id
			<< " space " << (overlay.space == SceneOverlaySpace::World ? "world" : "screen")
			<< " text " << std::quoted(overlay.text)
			<< " offset " << overlay.offset << " scale " << overlay.scale;
		if (overlay.space == SceneOverlaySpace::World) {
			out << " origin ";
			DumpPoint(out, overlay.origin);
		} else {
			out << " position " << overlay.x << " " << overlay.y;
		}
		out << " color ";
		DumpColor(out, overlay.color);
		out << "\n";
	}
	// Only when shown, so scenes of the other modes dump as they always did.
	if (showBondSites) {
		out << "bond_sites: " << bondSites.size() << "\n";
		for (const SceneBondSite & site : bondSites) {
			out << "bond_site " << site.atomIndex << " " << site.site
				<< " position ";
			DumpPoint(out, site.position);
			out << " direction ";
			DumpPoint(out, site.direction);
			out << " length " << site.length << " radius " << site.radius
				<< " color ";
			DumpColor(out, site.color);
			out << "\n";
		}
	}
	// Only when on, for the same reason.
	if (colorByFragment) {
		out << "picked_fragments:";
		for (long index : pickedFragments) out << " " << index;
		out << "\n";
		for (const SceneBond & bond : bonds)
			if (bond.cut)
				out << "cut_bond " << bond.index << " gap " << bond.gapStart << " " << bond.gapEnd
					<< "\n";
		out << "fragment_caps: " << fragmentCaps.size() << "\n";
		for (const SceneFragmentCap & cap : fragmentCaps) {
			out << "fragment_cap atom " << cap.atomIndex << " bond " << cap.bondIndex
				<< " position ";
			DumpPoint(out, cap.position);
			out << " radius " << cap.radius << " color ";
			DumpColor(out, cap.color);
			out << "\n";
		}
	}
	// Only when there are any, for the same reason.
	for (const SceneAtomHalo & halo : atomHalos) {
		out << "atom_halo " << halo.atomIndex << " position ";
		DumpPoint(out, halo.position);
		out << " radius " << halo.radius << " color ";
		DumpColor(out, halo.color);
		out << "\n";
	}
	return out.str();
}

SceneAnnotationType ToSceneAnnotationType(AnnotationType annotationType) {
	switch (annotationType) {
		case AnnotationType::MP_ANNOTATION_MARKER:
			return SceneAnnotationType::Marker;
		case AnnotationType::MP_ANNOTATION_LENGTH:
			return SceneAnnotationType::Length;
		case AnnotationType::MP_ANNOTATION_ANGLE:
			return SceneAnnotationType::Angle;
		case AnnotationType::MP_ANNOTATION_DIHEDRAL:
			return SceneAnnotationType::Dihedral;
		default: return SceneAnnotationType::Unknown;
	}
}

Scene SceneBuilder::Build(const MoleculeData & data, const WinPrefs & prefs) {
	return Build(data, prefs, std::vector<SceneOverlay>());
}

namespace {

SceneColor ForegroundColor(const WinPrefs & prefs) {
	// White or black, whichever has the better contrast with the background.
	const RGBColor * background = prefs.GetBackgroundColorLoc();
	const long magnitude = static_cast<long>(background->red) + background->green +
		background->blue;
	const float level = magnitude > 70000 ? 0.0f : 1.0f;
	return SceneColor{level, level, level, 1.0f};
}

/// The colour glColor3f(red / 65536.0, ...) made of a preference colour; the
/// legacy bond drawing divides by 65536, unlike FromRGB.
SceneColor FromRGB65536(const RGBColor & color) {
	return SceneColor{
		static_cast<float>(color.red / 65536.0),
		static_cast<float>(color.green / 65536.0),
		static_cast<float>(color.blue / 65536.0),
		1.0f
	};
}

/// Atom spheres smaller than this are not drawn. (A double, as in the legacy
/// renderer: a radius of exactly 0.01f is below it.)
const double kMinimumSphereRadius = 0.01;

/// Radius of the rod that shows a bonding site.
const float kBondSiteRadius = 0.05f;

/// Fragment colours: clear of the grey of unpicked fragments, the slate of
/// shared atoms and the white of the caps, and readable on white and black.
const SceneColor kFragmentPalette[] = {{0.16f, 0.62f, 0.60f, 1.0f}, {0.95f, 0.60f, 0.18f, 1.0f},
									   {0.55f, 0.40f, 0.75f, 1.0f}, {0.52f, 0.74f, 0.25f, 1.0f},
									   {0.90f, 0.45f, 0.68f, 1.0f}, {0.30f, 0.66f, 0.90f, 1.0f},
									   {0.72f, 0.52f, 0.30f, 1.0f}, {0.93f, 0.80f, 0.25f, 1.0f},
									   {0.20f, 0.48f, 0.32f, 1.0f}, {0.66f, 0.66f, 0.90f, 1.0f}};
const std::size_t kFragmentColorCount = sizeof(kFragmentPalette) / sizeof(kFragmentPalette[0]);
const SceneColor kSharedAtomColor{0.40f, 0.45f, 0.55f, 1.0f};
const SceneColor kUnpickedColor{0.80f, 0.80f, 0.80f, 1.0f};
const SceneColor kCapColor{0.97f, 0.97f, 0.97f, 1.0f};

/// The half width of the gap of a cut bond, as a fraction of the part of the
/// bond outside the two atoms; wider where caps go into it.
const float kCutGap = 0.24f;
const float kCappedCutGap = 0.34f;
/// Where a cap sits between the middle of the gap (0) and the stub end (1).
const float kCapInGap = 0.62f;
/// Cap radius in bond radii.
const float kCapRadius = 1.9f;
/// Width of the ring of a SceneAtomHalo, in Angstrom: the same for every
/// element, so that it shows on hydrogens too.
const float kHaloWidth = 0.09f;
/// Its inner radius where no sphere is drawn, in sphere radii.
const float kHaloWireframe = 0.5f;
/// Magenta: no common element's colour, and clear on white and on black.
const SceneColor kHaloColor{1.0f, 0.0f, 0.75f, 1.0f};

SceneAtom MakeAtom(long index, const mpAtom & atom, const WinPrefs & prefs,
				   const SceneDisplayState & state) {
	const short atomType = atom.GetType();
	const long typeIndex = atomType - 1;
	SceneAtom built;
	built.index = index;
	built.atomType = atomType;
	built.position = atom.Position;
	built.sphereRadius = prefs.GetAtomScale() * prefs.GetAtomSize(typeIndex);
	built.drawnRadius = prefs.DrawWireFrame()
		? prefs.GetQD3DBondWidth()
		: built.sphereRadius;
	built.color = FromRGB(*prefs.GetAtomColorLoc(typeIndex));
	built.visible = !atom.GetInvisibility();
	built.selected = atom.GetSelectState();
	built.symmetryUnique = atom.IsSymmetryUnique();
	built.effectiveFragment = atom.IsEffectiveFragment();
	built.patternIndex = prefs.GetAtomPattern(typeIndex);
	built.elementLabel = prefs.GetAtomLabel(typeIndex);
	built.subdued = state.highlightSelection && !built.selected;
	built.ghost = state.symmetryEdit && !built.symmetryUnique;
	built.sphereDrawn = !prefs.DrawWireFrame() && built.visible &&
		!(prefs.ShowEFPWireFrame() && built.effectiveFragment) &&
		!(built.drawnRadius < kMinimumSphereRadius);
	return built;
}

// Derived geometry is worked out in double and rounded to float once, when it
// is stored: with float arithmetic, compilers that fuse multiply-add (arm64
// clang) give other last digits, and scene dumps are compared as text.
double Distance(const CPoint3D & from, const CPoint3D & to) {
	const double x = static_cast<double>(to.x) - from.x;
	const double y = static_cast<double>(to.y) - from.y;
	const double z = static_cast<double>(to.z) - from.z;
	return std::sqrt(x * x + y * y + z * z);
}

/// Position of the colour change along a bond, as a fraction of its length:
/// the middle of the part between the two atom spheres. A bond too short to
/// have a direction splits in the middle.
float SplitFraction(const SceneAtom & atom1, const SceneAtom & atom2) {
	// Float as before, but each square is rounded on its own, so that nothing
	// can be fused (see Distance).
	const auto square = [](float v) { return static_cast<float>(static_cast<double>(v) * v); };
	const CPoint3D d = atom2.position - atom1.position;
	const float length = std::sqrt(square(d.x) + square(d.y) + square(d.z));
	if (!(length > 0.00001f)) return 0.5f;
	const float percent1 = atom1.sphereRadius / length;
	const float percent2 = atom2.sphereRadius / length;
	return static_cast<float>(0.5 + 0.5 * (percent1 - percent2));
}

SceneBond MakeBond(long index, long atom1Id, long atom2Id, const Bond & bond,
				   const mpAtom & atom1, const mpAtom & atom2,
				   const SceneAtom & sceneAtom1, const SceneAtom & sceneAtom2,
				   const WinPrefs & prefs, const SceneDisplayState & state) {
	SceneBond built;
	built.index = index;
	built.atom1 = atom1Id;
	built.atom2 = atom2Id;
	built.order = bond.Order;
	built.radius = prefs.GetQD3DBondWidth();
	if (prefs.ColorBondHalves()) {
		built.color1 = FromRGB(*prefs.GetAtomColorLoc(atom1.GetType() - 1));
		built.color2 = FromRGB(*prefs.GetAtomColorLoc(atom2.GetType() - 1));
	} else {
		built.color1 = FromRGB(*prefs.GetBondColorLoc(EnumValue(bond.Order)));
		built.color2 = built.color1;
	}
	built.selected = bond.GetSelectState();
	built.visible = !atom1.GetInvisibility() && !atom2.GetInvisibility();
	built.subdued = state.highlightSelection && !built.selected;
	built.pickable = !state.symmetryEdit ||
		(sceneAtom1.symmetryUnique && sceneAtom2.symmetryUnique);
	built.sphereColor = FromRGB65536(*prefs.GetBondColorLoc(EnumValue(BondOrder::kHydrogenBond)));
	built.splitFraction = SplitFraction(sceneAtom1, sceneAtom2);
	const bool wireframe = prefs.DrawWireFrame();
	const bool efpWireframe = prefs.ShowEFPWireFrame();
	built.capAtom1 = wireframe || sceneAtom1.ghost ||
		(efpWireframe && sceneAtom1.effectiveFragment);
	built.capAtom2 = wireframe || sceneAtom2.ghost ||
		(efpWireframe && sceneAtom2.effectiveFragment);
	return built;
}

/// Where the arrow of atom index's vector starts along its direction: just
/// inside the atom's sphere (95% of its radius), so the shaft shows no gap and
/// does not poke through; at the atom's centre when no sphere is drawn.
float VectorStartOffset(const Scene & scene, long atomIndex) {
	const SceneAtom * atom = scene.FindAtom(atomIndex);
	if (!atom || scene.atomStyle == SceneAtomStyle::Wireframe) return 0.0f;
	return 0.95f * atom->sphereRadius;
}

void SetSceneStyle(const WinPrefs & prefs, const SceneDisplayState & state, Scene & scene) {
	scene.atomStyle = prefs.DrawWireFrame()
		? SceneAtomStyle::Wireframe
		: SceneAtomStyle::BallAndStick;
	scene.showAtomPatterns = prefs.Show2DPattern();
	scene.colorBondHalves = prefs.ColorBondHalves();
	scene.showEfpWireframe = prefs.ShowEFPWireFrame();
	scene.foreground = ForegroundColor(prefs);
	scene.highlightSelection = state.highlightSelection;
	scene.symmetryEdit = state.symmetryEdit;
	scene.showBondSites = state.showBondSites;
	scene.colorByFragment = state.colorByFragment;
	scene.pickedFragments = state.pickedFragments;
	scene.haloAtoms = state.haloAtoms;
	scene.haloColors = state.haloColors;
}

bool SameColor(const SceneColor & a, const SceneColor & b) {
	return a.r == b.r && a.g == b.g && a.b == b.b && a.a == b.a;
}

CPoint3D Along(const CPoint3D & from, const CPoint3D & to, double fraction) {
	const auto mix = [fraction](float a, float b) {
		return static_cast<float>(a + (static_cast<double>(b) - a) * fraction);
	};
	return CPoint3D(mix(from.x, to.x), mix(from.y, to.y), mix(from.z, to.z));
}

} // namespace

Scene SceneBuilder::BuildMolecularGeometry(const MoleculeData & data, const WinPrefs & prefs,
										   const SceneDisplayState & state) {
	Scene scene;
	SetSceneStyle(prefs, state, scene);

	const Frame * frame = data.GetCurrentFramePtr();
	if (!frame) return scene;

	for (long i = 0; i < frame->GetNumAtoms(); i++) {
		const mpAtom & atom = frame->Atoms[i];
		if (atom.GetType() <= 0) continue;
		scene.atoms.push_back(MakeAtom(i, atom, prefs, state));
	}

	// Atoms are skipped when untyped, so ids do not index scene.atoms.
	std::vector<const SceneAtom *> atomsById(static_cast<size_t>(frame->GetNumAtoms()), nullptr);
	for (const SceneAtom & atom : scene.atoms) atomsById[static_cast<size_t>(atom.index)] = &atom;

	for (long i = 0; i < frame->GetNumBonds(); i++) {
		const Bond & bond = frame->Bonds[i];
		if (bond.Atom1 < 0 || bond.Atom2 < 0 ||
			bond.Atom1 >= frame->GetNumAtoms() ||
			bond.Atom2 >= frame->GetNumAtoms()) continue;

		const SceneAtom * sceneAtom1 = atomsById[static_cast<size_t>(bond.Atom1)];
		const SceneAtom * sceneAtom2 = atomsById[static_cast<size_t>(bond.Atom2)];
		if (!sceneAtom1 || !sceneAtom2) continue;
		scene.bonds.push_back(MakeBond(i, bond.Atom1, bond.Atom2, bond,
									   frame->Atoms[bond.Atom1], frame->Atoms[bond.Atom2],
									   *sceneAtom1, *sceneAtom2, prefs, state));
	}

	if (scene.colorByFragment) ColorFragments(data, *frame, scene);
	if (scene.showBondSites) AddBondSites(*frame, scene);
	AddAtomHalos(scene);
	return scene;
}

Scene SceneBuilder::BuildBond(const Bond & bond, const mpAtom & atom1, const mpAtom & atom2,
							  const WinPrefs & prefs, const SceneDisplayState & state) {
	Scene scene;
	SetSceneStyle(prefs, state, scene);
	if (atom1.GetType() <= 0 || atom2.GetType() <= 0) return scene;
	scene.atoms.push_back(MakeAtom(0, atom1, prefs, state));
	scene.atoms.push_back(MakeAtom(1, atom2, prefs, state));
	scene.bonds.push_back(MakeBond(0, 0, 1, bond, atom1, atom2, scene.atoms[0],
								   scene.atoms[1], prefs, state));
	return scene;
}

Scene SceneBuilder::Build(const MoleculeData & data, const WinPrefs & prefs,
						  const std::vector<SceneOverlay> & overlays) {
	return BuildInternal(data, prefs, overlays, SceneDisplayState(), true, nullptr);
}

Scene SceneBuilder::BuildForDisplay(const MoleculeData & data, const WinPrefs & prefs,
									const SceneDisplayState & state,
									const Scene * previous) {
	return BuildInternal(data, prefs, std::vector<SceneOverlay>(), state, false, previous);
}

std::vector<SceneColor> SceneBuilder::FragmentColors(const MoleculeData & data) {
	std::vector<SceneColor> colors;
	const Frame * frame = data.GetCurrentFramePtr();
	if (!frame) return colors;
	const mmp::Fragmentation fragmentation = data.GetFragmentation();
	const std::vector<std::size_t> indices = mmp::FragmentColorIndices(
		fragmentation,
		mmp::MembershipOf(fragmentation, static_cast<std::size_t>(frame->GetNumAtoms())),
		frame->Bonds, kFragmentColorCount);
	for (std::size_t index : indices) colors.push_back(kFragmentPalette[index]);
	return colors;
}

void SceneBuilder::ColorFragments(const MoleculeData & data, const Frame & frame, Scene & scene) {
	const mmp::Fragmentation fragmentation = data.GetFragmentation();
	if (fragmentation.Empty()) return;
	const std::size_t atomCount = static_cast<std::size_t>(frame.GetNumAtoms());
	const mmp::FragmentMembership membership = mmp::MembershipOf(fragmentation, atomCount);
	const std::vector<std::size_t> colorOf =
		mmp::FragmentColorIndices(fragmentation, membership, frame.Bonds, kFragmentColorCount);

	std::vector<bool> isPicked(fragmentation.fragments.size(), false);
	bool picking = false;
	for (long index : scene.pickedFragments) {
		if (index < 0 || index >= static_cast<long>(isPicked.size())) continue;
		isPicked[static_cast<std::size_t>(index)] = true;
		picking = true;
	}
	const std::vector<bool> inside =
		mmp::UnionOfFragments(fragmentation, atomCount, scene.pickedFragments);

	for (SceneAtom & atom : scene.atoms) {
		const std::vector<long> & holders = membership[static_cast<std::size_t>(atom.index)];
		if (picking) {
			atom.color = kUnpickedColor;
			// A shared atom takes the colour of a picked fragment that holds it.
			for (long fragment : holders) {
				if (!isPicked[static_cast<std::size_t>(fragment)]) continue;
				atom.color = kFragmentPalette[colorOf[static_cast<std::size_t>(fragment)]];
				break;
			}
		} else if (holders.size() > 1) {
			atom.color = kSharedAtomColor;
		} else if (holders.size() == 1) {
			atom.color = kFragmentPalette[colorOf[static_cast<std::size_t>(holders.front())]];
		}
	}

	std::vector<std::pair<long, long>> capped; // kept atom, atom gone
	if (picking) {
		for (const mmp::FragmentCap & cap :
			 mmp::HydrogenCaps(fragmentation, membership, scene.pickedFragments))
			capped.emplace_back(cap.kept, cap.gone);
		std::sort(capped.begin(), capped.end());
	}
	const float halfGap = picking && fragmentation.hydrogenCaps ? kCappedCutGap : kCutGap;

	for (SceneBond & bond : scene.bonds) {
		const SceneAtom * atom1 = scene.FindAtom(bond.atom1);
		const SceneAtom * atom2 = scene.FindAtom(bond.atom2);
		if (!atom1 || !atom2) continue;
		const std::size_t a = static_cast<std::size_t>(bond.atom1);
		const std::size_t b = static_cast<std::size_t>(bond.atom2);
		// Bonds between atoms of no fragment keep their colours until
		// something is picked.
		if (picking || !membership[a].empty() || !membership[b].empty()) {
			bond.color1 = atom1->color;
			bond.color2 = atom2->color;
			bond.twoColors = !SameColor(bond.color1, bond.color2);
			if (picking && !(inside[a] && inside[b])) bond.sphereColor = kUnpickedColor;
		}
		if (!mmp::IsCutBond(membership, bond.atom1, bond.atom2, bond.order) ||
			(inside[a] && inside[b]))
			continue;
		const double length = Distance(atom1->position, atom2->position);
		if (!(length > 0.00001)) continue;
		// The gap is centred on the part of the bond outside the atoms.
		const double from = atom1->drawnRadius / length;
		const double to = 1.0 - atom2->drawnRadius / length;
		const double middle = 0.5 * (from + to);
		const double gap = std::max(0.0, to - from) * halfGap;
		bond.cut = true;
		bond.gapStart = static_cast<float>(std::clamp(middle - gap, 0.0, 1.0));
		bond.gapEnd = static_cast<float>(std::clamp(middle + gap, 0.0, 1.0));

		const bool first = std::binary_search(capped.begin(), capped.end(),
											  std::make_pair(bond.atom1, bond.atom2));
		const bool second = std::binary_search(capped.begin(), capped.end(),
											   std::make_pair(bond.atom2, bond.atom1));
		if (!bond.visible || (!first && !second)) continue;
		SceneFragmentCap cap;
		cap.atomIndex = first ? bond.atom1 : bond.atom2;
		cap.bondIndex = bond.index;
		cap.position =
			Along(atom1->position, atom2->position, middle + (first ? -gap : gap) * kCapInGap);
		cap.radius = bond.radius * kCapRadius;
		cap.color = kCapColor;
		scene.fragmentCaps.push_back(cap);
	}
}

void SceneBuilder::AddAtomHalos(Scene & scene) {
	for (const SceneAtom & atom : scene.atoms) {
		const auto asked = std::find(scene.haloAtoms.begin(), scene.haloAtoms.end(), atom.index);
		if (!atom.visible || atom.ghost || asked == scene.haloAtoms.end()) continue;
		const std::size_t order = static_cast<std::size_t>(asked - scene.haloAtoms.begin());
		SceneAtomHalo halo;
		halo.atomIndex = atom.index;
		halo.position = atom.position;
		// In wireframe, where no sphere is drawn, a disk behind the atom's place.
		halo.radius = std::max(atom.drawnRadius, kHaloWireframe * atom.sphereRadius) + kHaloWidth;
		halo.color = order < scene.haloColors.size() ? scene.haloColors[order] : kHaloColor;
		scene.atomHalos.push_back(halo);
	}
}

void SceneBuilder::AddBondSites(const Frame & frame, Scene & scene) {
	// The builder shows sites on the spheres it draws; a site on a ghost or
	// an atom without a sphere would hang in the air.
	const SceneColor siteColor{0.9f, 0.1f, 0.1f, 1.0f};
	for (const SceneAtom & atom : scene.atoms) {
		if (!atom.IsPickable()) continue;
		for (const BondSite & site : BondSiteDirections(frame, atom.index)) {
			SceneBondSite built;
			built.atomIndex = atom.index;
			built.site = site.site;
			built.position = atom.position;
			built.direction = site.direction;
			built.length = 2.0f * atom.drawnRadius;
			built.radius = kBondSiteRadius;
			built.color = siteColor;
			scene.bondSites.push_back(built);
		}
	}
}

void SceneBuilder::AddAxes(const MoleculeData & data, Scene & scene) {
	if (!scene.showAxes) return;
	const float axisLength = 2.0f * data.MaxSize;
	const CPoint3D axes[3] = {
		CPoint3D(1.0f, 0.0f, 0.0f),
		CPoint3D(0.0f, 1.0f, 0.0f),
		CPoint3D(0.0f, 0.0f, 1.0f)
	};
	const CPoint3D starts[3] = {
		CPoint3D(-data.MaxSize, 0.0f, 0.0f),
		CPoint3D(0.0f, -data.MaxSize, 0.0f),
		CPoint3D(0.0f, 0.0f, -data.MaxSize)
	};
	const char * labels[3] = {"x", "y", "z"};
	for (long i = 0; i < 3; i++) {
		SceneAxis axis;
		axis.id = i;
		axis.start = starts[i];
		axis.direction = axes[i];
		axis.length = axisLength;
		axis.width = 0.02f;
		axis.label = labels[i];
		scene.axes.push_back(std::move(axis));
	}
}

void SceneBuilder::AddSymmetryPrimitives(const DataGroup & group, float maxSize,
										  Scene & scene) {
	const GAMESSPointGroup pointGroup = group.GetPointGroup();
	int order = group.GetPointGroupOrder();
	if (order <= 2) order = 2;
	const CPoint3D origin(0.0f, 0.0f, 0.0f);
	auto addPlane = [&](const CPoint3D & planeOrigin, const CPoint3D & planeP1,
						const CPoint3D & planeP2) {
		SceneSymmetryPrimitive primitive;
		primitive.id = static_cast<long>(scene.symmetryPrimitives.size());
		primitive.type = SceneSymmetryPrimitiveType::Plane;
		primitive.origin = planeOrigin;
		primitive.p1 = planeP1;
		primitive.p2 = planeP2;
		scene.symmetryPrimitives.push_back(primitive);
	};
	auto addAxis = [&](const CPoint3D & axisOrigin, const CPoint3D & axisEnd,
					   int axisOrder) {
		SceneSymmetryPrimitive primitive;
		primitive.id = static_cast<long>(scene.symmetryPrimitives.size());
		primitive.type = SceneSymmetryPrimitiveType::RotationAxis;
		primitive.origin = axisOrigin;
		primitive.p1 = axisEnd;
		primitive.order = axisOrder;
		scene.symmetryPrimitives.push_back(primitive);
	};
	auto addInversionPoint = [&]() {
		SceneSymmetryPrimitive primitive;
		primitive.id = static_cast<long>(scene.symmetryPrimitives.size());
		primitive.type = SceneSymmetryPrimitiveType::InversionPoint;
		primitive.origin = origin;
		scene.symmetryPrimitives.push_back(primitive);
	};
	auto addHorizontalPlane = [&]() {
		const CPoint3D planeOrigin(-maxSize, -maxSize, 0.0f);
		const CPoint3D planeP1(maxSize, -maxSize, 0.0f);
		const CPoint3D planeP2(-maxSize, maxSize, 0.0f);
		addPlane(planeOrigin, planeP1, planeP2);
	};
	switch (pointGroup) {
		case GAMESSPointGroup::GAMESS_CS:
			addHorizontalPlane();
			break;
		case GAMESSPointGroup::GAMESS_CI:
			addInversionPoint();
			break;
		case GAMESSPointGroup::GAMESS_CNH:
			if ((order == 2) || (order == 4) || (order == 6)) addInversionPoint();
			addHorizontalPlane();
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			break;
		case GAMESSPointGroup::GAMESS_CNV:
			for (int i = 0; i < order; i++) {
				const float angle = static_cast<float>(kPi * i / order);
				const CPoint3D planeOrigin(-std::cos(angle) * maxSize,
					-std::sin(angle) * maxSize, -maxSize);
				const CPoint3D planeP1(-planeOrigin.x, -planeOrigin.y, planeOrigin.z);
				const CPoint3D planeP2(planeOrigin.x, planeOrigin.y, maxSize);
				addPlane(planeOrigin, planeP1, planeP2);
			}
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			break;
		case GAMESSPointGroup::GAMESS_CN:
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			break;
		case GAMESSPointGroup::GAMESS_DND:
			if ((order == 3) || (order == 5)) addInversionPoint();
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			for (int i = 0; i < order; i++) {
				const float angle = static_cast<float>(kPi * i / order);
				const CPoint3D axisOrigin(-std::cos(angle) * maxSize,
					-std::sin(angle) * maxSize, 0.0f);
				addAxis(axisOrigin, CPoint3D(-axisOrigin.x, -axisOrigin.y, 0.0f), 2);
			}
			for (int i = 0; i < order; i++) {
				const float angle = static_cast<float>(kPi * i / order + kPi / (2 * order));
				const CPoint3D planeOrigin(-std::cos(angle) * maxSize,
					-std::sin(angle) * maxSize, -maxSize);
				const CPoint3D planeP1(-planeOrigin.x, -planeOrigin.y, planeOrigin.z);
				const CPoint3D planeP2(planeOrigin.x, planeOrigin.y, maxSize);
				addPlane(planeOrigin, planeP1, planeP2);
			}
			break;
		case GAMESSPointGroup::GAMESS_DNH:
			if ((order == 2) || (order == 4) || (order == 6)) addInversionPoint();
			addHorizontalPlane();
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			for (int i = 0; i < order; i++) {
				const float angle = static_cast<float>(kPi * i / order);
				const CPoint3D axisOrigin(-std::cos(angle) * maxSize,
					-std::sin(angle) * maxSize, 0.0f);
				addAxis(axisOrigin, CPoint3D(-axisOrigin.x, -axisOrigin.y, 0.0f), 2);
			}
			break;
		case GAMESSPointGroup::GAMESS_DN:
			addAxis(CPoint3D(0.0f, 0.0f, -maxSize),
					CPoint3D(0.0f, 0.0f, maxSize), order);
			for (int i = 0; i < order; i++) {
				const float angle = static_cast<float>(kPi * i / order);
				const CPoint3D axisOrigin(-std::cos(angle) * maxSize,
					-std::sin(angle) * maxSize, 0.0f);
				addAxis(axisOrigin, CPoint3D(-axisOrigin.x, -axisOrigin.y, 0.0f), 2);
			}
			break;
		default:
			break;
	}
}

void SceneBuilder::AddSymmetryElements(const MoleculeData & data, Scene & scene) {
	if (!scene.showSymmetryElements || !data.InputOptions || !data.InputOptions->Data) return;
	const DataGroup * group = data.InputOptions->Data.get();
	AddSymmetryPrimitives(*group, data.MaxSize, scene);
	const CPoint3D origin(0.0f, 0.0f, 0.0f);

	SymmetryOps operations(group->GetPointGroup(), group->GetPointGroupOrder());
	const CPoint3D xAxis(1.0f, 0.0f, 0.0f);
	const CPoint3D yAxis(0.0f, 1.0f, 0.0f);
	const CPoint3D zAxis(0.0f, 0.0f, 1.0f);
	for (long i = 0; i < operations.getOperationCount(); i++) {
		SceneSymmetryElement element;
		element.id = i;
		operations.ApplyOperator(origin, element.origin, i);
		operations.ApplyOperator(xAxis, element.xAxis, i);
		operations.ApplyOperator(yAxis, element.yAxis, i);
		operations.ApplyOperator(zAxis, element.zAxis, i);
		element.xAxis -= element.origin;
		element.yAxis -= element.origin;
		element.zAxis -= element.origin;
		scene.symmetryElements.push_back(element);
	}
}

void SceneBuilder::AddAtomLabels(const MoleculeData & data, const WinPrefs & prefs,
									 Scene & scene) {
	for (const SceneAtom & atom : scene.atoms) {
		if (atom.visible && (scene.symbolLabels || scene.numberLabels) &&
			(atom.atomType != 1 || data.DrawHLabels()) &&
			(scene.atomStyle != SceneAtomStyle::Wireframe || scene.colorBondHalves) &&
			atom.drawnRadius >= 0.01f) {
			std::ostringstream label;
			if (scene.symbolLabels) label << atom.elementLabel;
			if (scene.numberLabels) {
				label << (atom.index + 1);
			}
			SceneOverlay overlay;
			overlay.id = atom.index;
			overlay.atomIndex = atom.index;
			overlay.space = SceneOverlaySpace::World;
			overlay.text = label.str();
			overlay.origin = atom.position;
			overlay.offset = atom.drawnRadius + 0.01f;
			overlay.scale = (0.1f + 0.08f * atom.drawnRadius) * prefs.GetAtomLabelSize();
			overlay.color = atom.color;
			scene.overlays.push_back(std::move(overlay));
		}
	}
}

void SceneBuilder::AddVibrationVectors(const MoleculeData & data, const WinPrefs & prefs,
										   const Frame & frame, Scene & scene) {
	if (data.ModeVisible()) {
		VibRec * vibrations = frame.GetFrequencies();
		if (vibrations) {
			const long mode = vibrations->GetCurrentMode();
			const long start = frame.GetNumAtoms() * mode;
			if (mode >= 0 && mode < vibrations->GetNumModes() &&
				start >= 0 && start + frame.GetNumAtoms() <= static_cast<long>(vibrations->NormMode.size())) {
				const SceneColor color = FromRGB(*prefs.GetVectorColorLoc());
				for (long i = 0; i < frame.GetNumAtoms(); i++) {
					if (frame.Atoms[i].GetInvisibility()) continue;
					SceneVector vector;
					vector.atomIndex = i;
					vector.origin = frame.Atoms[i].Position;
					vibrations->GetModeOffset(start + i, vector.direction);
					vector.direction *= prefs.GetVectorScale();
					CPoint3D scaledDirection = vector.direction;
					vector.width = 0.03f + 0.005f * scaledDirection.Magnitude();
					vector.color = color;
					vector.startOffset = VectorStartOffset(scene, i);
					scene.vectors.push_back(vector);
				}
			}
		}
	}
}

void SceneBuilder::AddGradientVectors(const WinPrefs & prefs, const Frame & frame,
										  Scene & scene) {
	if (prefs.DisplayGradient() && frame.GradientVectorAvailable()) {
		const float maximum = frame.GetMaxGradient();
		if (maximum > 0.0f) {
			const float gradientScale = prefs.GetGradientScale() * (0.01f / maximum) *
				(prefs.InvertGradient() ? -1.0f : 1.0f);
			const float widthFactor = std::max(0.0f, 5.0f + std::log10(maximum));
			SceneColor color = FromRGB(*prefs.GetGradientColorLoc());
			for (long i = 0; i < frame.GetNumAtoms(); i++) {
				if (frame.Atoms[i].GetInvisibility()) continue;
				CPoint3D gradient;
				if (!frame.RetrieveAtomGradient(i, gradient)) continue;
				gradient *= gradientScale;
				SceneVector vector;
				vector.atomIndex = i;
				vector.origin = frame.Atoms[i].Position;
				vector.direction = gradient;
				CPoint3D scaledDirection = vector.direction;
				vector.width = 0.02f + 0.03f * widthFactor +
					0.005f * scaledDirection.Magnitude();
				vector.color = color;
				vector.startOffset = VectorStartOffset(scene, i);
				vector.kind = SceneVectorKind::Gradient;
				scene.vectors.push_back(vector);
			}
		}
	}
}

void SceneBuilder::FillSurface1D(const Surf1DBase & surface, SceneSurface1D & built) {
	built.origin = surface.Start;
	built.end = surface.End;
	built.gridPoints = surface.NumGridPoints;
	built.contourBothPosNeg = surface.ContourBothPosNeg();
	built.gridScale = surface.GetScale();
	built.maxValue = surface.GetMaxValue();
	built.contourValue = surface.MaxContourValue;
	built.gridMinimum = surface.GridMin;
	built.gridMaximum = surface.GridMax;
	built.positiveColor = FromRGB(surface.PosColor);
	built.negativeColor = FromRGB(surface.NegColor);
	CopyGrid(surface.Grid.data(),
			 SafeGridCount((long) surface.Grid.size(), surface.NumGridPoints),
			 built.grid);
	built.profile = BuildSurfaceProfile(built);
}

void SceneBuilder::FillSurface2D(const Surf2DBase & surface, const WinPrefs & prefs,
								 SceneSurface2D & built) {
	built.origin = surface.Origin;
	built.xIncrement = surface.XInc;
	built.yIncrement = surface.YInc;
	built.gridPoints = surface.NumGridPoints;
	built.contourCount = surface.NumContours;
	built.contourBothPosNeg = surface.ContourBothPosNeg();
	built.showZeroContour = surface.GetShowZeroContour();
	built.showPlottingPlane = surface.ShowPlottingPlane();
	built.dashedContours = surface.GetDashLine();
	built.maxValue = surface.GetMaxValue();
	built.contourValue = surface.MaxContourValue;
	built.gridMinimum = surface.GridMin;
	built.gridMaximum = surface.GridMax;
	built.positiveColor = FromRGB(surface.PosColor);
	built.negativeColor = FromRGB(surface.NegColor);
	CopyGrid(surface.Grid.data(),
			 SafeGridCount((long) surface.Grid.size(), surface.NumGridPoints,
						   surface.NumGridPoints),
			 built.grid);
	built.contourLines = TraceContourLines(built, prefs.GetQD3DLineWidth());
}

void SceneBuilder::FillSurface3D(const Surf3DBase & surface, const Surface & base,
								 const WinPrefs & prefs, bool captureGrid,
								 const Scene * previous, SceneSurface3D & built) {
	built.solid = surface.SolidSurface();
	built.colorByValue = surface.ColorByValue();
	built.useSurfaceNormals = surface.UseSurfaceNormals();
	built.contourBothPosNeg = surface.ContourBothPosNeg();
	built.rgbColoration = surface.UseRGBColoration();
	built.invertColoration = surface.InvertRGBColoration();
	built.transparency = surface.Transparency;
	built.contourValue = surface.ContourValue;
	built.maxValue = surface.MaxMEPValue;
	built.gridMinimum = surface.GridMin;
	built.gridMaximum = surface.GridMax;
	built.origin = surface.Origin;
	built.xIncrement = surface.XGridInc;
	built.yIncrement = surface.YGridInc;
	built.zIncrement = surface.ZGridInc;
	built.xGridPoints = surface.NumXGridPoints;
	built.yGridPoints = surface.NumYGridPoints;
	built.zGridPoints = surface.NumZGridPoints;
	built.positiveTriangles = surface.NumPosContourTriangles;
	built.negativeTriangles = surface.NumNegContourTriangles;
	built.positiveColor = FromRGB(surface.PosColor);
	built.negativeColor = FromRGB(surface.NegColor);
	if (const OrbSurfBase * orbital = dynamic_cast<const OrbSurfBase *>(&base)) {
		built.targetOrb = orbital->GetTargetOrb();
	}
	if (captureGrid) {
		CopyGrid(surface.Grid.data(),
				 SafeGridCount((long) surface.Grid.size(), surface.NumXGridPoints,
							   surface.NumYGridPoints, surface.NumZGridPoints),
				 built.grid);
	}
	if (!surface.ContourHndl.empty() && surface.NumVertices > 0) {
		const long vertexCount = std::min(std::max(0L, surface.NumVertices),
										  (long) surface.ContourHndl.size());
		built.vertices.assign(surface.ContourHndl.begin(), surface.ContourHndl.begin() + vertexCount);
		if (!surface.SurfaceNormals.empty()) {
			const long normalCount = std::min(vertexCount, (long) surface.SurfaceNormals.size());
			built.normals.assign(surface.SurfaceNormals.begin(), surface.SurfaceNormals.begin() + normalCount);
		}
		const long triangleSlots = (long) surface.VertexList.size() / 3;
		const long positiveTriangles = std::min(
			std::max(0L, surface.NumPosContourTriangles), triangleSlots);
		const long negativeTriangles = std::min(
			std::max(0L, surface.NumNegContourTriangles), triangleSlots - positiveTriangles);
		const long triangleIndexCount = (positiveTriangles + negativeTriangles) * 3;
		if (triangleIndexCount > 0) {
			built.triangles.assign(surface.VertexList.begin(),
								   surface.VertexList.begin() + triangleIndexCount);
		}
		if (!surface.List.empty()) {
			const long valueCount = std::min(vertexCount, (long) surface.List.size());
			built.vertexValues.assign(surface.List.begin(), surface.List.begin() + valueCount);
		}
	}
	const float wireLineWidth = prefs.GetLineWidth();
	// Resolving the mesh costs far more than copying the raw arrays above, and
	// the window rebuilds the scene on every paint: reuse the previous one
	// when nothing that goes into it changed.
	if (previous) {
		for (const SceneSurface & old : previous->surfaces) {
			const SceneSurface3D * volume = std::get_if<SceneSurface3D>(&old);
			if (volume && CanReuseSurfaceMesh(*volume, built, wireLineWidth)) {
				built.mesh = volume->mesh;
				return;
			}
		}
	}
	built.mesh = BuildSurfaceMesh(built, wireLineWidth);
}

SceneSurfaceType ToSceneSurfaceType(SurfaceType type) {
	if (type < SurfaceType::kNone || type >= SurfaceType::NumSurfaceTypes)
		return SceneSurfaceType::None;
	return static_cast<SceneSurfaceType>(type);
}

namespace {

SceneSurfaceHeader MakeSurfaceHeader(long index, long id, unsigned long long surfaceId,
									 unsigned long long meshRevision, SurfaceType type,
									 const char * label, bool visible) {
	SceneSurfaceHeader header;
	header.index = index;
	header.id = id;
	header.surfaceId = surfaceId;
	header.meshRevision = meshRevision;
	header.type = ToSceneSurfaceType(type);
	header.label = label ? label : "";
	header.visible = visible;
	return header;
}

} // namespace

std::optional<SceneSurface> SceneBuilder::BuildSurface(const Surface & base, long index,
													   const WinPrefs & prefs,
													   bool captureThreeDimensionalGrid,
													   const Scene * previous) {
	// The label is refreshed by MoleculeData::UpdateSurfacesForDisplay.
	const SceneSurfaceHeader header = MakeSurfaceHeader(index, base.ID, base.GetUniqueID(),
		base.GetMeshRevision(), base.GetSurfaceType(), base.Label.c_str(), base.Visible);
	if (const Surf1DBase * surface = dynamic_cast<const Surf1DBase *>(&base)) {
		SceneSurface1D built;
		static_cast<SceneSurfaceHeader &>(built) = header;
		FillSurface1D(*surface, built);
		return SceneSurface(std::move(built));
	}
	if (const Surf2DBase * surface = dynamic_cast<const Surf2DBase *>(&base)) {
		SceneSurface2D built;
		static_cast<SceneSurfaceHeader &>(built) = header;
		FillSurface2D(*surface, prefs, built);
		return SceneSurface(std::move(built));
	}
	if (const Surf3DBase * surface = dynamic_cast<const Surf3DBase *>(&base)) {
		SceneSurface3D built;
		static_cast<SceneSurfaceHeader &>(built) = header;
		FillSurface3D(*surface, base, prefs, captureThreeDimensionalGrid, previous, built);
		return SceneSurface(std::move(built));
	}
	return std::nullopt;
}

Scene SceneBuilder::BuildInternal(const MoleculeData & data, const WinPrefs & prefs,
								  const std::vector<SceneOverlay> & overlays,
								  const SceneDisplayState & state,
								  bool captureThreeDimensionalGrid,
								  const Scene * previous) {
	Scene scene = BuildMolecularGeometry(data, prefs, state);
	scene.symbolLabels = prefs.ShowAtomicSymbolLabels();
	scene.numberLabels = prefs.ShowAtomNumberLabels();
	scene.showAxes = data.ShowAxis();
	scene.showSymmetryElements = prefs.ShowSymmetryOperators();
	scene.overlays = overlays;
	scene.annotations = BuildAnnotations(data, prefs);
	AddAxes(data, scene);
	AddSymmetryElements(data, scene);

	const Frame * frame = data.GetCurrentFramePtr();
	if (!frame) return scene;

	AddAtomLabels(data, prefs, scene);
	AddVibrationVectors(data, prefs, *frame, scene);
	AddGradientVectors(prefs, *frame, scene);

	for (long i = 0; i < frame->GetNumSurfaces(); i++) {
		const Surface * base = frame->GetSurface(i);
		if (!base) continue;
		if (std::optional<SceneSurface> built =
				BuildSurface(*base, i, prefs, captureThreeDimensionalGrid, previous)) {
			scene.surfaces.push_back(std::move(*built));
		}
	}
	return scene;
}

std::vector<SceneAnnotation> SceneBuilder::BuildAnnotations(const MoleculeData & data,
															 const WinPrefs & prefs) {
	std::vector<SceneAnnotation> annotations;
	const Frame * frame = data.GetCurrentFramePtr();
	if (!frame) return annotations;

	for (long i = 0; i < static_cast<long>(data.Annotations.size()); i++) {
		const Annotation * annotation = data.Annotations[static_cast<size_t>(i)].get();
		if (!annotation) continue;

		SceneAnnotation built;
		built.index = i;
		built.type = ToSceneAnnotationType(annotation->getType());
		bool valid = true;
		for (long atomIndex = 0; atomIndex < 4; atomIndex++) {
			const long atomId = annotation->getAtom(atomIndex);
			if (atomId < 0) break;
			if (atomId >= frame->GetNumAtoms()) {
				valid = false;
				break;
			}
			CPoint3D position;
			if (!frame->GetAtomPosition(atomId, position)) {
				valid = false;
				break;
			}
			built.atomIds.push_back(atomId);
			built.points.push_back(position);
		}
		if (!valid || built.atomIds.empty()) continue;

		built.value = annotation->getParam(*frame);
		built.lineWidth = prefs.GetQD3DBondWidth();
		built.labelSize = prefs.GetAnnotationLabelSize();
		built.color = ForegroundColor(prefs);
		if (built.type == SceneAnnotationType::Length && built.atomIds.size() == 2) {
			built.bondWidth = prefs.GetQD3DBondWidth();
			const long bondId = frame->BondExists(built.atomIds[0], built.atomIds[1]);
			if (bondId >= 0) {
				const float order = EnumValue(frame->GetBondOrder(bondId));
				built.bondOffset = built.bondWidth / std::max(order, 1.0f) *
					3.5f * order / 2.0f;
				if (order > 1.0f) built.bondOffset *= 1.5f;
			}
		} else if (built.type == SceneAnnotationType::Marker && built.atomIds.size() == 1) {
			const short atomType = frame->GetAtomType(built.atomIds[0]);
			if (atomType > 0) {
				built.markerRadius = prefs.GetAtomScale() *
					prefs.GetAtomSize(atomType - 1);
			}
		}
		annotations.push_back(std::move(built));
	}
	return annotations;
}

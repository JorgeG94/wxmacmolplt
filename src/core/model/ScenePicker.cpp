#include "ScenePicker.h"

#include "RayShapes.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

using rayshapes::Cross;
using rayshapes::Cylinder;
using rayshapes::Dot;
using rayshapes::Length;
using rayshapes::Normalize;
using rayshapes::RayD;
using rayshapes::Sphere;
using rayshapes::ToDouble;
using rayshapes::Vec3;

/// The nearest hit so far.
class Nearest {
public:
	void Offer(const ScenePickId & id, double distance) {
		if (id.IsNone() || !(distance < distance_)) return;
		distance_ = distance;
		id_ = id;
	}
	ScenePicker::Result Result() const {
		ScenePicker::Result result;
		if (!id_.IsNone()) {
			result.id = id_;
			result.distance = static_cast<float>(distance_);
		}
		return result;
	}

private:
	ScenePickId id_;
	double distance_ = std::numeric_limits<double>::infinity();
};

/// What the tests below need to know about the view.
struct View {
	const Camera * camera;
	Viewport viewport;
	RayD ray;
	Vec3 eyeZ; // the camera's view axis (towards the viewer), unit, in model space
};

// ---------------------------------------------------------------------------
// Atoms

void TestAtoms(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneAtom & atom : scene.atoms) {
		if (!atom.IsPickable() || !(atom.drawnRadius > 0.0f)) continue;
		double t = 0.0;
		if (Sphere(view.ray, Vec3(atom.position), atom.drawnRadius, t))
			nearest.Offer(atom.PickId(), t);
	}
}

// ---------------------------------------------------------------------------
// Bonds: DrawBond in GLRenderBackend.cpp is the model for every number here.

void TestSphereChain(const View & view, const Vec3 & start, const Vec3 & end, double radius,
					 const ScenePickId & id, Nearest & nearest) {
	// DrawPipeSpheres: the first sphere a bit off the start, then every
	// 2.5 radii while still short of the end.
	Vec3 direction;
	if (!Normalize(end - start, direction)) return;
	const double length = Length(end - start);
	for (double pos = 0.75 * radius; pos < length; pos += 2.5 * radius) {
		double t = 0.0;
		if (Sphere(view.ray, start + direction * pos, radius, t)) nearest.Offer(id, t);
	}
}

void TestBond(const Scene & scene, const View & view, const SceneBond & bond,
			  Nearest & nearest) {
	if (!bond.IsPickable()) return;
	const SceneAtom * atom1 = scene.FindAtom(bond.atom1);
	const SceneAtom * atom2 = scene.FindAtom(bond.atom2);
	if (!atom1 || !atom2) return;
	const ScenePickId id = bond.PickId();

	const double bondSize = bond.radius * 0.5;
	int logicalOrder = EnumValue(bond.order);
	if (bond.order == BondOrder::kAromaticBond) logicalOrder = EnumValue(BondOrder::kDoubleBond);
	if (!scene.colorBondHalves) logicalOrder = EnumValue(BondOrder::kSingleBond);
	const int pipes = std::max(logicalOrder, 1);
	double pipeRadius = bondSize / pipes;
	if (logicalOrder > 1) pipeRadius *= 1.5;
	const double baseOffset = -1.75 * pipeRadius * (pipes - 1);

	Vec3 offsetDirection;
	if (logicalOrder > 1)
		rayshapes::BondSpreadDirection(*view.camera, view.viewport, atom1->position,
									   atom2->position, offsetDirection);

	unsigned int caps = kCapsNone;
	if (scene.colorBondHalves || bond.twoColors) { // as DrawBond does
		if (bond.capAtom1) caps |= kCapAtStart;
		if (bond.capAtom2) caps |= kCapAtEnd;
	} else if (bond.capAtom1 || bond.capAtom2) {
		caps = kCapsBoth;
	}

	for (int pipe = 0; pipe < pipes; pipe++) {
		const Vec3 shift = offsetDirection * (baseOffset + pipeRadius * pipe * 3.5);
		const Vec3 v1 = Vec3(atom1->position) + shift;
		const Vec3 v2 = Vec3(atom2->position) + shift;
		if (Length(v2 - v1) <= 0.00001) continue;
		const bool chain = bond.order == BondOrder::kHydrogenBond ||
						   (bond.order == BondOrder::kAromaticBond && pipe == 1);
		const auto test = [&](const Vec3 & from, const Vec3 & to, unsigned int ends) {
			if (chain) {
				TestSphereChain(view, from, to, bondSize, id, nearest);
				return;
			}
			double t = 0.0;
			if (pipeRadius > 0.0 && Cylinder(view.ray, from, to, pipeRadius, ends, t))
				nearest.Offer(id, t);
		};
		if (bond.cut) { // the gap is not the bond
			test(v1, v1 + (v2 - v1) * bond.gapStart, caps | kCapAtEnd);
			test(v1 + (v2 - v1) * bond.gapEnd, v2, caps | kCapAtStart);
		} else {
			test(v1, v2, caps);
		}
	}
}

void TestBonds(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneBond & bond : scene.bonds) TestBond(scene, view, bond, nearest);
}

// ---------------------------------------------------------------------------
// Bond sites

/// DrawBondSite: a rod from the atom's centre of the site's radius, with a
/// sphere of that radius on its far end only.
void TestBondSites(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneBondSite & site : scene.bondSites) {
		if (!(site.radius > 0.0f) || !(site.length > 0.0f)) continue;
		const Vec3 start(site.position);
		const Vec3 end = start + Vec3(site.direction) * site.length;
		double t = 0.0;
		if (Cylinder(view.ray, start, end, site.radius, kCapAtEnd, t))
			nearest.Offer(site.PickId(), t);
	}
}

// ---------------------------------------------------------------------------
// Annotations

/// A dashed line of the annotation: the renderer draws a flat strip of half
/// width `radius` facing the viewer, which a pipe of that radius covers in
/// the same way from every view.
void TestSegment(const View & view, const Vec3 & a, const Vec3 & b, double radius,
				 const ScenePickId & id, Nearest & nearest) {
	double t = 0.0;
	if (radius > 0.0 && Cylinder(view.ray, a, b, radius, kCapsNone, t)) nearest.Offer(id, t);
}

/// DrawAngleAnnotation: the two sides out to the shorter one's length and the
/// arc between them, all drawn as strips of half width 0.25 * lineWidth. An
/// angle of 0 or 180 degrees has no plane of its own (the renderer picks one
/// from the view); only its sides are tested.
void TestAngle(const View & view, const Vec3 & p1, const Vec3 & center, const Vec3 & p3,
			   double lineWidth, const ScenePickId & id, Nearest & nearest) {
	Vec3 side1, side2;
	if (!Normalize(p1 - center, side1) || !Normalize(p3 - center, side2)) return;
	const double reach = std::min(Length(p1 - center), Length(p3 - center));
	const double radius = lineWidth * 0.25;
	TestSegment(view, center, center + side1 * reach, radius, id, nearest);
	TestSegment(view, center, center + side2 * reach, radius, id, nearest);

	const double cosine = std::max(-1.0, std::min(1.0, Dot(side1, side2)));
	Vec3 inPlane;
	if (std::fabs(cosine) >= 0.999999 || !Normalize(side2 - side1 * cosine, inPlane)) return;
	const double angle = std::acos(cosine);
	// The renderer's chords are about 2.5 line widths long.
	const double chord = std::max(lineWidth * 0.25 * 10.0, 1e-3);
	const int steps = std::max(1, static_cast<int>(std::ceil(angle * reach / chord)));
	Vec3 previous = center + side1 * reach;
	for (int step = 1; step <= steps; step++) {
		const double theta = angle * step / steps;
		const Vec3 point = center + (side1 * std::cos(theta) + inPlane * std::sin(theta)) * reach;
		TestSegment(view, previous, point, radius, id, nearest);
		previous = point;
	}
}

/// The half of a unit disc at `center` in the plane of `along` and `toward`
/// that lies on the side of `toward` (a dihedral annotation's translucent
/// planes).
void TestHalfDisc(const View & view, const Vec3 & center, const Vec3 & along,
				  const Vec3 & toward, const ScenePickId & id, Nearest & nearest) {
	Vec3 x, y, normal;
	if (!Normalize(along, x)) return;
	Vec3 towardUnit;
	if (!Normalize(toward, towardUnit)) return;
	const double alignment = Dot(x, towardUnit);
	if (std::fabs(alignment) >= 1.0) return;
	if (!Normalize(towardUnit - x * alignment, y)) return;
	normal = Cross(x, y);
	const double slope = Dot(normal, view.ray.direction);
	if (std::fabs(slope) < 1e-12) return;
	const double t = Dot(normal, center - view.ray.origin) / slope;
	if (t < 0.0) return;
	const Vec3 local = view.ray.origin + view.ray.direction * t - center;
	const double u = Dot(local, x);
	const double v = Dot(local, y);
	if (v >= 0.0 && u * u + v * v <= 1.0) nearest.Offer(id, t);
}

void TestDihedral(const View & view, const SceneAnnotation & annotation, Nearest & nearest) {
	if (annotation.points.size() != 4) return;
	const Vec3 a1(annotation.points[0]), a2(annotation.points[1]);
	const Vec3 a3(annotation.points[2]), a4(annotation.points[3]);
	Vec3 v0, v1, v2;
	if (!Normalize(a1 - a3, v0) || !Normalize(a2 - a3, v2) || !Normalize(a4 - a3, v1)) return;
	const ScenePickId id = annotation.PickId();

	// Each half disc stands on the line between atoms 3 and 2, on the side
	// of atom 1 or atom 4.
	TestHalfDisc(view, a3, v2, v0, id, nearest);
	TestHalfDisc(view, a3, v2, v1, id, nearest);

	// The angle between the two planes, drawn between the points a unit
	// from atom 3 along the planes' in-plane normals to the shared line.
	Vec3 normal1 = Cross(v0, v2);
	Vec3 normal2 = Cross(v1, v2);
	Vec3 binormal1, binormal2;
	if (!Normalize(Cross(v2, normal1), binormal1) || !Normalize(Cross(v2, normal2), binormal2))
		return;
	TestAngle(view, a3 + binormal1, a3, a3 + binormal2, annotation.lineWidth, id, nearest);
}

/// DrawSceneMarker: a flat ring in the plane facing the viewer, from 0.03 to
/// 0.13 outside the marker radius.
void TestMarker(const View & view, const SceneAnnotation & annotation, Nearest & nearest) {
	if (annotation.points.size() != 1) return;
	const Vec3 center(annotation.points[0]);
	const double slope = Dot(view.eyeZ, view.ray.direction);
	if (std::fabs(slope) < 1e-12) return;
	const double t = Dot(view.eyeZ, center - view.ray.origin) / slope;
	if (t < 0.0) return;
	const double distance = Length(view.ray.origin + view.ray.direction * t - center);
	if (distance >= annotation.markerRadius + 0.03 && distance <= annotation.markerRadius + 0.13)
		nearest.Offer(annotation.PickId(), t);
}

void TestAnnotations(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneAnnotation & annotation : scene.annotations) {
		switch (annotation.type) {
			case SceneAnnotationType::Length:
				if (annotation.points.size() == 2)
					TestSegment(view, Vec3(annotation.points[0]), Vec3(annotation.points[1]),
								annotation.bondWidth * 0.25, annotation.PickId(), nearest);
				break;
			case SceneAnnotationType::Angle:
				if (annotation.points.size() == 3)
					TestAngle(view, Vec3(annotation.points[0]), Vec3(annotation.points[1]),
							  Vec3(annotation.points[2]), annotation.lineWidth,
							  annotation.PickId(), nearest);
				break;
			case SceneAnnotationType::Dihedral:
				TestDihedral(view, annotation, nearest);
				break;
			case SceneAnnotationType::Marker:
				TestMarker(view, annotation, nearest);
				break;
			case SceneAnnotationType::Unknown:
				break;
		}
	}
}

// ---------------------------------------------------------------------------
// Surface handles

void TestSurfaceHandles(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneSurface & surface : scene.surfaces) {
		const SceneSurface1D * line = std::get_if<SceneSurface1D>(&surface);
		// DrawSceneSurfaceGL draws nothing for a hidden surface and
		// DrawSceneProfileGL nothing for an empty profile.
		if (!line || !line->visible || line->profile.segments.empty()) continue;
		const float radius = line->profile.endpointRadius;
		if (!(radius > 0.0f)) continue;
		double t = 0.0;
		if (Sphere(view.ray, Vec3(line->origin), radius, t))
			nearest.Offer(SurfaceHandlePickId(surface, 0), t);
		if (Sphere(view.ray, Vec3(line->end), radius, t))
			nearest.Offer(SurfaceHandlePickId(surface, 1), t);
	}
}

} // namespace

ScenePicker::Result ScenePicker::Pick(const Scene & scene, const Camera & camera,
									  const Viewport & viewport, float x, float y) {
	Ray ray;
	if (!camera.RayThroughPixel(viewport, x, y, ray)) return Result();
	const float * mv = camera.GetModelViewMatrix();
	View view;
	view.camera = &camera;
	view.viewport = viewport;
	view.ray = ToDouble(ray);
	view.eyeZ = Vec3(mv[2], mv[6], mv[10]);

	Nearest nearest;
	TestAtoms(scene, view, nearest);
	TestBonds(scene, view, nearest);
	TestBondSites(scene, view, nearest);
	TestAnnotations(scene, view, nearest);
	TestSurfaceHandles(scene, view, nearest);
	return nearest.Result();
}

bool ScenePicker::IntersectSphere(const Ray & ray, const CPoint3D & center, float radius,
								  float & distance) {
	double t = 0.0;
	if (!(radius > 0.0f) || !Sphere(ToDouble(ray), Vec3(center), radius, t)) return false;
	distance = static_cast<float>(t);
	return true;
}

bool ScenePicker::IntersectCylinder(const Ray & ray, const CPoint3D & start,
									const CPoint3D & end, float radius,
									unsigned int caps, float & distance) {
	double t = 0.0;
	if (!(radius > 0.0f) ||
		!Cylinder(ToDouble(ray), Vec3(start), Vec3(end), radius, caps, t)) return false;
	distance = static_cast<float>(t);
	return true;
}

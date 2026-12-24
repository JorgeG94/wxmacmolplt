#include "ScenePicker.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

/// Double precision vector: the intersections subtract nearly equal numbers.
struct Vec3 {
	double x = 0.0;
	double y = 0.0;
	double z = 0.0;

	Vec3() = default;
	Vec3(double ix, double iy, double iz) : x(ix), y(iy), z(iz) {}
	explicit Vec3(const CPoint3D & p) : x(p.x), y(p.y), z(p.z) {}
};

Vec3 operator+(const Vec3 & a, const Vec3 & b) {return {a.x + b.x, a.y + b.y, a.z + b.z};}
Vec3 operator-(const Vec3 & a, const Vec3 & b) {return {a.x - b.x, a.y - b.y, a.z - b.z};}
Vec3 operator*(const Vec3 & a, double s) {return {a.x * s, a.y * s, a.z * s};}
double Dot(const Vec3 & a, const Vec3 & b) {return a.x * b.x + a.y * b.y + a.z * b.z;}
Vec3 Cross(const Vec3 & a, const Vec3 & b) {
	return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double Length(const Vec3 & a) {return std::sqrt(Dot(a, a));}

/// The unit vector along a, or false when a is too short to have a direction.
bool Normalize(const Vec3 & a, Vec3 & unit) {
	const double length = Length(a);
	if (!(length > 1e-9)) return false;
	unit = a * (1.0 / length);
	return true;
}

struct RayD {
	Vec3 origin;
	Vec3 direction;
};

RayD ToDouble(const Ray & ray) {return {Vec3(ray.origin), Vec3(ray.direction)};}

bool Sphere(const RayD & ray, const Vec3 & center, double radius, double & distance) {
	const Vec3 offset = ray.origin - center;
	const double a = Dot(ray.direction, ray.direction);
	const double b = Dot(offset, ray.direction);
	const double c = Dot(offset, offset) - radius * radius;
	if (!(a > 0.0)) return false;
	const double discriminant = b * b - a * c;
	if (discriminant < 0.0) return false;
	const double root = std::sqrt(discriminant);
	const double entry = (-b - root) / a;
	const double exit = (-b + root) / a;
	if (entry >= 0.0) {
		distance = entry;
		return true;
	}
	if (exit >= 0.0) {
		distance = exit;
		return true;
	}
	return false;
}

bool Cylinder(const RayD & ray, const Vec3 & start, const Vec3 & end, double radius,
			  unsigned int caps, double & distance) {
	bool hit = false;
	double best = std::numeric_limits<double>::infinity();
	const auto consider = [&](double t) {
		if (t < best) {
			best = t;
			hit = true;
		}
	};
	double t = 0.0;
	if ((caps & kCapAtStart) && Sphere(ray, start, radius, t)) consider(t);
	if ((caps & kCapAtEnd) && Sphere(ray, end, radius, t)) consider(t);

	Vec3 axis;
	const double length = Length(end - start);
	if (Normalize(end - start, axis)) {
		const Vec3 offset = ray.origin - start;
		const double dAxis = Dot(ray.direction, axis);
		const double oAxis = Dot(offset, axis);
		const Vec3 dPerp = ray.direction - axis * dAxis;
		const Vec3 oPerp = offset - axis * oAxis;
		const double a = Dot(dPerp, dPerp);
		// A ray along the axis never meets the side.
		if (a > 1e-12 * Dot(ray.direction, ray.direction)) {
			const double b = Dot(oPerp, dPerp);
			const double c = Dot(oPerp, oPerp) - radius * radius;
			const double discriminant = b * b - a * c;
			if (discriminant >= 0.0) {
				const double root = std::sqrt(discriminant);
				const double roots[2] = {(-b - root) / a, (-b + root) / a};
				for (double candidate : roots) {
					const double along = oAxis + candidate * dAxis;
					if (candidate >= 0.0 && along >= 0.0 && along <= length) {
						consider(candidate);
						break;
					}
				}
			}
		}
	}
	if (hit) distance = best;
	return hit;
}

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
	Vec3 eyeZ;       // the camera's view axis (towards the viewer), unit, in model space
	double eyeZShift;  // eye space z of the model's origin
};

bool OffsetPipe(const View & view, const CPoint3D & p1, const CPoint3D & p2, Vec3 & offset);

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
	if (logicalOrder > 1) OffsetPipe(view, atom1->position, atom2->position, offsetDirection);

	unsigned int caps = kCapsNone;
	if (scene.colorBondHalves) {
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
		if (bond.order == BondOrder::kHydrogenBond ||
			(bond.order == BondOrder::kAromaticBond && pipe == 1)) {
			TestSphereChain(view, v1, v2, bondSize, id, nearest);
			continue;
		}
		double t = 0.0;
		if (pipeRadius > 0.0 && Cylinder(view.ray, v1, v2, pipeRadius, caps, t))
			nearest.Offer(id, t);
	}
}

void TestBonds(const Scene & scene, const View & view, Nearest & nearest) {
	for (const SceneBond & bond : scene.bonds) TestBond(scene, view, bond, nearest);
}

/// The direction the pipes of a multiple bond are spread along: the one
/// perpendicular to the bond on the screen, as DrawBond finds it by
/// projecting. Zero (no spread) when the bond is end on or off screen.
bool OffsetPipe(const View & view, const CPoint3D & p1, const CPoint3D & p2, Vec3 & offset) {
	offset = Vec3();
	float x1, y1, d1, x2, y2, d2;
	if (!view.camera->ProjectToWindow(view.viewport, p1, x1, y1, d1) ||
		!view.camera->ProjectToWindow(view.viewport, p2, x2, y2, d2)) return false;
	double px = static_cast<double>(y1) - y2;
	double py = static_cast<double>(x2) - x1;
	const double length = std::sqrt(px * px + py * py);
	if (!(length > 0.0)) return false;
	px /= length;
	py /= length;
	Ray ray;
	if (!view.camera->RayThroughPixel(view.viewport, static_cast<float>(x1 + px * 10.0),
									  static_cast<float>(y1 + py * 10.0), ray)) return false;
	// The point of that ray at atom 1's depth.
	const RayD r = ToDouble(ray);
	const double slope = Dot(view.eyeZ, r.direction);
	if (std::fabs(slope) < 1e-12) return false;
	const double wanted = -static_cast<double>(d1);
	const double t = (wanted - view.eyeZShift - Dot(view.eyeZ, r.origin)) / slope;
	return Normalize(r.origin + r.direction * t - Vec3(p1), offset);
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
	view.eyeZShift = mv[14];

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

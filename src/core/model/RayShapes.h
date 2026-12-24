/*
 * The exact shapes of the bond pipes and atom spheres, shared by the picker
 * (ScenePicker) and the publication image renderer: double precision ray
 * intersections and the direction multiple bonds are spread in.
 */

#ifndef MACMOLPLT_RAYSHAPES_H
#define MACMOLPLT_RAYSHAPES_H

#include "Camera.h"
#include "Geometries.h"

#include <cmath>
#include <limits>

/// Which ends of a cylinder carry a sphere of the cylinder's radius (the
/// bond pipes of the renderer: DrawPipeCylinder's end caps). Combine with |.
enum CylinderCaps : unsigned int { kCapsNone = 0, kCapAtStart = 1, kCapAtEnd = 2, kCapsBoth = 3 };

namespace rayshapes {

/// Double precision vector: the intersections subtract nearly equal numbers.
struct Vec3 {
	double x = 0.0;
	double y = 0.0;
	double z = 0.0;

	Vec3() = default;
	Vec3(double ix, double iy, double iz) : x(ix), y(iy), z(iz) {}
	explicit Vec3(const CPoint3D & p) : x(p.x), y(p.y), z(p.z) {}
};

inline Vec3 operator+(const Vec3 & a, const Vec3 & b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3 & a, const Vec3 & b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(const Vec3 & a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double Dot(const Vec3 & a, const Vec3 & b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 Cross(const Vec3 & a, const Vec3 & b) {
	return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double Length(const Vec3 & a) { return std::sqrt(Dot(a, a)); }

/// The unit vector along a, or false when a is too short to have a direction.
inline bool Normalize(const Vec3 & a, Vec3 & unit) {
	const double length = Length(a);
	if (!(length > 1e-9)) return false;
	unit = a * (1.0 / length);
	return true;
}

struct RayD {
	Vec3 origin;
	Vec3 direction;
};

inline RayD ToDouble(const Ray & ray) { return {Vec3(ray.origin), Vec3(ray.direction)}; }

inline bool Sphere(const RayD & ray, const Vec3 & center, double radius, double & distance) {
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

inline bool Cylinder(const RayD & ray, const Vec3 & start, const Vec3 & end, double radius,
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

/// The direction the pipes of a multiple bond are spread along: the one
/// perpendicular to the bond on the screen, as DrawBond finds it by
/// projecting. Zero (no spread) when the bond is end on or off screen.
inline bool BondSpreadDirection(const Camera & camera, const Viewport & viewport,
								const CPoint3D & p1, const CPoint3D & p2, Vec3 & offset) {
	offset = Vec3();
	float x1, y1, d1, x2, y2, d2;
	if (!camera.ProjectToWindow(viewport, p1, x1, y1, d1) ||
		!camera.ProjectToWindow(viewport, p2, x2, y2, d2))
		return false;
	double px = static_cast<double>(y1) - y2;
	double py = static_cast<double>(x2) - x1;
	const double length = std::sqrt(px * px + py * py);
	if (!(length > 0.0)) return false;
	px /= length;
	py /= length;
	Ray ray;
	if (!camera.RayThroughPixel(viewport, static_cast<float>(x1 + px * 10.0),
								static_cast<float>(y1 + py * 10.0), ray))
		return false;
	// The point of that ray at atom 1's depth.
	const float * mv = camera.GetModelViewMatrix();
	const Vec3 eyeZ(mv[2], mv[6], mv[10]); // the view axis, in model space
	const RayD r = ToDouble(ray);
	const double slope = Dot(eyeZ, r.direction);
	if (std::fabs(slope) < 1e-12) return false;
	const double wanted = -static_cast<double>(d1);
	const double t = (wanted - mv[14] - Dot(eyeZ, r.origin)) / slope;
	return Normalize(r.origin + r.direction * t - Vec3(p1), offset);
}

} // namespace rayshapes

#endif

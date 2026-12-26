/*
 * The publication image renderer.
 *
 * The scene becomes spheres and capsules in eye space (the camera at the
 * origin, looking along -z). The image is drawn tile by tile: the primitives
 * covering a tile are rasterized into a buffer of samples (nearest hit per
 * sample), and each sample is then shaded and averaged into its pixel. Shadows
 * and ambient occlusion are closed formulas over nearby primitives, not random
 * rays, so there is no noise and the result is the same for any thread count
 * and tile layout: every sample depends only on its own position.
 */

#include "PublicationImage.h"

#include "RayShapes.h"
#include "WorkerThread.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <new>
#include <numeric>
#include <system_error>

namespace {

using rayshapes::Cross;
using rayshapes::Dot;
using rayshapes::Length;
using rayshapes::Normalize;
using rayshapes::RayD;
using rayshapes::Vec3;

constexpr int kTileSide = 64;
/// No primitive nearer than this to the camera's plane is seen (the near plane
/// of Camera::SetViewSize).
constexpr double kNearDepth = 0.1;
/// Widest half penumbra, in model units; bounds how far off a primitive can
/// cast a shadow.
constexpr double kMaxPenumbra = 0.6;
/// Depth step, in model units, beyond which two samples lie on separate
/// objects rather than on surfaces that meet.
constexpr double kOutlineDepthStep = 0.12;
/// No channel is brighter than this, so that white keeps its shading.
constexpr double kBrightestAlbedo = 0.93;

double Clamp01(double v) { return std::max(0.0, std::min(1.0, v)); }
double SmoothStep(double v) {
	v = Clamp01(v);
	return v * v * (3.0 - 2.0 * v);
}

/// A colour in linear light.
struct Linear {
	double r = 0.0;
	double g = 0.0;
	double b = 0.0;
};

double ToLinear(double v) { return v <= 0.04045 ? v / 12.92 : std::pow((v + 0.055) / 1.055, 2.4); }

unsigned char ToByte(double linear) {
	const double v = Clamp01(linear);
	const double encoded = v <= 0.0031308 ? v * 12.92 : 1.055 * std::pow(v, 1.0 / 2.4) - 0.055;
	return static_cast<unsigned char>(Clamp01(encoded) * 255.0 + 0.5);
}

/// The scene's colour as the style draws it, in linear light.
Linear StyledColor(const SceneColor & color, const PublicationStyle & style) {
	std::array<double, 3> c = {color.r, color.g, color.b};
	for (double & v : c) v = style.lift + Clamp01(v) * (1.0 - style.lift);
	const double luma = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
	for (double & v : c) v = Clamp01(luma + (v - luma) * style.saturation);
	const double top = std::max(c[0], std::max(c[1], c[2]));
	if (top > kBrightestAlbedo) {
		for (double & v : c) v *= kBrightestAlbedo / top;
	}
	return Linear{ToLinear(c[0]), ToLinear(c[1]), ToLinear(c[2])};
}

// ---------------------------------------------------------------------------
// From the scene to primitives

/// A sphere (a == b) or a pipe from a to b, in eye space.
struct Primitive {
	Vec3 a;
	Vec3 b;
	double radius = 0.0;
	Linear color1;
	Linear color2;
	/// Fraction of the way from a to b where color1 gives way to color2.
	double split = 0.5;
	unsigned int caps = kCapsNone;
	bool sphere = false;
};

/// The point of the primitive's axis nearest to p, and where along it (0 to 1).
Vec3 ClosestOnAxis(const Primitive & prim, const Vec3 & p, double & along) {
	along = 0.0;
	if (prim.sphere) return prim.a;
	const Vec3 axis = prim.b - prim.a;
	const double squared = Dot(axis, axis);
	if (squared > 0.0) along = Clamp01(Dot(p - prim.a, axis) / squared);
	return prim.a + axis * along;
}

class SceneShapes {
public:
	SceneShapes(const Scene & scene, const Camera & camera, const Viewport & viewport,
				const PublicationStyle & style)
		: scene_(scene), camera_(camera), viewport_(viewport), style_(style) {}

	std::vector<Primitive> Build() {
		for (const SceneAtom & atom : scene_.atoms) AddAtom(atom);
		for (const SceneBond & bond : scene_.bonds) AddBond(bond);
		for (const SceneFragmentCap & cap : scene_.fragmentCaps) AddCap(cap);
		return std::move(shapes_);
	}

private:
	static bool HasSphere(const SceneAtom & atom) {
		return atom.visible && atom.sphereDrawn && !atom.ghost && atom.drawnRadius > 0.0f;
	}

	Vec3 ToEye(const Vec3 & p) const {
		const float * m = camera_.GetModelViewMatrix();
		return {m[0] * p.x + m[4] * p.y + m[8] * p.z + m[12],
				m[1] * p.x + m[5] * p.y + m[9] * p.z + m[13],
				m[2] * p.x + m[6] * p.y + m[10] * p.z + m[14]};
	}

	void AddAtom(const SceneAtom & atom) {
		if (!HasSphere(atom)) return;
		Primitive prim;
		prim.a = prim.b = ToEye(Vec3(atom.position));
		prim.radius = atom.drawnRadius;
		prim.color1 = prim.color2 = StyledColor(atom.color, style_);
		prim.sphere = true;
		Add(prim);
	}

	void AddCap(const SceneFragmentCap & cap) {
		if (!(cap.radius > 0.0f)) return;
		Primitive prim;
		prim.a = prim.b = ToEye(Vec3(cap.position));
		prim.radius = cap.radius;
		prim.color1 = prim.color2 = StyledColor(cap.color, style_);
		prim.sphere = true;
		Add(prim);
	}

	/// A damaged file can hold positions that are not numbers; they are not drawn.
	void Add(const Primitive & prim) {
		if (std::isfinite(Dot(prim.a, prim.a) + Dot(prim.b, prim.b) + prim.radius))
			shapes_.push_back(prim);
	}

	/// What the pipes of one bond share.
	struct BondLayout {
		Vec3 end1; ///< atom centres, model space
		Vec3 end2;
		Vec3 spread; ///< unit, or zero for a single pipe
		int pipes = 1;
		double radius = 0.0;
		double spacing = 0.0; ///< between the axes of neighbouring pipes
		const SceneAtom * atom1 = nullptr;
		const SceneAtom * atom2 = nullptr;
	};

	static int PipeCount(BondOrder order) {
		switch (order) {
			case BondOrder::kDoubleBond:
			case BondOrder::kAromaticBond:
				return 2;
			case BondOrder::kTripleBond:
				return 3;
			default:
				return 1;
		}
	}

	/// Radius and spacing: thicker than on screen, but no pipe reaches outside
	/// the smaller atom's sphere and neighbouring pipes stay apart.
	void SizePipes(const SceneBond & bond, BondLayout & layout) const {
		const double base = bond.radius * 0.5 * style_.bondScale;
		double limit = std::numeric_limits<double>::infinity();
		for (const SceneAtom * atom : {layout.atom1, layout.atom2}) {
			if (HasSphere(*atom)) limit = std::min(limit, static_cast<double>(atom->drawnRadius));
		}
		if (layout.pipes == 1) {
			layout.radius = std::min(base, 0.7 * limit);
			return;
		}
		layout.radius = base * (layout.pipes == 2 ? 0.62 : 0.5);
		layout.spacing = layout.radius * 2.8;
		const double reach = 0.5 * (layout.pipes - 1) * layout.spacing + layout.radius;
		if (reach > 0.92 * limit) {
			const double shrink = 0.92 * limit / reach;
			layout.radius *= shrink;
			layout.spacing *= shrink;
		}
	}

	/// Turns the dashed pipe of an aromatic bond towards the other neighbours
	/// of its atoms, which in a ring is the inside of the ring.
	void FaceInwards(const SceneBond & bond, BondLayout & layout) const {
		Vec3 sum;
		int count = 0;
		for (const SceneBond & other : scene_.bonds) {
			if (&other == &bond) continue;
			for (const long end : {bond.atom1, bond.atom2}) {
				const long neighbor = other.atom1 == end   ? other.atom2
									  : other.atom2 == end ? other.atom1
														   : -1;
				if (neighbor < 0 || other.order == BondOrder::kHydrogenBond) continue;
				const SceneAtom * atom = scene_.FindAtom(neighbor);
				if (!atom) continue;
				sum = sum + Vec3(atom->position);
				count++;
			}
		}
		if (count == 0) return;
		const Vec3 middle = (layout.end1 + layout.end2) * 0.5;
		// The dashed pipe is the second one, at +spread.
		if (Dot(sum * (1.0 / count) - middle, layout.spread) < 0.0)
			layout.spread = layout.spread * -1.0;
	}

	void AddBond(const SceneBond & bond) {
		if (!bond.visible || !(bond.radius > 0.0f)) return;
		BondLayout layout;
		layout.atom1 = scene_.FindAtom(bond.atom1);
		layout.atom2 = scene_.FindAtom(bond.atom2);
		if (!layout.atom1 || !layout.atom2) return;
		layout.end1 = Vec3(layout.atom1->position);
		layout.end2 = Vec3(layout.atom2->position);
		if (!(Length(layout.end2 - layout.end1) > 1e-5)) return;
		layout.pipes = PipeCount(bond.order);
		SizePipes(bond, layout);
		if (layout.pipes > 1) {
			rayshapes::BondSpreadDirection(camera_, viewport_, layout.atom1->position,
										   layout.atom2->position, layout.spread);
			Vec3 axis;
			Normalize(layout.end2 - layout.end1, axis);
			// Seen end on there is no screen direction: any perpendicular does.
			if (Length(layout.spread) < 0.5 &&
				!Normalize(Cross(axis, Vec3(0.0, 1.0, 0.0)), layout.spread))
				Normalize(Cross(axis, Vec3(1.0, 0.0, 0.0)), layout.spread);
			if (bond.order == BondOrder::kAromaticBond) FaceInwards(bond, layout);
		}
		for (int pipe = 0; pipe < layout.pipes; pipe++) {
			const double offset = (pipe - 0.5 * (layout.pipes - 1)) * layout.spacing;
			if (bond.order == BondOrder::kHydrogenBond)
				AddDashes(bond, layout, offset, layout.radius * 0.45);
			else if (bond.order == BondOrder::kAromaticBond && pipe == 1)
				AddDashes(bond, layout, offset, layout.radius * 0.75);
			else
				AddPipe(bond, layout, offset);
		}
	}

	void AddPipe(const SceneBond & bond, const BondLayout & layout, double offset) {
		Primitive prim;
		prim.a = ToEye(layout.end1 + layout.spread * offset);
		prim.b = ToEye(layout.end2 + layout.spread * offset);
		prim.radius = layout.radius;
		prim.color1 = StyledColor(bond.color1, style_);
		prim.color2 = StyledColor(bond.color2, style_);
		prim.split = bond.splitFraction;
		// An end with no sphere over it is closed, so no tube is open.
		if (bond.capAtom1 || !HasSphere(*layout.atom1)) prim.caps |= kCapAtStart;
		if (bond.capAtom2 || !HasSphere(*layout.atom2)) prim.caps |= kCapAtEnd;
		if (!bond.cut) {
			Add(prim);
			return;
		}
		// Two stubs of one colour each, closed at the gap.
		const Vec3 axis = prim.b - prim.a;
		Primitive first = prim, second = prim;
		first.b = prim.a + axis * bond.gapStart;
		first.color2 = first.color1;
		first.caps |= kCapAtEnd;
		second.a = prim.a + axis * bond.gapEnd;
		second.color1 = second.color2;
		second.caps |= kCapAtStart;
		Add(first);
		Add(second);
	}

	/// Round ended dashes between the surfaces of the two atoms, with a gap at
	/// each end.
	void AddDashes(const SceneBond & bond, const BondLayout & layout, double offset,
				   double radius) {
		const double length = Length(layout.end2 - layout.end1);
		const auto hidden = [offset](const SceneAtom & atom) {
			if (!HasSphere(atom)) return 0.0;
			const double r = atom.drawnRadius;
			return std::sqrt(std::max(0.0, r * r - offset * offset));
		};
		const double from = hidden(*layout.atom1);
		const double span = length - from - hidden(*layout.atom2);
		if (!(span > 0.0) || !(radius > 0.0)) return;
		// Dashes of about 3 radii, gaps of about 2.
		const double wanted = (span - 2.0 * radius) / (5.0 * radius);
		const int count =
			static_cast<int>(std::max(1.0, std::min(100.0, std::floor(wanted + 0.5))));
		const double period = span / (count + 0.4); // a gap at each end too
		const double dash = period * 0.6;
		const double core = std::max(0.0, dash - 2.0 * radius);
		Vec3 axis;
		Normalize(layout.end2 - layout.end1, axis);
		const Vec3 start = layout.end1 + layout.spread * offset;
		for (int i = 0; i < count; i++) {
			const double middle = from + period * (i + 0.4) + dash * 0.5;
			if (bond.cut && middle + dash * 0.5 > length * bond.gapStart &&
				middle - dash * 0.5 < length * bond.gapEnd)
				continue;
			Primitive prim;
			prim.a = ToEye(start + axis * (middle - core * 0.5));
			prim.b = ToEye(start + axis * (middle + core * 0.5));
			prim.radius = radius;
			prim.color1 = prim.color2 = StyledColor(bond.sphereColor, style_);
			prim.caps = kCapsBoth;
			Add(prim);
		}
	}

	const Scene & scene_;
	const Camera & camera_;
	const Viewport viewport_;
	const PublicationStyle & style_;
	std::vector<Primitive> shapes_;
};

// ---------------------------------------------------------------------------
// The camera in eye space

/// Positions are in pixels from the image's top left corner.
class View {
public:
	View(const Camera & camera, int width, int height) : width_(width), height_(height) {
		const float * p = camera.GetProjectionMatrix();
		for (int i = 0; i < 16; i++) p_[i] = p[i];
		perspective_ = p_[11] != 0.0;
	}
	bool IsUsable() const {
		return std::isfinite(p_[0]) && std::isfinite(p_[5]) && p_[0] != 0.0 && p_[5] != 0.0;
	}

	/// The ray through a position. Its t is the depth in front of the camera.
	RayD RayAt(double x, double y) const {
		const double ndcX = 2.0 * x / width_ - 1.0;
		const double ndcY = 1.0 - 2.0 * y / height_;
		if (perspective_)
			return {Vec3(), Vec3((ndcX + p_[8]) / p_[0], (ndcY + p_[9]) / p_[5], -1.0)};
		return {Vec3((ndcX - p_[12]) / p_[0], (ndcY - p_[13]) / p_[5], 0.0), Vec3(0.0, 0.0, -1.0)};
	}

	double PixelsPerUnit(double depth) const {
		const double scale = std::fabs(p_[5]) * height_ * 0.5;
		return perspective_ ? scale / std::max(depth, kNearDepth) : scale;
	}

	/// The pixels the primitive may cover, as [x0, x1) by [y0, y1).
	std::array<int, 4> Bounds(const Primitive & prim) const {
		double low[2] = {std::numeric_limits<double>::infinity(),
						 std::numeric_limits<double>::infinity()};
		double high[2] = {-low[0], -low[1]};
		for (int corner = 0; corner < 8; corner++) {
			const Vec3 & end = (corner & 4) ? prim.b : prim.a;
			const Vec3 p = end + Vec3((corner & 1) ? prim.radius : -prim.radius,
									  (corner & 2) ? prim.radius : -prim.radius, prim.radius);
			// p is on the box's near face; the far one follows.
			for (const double z : {p.z, p.z - 2.0 * prim.radius}) {
				if (perspective_ && -z < kNearDepth) return {0, width_, 0, height_};
				const double w = perspective_ ? -z : 1.0;
				const double ndcX =
					perspective_ ? (p_[0] * p.x + p_[8] * z) / w : p_[0] * p.x + p_[12];
				const double ndcY =
					perspective_ ? (p_[5] * p.y + p_[9] * z) / w : p_[5] * p.y + p_[13];
				const double x = (ndcX * 0.5 + 0.5) * width_;
				const double y = (0.5 - ndcY * 0.5) * height_;
				low[0] = std::min(low[0], x);
				high[0] = std::max(high[0], x);
				low[1] = std::min(low[1], y);
				high[1] = std::max(high[1], y);
			}
		}
		const auto pixel = [](double v, int limit) {
			return static_cast<int>(std::max(0.0, std::min(static_cast<double>(limit), v)));
		};
		return {pixel(std::floor(low[0]), width_), pixel(std::ceil(high[0]), width_),
				pixel(std::floor(low[1]), height_), pixel(std::ceil(high[1]), height_)};
	}

private:
	double p_[16];
	int width_;
	int height_;
	bool perspective_ = true;
};

// ---------------------------------------------------------------------------
// Ambient occlusion and shadows

/// For every primitive, the others close enough to occlude it.
class Neighbors {
public:
	Neighbors(const std::vector<Primitive> & shapes, double reach) : lists_(shapes.size()) {
		std::vector<Vec3> low(shapes.size()), high(shapes.size());
		for (size_t i = 0; i < shapes.size(); i++) {
			const Primitive & s = shapes[i];
			const Vec3 pad(s.radius, s.radius, s.radius);
			low[i] =
				Vec3(std::min(s.a.x, s.b.x), std::min(s.a.y, s.b.y), std::min(s.a.z, s.b.z)) - pad;
			high[i] =
				Vec3(std::max(s.a.x, s.b.x), std::max(s.a.y, s.b.y), std::max(s.a.z, s.b.z)) + pad;
		}
		// Sweep along x: only boxes that start before this one's reach ends.
		std::vector<int> order(shapes.size());
		std::iota(order.begin(), order.end(), 0);
		std::sort(order.begin(), order.end(), [&low](int i, int j) {
			return low[i].x != low[j].x ? low[i].x < low[j].x : i < j;
		});
		for (size_t n = 0; n < order.size(); n++) {
			const int i = order[n];
			for (size_t m = n + 1; m < order.size(); m++) {
				const int j = order[m];
				if (low[j].x > high[i].x + reach) break;
				if (low[j].y > high[i].y + reach || low[i].y > high[j].y + reach ||
					low[j].z > high[i].z + reach || low[i].z > high[j].z + reach)
					continue;
				lists_[i].push_back(j);
				lists_[j].push_back(i);
			}
		}
		// A product of many factors depends on their order in the last bits.
		for (std::vector<int> & list : lists_) std::sort(list.begin(), list.end());
	}
	const std::vector<int> & Of(int i) const { return lists_[i]; }

private:
	std::vector<std::vector<int>> lists_;
};

/// The primitives that can shadow a point, binned in the plane across the light.
class ShadowGrid {
public:
	ShadowGrid(const std::vector<Primitive> & shapes, const Vec3 & light) : light_(light) {
		if (!Normalize(Cross(light, Vec3(0.0, 1.0, 0.0)), u_)) u_ = Vec3(1.0, 0.0, 0.0);
		v_ = Cross(light, u_);
		if (shapes.empty()) return;
		std::vector<std::array<double, 4>> boxes;
		boxes.reserve(shapes.size());
		double low[2] = {std::numeric_limits<double>::infinity(),
						 std::numeric_limits<double>::infinity()};
		double high[2] = {-low[0], -low[1]};
		for (const Primitive & s : shapes) {
			const double pad = s.radius + kMaxPenumbra;
			const double ua = Dot(s.a, u_), ub = Dot(s.b, u_);
			const double va = Dot(s.a, v_), vb = Dot(s.b, v_);
			boxes.push_back({std::min(ua, ub) - pad, std::max(ua, ub) + pad, std::min(va, vb) - pad,
							 std::max(va, vb) + pad});
			low[0] = std::min(low[0], boxes.back()[0]);
			high[0] = std::max(high[0], boxes.back()[1]);
			low[1] = std::min(low[1], boxes.back()[2]);
			high[1] = std::max(high[1], boxes.back()[3]);
		}
		originU_ = low[0];
		originV_ = low[1];
		// Cells of about an atom, but never a huge table.
		cell_ = std::max(1.0, std::max(high[0] - low[0], high[1] - low[1]) / 512.0);
		columns_ = static_cast<int>((high[0] - low[0]) / cell_) + 1;
		rows_ = static_cast<int>((high[1] - low[1]) / cell_) + 1;
		cells_.resize(static_cast<size_t>(columns_) * rows_);
		for (size_t i = 0; i < boxes.size(); i++) {
			const int c1 = static_cast<int>((boxes[i][1] - originU_) / cell_);
			const int r1 = static_cast<int>((boxes[i][3] - originV_) / cell_);
			for (int r = static_cast<int>((boxes[i][2] - originV_) / cell_); r <= r1; r++)
				for (int c = static_cast<int>((boxes[i][0] - originU_) / cell_); c <= c1; c++)
					cells_[static_cast<size_t>(r) * columns_ + c].push_back(static_cast<int>(i));
		}
	}

	/// The fraction of the key light reaching p, on primitive self.
	double Visibility(const std::vector<Primitive> & shapes, const Vec3 & p, int self,
					  double softness) const {
		const double column = std::floor((Dot(p, u_) - originU_) / cell_);
		const double row = std::floor((Dot(p, v_) - originV_) / cell_);
		if (!(column >= 0.0 && column < columns_ && row >= 0.0 && row < rows_)) return 1.0;
		double visible = 1.0;
		for (const int j :
			 cells_[static_cast<size_t>(row) * columns_ + static_cast<size_t>(column)]) {
			if (j == self) continue;
			double distance = 0.0, along = 0.0;
			Approach(shapes[j], p, distance, along);
			if (along <= 0.0) continue;
			const double half = std::min(0.03 + softness * along, kMaxPenumbra);
			const double clear = SmoothStep(0.5 + 0.5 * (distance - shapes[j].radius) / half);
			// Fades in with distance, so surfaces that meet cast no hard edge.
			visible *= 1.0 - SmoothStep(along / 0.25) * (1.0 - clear);
		}
		return visible;
	}

private:
	/// Where the ray from p to the light passes closest to the primitive's
	/// axis: how close, and how far along the ray.
	void Approach(const Primitive & s, const Vec3 & p, double & distance, double & along) const {
		const Vec3 offset = p - s.a;
		const Vec3 axis = s.b - s.a;
		const double squared = Dot(axis, axis);
		const double onLight = Dot(light_, offset);
		double onAxis = 0.0;
		if (squared > 0.0) {
			const double cosine = Dot(light_, axis);
			const double onSegment = Dot(axis, offset);
			const double determinant = squared - cosine * cosine;
			if (determinant > 1e-12) onAxis = Clamp01((onSegment - cosine * onLight) / determinant);
			along = std::max(0.0, onAxis * cosine - onLight);
			onAxis = Clamp01((cosine * along + onSegment) / squared);
		}
		along = std::max(0.0, onAxis * Dot(light_, axis) - onLight);
		distance = Length(offset + light_ * along - axis * onAxis);
	}

	Vec3 light_;
	Vec3 u_;
	Vec3 v_;
	double originU_ = 0.0;
	double originV_ = 0.0;
	double cell_ = 1.0;
	int columns_ = 0;
	int rows_ = 0;
	std::vector<std::vector<int>> cells_;
};

// ---------------------------------------------------------------------------
// Drawing

/// Everything the threads share; none of it changes while they draw.
struct Picture {
	Picture(std::vector<Primitive> primitives, const View & camera,
			const PublicationImageOptions & options, const Vec3 & towardsLight)
		: shapes(std::move(primitives)), view(camera), style(options.style), width(options.width),
		  height(options.height), samples(options.quality == PublicationQuality::Preview ? 2 : 4),
		  transparent(options.transparentBackground),
		  background{ToLinear(Clamp01(options.background.r)),
					 ToLinear(Clamp01(options.background.g)),
					 ToLinear(Clamp01(options.background.b))},
		  light(towardsLight), neighbors(shapes, std::max(0.0f, style.occlusionReach)),
		  shadows(shapes, light),
		  outline(std::max(0.0, std::min(64.0, static_cast<double>(style.outlineWidth) *
												   std::min(width, height) / 1000.0)) *
				  samples) {
		bounds.reserve(shapes.size());
		for (const Primitive & shape : shapes) bounds.push_back(view.Bounds(shape));
	}

	const std::vector<Primitive> shapes;
	const View view;
	const PublicationStyle style;
	const int width;
	const int height;
	const int samples; ///< per pixel side
	const bool transparent;
	const Linear background;
	const Vec3 light; ///< unit, towards the light
	const Neighbors neighbors;
	const ShadowGrid shadows;
	const double outline; ///< outline width in samples
	std::vector<std::array<int, 4>> bounds;
};

/// The samples of one tile and of the margin around it that outlines look at.
class Tile {
public:
	explicit Tile(const Picture & picture) : picture_(picture) {}

	/// Draws the pixels [x0, x1) by [y0, y1) into the image. Stops early when
	/// the thread is asked to.
	void Draw(int x0, int x1, int y0, int y1, std::vector<unsigned char> & rgba) {
		const int n = picture_.samples;
		const int margin = static_cast<int>(std::ceil(picture_.outline)) + 1;
		left_ = std::max(0, x0 * n - margin);
		top_ = std::max(0, y0 * n - margin);
		columns_ = std::min(picture_.width * n, x1 * n + margin) - left_;
		rows_ = std::min(picture_.height * n, y1 * n + margin) - top_;
		id_.assign(static_cast<size_t>(columns_) * rows_, -1);
		depth_.assign(id_.size(), std::numeric_limits<double>::infinity());
		Rasterize();
		for (int y = y0; y < y1; y++) {
			if (WorkerThread::This()->TestDestroy()) return;
			for (int x = x0; x < x1; x++)
				Resolve(x, y, &rgba[(static_cast<size_t>(y) * picture_.width + x) * 4]);
		}
	}

private:
	size_t Index(int i, int j) const {
		return static_cast<size_t>(j - top_) * columns_ + (i - left_);
	}
	RayD RayOf(int i, int j) const {
		const double n = picture_.samples;
		return picture_.view.RayAt((i + 0.5) / n, (j + 0.5) / n);
	}

	void Rasterize() {
		const int n = picture_.samples;
		for (size_t k = 0; k < picture_.shapes.size(); k++) {
			const std::array<int, 4> & b = picture_.bounds[k];
			const int i0 = std::max(left_, b[0] * n), i1 = std::min(left_ + columns_, b[1] * n);
			const int j0 = std::max(top_, b[2] * n), j1 = std::min(top_ + rows_, b[3] * n);
			if (i0 >= i1 || j0 >= j1) continue;
			const Primitive & shape = picture_.shapes[k];
			for (int j = j0; j < j1; j++) {
				if (WorkerThread::This()->TestDestroy()) return;
				for (int i = i0; i < i1; i++) {
					const RayD ray = RayOf(i, j);
					double t = 0.0;
					const bool hit = shape.sphere
										 ? rayshapes::Sphere(ray, shape.a, shape.radius, t)
										 : rayshapes::Cylinder(ray, shape.a, shape.b, shape.radius,
															   shape.caps, t);
					const size_t at = Index(i, j);
					if (hit && t >= kNearDepth && t < depth_[at]) {
						depth_[at] = t;
						id_[at] = static_cast<int32_t>(k);
					}
				}
			}
		}
	}

	/// Whether the sample, which hit something, lies on an outline: within the
	/// outline's width of the background or of something well behind it.
	bool OnOutline(int i, int j) const {
		const size_t at = Index(i, j);
		const int self = id_[at];
		const Primitive & shape = picture_.shapes[self];
		const double depth = depth_[at];
		const double pixels = picture_.view.PixelsPerUnit(depth);
		// Thin things keep some of their own colour.
		double width = std::min(picture_.outline, 0.35 * shape.radius * pixels * picture_.samples);
		if (!(width > 0.0)) return false;
		width = std::max(width, 1.0); // a small image keeps a hairline
		// How much a sphere's depth can change over that width near its edge.
		const double step =
			kOutlineDepthStep + std::sqrt(2.0 * shape.radius * width / (pixels * picture_.samples));
		static const std::array<std::array<double, 2>, 16> kRing = [] {
			std::array<std::array<double, 2>, 16> ring{};
			for (int k = 0; k < 16; k++) {
				const double angle = k * 3.14159265358979323846 / 8.0;
				ring[k] = {std::cos(angle), std::sin(angle)};
			}
			return ring;
		}();
		for (const double fraction : {1.0, 0.5}) {
			const int stride = fraction < 1.0 ? 2 : 1;
			for (int k = 0; k < 16; k += stride) {
				const int ni = i + static_cast<int>(std::lround(kRing[k][0] * width * fraction));
				const int nj = j + static_cast<int>(std::lround(kRing[k][1] * width * fraction));
				if (ni < left_ || nj < top_ || ni >= left_ + columns_ || nj >= top_ + rows_)
					continue;
				const size_t other = Index(ni, nj);
				const int hit = id_[other];
				if (hit < 0) return true;
				if (hit == self) continue;
				if (depth_[other] - depth > step) return true;
				if (picture_.style.outlineJoints && !shape.sphere && picture_.shapes[hit].sphere)
					return true;
			}
		}
		return false;
	}

	Linear Shade(int i, int j) const {
		const size_t at = Index(i, j);
		const int self = id_[at];
		const Primitive & shape = picture_.shapes[self];
		const PublicationStyle & style = picture_.style;
		const RayD ray = RayOf(i, j);
		const Vec3 p = ray.origin + ray.direction * depth_[at];
		double along = 0.0;
		const Vec3 axisPoint = ClosestOnAxis(shape, p, along);
		Linear color = along < shape.split ? shape.color1 : shape.color2;
		Vec3 normal, toViewer;
		if (!Normalize(p - axisPoint, normal) || !Normalize(ray.direction * -1.0, toViewer))
			return color;
		if (Dot(normal, toViewer) < 0.0) normal = normal * -1.0; // the inside of an open pipe

		const double open = style.occlusion > 0.0f ? Openness(p, normal, self) : 1.0;
		double lit = 1.0;
		if (style.shadow > 0.0f)
			lit -= style.shadow * (1.0 - picture_.shadows.Visibility(picture_.shapes, p, self,
																	 style.shadowSoftness));
		const double facing = Clamp01(Dot(normal, toViewer));
		const double limb = 1.0 - style.limbDarkening * (1.0 - facing) * (1.0 - facing);
		// The light wraps a little past the terminator, which softens it.
		const double diffuse = Clamp01((Dot(normal, picture_.light) + 0.2) / 1.2);
		// Lit from above a little more, except in the flat style, which has no
		// key light and no shading at all.
		const double sky = style.diffuse > 0.0f ? 0.85 + 0.15 * normal.y : 1.0;
		const double light = limb * (style.ambient * sky * open +
									 style.diffuse * diffuse * lit * (0.6 + 0.4 * open));
		color = {color.r * light, color.g * light, color.b * light};
		Vec3 half;
		if (style.highlight > 0.0f && Normalize(picture_.light + toViewer, half)) {
			const double spot = style.highlight * lit * lit *
								std::pow(Clamp01(Dot(normal, half)), style.highlightSharpness);
			// Towards white, never past it.
			color.r += spot * (1.0 - Clamp01(color.r));
			color.g += spot * (1.0 - Clamp01(color.g));
			color.b += spot * (1.0 - Clamp01(color.b));
		}
		return color;
	}

	/// 1 in the open, less in crevices: each neighbour hides about the solid
	/// angle it covers above the surface.
	double Openness(const Vec3 & p, const Vec3 & normal, int self) const {
		const PublicationStyle & style = picture_.style;
		double open = 1.0;
		for (const int k : picture_.neighbors.Of(self)) {
			const Primitive & other = picture_.shapes[k];
			double along = 0.0;
			const Vec3 towards = ClosestOnAxis(other, p, along) - p;
			const double squared = Dot(towards, towards);
			const double radius2 = other.radius * other.radius;
			const double limit = other.radius + style.occlusionReach;
			if (!(squared > 0.0) || squared >= limit * limit) continue;
			const double distance = std::sqrt(squared);
			const double above = Clamp01((Dot(normal, towards) / distance + 0.4) / 1.4);
			const double fade =
				SmoothStep((limit - distance) / std::max(1e-6f, style.occlusionReach));
			// A pipe covers more of the sky than a sphere of its radius.
			const double size = (other.sphere ? 1.0 : 1.6) * radius2 / squared;
			open *= 1.0 - style.occlusion * std::min(1.0, size) * above * fade;
		}
		return std::max(open, 0.3);
	}

	void Resolve(int x, int y, unsigned char * pixel) const {
		const int n = picture_.samples;
		Linear sum;
		int hits = 0;
		for (int j = y * n; j < (y + 1) * n; j++) {
			for (int i = x * n; i < (x + 1) * n; i++) {
				if (id_[Index(i, j)] < 0) continue;
				Linear color = Shade(i, j);
				if (OnOutline(i, j)) {
					const double keep = (1.0 - picture_.style.outlineDarkness) *
										(1.0 - picture_.style.outlineDarkness);
					color = {color.r * keep, color.g * keep, color.b * keep};
				}
				sum.r += Clamp01(color.r);
				sum.g += Clamp01(color.g);
				sum.b += Clamp01(color.b);
				hits++;
			}
		}
		const int count = n * n;
		if (picture_.transparent) {
			// Straight alpha: the colour is that of the covered part alone.
			const double scale = hits ? 1.0 / hits : 0.0;
			pixel[0] = ToByte(sum.r * scale);
			pixel[1] = ToByte(sum.g * scale);
			pixel[2] = ToByte(sum.b * scale);
			pixel[3] = static_cast<unsigned char>((hits * 255 + count / 2) / count);
			return;
		}
		const double empty = count - hits;
		pixel[0] = ToByte((sum.r + picture_.background.r * empty) / count);
		pixel[1] = ToByte((sum.g + picture_.background.g * empty) / count);
		pixel[2] = ToByte((sum.b + picture_.background.b * empty) / count);
		pixel[3] = 255;
	}

	const Picture & picture_;
	std::vector<int32_t> id_; ///< nearest primitive per sample, -1 for none
	std::vector<double> depth_;
	int left_ = 0;
	int top_ = 0;
	int columns_ = 0;
	int rows_ = 0;
};

/// What the threads report back to the caller.
struct SharedState {
	std::atomic<long> next{0}; ///< the next tile to draw
	std::mutex lock;
	std::condition_variable changed;
	long done = 0;       ///< tiles drawn (under lock)
	bool failed = false; ///< a thread ran out of memory (under lock)
};

class TileThread : public WorkerThread {
public:
	TileThread(const Picture & picture, SharedState & state, std::vector<unsigned char> & rgba)
		: picture_(picture), state_(state), rgba_(rgba) {}

	void * Entry() override {
		try {
			Tile tile(picture_);
			const long columns = (picture_.width + kTileSide - 1) / kTileSide;
			const long total = columns * ((picture_.height + kTileSide - 1) / kTileSide);
			for (long i = state_.next++; i < total && !TestDestroy(); i = state_.next++) {
				const int x = static_cast<int>(i % columns) * kTileSide;
				const int y = static_cast<int>(i / columns) * kTileSide;
				tile.Draw(x, std::min(picture_.width, x + kTileSide), y,
						  std::min(picture_.height, y + kTileSide), rgba_);
				std::lock_guard<std::mutex> guard(state_.lock);
				state_.done++;
				state_.changed.notify_one();
			}
		} catch (const std::bad_alloc &) {
			std::lock_guard<std::mutex> guard(state_.lock);
			state_.failed = true;
			state_.changed.notify_one();
		}
		return nullptr;
	}

private:
	const Picture & picture_;
	SharedState & state_;
	std::vector<unsigned char> & rgba_;
};

/// Draws all tiles on worker threads; false when cancelled or out of memory.
bool DrawTiles(const Picture & picture, int threads, const PublicationProgress & progress,
			   std::vector<unsigned char> & rgba) {
	const long total = static_cast<long>((picture.width + kTileSide - 1) / kTileSide) *
					   ((picture.height + kTileSide - 1) / kTileSide);
	const long wanted = threads > 0 ? threads : WorkerThread::GetCPUCount();
	const int count = static_cast<int>(std::max(1L, std::min({wanted, total, 256L})));
	SharedState state;
	// Declared last: it stops the threads before what they use goes away.
	WorkerThreadGroup group;
	for (int i = 0; i < count; i++) group.Start(std::make_unique<TileThread>(picture, state, rgba));
	long reported = 0;
	std::unique_lock<std::mutex> guard(state.lock);
	// Until all is reported, not just drawn: the last tiles can finish during progress()
	while (reported < total && !state.failed) {
		state.changed.wait(guard, [&] { return state.done != reported || state.failed; });
		reported = state.done;
		if (state.failed || !progress) continue;
		guard.unlock();
		if (!progress(static_cast<float>(reported) / total)) return false;
		guard.lock();
	}
	return !state.failed;
}

} // namespace

PublicationStyle MakePublicationStyle(PublicationPreset preset) {
	PublicationStyle style;
	switch (preset) {
		case PublicationPreset::Soft:
			style.ambient = 0.50f;
			style.diffuse = 0.60f;
			style.highlight = 0.22f;
			style.highlightSharpness = 36.0f;
			style.limbDarkening = 0.35f;
			style.occlusion = 0.75f;
			style.occlusionReach = 1.2f;
			style.shadow = 0.70f;
			style.shadowSoftness = 0.16f;
			style.outlineWidth = 1.5f;
			style.outlineDarkness = 0.55f;
			style.lift = 0.30f;
			style.saturation = 0.82f;
			style.bondScale = 3.6f;
			break;
		case PublicationPreset::Flat:
			style.ambient = 1.0f;
			style.outlineWidth = 3.0f;
			style.outlineDarkness = 0.92f;
			style.outlineJoints = true;
			style.lift = 0.12f;
			style.bondScale = 3.6f;
			break;
		case PublicationPreset::Glossy:
			style.ambient = 0.30f;
			style.diffuse = 0.75f;
			style.highlight = 0.75f;
			style.highlightSharpness = 90.0f;
			style.limbDarkening = 0.45f;
			style.occlusion = 0.65f;
			style.occlusionReach = 1.0f;
			style.shadow = 0.50f;
			style.shadowSoftness = 0.08f;
			style.outlineWidth = 1.0f;
			style.outlineDarkness = 0.40f;
			style.lift = 0.08f;
			style.saturation = 1.2f;
			style.bondScale = 3.6f;
			break;
	}
	return style;
}

RenderedImage RenderPublicationImage(const Scene & scene, const Camera & camera,
									 const PublicationImageOptions & options,
									 const PublicationProgress & progress) {
	const int width = options.width;
	const int height = options.height;
	if (width <= 0 || height <= 0 || width > kMaxPublicationImageSide ||
		height > kMaxPublicationImageSide ||
		static_cast<long long>(width) * height > kMaxPublicationImagePixels)
		return RenderedImage();
	const View view(camera, width, height);
	Vec3 light;
	if (!view.IsUsable() || !Normalize(Vec3(options.style.lightDirection), light))
		return RenderedImage();
	if (progress && !progress(0.0f)) return RenderedImage();

	RenderedImage image;
	try {
		Viewport viewport;
		viewport.width = width;
		viewport.height = height;
		const Picture picture(SceneShapes(scene, camera, viewport, options.style).Build(), view,
							  options, light);
		image.rgba.resize(static_cast<size_t>(width) * height * 4);
		if (!DrawTiles(picture, options.threads, progress, image.rgba)) return RenderedImage();
	} catch (const std::bad_alloc &) {
		return RenderedImage();
	} catch (const std::system_error &) { // no thread could be started
		return RenderedImage();
	}
	image.width = width;
	image.height = height;
	return image;
}

std::vector<std::string> PublicationImageOmissions(const Scene & scene) {
	std::vector<std::string> missing;
	const auto add = [&missing](bool shown, const char * name) {
		if (shown) missing.push_back(name);
	};
	const auto anyAtom = [&scene](auto && test) {
		return std::any_of(scene.atoms.begin(), scene.atoms.end(), test);
	};
	add(std::any_of(scene.surfaces.begin(), scene.surfaces.end(),
					[](const SceneSurface & s) { return SurfaceHeader(s).visible; }),
		"surfaces");
	add(!scene.overlays.empty(), "labels");
	add(!scene.vectors.empty(), "arrows (normal modes or gradients)");
	add(!scene.annotations.empty(), "annotations (measurements and markers)");
	add(!scene.axes.empty(), "coordinate axes");
	add(!scene.symmetryElements.empty() || !scene.symmetryPrimitives.empty(), "symmetry elements");
	add(!scene.bondSites.empty(), "bonding sites");
	add(scene.showAtomPatterns &&
			anyAtom([](const SceneAtom & a) { return a.sphereDrawn && a.patternIndex > 0; }),
		"atom patterns");
	add(anyAtom([](const SceneAtom & a) { return a.visible && a.ghost; }), "symmetry ghost atoms");
	add(anyAtom([](const SceneAtom & a) { return a.visible && a.subdued; }) ||
			std::any_of(scene.bonds.begin(), scene.bonds.end(),
						[](const SceneBond & b) { return b.visible && b.subdued; }) ||
			!scene.atomHalos.empty(),
		"selection highlights");
	return missing;
}

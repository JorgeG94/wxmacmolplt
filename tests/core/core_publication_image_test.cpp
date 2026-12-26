/*
 * RenderPublicationImage and PublicationImageOmissions on small scenes built
 * here, looking at the pixels.
 */

#include "PublicationImage.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <thread>
#include <utility>

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::fprintf(stderr, "%s:%d: failed: %s\n", __FILE__, __LINE__, #condition);           \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

const SceneColor kRed{1.0f, 0.0f, 0.0f, 1.0f};
const SceneColor kBlue{0.0f, 0.0f, 1.0f, 1.0f};
const SceneColor kWhite{1.0f, 1.0f, 1.0f, 1.0f};

SceneAtom Atom(long index, float x, float y, float z, float radius, const SceneColor & color) {
	SceneAtom atom;
	atom.index = index;
	atom.position = CPoint3D(x, y, z);
	atom.sphereRadius = atom.drawnRadius = radius;
	atom.color = color;
	return atom;
}

/// Two atoms 2 apart along x and a bond between them.
Scene Pair(BondOrder order) {
	Scene scene;
	scene.atoms.push_back(Atom(0, -1.0f, 0.0f, 0.0f, 0.4f, kRed));
	scene.atoms.push_back(Atom(1, 1.0f, 0.0f, 0.0f, 0.4f, kRed));
	SceneBond bond;
	bond.index = 0;
	bond.atom1 = 0;
	bond.atom2 = 1;
	bond.order = order;
	bond.radius = 0.068f;
	bond.color1 = bond.color2 = bond.sphereColor = kBlue;
	scene.bonds.push_back(bond);
	return scene;
}

/// The camera the canvas makes, looking down the z axis at the origin.
Camera ViewFor(int width, int height, float windowSize = 3.0f) {
	Camera camera;
	camera.SetViewSize(static_cast<float>(width) / height, windowSize, 25.0f);
	Matrix4D identity;
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++) identity[i][j] = i == j ? 1.0f : 0.0f;
	camera.SetView(identity, CPoint3D(0.0f, 0.0f, 0.0f), 6.0f);
	return camera;
}

PublicationImageOptions Options(int width, int height) {
	PublicationImageOptions options;
	options.width = width;
	options.height = height;
	options.quality = PublicationQuality::Preview;
	return options;
}

RenderedImage Draw(const Scene & scene, const PublicationImageOptions & options) {
	return RenderPublicationImage(scene, ViewFor(options.width, options.height), options);
}

const unsigned char * Pixel(const RenderedImage & image, int x, int y) {
	return &image.rgba[(static_cast<size_t>(y) * image.width + x) * 4];
}

/// Where the point lands in an image of this size.
std::pair<int, int> Spot(const RenderedImage & image, const CPoint3D & point) {
	Viewport viewport;
	viewport.width = image.width;
	viewport.height = image.height;
	float x = 0.0f, y = 0.0f, depth = 0.0f;
	const bool seen =
		ViewFor(image.width, image.height).ProjectToWindow(viewport, point, x, y, depth);
	CHECK(seen);
	return {static_cast<int>(x), static_cast<int>(y)};
}

/// Separate covered stretches down column x of a transparent image.
int Runs(const RenderedImage & image, int x) {
	int runs = 0;
	bool inside = false;
	for (int y = 0; y < image.height; y++) {
		const bool covered = Pixel(image, x, y)[3] > 128;
		if (covered && !inside) runs++;
		inside = covered;
	}
	return runs;
}

long Covered(const RenderedImage & image) {
	long count = 0;
	for (size_t i = 3; i < image.rgba.size(); i += 4) count += image.rgba[i] > 0;
	return count;
}

void TestPlacement() {
	// Off centre both ways, so a mirrored or flipped view cannot pass.
	Scene scene;
	scene.atoms.push_back(Atom(0, 0.9f, 0.5f, 0.0f, 0.25f, kRed));
	PublicationImageOptions options = Options(160, 120);
	options.transparentBackground = true;
	const RenderedImage image = Draw(scene, options);
	CHECK(image.IsValid() && image.width == 160 && image.height == 120);
	if (!image.IsValid()) return;
	double sumX = 0.0, sumY = 0.0, weight = 0.0;
	for (int y = 0; y < image.height; y++) {
		for (int x = 0; x < image.width; x++) {
			const double alpha = Pixel(image, x, y)[3];
			sumX += (x + 0.5) * alpha;
			sumY += (y + 0.5) * alpha;
			weight += alpha;
		}
	}
	Viewport viewport;
	viewport.width = 160;
	viewport.height = 120;
	float x = 0.0f, y = 0.0f, depth = 0.0f;
	CHECK(ViewFor(160, 120).ProjectToWindow(viewport, scene.atoms[0].position, x, y, depth));
	CHECK(weight > 0.0);
	CHECK(std::fabs(sumX / weight - x) < 0.5);
	CHECK(std::fabs(sumY / weight - y) < 0.5);
}

double ToLinear(int byte) {
	const double v = byte / 255.0;
	return v <= 0.04045 ? v / 12.92 : std::pow((v + 0.055) / 1.055, 2.4);
}
int ToByte(double linear) {
	const double v =
		linear <= 0.0031308 ? linear * 12.92 : 1.055 * std::pow(linear, 1.0 / 2.4) - 0.055;
	return static_cast<int>(v * 255.0 + 0.5);
}

void TestBackgroundAndAlpha() {
	const Scene scene = Pair(BondOrder::kSingleBond);
	PublicationImageOptions options = Options(160, 120);
	options.background = SceneColor{0.2f, 0.8f, 0.4f, 1.0f};
	const RenderedImage opaque = Draw(scene, options);
	options.transparentBackground = true;
	const RenderedImage clear = Draw(scene, options);
	options.background = kWhite;
	const RenderedImage other = Draw(scene, options);
	CHECK(opaque.IsValid() && clear.IsValid() && other.IsValid());
	if (!opaque.IsValid() || !clear.IsValid()) return;
	CHECK(Pixel(opaque, 0, 0)[0] == 51 && Pixel(opaque, 0, 0)[1] == 204 &&
		  Pixel(opaque, 0, 0)[2] == 102);
	CHECK(Pixel(clear, 0, 0)[3] == 0);
	const std::pair<int, int> atom = Spot(clear, scene.atoms[0].position);
	CHECK(Pixel(clear, atom.first, atom.second)[3] == 255);
	// The background's colour has no part in a transparent image.
	CHECK(clear.rgba == other.rgba);
	bool allOpaque = true;
	bool composites = true;
	long partial = 0;
	for (size_t i = 0; i < opaque.rgba.size(); i += 4) {
		allOpaque = allOpaque && opaque.rgba[i + 3] == 255;
		const double alpha = clear.rgba[i + 3] / 255.0;
		partial += clear.rgba[i + 3] > 0 && clear.rgba[i + 3] < 255;
		// Laid over the background colour it is the opaque image: the colours
		// are straight, with nothing of another background in the edges.
		for (int c = 0; c < 3; c++) {
			const double background = c == 0 ? 51 : c == 1 ? 204 : 102;
			const int over = ToByte(ToLinear(clear.rgba[i + c]) * alpha +
									ToLinear(static_cast<int>(background)) * (1.0 - alpha));
			composites = composites && std::abs(over - opaque.rgba[i + c]) <= 3;
		}
	}
	CHECK(allOpaque);
	CHECK(composites);
	CHECK(partial > 50); // smooth edges
}

void TestThreads() {
	Scene scene = Pair(BondOrder::kDoubleBond);
	scene.atoms.push_back(Atom(2, -0.6f, 0.5f, 0.6f, 0.25f, kWhite));
	PublicationImageOptions options = Options(200, 150);
	options.threads = 1;
	const RenderedImage one = Draw(scene, options);
	CHECK(one.IsValid());
	for (const int threads : {2, 7}) {
		options.threads = threads;
		CHECK(Draw(scene, options).rgba == one.rgba);
	}
}

void TestNearerHides() {
	for (const bool nearFirst : {true, false}) {
		Scene scene;
		const SceneAtom front = Atom(0, 0.0f, 0.0f, 1.0f, 0.3f, kRed);
		const SceneAtom back = Atom(1, 0.0f, 0.0f, -1.0f, 0.6f, kBlue);
		scene.atoms.push_back(nearFirst ? front : back);
		scene.atoms.push_back(nearFirst ? back : front);
		const RenderedImage image = Draw(scene, Options(120, 120));
		CHECK(image.IsValid());
		if (!image.IsValid()) return;
		const unsigned char * middle = Pixel(image, 60, 60);
		CHECK(middle[0] > middle[2] + 60);
	}
}

void TestBondOrders() {
	PublicationImageOptions options = Options(240, 180);
	options.transparentBackground = true;
	const auto middleRuns = [&options](const Scene & scene) {
		const RenderedImage image = Draw(scene, options);
		CHECK(image.IsValid());
		if (!image.IsValid()) return std::pair<int, int>(-1, -1);
		int fewest = 100, most = 0;
		for (int x = 105; x <= 135; x++) {
			fewest = std::min(fewest, Runs(image, x));
			most = std::max(most, Runs(image, x));
		}
		return std::pair<int, int>(fewest, most);
	};
	const auto is = [](std::pair<int, int> runs, int fewest, int most) {
		return runs.first == fewest && runs.second == most;
	};
	// colorBondHalves is off: the orders show all the same.
	CHECK(is(middleRuns(Pair(BondOrder::kSingleBond)), 1, 1));
	CHECK(is(middleRuns(Pair(BondOrder::kDoubleBond)), 2, 2));
	CHECK(is(middleRuns(Pair(BondOrder::kTripleBond)), 3, 3));
	// One solid pipe and one with gaps.
	CHECK(is(middleRuns(Pair(BondOrder::kAromaticBond)), 1, 2));
	// Dashes alone.
	CHECK(is(middleRuns(Pair(BondOrder::kHydrogenBond)), 0, 1));

	// Pipes stay within the smaller sphere.
	Scene small = Pair(BondOrder::kTripleBond);
	small.atoms[0].drawnRadius = small.atoms[1].drawnRadius = 0.15f;
	const RenderedImage image = Draw(small, options);
	const int above = Spot(image, CPoint3D(0.0f, 0.15f, 0.0f)).second;
	const int below = Spot(image, CPoint3D(0.0f, -0.15f, 0.0f)).second;
	for (int y = 0; y < image.height; y++) {
		if (y < above - 1 || y > below + 1) CHECK(Pixel(image, 120, y)[3] == 0);
	}
}

void TestHiddenAndWireframe() {
	Scene scene = Pair(BondOrder::kSingleBond);
	PublicationImageOptions options = Options(240, 180);
	options.transparentBackground = true;
	const long whole = Covered(Draw(scene, options));
	Scene noBond = scene;
	noBond.bonds[0].visible = false;
	const RenderedImage atoms = Draw(noBond, options);
	CHECK(Covered(atoms) > 0 && Covered(atoms) < whole);
	CHECK(Runs(atoms, 120) == 0);
	Scene noAtom = scene;
	noAtom.atoms[0].visible = false;
	noAtom.atoms[0].sphereDrawn = false;
	noAtom.bonds[0].visible = false;
	const RenderedImage one = Draw(noAtom, options);
	const std::pair<int, int> left = Spot(one, scene.atoms[0].position);
	CHECK(Pixel(one, left.first, left.second)[3] == 0);

	Scene wire = scene;
	wire.atomStyle = SceneAtomStyle::Wireframe;
	for (SceneAtom & atom : wire.atoms) {
		atom.sphereDrawn = false;
		atom.drawnRadius = 0.068f;
	}
	wire.bonds[0].capAtom1 = wire.bonds[0].capAtom2 = true;
	const RenderedImage sticks = Draw(wire, options);
	const std::pair<int, int> end = Spot(sticks, scene.atoms[0].position);
	const std::pair<int, int> aside = Spot(sticks, CPoint3D(-1.0f, 0.3f, 0.0f));
	CHECK(Pixel(sticks, end.first, end.second)[3] == 255);
	CHECK(Pixel(sticks, aside.first, aside.second)[3] == 0); // no atom sphere
	const std::pair<int, int> cap = Spot(sticks, CPoint3D(-1.08f, 0.0f, 0.0f));
	CHECK(Pixel(sticks, cap.first, cap.second)[3] == 255); // the rounded end
	CHECK(Runs(sticks, 120) == 1);
}

void TestWhiteOnWhite() {
	Scene scene;
	scene.atoms.push_back(Atom(0, 0.0f, 0.0f, 0.0f, 0.6f, kWhite));
	for (const PublicationPreset preset :
		 {PublicationPreset::Soft, PublicationPreset::Flat, PublicationPreset::Glossy}) {
		PublicationImageOptions options = Options(160, 120);
		options.style = MakePublicationStyle(preset);
		options.style.outlineWidth *= 12.0f; // a few pixels in this small image
		const RenderedImage image = Draw(scene, options);
		CHECK(image.IsValid());
		if (!image.IsValid()) return;
		int edge = 80;
		while (edge + 1 < image.width && Pixel(image, edge + 1, 60)[0] < 255) edge++;
		int darkest = 255;
		for (int x = edge - 3; x <= edge; x++)
			darkest = std::min<int>(darkest, Pixel(image, x, 60)[0]);
		CHECK(darkest < 150);                 // the outline
		CHECK(Pixel(image, 80, 60)[0] < 250); // not burnt out
		if (preset != PublicationPreset::Flat) {
			const std::pair<int, int> lit = Spot(image, CPoint3D(-0.25f, 0.3f, 0.5f));
			const std::pair<int, int> dim = Spot(image, CPoint3D(0.3f, -0.35f, 0.35f));
			CHECK(Pixel(image, lit.first, lit.second)[0] >
				  Pixel(image, dim.first, dim.second)[0] + 30);
		}
		// The outline goes all the way round, across the tiles it is drawn in.
		const std::pair<int, int> middle = Spot(image, scene.atoms[0].position);
		const double radius = edge - middle.first + 0.5;
		for (int step = 0; step < 72; step++) {
			const double angle = step * 3.14159265358979 / 36.0;
			int low = 255;
			for (double r = radius - 3.0; r <= radius + 1.0; r += 0.5) {
				const int x = static_cast<int>(middle.first + 0.5 + r * std::cos(angle));
				const int y = static_cast<int>(middle.second + 0.5 + r * std::sin(angle));
				low = std::min<int>(low, Pixel(image, x, y)[0]);
			}
			CHECK(low < 200);
		}
	}
}

/// The outline follows the shorter side: turning the picture from landscape to
/// portrait at the same scale leaves it as wide.
void TestOutlineInPortrait() {
	Scene scene;
	scene.atoms.push_back(Atom(0, 0.0f, 0.0f, 0.0f, 0.6f, kWhite));
	// The camera fits its angle to the longer side, so both show the atom as large.
	const auto darkAcross = [&scene](int width, int height) {
		PublicationImageOptions options = Options(width, height);
		options.style = MakePublicationStyle(PublicationPreset::Flat);
		options.style.outlineWidth = 30.0f; // 6 pixels here
		const RenderedImage image = Draw(scene, options);
		int dark = 0;
		for (int x = 0; image.IsValid() && x < width; x++)
			dark += Pixel(image, x, height / 2)[0] < 128;
		return dark;
	};
	const int landscape = darkAcross(400, 200);
	CHECK(landscape >= 8); // there is an outline to measure, on both sides
	CHECK(darkAcross(200, 400) == landscape);
}

void TestShadowAndOcclusion() {
	// A small atom up and to the left, towards the light, over a large one.
	Scene scene;
	scene.atoms.push_back(Atom(0, 0.0f, 0.0f, 0.0f, 0.8f, kRed));
	scene.atoms.push_back(Atom(1, -0.55f, 0.65f, 1.0f, 0.25f, kRed));
	PublicationImageOptions options = Options(160, 120);
	const auto darkened = [&](float PublicationStyle::*strength) {
		PublicationImageOptions without = options;
		without.style.*strength = 0.0f;
		const RenderedImage a = Draw(scene, options);
		const RenderedImage b = Draw(scene, without);
		long count = 0;
		for (size_t i = 0; i < a.rgba.size(); i += 4) count += a.rgba[i] + 3 < b.rgba[i];
		return count;
	};
	CHECK(darkened(&PublicationStyle::shadow) > 40);
	CHECK(darkened(&PublicationStyle::occlusion) > 40);
}

void TestCancelAndProgress() {
	const Scene scene = Pair(BondOrder::kSingleBond);
	const PublicationImageOptions options = Options(400, 300);
	const Camera camera = ViewFor(400, 300);
	int calls = 0;
	CHECK(!RenderPublicationImage(scene, camera, options, [&](float) {
			   calls++;
			   return false;
		   }).IsValid());
	CHECK(calls == 1);
	calls = 0;
	CHECK(!RenderPublicationImage(scene, camera, options, [&](float fraction) {
			   calls++;
			   return fraction == 0.0f;
		   }).IsValid());
	CHECK(calls == 2);
	const std::thread::id caller = std::this_thread::get_id();
	float last = -1.0f;
	bool ordered = true, here = true;
	CHECK(RenderPublicationImage(scene, camera, options, [&](float fraction) {
			  ordered = ordered && fraction >= last && fraction <= 1.0f;
			  here = here && std::this_thread::get_id() == caller;
			  last = fraction;
			  return true;
		  }).IsValid());
	CHECK(ordered && here && last == 1.0f);
	// Also when the last tiles are drawn while the callback is busy
	last = -1.0f;
	CHECK(RenderPublicationImage(scene, camera, options, [&](float fraction) {
			  if (fraction > 0.0f) std::this_thread::sleep_for(std::chrono::milliseconds(100));
			  last = fraction;
			  return true;
		  }).IsValid());
	CHECK(last == 1.0f);
}

void TestSizesAndEmpty() {
	const Scene scene = Pair(BondOrder::kSingleBond);
	const std::pair<int, int> bad[] = {{0, 100},
									   {100, 0},
									   {-5, 100},
									   {kMaxPublicationImageSide + 1, 1},
									   {kMaxPublicationImageSide, kMaxPublicationImageSide}};
	for (const std::pair<int, int> & size : bad) {
		PublicationImageOptions options = Options(size.first, size.second);
		CHECK(!RenderPublicationImage(scene, ViewFor(100, 100), options).IsValid());
	}
	const RenderedImage empty = Draw(Scene(), Options(70, 70));
	CHECK(empty.IsValid());
	bool white = true;
	for (const unsigned char byte : empty.rgba) white = white && byte == 255;
	CHECK(white);
	CHECK(Draw(scene, Options(1, 1)).IsValid());
	// A position that is not a number is left out, not drawn somewhere.
	Scene damaged;
	damaged.atoms.push_back(
		Atom(0, std::numeric_limits<float>::quiet_NaN(), 0.0f, 0.0f, 0.4f, kRed));
	CHECK(Draw(damaged, Options(70, 70)).rgba == empty.rgba);
}

void TestOmissions() {
	Scene scene = Pair(BondOrder::kSingleBond);
	CHECK(PublicationImageOmissions(scene).empty());
	SceneSurface3D hidden;
	hidden.visible = false;
	scene.surfaces.push_back(hidden);
	CHECK(PublicationImageOmissions(scene).empty());
	scene.surfaces.push_back(SceneSurface2D());
	scene.overlays.push_back(SceneOverlay());
	scene.vectors.push_back(SceneVector());
	scene.annotations.push_back(SceneAnnotation());
	scene.axes.push_back(SceneAxis());
	scene.symmetryPrimitives.push_back(SceneSymmetryPrimitive());
	scene.bondSites.push_back(SceneBondSite());
	scene.showAtomPatterns = true;
	scene.atoms[0].patternIndex = 2;
	scene.atoms[0].ghost = true;
	scene.atoms[1].subdued = true;
	const std::vector<std::string> missing = PublicationImageOmissions(scene);
	CHECK(missing.size() == 10);
	CHECK(!missing.empty() && missing[0] == "surfaces");
}

} // namespace

int main() {
	TestPlacement();
	TestBackgroundAndAlpha();
	TestThreads();
	TestNearerHides();
	TestBondOrders();
	TestHiddenAndWireframe();
	TestWhiteOnWhite();
	TestOutlineInPortrait();
	TestShadowAndOcclusion();
	TestCancelAndProgress();
	TestSizesAndEmpty();
	TestOmissions();
	if (failures) std::fprintf(stderr, "%d checks failed\n", failures);
	return failures ? 1 : 0;
}

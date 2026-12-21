#include "GlyphAtlas.h"

#include "MacMolPlt.h"
#include "TrueTypeFont.h"

#include <algorithm>
#include <utility>

namespace mmp {
namespace text {

namespace {

constexpr int kMaxTextureSize = 4096;

struct CodeRange {
	char32_t first, last;
};

// What labels, annotations and custom atom names can reasonably contain.
const CodeRange kRanges[] = {
	{0x0020, 0x007E},	// ASCII
	{0x00A0, 0x017F},	// Latin-1 supplement, Latin Extended-A (degree, Angstrom...)
	{0x0391, 0x03C9},	// Greek capitals and small letters
	{0x2022, 0x2022},	// bullet
	{0x2070, 0x209F},	// superscripts and subscripts
	{0x2212, 0x2212},	// minus sign
};

struct PackedGlyph {
	char32_t codePoint;
	RasterGlyph raster;
	int x = 0, y = 0;	// top-left of the bitmap in the atlas
};

/// Shelf-packs the glyphs (tallest first) into a texture `size` wide. Returns
/// the used height, or -1 if it would exceed `size`.
int ShelfPack(std::vector<PackedGlyph *> & glyphs, int size, int padding) {
	int x = padding, y = padding, shelfHeight = 0;
	for (PackedGlyph * glyph : glyphs) {
		const int w = glyph->raster.width, h = glyph->raster.height;
		if (w == 0) continue;
		if (x + w + padding > size) {
			x = padding;
			y += shelfHeight + padding;
			shelfHeight = 0;
		}
		if (x + w + padding > size || y + h + padding > size) return -1;
		glyph->x = x;
		glyph->y = y;
		x += w + padding;
		shelfHeight = std::max(shelfHeight, h);
	}
	return y + shelfHeight + padding;
}

int NextPowerOfTwo(int value) {
	int result = 1;
	while (result < value) result *= 2;
	return result;
}

} // namespace

GlyphAtlas::GlyphAtlas(const TrueTypeFont & font, float pixelHeightIn, int padding)
	: pixelHeight(pixelHeightIn) {
	if (!(pixelHeightIn > 0.0f)) throw Error("glyph atlas: pixel height must be positive");
	if (padding < 0) throw Error("glyph atlas: padding must not be negative");

	const FontMetrics metrics = font.Metrics(pixelHeightIn);
	ascent = metrics.ascent;
	descent = metrics.descent;
	capHeight = static_cast<float>(font.Rasterize(U'H', pixelHeightIn).top);

	std::vector<PackedGlyph> packed;
	for (const CodeRange & range : kRanges) {
		for (char32_t cp = range.first; cp <= range.last; cp++) {
			if (!font.HasGlyph(cp)) continue;
			PackedGlyph glyph;
			glyph.codePoint = cp;
			glyph.raster = font.Rasterize(cp, pixelHeightIn);
			packed.push_back(std::move(glyph));
		}
	}

	std::vector<PackedGlyph *> order;
	for (PackedGlyph & glyph : packed) order.push_back(&glyph);
	std::stable_sort(order.begin(), order.end(),
		[](const PackedGlyph * a, const PackedGlyph * b) {
			return a->raster.height > b->raster.height;
		});

	int usedHeight = -1;
	for (int size = 64; size <= kMaxTextureSize && usedHeight < 0; size *= 2) {
		usedHeight = ShelfPack(order, size, padding);
		if (usedHeight >= 0) width = size;
	}
	if (usedHeight < 0) throw Error("glyph atlas: glyphs do not fit the texture");
	height = std::min(NextPowerOfTwo(usedHeight), kMaxTextureSize);

	pixels.assign(static_cast<std::size_t>(width) * static_cast<std::size_t>(height), 0);
	for (const PackedGlyph & glyph : packed) {
		const RasterGlyph & raster = glyph.raster;
		AtlasGlyph entry;
		entry.advance = raster.advance;
		if (raster.width > 0) {
			for (int row = 0; row < raster.height; row++) {
				const unsigned char * source = raster.coverage.data() +
					static_cast<std::size_t>(row) * static_cast<std::size_t>(raster.width);
				std::copy(source, source + raster.width,
					pixels.begin() + static_cast<std::ptrdiff_t>(
						static_cast<std::size_t>(glyph.y + row) * static_cast<std::size_t>(width) +
						static_cast<std::size_t>(glyph.x)));
			}
			entry.visible = true;
			entry.left = static_cast<float>(raster.left);
			entry.top = static_cast<float>(raster.top);
			entry.right = entry.left + static_cast<float>(raster.width);
			entry.bottom = entry.top - static_cast<float>(raster.height);
			entry.u0 = static_cast<float>(glyph.x) / static_cast<float>(width);
			entry.u1 = static_cast<float>(glyph.x + raster.width) / static_cast<float>(width);
			entry.v0 = static_cast<float>(glyph.y) / static_cast<float>(height);
			entry.v1 = static_cast<float>(glyph.y + raster.height) / static_cast<float>(height);
		}
		glyphs.emplace(glyph.codePoint, entry);
	}

	const auto fallback = [this](char32_t cp) -> const AtlasGlyph * {
		const auto found = glyphs.find(cp);
		return found == glyphs.end() ? nullptr : &found->second;
	};
	if (const AtlasGlyph * glyph = fallback(0xFFFD)) replacement = *glyph;
	else if (const AtlasGlyph * question = fallback(U'?')) replacement = *question;
	else if (const AtlasGlyph * space = fallback(U' ')) replacement.advance = space->advance;
}

bool GlyphAtlas::Contains(char32_t codePoint) const {
	return glyphs.find(codePoint) != glyphs.end();
}

const AtlasGlyph & GlyphAtlas::Glyph(char32_t codePoint) const {
	const auto found = glyphs.find(codePoint);
	return found == glyphs.end() ? replacement : found->second;
}

} // namespace text
} // namespace mmp

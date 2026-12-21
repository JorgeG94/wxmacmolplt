// The only translation unit that compiles stb_truetype. It is deliberately
// not on the -Werror list in src/CMakeLists.txt: third-party warnings stay here.

#define STB_TRUETYPE_IMPLEMENTATION
#include "stb_truetype.h"

#include "TrueTypeFont.h"

#include "MacMolPlt.h"

#include <utility>

namespace mmp {
namespace text {

struct TrueTypeFont::Impl {
	std::vector<unsigned char> bytes;	// must outlive info
	stbtt_fontinfo info;
};

TrueTypeFont::TrueTypeFont(std::vector<unsigned char> fileBytes)
	: impl(new Impl) {
	impl->bytes = std::move(fileBytes);
	if (impl->bytes.empty()) throw Error("font data is empty");
	const int offset = stbtt_GetFontOffsetForIndex(impl->bytes.data(), 0);
	if (offset < 0 ||
		!stbtt_InitFont(&impl->info, impl->bytes.data(), offset))
		throw Error("font data is not a usable TrueType font");
}

TrueTypeFont::~TrueTypeFont() = default;
TrueTypeFont::TrueTypeFont(TrueTypeFont &&) noexcept = default;
TrueTypeFont & TrueTypeFont::operator=(TrueTypeFont &&) noexcept = default;

bool TrueTypeFont::HasGlyph(char32_t codePoint) const {
	return stbtt_FindGlyphIndex(&impl->info, static_cast<int>(codePoint)) != 0;
}

FontMetrics TrueTypeFont::Metrics(float pixelHeight) const {
	const float scale = stbtt_ScaleForPixelHeight(&impl->info, pixelHeight);
	int ascent = 0, descent = 0, lineGap = 0;
	stbtt_GetFontVMetrics(&impl->info, &ascent, &descent, &lineGap);
	FontMetrics metrics;
	metrics.ascent = static_cast<float>(ascent) * scale;
	metrics.descent = static_cast<float>(descent) * scale;
	metrics.lineGap = static_cast<float>(lineGap) * scale;
	return metrics;
}

RasterGlyph TrueTypeFont::Rasterize(char32_t codePoint, float pixelHeight) const {
	const float scale = stbtt_ScaleForPixelHeight(&impl->info, pixelHeight);
	const int glyph = stbtt_FindGlyphIndex(&impl->info, static_cast<int>(codePoint));

	RasterGlyph result;
	int advance = 0, bearing = 0;
	stbtt_GetGlyphHMetrics(&impl->info, glyph, &advance, &bearing);
	result.advance = static_cast<float>(advance) * scale;

	int x0 = 0, y0 = 0, x1 = 0, y1 = 0;	// y down from the baseline
	stbtt_GetGlyphBitmapBox(&impl->info, glyph, scale, scale, &x0, &y0, &x1, &y1);
	const int width = x1 - x0;
	const int height = y1 - y0;
	if (width <= 0 || height <= 0) return result;

	result.coverage.assign(static_cast<size_t>(width) * static_cast<size_t>(height), 0);
	stbtt_MakeGlyphBitmap(&impl->info, result.coverage.data(), width, height,
						  width, scale, scale, glyph);
	result.width = width;
	result.height = height;
	result.left = x0;
	result.top = -y0;
	return result;
}

} // namespace text
} // namespace mmp

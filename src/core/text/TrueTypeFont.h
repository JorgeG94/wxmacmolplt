/*
 * TrueTypeFont: the one place that touches stb_truetype. It parses a TrueType
 * file held in memory and rasterises single glyphs to 8-bit coverage bitmaps.
 * Everything above it (GlyphAtlas, layout) is plain C++ and never sees stb, so
 * stb's warnings stay inside TrueTypeFont.cpp.
 */

#ifndef MMP_TRUETYPEFONT_H
#define MMP_TRUETYPEFONT_H

#include <memory>
#include <vector>

namespace mmp {
namespace text {

/// One rasterised glyph. The bitmap is `width` x `height` coverage values
/// (0 = empty, 255 = full), row 0 at the top. `left` and `top` locate the
/// bitmap's top-left corner relative to the pen on the baseline, x to the
/// right and y UP, in pixels. An empty bitmap (a space) has width == 0.
struct RasterGlyph {
	std::vector<unsigned char> coverage;
	int width = 0;
	int height = 0;
	int left = 0;
	int top = 0;
	float advance = 0.0f;	///< pen movement after the glyph, in pixels
};

/// Vertical metrics in pixels at one size, y up: ascent > 0, descent < 0.
struct FontMetrics {
	float ascent = 0.0f;
	float descent = 0.0f;
	float lineGap = 0.0f;
};

class TrueTypeFont {
public:
	/// Takes the bytes of a .ttf file. Throws mmp::Error if they are not a
	/// usable TrueType font. Move-only: stb keeps pointers into the bytes.
	explicit TrueTypeFont(std::vector<unsigned char> fileBytes);
	~TrueTypeFont();
	TrueTypeFont(TrueTypeFont &&) noexcept;
	TrueTypeFont & operator=(TrueTypeFont &&) noexcept;
	TrueTypeFont(const TrueTypeFont &) = delete;
	TrueTypeFont & operator=(const TrueTypeFont &) = delete;

	/// True if the font maps the Unicode code point to a real glyph.
	bool HasGlyph(char32_t codePoint) const;
	/// Metrics for glyphs whose ascent - descent equals pixelHeight.
	FontMetrics Metrics(float pixelHeight) const;
	/// Rasterise one glyph at the size where ascent - descent == pixelHeight.
	/// A code point the font lacks gives the font's own "missing" glyph.
	RasterGlyph Rasterize(char32_t codePoint, float pixelHeight) const;

private:
	struct Impl;
	std::unique_ptr<Impl> impl;
};

} // namespace text
} // namespace mmp

#endif

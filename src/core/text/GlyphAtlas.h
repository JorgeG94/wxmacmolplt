/*
 * GlyphAtlas: the glyphs of a TrueType font rasterised at one pixel size and
 * packed into one 8-bit coverage bitmap, plus the per-glyph metrics needed to
 * draw each as a textured quad. Pure CPU data: a renderer uploads pixels() as
 * a texture and draws the quads LayoutText() produces. The same atlas serves
 * the OpenGL renderer and a later WebGPU one.
 *
 * Immutable after construction, so one atlas can be shared by every window
 * (each window uploads its own texture copy).
 */

#ifndef MMP_GLYPHATLAS_H
#define MMP_GLYPHATLAS_H

#include <cstddef>
#include <map>
#include <vector>

namespace mmp {
namespace text {

class TrueTypeFont;

/// Where one glyph is and how to draw it. Positions are in pixels relative
/// to the pen on the baseline, x to the right and y UP. UVs address the atlas
/// bitmap with (0,0) at the top-left texel corner, so v grows downwards; u0,v0
/// belong to the glyph's top-left corner.
struct AtlasGlyph {
	float left = 0.0f, bottom = 0.0f, right = 0.0f, top = 0.0f;
	float u0 = 0.0f, v0 = 0.0f, u1 = 0.0f, v1 = 0.0f;
	float advance = 0.0f;
	/// False for glyphs with no ink (a space): advance the pen, draw nothing.
	bool visible = false;
};

class GlyphAtlas {
public:
	/// Rasterises the default character set (Latin, Greek, sub/superscripts)
	/// at the size where ascent - descent == pixelHeight, keeping only code
	/// points the font has. `padding` empty texels surround every glyph so
	/// filtering and mipmaps do not pull in a neighbour. Throws mmp::Error if
	/// pixelHeight is not positive or the glyphs do not fit a 4096 px texture.
	GlyphAtlas(const TrueTypeFont & font, float pixelHeight, int padding = 2);

	int Width() const { return width; }
	int Height() const { return height; }
	/// Width() * Height() coverage values, row 0 at the top.
	const std::vector<unsigned char> & Pixels() const { return pixels; }

	float PixelHeight() const { return pixelHeight; }
	float Ascent() const { return ascent; }
	float Descent() const { return descent; }	///< negative
	/// Height of a capital H above the baseline: what "vertically centred"
	/// text is centred on.
	float CapHeight() const { return capHeight; }

	bool Contains(char32_t codePoint) const;
	/// The glyph for a code point, or the replacement glyph (U+FFFD, else
	/// '?', else an empty glyph the width of a space) if the atlas lacks it.
	const AtlasGlyph & Glyph(char32_t codePoint) const;
	std::size_t GlyphCount() const { return glyphs.size(); }

private:
	int width = 0;
	int height = 0;
	std::vector<unsigned char> pixels;
	float pixelHeight = 0.0f;
	float ascent = 0.0f;
	float descent = 0.0f;
	float capHeight = 0.0f;
	std::map<char32_t, AtlasGlyph> glyphs;
	AtlasGlyph replacement;
};

} // namespace text
} // namespace mmp

#endif

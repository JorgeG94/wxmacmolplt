/*
 * LayoutText: turns a UTF-8 string into textured quads from a GlyphAtlas.
 * Pure function of its inputs; no GL. Units are the atlas's pixels, x right,
 * y up, so a renderer scales them to whatever it draws in.
 */

#ifndef MMP_TEXTLAYOUT_H
#define MMP_TEXTLAYOUT_H

#include <string>
#include <string_view>
#include <vector>

namespace mmp {
namespace text {

class GlyphAtlas;

struct TextQuad {
	float left, bottom, right, top;
	float u0, v0, u1, v1;	///< u0,v0 at the (left, top) corner
};

struct TextLayout {
	std::vector<TextQuad> quads;	///< visible glyphs only, in reading order
	float width = 0.0f;		///< total advance of the string, before anchoring
};

enum class HorizontalAnchor { Left, Center };
enum class VerticalAnchor {
	Baseline,	///< y = 0 is the baseline
	Middle		///< y = 0 is half a capital letter's height above the baseline
};

/// Lays out one line. The anchor point of the string ends up at (0, 0).
/// Control characters (below U+0020) are skipped; malformed UTF-8 bytes
/// become U+FFFD, and code points the atlas lacks use its replacement glyph.
TextLayout LayoutText(const GlyphAtlas & atlas, std::string_view utf8,
					  HorizontalAnchor horizontal, VerticalAnchor vertical);

/// Decodes UTF-8; each malformed byte (stray continuation, truncated or
/// overlong sequence, surrogate, value above U+10FFFF) yields U+FFFD.
std::u32string DecodeUtf8(std::string_view utf8);

} // namespace text
} // namespace mmp

#endif

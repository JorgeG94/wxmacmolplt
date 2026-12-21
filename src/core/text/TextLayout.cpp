#include "TextLayout.h"

#include "GlyphAtlas.h"

namespace mmp {
namespace text {

namespace {

constexpr char32_t kReplacement = 0xFFFD;

/// Number of bytes a sequence starting with `lead` should have, or 0 if
/// `lead` cannot start one.
int SequenceLength(unsigned char lead) {
	if (lead < 0x80) return 1;
	if (lead >= 0xC2 && lead <= 0xDF) return 2;
	if (lead >= 0xE0 && lead <= 0xEF) return 3;
	if (lead >= 0xF0 && lead <= 0xF4) return 4;
	return 0;
}

} // namespace

std::u32string DecodeUtf8(std::string_view utf8) {
	std::u32string result;
	result.reserve(utf8.size());
	std::size_t i = 0;
	while (i < utf8.size()) {
		const unsigned char lead = static_cast<unsigned char>(utf8[i]);
		const int length = SequenceLength(lead);
		if (length == 0 || i + static_cast<std::size_t>(length) > utf8.size()) {
			result.push_back(kReplacement);
			i++;
			continue;
		}
		char32_t value = 0;
		if (length == 1) value = lead;
		else if (length == 2) value = lead & 0x1Fu;
		else if (length == 3) value = lead & 0x0Fu;
		else value = lead & 0x07u;
		bool valid = true;
		for (int k = 1; k < length; k++) {
			const unsigned char next = static_cast<unsigned char>(utf8[i + static_cast<std::size_t>(k)]);
			if ((next & 0xC0u) != 0x80u) {
				valid = false;
				break;
			}
			value = (value << 6) | (next & 0x3Fu);
		}
		const bool overlong = (length == 3 && value < 0x800) ||
							  (length == 4 && value < 0x10000);
		const bool surrogate = value >= 0xD800 && value <= 0xDFFF;
		if (!valid || overlong || surrogate || value > 0x10FFFF) {
			result.push_back(kReplacement);
			i++;	// resynchronise on the next byte
			continue;
		}
		result.push_back(value);
		i += static_cast<std::size_t>(length);
	}
	return result;
}

TextLayout LayoutText(const GlyphAtlas & atlas, std::string_view utf8,
					  HorizontalAnchor horizontal, VerticalAnchor vertical) {
	TextLayout layout;
	float pen = 0.0f;
	for (const char32_t codePoint : DecodeUtf8(utf8)) {
		if (codePoint < 0x20) continue;
		const AtlasGlyph & glyph = atlas.Glyph(codePoint);
		if (glyph.visible) {
			layout.quads.push_back({pen + glyph.left, glyph.bottom,
									pen + glyph.right, glyph.top,
									glyph.u0, glyph.v0, glyph.u1, glyph.v1});
		}
		pen += glyph.advance;
	}
	layout.width = pen;

	const float shiftX = horizontal == HorizontalAnchor::Center ? -0.5f * pen : 0.0f;
	const float shiftY = vertical == VerticalAnchor::Middle ? -0.5f * atlas.CapHeight() : 0.0f;
	for (TextQuad & quad : layout.quads) {
		quad.left += shiftX;
		quad.right += shiftX;
		quad.bottom += shiftY;
		quad.top += shiftY;
	}
	return layout;
}

} // namespace text
} // namespace mmp

// Tests for the text core: glyph atlas and layout (no GL). Argument: a .ttf.

#include "GlyphAtlas.h"
#include "MacMolPlt.h"
#include "TextLayout.h"
#include "TrueTypeFont.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

using namespace mmp::text;

namespace {

int failures = 0;

void Check(bool ok, const char * what) {
	if (!ok) {
		std::fprintf(stderr, "FAILED: %s\n", what);
		failures++;
	}
}

bool Close(float a, float b, float tolerance = 1e-4f) {
	return std::fabs(a - b) <= tolerance;
}

std::vector<unsigned char> ReadFile(const char * path) {
	std::ifstream in(path, std::ios::binary);
	return std::vector<unsigned char>(std::istreambuf_iterator<char>(in),
									  std::istreambuf_iterator<char>());
}

template <typename Function>
bool Throws(Function function) {
	try {
		function();
	} catch (const mmp::Error &) {
		return true;
	}
	return false;
}

void TestAtlas(const GlyphAtlas & atlas) {
	Check(atlas.Width() > 0 && atlas.Height() > 0 &&
		  (atlas.Width() & (atlas.Width() - 1)) == 0 &&
		  (atlas.Height() & (atlas.Height() - 1)) == 0,
		  "atlas size is a power of two");
	Check(atlas.Pixels().size() ==
		  static_cast<size_t>(atlas.Width()) * static_cast<size_t>(atlas.Height()),
		  "pixel count matches size");
	Check(atlas.GlyphCount() > 200, "default character set is rasterised");
	Check(atlas.Contains(U'A') && atlas.Contains(U'z') && atlas.Contains(0x00B0) &&
		  atlas.Contains(0x00C5) && atlas.Contains(0x03B1),
		  "ASCII, degree, Angstrom and alpha are present");
	Check(!atlas.Contains(0x4E2D), "CJK is not in the atlas");
	Check(atlas.Ascent() > 0.0f && atlas.Descent() < 0.0f &&
		  Close(atlas.Ascent() - atlas.Descent(), 32.0f, 0.01f),
		  "ascent - descent equals the pixel height");
	Check(atlas.CapHeight() > 15.0f && atlas.CapHeight() < atlas.Ascent(),
		  "cap height is plausible");

	const AtlasGlyph & a = atlas.Glyph(U'A');
	Check(a.visible && a.advance > 10.0f, "'A' is visible and has an advance");
	Check(a.u0 >= 0.0f && a.u1 <= 1.0f && a.v0 >= 0.0f && a.v1 <= 1.0f &&
		  a.u0 < a.u1 && a.v0 < a.v1, "'A' UVs are inside the atlas");
	// Quad size in pixels equals the texel rectangle it samples.
	Check(Close((a.u1 - a.u0) * static_cast<float>(atlas.Width()), a.right - a.left) &&
		  Close((a.v1 - a.v0) * static_cast<float>(atlas.Height()), a.top - a.bottom),
		  "'A' quad is 1:1 with its texels");
	const int x0 = static_cast<int>(std::lround(a.u0 * static_cast<float>(atlas.Width())));
	const int x1 = static_cast<int>(std::lround(a.u1 * static_cast<float>(atlas.Width())));
	const int y0 = static_cast<int>(std::lround(a.v0 * static_cast<float>(atlas.Height())));
	const int y1 = static_cast<int>(std::lround(a.v1 * static_cast<float>(atlas.Height())));
	int ink = 0;
	for (int y = y0; y < y1; y++)
		for (int x = x0; x < x1; x++)
			if (atlas.Pixels()[static_cast<size_t>(y * atlas.Width() + x)] > 128) ink++;
	Check(ink > 40, "'A' has ink in its atlas rectangle");
	Check(a.top <= atlas.CapHeight() + 1.0f && a.bottom >= -1.0f,
		  "'A' sits on the baseline");

	const AtlasGlyph & space = atlas.Glyph(U' ');
	Check(!space.visible && space.advance > 0.0f, "space advances without ink");

	// No two visible glyphs overlap in the atlas (padding keeps them apart).
	std::vector<char32_t> codes;
	for (char32_t c = 0x20; c < 0x7F; c++) codes.push_back(c);
	bool overlap = false;
	for (size_t i = 0; i < codes.size(); i++) {
		for (size_t j = i + 1; j < codes.size(); j++) {
			const AtlasGlyph & p = atlas.Glyph(codes[i]);
			const AtlasGlyph & q = atlas.Glyph(codes[j]);
			if (!p.visible || !q.visible) continue;
			if (p.u0 < q.u1 && q.u0 < p.u1 && p.v0 < q.v1 && q.v0 < p.v1) overlap = true;
		}
	}
	Check(!overlap, "glyph rectangles do not overlap");
}

void TestLayout(const GlyphAtlas & atlas) {
	const TextLayout empty = LayoutText(atlas, "", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(empty.quads.empty() && empty.width == 0.0f, "empty string lays out to nothing");

	const TextLayout hi = LayoutText(atlas, "Hi", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(hi.quads.size() == 2, "\"Hi\" has two quads");
	const float expected = atlas.Glyph(U'H').advance + atlas.Glyph(U'i').advance;
	Check(Close(hi.width, expected), "width is the sum of advances");
	if (hi.quads.size() == 2) {
		Check(Close(hi.quads[1].left,
					atlas.Glyph(U'H').advance + atlas.Glyph(U'i').left),
			  "second glyph starts after the first advance");
		Check(hi.quads[0].left < hi.quads[1].left, "reading order");
	}

	const TextLayout spaced = LayoutText(atlas, "H i", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(spaced.quads.size() == 2 &&
		  Close(spaced.width, expected + atlas.Glyph(U' ').advance),
		  "a space adds an advance but no quad");

	const TextLayout centred = LayoutText(atlas, "Hi", HorizontalAnchor::Center, VerticalAnchor::Baseline);
	if (centred.quads.size() == 2) {
		Check(Close(centred.quads[0].left, hi.quads[0].left - 0.5f * hi.width) &&
			  Close(centred.quads[1].right, hi.quads[1].right - 0.5f * hi.width),
			  "centring shifts by half the width");
	}
	const TextLayout middle = LayoutText(atlas, "Hi", HorizontalAnchor::Left, VerticalAnchor::Middle);
	if (middle.quads.size() == 2) {
		Check(Close(middle.quads[0].top, hi.quads[0].top - 0.5f * atlas.CapHeight()),
			  "vertical middle shifts by half the cap height");
		Check(Close(middle.quads[0].top, 0.5f * atlas.CapHeight(), 1.0f),
			  "the top of a capital lands at +cap/2");
	}

	// Unknown glyph: laid out with the replacement glyph, no failure.
	const TextLayout unknown = LayoutText(atlas, "\xE4\xB8\xAD", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(unknown.quads.size() == 1 && Close(unknown.width, atlas.Glyph(0xFFFD).advance),
		  "a glyph the atlas lacks uses the replacement glyph");
	Check(&atlas.Glyph(0x4E2D) == &atlas.Glyph(0xFFFD), "lookup falls back to U+FFFD");

	const TextLayout control = LayoutText(atlas, "a\nb", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(control.quads.size() == 2, "control characters are skipped");

	// Non-ASCII that is in the atlas: Angstrom sign A-ring and a Greek letter.
	const TextLayout nonAscii = LayoutText(atlas, "\xC3\x85\xCE\xB1", HorizontalAnchor::Left, VerticalAnchor::Baseline);
	Check(nonAscii.quads.size() == 2 &&
		  Close(nonAscii.width, atlas.Glyph(0xC5).advance + atlas.Glyph(0x3B1).advance),
		  "UTF-8 input reaches the right glyphs");
}

void TestUtf8() {
	Check(DecodeUtf8("A\xC3\x85\xE2\x82\xAC\xF0\x9F\x98\x80") ==
		  std::u32string(U"A\u00C5\u20AC\U0001F600"), "valid 1-4 byte sequences");
	Check(DecodeUtf8("\xFF") == std::u32string(1, 0xFFFD), "invalid lead byte");
	Check(DecodeUtf8("\x80") == std::u32string(1, 0xFFFD), "stray continuation byte");
	Check(DecodeUtf8("\xC3") == std::u32string(1, 0xFFFD), "truncated sequence");
	Check(DecodeUtf8("\xC3(") == std::u32string(U"\uFFFD("), "bad continuation resynchronises");
	Check(DecodeUtf8("\xC0\x80").size() == 2, "overlong form is rejected");
	Check(DecodeUtf8("\xED\xA0\x80").size() == 3, "surrogate is rejected");
	Check(DecodeUtf8("\xF4\x90\x80\x80").size() == 4, "above U+10FFFF is rejected");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc < 2) {
		std::fprintf(stderr, "usage: core_text_test font.ttf\n");
		return 2;
	}
	const std::vector<unsigned char> bytes = ReadFile(argv[1]);
	if (bytes.empty()) {
		std::fprintf(stderr, "cannot read %s\n", argv[1]);
		return 2;
	}

	Check(Throws([] { TrueTypeFont font(std::vector<unsigned char>{}); }),
		  "empty font data throws");
	Check(Throws([] { TrueTypeFont font(std::vector<unsigned char>(64, 7)); }),
		  "garbage font data throws");

	TrueTypeFont font(bytes);
	Check(font.HasGlyph(U'A') && !font.HasGlyph(0x4E2D), "font coverage");
	Check(Throws([&] { GlyphAtlas atlas(font, 0.0f); }), "zero pixel height throws");
	Check(Throws([&] { GlyphAtlas atlas(font, 32.0f, -1); }), "negative padding throws");

	const GlyphAtlas atlas(font, 32.0f);
	TestAtlas(atlas);
	TestLayout(atlas);
	TestUtf8();

	const GlyphAtlas small(font, 12.0f, 1);
	Check(small.Width() < atlas.Width() * 2 && small.Glyph(U'A').visible,
		  "a small atlas builds too");

	if (failures) {
		std::fprintf(stderr, "%d check(s) failed\n", failures);
		return 1;
	}
	std::printf("text tests passed\n");
	return 0;
}

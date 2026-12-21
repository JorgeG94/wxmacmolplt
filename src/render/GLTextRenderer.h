/*
 * GLTextRenderer: draws text with the legacy OpenGL pipeline from the glyph
 * atlases of src/core/text. All rasterising and layout is done by the core;
 * this class only uploads each atlas as an alpha texture and draws one
 * textured quad per glyph.
 *
 * Two atlases of one font are used: a large one for text that lives in the
 * scene and is scaled by the camera (mip-mapped), and a small one for screen
 * text, drawn texel for texel in window pixels. World text is queued while
 * the scene is drawn and flushed once the opaque geometry is in the depth
 * buffer, so it can be alpha blended with smooth edges.
 *
 * The atlases are CPU data shared by all windows and loaded once at start-up
 * by LoadFont(). Textures belong to a GL context, so each window owns a
 * GLTextRenderer (through its GLRenderCache) and uploads on first use, with
 * its context current. The destructor makes no GL calls; textures die with
 * the context.
 */

#ifndef GLTEXTRENDERER_H
#define GLTEXTRENDERER_H

#include "TextLayout.h"

#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace mmp {
namespace text {
class GlyphAtlas;
}
}

class GLTextRenderer {
public:
	enum class Face {
		World,	///< drawn in scene units, scaled and rotated by the modelview
		Screen	///< drawn in window pixels, one texel per pixel
	};

	/// Reads a TrueType file and builds both atlases for every renderer in the
	/// process. Call once, before any drawing. Throws mmp::Error if the file
	/// cannot be read or is not a usable font. Not thread-safe against drawing.
	static void LoadFont(const std::string & ttfPath);
	static bool FontLoaded();

	GLTextRenderer();
	~GLTextRenderer();
	GLTextRenderer(const GLTextRenderer &) = delete;
	GLTextRenderer & operator=(const GLTextRenderer &) = delete;

	/// Height of a capital letter in the face's own pixels: pass it as
	/// capHeight to draw a Screen string at its natural size.
	float NaturalCapHeight(Face face) const;

	/// The GL selection names (kind, index) that text queued from now on is
	/// drawn under, for GL_SELECT picking; 0, 0 means none.
	void SetPickName(unsigned int kind, unsigned int index);

	/// Draws one line of screen text immediately at the current modelview
	/// origin (window pixels), in the current colour (alpha included), blended
	/// and without depth. The anchor point lands on the origin. Does nothing
	/// if no font is loaded or the string has no visible glyphs. Needs a
	/// current GL context and leaves the GL state as it found it.
	void DrawScreen(std::string_view utf8, mmp::text::HorizontalAnchor horizontal,
					mmp::text::VerticalAnchor vertical);

	/// Queues one line of world text, to be drawn by FlushWorld(). It records
	/// the current modelview matrix, colour and pick name, so that a capital
	/// letter is `capHeight` units tall at the origin of that matrix, anchored
	/// there. Text is deferred because smooth edges need blending, and blended
	/// text must be drawn after all opaque geometry that may hide it.
	void QueueWorld(std::string_view utf8, mmp::text::HorizontalAnchor horizontal,
					mmp::text::VerticalAnchor vertical, float capHeight);

	/// Draws and clears the queued world text: alpha blended with the depth
	/// test on and depth writes off, so opaque geometry in front hides it and
	/// anything drawn afterwards (transparent surfaces) blends over it.
	/// Call after the opaque geometry, with the scene's projection set.
	void FlushWorld();

	/// Forgets queued text without drawing it (start of a frame).
	void DiscardWorld() { queued.clear(); }

private:
	struct Atlases;
	struct QueuedText {
		std::string text;
		mmp::text::HorizontalAnchor horizontal;
		mmp::text::VerticalAnchor vertical;
		float capHeight;
		float modelview[16];
		float color[4];
		unsigned int pickKind;
		unsigned int pickIndex;
	};
	std::vector<QueuedText> queued;
	unsigned int pickKind = 0;
	unsigned int pickIndex = 0;
	std::shared_ptr<const Atlases> atlases;	// shared, immutable
	unsigned int worldTexture = 0;			// 0 until uploaded
	unsigned int screenTexture = 0;

	static std::shared_ptr<const Atlases> & Shared();
	const mmp::text::GlyphAtlas * AtlasFor(Face face);
	void DrawNow(Face face, std::string_view utf8, mmp::text::HorizontalAnchor horizontal,
				 mmp::text::VerticalAnchor vertical, float capHeight);
	unsigned int EnsureTexture(Face face);
};

#endif

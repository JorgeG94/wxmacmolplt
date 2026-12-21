#include "mmp_gl.h"
#include "GLTextRenderer.h"

#include "GlyphAtlas.h"
#include "MacMolPlt.h"
#include "TrueTypeFont.h"

#include <cmath>
#include <fstream>
#include <iterator>
#include <vector>

using mmp::text::GlyphAtlas;
using mmp::text::TextLayout;

namespace {

// Atlas heights (ascent - descent, in pixels). The world atlas is much
// larger than text normally appears on screen: it is minified with mipmaps.
// The screen atlas gives a capital about 11 px tall, close to the bitmap font it
// replaces.
constexpr float kWorldPixelHeight = 48.0f;
constexpr int kWorldPadding = 4;	// keeps mip levels from mixing glyphs
constexpr float kScreenPixelHeight = 18.0f;
constexpr int kScreenPadding = 1;

// Fragments below this coverage are discarded so empty texels never touch the
// framebuffer; everything above it is blended.
constexpr float kAlphaCutoff = 0.01f;

}  // namespace

struct GLTextRenderer::Atlases {
	GlyphAtlas world;
	GlyphAtlas screen;
	explicit Atlases(const mmp::text::TrueTypeFont & font)
		: world(font, kWorldPixelHeight, kWorldPadding),
		  screen(font, kScreenPixelHeight, kScreenPadding) {}
};

// Set once at start-up by LoadFont(); the atlases are immutable.
std::shared_ptr<const GLTextRenderer::Atlases> & GLTextRenderer::Shared() {
	static std::shared_ptr<const Atlases> shared;
	return shared;
}

void GLTextRenderer::LoadFont(const std::string & ttfPath) {
	std::ifstream in(ttfPath, std::ios::binary);
	if (!in) throw mmp::Error("cannot open font file " + ttfPath);
	std::vector<unsigned char> bytes((std::istreambuf_iterator<char>(in)),
									 std::istreambuf_iterator<char>());
	const mmp::text::TrueTypeFont font(std::move(bytes));
	Shared() = std::make_shared<const Atlases>(font);
}

bool GLTextRenderer::FontLoaded() {
	return Shared() != nullptr;
}

GLTextRenderer::GLTextRenderer() = default;
GLTextRenderer::~GLTextRenderer() = default;

const GlyphAtlas * GLTextRenderer::AtlasFor(Face face) {
	if (!atlases) atlases = Shared();
	if (!atlases) return nullptr;
	return face == Face::World ? &atlases->world : &atlases->screen;
}

float GLTextRenderer::NaturalCapHeight(Face face) const {
	const auto & shared = atlases ? atlases : Shared();
	if (!shared) return 0.0f;
	return (face == Face::World ? shared->world : shared->screen).CapHeight();
}

unsigned int GLTextRenderer::EnsureTexture(Face face) {
	unsigned int & texture = face == Face::World ? worldTexture : screenTexture;
	if (texture != 0) return texture;
	const GlyphAtlas & atlas = face == Face::World ? atlases->world : atlases->screen;

	glPushAttrib(GL_TEXTURE_BIT);
	glPushClientAttrib(GL_CLIENT_PIXEL_STORE_BIT);
	glGenTextures(1, &texture);
	glBindTexture(GL_TEXTURE_2D, texture);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	if (face == Face::World) {
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR);
		glTexParameteri(GL_TEXTURE_2D, GL_GENERATE_MIPMAP, GL_TRUE);
	} else {
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	}
	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_ALPHA8, atlas.Width(), atlas.Height(), 0,
				 GL_ALPHA, GL_UNSIGNED_BYTE, atlas.Pixels().data());
	glPopClientAttrib();
	glPopAttrib();
	return texture;
}

void GLTextRenderer::SetPickName(unsigned int kind, unsigned int index) {
	pickKind = kind;
	pickIndex = index;
}

void GLTextRenderer::DrawScreen(std::string_view utf8,
								mmp::text::HorizontalAnchor horizontal,
								mmp::text::VerticalAnchor vertical) {
	DrawNow(Face::Screen, utf8, horizontal, vertical, NaturalCapHeight(Face::Screen));
}

void GLTextRenderer::QueueWorld(std::string_view utf8,
								mmp::text::HorizontalAnchor horizontal,
								mmp::text::VerticalAnchor vertical, float capHeight) {
	if (utf8.empty()) return;
	QueuedText entry;
	entry.text = std::string(utf8);
	entry.horizontal = horizontal;
	entry.vertical = vertical;
	entry.capHeight = capHeight;
	glGetFloatv(GL_MODELVIEW_MATRIX, entry.modelview);
	glGetFloatv(GL_CURRENT_COLOR, entry.color);
	entry.pickKind = pickKind;
	entry.pickIndex = pickIndex;
	queued.push_back(std::move(entry));
}

void GLTextRenderer::FlushWorld() {
	if (queued.empty()) return;
	GLint matrixMode;
	glGetIntegerv(GL_MATRIX_MODE, &matrixMode);
	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glPushAttrib(GL_CURRENT_BIT);
	for (const QueuedText & entry : queued) {
		glLoadMatrixf(entry.modelview);
		glColor4fv(entry.color);
		glLoadName(entry.pickKind);
		glPushName(entry.pickIndex);
		DrawNow(Face::World, entry.text, entry.horizontal, entry.vertical, entry.capHeight);
		glPopName();
	}
	glPopAttrib();
	glPopMatrix();
	glMatrixMode(static_cast<GLenum>(matrixMode));
	queued.clear();
}

void GLTextRenderer::DrawNow(Face face, std::string_view utf8,
							 mmp::text::HorizontalAnchor horizontal,
							 mmp::text::VerticalAnchor vertical, float capHeight) {
	const GlyphAtlas * atlas = AtlasFor(face);
	if (!atlas || utf8.empty()) return;
	const TextLayout layout = mmp::text::LayoutText(*atlas, utf8, horizontal, vertical);
	if (layout.quads.empty()) return;
	const unsigned int texture = EnsureTexture(face);
	const float scale = capHeight / atlas->CapHeight();

	glPushAttrib(GL_ENABLE_BIT | GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT |
				 GL_TEXTURE_BIT);
	glActiveTexture(GL_TEXTURE0);
	glDisable(GL_LIGHTING);
	glDisable(GL_TEXTURE_GEN_S);
	glDisable(GL_TEXTURE_GEN_T);
	glDisable(GL_CULL_FACE);
	glEnable(GL_TEXTURE_2D);
	glBindTexture(GL_TEXTURE_2D, texture);
	glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_MODULATE);
	glEnable(GL_BLEND);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_ALPHA_TEST);
	glAlphaFunc(GL_GREATER, kAlphaCutoff);
	if (face == Face::World) {
		glEnable(GL_DEPTH_TEST);
		glDepthMask(GL_FALSE);
	} else {
		glDisable(GL_DEPTH_TEST);
	}

	// The scene may leave a texture matrix behind (shadow mapping).
	GLint matrixMode;
	glGetIntegerv(GL_MATRIX_MODE, &matrixMode);
	glMatrixMode(GL_TEXTURE);
	glPushMatrix();
	glLoadIdentity();
	glMatrixMode(static_cast<GLenum>(matrixMode));

	glBegin(GL_QUADS);
	for (const mmp::text::TextQuad & quad : layout.quads) {
		float left = quad.left * scale, right = quad.right * scale;
		float bottom = quad.bottom * scale, top = quad.top * scale;
		if (face == Face::Screen) {
			// Whole-pixel positions keep the texel-for-pixel mapping sharp.
			const float dx = std::floor(left + 0.5f) - left;
			const float dy = std::floor(bottom + 0.5f) - bottom;
			left += dx;
			right += dx;
			bottom += dy;
			top += dy;
		}
		glTexCoord2f(quad.u0, quad.v1); glVertex3f(left, bottom, 0.0f);
		glTexCoord2f(quad.u1, quad.v1); glVertex3f(right, bottom, 0.0f);
		glTexCoord2f(quad.u1, quad.v0); glVertex3f(right, top, 0.0f);
		glTexCoord2f(quad.u0, quad.v0); glVertex3f(left, top, 0.0f);
	}
	glEnd();

	glMatrixMode(GL_TEXTURE);
	glPopMatrix();
	glMatrixMode(static_cast<GLenum>(matrixMode));
	glPopAttrib();
}

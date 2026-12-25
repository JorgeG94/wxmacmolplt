/*
 * A still picture of a Scene's atoms and bonds for publication, ray traced on
 * the CPU: smooth edges, a soft key light with soft shadows, ambient occlusion
 * and thin outlines. It needs no OpenGL and draws from the Scene and the
 * Camera alone.
 */

#ifndef MACMOLPLT_PUBLICATIONIMAGE_H
#define MACMOLPLT_PUBLICATIONIMAGE_H

#include "Camera.h"
#include "Geometries.h"
#include "RenderedImage.h"
#include "Scene.h"

#include <functional>
#include <string>
#include <vector>

enum class PublicationPreset {
	/// Matte colours, soft light and shadows, thin outlines. The default.
	Soft,
	/// Flat element colours with clear outlines: no shading, no shadows.
	Flat,
	/// Saturated colours with tight, strong highlights.
	Glossy
};

/// The numbers a preset stands for.
struct PublicationStyle {
	/// Towards the key light, in eye space (x right, y up, z to the viewer).
	/// Any length above zero.
	CPoint3D lightDirection = CPoint3D(-0.45f, 0.55f, 0.70f);
	float ambient = 0.0f;            ///< light every point gets, before occlusion
	float diffuse = 0.0f;            ///< light from the key light
	float highlight = 0.0f;          ///< brightness of the specular spot, 0 to 1
	float highlightSharpness = 1.0f; ///< its exponent: larger is tighter
	float limbDarkening = 0.0f;      ///< darkening where the surface turns away
	float occlusion = 0.0f;          ///< ambient occlusion strength, 0 to 1
	float occlusionReach = 0.0f;     ///< how far an occluder acts, model units
	float shadow = 0.0f;             ///< how much of the key light a shadow takes, 0 to 1
	float shadowSoftness = 0.0f;     ///< penumbra width per unit distance to the occluder
	/// Outline width in pixels of an image whose shorter side is 1000 pixels; it
	/// scales with the shorter side.
	float outlineWidth = 0.0f;
	float outlineDarkness = 0.0f; ///< 0: the surface's colour, 1: black
	/// Also outline where a bond meets an atom, which shading shows otherwise.
	bool outlineJoints = false;
	/// How far dark channels are raised: c becomes lift + c * (1 - lift).
	float lift = 0.0f;
	float saturation = 1.0f;
	/// Bond radius as a multiple of the radius the screen draws. Bonds stay
	/// thinner than the atoms they join.
	float bondScale = 1.0f;
};

PublicationStyle MakePublicationStyle(PublicationPreset preset);

enum class PublicationQuality {
	/// 2 x 2 samples per pixel, for a live preview.
	Preview,
	/// 4 x 4 samples per pixel, for saving.
	Final
};

/// The largest width or height, and the largest number of pixels, of an image.
constexpr int kMaxPublicationImageSide = 16384;
constexpr long long kMaxPublicationImagePixels = 1LL << 26;

struct PublicationImageOptions {
	PublicationStyle style = MakePublicationStyle(PublicationPreset::Soft);
	int width = 1200;
	int height = 900;
	/// Behind the molecule; not used when transparentBackground.
	SceneColor background = SceneColor{1.0f, 1.0f, 1.0f, 1.0f};
	/// Alpha is each pixel's coverage, and colours are not premultiplied by it.
	bool transparentBackground = false;
	PublicationQuality quality = PublicationQuality::Final;
	/// Threads to render with; 0: one per CPU (WorkerThread::GetCPUCount).
	/// The image does not depend on it.
	int threads = 0;
};

/// Told the fraction done, from 0 to 1, on the calling thread only. Returning
/// false cancels the render.
using PublicationProgress = std::function<bool(float)>;

/// Draws the scene's visible atoms and bonds as the camera sees them in a
/// viewport of the image's size; the camera's projection must have the image's
/// aspect ratio. Bond orders are always shown (multiple bonds as parallel
/// pipes, aromatic ones with a dashed pipe, hydrogen bonds dashed). See
/// PublicationImageOmissions for what is not drawn.
///
/// Returns an invalid image when the size is not positive or over the maximum,
/// the camera's projection is unusable, the progress callback cancels, or
/// memory or threads cannot be had. Besides the image it uses memory for one
/// tile of samples per thread and for the scene's primitives. An exception the
/// callback throws is passed on.
RenderedImage RenderPublicationImage(const Scene & scene, const Camera & camera,
									 const PublicationImageOptions & options,
									 const PublicationProgress & progress = PublicationProgress());

/// Plural names, for the user, of what the scene shows that
/// RenderPublicationImage does not draw. Empty when nothing is lost.
std::vector<std::string> PublicationImageOmissions(const Scene & scene);

#endif

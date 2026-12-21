/*
 * RenderBackend: what the canvas needs from a renderer.
 *
 * A backend draws a Scene seen through a Camera, on the window or into an
 * image of any size, and nothing else: it does not read the molecule or the
 * preferences. Everything it needs beyond the scene and the camera is in
 * RenderSettings (changes rarely, applied by Configure) and FrameOptions
 * (may change every frame). This header includes no OpenGL or wxWidgets
 * headers, so a WebGPU backend can implement it.
 *
 * Threading and context: all calls come from the GUI thread. The GL backend
 * needs its window's context to be current before every call; the canvas
 * makes it so.
 */

#ifndef RENDERBACKEND_H
#define RENDERBACKEND_H

#include "Camera.h"
#include "Geometries.h"
#include "Scene.h"

#include <string>
#include <vector>

/// An image a backend rendered offscreen.
struct RenderedImage {
	int width = 0;
	int height = 0;
	/// 4 bytes (red, green, blue, alpha) per pixel, the top row first. Empty
	/// when the backend could not render at the requested size.
	std::vector<unsigned char> rgba;

	bool IsValid() const {
		return width > 0 && height > 0 &&
			rgba.size() == static_cast<size_t>(width) * static_cast<size_t>(height) * 4;
	}
};

/// Options that change rarely: a change takes a call to Configure, which
/// may rebuild GPU resources (so it must not run in the middle of a frame).
struct RenderSettings {
	/// Tessellation of spheres and cylinders, 2 (coarse) to 40 (fine).
	int atomQuality = 20;
	/// 0: fixed function lighting, 1: per-pixel lighting, 2: per-pixel
	/// lighting with shadows. Needs shaders; falls back to 0 without them.
	int shaderMode = 0;
	float fillBrightness = 0.7f;	///< diffuse light, 0 to 1
	float pointBrightness = 0.7f;	///< specular light, 0 to 1
	/// The colour behind the scene. The app decides what it is (the
	/// preference, or black in the system's dark mode).
	SceneColor background = SceneColor{1.0f, 1.0f, 1.0f, 1.0f};
	/// Where the light is, in eye space (the shadow pass looks from here).
	CPoint3D lightPosition = CPoint3D(6.0f, 6.0f, 12.0f);
	/// The folder of the shader sources (perpixel_dirlight_*.glsl,
	/// shadows_*.glsl); only read when shaderMode is not 0.
	std::string shaderDirectory;
};

/// Which eye a frame is for. Quad buffer stereo draws a left and a right
/// frame with cameras that differ in their projection and in `eyeOffset`.
enum class StereoEye {
	None,	///< the ordinary, single frame
	Left,
	Right
};

/// What goes over the scene when the user rotates it: the Euler angles and
/// the outline of the trackball.
struct RotationOverlay {
	bool angles = false;
	bool trackball = false;
	/// The size the overlay is laid out for, in the window system's own
	/// units (wx logical pixels, which differ from device pixels on a
	/// scaled display).
	int layoutWidth = 0;
	int layoutHeight = 0;

	bool IsVisible() const { return angles || trackball; }
};

/// The rectangle of an area selection, in device pixels from the lower left
/// corner of the window.
struct SelectionRectangle {
	bool visible = false;
	int startX = 0;
	int startY = 0;
	int endX = 0;
	int endY = 0;
};

/// What changes from one frame to the next and is not part of the scene or
/// the camera: transient overlays and the stereo eye. Offscreen images ignore
/// the overlays.
struct FrameOptions {
	StereoEye eye = StereoEye::None;
	/// Moves the model in eye space, applied before the camera's view (the
	/// eye's half of the eye separation).
	CPoint3D eyeOffset = CPoint3D(0.0f, 0.0f, 0.0f);
	RotationOverlay rotationOverlay;
	SelectionRectangle selection;
	/// With shadows (RenderSettings::shaderMode 2): the point the light
	/// looks at, in eye space, and the radius of the sphere around it the
	/// shadow map has to cover.
	CPoint3D shadowFocus = CPoint3D(0.0f, 0.0f, 0.0f);
	float shadowReach = 1.0f;
};

class RenderBackend {
public:
	virtual ~RenderBackend() {}

	/// Applies the settings. The first call also sets up the backend's
	/// resources, so call it before the first frame, and again whenever the
	/// settings change.
	virtual void Configure(const RenderSettings & settings) = 0;

	/// The size of the window in device pixels, for the frames that follow.
	virtual void Resize(int width, int height) = 0;

	/// Draws the scene as the camera sees it into the window. The caller
	/// presents the result.
	virtual void Render(const Scene & scene, const Camera & camera,
						const FrameOptions & frame) = 0;

	/// Draws the scene into an image of the given size, independent of the
	/// window (its size, its scale factor, whether it is covered). The
	/// camera's projection must have the aspect ratio of the image, or a
	/// piece of the view (a tile of a larger image) as a frustum. An invalid
	/// image says the backend could not render offscreen.
	virtual RenderedImage RenderOffscreen(const Scene & scene, const Camera & camera,
										  const FrameOptions & frame,
										  int width, int height) = 0;

	/// Drops what the backend derived from the scene that it kept between
	/// frames (uploaded meshes, depth sorted transparent triangles). Call it
	/// when the scene's surfaces changed; the next frame rebuilds them.
	virtual void ReleaseSceneResources() = 0;

	/// Returns when the GPU has finished what was drawn (for timing).
	virtual void Finish() = 0;
};

#endif

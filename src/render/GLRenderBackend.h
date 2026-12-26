/*
 * GLRenderBackend: the legacy OpenGL (fixed function, GLU quadrics, optional
 * GLSL 1.x shaders) implementation of RenderBackend.
 *
 * One backend belongs to one window (one GL context). It owns what the window
 * used to keep for drawing: the sphere display list, the shaders and shadow
 * map, the annotation texture, GPU buffers for surface meshes and text
 * (GLRenderCache) and the depth sorted transparent triangles.
 */

#ifndef GLRENDERBACKEND_H
#define GLRENDERBACKEND_H

#include "RenderBackend.h"

#include <memory>

class GLRenderCache;
class myGLTriangle;
struct SceneSurface1D;

class GLRenderBackend : public RenderBackend {
public:
	GLRenderBackend();
	~GLRenderBackend() override;

	void Configure(const RenderSettings & settings) override;
	void Resize(int width, int height) override;
	void Render(const Scene & scene, const Camera & camera,
				const FrameOptions & frame) override;
	RenderedImage RenderOffscreen(const Scene & scene, const Camera & camera,
								  const FrameOptions & frame,
								  int width, int height) override;
	void ReleaseSceneResources() override;
	void Finish() override;

	GLRenderBackend(const GLRenderBackend &) = delete;
	GLRenderBackend & operator=(const GLRenderBackend &) = delete;

private:
	/// One-time GL state: lighting model, materials, the annotation texture.
	void InitializeContext();
	/// Draws the scene with the matrices already loaded (projection set,
	/// model view the identity or the eye offset). `withShaders` is false for
	/// the shadow pass.
	void DrawFrame(const Scene & scene, const Camera & camera,
				   const FrameOptions & frame, bool withShaders);
	/// Renders the scene from the light into the shadow map.
	void DrawShadowMap(const Scene & scene, const Camera & camera,
					   const FrameOptions & frame);
	void ShowRotation(const Scene & scene, const Camera & camera,
					  const RotationOverlay & overlay);
	void DrawSelectionRectangle(const Scene & scene, const SelectionRectangle & selection);
	void DrawStaticLabel(const Scene & scene, const char * label, float x, float y,
						 int layoutWidth, int layoutHeight);
	void DrawLabel(const Scene & scene, const Camera & camera);
	void SortTransparentTriangles(const Matrix4D & rotation);
	void DrawTransparentTriangles();
	void DrawAtomHalos(const Scene & scene);
	void DrawMoleculeCoreGL(const Scene & scene, const Camera & camera);
	void AddAxisGL(const Scene & scene);
	void AddSymmetryOperators(const Scene & scene);
	void DrawSceneProfileGL(const SceneSurface1D & surface, const Camera & camera);
	long DrawSceneSurfaceGL(const SceneSurface & surface, const Camera & camera,
							myGLTriangle * transpTri);
	void DeleteShaderResources();
	void BuildSphereList();
	void BuildShaders();
	/// The transparent surfaces of the scene, as depth sorted triangles.
	void BuildTransparentTriangles(const Scene & scene, const Camera & camera);
	void ReleaseTransparentTriangles();
	/// Makes an offscreen framebuffer of this size the draw target; false
	/// without framebuffer objects.
	bool BindOffscreenBuffer(int width, int height);

	RenderSettings settings_;
	bool contextInitialized_ = false;
	bool configured_ = false;
	bool drawing_ = false;	///< guards against drawing from within a draw
	int viewWidth_ = 0;
	int viewHeight_ = 0;

	std::unique_ptr<GLRenderCache> renderCache_;	///< GPU buffers for meshes and text
	std::unique_ptr<myGLTriangle[]> transparentTriangles_;
	std::unique_ptr<float[]> transparentSortDepth_;	///< rotated z of each triangle
	std::unique_ptr<long[]> transparentOrder_;		///< back to front
	long transparentCount_ = 0;
	bool transparentValid_ = false;
	Matrix4D transparentSortRotation_;	///< the rotation the order was sorted for

	unsigned int sphereList_ = 0;
	unsigned int shaderProgram_ = 0;
	unsigned int depthFramebuffer_ = 0;
	unsigned int depthTexture_ = 0;
	unsigned int annotationTexture_ = 0;	///< arrowheads of length annotations

	unsigned int offscreenFramebuffer_ = 0;
	unsigned int offscreenColor_ = 0;
	unsigned int offscreenDepth_ = 0;
};

#endif

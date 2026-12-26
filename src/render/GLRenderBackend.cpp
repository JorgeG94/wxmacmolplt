/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	Added RotateMoleculeGL routine and code to generate the angle strings and trackball - BMB July 2001
	Corrected Create3DGLPICT for resolutions other than 72 dpi - BMB Feb 2002
*/

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <algorithm>

#include "GLRenderBackend.h"

#include "mmp_gl.h"
#include "Math3D.h"
#include "patterns.h"
#include "Files.h"
#include "GLBondDrawing.h"
#include "GLRenderCache.h"
#include "Log.h"
#include "Scene.h"
#include "SceneSurfaceGeometry.h"

// ----------------------------------------------------------------------------
// FUNCTION PROTOTYPES
// ----------------------------------------------------------------------------

void DrawPipeCylinder(float length, GLUquadric *quadric, unsigned int ncaps,
					  GLuint sphere_list, float radius, long quality);
void DrawPipeSpheres(const SceneColor & color, float length, float scale_factor,
					 bool is_masked, GLuint sphere_list);
void DashedQuadFromLine(const CPoint3D& pt1, const CPoint3D& pt2, float width,
						float m[16], const CPoint3D& x_world, float offset,
						GLuint length_anno_tex_id, float label_size,
						bool draw_label = true);
void DrawAngleAnnotation(const CPoint3D *pt1, const CPoint3D *pt2,
						 const CPoint3D *pt3, float bond_width, float label_size,
						 GLuint length_anno_tex_id, CPoint3D *ambig_axis = NULL);
void CreateCylinderFromLine(GLUquadricObj * qobj, const CPoint3D & lineStart,
							const CPoint3D & lineEnd, float lineWidth,
							int nslices = 4, int nstacks = 1, bool cap = false);
void DrawRotationAxis(const CPoint3D & lineStart, const CPoint3D & lineEnd,
					  const int & order);
void DrawInversionPoint(const CPoint3D & origin);
void DrawTranslucentPlane(const CPoint3D & origin, const CPoint3D & p1,
						  const CPoint3D & p2);
void DrawArrow(const float & length, const float & width, const int & quality);
void DrawSceneString(const float scale_factor, const float shift_x,
		             const float shift_y, const float shift_z,
					 const std::string& label);
void DrawString(const char *str);

namespace {

// Text keeps the sizes the glf fonts gave it, so label size preferences mean
// what they always did. Each constant is the height of a capital letter in the
// units the caller scales by.
const float kVectorLabelCapHeight = 1.28f;		// glf outline glyphs: -0.60 to 0.68
const float kBitmapLabelCapHeight = 0.043f;		// arial1.bmf glyphs, in bitmap units
const float kBitmapLabelBaseline = 0.0117f;		// baseline above the bitmap cell's bottom
const float kStaticLabelBaseline = 4.0f;		// pixels above the requested y

}  // namespace

static void SetSceneColor(const SceneColor & color) {
	glColor4f(color.r, color.g, color.b, color.a);
}

/// Draws a bonding site as a capped rod from the origin, which the caller has
/// moved to the atom's centre.
static void DrawBondSite(const SceneBondSite & site, GLUquadricObj * quadric) {
	SetSceneColor(site.color);
	CreateCylinderFromLine(quadric, CPoint3D(0.0f, 0.0f, 0.0f),
						   site.direction * site.length, site.radius, 10, 3, true);
}

// ----------------------------------------------------------------------------
// GLOBALS
// ----------------------------------------------------------------------------

const GLubyte stippleMask[128] = {
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00,
	0xaa, 0xaa, 0xaa, 0xaa, 0x00, 0x00, 0x00, 0x00,
	0x22, 0x22, 0x22, 0x22, 0x00, 0x00, 0x00, 0x00
};

GLfloat d_specular[] = {0.1f, 0.1f, 0.1f, 1.0};
GLfloat d_shininess = 1.0;
GLfloat d_diffuse[] = {0.02f,0.02f,0.02f,0.8f};
GLfloat d_ambient[] = {0.1f,0.1f,0.1f,0.8f};

GLfloat l_emissive[] = {0.0, 0.0, 0.0, 1.0};
GLfloat l_specular[] = {0.8f, 0.8f, 0.8f, 1.0};
GLfloat l_shininess = 80.0;
GLfloat l_diffuse[] = {0.2f,0.2f,0.2f,0.8f};
GLfloat l_ambient[] = {0.1f,0.1f,0.1f,0.8f};

// ----------------------------------------------------------------------------
// FUNCTION DEFINITIONS
// ----------------------------------------------------------------------------

static void DrawSceneAnnotation(const SceneAnnotation & annotation,
								unsigned int lengthTexture);

/// A 3D surface whose mesh has alpha: drawn last, depth sorted.
static bool IsTransparentSurface(const SceneSurface & surface) {
	const SceneSurface3D * volume = std::get_if<SceneSurface3D>(&surface);
	return volume && volume->mesh.blended;
}

/// Side of the square depth texture the shadows are rendered into.
static const int kShadowMapSize = 512;

GLRenderBackend::GLRenderBackend()
	: renderCache_(new GLRenderCache) {
	for (int column = 0; column < 4; column++) {
		for (int row = 0; row < 4; row++) {
			transparentSortRotation_[column][row] = (column == row) ? 1.0f : 0.0f;
		}
	}
}

// The GL objects die with the window's context; the cache makes no GL calls
// when it is destroyed either.
GLRenderBackend::~GLRenderBackend() {}

/**
 * Frees the transparent triangles and the cached meshes. It should be called
 * when surfaces are updated (which changes the triangles) or the view changes
 * the sort order. It does not remake anything: the next frame does.
 */
void GLRenderBackend::ReleaseSceneResources() {
	ReleaseTransparentTriangles();
	if (renderCache_) renderCache_->Invalidate();
}

void GLRenderBackend::ReleaseTransparentTriangles() {
	transparentTriangles_.reset();
	transparentSortDepth_.reset();
	transparentOrder_.reset();
	transparentCount_ = 0;
	transparentValid_ = false;
}

void GLRenderBackend::Resize(int width, int height) {
	viewWidth_ = width;
	viewHeight_ = height;
}

void GLRenderBackend::Finish() {
	glFinish();
}

/**
 * Initializes OpenGL state that does not depend on the settings. The OpenGL
 * context isn't ready when the window is made, so this runs on the first
 * Configure.
 */
void GLRenderBackend::InitializeContext() {

	glewInit();

	const GLubyte * version = glGetString(GL_VERSION);
	const GLubyte * renderer = glGetString(GL_RENDERER);
	MMP_LOG_INFO("OpenGL %s, renderer %s",
				 version ? reinterpret_cast<const char *>(version) : "(unknown)",
				 renderer ? reinterpret_cast<const char *>(renderer) : "(unknown)");

	// Initialize the OpenGL state here.
	glEnable(GL_DEPTH_TEST);
	
	//  glShadeModel(GL_FLAT);
	glShadeModel(GL_SMOOTH);
	glPolygonMode(GL_FRONT_AND_BACK,GL_FILL);
	glPolygonOffset (1.0, 1.0);
	
	GLfloat mat_specular[] = {0.8f, 0.8f, 0.8f, 1.0f};
	GLfloat mat_shininess[] = {80.0};
	GLfloat mat_diffuse[] = {0.2f,0.2f,0.2f,0.8f};
	GLfloat mat_ambient[] = {0.1f,0.1f,0.1f,0.8f};

	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, mat_specular);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SHININESS, mat_shininess);
	glMaterialfv(GL_FRONT_AND_BACK, GL_DIFFUSE, mat_diffuse);
	glMaterialfv(GL_FRONT_AND_BACK, GL_AMBIENT, mat_ambient);

	// Setup the static lighting properties.
	GLfloat model_ambient[4] = {0.1f, 0.1f, 0.1f, 0.1f};
	glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
	glEnable(GL_COLOR_MATERIAL);
	glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);
	glLightModeli(GL_LIGHT_MODEL_LOCAL_VIEWER, GL_TRUE);
	glLightModelfv(GL_LIGHT_MODEL_AMBIENT, model_ambient);

	// We make a texture of arrowheads for the annotations. The arrowheads
	// will point in the direction the annotations can be moved.
	unsigned char texture[16 * 16] = {
		255,   0,   0,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255,   0,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255, 255,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255, 255, 255, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255, 255, 255, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255, 255,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255, 255,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255, 255,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255, 255,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255, 255,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255, 255,   0,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
		255,   0,   0,   0,   0,   0,   0,   0, 0, 0, 0, 0, 0, 0, 0, 0,
	};

	GLuint texture_id = 0;
	glGenTextures(1, &texture_id);
	annotationTexture_ = texture_id;
	glBindTexture(GL_TEXTURE_2D, annotationTexture_);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_ALPHA, 16, 16, 0, GL_ALPHA,
				 GL_UNSIGNED_BYTE, texture);

	contextInitialized_ = true;
}

void GLRenderBackend::Configure(const RenderSettings & settings) {
	settings_ = settings;
	if (!contextInitialized_) InitializeContext();
	BuildSphereList();

	// Set the background color to the user's preference.
	glClearColor(settings_.background.r, settings_.background.g,
				 settings_.background.b, 1.0f);

	// Setup two lights on either side of the camera.
	const float fillBrightness = settings_.fillBrightness;
	const float PointBrightness = settings_.pointBrightness;
	GLfloat diffuse[4]  = {fillBrightness, fillBrightness, fillBrightness, 0.0f};
	GLfloat specular[4] = {PointBrightness, PointBrightness, PointBrightness, 0.0f};
	GLfloat ambient[4] = {0.2f, 0.2f, 0.2f, 1.0};
	GLfloat light_pos[4] = {settings_.lightPosition.x, settings_.lightPosition.y,
							settings_.lightPosition.z, 0.0f};

	// Make sure we're in eye space so that the lights always
	// illuminate the visible scene.
	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();

	glLightfv(GL_LIGHT0, GL_AMBIENT, ambient);
	glLightfv(GL_LIGHT0, GL_DIFFUSE, diffuse);
	glLightfv(GL_LIGHT0, GL_SPECULAR, specular);
	glLightfv(GL_LIGHT0, GL_POSITION, light_pos);
	glEnable(GL_LIGHT0);

	BuildShaders();
	configured_ = true;
}

/// All atoms are drawn using one display list that draws a sphere, whose
/// tessellation follows the atom quality.
void GLRenderBackend::BuildSphereList() {
	if (sphereList_) {
		glDeleteLists(sphereList_, 1);
	}

	int nlevels;

	// We do some funny mapping from display quality (2 - 40) to number of
	// subdivisions.  2 maps to 0 levels, while all other values are mapped
	// such that 13 -> 3 levels and 40 -> 7 levels.  Levels >7 recurse too
	// much.
	if (settings_.atomQuality == 2) {
		nlevels = 0;
	} else {
		nlevels = (int) ((settings_.atomQuality - 13.0f) *
						 (4.0f / 27.0f) + 3.0f);
	}

	sphereList_ = glGenLists(1);
	glNewList(sphereList_, GL_COMPILE);

	const OctahedronMesh mesh = GenerateOctahedron(nlevels);
	glVertexPointer(3, GL_FLOAT, 0, mesh.verts.data());

	glEnableClientState(GL_VERTEX_ARRAY);
	glEnableClientState(GL_NORMAL_ARRAY);
	glVertexPointer(3, GL_FLOAT, 0, mesh.verts.data());
	glNormalPointer(GL_FLOAT, 0, mesh.normals.data());
	glDrawElements(GL_TRIANGLES, mesh.NumFaces() * 3, GL_UNSIGNED_INT, mesh.faces.data());
	glDisableClientState(GL_NORMAL_ARRAY);
	glDisableClientState(GL_VERTEX_ARRAY);

	glEndList();
}

void GLRenderBackend::DeleteShaderResources() {
	if (depthFramebuffer_) {
		GLuint framebuffer = depthFramebuffer_;
		glDeleteFramebuffersEXT(1, &framebuffer);
		depthFramebuffer_ = 0;
	}
	if (depthTexture_) {
		GLuint texture = depthTexture_;
		glDeleteTextures(1, &texture);
		depthTexture_ = 0;
	}
	if (shaderProgram_) {
		glDeleteProgram(shaderProgram_);
		shaderProgram_ = 0;
	}
}

void GLRenderBackend::BuildShaders() {
	if (!GLEW_VERSION_2_0) return;
	DeleteShaderResources();

	std::string vpath, fpath;
	if (settings_.shaderMode == 1) {
		vpath = settings_.shaderDirectory + "/perpixel_dirlight_v.glsl";
		fpath = settings_.shaderDirectory + "/perpixel_dirlight_f.glsl";
		shaderProgram_ = GetShaderProgramFromFiles(vpath, fpath);
	} else if (settings_.shaderMode == 2) {
		vpath = settings_.shaderDirectory + "/shadows_v.glsl";
		fpath = settings_.shaderDirectory + "/shadows_f.glsl";
		shaderProgram_ = GetShaderProgramFromFiles(vpath, fpath);

		GLuint depth_tex_id = 0;
		glGenTextures(1, &depth_tex_id);
		depthTexture_ = depth_tex_id;
		glBindTexture(GL_TEXTURE_2D, depthTexture_);
		glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT16, kShadowMapSize,
					 kShadowMapSize, 0, GL_DEPTH_COMPONENT, GL_FLOAT, NULL);
		glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_BORDER);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_BORDER);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_NONE);
		glTexParameteri(GL_TEXTURE_2D, GL_DEPTH_TEXTURE_MODE, GL_INTENSITY);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_COMPARE_R_TO_TEXTURE);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_FUNC, GL_LEQUAL);

		GLuint framebuffer = 0;
		glGenFramebuffersEXT(1, &framebuffer);
		depthFramebuffer_ = framebuffer;
		glBindFramebufferEXT(GL_FRAMEBUFFER_EXT, depthFramebuffer_);
		glFramebufferTexture2DEXT(GL_FRAMEBUFFER_EXT,
								  GL_DEPTH_ATTACHMENT_EXT, GL_TEXTURE_2D,
								  depthTexture_, 0);
		glDrawBuffer(GL_NONE);
		glReadBuffer(GL_NONE);

		GLenum status = glCheckFramebufferStatusEXT(GL_FRAMEBUFFER_EXT);
		if (status != GL_FRAMEBUFFER_COMPLETE_EXT) {
			MMP_LOG_ERROR("Shadow map framebuffer is incomplete (status 0x%x)",
						  static_cast<unsigned int>(status));
		}

		glBindFramebufferEXT(GL_FRAMEBUFFER_EXT, 0);
	}

	if (shaderProgram_) {
		glUseProgram(shaderProgram_);

		CPoint3D lightvec = settings_.lightPosition;
		Normalize3D(&lightvec);
		GLint light_pos_loc = glGetUniformLocation(shaderProgram_, "light_dir");
		if (light_pos_loc >= 0) {
			glUniform3f(light_pos_loc, lightvec.x, lightvec.y, lightvec.z);
		} else {
			MMP_LOG_WARNING("Shader has no light_dir uniform; the light direction is not set");
		}

		GLint uniform_loc = glGetUniformLocation(shaderProgram_, "depth_map");
		if (uniform_loc >= 0) {
			glUniform1i(uniform_loc, 0);
		}

		glUseProgram(0);
	}
}

/// Loads the camera's projection and an identity model view (the eye offset
/// for the stereo frames).
static void LoadCameraMatrices(const Camera & camera, const CPoint3D & eyeOffset) {
	glMatrixMode(GL_PROJECTION);
	glLoadMatrixf(camera.GetProjectionMatrix());
	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();
	if (eyeOffset.x != 0.0f || eyeOffset.y != 0.0f || eyeOffset.z != 0.0f) {
		glTranslatef(eyeOffset.x, eyeOffset.y, eyeOffset.z);
	}
}

void GLRenderBackend::Render(const Scene & scene, const Camera & camera,
							 const FrameOptions & frame) {
	glViewport(0, 0, (GLint) viewWidth_, (GLint) viewHeight_);

	if (frame.eye == StereoEye::None) {
		if (settings_.shaderMode == 2) {
			DrawShadowMap(scene, camera, frame);
		}
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		LoadCameraMatrices(camera, CPoint3D(0.0f, 0.0f, 0.0f));
		DrawFrame(scene, camera, frame, true);
	} else {
		glDrawBuffer(frame.eye == StereoEye::Left ? GL_BACK_LEFT : GL_BACK_RIGHT);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		LoadCameraMatrices(camera, frame.eyeOffset);
		DrawFrame(scene, camera, frame, true);
	}
}

bool GLRenderBackend::BindOffscreenBuffer(int width, int height) {
	if (!(GLEW_VERSION_3_0 || GLEW_ARB_framebuffer_object)) return false;
	GLuint fbo = 0, colorBuffer = 0, depthBuffer = 0;
	glGenFramebuffers(1, &fbo);
	glBindFramebuffer(GL_FRAMEBUFFER, fbo);
	glGenRenderbuffers(1, &colorBuffer);
	glBindRenderbuffer(GL_RENDERBUFFER, colorBuffer);
	glRenderbufferStorage(GL_RENDERBUFFER, GL_RGBA8, width, height);
	glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0,
							  GL_RENDERBUFFER, colorBuffer);
	glGenRenderbuffers(1, &depthBuffer);
	glBindRenderbuffer(GL_RENDERBUFFER, depthBuffer);
	glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, width, height);
	glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,
							  GL_RENDERBUFFER, depthBuffer);
	offscreenFramebuffer_ = fbo;
	offscreenColor_ = colorBuffer;
	offscreenDepth_ = depthBuffer;
	if (glCheckFramebufferStatus(GL_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		glDeleteRenderbuffers(1, &depthBuffer);
		glDeleteRenderbuffers(1, &colorBuffer);
		glDeleteFramebuffers(1, &fbo);
		offscreenFramebuffer_ = offscreenColor_ = offscreenDepth_ = 0;
		return false;
	}
	return true;
}

RenderedImage GLRenderBackend::RenderOffscreen(const Scene & scene, const Camera & camera,
											   const FrameOptions & frame,
											   int width, int height) {
	RenderedImage image;
	if (!configured_ || width < 1 || height < 1) return image;

	GLint savedView[4];
	glGetIntegerv(GL_VIEWPORT, savedView);

	// An offscreen framebuffer, so the image does not depend on the window's
	// size, its scale factor, or whether it is covered: reading back a
	// window's own buffers is undefined then.
	if (!BindOffscreenBuffer(width, height)) {
		MMP_LOG_ERROR("RenderOffscreen: no offscreen framebuffer");
		return image;
	}
	glViewport(0, 0, width, height);

	// The overlays belong to the window.
	FrameOptions offscreenFrame = frame;
	offscreenFrame.rotationOverlay = RotationOverlay();
	offscreenFrame.selection = SelectionRectangle();

	glPixelStorei(GL_PACK_ALIGNMENT, 1);
	glDrawBuffer(GL_COLOR_ATTACHMENT0);
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
	LoadCameraMatrices(camera, CPoint3D(0.0f, 0.0f, 0.0f));
	DrawFrame(scene, camera, offscreenFrame, true);
	glFinish();

	std::vector<unsigned char> bottomUp(static_cast<size_t>(width) * height * 4, 0);
	glReadBuffer(GL_COLOR_ATTACHMENT0);
	glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, bottomUp.data());

	GLuint fbo = offscreenFramebuffer_, colorBuffer = offscreenColor_,
		   depthBuffer = offscreenDepth_;
	glBindFramebuffer(GL_FRAMEBUFFER, 0);
	glDeleteRenderbuffers(1, &depthBuffer);
	glDeleteRenderbuffers(1, &colorBuffer);
	glDeleteFramebuffers(1, &fbo);
	offscreenFramebuffer_ = offscreenColor_ = offscreenDepth_ = 0;
	glDrawBuffer(GL_BACK);
	glReadBuffer(GL_BACK);
	glViewport(savedView[0], savedView[1], savedView[2], savedView[3]);

	// OpenGL's rows run bottom to top.
	image.width = width;
	image.height = height;
	image.rgba.resize(bottomUp.size());
	const size_t stride = static_cast<size_t>(width) * 4;
	for (int row = 0; row < height; row++) {
		std::copy(bottomUp.begin() + static_cast<size_t>(height - 1 - row) * stride,
				  bottomUp.begin() + static_cast<size_t>(height - row) * stride,
				  image.rgba.begin() + static_cast<size_t>(row) * stride);
	}
	return image;
}

/// Renders the scene from the light into the depth texture, then sets the
/// texture matrix that maps the scene's vertices into it.
void GLRenderBackend::DrawShadowMap(const Scene & scene, const Camera & camera,
									const FrameOptions & frame) {
	const CPoint3D & world_focus = frame.shadowFocus;
	const float max_reach = frame.shadowReach;
	const CPoint3D & light = settings_.lightPosition;

	// Render to depth texture.
	glBindTexture(GL_TEXTURE_2D, depthTexture_);
	glBindFramebufferEXT(GL_FRAMEBUFFER_EXT, depthFramebuffer_);

	glClear(GL_DEPTH_BUFFER_BIT);
	glViewport(0, 0, kShadowMapSize, kShadowMapSize);

	CPoint3D a(light.x, light.y, light.z);
	float dist = (world_focus - a).Magnitude();

	float theta = 2.0f * atan(max_reach / dist) * kRadToDegree;
	float my_near = dist - max_reach;
	if (my_near < 0.0f) {
		my_near = 0.1f;
	}

	glMatrixMode(GL_PROJECTION);
	glLoadIdentity();
	gluPerspective(theta, 1.0f, my_near, dist + max_reach);

	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();
	gluLookAt(light.x, light.y, light.z,
			  world_focus.x, world_focus.y, world_focus.z,
			  0.0, 1.0, 0.0);

	glPolygonOffset(4, 4);
	glEnable(GL_POLYGON_OFFSET_FILL);
	FrameOptions shadowFrame = frame;
	shadowFrame.rotationOverlay = RotationOverlay();
	DrawFrame(scene, camera, shadowFrame, false);
	glDisable(GL_POLYGON_OFFSET_FILL);

	// Back to normal now.
	glBindFramebufferEXT(GL_FRAMEBUFFER_EXT, 0);
	glViewport(0, 0, (GLint) viewWidth_, (GLint) viewHeight_);

	// Set up texture matrix so that it transforms vertex coordinates
	// into indices for the depth texture.
	glMatrixMode(GL_TEXTURE);
	glLoadIdentity();
	glTranslatef(0.5f, 0.5f, 0.5f);
	glScalef(0.5f, 0.5f, 0.5f);
	gluPerspective(theta, 1.0f, my_near, dist + max_reach);
	gluLookAt(light.x, light.y, light.z,
			  world_focus.x, world_focus.y, world_focus.z,
			  0.0, 1.0, 0.0);
}

/**
 Display a transformation annotation, optionally consisting of Euler
 angles and an outline of the trackball's footprint.
 */
void GLRenderBackend::ShowRotation(const Scene & scene, const Camera & camera,
								   const RotationOverlay & overlay) {
	
	GLint matrixMode;
	glGetIntegerv(GL_MATRIX_MODE, &matrixMode);
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();
	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();
	int hsize = overlay.layoutWidth;
	int vsize = overlay.layoutHeight;
	glScalef(2.0f / hsize, -2.0f /  vsize, 1.0);
	glTranslatef(-hsize / 2.0f, -vsize / 2.0f, 0.0);

	glColor3f(scene.foreground.r, scene.foreground.g, scene.foreground.b);

	if (overlay.angles) {
		char AngleString[50];
		float psi, phi, theta;
		Matrix4D rotation;
		CopyMatrix(camera.GetViewRotation(), rotation);
		MatrixToEulerAngles(rotation, &psi, &phi, &theta);
		snprintf(AngleString, sizeof(AngleString),
				 "%.2f, %.2f, %.2f, Scale:%.2f",
				 psi, phi, theta, camera.GetViewWindowSize());

		DrawStaticLabel(scene, AngleString, 10, -20, hsize, vsize);
	}

	//Draw the trackball outline
	if (overlay.trackball) {
		int centerX = hsize / 2; 
		int centerY = vsize / 2;
		int sphereRadius;
		if (centerX >= centerY)
			sphereRadius   = (int) (((float) centerX) * 0.9);
		else
			sphereRadius   = (int) (((float) centerY) * 0.9);
		int NumDivisions = (int) (20.0 * (1.0 + sphereRadius / 200.0));
		float divarc = (2 * kPi) / NumDivisions;

		glLineWidth(1);
		glBegin(GL_LINE_LOOP);
		glVertex3d(centerX - sphereRadius, centerY, 0.0);
		for (int i=0; i<NumDivisions; i++) {
			float x = centerX - (sphereRadius*cos(i*divarc));
			float y = centerY + (sphereRadius*sin(i*divarc));
			glVertex3d(x, y, 0.0);
		}
		glEnd();
	}
	glPopMatrix(); // GL_MODELVIEW
	glMatrixMode(GL_PROJECTION);
	glPopMatrix();
	glMatrixMode(matrixMode);
	
}

/// The translucent rectangle and dashed outline of an area selection.
void GLRenderBackend::DrawSelectionRectangle(const Scene & scene,
											 const SelectionRectangle & selection) {
	glEnable(GL_BLEND);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();

	gluOrtho2D(0, viewWidth_, 0, viewHeight_);

	glColor4f(0.5f, 0.5f, 0.5f, 0.4f);
	glRectf(selection.startX, selection.startY, selection.endX, selection.endY);

	glDisable(GL_DEPTH_TEST);
	glEnable(GL_LINE_STIPPLE);
	glLineStipple(3, (GLushort) 43690);
	glColor4f(scene.foreground.r, scene.foreground.g, scene.foreground.b, 0.9f);
	glLineWidth(2.0f);
	glBegin(GL_LINE_LOOP);
		glVertex2f(selection.startX, selection.startY);
		glVertex2f(selection.endX, selection.startY);
		glVertex2f(selection.endX, selection.endY);
		glVertex2f(selection.startX, selection.endY);
	glEnd();
	glLineWidth(1.0f);
	glDisable(GL_LINE_STIPPLE);
	glEnable(GL_DEPTH_TEST);

	glPopMatrix();

	glMatrixMode(GL_MODELVIEW);
	glPopMatrix();

	glDisable(GL_BLEND);
}

/// Binds the shader program and, for shadows, the depth map.
static void UseShader(unsigned int program, unsigned int depthTexture) {
	glBindTexture(GL_TEXTURE_2D, depthTexture);
	glUseProgram(program);
}

/// The scene's transparent surfaces as triangles, sorted back to front.
void GLRenderBackend::BuildTransparentTriangles(const Scene & scene, const Camera & camera) {
	long totalTriCount = 0;
	for (const SceneSurface & surface : scene.surfaces) {
		if (SurfaceHeader(surface).visible && IsTransparentSurface(surface)) {
			totalTriCount += static_cast<long>(
				std::get<SceneSurface3D>(surface).mesh.indices.size() / 3);
		}
	}
	transparentTriangles_.reset(new myGLTriangle[totalTriCount]);
	transparentSortDepth_.reset(new float[totalTriCount]);
	transparentOrder_.reset(new long[totalTriCount]);
	transparentCount_ = totalTriCount;

	long triStartCount = 0;
	for (const SceneSurface & surface : scene.surfaces) {
		if (SurfaceHeader(surface).visible && IsTransparentSurface(surface)) {
			triStartCount += DrawSceneSurfaceGL(surface, camera,
				&(transparentTriangles_[triStartCount]));
		}
	}
	transparentCount_ = triStartCount;
	for (long i = 0; i < transparentCount_; i++) transparentOrder_[i] = i;
	SortTransparentTriangles(camera.GetViewRotation());
	transparentValid_ = true;
}

/**
 * Draws molecular structures, surfaces, and annotations.
 * @pre Context, projection, and viewport have been set; the model view
 * matrix is the identity (or the stereo eye offset).
 */
void GLRenderBackend::DrawFrame(const Scene & scene, const Camera & camera,
								const FrameOptions & frame, bool do_shader) {
	if (drawing_) return;	//a previous call in the stack is already drawing. Do not repeat.
	GLRenderCache::Scope renderCacheScope(renderCache_.get());
	renderCache_->BeginFrame();
	renderCache_->Text().DiscardWorld();
	
	drawing_ = true;	//set the flag to prevent calls from drawing at the same time.

	// Make (0, 0, WindowSize) the origin.  Moves geometry away from camera.
	glTranslatef(0, 0, -camera.GetViewWindowSize());

	if ((scene.symbolLabels || scene.numberLabels) &&
		(shaderProgram_ == 0 || do_shader)) {
		glMatrixMode(GL_TEXTURE);
		glPushMatrix();
		glLoadIdentity();
		glMatrixMode(GL_MODELVIEW);
		DrawLabel(scene, camera);
		glMatrixMode(GL_TEXTURE);
		glPopMatrix();
		glMatrixMode(GL_MODELVIEW);
	}

	glEnable(GL_LIGHTING);

	// Rotate about the origin (the molecule's centroid).
	glMultMatrixf((const GLfloat *) &(camera.GetViewRotation()));

	// Make the molecule's centroid the origin.
	const CPoint3D & centroid = camera.GetViewCentroid();
	glTranslatef(-centroid.x, -centroid.y, -centroid.z);

	// We're in a good space to draw the axis.  We've rotated, but we haven't
	// moved around for the molecule yet.
	if (scene.showAxes) AddAxisGL(scene);

	const bool shading = GLEW_VERSION_2_0 && settings_.shaderMode && do_shader;
	if (GLEW_VERSION_2_0 && do_shader) {
		GLint mode;
		glGetIntegerv(GL_RENDER_MODE, &mode);
		if (settings_.shaderMode && mode == GL_RENDER) {
			UseShader(shaderProgram_, depthTexture_);
		}
	}
	
	//Draw the main molecular geometry
	if (!scene.atoms.empty()) {
		DrawMoleculeCoreGL(scene, camera);
	}

	if (GLEW_VERSION_2_0) {
		glUseProgram(0);
	}

	// Not in the pass that draws the shadow map: a halo casts no shadow.
	if (shaderProgram_ == 0 || do_shader) DrawAtomHalos(scene);

	const std::vector<SceneAnnotation> & annotations = scene.annotations;
	if (!annotations.empty()) {
		glMatrixMode(GL_TEXTURE);
		glPushMatrix();
		glLoadIdentity();
		glMatrixMode(GL_MODELVIEW);
		glDisable(GL_BLEND);
		glDisable(GL_LIGHTING);
		for (const SceneAnnotation & annotation : annotations) {
			SetSceneColor(annotation.color);
			DrawSceneAnnotation(annotation, annotationTexture_);
		}
		glEnable(GL_LIGHTING);
		glMatrixMode(GL_TEXTURE);
		glPopMatrix();
		glMatrixMode(GL_MODELVIEW);
	}
	
	if (shading) {
		UseShader(shaderProgram_, depthTexture_);
	}

	// Add any surfaces
	bool haveTransparentSurfaces = false;

	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, l_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);

	glEnable(GL_RESCALE_NORMAL);
	for (const SceneSurface & surface : scene.surfaces) {
		if (!SurfaceHeader(surface).visible) continue;
		if (IsTransparentSurface(surface)) {
			haveTransparentSurfaces = true;
		} else {
			DrawSceneSurfaceGL(surface, camera, NULL);
		}
	}
	glDisable(GL_RESCALE_NORMAL);

	// Text is blended, so it goes in after everything opaque that may hide it
	// and before everything transparent that should tint it.
	if (GLEW_VERSION_2_0) {
		glUseProgram(0);
	}
	renderCache_->Text().FlushWorld();
	if (shading) {
		UseShader(shaderProgram_, depthTexture_);
	}

	if (scene.showSymmetryElements) {
		if (GLEW_VERSION_2_0) {
			glUseProgram(0);
		}
		glMatrixMode(GL_TEXTURE);
		glPushMatrix();
		glLoadIdentity();
		glMatrixMode(GL_MODELVIEW);
		AddSymmetryOperators(scene);
		glMatrixMode(GL_TEXTURE);
		glPopMatrix();
		glMatrixMode(GL_MODELVIEW);
		if (shading) {
			UseShader(shaderProgram_, depthTexture_);
		}
	}

	//Transparent surfaces have to be depth sorted and drawn last.
	if (haveTransparentSurfaces) {
		glEnable(GL_BLEND);
		glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
		if (!transparentValid_) {
			BuildTransparentTriangles(scene, camera);
		} else if (std::memcmp(transparentSortRotation_, camera.GetViewRotation(),
							   sizeof(Matrix4D)) != 0) {
			// The model turned: the order back to front changed.
			SortTransparentTriangles(camera.GetViewRotation());
		}
		DrawTransparentTriangles();
		glDisable(GL_BLEND);
	}

	if (GLEW_VERSION_2_0) {
		glUseProgram(0);
	}

	if (frame.selection.visible) {
		DrawSelectionRectangle(scene, frame.selection);
	}

	glDisable(GL_LIGHTING);

	if (frame.rotationOverlay.IsVisible()) {
		glMatrixMode(GL_TEXTURE);
		glPushMatrix();
		glLoadIdentity();
		glMatrixMode(GL_MODELVIEW);
		ShowRotation(scene, camera, frame.rotationOverlay);
		glMatrixMode(GL_TEXTURE);
		glPopMatrix();
		glMatrixMode(GL_MODELVIEW);
	}
	drawing_ = false;	//reset the flag to allow drawing.
}

static void DrawSceneLength(const SceneAnnotation & annotation,
							unsigned int lengthTexture) {
	if (annotation.points.size() != 2) return;

	GLdouble modelview[16];
	GLdouble proj[16];
	GLint viewport[4];
	glGetDoublev(GL_MODELVIEW_MATRIX, modelview);
	glGetDoublev(GL_PROJECTION_MATRIX, proj);
	glGetIntegerv(GL_VIEWPORT, viewport);
	
	CPoint3D lookat_eye = CPoint3D(0.0f, 0.0f, 1.0f);
	CPoint3D up_eye = CPoint3D(0.0f, 1.0f, 0.0f);
	CPoint3D lookat_world;
	CPoint3D up_world;
	CPoint3D r;
	float m[16];
	Matrix4D mv_inv;

	// What we want to do here is make the annotation always face the
	// viewer.  The computations below compute a rotation matrix to align
	// to the camera.  This only needs to be computed once for all
	// annotations since the camera doesn't change positions.

	// Invert just the rotation portion of the modelview matrix.  This is
	// much faster than inverting an arbitrary matrix.
	mv_inv[0][0] = modelview[0];
	mv_inv[0][1] = modelview[4];
	mv_inv[0][2] = modelview[8];
	mv_inv[0][3] = 0.0f;
	mv_inv[1][0] = modelview[1];
	mv_inv[1][1] = modelview[5];
	mv_inv[1][2] = modelview[9];
	mv_inv[1][3] = 0.0f;
	mv_inv[2][0] = modelview[2];
	mv_inv[2][1] = modelview[6];
	mv_inv[2][2] = modelview[10];
	mv_inv[2][3] = 0.0f;
	mv_inv[3][0] = 0.0f;
	mv_inv[3][1] = 0.0f;
	mv_inv[3][2] = 0.0f;
	mv_inv[3][3] = 1.0f;

	// Transform the eye space vectors to world coordinates, and find 
	// a third vector to form a basis set.
	Rotate3DPt(mv_inv, lookat_eye, &lookat_world);
	Rotate3DPt(mv_inv, up_eye, &up_world);
	CrossProduct3D(&lookat_world, &up_world, &r);

	m[0] = r.x;
	m[1] = r.y;
	m[2] = r.z;
	m[3] = 0.0f;

	m[4] = up_world.x;
	m[5] = up_world.y;
	m[6] = up_world.z;
	m[7] = 0.0f;

	m[8] = lookat_world.x;
	m[9] = lookat_world.y;
	m[10] = lookat_world.z;
	m[11] = 0.0f;

	m[12] = m[13] = m[14] = 0.0f;
	m[15] = 1.0f;

	// x_world will indicate what vector in world coordinates will effect
	// a direction in the eye's x direction.  This is the direction in
	// which the length label will appear.
	CPoint3D x_eye;
	CPoint3D x_world;
	x_eye.x = 1.0f;
	x_eye.y = 0.0f;
	x_eye.z = 0.0f;
	Rotate3DPt(mv_inv, x_eye, &x_world);

	// Draw the dashed line and label.
	DashedQuadFromLine(annotation.points[0], annotation.points[1],
		annotation.bondWidth * 0.25f, m, x_world, annotation.bondOffset,
		lengthTexture, annotation.labelSize);
}

static void DrawSceneAngle(const SceneAnnotation & annotation,
						   unsigned int lengthTexture) {
	if (annotation.points.size() != 3) return;
	DrawAngleAnnotation(&annotation.points[0], &annotation.points[1],
						&annotation.points[2], annotation.lineWidth,
						annotation.labelSize, lengthTexture);
}

static void DrawSceneDihedral(const SceneAnnotation & annotation,
							  unsigned int lengthTexture) {
	if (annotation.points.size() != 4) return;

	CPoint3D atom1_pos;
	CPoint3D atom2_pos;
	CPoint3D atom3_pos;
	CPoint3D atom4_pos;
	CPoint3D vec[2];
	CPoint3D vec2;
	CPoint3D normal1;
	CPoint3D normal2;
	CPoint3D binormal1;
	CPoint3D binormal2;
	Matrix4D plane2xy;
	float angle;
	GLfloat color[4];

	glGetFloatv(GL_CURRENT_COLOR, color);
	
	atom1_pos = annotation.points[0];
	atom2_pos = annotation.points[1];
	atom3_pos = annotation.points[2];
	atom4_pos = annotation.points[3];
	
	// The first three atoms (1, 2, 3) form one plane.  The last three
	// (2, 3, 4) form the second plane.  We want to find the angle
	// between those two planes, for that is the dihedral angle.
	
	// Find the first plane's normal by finding the vectors between its
	// points and calculating the normal from them.
	vec[0] = atom1_pos - atom3_pos;
	Normalize3D(&vec[0]);
	
	vec2 = atom2_pos - atom3_pos;
	Normalize3D(&vec2);
	
	CrossProduct3D(&vec[0], &vec2, &normal1);
	
	// Find the second plane.  The two planes share a vector between
	// atoms 2 and 3, so we just reuse that from the first plane.
	vec[1] = atom4_pos - atom3_pos;
	Normalize3D(&vec[1]);
	
	CrossProduct3D(&vec[1], &vec2, &normal2);
	
	// Okay, we've drawn the planes.  Now we want to draw an angle
	// annotation between them.  The angle annotation should span 
	// from the midpoint on one half-circle's arc to the midpoint on
	// the other half circles arc.  These can be found by considering
	// the vector between atoms 2 and 3 as the tangent vector, and
	// find the the binormal as the crossproduct of tangent and normal.
	CrossProduct3D(&vec2, &normal1, &binormal1);
	CrossProduct3D(&vec2, &normal2, &binormal2);
	
	Normalize3D(&binormal1);
	Normalize3D(&binormal2);
	
	// Figure out the actual points from the vector displacements.
	CPoint3D pt1 = atom3_pos + binormal1;
	CPoint3D pt3 = atom3_pos + binormal2;
	
	Matrix4D m;
	CPoint3D pt1_eye;
	CPoint3D pt3_eye;
	int id;

	glGetFloatv(GL_MODELVIEW_MATRIX, (float *) m);
	Rotate3DPt(m, pt1, &pt1_eye);
	Rotate3DPt(m, pt3, &pt3_eye);

	id = pt3_eye.z < pt1_eye.z;

	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_BLEND);
	glDepthMask(GL_FALSE);
	for (int j = 0; j <= 1; j++, id = (id + 1) % 2) {
		// Make this plane look like the x-y plane for easier circle
		// drawing.  The vector from atom3 to atom2 should look like
		// the positive x-axis.
		SetPlaneRotation(plane2xy, vec2, vec[id]);
		
		glPushMatrix();
		glTranslatef(atom3_pos.x, atom3_pos.y, atom3_pos.z);
		glMultMatrixf((GLfloat *) plane2xy);

		glColor4f(color[0] - 0.3f, color[1] - 0.3f, color[2] - 0.3f, 0.2f);
		glBegin(GL_TRIANGLE_FAN);
		glVertex3f(0.0f, 0.0f, 0.0f);
		for (angle = 0.0f; angle <= 3.1416f; angle += 0.01f) {
			glVertex3f(cos(angle), sin(angle), 0.0f);
		}
		glVertex3f(0.0f, 0.0f, 0.0f);
		glEnd();

		glColor4f(color[0] - 0.6f, color[1] - 0.06f, color[2] - 0.06f, 0.2f);
		glLineWidth(2.0f);
		glBegin(GL_LINES);
			glVertex3f(-1.0f, 0.0f, 0.0f);
			glVertex3f(1.0f, 0.0f, 0.0f);
		glEnd();
		glLineWidth(1.0f);

		glPopMatrix();
	}
	
	glDepthMask(GL_TRUE);
	glDisable(GL_BLEND);

	glColor4f(color[0], color[1], color[2], 1.0f);
	DrawAngleAnnotation(&pt1, &atom3_pos, &pt3, annotation.lineWidth,
						annotation.labelSize, lengthTexture, &normal1);
	
}

static void DrawSceneMarker(const SceneAnnotation & annotation) {
	if (annotation.points.size() != 1) return;

	float m[16];
	float angle;
	float ca1, sa1;
	float ca2, sa2;
	float invert1[3];
	float invert2[3];
	const CPoint3D & atom_pos = annotation.points[0];
	const float radius = annotation.markerRadius;

	glPushMatrix();
	glTranslatef(atom_pos.x, atom_pos.y, atom_pos.z);

	// RGBColor * BackgroundColor = Prefs->GetBackgroundColorLoc(); 

	// invert1[0] = 1.0f - BackgroundColor->red / 65536.0f; 
	// invert1[1] = 1.0f - BackgroundColor->green / 65536.0f; 
	// invert1[2] = 1.0f - BackgroundColor->blue / 65536.0f; 
	invert1[0] = invert1[1] = invert1[2] = 0.0f;

	glGetFloatv(GL_MODELVIEW_MATRIX, m);
	glLineWidth(3.0f);

	invert2[0] = 0.0f;
	invert2[1] = 1.0f;
	invert2[2] = 0.0f;

	glBegin(GL_QUAD_STRIP);
	for (angle = 0.0f; angle <= 6.24f; angle += 0.1f) {
		ca1 = cos(angle) * (radius + 0.03f);
		sa1 = sin(angle) * (radius + 0.03f);
		ca2 = cos(angle) * (radius + 0.08f);
		sa2 = sin(angle) * (radius + 0.08f);
		glColor3fv(invert1);
		glVertex3f(ca1 * m[0] + sa1 * m[1],
					ca1 * m[4] + sa1 * m[5],
					ca1 * m[8] + sa1 * m[9]);
		glColor3fv(invert2);
		glVertex3f(ca2 * m[0] + sa2 * m[1],
					ca2 * m[4] + sa2 * m[5],
					ca2 * m[8] + sa2 * m[9]);
	}
	ca1 = cos(0.0f) * (radius + 0.03f);
	sa1 = sin(0.0f) * (radius + 0.03f);
	ca2 = cos(0.0f) * (radius + 0.08f);
	sa2 = sin(0.0f) * (radius + 0.08f);
	glColor3fv(invert1);
	glVertex3f(ca1 * m[0] + sa1 * m[1],
				ca1 * m[4] + sa1 * m[5],
				ca1 * m[8] + sa1 * m[9]);
	glColor3fv(invert2);
	glVertex3f(ca2 * m[0] + sa2 * m[1],
				ca2 * m[4] + sa2 * m[5],
				ca2 * m[8] + sa2 * m[9]);
	glEnd();

	glBegin(GL_QUAD_STRIP);
	for (angle = 0.0f; angle <= 6.24f; angle += 0.1f) {
		ca1 = cos(angle) * (radius + 0.08f);
		sa1 = sin(angle) * (radius + 0.08f);
		ca2 = cos(angle) * (radius + 0.13f);
		sa2 = sin(angle) * (radius + 0.13f);
		glColor3fv(invert2);
		glVertex3f(ca1 * m[0] + sa1 * m[1],
					ca1 * m[4] + sa1 * m[5],
					ca1 * m[8] + sa1 * m[9]);
		glColor3fv(invert1);
		glVertex3f(ca2 * m[0] + sa2 * m[1],
					ca2 * m[4] + sa2 * m[5],
					ca2 * m[8] + sa2 * m[9]);
	}
	ca1 = cos(0.0f) * (radius + 0.08f);
	sa1 = sin(0.0f) * (radius + 0.08f);
	ca2 = cos(0.0f) * (radius + 0.13f);
	sa2 = sin(0.0f) * (radius + 0.13f);
	glColor3fv(invert2);
	glVertex3f(ca1 * m[0] + sa1 * m[1],
				ca1 * m[4] + sa1 * m[5],
				ca1 * m[8] + sa1 * m[9]);
	glColor3fv(invert1);
	glVertex3f(ca2 * m[0] + sa2 * m[1],
				ca2 * m[4] + sa2 * m[5],
				ca2 * m[8] + sa2 * m[9]);
	glEnd();
	glLineWidth(1.0f);
	glPopMatrix();
}

static void DrawSceneAnnotation(const SceneAnnotation & annotation,
								unsigned int lengthTexture) {
	switch (annotation.type) {
		case SceneAnnotationType::Length:
			DrawSceneLength(annotation, lengthTexture);
			break;
		case SceneAnnotationType::Angle:
			DrawSceneAngle(annotation, lengthTexture);
			break;
		case SceneAnnotationType::Dihedral:
			DrawSceneDihedral(annotation, lengthTexture);
			break;
		case SceneAnnotationType::Marker:
			DrawSceneMarker(annotation);
			break;
		case SceneAnnotationType::Unknown:
			break;
	}
}

void GLRenderBackend::DrawStaticLabel(const Scene & scene, const char *label,
									  float x, float y,
									  int canvasWidth, int canvasHeight) {
	glColor3f(scene.foreground.r, scene.foreground.g, scene.foreground.b);
	
	GLint matrixMode;
	glGetIntegerv(GL_MATRIX_MODE, &matrixMode);

	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();
	gluOrtho2D(0, canvasWidth, 0, canvasHeight);

	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	if (x < 0) x = canvasWidth + x;
	if (y < 0) y = canvasHeight + y;

	glTranslatef(x, y + kStaticLabelBaseline, 0.0f);

	if (GLRenderCache * cache = GLRenderCache::Current()) {
		cache->Text().DrawScreen(label, mmp::text::HorizontalAnchor::Left,
								 mmp::text::VerticalAnchor::Baseline);
	}

	glFlush();
	
	glPopMatrix(); // GL_MODELVIEW

	glMatrixMode(GL_PROJECTION);
	glPopMatrix();

	glMatrixMode(matrixMode);
}

void GLRenderBackend::DrawLabel(const Scene & scene, const Camera & camera) {
	GLRenderCache * cache = GLRenderCache::Current();
	if (!cache) return;

	CPoint3D origPt, transPt;
	for (const SceneOverlay & overlay : scene.overlays) {
		if (overlay.space != SceneOverlaySpace::World) continue;

		origPt = overlay.origin;
		origPt -= camera.GetViewCentroid();
		Rotate3DPt(camera.GetViewRotation(), origPt, &transPt);

		glPushMatrix();
		glTranslatef(transPt.x, transPt.y, transPt.z + overlay.offset);
		glColor3f(1.0f - overlay.color.r,
				  1.0f - overlay.color.g,
				  1.0f - overlay.color.b);
		glScalef(overlay.scale, overlay.scale, 1.0f);
		cache->Text().QueueWorld(overlay.text,
								 mmp::text::HorizontalAnchor::Center,
								 mmp::text::VerticalAnchor::Middle,
								 kVectorLabelCapHeight);
		glPopMatrix();
	}
}

/// Orders the transparent triangles back to front for a model turned by
/// `rotation`.
void GLRenderBackend::SortTransparentTriangles(const Matrix4D & rotation) {
	CPoint3D tempV;
	for (long i = 0; i < transparentCount_; i++) {
		Rotate3DPt(rotation, transparentTriangles_[i].v1, &(tempV));
		transparentSortDepth_[i] = tempV.z;	//We only need to save the z coordinate to sort
	}
	// Back-to-front by rotated z. Stable so that equal-depth triangles keep
	// their order from the previous frame and don't flicker while rotating.
	const float * depth = transparentSortDepth_.get();
	std::stable_sort(transparentOrder_.get(), transparentOrder_.get() + transparentCount_,
		[depth](long a, long b) { return depth[a] < depth[b]; });
	CopyMatrix(rotation, transparentSortRotation_);
	if (renderCache_) renderCache_->TransparentOrderChanged();
}

void GLRenderBackend::DrawTransparentTriangles() {
	renderCache_->DrawTransparent(transparentTriangles_.get(), transparentOrder_.get(),
								  transparentCount_);
}

/// Call without a shader: halos are not lit. Only the inside of each sphere, the half behind the atom, is drawn: the depth
/// test then leaves a ring around the atom.
void GLRenderBackend::DrawAtomHalos(const Scene & scene) {
	if (scene.atomHalos.empty()) return;
	glPushAttrib(GL_ENABLE_BIT | GL_POLYGON_BIT | GL_CURRENT_BIT);
	glDisable(GL_LIGHTING);
	glEnable(GL_CULL_FACE);
	glCullFace(GL_FRONT);
	for (const SceneAtomHalo & halo : scene.atomHalos) {
		SetSceneColor(halo.color);
		glPushMatrix(); // halo
		glTranslatef(halo.position.x, halo.position.y, halo.position.z);
		glScalef(halo.radius, halo.radius, halo.radius);
		glCallList(sphereList_);
		glPopMatrix(); // halo
	}
	glPopAttrib();
}

void GLRenderBackend::DrawMoleculeCoreGL(const Scene & scene, const Camera & camera) {
	GLUquadric *core_obj;
	core_obj = gluNewQuadric();

	// gluQuadricDrawStyle(qobj, GLU_FILL); //or GLU_LINE
	/* gluQuadricOrientation(core_obj, GLU_OUTSIDE); */
	/* gluQuadricNormals(core_obj, GLU_SMOOTH); //GLU_FLAT GLU_NONE */

	float Quality = settings_.atomQuality;
	long NumAtoms = 0;	// one past the highest atom id in the scene
	for (const SceneAtom & atom : scene.atoms) NumAtoms = std::max(NumAtoms, atom.index + 1);
	std::vector<const SceneAtom *> atomsById(static_cast<size_t>(NumAtoms), nullptr);
	for (const SceneAtom & atom : scene.atoms) {
		if (atom.index >= 0) atomsById[static_cast<size_t>(atom.index)] = &atom;
	}
	// For really large systems the size of the individual atoms and bonds gets small so there doesn't
	// seem to be a need for the quality to remain high. This is an attempt to silently degrade the display quality
	// to improve performance.
	// Could disable the reduction when printing if this ends up causing a noticable issue
	int QualReduce = camera.GetViewWindowSize();
	QualReduce /= 15;	//truncate the division
	Quality -= QualReduce;
	Quality = std::max(Quality, 2.0f);	//Don't go below 2

	glEnable(GL_RESCALE_NORMAL);
	if (scene.atomStyle != SceneAtomStyle::Wireframe) {
		size_t nextBondSite = 0;	// scene.bondSites and scene.atoms both ascend by atom
		for (const SceneAtom & atom : scene.atoms) {

			if (!atom.sphereDrawn) continue;

			const float radius = atom.drawnRadius;

			/* glPushMatrix(); // atom center */
			/* glCallList(sphereList_); */
			/* glPopMatrix(); // atom center */

			glPushMatrix(); // molecule origin
			glTranslatef(atom.position.x, atom.position.y, atom.position.z);

			if (atom.ghost) {
				glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, d_specular);
				glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, d_shininess);
				SetSceneColor(scene.foreground);
				glEnable(GL_POLYGON_STIPPLE);
				glPolygonStipple(stippleMask);
				gluSphere(core_obj, radius*1.01, (GLint)(1.5*Quality), (GLint)(Quality));
				glDisable(GL_POLYGON_STIPPLE);
				glPopMatrix(); // molecule origin
				continue;
			}

			const bool draw_subdued = atom.subdued;

			if (draw_subdued) {
				glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, d_specular);
				glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, d_shininess);
			} else {
				glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
				glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, l_shininess);
			}

			if (scene.showAtomPatterns) {
				short patternindex = atom.patternIndex;
				//The 0th pattern is assumed to be solid so no need to draw
				if ((patternindex>0)&&(patternindex<kNumPatterns)) {
					glColor3f(0.0f, 0.0f, 0.0f);
					glEnable(GL_POLYGON_STIPPLE);
					glPolygonStipple(atomMaskPatterns[patternindex]);
					glPushMatrix(); // atom center
					glScalef(radius, radius, radius);
					glCallList(sphereList_);
					glPopMatrix(); // atom center
					glDisable(GL_POLYGON_STIPPLE);
				}
			}

			if (draw_subdued) {
				glColor3f(0.0f,0.0f,0.0f);
				glEnable(GL_POLYGON_STIPPLE);
				glPolygonStipple(stippleMask);
				glPushMatrix(); // atom center
				glScalef(radius * 1.01f, radius * 1.01f, radius * 1.01f);
				glCallList(sphereList_);
				glPopMatrix(); // atom center
				glDisable(GL_POLYGON_STIPPLE);
			}

			SetSceneColor(atom.color);
	  
			if (draw_subdued) {
				glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, d_specular);
				glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, d_shininess);
			} else {
				glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
				glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, l_shininess);
			}

			glPushMatrix(); // atom center
			glScalef(radius, radius, radius);
			glCallList(sphereList_);
			glPopMatrix(); // atom center

			// Bonding sites of the builder.
			while (nextBondSite < scene.bondSites.size() &&
				   scene.bondSites[nextBondSite].atomIndex < atom.index) {
				++nextBondSite;
			}
			if (nextBondSite < scene.bondSites.size() &&
				scene.bondSites[nextBondSite].atomIndex == atom.index) {
				for (; nextBondSite < scene.bondSites.size() &&
					   scene.bondSites[nextBondSite].atomIndex == atom.index; ++nextBondSite) {
					DrawBondSite(scene.bondSites[nextBondSite], core_obj);
				}
			}

			glPopMatrix(); // molecular origin
		}
	}

	// The hydrogen caps of the picked fragments, also in wireframe.
	for (const SceneFragmentCap & cap : scene.fragmentCaps) {
		glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
		glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, l_shininess);
		SetSceneColor(cap.color);
		glPushMatrix(); // cap
		glTranslatef(cap.position.x, cap.position.y, cap.position.z);
		glScalef(cap.radius, cap.radius, cap.radius);
		glCallList(sphereList_);
		glPopMatrix(); // cap
	}

	GLdouble modelview[16];
	GLdouble proj[16];
	GLint viewport[4];

	glGetDoublev(GL_MODELVIEW_MATRIX, modelview);
	glGetDoublev(GL_PROJECTION_MATRIX, proj);
	glGetIntegerv(GL_VIEWPORT, viewport);

	// bonds as cylinders
	// In wireframe mode with bonds colored by atom color we simply scink the
	// atom radius to the bond size and get a nice rounded end cap. If bonds
	// are not colored by atom color then the sphere is skipped and a simple
	// disk closes off the cylinder
	// Bond cylinders are drawn by scaling a unit cylinder non-uniformly,
	// which GL_RESCALE_NORMAL can't correct for.
	glEnable(GL_NORMALIZE);
	for (const SceneBond & bond : scene.bonds) {
		if (!bond.visible || bond.atom1 < 0 || bond.atom2 < 0 ||
			bond.atom1 >= NumAtoms || bond.atom2 >= NumAtoms) continue;
		const SceneAtom * atom1 = atomsById[static_cast<size_t>(bond.atom1)];
		const SceneAtom * atom2 = atomsById[static_cast<size_t>(bond.atom2)];
		if (!atom1 || !atom2) continue;

		if (bond.subdued) {
			glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, d_specular);
			glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, d_shininess);
		} else {
			glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
			glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, l_shininess);
		}

		DrawBond(scene, bond, *atom1, *atom2, settings_.atomQuality, core_obj,
				 modelview, proj, viewport, sphereList_);

	}
	glDisable(GL_NORMALIZE);
	glDisable(GL_RESCALE_NORMAL);

	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);
	const CPoint3D NormStart(0.0f, 0.0f, 1.0f);
	for (const SceneVector & vector : scene.vectors) {
		if (vector.atomIndex < 0 || vector.atomIndex >= NumAtoms) continue;
		const SceneAtom * atom = atomsById[static_cast<size_t>(vector.atomIndex)];
		if (!atom) continue;

		CPoint3D direction = vector.direction;
		const float length = direction.Magnitude();
		if (length <= 0.1f) continue;
		direction *= 1.0f / length;

		const CPoint3D start = vector.origin + direction * vector.startOffset;
		const float headRadius = std::min(2.0f * vector.width, length / 2.0f);
		const GLfloat shaftLength = length - headRadius;
		Matrix4D rotMat;
		SetRotationMatrix(rotMat, &NormStart, &direction);
		SetSceneColor(vector.color);

		rotMat[3][0] = start.x;
		rotMat[3][1] = start.y;
		rotMat[3][2] = start.z;
		glPushMatrix();
		glMultMatrixf((const GLfloat *) &rotMat);
		gluCylinder(core_obj, vector.width, vector.width, shaftLength,
					(GLint) Quality, (GLint) (0.5f * Quality));
		glPopMatrix();

		rotMat[3][0] = start.x + direction.x * shaftLength;
		rotMat[3][1] = start.y + direction.y * shaftLength;
		rotMat[3][2] = start.z + direction.z * shaftLength;
		glPushMatrix();
		glMultMatrixf((const GLfloat *) &rotMat);
		gluDisk(core_obj, 0.0, 2.0f * vector.width, (GLint) Quality, 2);
		gluCylinder(core_obj, 2.0f * vector.width, 0.0f, headRadius,
					(GLint) Quality, 3);
		glPopMatrix();
	}
	gluDeleteQuadric(core_obj);	//finally delete the quadric object
}

void GLRenderBackend::AddAxisGL(const Scene & scene) {
	glEnable(GL_COLOR_MATERIAL);
	SetSceneColor(scene.foreground);

	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, l_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);

	const int quality = settings_.atomQuality;
	const CPoint3D normStart(0.0f, 0.0f, 1.0f);
	for (const SceneAxis & axis : scene.axes) {
		Matrix4D rotMat;
		SetRotationMatrix(rotMat, &normStart, &axis.direction);
		rotMat[3][0] = axis.start.x;
		rotMat[3][1] = axis.start.y;
		rotMat[3][2] = axis.start.z;
		glPushMatrix();
		glMultMatrixf((const GLfloat *) &rotMat);
		DrawArrow(axis.length, axis.width, quality);
		glTranslatef(0.0f, 0.0f, axis.length);
		DrawSceneString(0.3f, 0.0f, 0.0f, 0.0f,
						axis.label);
		glPopMatrix();
	}
}

void GLRenderBackend::AddSymmetryOperators(const Scene & scene) {
	for (const SceneSymmetryPrimitive & primitive : scene.symmetryPrimitives) {
		switch (primitive.type) {
			case SceneSymmetryPrimitiveType::Plane:
				DrawTranslucentPlane(primitive.origin, primitive.p1, primitive.p2);
				break;
			case SceneSymmetryPrimitiveType::RotationAxis:
				DrawRotationAxis(primitive.origin, primitive.p1, primitive.order);
				break;
			case SceneSymmetryPrimitiveType::InversionPoint:
				DrawInversionPoint(primitive.origin);
				break;
		}
	}
}

/// Unindexed vertices of the mesh's triangles: the layout the GPU buffers and
/// the transparent triangle list use.
static void ExpandMeshTriangles(const SceneMesh & mesh, std::vector<SurfaceVertex> & out) {
	out.resize(mesh.indices.size());
	for (size_t i = 0; i < mesh.indices.size(); i++) {
		const SceneMeshVertex & vertex = mesh.vertices[mesh.indices[i]];
		SurfaceVertex & target = out[i];
		target.px = vertex.position.x;
		target.py = vertex.position.y;
		target.pz = vertex.position.z;
		target.nx = vertex.normal.x;
		target.ny = vertex.normal.y;
		target.nz = vertex.normal.z;
		target.r = vertex.color.r;
		target.g = vertex.color.g;
		target.b = vertex.color.b;
		target.a = vertex.color.a;
	}
}

/// Draws a resolved surface mesh, or copies its triangles into
/// transparentTriangles (room for indices.size() / 3) when that is given.
/// Returns the number of triangles copied.
static long DrawSceneSurfaceMesh(const SceneSurface3D & surface,
								 myGLTriangle * transparentTriangles) {
	const SceneMesh & mesh = surface.mesh;
	if (mesh.indices.empty()) return 0;
	if (mesh.blended && !transparentTriangles) return 0;

	const GLRenderCache::Builder build = [&](std::vector<SurfaceVertex> & out) {
		ExpandMeshTriangles(mesh, out);
	};
	if (transparentTriangles) {
		std::vector<SurfaceVertex> vertices;
		build(vertices);
		const long triangleCount = static_cast<long>(mesh.indices.size() / 3);
		for (long triangle = 0; triangle < triangleCount; triangle++) {
			const SurfaceVertex * vertex = &vertices[static_cast<size_t>(3 * triangle)];
			myGLTriangle & out = transparentTriangles[triangle];
			out.v1 = CPoint3D(vertex[0].px, vertex[0].py, vertex[0].pz);
			out.n1 = CPoint3D(vertex[0].nx, vertex[0].ny, vertex[0].nz);
			out.r1 = vertex[0].r; out.g1 = vertex[0].g; out.b1 = vertex[0].b; out.a1 = vertex[0].a;
			out.v2 = CPoint3D(vertex[1].px, vertex[1].py, vertex[1].pz);
			out.n2 = CPoint3D(vertex[1].nx, vertex[1].ny, vertex[1].nz);
			out.r2 = vertex[1].r; out.g2 = vertex[1].g; out.b2 = vertex[1].b; out.a2 = vertex[1].a;
			out.v3 = CPoint3D(vertex[2].px, vertex[2].py, vertex[2].pz);
			out.n3 = CPoint3D(vertex[2].nx, vertex[2].ny, vertex[2].nz);
			out.r3 = vertex[2].r; out.g3 = vertex[2].g; out.b3 = vertex[2].b; out.a3 = vertex[2].a;
		}
		return triangleCount;
	}

	// Identity and revision, not addresses: the scene is rebuilt per draw. The
	// mesh's content key stands for everything the builder resolved into it
	// (lobes, colours, alpha, normals), so no other key field is needed.
	const GLRenderCache::Key key = {
		surface.surfaceId, surface.meshRevision,
		static_cast<unsigned long long>(mesh.indices.size() / 3), mesh.contentKey};
	GLRenderCache * cache = GLRenderCache::Current();
	if (cache) {
		cache->DrawTriangles(key, build);
	} else {
		std::vector<SurfaceVertex> vertices;
		build(vertices);
		GLRenderCache::DrawVertices(vertices.empty() ? NULL : vertices.data(),
									static_cast<long>(vertices.size()));
	}
	return 0;
}

static void DrawSceneContourLines(const SceneSurface2D & surface) {
	if (surface.contourLines.empty()) return;
	// The builder's width is 0 for hairlines, otherwise the cylinder radius.
	const bool useLines = surface.contourLines.front().width <= 0.0001f;
	GLUquadricObj * quadric = NULL;
	if (!useLines) {
		quadric = gluNewQuadric();
		if (!quadric) throw std::bad_alloc();
	} else {
		glDisable(GL_LIGHTING);
		glLineWidth(1);
		glBegin(GL_LINES);
	}
	for (const SceneLineSet & set : surface.contourLines) {
		glColor3f(set.color.r, set.color.g, set.color.b);
		for (const SceneLineSegment & segment : set.segments) {
			CPoint3D end = segment.end;
			if (set.dashed) {
				// A dashed line is the first half of each segment.
				end.x = segment.start.x + (end.x - segment.start.x) / 2.0f;
				end.y = segment.start.y + (end.y - segment.start.y) / 2.0f;
				end.z = segment.start.z + (end.z - segment.start.z) / 2.0f;
			}
			if (useLines) {
				glVertex3d(segment.start.x, segment.start.y, segment.start.z);
				glVertex3d(end.x, end.y, end.z);
			} else {
				CreateCylinderFromLine(quadric, segment.start, end, set.width);
			}
		}
	}
	if (useLines) {
		glEnd();
		glEnable(GL_LIGHTING);
	} else {
		gluDeleteQuadric(quadric);
	}
}

void GLRenderBackend::DrawSceneProfileGL(const SceneSurface1D & surface, const Camera & camera) {
	const SceneProfile & profile = surface.profile;
	if (profile.segments.empty()) return;
	const auto drawSphere = [this](const CPoint3D & center, float radius) {
		glPushMatrix();
		glTranslatef(center.x, center.y, center.z);
		glScalef(radius, radius, radius);
		glCallList(sphereList_);
		glPopMatrix();
	};
	drawSphere(surface.origin, profile.endpointRadius);
	drawSphere(surface.end, profile.endpointRadius);

	// The one thing the camera decides: which way the plot stands off the
	// line so that it faces the viewer. The axis and endpoint spheres keep
	// the colour left in the GL state by what was drawn before them.
	const Matrix4D & rotation = camera.GetViewRotation();
	const CPoint3D up = ProfileUpDirection(surface.origin, surface.end,
		CPoint3D(rotation[0][2], rotation[1][2], rotation[2][2]));
	GLUquadricObj * quadric = gluNewQuadric();
	CreateCylinderFromLine(quadric, surface.origin, surface.end,
						   profile.axisRadius, 5, 5, false);
	for (const SceneProfileSegment & segment : profile.segments) {
		glColor3f(segment.color.r, segment.color.g, segment.color.b);
		CreateCylinderFromLine(quadric,
			segment.baseStart + up * segment.heightStart,
			segment.baseEnd + up * segment.heightEnd,
			profile.segmentRadius, 5, 5, true);
	}
	for (const SceneProfileMarker & marker : profile.markers) {
		glColor3f(marker.color.r, marker.color.g, marker.color.b);
		drawSphere(marker.position, profile.markerRadius);
	}
	for (const SceneProfileStub & stub : profile.stubs) {
		glColor3f(stub.color.r, stub.color.g, stub.color.b);
		CreateCylinderFromLine(quadric, stub.base, stub.base + up * stub.height,
							   profile.stubRadius, 5, 5, true);
	}
	if (quadric) gluDeleteQuadric(quadric);
}

long GLRenderBackend::DrawSceneSurfaceGL(const SceneSurface & surface,
									   const Camera & camera,
									   myGLTriangle * transpTri) {
	if (!SurfaceHeader(surface).visible) return 0;
	if (const SceneSurface1D * profile = std::get_if<SceneSurface1D>(&surface)) {
		DrawSceneProfileGL(*profile, camera);
		return 0;
	}
	if (const SceneSurface2D * contours = std::get_if<SceneSurface2D>(&surface)) {
		DrawSceneContourLines(*contours);
		if (contours->showPlottingPlane) {
			const float intervals = static_cast<float>(contours->gridPoints - 1);
			DrawTranslucentPlane(contours->origin,
				contours->origin + contours->xIncrement * intervals,
				contours->origin + contours->yIncrement * intervals);
		}
		return 0;
	}
	const SceneSurface3D & volume = std::get<SceneSurface3D>(surface);
	const SceneMesh & mesh = volume.mesh;
	if (mesh.wireframe) {
		glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
		glDisable(GL_LIGHTING);
		glLineWidth(mesh.lineWidth);
	}
	const long drawn = DrawSceneSurfaceMesh(volume, transpTri);
	if (mesh.wireframe) {
		glEnable(GL_LIGHTING);
		glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
	}
	return drawn;
}

void CreateCylinderFromLine(GLUquadricObj *qobj, const CPoint3D& lineStart, const CPoint3D& lineEnd,
							float lineWidth, int nslices, int nstacks, bool cap) {

	if (qobj == NULL) return;

	CPoint3D offset;
	CPoint3D NormalOffset(0.0f, 0.0f, 0.0f);
	CPoint3D NormStart(0.0f, 0.0f, 1.0f);
	Matrix4D rotMat;
	
	offset = lineEnd - lineStart;
	float length = offset.Magnitude();
	if (length>0.00001) {
		NormalOffset.x = offset.x/length;
		NormalOffset.y = offset.y/length;
		NormalOffset.z = offset.z/length;
	}

	SetRotationMatrix(rotMat, &NormStart, &NormalOffset);
	rotMat[3][0] = lineStart.x;
	rotMat[3][1] = lineStart.y;
	rotMat[3][2] = lineStart.z;
	
	glPushMatrix();
	glMultMatrixf((const GLfloat *) &rotMat);
	gluCylinder(qobj, lineWidth, lineWidth, length, nslices, nstacks);
	if (cap) {
		glTranslatef(0.0, 0.0, length);
		gluSphere(qobj, lineWidth, nslices, nstacks);
		/* gluDisk(qobj, 0.0, lineWidth, nslices, 2); */
	}
	glPopMatrix();
}

void DashedQuadFromLine(const CPoint3D& pt1,
						const CPoint3D& pt2, float width, float m[16],
						const CPoint3D& /*x_world*/, float offset,
						GLuint length_anno_tex_id,
						float LabelSize, bool draw_label) {

	float len;
	GLdouble scr_coords1[3];  // Screen coordinates of pt1
	GLdouble scr_coords2[3];  // Screen coordinates of pt2
	CPoint3D scr_vec;		  // Screen space vector between atoms
	GLdouble perp_obj[3];	  // Object coords on vector perp. to scr_vec
	CPoint3D offset_vec;	  // Direction to shift bond cylinders
	GLdouble modelview[16];
	GLdouble proj[16];
	GLint viewport[4];

	glGetDoublev(GL_MODELVIEW_MATRIX, modelview);
	glGetDoublev(GL_PROJECTION_MATRIX, proj);
	glGetIntegerv(GL_VIEWPORT, viewport);

	// Find screen coordinates of one point.
	gluProject(pt1.x, pt1.y, pt1.z, modelview, proj, viewport,
				&(scr_coords1[0]), &(scr_coords1[1]), &(scr_coords1[2]));

	// Find screen coordinates of other atom.
	gluProject(pt2.x, pt2.y, pt2.z, modelview, proj, viewport,
				&(scr_coords2[0]), &(scr_coords2[1]), &(scr_coords2[2]));

	// Find vector perpendicular to vector between two screen points and
	// normalize it so we can scalar multiply it later.  We flip and 
	// negate the slope of the line between the two screen coordinates to
	// get the slope of the perpendicular line.
	scr_vec.x = scr_coords2[1] - scr_coords1[1];
	scr_vec.y = scr_coords1[0] - scr_coords2[0];
	scr_vec.z = 0;
	scr_vec *= 1 / scr_vec.Magnitude();

	// Now find a point on the perpendicular vector with pt1's depth
	// and get its object coordinates.
	gluUnProject(scr_coords1[0] + scr_vec.x * 10,
					scr_coords1[1] + scr_vec.y * 10,
					scr_coords1[2],
					modelview, proj, viewport,
					&(perp_obj[0]), &(perp_obj[1]), &(perp_obj[2]));

	// Finally, we see what direction all bond cylinders must be offset
	// so that they will always stay in view.
	offset_vec.x = perp_obj[0] - pt1.x;
	offset_vec.y = perp_obj[1] - pt1.y;
	offset_vec.z = perp_obj[2] - pt1.z;
	offset_vec *= 1 / offset_vec.Magnitude();

	len = (pt2 - pt1).Magnitude();

	CPoint3D new_pt1a;
	CPoint3D new_pt1b;
	CPoint3D new_pt2a;
	CPoint3D new_pt2b;

	new_pt1a.x = pt1.x + offset_vec.x * width;
	new_pt1a.y = pt1.y + offset_vec.y * width;
	new_pt1a.z = pt1.z + offset_vec.z * width;
	new_pt1b.x = pt1.x - offset_vec.x * width;
	new_pt1b.y = pt1.y - offset_vec.y * width;
	new_pt1b.z = pt1.z - offset_vec.z * width;
	new_pt2a.x = pt2.x + offset_vec.x * width;
	new_pt2a.y = pt2.y + offset_vec.y * width;
	new_pt2a.z = pt2.z + offset_vec.z * width;
	new_pt2b.x = pt2.x - offset_vec.x * width;
	new_pt2b.y = pt2.y - offset_vec.y * width;
	new_pt2b.z = pt2.z - offset_vec.z * width;

	glEnable(GL_ALPHA_TEST);
	glAlphaFunc(GL_GREATER, 0.5f);

	glBindTexture(GL_TEXTURE_2D, length_anno_tex_id);
	glEnable(GL_TEXTURE_2D);
	glBegin(GL_QUADS);
		glTexCoord2f(0.0f, 1.0f);
		glVertex3f(new_pt1a.x, new_pt1a.y, new_pt1a.z);
		glTexCoord2f(0.0f, 0.0f);
		glVertex3f(new_pt1b.x, new_pt1b.y, new_pt1b.z);
		glTexCoord2f(len / (5.0f * width), 0.0f);
		glVertex3f(new_pt2b.x, new_pt2b.y, new_pt2b.z);
		glTexCoord2f(len / (5.0f * width), 1.0f);
		glVertex3f(new_pt2a.x, new_pt2a.y, new_pt2a.z);
	glEnd();
	glDisable(GL_TEXTURE_2D);
	glDisable(GL_ALPHA_TEST);

	if (draw_label) {
		char len_label[40];

		// We move the midpoint of the line and align the viewer to draw the 
		// text.
		glPushMatrix();
		glTranslatef((pt1.x + pt2.x) / 2.0f,
					 (pt1.y + pt2.y) / 2.0f,
					 (pt1.z + pt2.z) / 2.0f);
		glMultMatrixf(m);

		// Move out for the kind of bond that exists between the atoms.
		glTranslatef(-offset - 0.01f, 0.0f, 0.0f);

		glScalef(-5.0f * LabelSize, 5.0f * LabelSize, 0.1f);
		
		// A small shift the bitmap font needed to sit beside the line; kept so
		// that label positions stay where users have always seen them. It is
		// relative to LabelSize through the scaling above.
		glTranslatef(0.004f, 0.0f, 0.0f);

		snprintf(len_label, sizeof(len_label), "%.2f", len);
		DrawString(len_label);

		glPopMatrix();
	}

}

void DrawRotationAxis(const CPoint3D & lineStart, const CPoint3D & lineEnd, const int & order) {

	float plane_emissive[] = { 0.0, 0.3, 0.7, 0.2 };
//	float plane_diffuse[] = { 0.0, 0.3, 0.6, 0.3 };
	float plane_specular[] = { 0.0, 0.3, 0.6, 1.0 };

	glPushAttrib(GL_LIGHTING_BIT);

	int imageWidth =16;
	//Our width needs to be a power of two. So orders 1, 2 and 4 are no problem. Other orders such as 3
	//must be padded out to the next higher power of two.
	int repeat = order;
	if (order == 3) repeat = 4;
	if (order > 4) repeat = 8;
	GLubyte bw[16][16] ={	{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,0,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,128,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,255,0,0,0,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,128,0,0,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,255,0,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,255,128,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,255,128,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,255,0,0,0,0},
	{0,255,255,255,255,255,255,255,255,255,128,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,255,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,128,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,255,0,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
	{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0}};
	GLubyte * testimage = new GLubyte[imageWidth*imageWidth*repeat*4];
	int padding = ((repeat - order)*16)/order;
	int remainder = ((repeat - order)*16)-(padding*order);
	int p = 0;
	for (int i=0; i<imageWidth; i++) {
		for (int o=0; o<order; o++) {
			for (int j=0; j<imageWidth; j++) {
				testimage[p] = bw[i][j];
				testimage[p + 1] = bw[i][j];
				testimage[p + 2] = bw[i][j];
				testimage[p + 3] = bw[i][j];
				if (bw[i][j] == 0) testimage[p + 3]=178;
				p+=4;
			}
			for (int t=0; t<padding; t++) {
				testimage[p] = 0;
				testimage[p + 1] = 0;
				testimage[p + 2] = 0;
				testimage[p + 3] = 178;
				p+=4;
			}
		}
		for (int t=0; t<remainder; t++) {
			testimage[p] = 0;
			testimage[p + 1] = 0;
			testimage[p + 2] = 0;
			testimage[p + 3] = 178;
			p+=4;
		}
	}
	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
	GLuint texname;
	glGenTextures(1, &texname);
	glBindTexture(GL_TEXTURE_2D, texname);
	
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, imageWidth*repeat, imageWidth, 0, GL_RGBA,
				 GL_UNSIGNED_BYTE, testimage);
	
	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, plane_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, plane_specular);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);
	glColor4f(0, .64, .85, 0.7);
	/* glColor4fv(plane_diffuse); */

	glEnable(GL_BLEND);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_TEXTURE_2D);
	glTexEnvf(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_BLEND);
	
	GLUquadricObj * qobj = NULL;
	qobj = gluNewQuadric();

	CPoint3D	offset, NormalOffset, NormEnd, NormStart = CPoint3D(0.0f, 0.0f, 1.0f);
	Matrix4D	rotMat;
	
	offset.x =  lineEnd.x - lineStart.x;
	offset.y =  lineEnd.y - lineStart.y;
	offset.z =  lineEnd.z - lineStart.z;
	float length = offset.Magnitude();
	if (length>0.00001) {
		NormalOffset.x = offset.x/length;
		NormalOffset.y = offset.y/length;
		NormalOffset.z = offset.z/length;
	} else
		NormalOffset.x=NormalOffset.y=NormalOffset.z=0.0;
	NormEnd = lineEnd;
	Normalize3D(&NormEnd);
	SetRotationMatrix(rotMat, &NormStart, &NormalOffset);
	rotMat[3][0] = lineStart.x;
	rotMat[3][1] = lineStart.y;
	rotMat[3][2] = lineStart.z;
	
	glPushMatrix();
	glMultMatrixf((const GLfloat *) &rotMat);
	gluQuadricTexture(qobj, GL_TRUE);
	gluCylinder(qobj, 0.1, 0.1, 0.2, 12, 1);
	glTranslatef(0, 0, 0.2);
	glDisable(GL_TEXTURE_2D);
	gluQuadricTexture(qobj, GL_FALSE);
	gluCylinder(qobj, 0.1, 0.1, length-0.4, 12, 1);
	glEnable(GL_TEXTURE_2D);
	glTranslatef(0, 0, length-0.4);
	gluQuadricTexture(qobj, GL_TRUE);
	gluCylinder(qobj, 0.1, 0.1, 0.2, 12, 1);
	glPopMatrix();
	
	if (qobj) gluDeleteQuadric(qobj);	//finally delete the quadric object
	
	glDisable(GL_TEXTURE_2D);
	glDisable(GL_BLEND);
	glDeleteTextures(1, &texname);

	glPopAttrib();

	delete[] testimage;
}

//Draw a translucent plane
void DrawTranslucentPlane(const CPoint3D & origin, const CPoint3D & p1, const CPoint3D & p2) {

	float plane_emissive[] = { 0.0, 0.3, 0.7, 0.2 };
//	float plane_diffuse[] = { 0.0, 0.3, 0.6, 0.3 };
	float plane_specular[] = { 0.0, 0.3, 0.6, 1.0 };
	glPushAttrib(GL_LIGHTING_BIT);
	Matrix4D rotationMatrix;

	CPoint3D vec1 = p1 - origin;
	CPoint3D vec2 = p2 - origin;
	float s1Length = vec1.Magnitude();
	float s2Length = vec2.Magnitude();
	SetPlaneRotation(rotationMatrix, vec1, vec2);

	glPushMatrix();
	glTranslatef(origin.x, origin.y, origin.z);
	glMultMatrixf((const GLfloat *) &rotationMatrix);

	// Symmetry planes are viewed from either side, so if we should either
	// light both sides or light neither.  Neither is simpler.
	glDisable(GL_LIGHTING);

	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_BLEND);
	glDepthMask(GL_FALSE);

	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, plane_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, plane_specular);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);
	glColor4f(0, .64, .85, 0.3);
	glRectf(0, 0, s1Length, s2Length);
	glDisable(GL_BLEND);

	glColor4f(0, .64, .85, 1);
	glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
	glLineWidth(1);
	glRectf(0, 0, s1Length, s2Length);
	glEnable(GL_LIGHTING);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

	glDepthMask(GL_TRUE);
	glPopAttrib();
	
	glPopMatrix();
}

void DrawInversionPoint(const CPoint3D & origin) {
	GLUquadricObj * qobj = NULL;
	qobj = gluNewQuadric();
	glPushMatrix();
	glTranslatef(origin.x, origin.y, origin.z);
//	float sphere_emissive[] = { 0.0, 0.3, 0.7, 0.2 };
//	float sphere_diffuse[] = { 1.0, 1.0, 1.0, 1.0 };
	float sphere_specular[] = { 1.0, 1.0, 1.0, 1.0 };
	
	glPushAttrib(GL_LIGHTING_BIT);

	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 128.0);
//	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, sphere_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, sphere_specular);
	glColor4f(.7, .7, .7, 1.0);

	//Assume the inversion point is at the origin
	gluSphere(qobj, 0.2, 30, 20);	//Create and draw the sphere
	
	//Add several arrows to indicate the inversion...
	float plane_emissive[] = { 0.0, 0.3, 0.7, 0.2 };
//	float plane_diffuse[] = { 0.0, 0.3, 0.6, 0.3 };
	float plane_specular[] = { 0.0, 0.3, 0.6, 1.0 };
	glMaterialfv(GL_FRONT_AND_BACK, GL_EMISSION, plane_emissive);
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, plane_specular);
	glColor4f(0, .64, .85, 0.7);

	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_BLEND);

	gluCylinder(qobj, 0.02, 0.02, 0.6, 12, 1);
	glPushMatrix();
	glTranslatef(0.0, 0.0, 0.6);
	gluDisk(qobj, 0.0, 0.06, 12, 2);
	gluCylinder(qobj, 0.06, 0.0, 0.07, 12, 3);
	glPopMatrix();

	glPushMatrix();
	Matrix4D	rotMat;
	CPoint3D			vector = CPoint3D(1.0f, 0.0f, 0.0), NormStart = CPoint3D(0.0f, 0.0f,1.0f);
	InitRotationMatrix(rotMat);
	rotMat[2][2] = -1;
	glMultMatrixf((const GLfloat *) &rotMat);
	DrawArrow(0.7, 0.02, 12);
	glPopMatrix();
	glPushMatrix();
	SetRotationMatrix(rotMat, &NormStart, &vector);
	glMultMatrixf((const GLfloat *) &rotMat);
	DrawArrow(0.7, 0.02, 12);
	glPopMatrix();
	glPushMatrix();
	rotMat[2][0] *= -1.0;
	glMultMatrixf((const GLfloat *) &rotMat);
	DrawArrow(0.7, 0.02, 12);
	glPopMatrix();
	vector.x = 0.0;
	vector.y = 1.0;
	glPushMatrix();
	SetRotationMatrix(rotMat, &NormStart, &vector);
	glMultMatrixf((const GLfloat *) &rotMat);
	DrawArrow(0.7, 0.02, 12);
	glPopMatrix();
	glPushMatrix();
	rotMat[2][1] *= -1.0;
	glMultMatrixf((const GLfloat *) &rotMat);
	DrawArrow(0.7, 0.02, 12);
	glPopMatrix();

	glDisable(GL_BLEND);
	glPopAttrib();
	if (qobj) gluDeleteQuadric(qobj);	//finally delete the quadric object
	glPopMatrix();
}

void DrawArrow(const float & length, const float & width, const int & quality) {
		//Draw an arrow with arrow head at far end.

	GLUquadricObj * qobj = NULL;
	qobj = gluNewQuadric();
	gluDisk(qobj, 0.0, width, quality, 2);
	gluCylinder(qobj, width, width, length-3.5*width, quality, 1);
	glPushMatrix();
	glTranslatef(0.0, 0.0, length-2.5*width);
	gluDisk(qobj, 0.0, 3*width, quality, 2);
	gluCylinder(qobj, 3*width, 0.0, 3.5*width, quality, 2);
	glPopMatrix();
	if (qobj) gluDeleteQuadric(qobj);	//finally delete the quadric object
}

/**
 * This draws a dashed angle between the three specified points and
 * marks the angle's degrees with a text label.  The angle goes from
 * pt1 to pt2 to pt3.  To complicate things a bit, we draw each dash
 * so that it is aligned to the screen so the viewer can always see it.
 */
void DrawAngleAnnotation(const CPoint3D *pt1, const CPoint3D *pt2,
						 const CPoint3D *pt3, float bond_width, float label_size,
						 GLuint length_anno_tex_id, CPoint3D *ambig_axis) {

	CPoint3D vec1;
	CPoint3D vec2;
	Matrix4D plane2xy;
	float min_len;
	float len1;
	float len2;
	float angle;
	float m[16];
	float chord_len;
	float x_eye[3];
	float delta;

	// First we get vectors representing the angle.
	vec1 = *pt1 - *pt2;
	vec2 = *pt3 - *pt2;

	// We need to find the shorter of the two vectors so that we know how far
	// along each vector we can draw the annotation.  And with the lengths
	// saved, we can go ahead and normalize.
	len1 = vec1.Magnitude();
	len2 = vec2.Magnitude();
	min_len = std::min(len1, len2);

	vec1 = vec1 * (1.0f / len1);
	vec2 = vec2 * (1.0f / len2);

	// Grab the angle.
	float dot = DotProduct3D(&vec1, &vec2);
	angle = acos(dot);

	// If two vectors are not (anti-)parallel, drawing the annotation is easy.
	// We move into the space where vec1 is the x-axis and vec2 is in the
	// xy-plane.  In this space we can draw a circular segment with simple
	// geometry.
	if (fabs(dot) < 0.999999f) {
		SetPlaneRotation(plane2xy, vec1, vec2);
	}
	
	// If they are (anti-)parallel, there're many possible planes we can move
	// into.
	else {

		// acos doesn't tolerate values whose absolute values are > 1, which 
		// might happen because of precision errors.  So, we fix the angle.
		angle = dot > 0.0f ? 0.0f : kPi;

		// For dihedral annotations, we push the normal of the dihedral planes
		// into the new space's xy-plane.
		if (ambig_axis) {
			SetPlaneRotation(plane2xy, vec1, *ambig_axis);
		}
		
		// For angle annotations, we try to keep them as visible as possible.
		// We keep vec1 as the x-axis in our new space, and we try to put
		// either the screen's x- or y-axis in the new space's xy-plane.
		else {
			glGetFloatv(GL_MODELVIEW_MATRIX, m);
			CPoint3D vec3;
			vec3.x = m[0];
			vec3.y = m[4];
			vec3.z = m[8];

			if (fabs(DotProduct3D(&vec1, &vec2)) < 0.999999f) {
				SetPlaneRotation(plane2xy, vec1, vec3);
			} else {
				vec3.x = m[1];
				vec3.y = m[5];
				vec3.z = m[9];
				SetPlaneRotation(plane2xy, vec1, vec3);
			}
		}
	}

	glPushMatrix();

	// We move to the center vertex and transform into the space described
	// above.
	glTranslatef(pt2->x, pt2->y, pt2->z);
	glMultMatrixf((const GLfloat *) &plane2xy);

	// We want screen-aligned dashes.  So we want to draw quads that extend in
	// the x- and y-directions in eye space.  Since we draw in object space, we
	// must figure out what the eye's x- and y- axes are there.  To do that,
	// all we have to do is grab the first two axes from the inverse of the
	// modelview matrix.
	glGetFloatv(GL_MODELVIEW_MATRIX, m);

	x_eye[0] = m[0];
	x_eye[1] = m[4];
	x_eye[2] = m[8];

	GLdouble BondSize = bond_width;
	CPoint3D origin(0.0f, 0.0f, 0.0f);

	// How long should each dash be, and how often do we want them?
	chord_len = BondSize * 0.25f * 10.0f;
	delta = angle / (min_len * angle / chord_len);

	float ca = cos(angle);
	float sa = sin(angle);

	// First we draw the dashes along each side.
	DashedQuadFromLine(origin, CPoint3D(min_len, 0.0f, 0.0f),
					   BondSize * 0.25f, m,
					   CPoint3D(x_eye[0], x_eye[1], x_eye[2]),
					   0.0f, length_anno_tex_id, label_size, false);
	DashedQuadFromLine(CPoint3D(min_len * ca, min_len * sa, 0.0f), origin,
					   BondSize * 0.25f, m,
					   CPoint3D(x_eye[0], x_eye[1], x_eye[2]),
					   0.0f, length_anno_tex_id, label_size, false);

	// Then we draw a series of chords that approximates the angle's arc.
	float next_delta;
	for (float i = 0.0f; i < angle; i += delta) {

		// We want the chord to go from the current slice of the pie to the
		// next, but since the slice angle is constant and the anno angle may
		// not be a multiple of the slice angle, we don't want to overshoot the
		// anno angle.  Also, we subtract off an epsilon so that the texture 
		// doesn't start to repeat.
		next_delta = std::min(i + delta, angle) - 0.01f;

		DashedQuadFromLine(CPoint3D(min_len * cos(i), min_len * sin(i), 0.0f),
						   CPoint3D(min_len * cos(next_delta), min_len * sin(next_delta), 0.0f),
						   BondSize * 0.25f, m,
						   CPoint3D(x_eye[0], x_eye[1], x_eye[2]),
						   0.0f, length_anno_tex_id, label_size, false);
	}

	CPoint3D lookat_eye = CPoint3D(0.0f, 0.0f, 1.0f);
	CPoint3D up_eye = CPoint3D(0.0f, 1.0f, 0.0f);
	CPoint3D lookat_world;
	CPoint3D up_world;
	CPoint3D r;

	Matrix4D mv_inv;

	// Invert just the rotation portion of the modelview matrix.  We can't
	// use InverseMatrix because it considers the translation factors.
	// We don't want the translation factors because we want to transform
	// a vector, and Rotate3DPt transforms only points (and not vectors).
	mv_inv[0][0] = m[0];
	mv_inv[0][1] = m[4];
	mv_inv[0][2] = m[8];
	mv_inv[0][3] = 0.0f;
	mv_inv[1][0] = m[1];
	mv_inv[1][1] = m[5];
	mv_inv[1][2] = m[9];
	mv_inv[1][3] = 0.0f;
	mv_inv[2][0] = m[2];
	mv_inv[2][1] = m[6];
	mv_inv[2][2] = m[10];
	mv_inv[2][3] = 0.0f;
	mv_inv[3][0] = 0.0f;
	mv_inv[3][1] = 0.0f;
	mv_inv[3][2] = 0.0f;
	mv_inv[3][3] = 1.0f;

	// Transform the eye space vectors to world coordinates, and find 
	// a third vector to form a basis set.
	Rotate3DPt(mv_inv, lookat_eye, &lookat_world);
	Rotate3DPt(mv_inv, up_eye, &up_world);
	CrossProduct3D(&lookat_world, &up_world, &r);

	m[0] = r.x;
	m[1] = r.y;
	m[2] = r.z;
	m[3] = 0.0f;

	m[4] = up_world.x;
	m[5] = up_world.y;
	m[6] = up_world.z;
	m[7] = 0.0f;

	m[8] = lookat_world.x;
	m[9] = lookat_world.y;
	m[10] = lookat_world.z;
	m[11] = 0.0f;

	m[12] = m[13] = m[14] = 0.0f;
	m[15] = 1.0f;

	char angle_label[40];
	snprintf(angle_label, sizeof(angle_label), "%.2f", angle * 180.f / kPi);
	glTranslatef(min_len * cos(angle * 0.5f),
				 min_len * sin(angle * 0.5f), 0.0f);
	glMultMatrixf(m);
	glTranslatef(-0.1f + chord_len, 0.0f, 0.0f);
	glScalef(-5.0f * label_size, 5.0f * label_size, 0.1f);

	DrawString(angle_label);

	glPopMatrix();

}

void DrawSceneString(const float scale_factor, const float shift_x,
		             const float shift_y, const float shift_z,
					 const std::string& label) {

	// This function draws a string (label) at the origin of the current
	// coordinate system, offset by shift_[xyz] and aligned with the screen.
	// Right before the string is drawn, the coordinate system is uniformly
	// scaled by scale_factor (text is drawn in units of the glf glyphs it replaced).
	//
	// It's assumed that the color and coordinate system are in the correct
	// state when this function is called.  It's also assumed that lighting is
	// turned on.  The assumed state is restored before the function returns.

	float m[16];                              // OpenGL matrix
	Matrix4D mv_inv;                          // Inverse of modelview matrix
	CPoint3D lookat_eye = CPoint3D(0.0f, 0.0f, 1.0f); // Lookat vector in eye-space
	CPoint3D lookat_world;                    //   transformed to world-space
	CPoint3D up_eye = CPoint3D(0.0f, 1.0f, 0.0f);     // Up vector in eye-space
	CPoint3D up_world;                        //   transformed to world-space
	CPoint3D r;                               // Right vector in world-space

	// Invert just the rotation portion of the modelview matrix.  This is
	// much faster than inverting an arbitrary matrix.
	glGetFloatv(GL_MODELVIEW_MATRIX, m);
	mv_inv[0][0] = m[0];
	mv_inv[0][1] = m[4];
	mv_inv[0][2] = m[8];
	mv_inv[0][3] = 0.0f;
	mv_inv[1][0] = m[1];
	mv_inv[1][1] = m[5];
	mv_inv[1][2] = m[9];
	mv_inv[1][3] = 0.0f;
	mv_inv[2][0] = m[2];
	mv_inv[2][1] = m[6];
	mv_inv[2][2] = m[10];
	mv_inv[2][3] = 0.0f;
	mv_inv[3][0] = 0.0f;
	mv_inv[3][1] = 0.0f;
	mv_inv[3][2] = 0.0f;
	mv_inv[3][3] = 1.0f;

	// Transform the eye space vectors to world coordinates, and find 
	// a third vector to form a basis set.
	Rotate3DPt(mv_inv, lookat_eye, &lookat_world);
	Rotate3DPt(mv_inv, up_eye, &up_world);
	CrossProduct3D(&lookat_world, &up_world, &r);

	// Enter the basis into a new modelview matrix.
	m[0] = r.x;
	m[1] = r.y;
	m[2] = r.z;
	m[3] = 0.0f;

	m[4] = up_world.x;
	m[5] = up_world.y;
	m[6] = up_world.z;
	m[7] = 0.0f;

	m[8] = lookat_world.x;
	m[9] = lookat_world.y;
	m[10] = lookat_world.z;
	m[11] = 0.0f;

	m[12] = m[13] = m[14] = 0.0f;
	m[15] = 1.0f;

	glDisable(GL_LIGHTING);

	// Undo the rotation by multiplying by the inverse.  Then shift, scale, and
	// draw the string.
	glPushMatrix();
	glMultMatrixf(m);
	glTranslatef(shift_x, shift_y, shift_z);
	glScalef(-scale_factor, scale_factor, scale_factor);
	if (GLRenderCache * cache = GLRenderCache::Current()) {
		// glf's uncentred strings started with the first glyph's left edge at
		// x = -1 and ran towards +x; keep the label on the same side of the
		// axis tip.
		glTranslatef(-1.0f, 0.0f, 0.0f);
		cache->Text().QueueWorld(label,
								 mmp::text::HorizontalAnchor::Left,
								 mmp::text::VerticalAnchor::Middle,
								 kVectorLabelCapHeight);
	}
	glPopMatrix();

	glEnable(GL_LIGHTING);

}

void DrawString(const char *str) {
	GLRenderCache * cache = GLRenderCache::Current();
	if (!cache) return;
	glPushMatrix();
	glTranslatef(0.0f, kBitmapLabelBaseline, 0.0f);
	cache->Text().QueueWorld(str, mmp::text::HorizontalAnchor::Left,
							 mmp::text::VerticalAnchor::Baseline,
							 kBitmapLabelCapHeight);
	glPopMatrix();
}

/* ------------------------------------------------------------------------- */

void DrawBond(const Scene & scene, const SceneBond & bond,
			  const SceneAtom & atom1, const SceneAtom & atom2,
			  long Quality, GLUquadric *quadric, GLdouble *modelview,
			  GLdouble *proj, GLint *viewport, GLuint sphere_list) {

	CPoint3D v1, v2, offset, NormalOffset, NormEnd;
	CPoint3D NormStart(0, 0, 1);
	Matrix4D rotMat;
	GLdouble BondSize = bond.radius * 0.5;
	
	BondOrder logical_order = bond.order;

	if (logical_order == BondOrder::kAromaticBond) logical_order = BondOrder::kDoubleBond;
	if (!scene.colorBondHalves)
		logical_order =
			BondOrder::kSingleBond; //only generate multiple pipes when colored by atom color

	GLdouble tmpBondSize = BondSize / std::max(static_cast<int>(logical_order), 1);
	if (EnumValue(logical_order) > 1) tmpBondSize *= 1.5;
	GLdouble baseBondOffset = -1.75 * tmpBondSize * (std::max(static_cast<int>(logical_order), 1) - 1);

	if (!bond.visible) return;
	
	// If this is a bond that's going to need multiple pipes, we want each pipe
	// to be shifted in screen space so that all pipes are visible all the
	// time.
	CPoint3D offset_vec;     // Direction to shift bond cylinders
	if (EnumValue(logical_order) > 1) {
		GLdouble scr_coords1[3]; // Screen coordinates of atom1
		GLdouble scr_coords2[3]; // Screen coordinates of atom2
		CPoint3D scr_vec;        // Screen space vector between atoms
		GLdouble perp_obj[3];    // Object coords on vector perp. to scr_vec

		// Find screen coordinates of one atom.
		gluProject(atom1.position.x, atom1.position.y, atom1.position.z,
				   modelview, proj, viewport,
				   &(scr_coords1[0]), &(scr_coords1[1]), &(scr_coords1[2]));

		// Find screen coordinates of other atom.
		gluProject(atom2.position.x, atom2.position.y, atom2.position.z,
				   modelview, proj, viewport,
				   &(scr_coords2[0]), &(scr_coords2[1]), &(scr_coords2[2]));

		// Find vector perpendicular to vector between two screen points and
		// normalize it so we can scalar multiply it later.  We flip and 
		// negate the slope of the line between the two screen coordinates to
		// get the slop of the perpendicular line.
		scr_vec.x = scr_coords2[1] - scr_coords1[1];
		scr_vec.y = scr_coords1[0] - scr_coords2[0];
		scr_vec.z = 0;
		scr_vec *= 1.0f / scr_vec.Magnitude();

		// Now find a point on the perpendicular vector with atom1's depth
		// and get its object coordinates.
		gluUnProject(scr_coords1[0] + scr_vec.x * 10.0f,
					 scr_coords1[1] + scr_vec.y * 10.0f,
					 scr_coords1[2],
					 modelview, proj, viewport,
					 &(perp_obj[0]), &(perp_obj[1]), &(perp_obj[2]));

		// Finally, we see what direction all bond cylinders must be offset
		// so that they will always stay in view.
		offset_vec = CPoint3D(perp_obj[0], perp_obj[1], perp_obj[2]) -
					 atom1.position;
		offset_vec *= 1.0f / offset_vec.Magnitude();
	}

	// If there's only one pipe, we need no offset.
	else {
		offset_vec = CPoint3D(0.0f, 0.0f, 0.0f);
	}

	// For each "sub-bond" between these two atoms...
	for (int ipipe = 0; ipipe < std::max(static_cast<int>(logical_order), 1); ++ipipe) {

		v1 = atom1.position + offset_vec * baseBondOffset +
			 offset_vec * tmpBondSize * ipipe * 3.5;
		v2 = atom2.position + offset_vec * baseBondOffset +
			 offset_vec * tmpBondSize * ipipe * 3.5;

		offset = v2 - v1;
		float length = offset.Magnitude();
		if (length > 0.00001) {
			NormalOffset = offset * (1.0f / length);
		} else {
			NormalOffset = CPoint3D(0, 0, 0);
		}

		SetRotationMatrix(rotMat, &NormStart, &NormalOffset);

		rotMat[3][0] = v1.x;
		rotMat[3][1] = v1.y;
		rotMat[3][2] = v1.z;

		glPushMatrix(); // bond pipe
		glMultMatrixf((const GLfloat *) &rotMat);

		// A cut bond is drawn as its two stubs, each closed at the gap.
		const float gapStart = length * bond.gapStart;
		const float gapEnd = length * bond.gapEnd;

		// Both hydrogen bonds and one part of the aromatic bond and drawn
		// as a line of spheres.
		if (bond.order == BondOrder::kHydrogenBond ||
			(bond.order == BondOrder::kAromaticBond && ipipe == 1)) {
			DrawPipeSpheres(bond.sphereColor, bond.cut ? gapStart : length, BondSize, bond.subdued,
							sphere_list);
			if (bond.cut) {
				glPushMatrix(); // second stub
				glTranslatef(0.0f, 0.0f, gapEnd);
				DrawPipeSpheres(bond.sphereColor, length - gapEnd, BondSize, bond.subdued,
								sphere_list);
				glPopMatrix(); // second stub
			}
			glPopMatrix(); // bond pipe
			continue;
		}

		// Now, if a bond is selected but not this one, we need to draw an
		// encapsulating cylinder to mask it out.
		if (bond.subdued) {

			glEnable(GL_POLYGON_STIPPLE);
			glPolygonStipple(stippleMask);
			
			glColor3f(0.0f, 0.0f, 0.0f);
			const unsigned int ends = scene.atomStyle == SceneAtomStyle::Wireframe ? 3 : 0;
			if (bond.cut) {
				DrawPipeCylinder(gapStart, quadric, ends | 2, sphere_list, tmpBondSize * 1.01f,
								 Quality);
				glPushMatrix(); // second stub
				glTranslatef(0.0f, 0.0f, gapEnd);
				DrawPipeCylinder(length - gapEnd, quadric, ends | 1, sphere_list,
								 tmpBondSize * 1.01f, Quality);
				glPopMatrix(); // second stub
			} else {
				DrawPipeCylinder(length, quadric, ends, sphere_list, tmpBondSize * 1.01f, Quality);
			}

			glDisable(GL_POLYGON_STIPPLE);

		}

		// We may need to draw two cylinders if the user wants the bonds
		// colored according to their element.
		if (bond.cut) {
			SetSceneColor(bond.color1);
			DrawPipeCylinder(gapStart, quadric, (bond.capAtom1 ? 1 : 0) | 2, sphere_list,
							 tmpBondSize, Quality);
			glPushMatrix(); // second stub
			glTranslatef(0.0f, 0.0f, gapEnd);
			SetSceneColor(bond.color2);
			DrawPipeCylinder(length - gapEnd, quadric, (bond.capAtom2 ? 2 : 0) | 1, sphere_list,
							 tmpBondSize, Quality);
			glPopMatrix(); // second stub
		} else if (scene.colorBondHalves || bond.twoColors) {
			// Center the color change at the middle of the visible part of the
			// bond.
			const float centerPercent = bond.splitFraction;

			// Draw first half.
			SetSceneColor(bond.color1);
			DrawPipeCylinder(length * centerPercent, quadric,
							 bond.capAtom1 ? 1 : 0,
							 sphere_list,
							 tmpBondSize, Quality);

			// Draw second half starting at the weighted halfway point.
			glPushMatrix(); // halfway point
			glTranslatef(0.0f, 0.0f, length * centerPercent);
			SetSceneColor(bond.color2);
			DrawPipeCylinder(length * (1.0f - centerPercent), quadric,
							 bond.capAtom2 ? 2 : 0,
							 sphere_list, tmpBondSize, Quality);
			glPopMatrix(); // halfway point

		}

		// We only need to draw one cylinder the whole length of a bond since
		// the user's not interested in coloring each half differently.
		else {
			SetSceneColor(bond.color1);
			DrawPipeCylinder(length, quadric,
							 (bond.capAtom1 || bond.capAtom2) ? 3 : 0,
							 sphere_list, tmpBondSize, Quality);
		}

		glPopMatrix(); // bond pipe
	}

}

/* ------------------------------------------------------------------------- */
/**
 * This function draws a series of spheres from the origin along the negative
 * z-axis for length units.  The spheres are optionally drawn with a hatching
 * mask.
 * @param color Sphere color.
 * @param length Distance along z-axis along which to draw spheres.
 * @param scale_factor Size of spheres relative to current transform.
 * @param is_masked Flag indicating whether to draw stippled overlay to mask
 *                  spheres.
 * @param sphere_list Preassembled display list that draws a sphere.
 */

void DrawPipeSpheres(const SceneColor & color, float length, float scale_factor,
					 bool is_masked, GLuint sphere_list) {

	glPushMatrix(); // offset from origin

	// Plot as a series of spheres, starting slightly offset from the origin.
	float pos = 0.75f * scale_factor;
	glTranslatef(0.0, 0.0, pos);
	while (pos < length) {
		glPushMatrix(); // scaled sphere location
		glScalef(scale_factor, scale_factor, scale_factor);

		SetSceneColor(color);
		glCallList(sphere_list);

		if (is_masked) {
			glEnable(GL_POLYGON_STIPPLE);
			glPolygonStipple(stippleMask);
			glPushMatrix(); // stipple-scaled sphere location
			glScalef(1.01f, 1.01f, 1.01f);
			glColor3f(0.0f, 0.0f, 0.0f);
			glCallList(sphere_list);
			glPopMatrix(); // stipple-scaled sphere location
			glDisable(GL_POLYGON_STIPPLE);
		}

		glPopMatrix(); // scaled sphere location

		glTranslatef(0.0f, 0.0f, 2.5f * scale_factor);
		pos += 2.5f * scale_factor;
	}

	glPopMatrix(); // offset from origin

}

/* ------------------------------------------------------------------------- */
/**
 * Draws a cylinder from the current transformation's origin along negative z
 * axis for length units.  Assumes modeling transformation is in place, and
 * OpenGL commands are ready to be issued.  Useful for drawing bond pipes that
 * are optionally capped.
 * @param length Extent of the cylinder along the z-axis.
 * @param quadric Preallocated GLU quadric object.
 * @param ncaps Number of end caps to draw.  Should be 1 to draw endcap only at
 *              origin, 2 only at the opposite end, and 3 to draw both.
 * @param sphere_list Preassembled display list id for drawing endcaps, which
 * 					  should be valid if ncaps != 0.
 * @param radius Radius of cylinder.
 * @param quality Measure of "facetedness" of cylinder's geometric
 * 				  representation.
 */

void DrawPipeCylinder(float length, GLUquadric *quadric, unsigned int ncaps,
					  GLuint sphere_list, float radius, long quality) {

	// In the main window, reuse a prebuilt unit cylinder (same tessellation
	// as gluCylinder) instead of re-tessellating on every frame. The caller
	// has GL_NORMALIZE on to handle the non-uniform scale.
	GLRenderCache * cache = GLRenderCache::Current();
	GLuint cylinder = cache ? cache->UnitCylinderList((GLint) quality,
										(GLint) (0.5f * quality)) : 0;
	if (cylinder) {
		glPushMatrix(); // scaled cylinder
		glScalef(radius, radius, length);
		glCallList(cylinder);
		glPopMatrix(); // scaled cylinder
	} else {
		gluCylinder(quadric, radius, radius, length, (GLint) quality,
					(GLint) (0.5f * quality));
	}

	// Draw sphere at end0 if requested.
	if (ncaps & 1) {
		glPushMatrix(); // end0
		glScalef(radius, radius, radius);
		glCallList(sphere_list);
		glPopMatrix(); // end0
	}

	// Draw sphere at end1 if requested.
	if (ncaps & 2) {
		glPushMatrix(); // end1
		glTranslatef(0.0f, 0.0f, length);
		glScalef(radius, radius, radius);
		glCallList(sphere_list);
		glPopMatrix(); // end1
	}

}

/* ------------------------------------------------------------------------- */

GLuint GetShaderProgramFromFiles(const std::string& vert_filename,
                                 const std::string& frag_filename) {

	std::string vert_src;
	std::string frag_src;

	if (!vert_filename.empty()) {
		if (!FileToString(vert_filename, vert_src)) {
			return 0;
		}
	}

	if (!frag_filename.empty()) {
		if (!FileToString(frag_filename, frag_src)) {
			return 0;
		}
	}

	return GetShaderProgram(vert_src, frag_src);

}

/* ------------------------------------------------------------------------- */

GLuint GetShaderProgram(const std::string& vert_src,
						const std::string& frag_src) {

	GLuint shader_prog = 0;

	GLint succeeded;
	char *log;
	GLint log_length=0;
	GLint chars_written;

	shader_prog = glCreateProgram();

	if (vert_src.length()) {
		GLuint vert_shader;
		const char *v2 = &vert_src.c_str()[0];

		// Vertex shader.
		vert_shader = glCreateShader(GL_VERTEX_SHADER);
		glShaderSource(vert_shader, 1, &v2, NULL);
		glCompileShader(vert_shader);
		glGetShaderiv(vert_shader, GL_COMPILE_STATUS, &succeeded);

		glGetShaderiv(vert_shader, GL_INFO_LOG_LENGTH, &log_length);
		if (log_length > 1) {
			log = new char[log_length];
			glGetShaderInfoLog(vert_shader, log_length, &chars_written, log);
			MMP_LOG_AT(succeeded == GL_TRUE ? mmp::LogLevel::Debug : mmp::LogLevel::Error,
					   "Vertex shader info log: %s", log);
			delete[] log;
		}

		if (succeeded != GL_TRUE) {
			MMP_LOG_ERROR("Vertex shader failed to compile");
			MMP_LOG_DEBUG("Vertex shader source:\n%s", vert_src.c_str());
			wxLogMessage(wxT("Something went wrong with the shader."));
		}

		glAttachShader(shader_prog, vert_shader);
	}

	// Fragment shader.
	if (frag_src.length()) {
		GLuint frag_shader;
		const char *f2 = &frag_src.c_str()[0];
		frag_shader = glCreateShader(GL_FRAGMENT_SHADER);
		glShaderSource(frag_shader, 1, &f2, NULL);

		glCompileShader(frag_shader);
		glGetShaderiv(frag_shader, GL_COMPILE_STATUS, &succeeded);

		glGetShaderiv(frag_shader, GL_INFO_LOG_LENGTH, &log_length);
		if (log_length > 1) {
			log = new char[log_length];
			glGetShaderInfoLog(frag_shader, log_length, &chars_written, log);
			MMP_LOG_AT(succeeded == GL_TRUE ? mmp::LogLevel::Debug : mmp::LogLevel::Error,
					   "Fragment shader info log: %s", log);
			delete[] log;
		}

		if (succeeded != GL_TRUE) {
			MMP_LOG_ERROR("Fragment shader failed to compile");
			MMP_LOG_DEBUG("Fragment shader source:\n%s", frag_src.c_str());
			wxLogMessage(wxT("Something went wrong with the shader."));
		}

		glAttachShader(shader_prog, frag_shader);
	}

	glLinkProgram(shader_prog);
	glGetProgramiv(shader_prog, GL_LINK_STATUS, &succeeded);
	if (succeeded != GL_TRUE) {
//		char *log;
//		GLint log_length;
//		GLint chars_written;
		glGetProgramiv(shader_prog, GL_INFO_LOG_LENGTH, &log_length);
		if (log_length) {
			log = new char[log_length];
			glGetProgramInfoLog(shader_prog, log_length, &chars_written, log);
			MMP_LOG_ERROR("Shader program failed to link: %s", log);
			delete[] log;
			exit(1);
		} else {
			MMP_LOG_ERROR("Shader program failed to link");
			wxLogMessage(wxT("Something went wrong with the shader program."));
		}
	}

	return shader_prog;

}


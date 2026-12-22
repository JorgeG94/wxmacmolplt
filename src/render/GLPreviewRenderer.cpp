#include "GLPreviewRenderer.h"

#include "GLBondDrawing.h"
#include "Globals.h"
#include "Log.h"
#include "Math3D.h"
#include "MyTypes.h"
#include "Scene.h"
#include "Prefs.h"
#include "mmp_gl.h"

#ifdef __WXMSW__
#define GL_RESCALE_NORMAL 0x803A
#endif

/// Draws one bond of the previewed structure, as a scene of its own: the
/// structure is not part of the displayed model.
static void DrawPreviewBond(const Bond & bond, const mpAtom & atom1,
							const mpAtom & atom2, const WinPrefs & prefs,
							GLUquadric * quadric, GLdouble * modelview,
							GLdouble * proj, GLint * viewport, GLuint sphere_list) {
	const Scene scene = SceneBuilder::BuildBond(bond, atom1, atom2, prefs);
	if (scene.bonds.empty()) return;
	DrawBond(scene, scene.bonds[0], scene.atoms[0], scene.atoms[1],
			 (long) prefs.GetQD3DAtomQuality(), quadric,
			 modelview, proj, viewport, sphere_list);
}

GLPreviewRenderer::GLPreviewRenderer() {}

GLPreviewRenderer::~GLPreviewRenderer() {
	if (quadric_) {
		gluDeleteQuadric(quadric_);
		quadric_ = nullptr;
	}
}

void GLPreviewRenderer::InitializeContext() {

	initialized_ = true;
	
	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();
	
	glShadeModel(GL_SMOOTH);
	glClearDepth(1.0);
	glEnable(GL_DEPTH_TEST);
	glDepthFunc(GL_LEQUAL);
	glHint(GL_PERSPECTIVE_CORRECTION_HINT, GL_NICEST);
	glCullFace(GL_BACK);
	glFrontFace(GL_CCW);
	glEnable(GL_CULL_FACE);
	
	GLfloat light_position[4];
	GLfloat ambient_color[] = {0.2f, 0.2f, 0.2f, 1.0f};
	GLfloat diffuse_color[] = {0.7f, 0.7f, 0.7f, 1.0f};
	GLfloat specular_color[] = {1.0, 1.0, 1.0, 1.0};
	
	light_position[0] = 0.0;
	light_position[1] = 1.0f;
	light_position[2] = 1.0f;
	light_position[3] = 1.0;
	
	glLightfv(GL_LIGHT0, GL_DIFFUSE, diffuse_color);
	glLightfv(GL_LIGHT0, GL_AMBIENT, ambient_color);
	glLightfv(GL_LIGHT0, GL_SPECULAR, specular_color);
	glLightfv(GL_LIGHT0, GL_POSITION, light_position);
	
	glEnable(GL_LIGHT0);
	glEnable(GL_LIGHTING);

	quadric_ = gluNewQuadric();

}

void GLPreviewRenderer::Draw(const PreviewFrame & frame) {

	if (!initialized_) {
		InitializeContext();
	}

	const WinPrefs & prefs = *frame.prefs;
	const GLuint sphere_list = glGenLists(1);
	glNewList(sphere_list, GL_COMPILE);
	gluQuadricTexture(quadric_, GL_TRUE);
	gluSphere(quadric_, 1.0f, (int) (1.5f * prefs.GetQD3DAtomQuality()),
			  (int) (prefs.GetQD3DAtomQuality()));
	glEndList();

	glClearColor(frame.background.r, frame.background.g, frame.background.b, 1.0f);

	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
	
	glViewport(0, 0, frame.width, frame.height);
		
	glMatrixMode(GL_PROJECTION);
	glLoadIdentity();
	gluPerspective(frame.fieldOfView, ((float) frame.width) / frame.height, 0.1f, 1000.0f);

	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();

	gluLookAt(0.0f, 0.0f, 10.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f);

	glMultMatrixf((const float *) frame.rotation);
	glTranslatef(-frame.centroid.x, -frame.centroid.y, -frame.centroid.z);
	glColor3f(0.0f, 1.0f, 0.0f);

	// If a structure has been set, draw it.
	if (frame.atoms) {

		// Get the global material properties set.  Each atom has its
		// own ambient and diffuse color that we'll set later with glColor.
        glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
        glEnable(GL_COLOR_MATERIAL);
		GLfloat l_specular[] = {0.8f, 0.8f, 0.8f, 1.0f};
		GLfloat l_shininess[] = {80.0};
		glMaterialfv (GL_FRONT_AND_BACK, GL_SPECULAR, l_specular);
		glMaterialfv (GL_FRONT_AND_BACK, GL_SHININESS, l_shininess);

		DrawAtoms(frame, sphere_list);

		// Should this structure be dropped in at a bonding site, we'll need
		// a bonding site on the structure itself to connect to.  To do this,
		// an atom may have been chosen as the prune atom.  We drop a big, red,
		// screen-aligned X over the prune atom.
		if (frame.pruneAtom >= 0) {
			const mpAtom *atom = &frame.atoms[frame.pruneAtom];
			float radius;

			glPushMatrix(); // structure centroid

			glTranslatef(atom->Position.x, atom->Position.y, atom->Position.z);
			radius = prefs.GetAtomScale() * prefs.GetAtomSize(atom->Type - 1);

			// To make the X always face the viewer, we need to figure out what
			// the x-, y-, and z-axes in eye space are in object space (where we
			// are drawing).
			float m[16];
			glGetFloatv(GL_MODELVIEW_MATRIX, m);
			CPoint3D x(m[0], m[4], m[8]);
			CPoint3D y(m[1], m[5], m[9]);
			CPoint3D z(m[2], m[6], m[10]);
			x *= radius * 1.1f;
			y *= radius * 1.1f;
			z *= radius * -1.1f;

			// Display a big red X.  We draw the lines along the eye-space
			// axes, using their object-space coordinates.  The x- and y-axes
			// combine to form the corners of square; we draw along the
			// square's diagonals.  We also move closer to the viewer along the
			// z-axis.
			glDisable(GL_LIGHTING);
			glLineWidth(3.0f);
			glColor3f(1.0f, 0.0f, 0.0f);
			glBegin(GL_LINES);
			glVertex3f(-x.x - y.x - z.x, -x.y - y.y - z.y, -x.z - y.z - z.z);
			glVertex3f( x.x + y.x - z.x,  x.y + y.y - z.y,  x.z + y.z - z.z);
			glVertex3f(-x.x + y.x - z.x, -x.y + y.y - z.y, -x.z + y.z - z.z);
			glVertex3f( x.x - y.x - z.x,  x.y - y.y - z.y,  x.z - y.z - z.z);
			glEnd();
			glLineWidth(1.0f);
			glEnable(GL_LIGHTING);

			glPopMatrix(); // structure centroid
		}

		// We need these for calculating the offsets for double- and triple-
		// bonds.  But we only want to retrieve them once, so we do so outside
		// the loop.
		GLdouble modelview[16];
		GLdouble proj[16];
		GLint viewport[4];
		glGetDoublev(GL_MODELVIEW_MATRIX, modelview);
		glGetDoublev(GL_PROJECTION_MATRIX, proj);
		glGetIntegerv(GL_VIEWPORT, viewport);

		// Draw all the bonds.
		for (long i = 0; i < frame.bondCount; i++) {
			DrawPreviewBond(frame.bonds[i],
					 frame.atoms[frame.bonds[i].Atom1],
					 frame.atoms[frame.bonds[i].Atom2],
					 prefs, quadric_, modelview,
					 proj, viewport, sphere_list);
		}
		glDisable(GL_RESCALE_NORMAL);

	}

	glDeleteLists(sphere_list, 1);

	GLenum err = glGetError();
	if (err != GL_NO_ERROR) {
		const GLubyte * text = gluErrorString(err);
		MMP_LOG_ERROR("OpenGL error 0x%x after drawing the builder preview: %s",
					  static_cast<unsigned int>(err),
					  text ? reinterpret_cast<const char *>(text) : "(unknown)");
	}

}

void GLPreviewRenderer::DrawAtoms(const PreviewFrame & frame, unsigned int sphereList) {

	const WinPrefs & prefs = *frame.prefs;

	// Draw all the atoms.
	glEnable(GL_RESCALE_NORMAL);
	for (long i = 0; i < frame.atomCount; i++) {
		const mpAtom *atom = &frame.atoms[i];
		glPushMatrix();
		glTranslatef(atom->Position.x, atom->Position.y, atom->Position.z);
		const float radius = prefs.GetAtomScale() * prefs.GetAtomSize(atom->Type - 1);
		const RGBColor & color = *prefs.GetAtomColorLoc(atom->Type - 1);
		glColor4f(color.red / 65536.0, color.green / 65536.0, color.blue / 65536.0, 1.0f);

		glPushMatrix();
		glScalef(radius, radius, radius);
		glCallList(sphereList);
		glPopMatrix();
		glPopMatrix();
	}

}

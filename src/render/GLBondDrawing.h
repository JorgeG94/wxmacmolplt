/*
 * Bond drawing shared by the OpenGL renderers: the main backend draws the
 * bonds of a scene, and the builder's preview draws one bond at a time.
 */

#ifndef GLBONDDRAWING_H
#define GLBONDDRAWING_H

#include "mmp_gl.h"
#include "Scene.h"

class Bond;
class mpAtom;
class WinPrefs;

/// Draws one bond of the scene with the legacy fixed function pipeline. The
/// current model view puts the bond's atoms where the scene has them, and
/// `modelview`, `proj` and `viewport` are that state's matrices and viewport
/// (they decide which way double bonds are offset). `quality` is the sphere
/// and cylinder tessellation; `sphere_list` a display list of a unit sphere.
void DrawBond(const Scene & scene, const SceneBond & bond,
			  const SceneAtom & atom1, const SceneAtom & atom2,
			  long quality, GLUquadric *quadric, GLdouble *modelview,
			  GLdouble *proj, GLint *viewport, GLuint sphere_list);

/// Draws one bond that is not part of the displayed model (the builder
/// preview). The two flags are the display state the scene builder takes.
void DrawBond(const Bond & bond, const mpAtom & atom1, const mpAtom & atom2,
			  const WinPrefs & prefs, GLUquadric * quadric, GLdouble * modelview,
			  GLdouble * proj, GLint * viewport, GLuint sphere_list,
			  bool highlighting_on = false, bool cap_dependent = false);

#endif

#ifndef MACMOLPLT_SCENEPICKER_H
#define MACMOLPLT_SCENEPICKER_H

#include "Camera.h"
#include "Geometries.h"
#include "Scene.h"
#include "ScenePick.h"

/// Which ends of a cylinder carry a sphere of the cylinder's radius (the
/// bond pipes of the renderer: DrawPipeCylinder's end caps). Combine with |.
enum CylinderCaps : unsigned int {
	kCapsNone = 0,
	kCapAtStart = 1,
	kCapAtEnd = 2,
	kCapsBoth = 3
};

/// Picks what is under a window position with the CPU, from the scene's
/// records alone: no OpenGL, no drawing. The shapes are those the renderer
/// draws (an atom is a sphere of SceneAtom::drawnRadius, a bond a pipe of the
/// radius DrawBond gives it, and so on), tested as exact solids rather than
/// as their tessellation, so a hit on a silhouette may differ from
/// GL_SELECT's by a pixel.
///
/// What can be picked, in the order ties are decided (see Pick):
///   1. atoms: pickable ones (SceneAtom::IsPickable); none in wireframe;
///   2. bonds: pickable ones, every pipe of a multiple bond, the sphere chain
///      of hydrogen and aromatic bonds and the end caps of wireframe bonds;
///   3. annotations: the dashed lines, arcs, rings and half discs they draw;
///   4. the end handles of visible 1D surfaces.
/// Labels, vectors, axes, symmetry elements and the meshes of surfaces are
/// not picked; neither are bond sites (the scene does not carry them yet:
/// they belong after the atoms in TestBondSites's place in Pick).
class ScenePicker {
public:
	struct Result {
		ScenePickId id;
		/// Distance from the ray's origin (on the camera's near plane) to the
		/// hit, in model units; meaningful when IsHit().
		float distance = 0.0f;

		bool IsHit() const {return !id.IsNone();}
	};

	/// What is nearest to the camera at (x, y), pixels from the viewport's top
	/// left corner. Nearest wins. A tie (the same distance exactly) goes to
	/// the object tested first: atoms, then bonds, then annotations, then
	/// surface handles, each in scene order; so the result never depends on
	/// anything but the scene, the camera and the position. None, with the
	/// distance zero, when nothing is there or the camera cannot make a ray.
	static Result Pick(const Scene & scene, const Camera & camera,
					   const Viewport & viewport, float x, float y);

	/// Nearest point of the sphere along the ray, at or beyond its origin;
	/// from inside the sphere that is where the ray leaves it, as the
	/// renderer's sphere has no back-face culling. A grazing ray hits.
	/// `distance` is set only on a hit. Needs a ray of nonzero direction and
	/// a radius above zero.
	static bool IntersectSphere(const Ray & ray, const CPoint3D & center, float radius,
								float & distance);
	/// Nearest point of the side of the cylinder from `start` to `end`
	/// (open: the flat ends are not drawn) and of the caps' spheres, at or
	/// beyond the ray's origin. A cylinder of zero length has no side. Needs
	/// a ray of nonzero direction and a radius above zero.
	static bool IntersectCylinder(const Ray & ray, const CPoint3D & start,
								  const CPoint3D & end, float radius,
								  unsigned int caps, float & distance);
};

#endif

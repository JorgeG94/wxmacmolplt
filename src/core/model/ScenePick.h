#ifndef MACMOLPLT_SCENEPICK_H
#define MACMOLPLT_SCENEPICK_H

#include <cstddef>
#include <cstdint>

/// Number of handles a 1D surface has (its two end spheres).
constexpr uint32_t kSurfaceHandleCount = 2;

/// What a click on the scene hit, named by model indices rather than by what
/// the renderer drew. Records of the scene give their own (SceneAtom::PickId
/// and so on), and a picker returns one of these.
struct ScenePickId {
	enum class Kind : uint8_t {
		None,
		Atom,
		Bond,
		Annotation,
		/// A handle of a 1D surface.
		Surface,
		/// A place on an atom where the builder could attach a bond.
		BondSite
	};

	Kind kind = Kind::None;
	/// Atom, Bond, Annotation: the model index (SceneAtom::index,
	/// SceneBond::index, SceneAnnotation::index). Surface: SceneSurfaceHeader::index.
	/// BondSite: the atom's index.
	uint32_t index = 0;
	/// Surface: the handle, 0 at the surface's origin and 1 at its end.
	/// BondSite: the site on the atom, counted from 0. Zero for the others.
	uint32_t part = 0;

	static ScenePickId Atom(uint32_t atom) {return {Kind::Atom, atom, 0};}
	static ScenePickId Bond(uint32_t bond) {return {Kind::Bond, bond, 0};}
	static ScenePickId Annotation(uint32_t annotation) {return {Kind::Annotation, annotation, 0};}
	static ScenePickId Surface(uint32_t surface, uint32_t handle) {
		return {Kind::Surface, surface, handle};
	}
	static ScenePickId BondSite(uint32_t atom, uint32_t site) {
		return {Kind::BondSite, atom, site};
	}

	bool IsNone() const {return kind == Kind::None;}
	friend bool operator==(const ScenePickId & a, const ScenePickId & b) {
		return a.kind == b.kind && a.index == b.index && a.part == b.part;
	}
	friend bool operator!=(const ScenePickId & a, const ScenePickId & b) {return !(a == b);}
};

#endif

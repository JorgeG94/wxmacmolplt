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

// The OpenGL renderer picks with GL_SELECT, which reports a stack of integer
// names for what was drawn at the click. The functions below are the one place
// that maps those names to and from ScenePickId; they hold only integers, so
// the core needs no GL. They go away when CPU picking replaces GL_SELECT.
//
// The stack has one name per level:
//   level 0: the kind of object (an MMP_object_t of Globals.h)
//   level 1: its index plus one (zero means nothing is there to pick)
//   level 2: only for a bond site and a surface handle: the site or handle
//            plus one.
// A bond site is an atom with a level 2 name, as the sites are drawn on top of
// the atom's sphere.

/// Level 0 name of the kind; 0 (MMP_NULL) for None.
uint32_t SelectionKindName(ScenePickId::Kind kind);
/// Level 1 name of a model index. The index must be below 0xFFFFFFFF.
uint32_t SelectionIndexName(uint32_t index);
/// Level 2 name of a site or handle.
uint32_t SelectionPartName(uint32_t part);

/// The names GL_SELECT would report for this id, outermost first; empty for
/// None.
struct SelectionNames {
	uint32_t names[3] = {0, 0, 0};
	size_t count = 0;
};
SelectionNames ToSelectionNames(const ScenePickId & id);

/// The id the names stand for: None for no names, an unknown kind, an index
/// name of zero, or a bond site or surface handle that is out of range. Extra
/// names beyond the third are ignored.
ScenePickId FromSelectionNames(const uint32_t * names, size_t count);

#endif

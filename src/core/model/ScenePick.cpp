#include "ScenePick.h"

#include "Globals.h"

uint32_t SelectionKindName(ScenePickId::Kind kind) {
	switch (kind) {
		case ScenePickId::Kind::Atom:
		case ScenePickId::Kind::BondSite: return MMP_ATOM;
		case ScenePickId::Kind::Bond: return MMP_BOND;
		case ScenePickId::Kind::Annotation: return MMP_ANNOTATION;
		case ScenePickId::Kind::Surface: return MMP_1DSURFACE;
		case ScenePickId::Kind::None: break;
	}
	return MMP_NULL;
}

uint32_t SelectionIndexName(uint32_t index) {return index + 1;}

uint32_t SelectionPartName(uint32_t part) {return part + 1;}

SelectionNames ToSelectionNames(const ScenePickId & id) {
	SelectionNames result;
	if (id.IsNone()) return result;
	result.names[0] = SelectionKindName(id.kind);
	result.names[1] = SelectionIndexName(id.index);
	result.count = 2;
	if (id.kind == ScenePickId::Kind::BondSite || id.kind == ScenePickId::Kind::Surface) {
		result.names[2] = SelectionPartName(id.part);
		result.count = 3;
	}
	return result;
}

ScenePickId FromSelectionNames(const uint32_t * names, size_t count) {
	if (!names || count < 2 || names[1] == 0) return ScenePickId();
	const uint32_t index = names[1] - 1;
	const bool hasPart = count >= 3 && names[2] != 0;
	const uint32_t part = hasPart ? names[2] - 1 : 0;
	switch (names[0]) {
		case MMP_ATOM:
			return hasPart ? ScenePickId::BondSite(index, part) : ScenePickId::Atom(index);
		case MMP_BOND:
			return ScenePickId::Bond(index);
		case MMP_ANNOTATION:
			return ScenePickId::Annotation(index);
		case MMP_1DSURFACE:
			return (hasPart && part < kSurfaceHandleCount)
				? ScenePickId::Surface(index, part)
				: ScenePickId();
		default:
			break;
	}
	return ScenePickId();
}

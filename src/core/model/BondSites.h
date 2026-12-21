#ifndef MACMOLPLT_BONDSITES_H
#define MACMOLPLT_BONDSITES_H

#include "Geometries.h"

#include <vector>

/// A place on an atom where the builder can attach another atom.
struct BondSite {
	/// The site on the atom, counted from 0. Which numbers an atom has depends on
	/// its coordination, lone pairs and bonds, so they need not be contiguous
	int site = 0;
	/// Unit vector from the atom's centre along the site.
	CPoint3D direction;
};

#endif

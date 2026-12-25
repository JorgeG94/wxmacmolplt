/*
 * Fixed-radius neighbour search on a uniform grid: all pairs of points closer
 * than a cutoff, in time linear in the number of points for a roughly uniform
 * density. Nothing here knows about chemistry.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_spatial.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_SPATIAL_H
#define MMP_FRAGMENTER_SPATIAL_H

#include "FragmenterMath.h"

#include <vector>

namespace mmp {
namespace fragmenter {

struct NeighbourPair {
	int first; ///< the lower index
	int second;
	double distance;
};

/// Every pair closer than cutoff, sorted by first and then by second, so the
/// result does not depend on how the points fall into cells. The coordinates
/// must be finite.
std::vector<NeighbourPair> NeighbourPairs(const std::vector<Vec3> & points, double cutoff);

} // namespace fragmenter
} // namespace mmp

#endif

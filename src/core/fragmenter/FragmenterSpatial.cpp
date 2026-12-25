/*
 * Fixed-radius neighbour search on a uniform grid.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_spatial.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterSpatial.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace mmp {
namespace fragmenter {

namespace {

/// Upper bound on the grid along one axis; cells grow past the cutoff to respect it.
constexpr int kMaxCellsPerAxis = 512;
/// Grid cells allowed per point before the cells are made larger.
constexpr int kCellsPerPoint = 8;
/// Grid cells allowed whatever the number of points.
constexpr int kMinCells = 4096;

using Cell = std::array<int, 3>;

/// The points sorted into cubes no smaller than the cutoff, each cube's list ascending.
struct Grid {
	Cell size{};
	std::vector<int> head; ///< first point of each cube, or -1
	std::vector<int> next; ///< the following point of the same cube, or -1
	std::vector<Cell> cellOf;

	std::size_t Index(int x, int y, int z) const {
		return static_cast<std::size_t>(x) +
			   static_cast<std::size_t>(size[0]) *
				   (static_cast<std::size_t>(y) +
					static_cast<std::size_t>(size[1]) * static_cast<std::size_t>(z));
	}
};

Grid BuildGrid(const std::vector<Vec3> & points, double cutoff) {
	const int n = static_cast<int>(points.size());
	Vec3 lo = points.front();
	Vec3 hi = points.front();
	for (const Vec3 & p : points) {
		for (int c = 0; c < 3; ++c) {
			lo[c] = std::min(lo[c], p[c]);
			hi[c] = std::max(hi[c], p[c]);
		}
	}
	// No more cells than a few per point: a handful of points spread far apart
	// must not buy a huge grid.
	const double extent = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
	double width = std::max(cutoff, extent / static_cast<double>(kMaxCellsPerAxis - 1));
	Grid grid;
	for (;;) {
		for (int c = 0; c < 3; ++c) {
			grid.size[c] = std::max(1, static_cast<int>((hi[c] - lo[c]) / width) + 1);
		}
		const double cells = static_cast<double>(grid.size[0]) * static_cast<double>(grid.size[1]) *
							 static_cast<double>(grid.size[2]);
		if (cells <= static_cast<double>(kCellsPerPoint) * static_cast<double>(n) +
						 static_cast<double>(kMinCells)) {
			break;
		}
		width = 2.0 * width;
	}

	grid.head.assign(static_cast<std::size_t>(grid.size[0]) *
						 static_cast<std::size_t>(grid.size[1]) *
						 static_cast<std::size_t>(grid.size[2]),
					 -1);
	grid.next.assign(points.size(), -1);
	grid.cellOf.resize(points.size());
	// Filled from the last point down so each cell's list ascends.
	for (int i = n - 1; i >= 0; --i) {
		Cell & cell = grid.cellOf[i];
		for (int c = 0; c < 3; ++c) {
			cell[c] = std::min(grid.size[c] - 1, static_cast<int>((points[i][c] - lo[c]) / width));
		}
		const std::size_t at = grid.Index(cell[0], cell[1], cell[2]);
		grid.next[i] = grid.head[at];
		grid.head[at] = i;
	}
	return grid;
}

} // namespace

std::vector<NeighbourPair> NeighbourPairs(const std::vector<Vec3> & points, double cutoff) {
	std::vector<NeighbourPair> pairs;
	const int n = static_cast<int>(points.size());
	if (n < 2 || !(cutoff > 0.0)) return pairs;

	const Grid grid = BuildGrid(points, cutoff);
	const double cutoffSquared = cutoff * cutoff;
	for (int i = 0; i < n; ++i) {
		const std::size_t rowStart = pairs.size();
		const Cell & cell = grid.cellOf[i];
		for (int z = std::max(0, cell[2] - 1); z <= std::min(grid.size[2] - 1, cell[2] + 1); ++z) {
			for (int y = std::max(0, cell[1] - 1); y <= std::min(grid.size[1] - 1, cell[1] + 1);
				 ++y) {
				for (int x = std::max(0, cell[0] - 1); x <= std::min(grid.size[0] - 1, cell[0] + 1);
					 ++x) {
					for (int j = grid.head[grid.Index(x, y, z)]; j >= 0; j = grid.next[j]) {
						if (j <= i) continue;
						const Vec3 d = Difference(points[j], points[i]);
						const double r2 = Dot(d, d);
						if (r2 < cutoffSquared) pairs.push_back({i, j, std::sqrt(r2)});
					}
				}
			}
		}
		std::sort(
			pairs.begin() + static_cast<std::ptrdiff_t>(rowStart), pairs.end(),
			[](const NeighbourPair & a, const NeighbourPair & b) { return a.second < b.second; });
	}
	return pairs;
}

} // namespace fragmenter
} // namespace mmp

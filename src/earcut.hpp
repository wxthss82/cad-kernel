#pragma once

// Triangulation of a flat region with holes, fast enough for faces with
// thousands of holes (a perforated plate): the loops are linked lists, the
// holes are bridged into the outline left to right, and ears are clipped
// with only the vertices near each ear tested, found by a z-order index.
// The algorithm is that of the earcut library (ISC licence, Mapbox; the
// notice is at the top of earcut.cpp).

#include <array>
#include <cstddef>
#include <vector>

#include "cad/vec3.hpp"

namespace cad::detail {

// `loops` index into `points`: the first is the outline, counter-clockwise,
// the rest holes, clockwise (either winding is accepted and put right).
// Returns triangles, counter-clockwise, as index triples into `points`.
// Throws std::invalid_argument when a hole cannot be bridged to the outline.
std::vector<std::array<std::size_t, 3>> earcut(const std::vector<Vec2>& points, const std::vector<std::vector<std::size_t>>& loops);

}  // namespace cad::detail

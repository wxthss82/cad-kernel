#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad {

// Signed area of a closed 2D polygon; positive when counter-clockwise.
double signedArea(const std::vector<Vec2>& profile);

// Ear-clipping triangulation of a simple (possibly concave) polygon given in
// counter-clockwise order. Returns index triples into `profile`.
std::vector<std::array<std::size_t, 3>> triangulatePolygon(const std::vector<Vec2>& profile);

// Triangulates a region with holes. `loops` index into `points`: the first is
// the outline, counter-clockwise; the rest are holes, clockwise, strictly
// inside the outline and apart from each other. Returns index triples into
// `points`. Throws std::invalid_argument when a hole cannot be connected.
std::vector<std::array<std::size_t, 3>> triangulateLoops(
    const std::vector<Vec2>& points, const std::vector<std::vector<std::size_t>>& loops);

// True when p is strictly inside the simple polygon (either winding).
bool pointInPolygon(const Vec2& p, const std::vector<Vec2>& polygon);

struct ExtrudeOptions {
    // Total rotation about the Z axis between bottom and top, in radians.
    double twist = 0.0;
    // Size of the top profile relative to the bottom (taper); must be > 0.
    double scale = 1.0;
    // Number of layers along Z. 0 picks one automatically: a single layer
    // without twist, otherwise one per 10 degrees of twist.
    int slices = 0;
    // Simple closed loops cut out of the profile. They must lie inside the
    // profile and must not touch it or each other.
    std::vector<std::vector<Vec2>> holes;
};

// Extrudes a simple closed profile in the XY plane along +Z from z = 0 to
// z = height. The profile may be concave and in either winding order; it must
// not self-intersect. Twist and scale are applied about the Z axis.
// Throws std::invalid_argument on bad input.
Solid extrude(const std::vector<Vec2>& profile, double height,
              const ExtrudeOptions& options = {});

// Revolves a simple closed profile around the Z axis by `angle` radians
// (0 < angle <= 2*pi, counter-clockwise seen from +Z, starting in the XZ
// plane). Profile points are (radius, z) with radius >= 0; points on the axis
// are allowed. `segments` is the resolution of a full turn.
// Throws std::invalid_argument on bad input.
Solid revolve(const std::vector<Vec2>& profile, int segments = 48, double angle = 2.0 * kPi);

}  // namespace cad

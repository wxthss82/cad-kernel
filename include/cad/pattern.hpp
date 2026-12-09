#pragma once

#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad {

// Union of `count` copies of `solid`, each offset by `step` from the previous
// one. Throws std::invalid_argument when count < 1.
Solid linearPattern(const Solid& solid, const Vec3& step, int count);

// Union of `count` copies of `solid` rotated about `axis` (through the
// origin). A full turn spaces the copies evenly around the circle; a smaller
// `totalAngle` puts the first and last copies at its two ends.
// Throws std::invalid_argument when count < 1 or the axis is zero.
Solid circularPattern(const Solid& solid, const Vec3& axis, int count,
                      double totalAngle = 2.0 * kPi);

}  // namespace cad

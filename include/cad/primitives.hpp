#pragma once

#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad {

// All factories throw std::invalid_argument on non-positive sizes or too few
// segments.

// Axis-aligned box with the given edge lengths, centred on `center`.
Solid makeBox(const Vec3& size, const Vec3& center = {});

// UV sphere centred on `center`, poles on the Z axis.
Solid makeSphere(double radius, int slices = 32, int stacks = 16, const Vec3& center = {});

// Cylinder along +Z with its base at z = 0.
Solid makeCylinder(double radius, double height, int segments = 32);

// Cone frustum along +Z, base radius at z = 0 and top radius at z = height.
// Either radius (but not both) may be zero to get a pointed cone.
Solid makeCone(double baseRadius, double topRadius, double height, int segments = 32);

// Torus around the Z axis, centred on the origin.
Solid makeTorus(double majorRadius, double minorRadius, int majorSegments = 48,
                int minorSegments = 24);

}  // namespace cad

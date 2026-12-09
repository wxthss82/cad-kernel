#pragma once

#include <vector>

#include "cad/vec3.hpp"

namespace cad {

// Points closer than this to a plane are treated as lying on it.
inline constexpr double kPlaneEpsilon = 1e-7;

struct Plane {
    Vec3 normal{0.0, 0.0, 0.0};
    double w = 0.0;  // plane equation: dot(normal, p) == w

    double signedDistance(const Vec3& p) const { return dot(normal, p) - w; }
    void flip() {
        normal = -normal;
        w = -w;
    }
};

// A convex, planar polygon. Vertices are counter-clockwise when viewed from
// the side the normal points to (the outside of the solid).
struct Polygon {
    std::vector<Vec3> vertices;
    Plane plane;

    Polygon() = default;
    // Derives the plane from the vertices (Newell's method).
    explicit Polygon(std::vector<Vec3> verts);
    Polygon(std::vector<Vec3> verts, const Plane& p) : vertices(std::move(verts)), plane(p) {}

    void flip();
    // True when the polygon has fewer than 3 vertices or no usable normal.
    bool degenerate() const;
};

}  // namespace cad

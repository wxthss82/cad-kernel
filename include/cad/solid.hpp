#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "cad/mat4.hpp"
#include "cad/polygon.hpp"
#include "cad/vec3.hpp"

namespace cad {

struct AABB {
    Vec3 min;
    Vec3 max;
    bool valid = false;

    void expand(const Vec3& p);
    bool overlaps(const AABB& o) const;
    Vec3 size() const { return max - min; }
};

// Second moments for unit density, about axes through the centroid and
// parallel to the world axes. xx/yy/zz are the moments of inertia; xy/xz/yz
// are the products of inertia (integral of x*y dV, and so on).
struct Inertia {
    double xx = 0.0, yy = 0.0, zz = 0.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;
};

struct MassProperties {
    double volume = 0.0;
    double surfaceArea = 0.0;
    Vec3 centroid;  // centre of volume (uniform density)
    Inertia inertia;
};

// Indexed triangle mesh with welded vertices.
struct TriMesh {
    std::vector<Vec3> vertices;
    std::vector<std::array<std::uint32_t, 3>> triangles;

    // True when every edge is shared by exactly two consistently oriented
    // triangles.
    bool isWatertight() const;
};

// A solid described by its boundary: a set of convex polygons with outward
// normals. Solids are immutable values; every operation returns a new solid.
class Solid {
public:
    Solid() = default;
    explicit Solid(std::vector<Polygon> polygons);  // drops degenerate polygons

    const std::vector<Polygon>& polygons() const { return polygons_; }
    bool empty() const { return polygons_.empty(); }

    // Boolean operations.
    Solid unite(const Solid& other) const;
    Solid subtract(const Solid& other) const;
    Solid intersect(const Solid& other) const;
    Solid operator|(const Solid& o) const { return unite(o); }
    Solid operator-(const Solid& o) const { return subtract(o); }
    Solid operator&(const Solid& o) const { return intersect(o); }

    // Transforms.
    Solid transformed(const Mat4& m) const;
    Solid translated(const Vec3& t) const { return transformed(Mat4::translation(t)); }
    Solid scaled(const Vec3& s) const { return transformed(Mat4::scaling(s)); }
    Solid rotated(const Vec3& axis, double angleRadians) const {
        return transformed(Mat4::rotation(axis, angleRadians));
    }

    // Mirror image across the plane dot(normal, p) == w.
    Solid mirrored(const Vec3& normal, double w = 0.0) const {
        return transformed(Mat4::reflection(normal, w));
    }
    // Keeps the part on the back side of the plane, dot(normal, p) <= w, and
    // closes the cut with a flat face. Works face by face, so it is fast and
    // dependable on dense meshes too. Throws std::invalid_argument on a zero
    // normal.
    Solid cut(const Vec3& normal, double w = 0.0) const;

    // Queries.
    AABB bounds() const;
    MassProperties massProperties() const;
    double volume() const { return massProperties().volume; }
    double surfaceArea() const { return massProperties().surfaceArea; }
    // Welds vertices and repairs the T-junctions left by boolean operations,
    // so closed solids give watertight meshes.
    TriMesh triangulate() const;

private:
    std::vector<Polygon> polygons_;
};

}  // namespace cad

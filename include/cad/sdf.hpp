#pragma once

// Implicit modelling with signed distance fields: a shape is a function that
// is negative inside, zero on the surface and positive outside. Booleans are
// min/max and cannot fail; fillets, offsets and shells are one-liners. The
// price is that triangles come from sampling (see mesh() below).

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad::sdf {

// A signed distance field with a conservative bounding box. Every operator in
// this header keeps the field 1-Lipschitz: |f(p)| never overestimates the
// distance to the surface, which is what sphere tracing relies on.
class Field {
public:
    using Fn = std::function<double(const Vec3&)>;

    Field(Fn fn, const AABB& bounds);

    double operator()(const Vec3& p) const { return (*fn_)(p); }
    // Box containing the whole shape. Not valid for an empty shape; infinite
    // for unbounded ones such as halfSpace().
    const AABB& bounds() const { return bounds_; }
    bool bounded() const;

    Field translated(const Vec3& t) const;
    Field rotated(const Vec3& axis, double angleRadians) const;
    Field scaled(double factor) const;  // uniform, factor > 0
    Field mirrored(const Vec3& normal, double w = 0.0) const;

    // Grows (distance > 0) or shrinks the shape; growing rounds convex edges.
    Field offset(double distance) const;
    // Hollows the shape, leaving a wall of the given thickness inside the
    // original surface.
    Field shell(double thickness) const;

private:
    std::shared_ptr<const Fn> fn_;
    AABB bounds_;
};

// Primitives. Positions follow the polygon kernel: boxes, spheres and tori
// are centred on the origin; cylinders and cones stand on z = 0.
// All throw std::invalid_argument on non-positive sizes.
Field sphere(double radius);
Field box(const Vec3& size);
Field roundedBox(const Vec3& size, double radius);
Field cylinder(double radius, double height);
Field cone(double baseRadius, double topRadius, double height);
Field capsule(const Vec3& a, const Vec3& b, double radius);
Field torus(double majorRadius, double minorRadius);
// Everything on the back side of a plane: dot(normal, p) <= w. Unbounded.
Field halfSpace(const Vec3& normal, double w = 0.0);

// Simple closed 2D profile (either winding) extruded from z = 0 to height.
Field extrude(const std::vector<Vec2>& profile, double height);
// Profile of (radius, z) points revolved a full turn around the Z axis.
Field revolve(const std::vector<Vec2>& profile);

// Booleans.
Field unite(const Field& a, const Field& b);
Field intersect(const Field& a, const Field& b);
Field subtract(const Field& a, const Field& b);
inline Field operator|(const Field& a, const Field& b) { return unite(a, b); }
inline Field operator&(const Field& a, const Field& b) { return intersect(a, b); }
inline Field operator-(const Field& a, const Field& b) { return subtract(a, b); }

// Booleans with a blend of the given size where the two shapes meet: a
// fillet in concave corners (smoothUnite) or on cut edges (smoothSubtract).
Field smoothUnite(const Field& a, const Field& b, double blend);
Field smoothIntersect(const Field& a, const Field& b, double blend);
Field smoothSubtract(const Field& a, const Field& b, double blend);

Field linearPattern(const Field& shape, const Vec3& step, int count);
Field circularPattern(const Field& shape, const Vec3& axis, int count);

// Unit normal of the field at p by central differences with step h.
Vec3 normalAt(const Field& field, const Vec3& p, double h);

struct MeshOptions {
    // Number of cells along the longest side of the bounding box.
    int resolution = 64;
    // Explicit cell size; overrides resolution when > 0.
    double cellSize = 0.0;
    // Refuse grids larger than this instead of exhausting memory.
    std::size_t maxCells = 20'000'000;
};

// Polygonises the surface with marching tetrahedra. The mesh is closed,
// manifold and consistently wound by construction; its error shrinks with
// the cell size. Sharp edges come out chamfered by up to one cell.
// Throws std::invalid_argument for unbounded shapes, bad options or a grid
// above maxCells. An empty shape gives an empty mesh.
TriMesh mesh(const Field& field, const MeshOptions& options = {});

}  // namespace cad::sdf

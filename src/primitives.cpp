#include "cad/primitives.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace cad {
namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

}  // namespace

Solid makeBox(const Vec3& size, const Vec3& center) {
    require(size.x > 0.0 && size.y > 0.0 && size.z > 0.0, "makeBox: size must be positive");
    const Vec3 h = size / 2.0;
    static const int faces[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4},
                                    {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
    std::vector<Polygon> polygons;
    polygons.reserve(6);
    for (const auto& face : faces) {
        std::vector<Vec3> verts;
        verts.reserve(4);
        for (const int i : face) {
            verts.emplace_back(center.x + h.x * ((i & 1) ? 1.0 : -1.0),
                               center.y + h.y * ((i & 2) ? 1.0 : -1.0),
                               center.z + h.z * ((i & 4) ? 1.0 : -1.0));
        }
        polygons.emplace_back(std::move(verts));
    }
    return Solid(std::move(polygons));
}

Solid makeSphere(double radius, int slices, int stacks, const Vec3& center) {
    require(radius > 0.0, "makeSphere: radius must be positive");
    require(slices >= 3 && stacks >= 2, "makeSphere: need slices >= 3 and stacks >= 2");

    const auto point = [&](int slice, int stack) {
        const double theta = 2.0 * kPi * (slice % slices) / slices;
        const double phi = kPi * stack / stacks;  // 0 at the +Z pole
        if (stack == 0) return center + Vec3{0.0, 0.0, radius};
        if (stack == stacks) return center - Vec3{0.0, 0.0, radius};
        return center + Vec3{std::cos(theta) * std::sin(phi), std::sin(theta) * std::sin(phi),
                             std::cos(phi)} * radius;
    };

    std::vector<Polygon> polygons;
    polygons.reserve(static_cast<std::size_t>(slices) * static_cast<std::size_t>(stacks));
    for (int i = 0; i < slices; ++i) {
        for (int j = 0; j < stacks; ++j) {
            std::vector<Vec3> verts;
            verts.push_back(point(i, j));
            verts.push_back(point(i, j + 1));
            if (j < stacks - 1) verts.push_back(point(i + 1, j + 1));
            if (j > 0) verts.push_back(point(i + 1, j));
            polygons.emplace_back(std::move(verts));
        }
    }
    return Solid(std::move(polygons));
}

Solid makeCone(double baseRadius, double topRadius, double height, int segments) {
    require(baseRadius >= 0.0 && topRadius >= 0.0, "makeCone: radii must be non-negative");
    require(baseRadius > 0.0 || topRadius > 0.0, "makeCone: at least one radius must be positive");
    require(height > 0.0, "makeCone: height must be positive");
    require(segments >= 3, "makeCone: need at least 3 segments");

    const auto ring = [&](double r, double z) {
        std::vector<Vec3> pts;
        pts.reserve(static_cast<std::size_t>(segments));
        for (int i = 0; i < segments; ++i) {
            const double a = 2.0 * kPi * i / segments;
            pts.emplace_back(r * std::cos(a), r * std::sin(a), z);
        }
        return pts;
    };
    const std::vector<Vec3> bottom = ring(baseRadius, 0.0);
    const std::vector<Vec3> top = ring(topRadius, height);
    const bool hasBottom = baseRadius > 0.0;
    const bool hasTop = topRadius > 0.0;

    std::vector<Polygon> polygons;
    if (hasBottom) polygons.emplace_back(std::vector<Vec3>(bottom.rbegin(), bottom.rend()));
    if (hasTop) polygons.emplace_back(top);
    for (int i = 0; i < segments; ++i) {
        const auto a = static_cast<std::size_t>(i);
        const auto b = static_cast<std::size_t>((i + 1) % segments);
        std::vector<Vec3> verts;
        verts.push_back(bottom[a]);
        if (hasBottom) verts.push_back(bottom[b]);
        if (hasTop) verts.push_back(top[b]);
        verts.push_back(top[a]);
        polygons.emplace_back(std::move(verts));
    }
    return Solid(std::move(polygons));
}

Solid makeCylinder(double radius, double height, int segments) {
    require(radius > 0.0, "makeCylinder: radius must be positive");
    return makeCone(radius, radius, height, segments);
}

Solid makeTorus(double majorRadius, double minorRadius, int majorSegments, int minorSegments) {
    require(minorRadius > 0.0 && majorRadius > minorRadius,
            "makeTorus: need majorRadius > minorRadius > 0");
    require(majorSegments >= 3 && minorSegments >= 3, "makeTorus: need at least 3 segments");

    const auto point = [&](int i, int j) {
        const double u = 2.0 * kPi * (i % majorSegments) / majorSegments;
        const double v = 2.0 * kPi * (j % minorSegments) / minorSegments;
        const double r = majorRadius + minorRadius * std::cos(v);
        return Vec3{r * std::cos(u), r * std::sin(u), minorRadius * std::sin(v)};
    };

    std::vector<Polygon> polygons;
    polygons.reserve(static_cast<std::size_t>(majorSegments) *
                     static_cast<std::size_t>(minorSegments));
    for (int i = 0; i < majorSegments; ++i) {
        for (int j = 0; j < minorSegments; ++j) {
            // The quad is slightly non-planar, so split it into two triangles.
            const Vec3 a = point(i, j);
            const Vec3 b = point(i + 1, j);
            const Vec3 c = point(i + 1, j + 1);
            const Vec3 d = point(i, j + 1);
            polygons.emplace_back(std::vector<Vec3>{a, b, c});
            polygons.emplace_back(std::vector<Vec3>{a, c, d});
        }
    }
    return Solid(std::move(polygons));
}

}  // namespace cad

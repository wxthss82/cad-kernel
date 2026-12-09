#include "cad/polygon.hpp"

#include <algorithm>

namespace cad {

Polygon::Polygon(std::vector<Vec3> verts) : vertices(std::move(verts)) {
    if (vertices.size() < 3) return;

    // Newell's method: robust for near-collinear leading vertices.
    Vec3 n;
    Vec3 centroid;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const Vec3& a = vertices[i];
        const Vec3& b = vertices[(i + 1) % vertices.size()];
        n += cross(a, b);
        centroid += a;
    }
    const double len = n.length();
    if (len < 1e-14) return;  // zero area: leave the plane degenerate
    plane.normal = n / len;
    plane.w = dot(plane.normal, centroid / static_cast<double>(vertices.size()));
}

void Polygon::flip() {
    std::reverse(vertices.begin(), vertices.end());
    plane.flip();
}

bool Polygon::degenerate() const {
    return vertices.size() < 3 || plane.normal.lengthSquared() < 0.5;
}

}  // namespace cad

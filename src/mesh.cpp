#include "cad/mesh.hpp"

#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <vector>

namespace cad {

MeshReport inspect(const TriMesh& mesh) {
    MeshReport report;
    report.triangles = mesh.triangles.size();
    if (mesh.triangles.empty()) return report;

    // Union-find over vertices for the connected components.
    std::vector<std::uint32_t> parent(mesh.vertices.size());
    std::iota(parent.begin(), parent.end(), 0u);
    const auto find = [&](std::uint32_t v) {
        while (parent[v] != v) {
            parent[v] = parent[parent[v]];
            v = parent[v];
        }
        return v;
    };

    struct Uses {
        int forward = 0;   // low index -> high index
        int backward = 0;  // high index -> low index
    };
    std::unordered_map<std::uint64_t, Uses> edges;
    std::vector<bool> used(mesh.vertices.size(), false);
    for (const auto& t : mesh.triangles) {
        for (std::size_t i = 0; i < 3; ++i) {
            const std::uint32_t a = t[i];
            const std::uint32_t b = t[(i + 1) % 3];
            used[a] = true;
            parent[find(a)] = find(b);
            Uses& uses = edges[(static_cast<std::uint64_t>(a < b ? a : b) << 32) |
                               (a < b ? b : a)];
            ++(a < b ? uses.forward : uses.backward);
        }
    }

    report.edges = edges.size();
    for (const auto& entry : edges) {
        const Uses& uses = entry.second;
        const int total = uses.forward + uses.backward;
        if (total == 1) {
            ++report.boundaryEdges;
        } else if (total > 2) {
            ++report.nonManifoldEdges;
        } else if (uses.forward != 1) {
            ++report.inconsistentEdges;
        }
    }
    for (std::uint32_t v = 0; v < used.size(); ++v) {
        if (!used[v]) continue;
        ++report.vertices;
        if (find(v) == v) ++report.components;
    }
    report.eulerCharacteristic = static_cast<long>(report.vertices) -
                                 static_cast<long>(report.edges) +
                                 static_cast<long>(report.triangles);
    // For closed orientable surfaces, V - E + F = 2 * (components - genus).
    if (report.isSolid()) {
        report.genus = report.components - static_cast<int>(report.eulerCharacteristic / 2);
    }
    return report;
}

Solid toSolid(const TriMesh& mesh) {
    std::vector<Polygon> polygons;
    polygons.reserve(mesh.triangles.size());
    for (const auto& t : mesh.triangles) {
        polygons.emplace_back(
            std::vector<Vec3>{mesh.vertices[t[0]], mesh.vertices[t[1]], mesh.vertices[t[2]]});
    }
    return Solid(std::move(polygons));
}

MassProperties massProperties(const TriMesh& mesh) { return toSolid(mesh).massProperties(); }

}  // namespace cad

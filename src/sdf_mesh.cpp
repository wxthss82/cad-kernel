// Marching tetrahedra over a regular grid.
//
// Each grid cell is split into six tetrahedra around its main diagonal. The
// split puts the same diagonal on both sides of every shared face, so the
// surface has no cracks, and surface vertices are identified by the grid edge
// they lie on, so neighbouring triangles share them exactly.

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "cad/sdf.hpp"
#include "parallel.hpp"

namespace cad::sdf {
namespace {

// Corner i of a cell is at offset (i & 1, (i >> 1) & 1, (i >> 2) & 1).
// All six tetrahedra are positively oriented.
constexpr int kTets[6][4] = {{0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7},
                             {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}};
// Even permutations of a tetrahedron that put a given vertex first...
constexpr int kVertexFirst[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 3, 0, 1}, {3, 2, 1, 0}};
// ...and that put a given pair of vertices first.
constexpr int kPairFirst[6][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2},
                                  {1, 2, 0, 3}, {1, 3, 2, 0}, {2, 3, 0, 1}};

}  // namespace

TriMesh mesh(const Field& field, const MeshOptions& options) {
    TriMesh out;
    const AABB& bounds = field.bounds();
    if (!bounds.valid) return out;
    if (!field.bounded()) {
        throw std::invalid_argument(
            "sdf::mesh: the shape is unbounded; intersect it with something finite");
    }
    const Vec3 size = bounds.size();
    const double longest = std::max({size.x, size.y, size.z});
    if (!(longest > 0.0)) return out;
    if (options.cellSize <= 0.0 && options.resolution < 2) {
        throw std::invalid_argument("sdf::mesh: resolution must be at least 2");
    }
    const double cell = options.cellSize > 0.0 ? options.cellSize : longest / options.resolution;

    // A margin of a cell and a half keeps the surface off the grid boundary.
    const Vec3 origin = bounds.min - Vec3{cell, cell, cell} * 1.5;
    const auto cellsAlong = [&](double extent) {
        return static_cast<std::size_t>(std::ceil(extent / cell)) + 3;
    };
    const std::size_t nx = cellsAlong(size.x);
    const std::size_t ny = cellsAlong(size.y);
    const std::size_t nz = cellsAlong(size.z);
    if (static_cast<double>(nx) * static_cast<double>(ny) * static_cast<double>(nz) >
        static_cast<double>(options.maxCells)) {
        throw std::invalid_argument("sdf::mesh: grid exceeds maxCells; use a coarser resolution");
    }

    const std::size_t sx = nx + 1;
    const std::size_t sy = ny + 1;
    const std::size_t sz = nz + 1;
    const auto position = [&](std::size_t i, std::size_t j, std::size_t k) {
        return Vec3{origin.x + cell * static_cast<double>(i),
                    origin.y + cell * static_cast<double>(j),
                    origin.z + cell * static_cast<double>(k)};
    };

    // Sample the field. A sample on (or a rounding error away from) the
    // surface would put a vertex on top of a grid point, where several edges
    // meet and the triangles between them collapse. Nudging such samples off
    // zero moves the surface by a ten-thousandth of a cell at most.
    const double snap = 1e-4 * cell;
    std::vector<double> values(sx * sy * sz);
    detail::parallelFor(sz, [&](std::size_t k) {
        for (std::size_t j = 0; j < sy; ++j) {
            for (std::size_t i = 0; i < sx; ++i) {
                double v = field(position(i, j, k));
                if (!(std::abs(v) >= snap)) v = v < 0.0 ? -snap : snap;  // also catches NaN
                values[(k * sy + j) * sx + i] = v;
            }
        }
    });

    std::unordered_map<std::uint64_t, std::uint32_t> edgeVertices;
    const auto edgeVertex = [&](std::size_t a, const Vec3& pa, std::size_t b, const Vec3& pb) {
        // Always work from the lower-numbered sample so that both sides of an
        // edge compute the same point.
        if (a > b) {
            const auto found = edgeVertices.find((static_cast<std::uint64_t>(b) << 32) | a);
            if (found != edgeVertices.end()) return found->second;
            const double t = values[b] / (values[b] - values[a]);
            const auto index = static_cast<std::uint32_t>(out.vertices.size());
            out.vertices.push_back(pb + (pa - pb) * t);
            edgeVertices.emplace((static_cast<std::uint64_t>(b) << 32) | a, index);
            return index;
        }
        const auto found = edgeVertices.find((static_cast<std::uint64_t>(a) << 32) | b);
        if (found != edgeVertices.end()) return found->second;
        const double t = values[a] / (values[a] - values[b]);
        const auto index = static_cast<std::uint32_t>(out.vertices.size());
        out.vertices.push_back(pa + (pb - pa) * t);
        edgeVertices.emplace((static_cast<std::uint64_t>(a) << 32) | b, index);
        return index;
    };

    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                std::size_t id[8];
                Vec3 pos[8];
                int inside = 0;
                for (int c = 0; c < 8; ++c) {
                    const std::size_t ci = i + (c & 1);
                    const std::size_t cj = j + ((c >> 1) & 1);
                    const std::size_t ck = k + ((c >> 2) & 1);
                    id[c] = (ck * sy + cj) * sx + ci;
                    if (values[id[c]] < 0.0) ++inside;
                }
                if (inside == 0 || inside == 8) continue;
                for (int c = 0; c < 8; ++c) {
                    pos[c] = position(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
                }

                for (const auto& tet : kTets) {
                    int mask = 0;
                    int count = 0;
                    for (int v = 0; v < 4; ++v) {
                        if (values[id[tet[v]]] < 0.0) {
                            mask |= 1 << v;
                            ++count;
                        }
                    }
                    if (count == 0 || count == 4) continue;
                    const auto cut = [&](int u, int v) {
                        return edgeVertex(id[tet[u]], pos[tet[u]], id[tet[v]], pos[tet[v]]);
                    };

                    if (count == 1 || count == 3) {
                        // One vertex is alone on its side of the surface.
                        const int lone = count == 1 ? mask : (~mask & 15);
                        int v = 0;
                        while (!(lone & (1 << v))) ++v;
                        const int* p = kVertexFirst[v];
                        const std::uint32_t a = cut(p[0], p[1]);
                        const std::uint32_t b = cut(p[0], p[2]);
                        const std::uint32_t c = cut(p[0], p[3]);
                        if (count == 1) {
                            out.triangles.push_back({a, b, c});
                        } else {
                            out.triangles.push_back({a, c, b});
                        }
                    } else {
                        // Two inside, two outside: the cut is a quad.
                        for (const auto& p : kPairFirst) {
                            if (mask != ((1 << p[0]) | (1 << p[1]))) continue;
                            const std::uint32_t q0 = cut(p[0], p[2]);
                            const std::uint32_t q1 = cut(p[0], p[3]);
                            const std::uint32_t q2 = cut(p[1], p[3]);
                            const std::uint32_t q3 = cut(p[1], p[2]);
                            out.triangles.push_back({q0, q1, q2});
                            out.triangles.push_back({q0, q2, q3});
                            break;
                        }
                    }
                }
            }
        }
    }
    return out;
}

}  // namespace cad::sdf

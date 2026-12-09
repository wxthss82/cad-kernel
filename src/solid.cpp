#include "cad/solid.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "cad/sweep.hpp"

namespace cad {

void AABB::expand(const Vec3& p) {
    if (!valid) {
        min = max = p;
        valid = true;
        return;
    }
    min = {std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
    max = {std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
}

bool AABB::overlaps(const AABB& o) const {
    if (!valid || !o.valid) return false;
    return min.x <= o.max.x && max.x >= o.min.x && min.y <= o.max.y && max.y >= o.min.y &&
           min.z <= o.max.z && max.z >= o.min.z;
}

bool TriMesh::isWatertight() const {
    if (triangles.empty()) return false;
    std::map<std::pair<std::uint32_t, std::uint32_t>, int> edges;
    for (const auto& t : triangles) {
        for (int i = 0; i < 3; ++i) {
            ++edges[{t[static_cast<std::size_t>(i)], t[static_cast<std::size_t>((i + 1) % 3)]}];
        }
    }
    for (const auto& [edge, count] : edges) {
        if (count != 1) return false;
        const auto twin = edges.find({edge.second, edge.first});
        if (twin == edges.end() || twin->second != 1) return false;
    }
    return true;
}

Solid::Solid(std::vector<Polygon> polygons) {
    polygons_.reserve(polygons.size());
    for (auto& p : polygons) {
        if (!p.degenerate()) polygons_.push_back(std::move(p));
    }
}

Solid Solid::transformed(const Mat4& m) const {
    const bool mirrored = m.linearDeterminant() < 0.0;
    std::vector<Polygon> out;
    out.reserve(polygons_.size());
    for (const auto& p : polygons_) {
        std::vector<Vec3> verts;
        verts.reserve(p.vertices.size());
        for (const auto& v : p.vertices) verts.push_back(m.transformPoint(v));
        // Mirroring reverses the winding; restore outward-facing normals.
        if (mirrored) std::reverse(verts.begin(), verts.end());
        out.emplace_back(std::move(verts));
    }
    return Solid(std::move(out));
}

AABB Solid::bounds() const {
    AABB box;
    for (const auto& p : polygons_) {
        for (const auto& v : p.vertices) box.expand(v);
    }
    return box;
}

MassProperties Solid::massProperties() const {
    // Divergence theorem: sum signed tetrahedra (origin, a, b, c) over a
    // triangle fan of every polygon.
    MassProperties mp;
    Vec3 moment;
    double sxx = 0.0, syy = 0.0, szz = 0.0, sxy = 0.0, sxz = 0.0, syz = 0.0;
    for (const auto& p : polygons_) {
        const Vec3& a = p.vertices[0];
        for (std::size_t i = 1; i + 1 < p.vertices.size(); ++i) {
            const Vec3& b = p.vertices[i];
            const Vec3& c = p.vertices[i + 1];
            mp.surfaceArea += 0.5 * cross(b - a, c - a).length();
            const double tetVolume = dot(a, cross(b, c)) / 6.0;
            mp.volume += tetVolume;
            const Vec3 s = a + b + c;
            moment += s * (tetVolume / 4.0);
            // Integral of x_i * x_j over the tetrahedron.
            const double k = tetVolume / 20.0;
            sxx += k * (a.x * a.x + b.x * b.x + c.x * c.x + s.x * s.x);
            syy += k * (a.y * a.y + b.y * b.y + c.y * c.y + s.y * s.y);
            szz += k * (a.z * a.z + b.z * b.z + c.z * c.z + s.z * s.z);
            sxy += k * (a.x * a.y + b.x * b.y + c.x * c.y + s.x * s.y);
            sxz += k * (a.x * a.z + b.x * b.z + c.x * c.z + s.x * s.z);
            syz += k * (a.y * a.z + b.y * b.z + c.y * c.z + s.y * s.z);
        }
    }
    if (std::abs(mp.volume) > 1e-300) {
        mp.centroid = moment / mp.volume;
        // Shift the second moments from the origin to the centroid.
        const Vec3& g = mp.centroid;
        const double v = mp.volume;
        sxx -= v * g.x * g.x;
        syy -= v * g.y * g.y;
        szz -= v * g.z * g.z;
        sxy -= v * g.x * g.y;
        sxz -= v * g.x * g.z;
        syz -= v * g.y * g.z;
        mp.inertia = {syy + szz, sxx + szz, sxx + syy, sxy, sxz, syz};
    }
    return mp;
}

namespace {

constexpr double kWeldTolerance = 1e-6;

struct CellKey {
    long long x, y, z;
    bool operator==(const CellKey& o) const { return x == o.x && y == o.y && z == o.z; }
};

struct CellKeyHash {
    std::size_t operator()(const CellKey& k) const {
        auto h = static_cast<std::size_t>(k.x) * 73856093u;
        h ^= static_cast<std::size_t>(k.y) * 19349663u;
        h ^= static_cast<std::size_t>(k.z) * 83492791u;
        return h;
    }
};

// Merges points closer than kWeldTolerance. Neighbouring grid cells are
// searched so that points straddling a cell boundary still merge.
class VertexWelder {
public:
    explicit VertexWelder(std::vector<Vec3>& vertices) : vertices_(vertices) {}

    std::uint32_t add(const Vec3& v) {
        const long long cx = cell(v.x);
        const long long cy = cell(v.y);
        const long long cz = cell(v.z);
        for (long long dx = -1; dx <= 1; ++dx) {
            for (long long dy = -1; dy <= 1; ++dy) {
                for (long long dz = -1; dz <= 1; ++dz) {
                    const auto range = grid_.equal_range({cx + dx, cy + dy, cz + dz});
                    for (auto it = range.first; it != range.second; ++it) {
                        if ((vertices_[it->second] - v).lengthSquared() <=
                            kWeldTolerance * kWeldTolerance) {
                            return it->second;
                        }
                    }
                }
            }
        }
        const auto index = static_cast<std::uint32_t>(vertices_.size());
        vertices_.push_back(v);
        grid_.emplace(CellKey{cx, cy, cz}, index);
        return index;
    }

private:
    static long long cell(double x) {
        return static_cast<long long>(std::floor(x / (2.0 * kWeldTolerance)));
    }

    std::vector<Vec3>& vertices_;
    std::unordered_multimap<CellKey, std::uint32_t, CellKeyHash> grid_;
};

struct Ring {
    std::vector<std::uint32_t> indices;
    Vec3 normal;
};

std::uint64_t edgeKey(std::uint32_t a, std::uint32_t b) {
    return (static_cast<std::uint64_t>(a) << 32) | b;
}

// Where one polygon's edge runs past a vertex of its neighbours (a
// T-junction), inserts that vertex into the edge so both sides share it.
void repairTJunctions(std::vector<Ring>& rings, const std::vector<Vec3>& vertices) {
    std::unordered_set<std::uint64_t> edges;
    for (const auto& ring : rings) {
        const std::size_t n = ring.indices.size();
        for (std::size_t i = 0; i < n; ++i) {
            edges.insert(edgeKey(ring.indices[i], ring.indices[(i + 1) % n]));
        }
    }
    const auto unmatched = [&](std::uint32_t a, std::uint32_t b) {
        return edges.find(edgeKey(b, a)) == edges.end();
    };

    // Only endpoints of unmatched edges can sit inside another unmatched edge.
    std::vector<std::uint32_t> open;
    for (const auto& ring : rings) {
        const std::size_t n = ring.indices.size();
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint32_t a = ring.indices[i];
            const std::uint32_t b = ring.indices[(i + 1) % n];
            if (unmatched(a, b)) {
                open.push_back(a);
                open.push_back(b);
            }
        }
    }
    if (open.empty()) return;
    std::sort(open.begin(), open.end(), [&](std::uint32_t l, std::uint32_t r) {
        return vertices[l].x < vertices[r].x || (vertices[l].x == vertices[r].x && l < r);
    });
    open.erase(std::unique(open.begin(), open.end()), open.end());

    std::vector<std::pair<double, std::uint32_t>> hits;
    for (auto& ring : rings) {
        std::vector<std::uint32_t> repaired;
        const std::size_t n = ring.indices.size();
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint32_t ia = ring.indices[i];
            const std::uint32_t ib = ring.indices[(i + 1) % n];
            repaired.push_back(ia);
            if (!unmatched(ia, ib)) continue;

            const Vec3& a = vertices[ia];
            const Vec3 d = vertices[ib] - a;
            const double len2 = d.lengthSquared();
            const double lo = std::min(a.x, vertices[ib].x) - kWeldTolerance;
            const double hi = std::max(a.x, vertices[ib].x) + kWeldTolerance;
            hits.clear();
            auto it = std::lower_bound(
                open.begin(), open.end(), lo,
                [&](std::uint32_t v, double x) { return vertices[v].x < x; });
            for (; it != open.end() && vertices[*it].x <= hi; ++it) {
                if (*it == ia || *it == ib) continue;
                const Vec3 rel = vertices[*it] - a;
                const double t = dot(rel, d) / len2;
                if (t <= 0.0 || t >= 1.0) continue;
                if ((rel - d * t).lengthSquared() > kWeldTolerance * kWeldTolerance) continue;
                hits.emplace_back(t, *it);
            }
            std::sort(hits.begin(), hits.end());
            for (const auto& hit : hits) repaired.push_back(hit.second);
        }
        ring.indices = std::move(repaired);
    }
}

void triangulateRing(const Ring& ring, const std::vector<Vec3>& vertices, TriMesh& mesh) {
    const auto& idx = ring.indices;
    const std::size_t n = idx.size();
    if (n == 3) {
        mesh.triangles.push_back({idx[0], idx[1], idx[2]});
        return;
    }

    // Ear-clip in the polygon's plane: unlike a fan, this copes with the
    // collinear vertices that T-junction repair introduces.
    const Vec3& nrm = ring.normal;
    const Vec3 helper = std::abs(nrm.x) < 0.9 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
    const Vec3 u = cross(helper, nrm).normalized();
    const Vec3 v = cross(nrm, u);
    std::vector<Vec2> flat;
    flat.reserve(n);
    for (const std::uint32_t i : idx) flat.push_back({dot(vertices[i], u), dot(vertices[i], v)});

    const auto ears = triangulatePolygon(flat);
    if (ears.size() == n - 2) {
        for (const auto& t : ears) mesh.triangles.push_back({idx[t[0]], idx[t[1]], idx[t[2]]});
        return;
    }
    // Numerically awkward polygon: a fan keeps the mesh topology intact.
    for (std::size_t i = 1; i + 1 < n; ++i) {
        mesh.triangles.push_back({idx[0], idx[i], idx[i + 1]});
    }
}

}  // namespace

Solid Solid::cut(const Vec3& normal, double w) const {
    const double len = normal.length();
    if (!(len > 0.0)) throw std::invalid_argument("cut: normal must be non-zero");
    const Vec3 n = normal / len;
    const double d = w / len;
    const Plane plane{n, d};

    enum : int { kOn = 0, kFront = 1, kBack = 2 };
    std::vector<Polygon> kept;
    kept.reserve(polygons_.size());

    // Edges of the kept pieces that lie in the cutting plane. Where two kept
    // pieces share such an edge it is already closed; the others bound the
    // cross-section and get a cap.
    std::vector<Vec3> planePoints;
    VertexWelder welder(planePoints);
    std::unordered_map<std::uint64_t, int> openEdges;
    const auto addPlaneEdge = [&](const Vec3& from, const Vec3& to) {
        const std::uint32_t a = welder.add(from);
        const std::uint32_t b = welder.add(to);
        if (a == b) return;
        const auto twin = openEdges.find(edgeKey(b, a));
        if (twin != openEdges.end() && twin->second > 0) {
            --twin->second;
        } else {
            ++openEdges[edgeKey(a, b)];
        }
    };
    // Both polygons sharing an edge must compute the same crossing point, so
    // always interpolate from the same end.
    const auto crossing = [&](const Vec3& p, const Vec3& q) {
        const bool swap = q.x < p.x || (q.x == p.x && (q.y < p.y || (q.y == p.y && q.z < p.z)));
        const Vec3& a = swap ? q : p;
        const Vec3& b = swap ? p : q;
        return a + (b - a) * ((d - dot(n, a)) / dot(n, b - a));
    };

    std::vector<int> types;
    std::vector<Vec3> verts;
    std::vector<bool> onPlane;
    for (const auto& p : polygons_) {
        types.clear();
        int front = 0;
        int back = 0;
        for (const auto& v : p.vertices) {
            const double dist = plane.signedDistance(v);
            const int type = dist > kPlaneEpsilon ? kFront : (dist < -kPlaneEpsilon ? kBack : kOn);
            front += type == kFront;
            back += type == kBack;
            types.push_back(type);
        }
        if (back == 0) {
            // Entirely in front, or lying in the plane. A face in the plane
            // survives when the material is behind it.
            if (front != 0 || dot(p.plane.normal, n) <= 0.0) continue;
        }

        verts.clear();
        onPlane.clear();
        const std::size_t count = p.vertices.size();
        for (std::size_t i = 0; i < count; ++i) {
            const std::size_t j = (i + 1) % count;
            if (types[i] != kFront) {
                verts.push_back(p.vertices[i]);
                onPlane.push_back(types[i] == kOn);
            }
            if ((types[i] | types[j]) == (kFront | kBack)) {
                verts.push_back(crossing(p.vertices[i], p.vertices[j]));
                onPlane.push_back(true);
            }
        }
        if (verts.size() < 3) continue;
        for (std::size_t i = 0; i < verts.size(); ++i) {
            const std::size_t j = (i + 1) % verts.size();
            if (onPlane[i] && onPlane[j]) addPlaneEdge(verts[i], verts[j]);
        }
        kept.emplace_back(verts, p.plane);
    }

    // The cap's boundary runs against the open edges. Walk them into closed
    // loops, splitting off a loop whenever the walk revisits a vertex.
    std::unordered_map<std::uint32_t, std::vector<std::uint32_t>> next;
    std::vector<std::uint32_t> starts;
    for (const auto& entry : openEdges) {
        const auto a = static_cast<std::uint32_t>(entry.first >> 32);
        const auto b = static_cast<std::uint32_t>(entry.first & 0xFFFFFFFFu);
        for (int i = 0; i < entry.second; ++i) next[b].push_back(a);
        if (entry.second > 0) starts.push_back(b);
    }
    std::sort(starts.begin(), starts.end());  // hash order must not leak into the result

    const Vec3 helper = std::abs(n.x) < 0.9 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
    const Vec3 u = cross(helper, n).normalized();
    const Vec3 v = cross(n, u);
    struct CapLoop {
        std::vector<std::uint32_t> ids;
        std::vector<Vec2> flat;
        double area = 0.0;
    };
    std::vector<CapLoop> outlines;
    std::vector<CapLoop> holes;
    for (const std::uint32_t start : starts) {
        std::vector<std::uint32_t> path;
        std::uint32_t current = start;
        while (!next[current].empty()) {
            const std::uint32_t to = next[current].back();
            next[current].pop_back();
            path.push_back(current);
            current = to;
            const auto seen = std::find(path.begin(), path.end(), current);
            if (seen == path.end()) continue;
            CapLoop loop;
            loop.ids.assign(seen, path.end());
            path.erase(seen, path.end());
            for (const std::uint32_t id : loop.ids) {
                loop.flat.push_back({dot(planePoints[id], u), dot(planePoints[id], v)});
            }
            loop.area = signedArea(loop.flat);
            if (loop.ids.size() >= 3 && loop.area > 1e-18) outlines.push_back(std::move(loop));
            else if (loop.ids.size() >= 3 && loop.area < -1e-18) holes.push_back(std::move(loop));
        }
    }

    // Each hole belongs to the smallest outline around it.
    std::vector<std::vector<std::size_t>> holesOf(outlines.size());
    for (std::size_t h = 0; h < holes.size(); ++h) {
        std::size_t best = outlines.size();
        for (std::size_t o = 0; o < outlines.size(); ++o) {
            if (pointInPolygon(holes[h].flat[0], outlines[o].flat) &&
                (best == outlines.size() || outlines[o].area < outlines[best].area)) {
                best = o;
            }
        }
        if (best != outlines.size()) holesOf[best].push_back(h);
    }

    for (std::size_t o = 0; o < outlines.size(); ++o) {
        std::vector<Vec2> points = outlines[o].flat;
        std::vector<std::uint32_t> ids = outlines[o].ids;
        std::vector<std::vector<std::size_t>> loops(1);
        for (std::size_t i = 0; i < points.size(); ++i) loops[0].push_back(i);
        for (const std::size_t h : holesOf[o]) {
            std::vector<std::size_t> loop;
            for (std::size_t i = 0; i < holes[h].ids.size(); ++i) {
                loop.push_back(points.size());
                points.push_back(holes[h].flat[i]);
                ids.push_back(holes[h].ids[i]);
            }
            loops.push_back(std::move(loop));
        }
        std::vector<std::array<std::size_t, 3>> triangles;
        try {
            triangles = triangulateLoops(points, loops);
        } catch (const std::invalid_argument&) {
            // A hole that cannot be reached from its outline (they touch, or
            // the section is not a clean set of loops): cap the outline alone.
            triangles = triangulatePolygon(outlines[o].flat);
        }
        for (const auto& t : triangles) {
            kept.emplace_back(std::vector<Vec3>{planePoints[ids[t[0]]], planePoints[ids[t[1]]],
                                                planePoints[ids[t[2]]]},
                              plane);
        }
    }
    return Solid(std::move(kept));
}

TriMesh Solid::triangulate() const {
    TriMesh mesh;
    VertexWelder welder(mesh.vertices);

    std::vector<Ring> rings;
    rings.reserve(polygons_.size());
    for (const auto& p : polygons_) {
        Ring ring;
        ring.normal = p.plane.normal;
        for (const auto& v : p.vertices) {
            const std::uint32_t i = welder.add(v);
            if (ring.indices.empty() || ring.indices.back() != i) ring.indices.push_back(i);
        }
        while (ring.indices.size() > 1 && ring.indices.front() == ring.indices.back()) {
            ring.indices.pop_back();
        }
        if (ring.indices.size() >= 3) rings.push_back(std::move(ring));
    }

    repairTJunctions(rings, mesh.vertices);
    for (const auto& ring : rings) triangulateRing(ring, mesh.vertices, mesh);
    return mesh;
}

}  // namespace cad

#include "cad/sweep.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cad {
namespace {

double cross2(const Vec2& a, const Vec2& b, const Vec2& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

bool samePoint(const Vec2& a, const Vec2& b) { return a.x == b.x && a.y == b.y; }

bool insideTriangle(const Vec2& p, const Vec2& a, const Vec2& b, const Vec2& c) {
    return cross2(a, b, p) >= 0.0 && cross2(b, c, p) >= 0.0 && cross2(c, a, p) >= 0.0;
}

std::vector<Vec2> counterClockwise(std::vector<Vec2> profile) {
    if (signedArea(profile) < 0.0) std::reverse(profile.begin(), profile.end());
    return profile;
}

void validateLoop(const std::vector<Vec2>& loop, const char* tooFew, const char* zeroArea) {
    if (loop.size() < 3) throw std::invalid_argument(tooFew);
    if (std::abs(signedArea(loop)) < 1e-14) throw std::invalid_argument(zeroArea);
}

bool insidePolygon(const Vec2& p, const std::vector<Vec2>& poly) {
    bool inside = false;
    for (std::size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
        const Vec2& a = poly[i];
        const Vec2& b = poly[j];
        if ((a.y > p.y) != (b.y > p.y) &&
            p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x) {
            inside = !inside;
        }
    }
    return inside;
}

bool onSegment(const Vec2& a, const Vec2& b, const Vec2& p) {
    return std::min(a.x, b.x) <= p.x && p.x <= std::max(a.x, b.x) &&
           std::min(a.y, b.y) <= p.y && p.y <= std::max(a.y, b.y);
}

// True when segments pq and uv cross or touch.
bool segmentsIntersect(const Vec2& p, const Vec2& q, const Vec2& u, const Vec2& v) {
    const double d1 = cross2(p, q, u);
    const double d2 = cross2(p, q, v);
    const double d3 = cross2(u, v, p);
    const double d4 = cross2(u, v, q);
    if (((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) &&
        ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))) {
        return true;
    }
    return (d1 == 0.0 && onSegment(p, q, u)) || (d2 == 0.0 && onSegment(p, q, v)) ||
           (d3 == 0.0 && onSegment(u, v, p)) || (d4 == 0.0 && onSegment(u, v, q));
}

using Loop = std::vector<std::size_t>;  // indices into a shared point array

// Joins each hole (clockwise) to the outer loop (counter-clockwise) with a
// two-way bridge edge, giving a single loop that ear clipping can handle.
Loop mergeHoles(const std::vector<Vec2>& points, const std::vector<Loop>& loops) {
    Loop merged = loops[0];
    std::vector<std::size_t> order;
    for (std::size_t h = 1; h < loops.size(); ++h) order.push_back(h);
    const auto maxX = [&](const Loop& loop) {
        return *std::max_element(loop.begin(), loop.end(), [&](std::size_t l, std::size_t r) {
            return points[l].x < points[r].x;
        });
    };
    std::sort(order.begin(), order.end(), [&](std::size_t l, std::size_t r) {
        return points[maxX(loops[l])].x > points[maxX(loops[r])].x;
    });

    for (std::size_t done = 0; done < order.size(); ++done) {
        const Loop& hole = loops[order[done]];
        const std::size_t start = static_cast<std::size_t>(
            std::find(hole.begin(), hole.end(), maxX(hole)) - hole.begin());
        const Vec2& from = points[hole[start]];

        // The bridge must not cross the merged loop or any hole still to do.
        const auto blocked = [&](const Vec2& to) {
            const auto hits = [&](const Loop& loop) {
                for (std::size_t i = 0; i < loop.size(); ++i) {
                    const Vec2& u = points[loop[i]];
                    const Vec2& v = points[loop[(i + 1) % loop.size()]];
                    if (samePoint(u, from) || samePoint(v, from) || samePoint(u, to) ||
                        samePoint(v, to)) {
                        continue;
                    }
                    if (segmentsIntersect(from, to, u, v)) return true;
                }
                return false;
            };
            if (hits(merged)) return true;
            for (std::size_t rest = done; rest < order.size(); ++rest) {
                if (hits(loops[order[rest]])) return true;
            }
            return false;
        };

        // Try the nearest loop vertices first. Vertices already used by a
        // bridge appear twice and are skipped: either copy could be wrong.
        std::vector<std::size_t> candidates;
        for (std::size_t c = 0; c < merged.size(); ++c) {
            if (std::count(merged.begin(), merged.end(), merged[c]) == 1) candidates.push_back(c);
        }
        const auto dist2 = [&](std::size_t c) {
            const Vec2& p = points[merged[c]];
            return (p.x - from.x) * (p.x - from.x) + (p.y - from.y) * (p.y - from.y);
        };
        std::sort(candidates.begin(), candidates.end(),
                  [&](std::size_t l, std::size_t r) { return dist2(l) < dist2(r); });
        const auto found = std::find_if(candidates.begin(), candidates.end(), [&](std::size_t c) {
            return !blocked(points[merged[c]]);
        });
        if (found == candidates.end()) {
            throw std::invalid_argument("cannot connect a hole to its outline");
        }

        Loop bridged(merged.begin(), merged.begin() + static_cast<std::ptrdiff_t>(*found) + 1);
        for (std::size_t i = 0; i <= hole.size(); ++i) {
            bridged.push_back(hole[(start + i) % hole.size()]);
        }
        bridged.insert(bridged.end(), merged.begin() + static_cast<std::ptrdiff_t>(*found),
                       merged.end());
        merged = std::move(bridged);
    }
    return merged;
}

// Sweeps a set of loops (outer counter-clockwise, holes clockwise) along Z
// from z = 0 to z = height. Twist and scale vary linearly with height.
Solid sweepLoops(const std::vector<Vec2>& points, const std::vector<Loop>& loops, double height,
                 double twist, double scale, int slices) {
    const auto layer = [&](double t) {
        const double s = 1.0 + (scale - 1.0) * t;
        const double cs = std::cos(twist * t);
        const double sn = std::sin(twist * t);
        std::vector<Vec3> pts;
        pts.reserve(points.size());
        for (const auto& p : points) {
            pts.emplace_back(s * (p.x * cs - p.y * sn), s * (p.x * sn + p.y * cs), height * t);
        }
        return pts;
    };

    std::vector<std::vector<Vec3>> layers;
    layers.reserve(static_cast<std::size_t>(slices) + 1);
    for (int k = 0; k <= slices; ++k) layers.push_back(layer(static_cast<double>(k) / slices));

    // Caps: triangulate the profile once and use it at both ends.
    std::vector<Polygon> polygons;
    const std::vector<Vec3>& bottom = layers.front();
    const std::vector<Vec3>& top = layers.back();
    for (const auto& t : triangulateLoops(points, loops)) {
        polygons.emplace_back(std::vector<Vec3>{bottom[t[2]], bottom[t[1]], bottom[t[0]]});
        polygons.emplace_back(std::vector<Vec3>{top[t[0]], top[t[1]], top[t[2]]});
    }

    const bool twisted = twist != 0.0;
    for (std::size_t k = 0; k + 1 < layers.size(); ++k) {
        for (const Loop& loop : loops) {
            for (std::size_t i = 0; i < loop.size(); ++i) {
                const std::size_t ia = loop[i];
                const std::size_t ib = loop[(i + 1) % loop.size()];
                const Vec3& a0 = layers[k][ia];
                const Vec3& b0 = layers[k][ib];
                const Vec3& b1 = layers[k + 1][ib];
                const Vec3& a1 = layers[k + 1][ia];
                if (twisted) {
                    // The wall quad is not planar. Splitting it along one
                    // diagonal biases the surface inwards or outwards; four
                    // triangles around the centre follow it much more closely.
                    const Vec3 m = (a0 + b0 + b1 + a1) / 4.0;
                    polygons.emplace_back(std::vector<Vec3>{a0, b0, m});
                    polygons.emplace_back(std::vector<Vec3>{b0, b1, m});
                    polygons.emplace_back(std::vector<Vec3>{b1, a1, m});
                    polygons.emplace_back(std::vector<Vec3>{a1, a0, m});
                } else {
                    polygons.emplace_back(std::vector<Vec3>{a0, b0, b1, a1});
                }
            }
        }
    }
    return Solid(std::move(polygons));
}

}  // namespace

bool pointInPolygon(const Vec2& p, const std::vector<Vec2>& polygon) {
    return polygon.size() >= 3 && insidePolygon(p, polygon);
}

std::vector<std::array<std::size_t, 3>> triangulateLoops(
    const std::vector<Vec2>& points, const std::vector<std::vector<std::size_t>>& loops) {
    // Bridge the holes into the outline, ear-clip the single loop that
    // results, and translate its indices back.
    const Loop outline = mergeHoles(points, loops);
    std::vector<Vec2> flat;
    flat.reserve(outline.size());
    for (const std::size_t i : outline) flat.push_back(points[i]);
    std::vector<std::array<std::size_t, 3>> triangles = triangulatePolygon(flat);
    for (auto& t : triangles) t = {outline[t[0]], outline[t[1]], outline[t[2]]};
    return triangles;
}

double signedArea(const std::vector<Vec2>& profile) {
    double twice = 0.0;
    for (std::size_t i = 0; i < profile.size(); ++i) {
        const Vec2& a = profile[i];
        const Vec2& b = profile[(i + 1) % profile.size()];
        twice += a.x * b.y - b.x * a.y;
    }
    return twice / 2.0;
}

std::vector<std::array<std::size_t, 3>> triangulatePolygon(const std::vector<Vec2>& profile) {
    std::vector<std::array<std::size_t, 3>> triangles;
    if (profile.size() < 3) return triangles;

    std::vector<std::size_t> remaining(profile.size());
    for (std::size_t i = 0; i < remaining.size(); ++i) remaining[i] = i;

    while (remaining.size() > 3) {
        const std::size_t n = remaining.size();
        bool clipped = false;
        for (std::size_t i = 0; i < n && !clipped; ++i) {
            const std::size_t ia = remaining[(i + n - 1) % n];
            const std::size_t ib = remaining[i];
            const std::size_t ic = remaining[(i + 1) % n];
            const Vec2& a = profile[ia];
            const Vec2& b = profile[ib];
            const Vec2& c = profile[ic];
            if (cross2(a, b, c) <= 1e-14) continue;  // reflex or collinear corner

            bool isEar = true;
            for (const std::size_t k : remaining) {
                if (k == ia || k == ib || k == ic) continue;
                const Vec2& p = profile[k];
                // Bridged holes visit some points twice; a copy of a corner
                // does not block the ear.
                if (samePoint(p, a) || samePoint(p, b) || samePoint(p, c)) continue;
                if (insideTriangle(p, a, b, c)) {
                    isEar = false;
                    break;
                }
            }
            if (!isEar) continue;

            triangles.push_back({ia, ib, ic});
            remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(i));
            clipped = true;
        }
        if (!clipped) {
            // Only collinear corners are left (or the input was not simple):
            // drop one vertex so the loop always terminates.
            remaining.erase(remaining.begin());
        }
    }
    if (cross2(profile[remaining[0]], profile[remaining[1]], profile[remaining[2]]) > 1e-14) {
        triangles.push_back({remaining[0], remaining[1], remaining[2]});
    }
    return triangles;
}

Solid extrude(const std::vector<Vec2>& profileIn, double height, const ExtrudeOptions& options) {
    validateLoop(profileIn, "extrude: need at least 3 points", "extrude: profile has zero area");
    if (!(height > 0.0)) throw std::invalid_argument("extrude: height must be positive");
    if (!(options.scale > 0.0)) throw std::invalid_argument("extrude: scale must be positive");
    if (options.slices < 0) throw std::invalid_argument("extrude: slices must not be negative");

    int slices = options.slices;
    if (slices == 0) {
        slices = std::max(1, static_cast<int>(std::ceil(std::abs(options.twist) / radians(10.0))));
    }

    // Gather the outer loop (counter-clockwise) and the holes (clockwise)
    // into one point array.
    std::vector<Vec2> points = counterClockwise(profileIn);
    std::vector<Loop> loops(1);
    for (std::size_t i = 0; i < points.size(); ++i) loops[0].push_back(i);
    const std::vector<Vec2> outer = points;
    for (const auto& holeIn : options.holes) {
        validateLoop(holeIn, "extrude: a hole needs at least 3 points",
                     "extrude: a hole has zero area");
        std::vector<Vec2> hole = counterClockwise(holeIn);
        std::reverse(hole.begin(), hole.end());
        Loop loop;
        for (const auto& p : hole) {
            if (!insidePolygon(p, outer)) {
                throw std::invalid_argument("extrude: a hole lies outside the profile");
            }
            loop.push_back(points.size());
            points.push_back(p);
        }
        loops.push_back(std::move(loop));
    }
    return sweepLoops(points, loops, height, options.twist, options.scale, slices);
}

Solid revolve(const std::vector<Vec2>& profileIn, int segments, double angle) {
    validateLoop(profileIn, "revolve: need at least 3 points", "revolve: profile has zero area");
    if (segments < 3) throw std::invalid_argument("revolve: need at least 3 segments");
    for (const auto& p : profileIn) {
        if (p.x < 0.0) throw std::invalid_argument("revolve: radius must be non-negative");
    }
    if (!(angle > 0.0) || angle > 2.0 * kPi + 1e-9) {
        throw std::invalid_argument("revolve: angle must be in (0, 2*pi]");
    }
    const std::vector<Vec2> profile = counterClockwise(profileIn);

    const bool full = angle >= 2.0 * kPi - 1e-9;
    const int steps =
        full ? segments
             : std::max(1, static_cast<int>(std::ceil(segments * angle / (2.0 * kPi) - 1e-9)));
    const auto point = [&](const Vec2& p, int step) {
        // A full turn reuses step 0 so the seam closes exactly.
        const double a = full ? 2.0 * kPi * (step % steps) / steps : angle * step / steps;
        return Vec3{p.x * std::cos(a), p.x * std::sin(a), p.y};
    };

    std::vector<Polygon> polygons;
    for (std::size_t i = 0; i < profile.size(); ++i) {
        const Vec2& p = profile[i];
        const Vec2& q = profile[(i + 1) % profile.size()];
        const bool pOnAxis = p.x == 0.0;
        const bool qOnAxis = q.x == 0.0;
        if (pOnAxis && qOnAxis) continue;  // edge lies on the axis: no surface
        for (int s = 0; s < steps; ++s) {
            std::vector<Vec3> verts;
            verts.push_back(point(p, s));
            if (!pOnAxis) verts.push_back(point(p, s + 1));
            if (!qOnAxis) verts.push_back(point(q, s + 1));
            verts.push_back(point(q, s));
            polygons.emplace_back(std::move(verts));
        }
    }
    if (!full) {
        // Flat end faces at the start and end angles.
        for (const auto& t : triangulatePolygon(profile)) {
            polygons.emplace_back(std::vector<Vec3>{
                point(profile[t[0]], 0), point(profile[t[1]], 0), point(profile[t[2]], 0)});
            polygons.emplace_back(std::vector<Vec3>{point(profile[t[2]], steps),
                                                    point(profile[t[1]], steps),
                                                    point(profile[t[0]], steps)});
        }
    }
    return Solid(std::move(polygons));
}

}  // namespace cad

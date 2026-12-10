// Trimmed surfaces: a surface divided by curves drawn on it, and the pieces
// as regions of its parameters.
//
// Everything here works in the unit square: (u, v) scaled so that the
// surface runs from 0 to 1 both ways, which makes one tolerance fit all.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cad/nurbs.hpp"

namespace cad::nurbs {

namespace {

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }
[[noreturn]] void cannot(const std::string& message) { throw std::runtime_error(message); }

struct P2 {
    double x = 0.0;
    double y = 0.0;
};

using Ring = std::vector<P2>;  // closed: the last point joins the first

const double kOnBorder = 1e-7;  // this close to the border is on it
const double kSamePoint = 1e-10;

double cross(const P2& a, const P2& b, const P2& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

bool samePoint(const P2& a, const P2& b) {
    return std::abs(a.x - b.x) <= kSamePoint && std::abs(a.y - b.y) <= kSamePoint;
}

double signedArea(const Ring& ring) {
    double sum = 0.0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const P2& a = ring[i];
        const P2& b = ring[(i + 1) % ring.size()];
        sum += a.x * b.y - b.x * a.y;
    }
    return 0.5 * sum;
}

// Whether a point is inside a ring: a ray to the right crosses it an odd
// number of times.
bool inside(const Ring& ring, const P2& p) {
    bool in = false;
    for (std::size_t i = 0, j = ring.size() - 1; i < ring.size(); j = i++) {
        const P2& a = ring[i];
        const P2& b = ring[j];
        if ((a.y > p.y) != (b.y > p.y) && p.x < a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y)) {
            in = !in;
        }
    }
    return in;
}

void tidy(Ring& ring) {
    Ring out;
    for (const P2& p : ring) {
        if (out.empty() || !samePoint(out.back(), p)) out.push_back(p);
    }
    while (out.size() > 1 && samePoint(out.front(), out.back())) out.pop_back();
    ring = std::move(out);
}

struct Frame {
    double u0, v0, du, dv;
    P2 toUnit(const std::pair<double, double>& uv) const {
        return {(uv.first - u0) / du, (uv.second - v0) / dv};
    }
    std::pair<double, double> fromUnit(const P2& p) const { return {u0 + p.x * du, v0 + p.y * dv}; }
};

Frame frameOf(const Surface& s) {
    return {s.firstU(), s.firstV(), s.lastU() - s.firstU(), s.lastV() - s.firstV()};
}

Ring toRing(const Frame& frame, const UvPath& path) {
    Ring ring;
    for (const std::pair<double, double>& uv : path) ring.push_back(frame.toUnit(uv));
    tidy(ring);
    return ring;
}

UvPath toPath(const Frame& frame, const Ring& ring) {
    UvPath path;
    for (const P2& p : ring) path.push_back(frame.fromUnit(p));
    return path;
}

// Where a point of the border is, going round anticlockwise from (0, 0):
// 0..1 along the bottom, 1..2 up the right, 2..3 back along the top, 3..4
// down the left. Negative when the point is not on the border.
double roundBorder(const P2& p) {
    if (std::abs(p.y) <= kOnBorder) return std::clamp(p.x, 0.0, 1.0);
    if (std::abs(p.x - 1.0) <= kOnBorder) return 1.0 + std::clamp(p.y, 0.0, 1.0);
    if (std::abs(p.y - 1.0) <= kOnBorder) return 2.0 + std::clamp(1.0 - p.x, 0.0, 1.0);
    if (std::abs(p.x) <= kOnBorder) return 3.0 + std::clamp(1.0 - p.y, 0.0, 1.0);
    return -1.0;
}

P2 onBorder(double s) {
    if (s <= 1.0) return {s, 0.0};
    if (s <= 2.0) return {1.0, s - 1.0};
    if (s <= 3.0) return {3.0 - s, 1.0};
    return {0.0, 4.0 - s};
}

// ---- one ring from a ring with holes

// Joins a hole to the ring round it by a bridge walked both ways, so that
// what is left is a single ring. `outer` runs anticlockwise, `hole`
// clockwise. The bridge goes from the hole's point furthest right to the
// nearest point of the ring it can see: one not to its left (holes are
// joined from the right, so nothing unjoined lies that way), with nothing
// of the ring or of the hole in between, and leaving the ring from the
// corner the hole is in (a point where an earlier bridge starts is in the
// ring more than once, each time with its own corner of the inside).
void bridge(Ring& outer, const Ring& hole) {
    std::size_t m = 0;
    for (std::size_t i = 1; i < hole.size(); ++i) {
        if (hole[i].x > hole[m].x) m = i;
    }
    const P2 M = hole[m];
    const auto blocked = [&](const P2& P) {
        for (const Ring* ring : {static_cast<const Ring*>(&outer), &hole}) {
            for (std::size_t i = 0; i < ring->size(); ++i) {
                const P2& a = (*ring)[i];
                const P2& b = (*ring)[(i + 1) % ring->size()];
                if (samePoint(a, P) || samePoint(b, P) || samePoint(a, M) || samePoint(b, M)) continue;
                const double d1 = cross(M, P, a), d2 = cross(M, P, b);
                if ((d1 > 0.0 && d2 > 0.0) || (d1 < 0.0 && d2 < 0.0)) continue;
                const double d3 = cross(a, b, M), d4 = cross(a, b, P);
                if ((d3 > 0.0 && d4 > 0.0) || (d3 < 0.0 && d4 < 0.0)) continue;
                if (d1 == 0.0 && d2 == 0.0) {  // along the same line: apart only if they do not overlap
                    const double dx = P.x - M.x, dy = P.y - M.y, l2 = dx * dx + dy * dy;
                    const double ta = ((a.x - M.x) * dx + (a.y - M.y) * dy) / l2;
                    const double tb = ((b.x - M.x) * dx + (b.y - M.y) * dy) / l2;
                    if (std::max(ta, tb) < 0.0 || std::min(ta, tb) > 1.0) continue;
                }
                return true;
            }
        }
        return false;
    };
    std::vector<std::pair<double, std::size_t>> order;
    for (std::size_t i = 0; i < outer.size(); ++i) {
        if (outer[i].x < M.x - kSamePoint || samePoint(outer[i], M)) continue;
        order.emplace_back(std::hypot(outer[i].x - M.x, outer[i].y - M.y), i);
    }
    std::sort(order.begin(), order.end());
    std::size_t p = outer.size();
    for (const std::pair<double, std::size_t>& candidate : order) {
        const std::size_t i = candidate.second;
        const P2& from = outer[i];
        const P2& a = outer[(i + outer.size() - 1) % outer.size()];
        const P2& c = outer[(i + 1) % outer.size()];
        const double before = cross(a, from, M), after = cross(from, c, M);
        const bool inCorner = cross(a, from, c) > 0.0 ? (before > 0.0 && after > 0.0) : (before >= 0.0 || after >= 0.0);
        if (!inCorner || blocked(from)) continue;
        p = i;
        break;
    }
    if (p == outer.size()) cannot("nurbs: a hole of a trimmed surface is not inside its outer loop");
    Ring joined(outer.begin(), outer.begin() + static_cast<std::ptrdiff_t>(p) + 1);
    for (std::size_t k = 0; k <= hole.size(); ++k) joined.push_back(hole[(m + k) % hole.size()]);
    joined.insert(joined.end(), outer.begin() + static_cast<std::ptrdiff_t>(p), outer.end());
    outer = std::move(joined);
}

// ---- triangles

struct Mesh2 {
    std::vector<P2> points;
    std::vector<std::array<int, 3>> triangles;
};

// Cuts ears off a ring that runs anticlockwise (it may touch itself along
// bridges) until nothing is left.
void clipEars(const Ring& ring, Mesh2& mesh) {
    const int base = static_cast<int>(mesh.points.size());
    mesh.points.insert(mesh.points.end(), ring.begin(), ring.end());
    std::vector<int> left(ring.size());
    for (std::size_t i = 0; i < ring.size(); ++i) left[i] = static_cast<int>(i);
    const auto at = [&](int k) -> const P2& { return ring[static_cast<std::size_t>(k)]; };
    std::size_t start = 0;
    while (left.size() > 3) {
        const std::size_t n = left.size();
        std::size_t ear = n;
        std::size_t flattest = 0;
        double flatness = 1e300;
        for (std::size_t step = 0; step < n && ear == n; ++step) {
            const std::size_t i = (start + step) % n;
            const int a = left[(i + n - 1) % n], b = left[i], c = left[(i + 1) % n];
            const double turn = cross(at(a), at(b), at(c));
            if (std::abs(turn) < flatness) {
                flatness = std::abs(turn);
                flattest = i;
            }
            // Not a corner that sticks out. Points in a line (to rounding)
            // are no corners either: they wait until a triangle from the
            // end of their line takes them, so that none is left out.
            const double sides = std::hypot(at(b).x - at(a).x, at(b).y - at(a).y) *
                                 std::hypot(at(c).x - at(b).x, at(c).y - at(b).y);
            if (turn <= 1e-9 * sides) continue;
            bool empty = true;
            for (std::size_t k = 0; k < n && empty; ++k) {
                const int q = left[k];
                if (q == a || q == b || q == c) continue;
                const P2& Q = at(q);
                if (samePoint(Q, at(a)) || samePoint(Q, at(b)) || samePoint(Q, at(c))) continue;
                // Inside or on the edge, where "on" has to allow for rounding:
                // a whole line of points may lie along the far side.
                const double on = -1e-12;
                empty = !(cross(at(a), at(b), Q) >= on && cross(at(b), at(c), Q) >= on &&
                          cross(at(c), at(a), Q) >= on);
            }
            if (empty) ear = i;
        }
        // Nothing sticks out cleanly (rounding, points in a line): the
        // flattest corner goes, which changes the area least.
        const bool clean = ear != n;
        if (!clean) ear = flattest;
        const int a = left[(ear + n - 1) % n], b = left[ear], c = left[(ear + 1) % n];
        if (clean) mesh.triangles.push_back({base + a, base + b, base + c});
        left.erase(left.begin() + static_cast<std::ptrdiff_t>(ear));
        start = ear == 0 ? 0 : ear - 1;
    }
    if (left.size() == 3 && cross(at(left[0]), at(left[1]), at(left[2])) > 1e-18) {
        mesh.triangles.push_back({base + left[0], base + left[1], base + left[2]});
    }
}

// Points given twice (the two walks along a bridge) become one, so that
// triangles on both sides of a bridge share its edges.
void weld(Mesh2& mesh) {
    std::map<std::pair<long long, long long>, int> seen;
    std::vector<int> first(mesh.points.size());
    for (std::size_t i = 0; i < mesh.points.size(); ++i) {
        const std::pair<long long, long long> key{std::llround(mesh.points[i].x / kSamePoint),
                                                  std::llround(mesh.points[i].y / kSamePoint)};
        first[i] = seen.emplace(key, static_cast<int>(i)).first->second;
    }
    for (std::array<int, 3>& t : mesh.triangles) {
        for (int& k : t) k = first[static_cast<std::size_t>(k)];
    }
}

// What is known about the edges of a mesh, by the two points of each: a
// table without a node for every entry, for meshes of many triangles.
template <class Value>
class EdgeTable {
public:
    explicit EdgeTable(std::size_t expected) {
        std::size_t size = 16;
        while (size < 2 * expected + 16) size *= 2;
        keys_.assign(size, kFree);
        values_.resize(size);
    }
    static std::uint64_t key(int a, int b) {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::min(a, b))) << 32) |
               static_cast<std::uint32_t>(std::max(a, b));
    }
    Value* find(std::uint64_t key) {
        for (std::size_t at = slot(key);; at = (at + 1) & (keys_.size() - 1)) {
            if (keys_[at] == key) return &values_[at];
            if (keys_[at] == kFree) return nullptr;
        }
    }
    Value& operator[](std::uint64_t key) {
        if (2 * (used_ + 1) > keys_.size()) grow();
        std::size_t place = keys_.size();
        for (std::size_t at = slot(key);; at = (at + 1) & (keys_.size() - 1)) {
            if (keys_[at] == key) return values_[at];
            if (keys_[at] == kGone && place == keys_.size()) place = at;
            if (keys_[at] == kFree) {
                if (place == keys_.size()) {
                    place = at;
                    ++used_;
                }
                break;
            }
        }
        keys_[place] = key;
        values_[place] = Value{};
        return values_[place];
    }
    void erase(std::uint64_t key) {
        for (std::size_t at = slot(key);; at = (at + 1) & (keys_.size() - 1)) {
            if (keys_[at] == key) {
                keys_[at] = kGone;
                return;
            }
            if (keys_[at] == kFree) return;
        }
    }
    bool empty() const { return used_ == 0; }

private:
    static constexpr std::uint64_t kFree = ~0ull, kGone = ~0ull - 1;
    std::size_t slot(std::uint64_t key) const {
        return static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ull) >> 20) & (keys_.size() - 1);
    }
    void grow() {
        std::vector<std::uint64_t> keys = std::move(keys_);
        std::vector<Value> values = std::move(values_);
        keys_.assign(keys.size() * 2, kFree);
        values_.assign(keys.size() * 2, Value{});
        used_ = 0;
        for (std::size_t i = 0; i < keys.size(); ++i) {
            if (keys[i] != kFree && keys[i] != kGone) (*this)[keys[i]] = values[i];
        }
    }
    std::vector<std::uint64_t> keys_;
    std::vector<Value> values_;
    std::size_t used_ = 0;  // slots that are not free (taken or gone)
};

// Turns the edge between two triangles round wherever that makes them less
// thin (Lawson's flips towards a Delaunay triangulation), measured on the
// grid hx by hy. Edges with one triangle, which are the loops, stay.
void flipEdges(Mesh2& mesh, double hx, double hy) {
    const auto X = [&](int k) { return mesh.points[static_cast<std::size_t>(k)].x / hx; };
    const auto Y = [&](int k) { return mesh.points[static_cast<std::size_t>(k)].y / hy; };
    const auto turn = [&](int a, int b, int c) {
        return (X(b) - X(a)) * (Y(c) - Y(a)) - (Y(b) - Y(a)) * (X(c) - X(a));
    };
    // Whether d is inside the circle through a, b, c (anticlockwise).
    const auto inCircle = [&](int a, int b, int c, int d) {
        const double ax = X(a) - X(d), ay = Y(a) - Y(d), bx = X(b) - X(d), by = Y(b) - Y(d);
        const double cx = X(c) - X(d), cy = Y(c) - Y(d);
        const double det = (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) +
                           (cx * cx + cy * cy) * (ax * by - bx * ay);
        const double size = (ax * ax + ay * ay) + (bx * bx + by * by) + (cx * cx + cy * cy);
        return det > 1e-10 * size * size;
    };
    // Every edge with the triangles on it; then edge after edge is looked
    // at, and after a flip the four edges round it again.
    struct Sides {
        int count = 0;
        int tri[2] = {-1, -1};
    };
    const auto key = [](int a, int b) { return EdgeTable<Sides>::key(a, b); };
    EdgeTable<Sides> edges(mesh.triangles.size() * 3);
    std::vector<std::pair<int, int>> waiting;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        for (std::size_t e = 0; e < 3; ++e) {
            const int a = mesh.triangles[t][e], b = mesh.triangles[t][(e + 1) % 3];
            Sides& sides = edges[key(a, b)];
            if (sides.count < 2) sides.tri[sides.count] = static_cast<int>(t);
            if (++sides.count == 2) waiting.emplace_back(a, b);
        }
    }
    // The corner of a triangle from which it runs to `to` next, or -1.
    const auto cornerOf = [&](int t, int from, int to) {
        const std::array<int, 3>& tri = mesh.triangles[static_cast<std::size_t>(t)];
        for (int e = 0; e < 3; ++e) {
            if (tri[static_cast<std::size_t>(e)] == from && tri[static_cast<std::size_t>((e + 1) % 3)] == to) return e;
        }
        return -1;
    };
    const auto moved = [&](int a, int b, int from, int to) {  // the edge a-b now belongs to `to`
        Sides* const found = edges.find(key(a, b));
        if (!found) return;
        for (int& t : found->tri) {
            if (t == from) {
                t = to;
                return;
            }
        }
    };
    std::size_t budget = 64 * mesh.triangles.size() + 1024;  // against going round in circles
    while (!waiting.empty() && budget > 0) {
        const std::pair<int, int> edge = waiting.back();
        waiting.pop_back();
        const Sides* const found = edges.find(key(edge.first, edge.second));
        if (!found || found->count != 2) continue;  // gone, a rim, or not a clean edge
        int p = found->tri[0], q = found->tri[1];
        int a = edge.first, b = edge.second;
        int cp = cornerOf(p, a, b);
        if (cp < 0) {
            std::swap(p, q);
            cp = cornerOf(p, a, b);
        }
        const int cq = cp < 0 ? -1 : cornerOf(q, b, a);
        if (cp < 0 || cq < 0) continue;  // not facing each other
        std::array<int, 3>& t1 = mesh.triangles[static_cast<std::size_t>(p)];
        std::array<int, 3>& t2 = mesh.triangles[static_cast<std::size_t>(q)];
        const int c = t1[static_cast<std::size_t>((cp + 2) % 3)];
        const int d = t2[static_cast<std::size_t>((cq + 2) % 3)];
        if (c == d) continue;
        if (turn(a, d, c) <= 1e-12 || turn(d, b, c) <= 1e-12) continue;      // not a convex four
        const bool flat = turn(a, b, c) <= 1e-12 || turn(b, a, d) <= 1e-12;  // a triangle without area
        if (!flat && !inCircle(a, b, c, d)) continue;
        if (edges.find(key(c, d))) continue;  // the other diagonal is there already
        t1 = {a, d, c};
        t2 = {d, b, c};
        edges.erase(key(a, b));
        Sides between;
        between.count = 2;
        between.tri[0] = p;
        between.tri[1] = q;
        edges[key(c, d)] = between;
        moved(a, d, q, p);
        moved(b, c, p, q);
        waiting.emplace_back(a, d);
        waiting.emplace_back(d, b);
        waiting.emplace_back(b, c);
        waiting.emplace_back(c, a);
        --budget;
    }
}

// Splits every edge that is long for the grid (hx by hy) in the middle: the
// same edge is split the same way in both triangles that share it, so the
// mesh stays in one piece. Says whether there was any.
bool splitLong(Mesh2& mesh, double hx, double hy, bool keepRim) {
    // The rim: edges with a triangle on one side only. Kept whole when the
    // neighbours of the piece have to meet it point for point.
    EdgeTable<int> uses(keepRim ? mesh.triangles.size() * 3 : 0);
    if (keepRim) {
        for (const std::array<int, 3>& t : mesh.triangles) {
            for (std::size_t e = 0; e < 3; ++e) uses[EdgeTable<int>::key(t[e], t[(e + 1) % 3])] += 1;
        }
    }
    const auto onRim = [&](int a, int b) {
        if (!keepRim) return false;
        const int* const count = uses.find(EdgeTable<int>::key(a, b));
        return count && *count == 1;
    };
    const auto isLong = [&](int a, int b) {
        const P2& A = mesh.points[static_cast<std::size_t>(a)];
        const P2& B = mesh.points[static_cast<std::size_t>(b)];
        const double x = (B.x - A.x) / hx, y = (B.y - A.y) / hy;
        return x * x + y * y > 1.0;
    };
    EdgeTable<int> middles(mesh.triangles.size());
    bool any = false;
    const auto middle = [&](int a, int b) {
        const std::uint64_t key = EdgeTable<int>::key(a, b);
        if (const int* const found = middles.find(key)) return *found;
        const P2 A = mesh.points[static_cast<std::size_t>(a)];
        const P2 B = mesh.points[static_cast<std::size_t>(b)];
        mesh.points.push_back({0.5 * (A.x + B.x), 0.5 * (A.y + B.y)});
        any = true;
        return middles[key] = static_cast<int>(mesh.points.size()) - 1;
    };
    // First which edges: only the longest side of a triangle, and only when
    // it is long (halving the others as well would keep thin triangles thin).
    for (const std::array<int, 3>& t : mesh.triangles) {
        int longest = 0;
        double most = -1.0, rimMost = 0.0;
        for (int e = 0; e < 3; ++e) {
            const P2& A = mesh.points[static_cast<std::size_t>(t[static_cast<std::size_t>(e)])];
            const P2& B = mesh.points[static_cast<std::size_t>(t[static_cast<std::size_t>((e + 1) % 3)])];
            const double x = (B.x - A.x) / hx, y = (B.y - A.y) / hy;
            if (onRim(t[static_cast<std::size_t>(e)], t[static_cast<std::size_t>((e + 1) % 3)])) {
                rimMost = std::max(rimMost, x * x + y * y);
                continue;
            }
            if (x * x + y * y > most) {
                most = x * x + y * y;
                longest = e;
            }
        }
        // Next to a stretch of rim that stays whole, nothing finer than
        // that stretch: halving the other sides would only press the
        // triangle flat against it.
        if (most < 0.0 || most <= rimMost) continue;
        const int a = t[static_cast<std::size_t>(longest)];
        const int b = t[static_cast<std::size_t>((longest + 1) % 3)];
        if (isLong(a, b)) middle(a, b);
    }
    if (!any) return false;
    // Then every triangle, with whatever its neighbours chose as well.
    std::vector<std::array<int, 3>> next;
    for (const std::array<int, 3>& t : mesh.triangles) {
        int mid[3];
        int count = 0;
        for (int e = 0; e < 3; ++e) {
            const int a = t[static_cast<std::size_t>(e)];
            const int b = t[static_cast<std::size_t>((e + 1) % 3)];
            const int* const found = middles.find(EdgeTable<int>::key(a, b));
            mid[e] = found ? *found : -1;
            count += mid[e] >= 0;
        }
        if (count == 0) {
            next.push_back(t);
            continue;
        }
        if (count == 3) {
            next.push_back({t[0], mid[0], mid[2]});
            next.push_back({mid[0], t[1], mid[1]});
            next.push_back({mid[2], mid[1], t[2]});
            next.push_back({mid[0], mid[1], mid[2]});
            continue;
        }
        // Turn the triangle so that its first edge is one that is split.
        int r = 0;
        while (mid[r] < 0) ++r;
        const int a = t[static_cast<std::size_t>(r)], b = t[static_cast<std::size_t>((r + 1) % 3)];
        const int c = t[static_cast<std::size_t>((r + 2) % 3)];
        const int mab = mid[r], mbc = mid[(r + 1) % 3], mca = mid[(r + 2) % 3];
        if (count == 1) {
            next.push_back({a, mab, c});
            next.push_back({mab, b, c});
        } else if (mbc >= 0) {
            next.push_back({a, mab, c});
            next.push_back({mab, mbc, c});
            next.push_back({mab, b, mbc});
        } else {
            next.push_back({a, mab, mca});
            next.push_back({mab, c, mca});
            next.push_back({mab, b, c});
        }
    }
    mesh.triangles = std::move(next);
    return true;
}

Mesh2 triangulate(const Ring& outer, const std::vector<Ring>& holes, double hx, double hy, bool keepRim) {
    Ring ring = outer;
    std::vector<Ring> order = holes;
    const auto rightmost = [](const Ring& r) {
        double x = -1e300;
        for (const P2& p : r) x = std::max(x, p.x);
        return x;
    };
    std::sort(order.begin(), order.end(),
              [&](const Ring& a, const Ring& b) { return rightmost(a) > rightmost(b); });
    for (const Ring& hole : order) bridge(ring, hole);
    Mesh2 mesh;
    clipEars(ring, mesh);
    // The triangles must cover the face and no more: a bridge gone astray
    // or a ring that crosses itself would show here, and a wrong mesh would
    // give wrong areas and volumes without a word.
    double want = signedArea(outer), covered = 0.0;
    for (const Ring& hole : holes) want += signedArea(hole);
    for (const std::array<int, 3>& t : mesh.triangles) {
        covered += 0.5 * std::abs(cross(mesh.points[static_cast<std::size_t>(t[0])], mesh.points[static_cast<std::size_t>(t[1])],
                                        mesh.points[static_cast<std::size_t>(t[2])]));
    }
    if (std::abs(covered - want) > 1e-6 * std::max(want, 1e-12)) {
        cannot("nurbs: a trimmed face could not be cut into triangles (its loops cross each other or themselves)");
    }
    weld(mesh);
    for (int pass = 0; pass < 40; ++pass) {
        flipEdges(mesh, hx, hy);
        if (!splitLong(mesh, hx, hy, keepRim)) break;
    }
    return mesh;
}

void checkPiece(const TrimmedSurface& piece, const char* who) {
    piece.surface.validate();
    if (piece.outer.size() < 3) bad(std::string(who) + ": the outer loop needs at least three points");
    for (const UvPath& hole : piece.holes) {
        if (hole.size() < 3) bad(std::string(who) + ": a hole needs at least three points");
    }
}

Mesh2 meshOf(const TrimmedSurface& piece, int perSpanU, int perSpanV, const char* who, bool keepRim = false) {
    checkPiece(piece, who);
    if (perSpanU < 1 || perSpanV < 1) bad(std::string(who) + ": at least one cell for each span");
    const Frame frame = frameOf(piece.surface);
    Ring outer = toRing(frame, piece.outer);
    if (outer.size() < 3) bad(std::string(who) + ": the outer loop has no area");
    if (signedArea(outer) < 0.0) std::reverse(outer.begin(), outer.end());
    std::vector<Ring> holes;
    for (const UvPath& path : piece.holes) {
        Ring hole = toRing(frame, path);
        if (hole.size() < 3) continue;
        if (signedArea(hole) > 0.0) std::reverse(hole.begin(), hole.end());
        holes.push_back(std::move(hole));
    }
    return triangulate(outer, holes, 1.0 / (piece.surface.spansU() * perSpanU),
                       1.0 / (piece.surface.spansV() * perSpanV), keepRim);
}

// How finely each span is cut up to integrate over a surface: eight cells
// for a surface of few spans, fewer when there are many spans anyway.
int cellsFor(int spans) { return std::clamp((32 + spans - 1) / std::max(spans, 1), 2, 8); }

// Whether a step along an intersection curve goes over the seam of a
// closed surface: the parameters jump more than half way across while the
// points stay together. A long step is not enough to tell: two flat faces
// meet in a straight line that is given by its two ends, a whole face
// apart. Over a seam the surface half way between the parameters is on its
// far side; along a straight line it is half way between the points.
bool overSeam(const Surface& surface, const Frame& frame, const std::pair<double, double>& uvA,
              const std::pair<double, double>& uvB, const Vec3& a, const Vec3& b) {
    const P2 p = frame.toUnit(uvA), q = frame.toUnit(uvB);
    if (std::max(std::abs(p.x - q.x), std::abs(p.y - q.y)) <= 0.5) return false;
    const Vec3 between = surface.at(0.5 * (uvA.first + uvB.first), 0.5 * (uvA.second + uvB.second));
    return (between - (a + b) * 0.5).length() > 0.25 * (b - a).length();
}

// Splits what an intersection gives (points with parameters on one
// surface) into runs that stay together in the parameters: a curve over a
// seam comes as two points at one place, and is broken between them.
void pathsOf(const Surface& surface, const std::vector<Vec3>& points, const UvPath& uv, bool closed,
             std::vector<UvPath>& paths) {
    const std::size_t n = points.size();
    if (n < 2 || uv.size() != n) return;
    const Frame frame = frameOf(surface);
    double size = 0.0;
    for (const Vec3& p : points) size = std::max(size, (p - points.front()).length());
    const auto breaks = [&](std::size_t i, std::size_t j) {
        const P2 a = frame.toUnit(uv[i]);
        const P2 b = frame.toUnit(uv[j]);
        const double jump = std::max(std::abs(a.x - b.x), std::abs(a.y - b.y));
        return overSeam(surface, frame, uv[i], uv[j], points[i], points[j]) ||
               ((points[i] - points[j]).length() <= 1e-9 * size && jump > 1e-6);
    };
    std::vector<std::size_t> after;  // a new run starts after these points
    for (std::size_t i = 0; i + 1 < n; ++i) {
        if (breaks(i, i + 1)) after.push_back(i);
    }
    const bool wraps = closed && breaks(n - 1, 0);
    if (after.empty()) {
        UvPath path = uv;
        if (closed && !wraps) path.push_back(uv[0]);  // closed in the parameters too
        paths.push_back(std::move(path));
        return;
    }
    // Runs between the breaks; the one over the end of the list goes on at
    // its beginning when the curve is closed without a break there.
    std::vector<UvPath> runs;
    std::size_t from = 0;
    for (const std::size_t last : after) {
        runs.emplace_back(uv.begin() + static_cast<std::ptrdiff_t>(from),
                          uv.begin() + static_cast<std::ptrdiff_t>(last) + 1);
        from = last + 1;
    }
    UvPath tail(uv.begin() + static_cast<std::ptrdiff_t>(from), uv.end());
    if (closed && !wraps) {
        tail.insert(tail.end(), runs.front().begin(), runs.front().end());
        runs.front() = std::move(tail);
    } else {
        runs.push_back(std::move(tail));
    }
    for (UvPath& run : runs) {
        if (run.size() >= 2) paths.push_back(std::move(run));
    }
}

// The cuts that divide: closed ones, and open ones from border to border.
std::vector<UvPath> dividing(const Surface& surface, const std::vector<UvPath>& paths) {
    const Frame frame = frameOf(surface);
    std::vector<UvPath> cuts;
    for (const UvPath& path : paths) {
        const P2 a = frame.toUnit(path.front());
        const P2 b = frame.toUnit(path.back());
        const bool closed =
            path.size() > 3 && std::abs(a.x - b.x) <= kOnBorder && std::abs(a.y - b.y) <= kOnBorder;
        if (closed || (roundBorder(a) >= 0.0 && roundBorder(b) >= 0.0)) cuts.push_back(path);
    }
    return cuts;
}

}  // namespace

bool TrimmedSurface::contains(double u, double v) const {
    checkPiece(*this, "nurbs::TrimmedSurface::contains");
    const Frame frame = frameOf(surface);
    const P2 p = frame.toUnit({u, v});
    if (!inside(toRing(frame, outer), p)) return false;
    for (const UvPath& hole : holes) {
        if (inside(toRing(frame, hole), p)) return false;
    }
    return true;
}

std::vector<Vec3> TrimmedSurface::outline(int loop) const {
    checkPiece(*this, "nurbs::TrimmedSurface::outline");
    if (loop < 0 || loop > static_cast<int>(holes.size())) {
        bad("nurbs::TrimmedSurface::outline: there is no such loop");
    }
    std::vector<Vec3> points;
    for (const std::pair<double, double>& uv : loop == 0 ? outer : holes[static_cast<std::size_t>(loop) - 1]) {
        points.push_back(surface.at(uv.first, uv.second));
    }
    return points;
}

double TrimmedSurface::area() const {
    const Mesh2 mesh = meshOf(*this, cellsFor(surface.spansU()), cellsFor(surface.spansV()), "nurbs::TrimmedSurface::area");
    const Frame frame = frameOf(surface);
    // Six points a triangle, exact for polynomials up to degree four.
    static const double kRule[6][3] = {
        {0.816847572980459, 0.091576213509771, 0.109951743655322},
        {0.091576213509771, 0.816847572980459, 0.109951743655322},
        {0.091576213509771, 0.091576213509771, 0.109951743655322},
        {0.108103018168070, 0.445948490915965, 0.223381589678011},
        {0.445948490915965, 0.108103018168070, 0.223381589678011},
        {0.445948490915965, 0.445948490915965, 0.223381589678011},
    };
    double sum = 0.0;
    for (const std::array<int, 3>& t : mesh.triangles) {
        const P2& a = mesh.points[static_cast<std::size_t>(t[0])];
        const P2& b = mesh.points[static_cast<std::size_t>(t[1])];
        const P2& c = mesh.points[static_cast<std::size_t>(t[2])];
        const double flat = std::abs(cross(a, b, c)) * frame.du * frame.dv;  // twice the area
        for (const double* rule : kRule) {
            const double w = 1.0 - rule[0] - rule[1];
            const std::pair<double, double> uv = frame.fromUnit(
                {rule[0] * a.x + rule[1] * b.x + w * c.x, rule[0] * a.y + rule[1] * b.y + w * c.y});
            const SurfacePoint e = surface.evaluate(uv.first, uv.second);
            sum += 0.5 * rule[2] * flat * cad::cross(e.du, e.dv).length();
        }
    }
    return sum;
}

TriMesh TrimmedSurface::tessellate(int perSpanU, int perSpanV) const {
    const Mesh2 mesh = meshOf(*this, perSpanU, perSpanV, "nurbs::TrimmedSurface::tessellate");
    const Frame frame = frameOf(surface);
    TriMesh out;
    std::vector<int> index(mesh.points.size(), -1);
    for (const std::array<int, 3>& t : mesh.triangles) {
        std::array<std::uint32_t, 3> corners{};
        for (std::size_t k = 0; k < 3; ++k) {
            int& known = index[static_cast<std::size_t>(t[k])];
            if (known < 0) {
                const std::pair<double, double> uv = frame.fromUnit(mesh.points[static_cast<std::size_t>(t[k])]);
                known = static_cast<int>(out.vertices.size());
                out.vertices.push_back(surface.at(uv.first, uv.second));
            }
            corners[k] = static_cast<std::uint32_t>(known);
        }
        out.triangles.push_back(corners);
    }
    return out;
}

std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<UvPath>& cuts) {
    surface.validate();
    const Frame frame = frameOf(surface);

    // Closed cuts are rings of their own; open ones hang between two points
    // of the border.
    struct Open {
        Ring points;
        double from, to;  // where the ends are, going round the border
    };
    std::vector<Open> open;
    std::vector<Ring> closed;
    for (const UvPath& cut : cuts) {
        if (cut.size() < 2) bad("nurbs::split: a cut needs at least two points");
        Ring ring;
        for (const std::pair<double, double>& uv : cut) {
            const P2 p = frame.toUnit(uv);
            if (p.x < -kOnBorder || p.x > 1.0 + kOnBorder || p.y < -kOnBorder || p.y > 1.0 + kOnBorder) {
                bad("nurbs::split: a cut leaves the surface");
            }
            if (ring.empty() || !samePoint(ring.back(), p)) ring.push_back(p);
        }
        if (ring.size() < 2) bad("nurbs::split: a cut has no length");
        const P2 a = ring.front();
        const P2 b = ring.back();
        if (ring.size() > 3 && std::abs(a.x - b.x) <= kOnBorder && std::abs(a.y - b.y) <= kOnBorder) {
            ring.pop_back();
            closed.push_back(std::move(ring));
            continue;
        }
        const double from = roundBorder(a);
        const double to = roundBorder(b);
        if (from < 0.0 || to < 0.0) {
            cannot("nurbs::split: a cut ends inside the surface, so it does not divide it");
        }
        ring.front() = onBorder(from);
        ring.back() = onBorder(to);
        open.push_back({std::move(ring), from, to});
    }

    // The stops round the border: its four corners and the ends of the cuts.
    struct Stop {
        double s;
        int cut;     // -1 for a corner
        bool start;  // which end of the cut
    };
    std::vector<Stop> stops;
    for (int c = 0; c < 4; ++c) stops.push_back({static_cast<double>(c), -1, false});
    for (std::size_t c = 0; c < open.size(); ++c) {
        stops.push_back({open[c].from, static_cast<int>(c), true});
        stops.push_back({open[c].to, static_cast<int>(c), false});
    }
    std::stable_sort(stops.begin(), stops.end(), [](const Stop& a, const Stop& b) { return a.s < b.s; });
    const auto stopOf = [&](int cut, bool start) {
        for (std::size_t k = 0; k < stops.size(); ++k) {
            if (stops[k].cut == cut && stops[k].start == start) return k;
        }
        return stops.size();
    };

    // Go round each piece with the piece on the left: along the border to
    // the next stop; at the end of a cut turn into the surface along it, and
    // at its other end go on along the border.
    std::vector<Ring> rings;
    std::vector<char> walked(stops.size(), 0);  // the stretch of border after each stop
    for (std::size_t first = 0; first < stops.size(); ++first) {
        if (walked[first]) continue;
        Ring ring;
        std::size_t at = first;
        for (std::size_t guard = 0; guard <= 2 * stops.size() + 4; ++guard) {
            walked[at] = 1;
            ring.push_back(onBorder(stops[at].s));
            std::size_t to = (at + 1) % stops.size();
            if (stops[to].cut >= 0) {
                const Open& cut = open[static_cast<std::size_t>(stops[to].cut)];
                if (stops[to].start) {
                    ring.insert(ring.end(), cut.points.begin(), cut.points.end() - 1);
                } else {
                    ring.insert(ring.end(), cut.points.rbegin(), cut.points.rend() - 1);
                }
                to = stopOf(stops[to].cut, !stops[to].start);
            }
            at = to;
            if (at == first) break;
        }
        tidy(ring);
        if (ring.size() >= 3 && std::abs(signedArea(ring)) > 1e-14) rings.push_back(std::move(ring));
    }

    // A closed cut is the outer loop of the piece inside it and a hole of
    // the piece round it: the smallest ring that holds it.
    const std::size_t pieces = rings.size();
    for (Ring& ring : closed) {
        tidy(ring);
        if (ring.size() < 3) continue;
        if (signedArea(ring) < 0.0) std::reverse(ring.begin(), ring.end());
        rings.push_back(std::move(ring));
    }
    std::vector<std::vector<Ring>> holes(rings.size());
    for (std::size_t k = pieces; k < rings.size(); ++k) {
        std::size_t parent = rings.size();
        double smallest = 1e300;
        for (std::size_t other = 0; other < rings.size(); ++other) {
            if (other == k || !inside(rings[other], rings[k].front())) continue;
            const double area = std::abs(signedArea(rings[other]));
            if (area < smallest) {
                smallest = area;
                parent = other;
            }
        }
        if (parent == rings.size()) continue;
        holes[parent].emplace_back(rings[k].rbegin(), rings[k].rend());
    }

    std::vector<TrimmedSurface> out;
    for (std::size_t k = 0; k < rings.size(); ++k) {
        TrimmedSurface piece;
        piece.surface = surface;
        piece.outer = toPath(frame, rings[k]);
        for (const Ring& hole : holes[k]) piece.holes.push_back(toPath(frame, hole));
        out.push_back(std::move(piece));
    }
    return out;
}

std::vector<UvPath> cutsOf(const Surface& surface, const std::vector<IntersectionCurve>& curves, bool first) {
    std::vector<UvPath> paths;
    for (const IntersectionCurve& curve : curves) {
        pathsOf(surface, curve.points, first ? curve.uvA : curve.uvB, curve.closed, paths);
    }
    return paths;
}

std::vector<UvPath> cutsOf(const Surface& surface, const std::vector<Section>& sections) {
    std::vector<UvPath> paths;
    for (const Section& section : sections) pathsOf(surface, section.points, section.uv, section.closed, paths);
    return paths;
}

std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<IntersectionCurve>& curves,
                                  bool first) {
    return split(surface, dividing(surface, cutsOf(surface, curves, first)));
}

std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<Section>& sections) {
    return split(surface, dividing(surface, cutsOf(surface, sections)));
}

// ---- shells

namespace {

UvPath& loopOf(TrimmedSurface& face, std::size_t loop) { return loop == 0 ? face.outer : face.holes[loop - 1]; }

// More points on a loop wherever the surface bends away from the straight
// line between two of them by more than `chord`, and wherever two of them
// are further apart than the triangles of the mesh the face is measured
// with (eight to the span, fewer where there are many spans): the
// triangles next to the rim can be no finer than the rim.
void densify(const Surface& surface, UvPath& path, double chord) {
    const double hu = (surface.lastU() - surface.firstU()) / (surface.spansU() * static_cast<double>(cellsFor(surface.spansU())));
    const double hv = (surface.lastV() - surface.firstV()) / (surface.spansV() * static_cast<double>(cellsFor(surface.spansV())));
    UvPath out;
    const auto mix = [](const std::pair<double, double>& a, const std::pair<double, double>& b, double t) {
        return std::pair<double, double>{a.first + (b.first - a.first) * t, a.second + (b.second - a.second) * t};
    };
    const auto between = [&](const auto& self, const std::pair<double, double>& a, const std::pair<double, double>& b,
                             int depth) -> void {
        if (depth >= 12) return;
        const Vec3 pa = surface.at(a.first, a.second), pb = surface.at(b.first, b.second);
        double sag = 0.0;
        for (const double t : {0.25, 0.5, 0.75}) {
            const std::pair<double, double> m = mix(a, b, t);
            sag = std::max(sag, (surface.at(m.first, m.second) - (pa + (pb - pa) * t)).length());
        }
        if (sag <= chord && std::hypot((b.first - a.first) / hu, (b.second - a.second) / hv) <= 1.0) return;
        const std::pair<double, double> m = mix(a, b, 0.5);
        self(self, a, m, depth + 1);
        out.push_back(m);
        self(self, m, b, depth + 1);
    };
    for (std::size_t i = 0; i < path.size(); ++i) {
        out.push_back(path[i]);
        between(between, path[i], path[(i + 1) % path.size()], 0);
    }
    path = std::move(out);
}

struct Box3 {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    void add(const Vec3& p) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    bool meets(const Box3& o, double slack) const {
        return low.x <= o.high.x + slack && o.low.x <= high.x + slack && low.y <= o.high.y + slack &&
               o.low.y <= high.y + slack && low.z <= o.high.z + slack && o.low.z <= high.z + slack;
    }
};

// Points within the tolerance of each other become one.
struct Welder {
    explicit Welder(double tolerance) : tolerance_(tolerance) {}

    // With points known beforehand: those are sorted into groups first,
    // two in one group whenever a chain of them, each within the tolerance
    // of the next, leads from one to the other. Whoever asks about one of
    // them later gets its group, whatever order the asking comes in: one
    // at a time, a point could be taken for its neighbour by one face and
    // not by another. A group stops growing at six times the tolerance
    // across, though: the points of a loop drawn finer than the tolerance are a
    // chain from end to end, and the loop is not a point.
    Welder(double tolerance, const std::vector<Vec3>& seeds) : tolerance_(tolerance) {
        std::vector<std::uint32_t> parent(seeds.size());
        for (std::size_t i = 0; i < seeds.size(); ++i) parent[i] = static_cast<std::uint32_t>(i);
        std::vector<Vec3> low = seeds, high = seeds;  // the box round each group, kept at its root
        const auto joined = [&](std::uint32_t a, std::uint32_t b) {
            const Vec3 lo{std::min(low[a].x, low[b].x), std::min(low[a].y, low[b].y), std::min(low[a].z, low[b].z)};
            const Vec3 hi{std::max(high[a].x, high[b].x), std::max(high[a].y, high[b].y), std::max(high[a].z, high[b].z)};
            return std::pair{lo, hi};
        };
        const auto root = [&](std::uint32_t i) {
            while (parent[i] != i) i = parent[i] = parent[parent[i]];
            return i;
        };
        std::map<std::array<long long, 3>, std::vector<std::uint32_t>> cells;
        for (std::size_t i = 0; i < seeds.size(); ++i) {
            const Vec3& p = seeds[i];
            const long long cx = cell(p.x), cy = cell(p.y), cz = cell(p.z);
            for (long long dx = -1; dx <= 1; ++dx) {
                for (long long dy = -1; dy <= 1; ++dy) {
                    for (long long dz = -1; dz <= 1; ++dz) {
                        const auto found = cells.find({cx + dx, cy + dy, cz + dz});
                        if (found == cells.end()) continue;
                        for (const std::uint32_t k : found->second) {
                            if ((seeds[k] - p).length() > tolerance_) continue;
                            const std::uint32_t mine = root(static_cast<std::uint32_t>(i)), theirs = root(k);
                            if (mine == theirs) continue;
                            const std::pair<Vec3, Vec3> box = joined(mine, theirs);
                            if ((box.second - box.first).length() > 6.0 * tolerance_) continue;
                            parent[mine] = theirs;
                            low[theirs] = box.first;
                            high[theirs] = box.second;
                        }
                    }
                }
            }
            cells[{cx, cy, cz}].push_back(static_cast<std::uint32_t>(i));
        }
        std::vector<std::uint32_t> group(seeds.size(), UINT32_MAX);
        for (std::size_t i = 0; i < seeds.size(); ++i) {
            const std::uint32_t r = root(static_cast<std::uint32_t>(i));
            if (group[r] == UINT32_MAX) {
                group[r] = static_cast<std::uint32_t>(points.size());
                points.push_back(seeds[r]);
            }
            seeds_.push_back(seeds[i]);
            seedGroup_.push_back(group[r]);
            seedCells_[{cell(seeds[i].x), cell(seeds[i].y), cell(seeds[i].z)}].push_back(static_cast<std::uint32_t>(i));
        }
    }

    std::uint32_t add(const Vec3& p) {
        const long long cx = cell(p.x), cy = cell(p.y), cz = cell(p.z);
        if (!seeds_.empty()) {
            double least = tolerance_;
            std::uint32_t best = UINT32_MAX;
            for (long long dx = -1; dx <= 1; ++dx) {
                for (long long dy = -1; dy <= 1; ++dy) {
                    for (long long dz = -1; dz <= 1; ++dz) {
                        const auto found = seedCells_.find({cx + dx, cy + dy, cz + dz});
                        if (found == seedCells_.end()) continue;
                        for (const std::uint32_t k : found->second) {
                            const double distance = (seeds_[k] - p).length();
                            if (distance <= least) {
                                least = distance;
                                best = seedGroup_[k];
                            }
                        }
                    }
                }
            }
            if (best != UINT32_MAX) return best;
        }
        for (long long dx = -1; dx <= 1; ++dx) {
            for (long long dy = -1; dy <= 1; ++dy) {
                for (long long dz = -1; dz <= 1; ++dz) {
                    const auto found = cells_.find({cx + dx, cy + dy, cz + dz});
                    if (found == cells_.end()) continue;
                    for (const std::uint32_t k : found->second) {
                        if ((points[k] - p).length() <= tolerance_) return k;
                    }
                }
            }
        }
        points.push_back(p);
        cells_[{cx, cy, cz}].push_back(static_cast<std::uint32_t>(points.size() - 1));
        return static_cast<std::uint32_t>(points.size() - 1);
    }

    // A point that stays itself whatever comes near it.
    std::uint32_t alone(const Vec3& p) {
        points.push_back(p);
        return static_cast<std::uint32_t>(points.size() - 1);
    }

    std::vector<Vec3> points;

private:
    long long cell(double x) const { return static_cast<long long>(std::floor(x / tolerance_)); }
    double tolerance_;
    std::map<std::array<long long, 3>, std::vector<std::uint32_t>> cells_;
    std::vector<Vec3> seeds_;
    std::vector<std::uint32_t> seedGroup_;
    std::map<std::array<long long, 3>, std::vector<std::uint32_t>> seedCells_;
};

// Every point of every loop of some faces.
std::vector<Vec3> loopPoints(const std::vector<TrimmedSurface>& faces) {
    std::vector<Vec3> points;
    for (const TrimmedSurface& face : faces) {
        for (std::size_t loop = 0; loop <= face.holes.size(); ++loop) {
            for (const std::pair<double, double>& uv : loop == 0 ? face.outer : face.holes[loop - 1]) {
                points.push_back(face.surface.at(uv.first, uv.second));
            }
        }
    }
    return points;
}

// The triangles of all the faces as one mesh, with the rims of the faces
// left as they are so that neighbours meet point for point; each triangle
// with the face it comes from. Faces are turned as `reversed` says.
TriMesh assemble(const std::vector<TrimmedSurface>& faces, const std::vector<char>& reversed, double tolerance,
                 int perSpanU, int perSpanV, std::vector<std::size_t>* faceOf) {
    Welder welder(tolerance, loopPoints(faces));
    TriMesh mesh;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        const Mesh2 flat = meshOf(faces[f], perSpanU, perSpanV, "nurbs::Shell::tessellate", true);
        const Frame frame = frameOf(faces[f].surface);
        std::vector<std::uint32_t> index(flat.points.size(), UINT32_MAX);
        // Only what lies on the rim of a face meets other faces; points
        // inside it stay apart however close they come (near a pole, say).
        std::map<std::pair<int, int>, int> uses;
        for (const std::array<int, 3>& t : flat.triangles) {
            for (std::size_t k = 0; k < 3; ++k) {
                const int a = t[k], b = t[(k + 1) % 3];
                ++uses[{std::min(a, b), std::max(a, b)}];
            }
        }
        std::vector<char> onRim(flat.points.size(), 0);
        for (const auto& use : uses) {
            if (use.second == 1) onRim[static_cast<std::size_t>(use.first.first)] = onRim[static_cast<std::size_t>(use.first.second)] = 1;
        }
        for (const std::array<int, 3>& t : flat.triangles) {
            std::array<std::uint32_t, 3> corners{};
            for (std::size_t k = 0; k < 3; ++k) {
                std::uint32_t& known = index[static_cast<std::size_t>(t[k])];
                if (known == UINT32_MAX) {
                    const std::pair<double, double> uv = frame.fromUnit(flat.points[static_cast<std::size_t>(t[k])]);
                    const Vec3 p = faces[f].surface.at(uv.first, uv.second);
                    known = onRim[static_cast<std::size_t>(t[k])] ? welder.add(p) : welder.alone(p);
                }
                corners[k] = known;
            }
            if (corners[0] == corners[1] || corners[1] == corners[2] || corners[2] == corners[0]) continue;
            if (reversed[f]) std::swap(corners[1], corners[2]);
            mesh.triangles.push_back(corners);
            if (faceOf) faceOf->push_back(f);
        }
    }
    mesh.vertices = std::move(welder.points);
    // Two triangles on the same three points, facing opposite ways, hold
    // nothing between them: where an edge of a surface shrinks to a point
    // (the pole of a sphere), the strips on both sides of its seam fold
    // onto each other like that. Both go.
    const auto sorted = [](std::array<std::uint32_t, 3> t) {
        std::sort(t.begin(), t.end());
        return t;
    };
    const auto even = [](const std::array<std::uint32_t, 3>& t) {  // an even turn of its sorted order?
        int swaps = 0;
        std::array<std::uint32_t, 3> c = t;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j + 1 < 3 - i; ++j) {
                if (c[static_cast<std::size_t>(j)] > c[static_cast<std::size_t>(j + 1)]) {
                    std::swap(c[static_cast<std::size_t>(j)], c[static_cast<std::size_t>(j + 1)]);
                    ++swaps;
                }
            }
        }
        return swaps % 2 == 0;
    };
    std::map<std::array<std::uint32_t, 3>, std::vector<std::size_t>> same;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) same[sorted(mesh.triangles[t])].push_back(t);
    std::vector<char> gone(mesh.triangles.size(), 0);
    for (const auto& group : same) {
        std::vector<std::size_t> one, other;
        for (const std::size_t t : group.second) (even(mesh.triangles[t]) ? one : other).push_back(t);
        for (std::size_t k = 0; k < std::min(one.size(), other.size()); ++k) gone[one[k]] = gone[other[k]] = 1;
    }
    std::vector<std::array<std::uint32_t, 3>> kept;
    std::vector<std::size_t> keptFace;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        if (gone[t]) continue;
        kept.push_back(mesh.triangles[t]);
        if (faceOf) keptFace.push_back((*faceOf)[t]);
    }
    mesh.triangles = std::move(kept);
    if (faceOf) *faceOf = std::move(keptFace);
    return mesh;
}

}  // namespace

TrimmedSurface trimmed(const Surface& surface) {
    surface.validate();
    TrimmedSurface whole;
    whole.surface = surface;
    whole.outer = {{surface.firstU(), surface.firstV()},
                   {surface.lastU(), surface.firstV()},
                   {surface.lastU(), surface.lastV()},
                   {surface.firstU(), surface.lastV()}};
    return whole;
}

Shell sew(std::vector<TrimmedSurface> faces, double tolerance, bool refine) {
    if (faces.empty()) bad("nurbs::sew: nothing to sew");
    if (tolerance < 0.0) bad("nurbs::sew: the tolerance cannot be negative");
    for (const TrimmedSurface& face : faces) checkPiece(face, "nurbs::sew");
    // The size of what is being sewn, from the corners of the loops.
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (TrimmedSurface& face : faces) {
        for (std::size_t loop = 0; loop <= face.holes.size(); ++loop) {
            for (const std::pair<double, double>& uv : loopOf(face, loop)) {
                const Vec3 p = face.surface.at(uv.first, uv.second);
                low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
                high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
            }
        }
    }
    Shell shell;
    shell.tolerance = tolerance > 0.0 ? tolerance : 1e-4 * (high - low).length();
    if (!(shell.tolerance > 0.0)) bad("nurbs::sew: the faces have no size");

    // Loops fine enough to follow the edges, then on every stretch of a
    // loop the points that other loops have there: after that, two faces
    // that share an edge have the same points along it.
    struct Corner {
        Vec3 p;
        std::size_t face, loop, at;
    };
    for (TrimmedSurface& face : faces) {
        if (!refine) break;
        for (std::size_t loop = 0; loop <= face.holes.size(); ++loop) {
            densify(face.surface, loopOf(face, loop), 0.5 * shell.tolerance);
        }
    }
    std::vector<Corner> corners;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        for (std::size_t loop = 0; loop <= faces[f].holes.size(); ++loop) {
            const UvPath& path = loopOf(faces[f], loop);
            for (std::size_t i = 0; i < path.size(); ++i) {
                corners.push_back({faces[f].surface.at(path[i].first, path[i].second), f, loop, i});
            }
        }
    }
    const double reach = shell.tolerance;
    // The corners in cells of a grid, to find those near a stretch without
    // going through all of them: the cells along the stretch and round it.
    const double cell = std::max(4.0 * reach, (high - low).length() / std::max(1.0, std::cbrt(static_cast<double>(corners.size()))));
    const auto key = [&](const Vec3& p) {
        return std::array<long long, 3>{static_cast<long long>(std::floor((p.x - low.x) / cell)),
                                        static_cast<long long>(std::floor((p.y - low.y) / cell)),
                                        static_cast<long long>(std::floor((p.z - low.z) / cell))};
    };
    std::map<std::array<long long, 3>, std::vector<std::size_t>> grid;
    for (std::size_t k = 0; k < corners.size(); ++k) grid[key(corners[k].p)].push_back(k);
    std::vector<std::size_t> near;
    std::set<std::array<long long, 3>> visited;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        for (std::size_t loop = 0; loop <= faces[f].holes.size(); ++loop) {
            UvPath& path = loopOf(faces[f], loop);
            UvPath out;
            for (std::size_t i = 0; i < path.size(); ++i) {
                const std::pair<double, double> a = path[i], b = path[(i + 1) % path.size()];
                out.push_back(a);
                const Vec3 P = faces[f].surface.at(a.first, a.second), Q = faces[f].surface.at(b.first, b.second);
                const Vec3 d = Q - P;
                const double length2 = dot(d, d);
                if (length2 <= reach * reach) continue;
                near.clear();
                visited.clear();
                const int steps = static_cast<int>(std::ceil(std::sqrt(length2) / cell)) + 1;
                for (int s = 0; s <= steps; ++s) {
                    const std::array<long long, 3> at = key(P + d * (static_cast<double>(s) / steps));
                    for (long long dx = -1; dx <= 1; ++dx) {
                        for (long long dy = -1; dy <= 1; ++dy) {
                            for (long long dz = -1; dz <= 1; ++dz) {
                                const std::array<long long, 3> k{at[0] + dx, at[1] + dy, at[2] + dz};
                                if (!visited.insert(k).second) continue;
                                const auto found = grid.find(k);
                                if (found != grid.end()) near.insert(near.end(), found->second.begin(), found->second.end());
                            }
                        }
                    }
                }
                std::vector<double> shares;
                for (const std::size_t k : near) {
                    const Corner& c = corners[k];
                    if (c.p.x < std::min(P.x, Q.x) - reach || c.p.x > std::max(P.x, Q.x) + reach ||
                        c.p.y < std::min(P.y, Q.y) - reach || c.p.y > std::max(P.y, Q.y) + reach ||
                        c.p.z < std::min(P.z, Q.z) - reach || c.p.z > std::max(P.z, Q.z) + reach) {
                        continue;
                    }
                    const double t = dot(c.p - P, d) / length2;
                    if (t <= 0.0 || t >= 1.0) continue;
                    if ((c.p - P).length() <= reach || (c.p - Q).length() <= reach) continue;
                    if ((P + d * t - c.p).length() <= reach) shares.push_back(t);
                }
                std::sort(shares.begin(), shares.end());
                double last = 0.0;
                for (const double t : shares) {
                    if ((t - last) * std::sqrt(length2) <= reach) continue;
                    out.push_back({a.first + (b.first - a.first) * t, a.second + (b.second - a.second) * t});
                    last = t;
                }
            }
            path = std::move(out);
        }
    }
    // Where two faces meet at a very sharp angle, a face that cuts across
    // both ends between them in a tip thinner than the tolerance: its loop
    // runs out along one of them to the tip and back along the other
    // through the same points. Such a spur holds nothing and goes. (The two
    // sides of a seam are the same points too, but far apart in the
    // parameters of the face.)
    {
        Welder welder(2.0 * shell.tolerance, loopPoints(faces));
        for (TrimmedSurface& face : faces) {
            const Frame frame = frameOf(face.surface);
            for (std::size_t loop = 0; loop <= face.holes.size(); ++loop) {
                UvPath& path = loopOf(face, loop);
                std::vector<std::uint32_t> ids;
                for (const std::pair<double, double>& uv : path) ids.push_back(welder.add(face.surface.at(uv.first, uv.second)));
                const auto apart = [&](std::size_t i, std::size_t j) {
                    const P2 a = frame.toUnit(path[i]), b = frame.toUnit(path[j]);
                    return std::hypot(a.x - b.x, a.y - b.y);
                };
                for (bool again = true; again;) {
                    again = false;
                    const std::size_t n = path.size();
                    for (std::size_t i = 0; i < n && !again; ++i) {
                        // The tip: the points from i on that are one point.
                        const std::size_t before = (i + n - 1) % n;
                        if (ids[before] == ids[i]) continue;
                        std::size_t count = 1;
                        while (count < n && ids[(i + count) % n] == ids[i]) ++count;
                        const std::size_t after = (i + count) % n;
                        if (count + 4 > n || ids[before] != ids[after] || apart(before, after) > 0.25) continue;
                        bool small = true;
                        for (std::size_t k = 1; k < count; ++k) small = small && apart(i, (i + k) % n) <= 0.25;
                        if (!small) continue;
                        // The tip goes, and one of the two points at its foot.
                        std::vector<char> gone(n, 0);
                        for (std::size_t k = 0; k <= count; ++k) gone[(i + k) % n] = 1;
                        UvPath keptPath;
                        std::vector<std::uint32_t> keptIds;
                        for (std::size_t k = 0; k < n; ++k) {
                            if (gone[k]) continue;
                            keptPath.push_back(path[k]);
                            keptIds.push_back(ids[k]);
                        }
                        path = std::move(keptPath);
                        ids = std::move(keptIds);
                        again = true;
                    }
                }
            }
        }
    }
    shell.faces = std::move(faces);
    shell.reversed.assign(shell.faces.size(), 0);

    // Which way round each face goes: neighbours run along the edge they
    // share in opposite directions. The edges are the stretches of the
    // loops, between points taken for one when they are close enough; a
    // face goes round its outer loop anticlockwise in its parameters and
    // round its holes clockwise.
    struct Use {
        std::size_t face;
        bool forward;
    };
    std::map<std::pair<std::uint32_t, std::uint32_t>, std::vector<Use>> edges;
    {
        Welder welder(2.0 * shell.tolerance, loopPoints(shell.faces));
        for (std::size_t f = 0; f < shell.faces.size(); ++f) {
            const Frame frame = frameOf(shell.faces[f].surface);
            for (std::size_t loop = 0; loop <= shell.faces[f].holes.size(); ++loop) {
                UvPath path = loopOf(shell.faces[f], loop);
                const bool anticlockwise = signedArea(toRing(frame, path)) > 0.0;
                if (anticlockwise != (loop == 0)) std::reverse(path.begin(), path.end());
                std::vector<std::uint32_t> ids;
                for (const std::pair<double, double>& uv : path) {
                    ids.push_back(welder.add(shell.faces[f].surface.at(uv.first, uv.second)));
                }
                for (std::size_t i = 0; i < ids.size(); ++i) {
                    const std::uint32_t from = ids[i], to = ids[(i + 1) % ids.size()];
                    if (from != to) edges[{std::min(from, to), std::max(from, to)}].push_back({f, from < to});
                }
            }
        }
    }
    std::vector<std::vector<std::pair<std::size_t, bool>>> next(shell.faces.size());  // neighbour, and whether it is turned against this one
    shell.openEdges = 0;
    for (const auto& edge : edges) {
        const std::vector<Use>& uses = edge.second;
        if (uses.size() != 2) {
            ++shell.openEdges;
            continue;
        }
        if (uses[0].face == uses[1].face) continue;
        const bool against = uses[0].forward == uses[1].forward;
        next[uses[0].face].emplace_back(uses[1].face, against);
        next[uses[1].face].emplace_back(uses[0].face, against);
    }
    std::vector<char> seen(shell.faces.size(), 0);
    for (std::size_t start = 0; start < shell.faces.size(); ++start) {
        if (seen[start]) continue;
        seen[start] = 1;
        std::vector<std::size_t> queue{start};
        while (!queue.empty()) {
            const std::size_t f = queue.back();
            queue.pop_back();
            for (const std::pair<std::size_t, bool>& link : next[f]) {
                if (seen[link.first]) continue;
                seen[link.first] = 1;
                shell.reversed[link.first] = static_cast<char>(shell.reversed[f] ^ (link.second ? 1 : 0));
                queue.push_back(link.first);
            }
        }
    }
    // Closed: the outside is the side that makes the volume positive.
    if (shell.openEdges == 0 && shell.volume() < 0.0) {
        for (char& r : shell.reversed) r = static_cast<char>(!r);
    }
    return shell;
}

TriMesh Shell::tessellate(int perSpanU, int perSpanV) const {
    if (faces.empty() || reversed.size() != faces.size()) bad("nurbs::Shell::tessellate: not a sewn shell");
    return assemble(faces, reversed, 2.0 * tolerance, perSpanU, perSpanV, nullptr);
}

double Shell::area() const {
    double sum = 0.0;
    for (const TrimmedSurface& face : faces) sum += face.area();
    return sum;
}

namespace {

// The volume a closed shell holds and, if asked, the integral of the point
// over it (the volume times the centre of gravity): integrals over the
// surface, face by face over triangles in its parameters.
double held(const Shell& shell, Vec3* first, const char* who) {
    if (shell.faces.empty()) return 0.0;
    if (!shell.closed()) cannot(std::string(who) + ": the shell is open");
    if (shell.reversed.size() != shell.faces.size()) bad(std::string(who) + ": not a sewn shell");
    static const double kRule[6][3] = {
        {0.816847572980459, 0.091576213509771, 0.109951743655322},
        {0.091576213509771, 0.816847572980459, 0.109951743655322},
        {0.091576213509771, 0.091576213509771, 0.109951743655322},
        {0.108103018168070, 0.445948490915965, 0.223381589678011},
        {0.445948490915965, 0.108103018168070, 0.223381589678011},
        {0.445948490915965, 0.445948490915965, 0.223381589678011},
    };
    double sum = 0.0;
    Vec3 moment;
    // Measured from a point of the shell itself, so that being far from
    // the origin costs no digits.
    const Vec3 from = shell.faces.front().surface.points.front();
    for (std::size_t f = 0; f < shell.faces.size(); ++f) {
        const Surface& surface = shell.faces[f].surface;
        const Mesh2 mesh = meshOf(shell.faces[f], cellsFor(surface.spansU()), cellsFor(surface.spansV()), who);
        const Frame frame = frameOf(shell.faces[f].surface);
        double part = 0.0;
        Vec3 partMoment;
        for (const std::array<int, 3>& t : mesh.triangles) {
            const P2& a = mesh.points[static_cast<std::size_t>(t[0])];
            const P2& b = mesh.points[static_cast<std::size_t>(t[1])];
            const P2& c = mesh.points[static_cast<std::size_t>(t[2])];
            const double flat = std::abs(cross(a, b, c)) * frame.du * frame.dv;  // twice the area
            for (const double* rule : kRule) {
                const double w = 1.0 - rule[0] - rule[1];
                const std::pair<double, double> uv = frame.fromUnit(
                    {rule[0] * a.x + rule[1] * b.x + w * c.x, rule[0] * a.y + rule[1] * b.y + w * c.y});
                SurfacePoint e = shell.faces[f].surface.evaluate(uv.first, uv.second);
                e.p = e.p - from;
                const Vec3 n = cad::cross(e.du, e.dv);  // the normal times the area per parameter
                const double weight = 0.5 * rule[2] * flat;
                // A third of (point . normal) for the volume; half of the
                // square of a coordinate times that part of the normal for
                // the integral of the coordinate.
                part += weight * dot(e.p, n) / 3.0;
                partMoment = partMoment + Vec3{e.p.x * e.p.x * n.x, e.p.y * e.p.y * n.y, e.p.z * e.p.z * n.z} * (0.5 * weight);
            }
        }
        sum += shell.reversed[f] ? -part : part;
        moment = shell.reversed[f] ? moment - partMoment : moment + partMoment;
    }
    if (first) *first = moment + from * sum;
    return sum;
}

}  // namespace

double Shell::volume() const { return held(*this, nullptr, "nurbs::Shell::volume"); }

Vec3 Shell::centroid() const {
    Vec3 first;
    const double volume = held(*this, &first, "nurbs::Shell::centroid");
    if (!(std::abs(volume) > 0.0)) cannot("nurbs::Shell::centroid: the shell holds nothing");
    return first / volume;
}

std::pair<Vec3, Vec3> Shell::bounds() const {
    if (faces.empty()) bad("nurbs::Shell::bounds: the shell is empty");
    Box3 box;
    for (const TrimmedSurface& face : faces) {
        for (const Vec3& p : face.tessellate(8, 8).vertices) box.add(p);
    }
    return {box.low, box.high};
}

TrimmedSurface TrimmedSurface::transformed(const Mat4& m) const {
    TrimmedSurface out = *this;
    out.surface = surface.transformed(m);
    return out;
}

Shell Shell::transformed(const Mat4& m) const {
    const double det = m.linearDeterminant();
    if (!(std::abs(det) > 0.0)) bad("nurbs::Shell::transformed: the transformation flattens space");
    Shell out = *this;
    for (TrimmedSurface& face : out.faces) face.surface = face.surface.transformed(m);
    // Seen in a mirror every surface faces the other way.
    if (det < 0.0) {
        for (char& flag : out.reversed) flag = static_cast<char>(!flag);
    }
    out.tolerance = tolerance * std::cbrt(std::abs(det));
    return out;
}

Shell symmetric(const Shell& half, const Vec3& normal, double w) {
    if (half.faces.empty() || half.reversed.size() != half.faces.size()) bad("nurbs::symmetric: not a sewn shell");
    const double length = normal.length();
    if (!(length > 0.0)) bad("nurbs::symmetric: the plane needs a normal");
    const Vec3 n = normal / length;
    const double d = w / length;
    const Mat4 mirror = Mat4::reflection(normal, w);
    // Faces that lie in the plane are what the two halves would share:
    // inside the whole, they go.
    std::vector<TrimmedSurface> faces;
    std::size_t first = half.faces.size();
    for (std::size_t f = 0; f < half.faces.size(); ++f) {
        bool inPlane = true;
        for (const Vec3& p : half.faces[f].tessellate(2, 2).vertices) {
            inPlane = inPlane && std::abs(dot(p, n) - d) <= 2.0 * half.tolerance;
        }
        if (inPlane) continue;
        if (first == half.faces.size()) first = f;
        faces.push_back(half.faces[f]);
    }
    if (faces.empty()) bad("nurbs::symmetric: every face lies in the plane");
    const std::size_t own = faces.size();
    for (std::size_t k = 0; k < own; ++k) faces.push_back(faces[k].transformed(mirror));
    Shell whole = sew(std::move(faces), half.tolerance);
    // An open shell keeps the side the half had.
    if (!whole.closed() && whole.reversed.front() != half.reversed[first]) {
        for (char& flag : whole.reversed) flag = static_cast<char>(!flag);
    }
    return whole;
}

ShellTopology Shell::topology() const {
    if (faces.empty() || reversed.size() != faces.size()) bad("nurbs::Shell::topology: not a sewn shell");
    // The loops as runs of points, points taken for one when close enough;
    // each loop the way its face goes round it (outer loops anticlockwise
    // in the parameters, holes clockwise).
    Welder welder(2.0 * tolerance, loopPoints(faces));
    std::vector<std::vector<std::vector<std::uint32_t>>> loops(faces.size());
    for (std::size_t f = 0; f < faces.size(); ++f) {
        const Frame frame = frameOf(faces[f].surface);
        for (std::size_t loop = 0; loop <= faces[f].holes.size(); ++loop) {
            UvPath path = loop == 0 ? faces[f].outer : faces[f].holes[loop - 1];
            const bool anticlockwise = signedArea(toRing(frame, path)) > 0.0;
            if (anticlockwise != (loop == 0)) std::reverse(path.begin(), path.end());
            std::vector<std::uint32_t> ids;
            for (const std::pair<double, double>& uv : path) {
                const std::uint32_t id = welder.add(faces[f].surface.at(uv.first, uv.second));
                if (ids.empty() || ids.back() != id) ids.push_back(id);  // an edge shrunk to a point
            }
            while (ids.size() > 1 && ids.front() == ids.back()) ids.pop_back();
            loops[f].push_back(std::move(ids));
        }
    }
    ShellTopology topology;
    topology.faces.resize(faces.size());

    // Edges end where more than two stretches of loop meet, or fewer.
    std::map<std::uint32_t, std::vector<std::uint32_t>> neighbours;
    for (const auto& ofFace : loops) {
        for (const std::vector<std::uint32_t>& ids : ofFace) {
            if (ids.size() < 2) continue;
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const std::uint32_t a = ids[i], b = ids[(i + 1) % ids.size()];
                for (const auto& [from, to] : {std::pair{a, b}, std::pair{b, a}}) {
                    std::vector<std::uint32_t>& list = neighbours[from];
                    if (std::find(list.begin(), list.end(), to) == list.end()) list.push_back(to);
                }
            }
        }
    }
    std::vector<char> corner(welder.points.size(), 0);
    for (const auto& entry : neighbours) corner[entry.first] = entry.second.size() != 2;
    // ... and where a loop turns sharply: one smooth curve cannot follow a
    // corner.
    for (const auto& ofFace : loops) {
        for (const std::vector<std::uint32_t>& ids : ofFace) {
            if (ids.size() < 3) continue;
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const Vec3 before = welder.points[ids[i]] - welder.points[ids[(i + ids.size() - 1) % ids.size()]];
                const Vec3 after = welder.points[ids[(i + 1) % ids.size()]] - welder.points[ids[i]];
                if (dot(before.normalized(), after.normalized()) < 0.9) corner[ids[i]] = 1;  // more than 25 degrees
            }
        }
    }
    // A loop without any gets one: the same one for every loop that runs
    // through the same points.
    for (const auto& ofFace : loops) {
        for (const std::vector<std::uint32_t>& ids : ofFace) {
            if (ids.size() < 2) continue;
            if (std::none_of(ids.begin(), ids.end(), [&](std::uint32_t id) { return corner[id]; })) {
                corner[*std::min_element(ids.begin(), ids.end())] = 1;
            }
        }
    }
    std::map<std::uint32_t, int> vertexOf;
    const auto vertex = [&](std::uint32_t id) {
        const auto found = vertexOf.find(id);
        if (found != vertexOf.end()) return found->second;
        topology.vertices.push_back(welder.points[id]);
        return vertexOf[id] = static_cast<int>(topology.vertices.size()) - 1;
    };
    std::map<std::vector<std::uint32_t>, int> edgeOf;  // by its points, in the order it was first met
    for (std::size_t f = 0; f < faces.size(); ++f) {
        for (const std::vector<std::uint32_t>& ids : loops[f]) {
            ShellLoop loop;
            if (ids.size() >= 2) {
                std::size_t first = 0;
                while (!corner[ids[first]]) ++first;
                std::vector<std::uint32_t> run{ids[first]};
                for (std::size_t step = 1; step <= ids.size(); ++step) {
                    const std::uint32_t id = ids[(first + step) % ids.size()];
                    run.push_back(id);
                    if (!corner[id]) continue;
                    const std::vector<std::uint32_t> back(run.rbegin(), run.rend());
                    auto found = edgeOf.find(run);
                    bool forward = true;
                    if (found == edgeOf.end()) {
                        found = edgeOf.find(back);
                        forward = found == edgeOf.end();
                    }
                    if (found == edgeOf.end()) {
                        ShellEdge edge;
                        edge.start = vertex(run.front());
                        edge.end = vertex(run.back());
                        for (const std::uint32_t k : run) edge.points.push_back(welder.points[k]);
                        topology.edges.push_back(std::move(edge));
                        found = edgeOf.emplace(run, static_cast<int>(topology.edges.size()) - 1).first;
                    }
                    loop.edges.emplace_back(found->second, forward);
                    run = {id};
                }
            }
            topology.faces[f].push_back(std::move(loop));
        }
    }
    return topology;
}

// ---- booleans

namespace {

// What a face covers in the unit square of its surface: the outer ring
// anticlockwise, the holes clockwise.
struct Region {
    Ring outer;
    std::vector<Ring> holes;
};

Region regionOf(const TrimmedSurface& face) {
    const Frame frame = frameOf(face.surface);
    Region region;
    region.outer = toRing(frame, face.outer);
    if (signedArea(region.outer) < 0.0) std::reverse(region.outer.begin(), region.outer.end());
    for (const UvPath& path : face.holes) {
        Ring hole = toRing(frame, path);
        if (hole.size() < 3) continue;
        if (signedArea(hole) > 0.0) std::reverse(hole.begin(), hole.end());
        region.holes.push_back(std::move(hole));
    }
    return region;
}

bool insideRegion(const Region& region, const P2& p) {
    if (!inside(region.outer, p)) return false;
    for (const Ring& hole : region.holes) {
        if (inside(hole, p)) return false;
    }
    return true;
}

// The stretches of the line from a to b (as shares of it) that lie in the region.
std::vector<std::pair<double, double>> partsInside(const Region& region, const P2& a, const P2& b) {
    std::vector<double> at{0.0, 1.0};
    const double dx = b.x - a.x, dy = b.y - a.y;
    const auto against = [&](const Ring& ring) {
        for (std::size_t i = 0; i < ring.size(); ++i) {
            const P2& c = ring[i];
            const P2& d = ring[(i + 1) % ring.size()];
            const double ex = d.x - c.x, ey = d.y - c.y;
            const double det = dx * ey - dy * ex;
            if (std::abs(det) < 1e-300) continue;
            const double t = ((c.x - a.x) * ey - (c.y - a.y) * ex) / det;
            const double r = ((c.x - a.x) * dy - (c.y - a.y) * dx) / det;
            if (t > 0.0 && t < 1.0 && r >= 0.0 && r <= 1.0) at.push_back(t);
        }
    };
    against(region.outer);
    for (const Ring& hole : region.holes) against(hole);
    std::sort(at.begin(), at.end());
    std::vector<std::pair<double, double>> parts;
    for (std::size_t i = 0; i + 1 < at.size(); ++i) {
        if (at[i + 1] - at[i] < 1e-12) continue;
        const double middle = 0.5 * (at[i] + at[i + 1]);
        if (!insideRegion(region, {a.x + dx * middle, a.y + dy * middle})) continue;
        if (!parts.empty() && at[i] - parts.back().second < 1e-12) {
            parts.back().second = at[i + 1];
        } else {
            parts.emplace_back(at[i], at[i + 1]);
        }
    }
    return parts;
}

std::vector<std::pair<double, double>> inBoth(const std::vector<std::pair<double, double>>& one,
                                              const std::vector<std::pair<double, double>>& other) {
    std::vector<std::pair<double, double>> out;
    for (const std::pair<double, double>& p : one) {
        for (const std::pair<double, double>& q : other) {
            const double from = std::max(p.first, q.first), to = std::min(p.second, q.second);
            if (to - from > 1e-12) out.emplace_back(from, to);
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

// A face divided along lines drawn inside it. The lines end on the rim of
// the face or on each other (ends that are close in space are taken for
// one); what hangs loose is left out. The pieces are found by walking
// round them with the piece on the left.
std::vector<TrimmedSurface> divide(const TrimmedSurface& face, const std::vector<UvPath>& paths, double join) {
    const Frame frame = frameOf(face.surface);
    const Region region = regionOf(face);
    const auto spot = [&](const P2& p) {
        const std::pair<double, double> uv = frame.fromUnit(p);
        return face.surface.at(uv.first, uv.second);
    };
    std::vector<Ring> rims{region.outer};
    rims.insert(rims.end(), region.holes.begin(), region.holes.end());
    std::vector<Ring> cuts;
    for (const UvPath& path : paths) {
        Ring cut;
        for (const std::pair<double, double>& uv : path) {
            const P2 p = frame.toUnit(uv);
            if (cut.empty() || !samePoint(cut.back(), p)) cut.push_back(p);
        }
        if (cut.size() >= 2) cuts.push_back(std::move(cut));
    }
    if (cuts.empty()) return {face};

    // The nearest place on the rim to a point: which rim, which stretch,
    // how far along it.
    struct OnRim {
        std::size_t rim = 0, stretch = 0;
        double share = 0.0;
        P2 p;
        double distance = 1e300;  // in the unit square
    };
    const auto nearestOnRim = [&](const P2& q) {
        OnRim best;
        for (std::size_t r = 0; r < rims.size(); ++r) {
            for (std::size_t i = 0; i < rims[r].size(); ++i) {
                const P2& c = rims[r][i];
                const P2& d = rims[r][(i + 1) % rims[r].size()];
                const double ex = d.x - c.x, ey = d.y - c.y;
                const double length2 = ex * ex + ey * ey;
                const double t = length2 > 0.0 ? std::clamp(((q.x - c.x) * ex + (q.y - c.y) * ey) / length2, 0.0, 1.0) : 0.0;
                const P2 on{c.x + ex * t, c.y + ey * t};
                const double distance = std::hypot(on.x - q.x, on.y - q.y);
                if (distance < best.distance) best = {r, i, t, on, distance};
            }
        }
        return best;
    };
    // Where the ends of the lines go: onto the rim when they are on it,
    // else onto another end close by, else onto the rim if that is close.
    std::vector<std::vector<std::pair<double, P2>>> added(rims.size());  // per rim: stretch + share, point
    std::vector<std::pair<P2, Vec3>> meetings;
    for (Ring& cut : cuts) {
        if (samePoint(cut.front(), cut.back())) continue;  // closed
        for (const bool atStart : {true, false}) {
            P2& end = atStart ? cut.front() : cut.back();
            const OnRim on = nearestOnRim(end);
            const auto toRim = [&] {
                added[on.rim].emplace_back(static_cast<double>(on.stretch) + on.share, on.p);
                end = on.p;
            };
            if (on.distance <= 1e-7) {
                toRim();
                continue;
            }
            const Vec3 here = spot(end);
            bool met = false;
            for (const std::pair<P2, Vec3>& meeting : meetings) {
                if ((meeting.second - here).length() <= join) {
                    end = meeting.first;
                    met = true;
                    break;
                }
            }
            if (met) continue;
            if ((spot(on.p) - here).length() <= join) {
                toRim();
                continue;
            }
            meetings.emplace_back(end, here);
        }
    }
    for (std::size_t r = 0; r < rims.size(); ++r) {
        if (added[r].empty()) continue;
        std::sort(added[r].begin(), added[r].end(),
                  [](const std::pair<double, P2>& a, const std::pair<double, P2>& b) { return a.first < b.first; });
        Ring ring;
        std::size_t next = 0;
        for (std::size_t i = 0; i < rims[r].size(); ++i) {
            ring.push_back(rims[r][i]);
            while (next < added[r].size() && added[r][next].first < static_cast<double>(i + 1)) {
                ring.push_back(added[r][next++].second);
            }
        }
        tidy(ring);
        rims[r] = std::move(ring);
    }

    // The graph: points, and the ways from point to point. A stretch of rim
    // is one way (the face lies on its left), a stretch of a line two.
    std::map<std::pair<long long, long long>, int> known;
    std::vector<P2> nodes;
    const auto node = [&](const P2& p) {
        const std::pair<long long, long long> key{std::llround(p.x / kSamePoint), std::llround(p.y / kSamePoint)};
        const auto found = known.find(key);
        if (found != known.end()) return found->second;
        nodes.push_back(p);
        return known[key] = static_cast<int>(nodes.size()) - 1;
    };
    struct Way {
        int from, to;
        bool rim;
        bool gone = false;
    };
    std::vector<Way> ways;
    std::map<std::pair<int, int>, char> drawn;
    for (const Ring& rim : rims) {
        for (std::size_t i = 0; i < rim.size(); ++i) {
            const int a = node(rim[i]), b = node(rim[(i + 1) % rim.size()]);
            if (a != b) ways.push_back({a, b, true});
        }
    }
    for (const Ring& cut : cuts) {
        for (std::size_t i = 0; i + 1 < cut.size(); ++i) {
            const int a = node(cut[i]), b = node(cut[i + 1]);
            if (a == b || drawn[{std::min(a, b), std::max(a, b)}]) continue;
            drawn[{std::min(a, b), std::max(a, b)}] = 1;
            ways.push_back({a, b, false});
            ways.push_back({b, a, false});
        }
    }
    // Lines that end nowhere go, stretch by stretch from their loose ends.
    for (bool changed = true; changed;) {
        changed = false;
        std::vector<int> degree(nodes.size(), 0);
        for (const Way& way : ways) {
            if (!way.gone) ++degree[static_cast<std::size_t>(way.from)];
        }
        // A rim stretch counts at both of its ends; a line stretch is there
        // twice, once from each end.
        for (const Way& way : ways) {
            if (!way.gone && way.rim) ++degree[static_cast<std::size_t>(way.to)];
        }
        for (Way& way : ways) {
            if (way.gone || way.rim) continue;
            if (degree[static_cast<std::size_t>(way.from)] <= 1 || degree[static_cast<std::size_t>(way.to)] <= 1) {
                way.gone = true;
                changed = true;
            }
        }
    }
    std::vector<std::vector<int>> leaving(nodes.size());
    for (std::size_t w = 0; w < ways.size(); ++w) {
        if (!ways[w].gone) leaving[static_cast<std::size_t>(ways[w].from)].push_back(static_cast<int>(w));
    }
    const auto angle = [&](const Way& way) {
        const P2& a = nodes[static_cast<std::size_t>(way.from)];
        const P2& b = nodes[static_cast<std::size_t>(way.to)];
        return std::atan2(b.y - a.y, b.x - a.x);
    };
    // Round each piece: at every point, the first way clockwise from the
    // way back.
    std::vector<char> walked(ways.size(), 0);
    std::vector<Ring> rings;
    for (std::size_t first = 0; first < ways.size(); ++first) {
        if (ways[first].gone || walked[first]) continue;
        Ring ring;
        std::size_t at = first;
        bool whole = true;
        for (std::size_t guard = 0; guard <= ways.size(); ++guard) {
            walked[at] = 1;
            ring.push_back(nodes[static_cast<std::size_t>(ways[at].from)]);
            const Way back{ways[at].to, ways[at].from, false};
            const double towardsBack = angle(back);
            int best = -1;
            double least = 1e300;
            for (const int w : leaving[static_cast<std::size_t>(ways[at].to)]) {
                const Way& way = ways[static_cast<std::size_t>(w)];
                double turn = towardsBack - angle(way);  // clockwise from the way back
                while (turn <= 1e-12) turn += 2.0 * kPi;
                if (way.to == ways[at].from && turn > 2.0 * kPi - 1e-9) continue;  // straight back: last resort
                if (turn < least) {
                    least = turn;
                    best = w;
                }
            }
            if (best < 0) {
                whole = false;
                break;
            }
            at = static_cast<std::size_t>(best);
            if (at == first) break;
            if (walked[at]) {
                whole = false;
                break;
            }
        }
        if (whole && ring.size() >= 3) rings.push_back(std::move(ring));
    }
    std::vector<Ring> outers, inners;
    for (Ring& ring : rings) {
        const double area = signedArea(ring);
        if (area > 1e-14) outers.push_back(std::move(ring));
        if (area < -1e-14) inners.push_back(std::move(ring));
    }
    std::vector<std::vector<Ring>> holes(outers.size());
    for (Ring& inner : inners) {
        std::size_t parent = outers.size();
        double smallest = 1e300;
        for (std::size_t k = 0; k < outers.size(); ++k) {
            // A point of the ring that is not on the outer ring itself.
            bool holds = false;
            for (const P2& p : inner) {
                bool onIt = false;
                for (const P2& q : outers[k]) onIt = onIt || samePoint(p, q);
                if (onIt) continue;
                holds = inside(outers[k], p);
                break;
            }
            const double area = signedArea(outers[k]);
            if (holds && area < smallest) {
                smallest = area;
                parent = k;
            }
        }
        if (parent < outers.size()) holes[parent].push_back(std::move(inner));
    }
    std::vector<TrimmedSurface> pieces;
    for (std::size_t k = 0; k < outers.size(); ++k) {
        TrimmedSurface piece;
        piece.surface = face.surface;
        piece.outer = toPath(frame, outers[k]);
        for (const Ring& hole : holes[k]) piece.holes.push_back(toPath(frame, hole));
        pieces.push_back(std::move(piece));
    }
    return pieces;
}

// How many times a closed mesh goes round a point: one inside, none outside
// (the solid angles of its triangles, after Van Oosterom and Strackee).
double winding(const TriMesh& mesh, const Vec3& p) {
    double sum = 0.0;
    for (const auto& t : mesh.triangles) {
        const Vec3 a = mesh.vertices[t[0]] - p, b = mesh.vertices[t[1]] - p, c = mesh.vertices[t[2]] - p;
        const double la = a.length(), lb = b.length(), lc = c.length();
        const double top = dot(a, cad::cross(b, c));
        const double bottom = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
        sum += 2.0 * std::atan2(top, bottom);
    }
    return sum / (4.0 * kPi);
}

// A point well inside a piece of a face.
Vec3 pointWithin(const TrimmedSurface& piece) {
    const Mesh2 mesh = meshOf(piece, 1, 1, "nurbs::boolean");
    const Frame frame = frameOf(piece.surface);
    double most = -1.0;
    P2 best;
    for (const std::array<int, 3>& t : mesh.triangles) {
        const P2& a = mesh.points[static_cast<std::size_t>(t[0])];
        const P2& b = mesh.points[static_cast<std::size_t>(t[1])];
        const P2& c = mesh.points[static_cast<std::size_t>(t[2])];
        // The triangle with the widest circle inside it: large and not thin.
        const double area = 0.5 * std::abs(cross(a, b, c));
        const double round = std::hypot(b.x - a.x, b.y - a.y) + std::hypot(c.x - b.x, c.y - b.y) +
                             std::hypot(a.x - c.x, a.y - c.y);
        const double width = round > 0.0 ? area / round : 0.0;
        if (width > most) {
            most = width;
            best = {(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0};
        }
    }
    if (most < 0.0) cannot("nurbs::boolean: a piece of a face has no inside");
    const std::pair<double, double> uv = frame.fromUnit(best);
    return piece.surface.at(uv.first, uv.second);
}

}  // namespace

namespace {

// The plane a surface lies in, if it is flat.
struct PlaneOf {
    bool flat = false;
    Vec3 origin, normal;
};

PlaneOf planeOf(const Surface& surface) {
    const std::vector<Vec3>& points = surface.points;
    PlaneOf plane;
    plane.origin = points.front();
    Vec3 far = plane.origin;
    for (const Vec3& p : points) {
        if ((p - plane.origin).length() > (far - plane.origin).length()) far = p;
    }
    const double size = (far - plane.origin).length();
    Vec3 normal;
    for (const Vec3& p : points) {
        const Vec3 n = cad::cross(far - plane.origin, p - plane.origin);
        if (n.length() > normal.length()) normal = n;
    }
    if (!(normal.length() > 1e-9 * size * size)) return plane;  // a line or a point
    plane.normal = normal.normalized();
    for (const Vec3& p : points) {
        if (std::abs(dot(p - plane.origin, plane.normal)) > 1e-9 * size) return plane;
    }
    plane.flat = true;
    return plane;
}

// Whether two faces lie in one plane clear of each other: neither reaches
// within `margin` of the other. Such faces do not cut each other, though
// their surfaces lie on each other.
bool apartInOnePlane(const TrimmedSurface& a, const PlaneOf& planeA, const TrimmedSurface& b, const PlaneOf& planeB,
                     double margin) {
    if (!planeA.flat || !planeB.flat) return false;
    if (cad::cross(planeA.normal, planeB.normal).length() > 1e-9) return false;
    if (std::abs(dot(planeB.origin - planeA.origin, planeA.normal)) > margin) return false;
    Vec3 ex = cad::cross(planeA.normal, std::abs(planeA.normal.x) < 0.7 ? Vec3{1, 0, 0} : Vec3{0, 1, 0}).normalized();
    const Vec3 ey = cad::cross(planeA.normal, ex);
    const auto ringOf = [&](const TrimmedSurface& face) {
        Ring ring;
        for (const Vec3& p : face.outline(0)) ring.push_back({dot(p - planeA.origin, ex), dot(p - planeA.origin, ey)});
        return ring;
    };
    const Ring ringA = ringOf(a), ringB = ringOf(b);
    if (ringA.size() < 3 || ringB.size() < 3) return false;
    const auto toSegment = [](const P2& p, const P2& s0, const P2& s1) {
        const double dx = s1.x - s0.x, dy = s1.y - s0.y, l2 = dx * dx + dy * dy;
        const double t = l2 > 0.0 ? std::clamp(((p.x - s0.x) * dx + (p.y - s0.y) * dy) / l2, 0.0, 1.0) : 0.0;
        return std::hypot(p.x - s0.x - t * dx, p.y - s0.y - t * dy);
    };
    // No point of either outline near a side of the other: the outlines
    // neither cross nor touch.
    for (const auto& [one, other] : {std::pair<const Ring*, const Ring*>{&ringA, &ringB}, {&ringB, &ringA}}) {
        for (const P2& p : *one) {
            for (std::size_t i = 0; i < other->size(); ++i) {
                if (toSegment(p, (*other)[i], (*other)[(i + 1) % other->size()]) <= margin) return false;
            }
        }
    }
    // And neither lies within the other.
    return !inside(ringA, ringB.front()) && !inside(ringB, ringA.front());
}

// The faces of two closed shells cut along where they pass through each
// other, each piece with the side of the other shell it lies on.
struct Sorted {
    struct Piece {
        TrimmedSurface face;
        char reversed;  // as its shell had it
        bool inside;    // the other shell
    };
    std::vector<Piece> ofA, ofB;
    double tolerance = 0.0;
};

Sorted sorted(const Shell& a, const Shell& b, const SectionOptions& options) {
    if (a.faces.empty() || b.faces.empty()) bad("nurbs::boolean: a shell is empty");
    if (!a.closed() || !b.closed()) bad("nurbs::boolean: both shells must be closed");
    const double tolerance = std::max(a.tolerance, b.tolerance);
    SectionOptions section = options;
    if (!(section.tolerance > 0.0)) section.tolerance = 0.25 * tolerance;

    // Every face of one against every face of the other that comes near it:
    // where their surfaces meet, and of that only what lies in both faces.
    const auto boxes = [](const Shell& shell, double slack) {
        std::vector<Box3> out;
        for (const TrimmedSurface& face : shell.faces) {
            Box3 box;
            // A face lies within the hull of the control points of its
            // surface, and more closely within that of the part of the
            // surface its outer loop spans. (A cutter whose end lies in the
            // plane where a wall left by an earlier cutter would end, had
            // the body not trimmed it shorter, is then not held against it.)
            double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300;
            for (const std::pair<double, double>& uv : face.outer) {
                u0 = std::min(u0, uv.first);
                u1 = std::max(u1, uv.first);
                v0 = std::min(v0, uv.second);
                v1 = std::max(v1, uv.second);
            }
            const Surface& whole = face.surface;
            const double du = whole.lastU() - whole.firstU(), dv = whole.lastV() - whole.firstV();
            u0 = std::max(u0, whole.firstU());
            u1 = std::min(u1, whole.lastU());
            v0 = std::max(v0, whole.firstV());
            v1 = std::min(v1, whole.lastV());
            const bool all = u1 - u0 > 0.98 * du && v1 - v0 > 0.98 * dv;
            if (!all && u1 - u0 > 1e-6 * du && v1 - v0 > 1e-6 * dv) {
                for (const Vec3& p : whole.patch(u0, u1, v0, v1).points) box.add(p);
            } else {
                for (const Vec3& p : whole.points) box.add(p);
            }
            box.low = box.low - Vec3{slack, slack, slack};
            box.high = box.high + Vec3{slack, slack, slack};
            out.push_back(box);
        }
        return out;
    };
    Box3 all;
    for (const Shell* shell : {&a, &b}) {
        for (const TrimmedSurface& face : shell->faces) {
            for (const Vec3& p : face.outline(0)) all.add(p);
        }
    }
    const double size = (all.high - all.low).length();
    const std::vector<Box3> boxesA = boxes(a, 4.0 * tolerance), boxesB = boxes(b, 4.0 * tolerance);
    std::vector<Region> regionsA, regionsB;
    for (const TrimmedSurface& face : a.faces) regionsA.push_back(regionOf(face));
    for (const TrimmedSurface& face : b.faces) regionsB.push_back(regionOf(face));
    std::vector<PlaneOf> planesA, planesB;
    for (const TrimmedSurface& face : a.faces) planesA.push_back(planeOf(face.surface));
    for (const TrimmedSurface& face : b.faces) planesB.push_back(planeOf(face.surface));
    std::vector<std::vector<UvPath>> cutsA(a.faces.size()), cutsB(b.faces.size());
    for (std::size_t fa = 0; fa < a.faces.size(); ++fa) {
        const Frame frameA = frameOf(a.faces[fa].surface);
        for (std::size_t fb = 0; fb < b.faces.size(); ++fb) {
            if (!boxesA[fa].meets(boxesB[fb], 0.0)) continue;
            if (apartInOnePlane(a.faces[fa], planesA[fa], b.faces[fb], planesB[fb], 8.0 * tolerance)) continue;
            const Frame frameB = frameOf(b.faces[fb].surface);
            for (const IntersectionCurve& curve : intersect(a.faces[fa].surface, b.faces[fb].surface, section)) {
                const std::size_t n = curve.points.size();
                const std::size_t stretches = curve.closed ? n : n - 1;
                // Positions along the curve: stretch number plus share.
                std::vector<std::vector<double>> runs;
                for (std::size_t k = 0; k < stretches; ++k) {
                    const std::size_t j = (k + 1) % n;
                    const P2 a0 = frameA.toUnit(curve.uvA[k]), a1 = frameA.toUnit(curve.uvA[j]);
                    const P2 b0 = frameB.toUnit(curve.uvB[k]), b1 = frameB.toUnit(curve.uvB[j]);
                    // Over a seam of either surface: two points at one place.
                    if (overSeam(a.faces[fa].surface, frameA, curve.uvA[k], curve.uvA[j], curve.points[k], curve.points[j]) ||
                        overSeam(b.faces[fb].surface, frameB, curve.uvB[k], curve.uvB[j], curve.points[k], curve.points[j]) ||
                        (curve.points[j] - curve.points[k]).length() <= 1e-12 * size) {
                        continue;
                    }
                    for (const std::pair<double, double>& part :
                         inBoth(partsInside(regionsA[fa], a0, a1), partsInside(regionsB[fb], b0, b1))) {
                        const double from = static_cast<double>(k) + part.first;
                        const double to = static_cast<double>(k) + part.second;
                        if (!runs.empty() && std::abs(runs.back().back() - from) < 1e-9) {
                            runs.back().push_back(to);
                        } else {
                            runs.push_back({from, to});
                        }
                    }
                }
                if (curve.closed && runs.size() > 1 && runs.front().front() < 1e-9 &&
                    std::abs(runs.back().back() - static_cast<double>(stretches)) < 1e-9) {
                    std::vector<double> joined = runs.back();
                    for (std::size_t i = 1; i < runs.front().size(); ++i) {
                        joined.push_back(runs.front()[i] + static_cast<double>(stretches));
                    }
                    runs.front() = std::move(joined);
                    runs.pop_back();
                }
                for (const std::vector<double>& run : runs) {
                    UvPath onA, onB;
                    for (const double g : run) {
                        const double whole = std::floor(g + 1e-12);
                        double share = g - whole;
                        std::size_t k = static_cast<std::size_t>(whole);
                        if (share < 1e-12) share = 0.0;
                        const std::size_t i = k % n, j = (k + 1) % n;
                        if (share == 0.0) {
                            // The end of the stretch before, not the start
                            // of this one: across a seam they differ.
                            const bool first = &g == &run.front();
                            const std::size_t at = first ? i : (k + n) % n;
                            onA.push_back(curve.uvA[first ? i : at]);
                            onB.push_back(curve.uvB[first ? i : at]);
                            continue;
                        }
                        onA.emplace_back(curve.uvA[i].first + (curve.uvA[j].first - curve.uvA[i].first) * share,
                                         curve.uvA[i].second + (curve.uvA[j].second - curve.uvA[i].second) * share);
                        onB.emplace_back(curve.uvB[i].first + (curve.uvB[j].first - curve.uvB[i].first) * share,
                                         curve.uvB[i].second + (curve.uvB[j].second - curve.uvB[i].second) * share);
                    }
                    if (onA.size() >= 2) {
                        cutsA[fa].push_back(std::move(onA));
                        cutsB[fb].push_back(std::move(onB));
                    }
                }
            }
        }
    }

    Sorted out;
    out.tolerance = tolerance;
    // A piece is judged by one point well inside it, against a mesh of the
    // other shell.
    const TriMesh meshA = a.tessellate(4, 4), meshB = b.tessellate(4, 4);
    const auto take = [&](const Shell& shell, const std::vector<std::vector<UvPath>>& cuts, const TriMesh& other,
                          std::vector<Sorted::Piece>& pieces) {
        for (std::size_t f = 0; f < shell.faces.size(); ++f) {
            for (TrimmedSurface& piece : divide(shell.faces[f], cuts[f], 4.0 * tolerance)) {
                const bool inside = std::abs(winding(other, pointWithin(piece))) > 0.5;
                pieces.push_back({std::move(piece), shell.reversed[f], inside});
            }
        }
    };
    take(a, cutsA, meshB, out.ofA);
    take(b, cutsB, meshA, out.ofB);
    return out;
}

// The result of one operation from the sorted pieces: those outside the
// other shell for a union, inside for an intersection; for a difference
// the outside of the first and the inside of the second, which then faces
// the other way.
Shell composed(const Sorted& pieces, BooleanOp op) {
    std::vector<TrimmedSurface> kept;
    std::vector<char> turned;
    for (const Sorted::Piece& piece : pieces.ofA) {
        if (piece.inside != (op == BooleanOp::Intersection)) continue;
        kept.push_back(piece.face);
        turned.push_back(piece.reversed);
    }
    for (const Sorted::Piece& piece : pieces.ofB) {
        if (piece.inside != (op != BooleanOp::Union)) continue;
        kept.push_back(piece.face);
        turned.push_back(static_cast<char>((piece.reversed != 0) != (op == BooleanOp::Difference)));
    }
    if (kept.empty()) return Shell{};
    Shell result = sew(std::move(kept), pieces.tolerance);
    // Which side is out is known from where the pieces come from: a cavity
    // faces inwards, which sewing alone cannot tell.
    result.reversed = std::move(turned);
    return result;
}

}  // namespace

Shell boolean(const Shell& a, const Shell& b, BooleanOp op, const SectionOptions& options) {
    return composed(sorted(a, b, options), op);
}

Carved carve(const Shell& a, const Shell& b, const SectionOptions& options) {
    const Sorted pieces = sorted(a, b, options);
    return {composed(pieces, BooleanOp::Difference), composed(pieces, BooleanOp::Intersection)};
}

bool Shell::contains(const Vec3& point) const {
    if (faces.empty()) return false;
    if (!closed()) cannot("nurbs::Shell::contains: the shell is open");
    return winding(tessellate(4, 4), point) > 0.5;
}

// ---- rounded edges

namespace {

double toStretch(const Vec3& p, const Vec3& a, const Vec3& b) {
    const Vec3 d = b - a;
    const double l2 = dot(d, d);
    const double t = l2 > 0.0 ? std::clamp(dot(p - a, d) / l2, 0.0, 1.0) : 0.0;
    return (a + d * t - p).length();
}

double toPolyline(const Vec3& p, const std::vector<Vec3>& line) {
    double least = 1e300;
    if (line.size() == 1) return (line.front() - p).length();
    for (std::size_t i = 0; i + 1 < line.size(); ++i) least = std::min(least, toStretch(p, line[i], line[i + 1]));
    return least;
}

// A line of contact as cuts for `divide`: in one piece where it stays
// inside the parameters, and where it steps over a seam of the surface cut
// there, each part ending exactly on the seam.
std::vector<UvPath> cutsAlong(const Surface& surface, const UvPath& line, bool closed) {
    const Frame frame = frameOf(surface);
    Ring ring;
    for (const std::pair<double, double>& uv : line) ring.push_back(frame.toUnit(uv));
    const std::size_t n = ring.size();
    std::vector<Ring> runs(1);
    const std::size_t steps = closed ? n : n - 1;
    runs.back().push_back(ring.front());
    for (std::size_t k = 0; k < steps; ++k) {
        const P2 a = ring[k];
        P2 b = ring[(k + 1) % n];
        const double jumpX = std::abs(b.x - a.x) > 0.5 ? (b.x > a.x ? -1.0 : 1.0) : 0.0;
        const double jumpY = std::abs(b.y - a.y) > 0.5 ? (b.y > a.y ? -1.0 : 1.0) : 0.0;
        if (jumpX == 0.0 && jumpY == 0.0) {
            runs.back().push_back(b);
            continue;
        }
        // Unrolled, b lies beyond the border: the stretch ends on the border
        // and goes on from the other side.
        const P2 beyond{b.x + jumpX, b.y + jumpY};
        double t = 1.0;
        if (jumpX != 0.0) t = std::min(t, ((jumpX > 0.0 ? 1.0 : 0.0) - a.x) / (beyond.x - a.x));
        if (jumpY != 0.0) t = std::min(t, ((jumpY > 0.0 ? 1.0 : 0.0) - a.y) / (beyond.y - a.y));
        t = std::clamp(t, 0.0, 1.0);
        P2 out{a.x + (beyond.x - a.x) * t, a.y + (beyond.y - a.y) * t};
        P2 in{out.x - jumpX, out.y - jumpY};
        for (P2* q : {&out, &in}) {
            q->x = std::clamp(q->x, 0.0, 1.0);
            q->y = std::clamp(q->y, 0.0, 1.0);
        }
        runs.back().push_back(out);
        runs.emplace_back();
        runs.back().push_back(in);
        runs.back().push_back(b);
    }
    if (closed && runs.size() > 1) {  // the last part runs on into the first
        Ring joined = runs.back();
        joined.insert(joined.end(), runs.front().begin() + 1, runs.front().end());
        runs.front() = std::move(joined);
        runs.pop_back();
    }
    std::vector<UvPath> cuts;
    for (const Ring& run : runs) {
        UvPath path;
        for (const P2& q : run) path.push_back(frame.fromUnit(q));
        if (path.size() >= 2) cuts.push_back(std::move(path));
    }
    return cuts;
}

Shell roundedAt(const Shell& shell, const Vec3& near, double radius) {
    const ShellTopology topology = shell.topology();
    std::size_t e = topology.edges.size();
    double least = 1e300;
    for (std::size_t k = 0; k < topology.edges.size(); ++k) {
        const double d = toPolyline(near, topology.edges[k].points);
        if (d < least) {
            least = d;
            e = k;
        }
    }
    if (e == topology.edges.size()) bad("nurbs::rounded: the shell has no edges");
    const ShellEdge& edge = topology.edges[e];
    if (edge.start != edge.end || edge.points.size() < 4) {
        cannot("nurbs::rounded: the edge does not run all the way round between two faces; only such edges can be rounded so far");
    }
    std::vector<std::size_t> users;
    for (std::size_t f = 0; f < topology.faces.size(); ++f) {
        for (const ShellLoop& loop : topology.faces[f]) {
            for (const std::pair<int, bool>& use : loop.edges) {
                if (static_cast<std::size_t>(use.first) == e) users.push_back(f);
            }
        }
    }
    if (users.size() != 2 || users[0] == users[1]) cannot("nurbs::rounded: the edge is not one between two faces");

    // At a point in the middle of the edge: on each face, which way the
    // outside is and which way the face lies.
    const Vec3 middle = edge.points[edge.points.size() / 2];
    struct Side {
        Vec3 outwards, into, du, dv;
        std::pair<double, double> uv;
    };
    const auto sideOf = [&](std::size_t f, const Vec3& middle) {
        const TrimmedSurface& face = shell.faces[f];
        const Frame frame = frameOf(face.surface);
        double nearest = 1e300;
        Side side;
        for (std::size_t loop = 0; loop <= face.holes.size(); ++loop) {
            const UvPath& path = loop == 0 ? face.outer : face.holes[loop - 1];
            const Ring ring = toRing(frame, path);
            const std::size_t n = ring.size();
            if (n < 3) continue;
            // A face goes round its outer loop anticlockwise and round its
            // holes clockwise: with itself on the left.
            const bool asGiven = (signedArea(ring) > 0.0) == (loop == 0);
            for (std::size_t i = 0; i < n; ++i) {
                const std::pair<double, double> uv = frame.fromUnit(ring[i]);
                const SurfacePoint here = face.surface.evaluate(uv.first, uv.second);
                const double d = (here.p - middle).length();
                if (d >= nearest) continue;
                P2 before = ring[(i + n - 1) % n], after = ring[(i + 1) % n];
                if (!asGiven) std::swap(before, after);
                const double tx = after.x - before.x, ty = after.y - before.y;
                // To the left of the way round, in the parameters, then in space.
                const Vec3 into = here.du * (-ty * frame.du) + here.dv * (tx * frame.dv);
                const Vec3 normal = cad::cross(here.du, here.dv);
                if (!(into.length() > 0.0) || !(normal.length() > 0.0)) continue;
                nearest = d;
                side.into = into.normalized();
                side.outwards = normal.normalized() * (shell.reversed[f] ? -1.0 : 1.0);
                side.du = here.du;
                side.dv = here.dv;
                side.uv = uv;
            }
        }
        if (!(nearest < 1e300)) cannot("nurbs::rounded: a face has no direction at the edge");
        return side;
    };
    const std::size_t fa = users[0], fb = users[1];
    const Side sideA = sideOf(fa, middle), sideB = sideOf(fb, middle);
    const double bendA = dot(sideA.into, sideB.outwards), bendB = dot(sideB.into, sideA.outwards);
    if (std::abs(bendA) < 0.02 || std::abs(bendB) < 0.02 || (bendA < 0.0) != (bendB < 0.0)) {
        cannot("nurbs::rounded: the faces meet too smoothly at the edge to round it");
    }
    const bool sticksOut = bendA < 0.0;

    // The ball rolls inside the material along an edge that sticks out,
    // outside it along one in a corner.
    FilletOptions options;
    options.flipA = sticksOut ? !shell.reversed[fa] : static_cast<bool>(shell.reversed[fa]);
    options.flipB = sticksOut ? !shell.reversed[fb] : static_cast<bool>(shell.reversed[fb]);
    // The ball is set down at places along the edge, a quarter of its
    // radius apart: its centre in the plane across the edge there, and
    // touching each face about where a ball in a straight corner of that
    // angle would.
    std::vector<Vec3> line = edge.points;
    if ((line.front() - line.back()).length() <= 2.0 * shell.tolerance) line.pop_back();
    std::vector<std::size_t> places;
    {
        double since = 1e300;
        for (std::size_t i = 0; i < line.size(); ++i) {
            if (i > 0) since += (line[i] - line[i - 1]).length();
            if (since < 0.25 * radius) continue;
            places.push_back(i);
            since = 0.0;
        }
        if (places.size() < 12) {
            places.clear();
            for (std::size_t i = 0; i < line.size(); ++i) places.push_back(i);
        }
    }
    std::vector<FilletSeed> seeds;
    for (std::size_t k = 0; k < places.size(); ++k) {
        // The direction of the edge from the places before and after: the
        // points of the edge itself are too close together to tell it well.
        const std::size_t count = places.size(), i = places[k];
        FilletSeed seed;
        seed.in = line[i];
        seed.across = line[places[(k + 1) % count]] - line[places[(k + count - 1) % count]];
        if (!(seed.across.length() > 0.0)) continue;
        const Side onA = sideOf(fa, seed.in), onB = sideOf(fb, seed.in);
        const double turn = std::acos(std::clamp(dot(onA.outwards, onB.outwards), -1.0, 1.0));
        const double away = radius * std::tan(0.5 * std::min(turn, 2.8));
        const auto moved = [&](const Side& side) {
            // The step in the parameters that goes `away` into the face.
            const Vec3 want = side.into * away;
            const double uu = dot(side.du, side.du), uv = dot(side.du, side.dv), vv = dot(side.dv, side.dv);
            const double det = uu * vv - uv * uv;
            if (!(det > 1e-12 * uu * vv)) return side.uv;
            const double ru = dot(side.du, want), rv = dot(side.dv, want);
            return std::pair<double, double>{side.uv.first + (ru * vv - rv * uv) / det, side.uv.second + (rv * uu - ru * uv) / det};
        };
        seed.uvA = moved(onA);
        seed.uvB = moved(onB);
        // In a straight corner the centre would be this far from the edge.
        seed.within = 1.5 * radius / std::cos(0.5 * std::min(turn, 2.8));
        seeds.push_back(seed);
    }
    const Fillet rolled = fillet(shell.faces[fa].surface, shell.faces[fb].surface, radius, seeds, true, options);
    const Fillet* chosen = &rolled;
    // Each face loses the strip between the edge and the line where the
    // ball touches it; the rounding surface runs through the points of
    // those lines.
    const double tolerance = shell.tolerance;
    std::vector<TrimmedSurface> faces;
    for (std::size_t f = 0; f < shell.faces.size(); ++f) {
        if (f != fa && f != fb) faces.push_back(shell.faces[f]);
    }
    for (const bool first : {true, false}) {
        const TrimmedSurface& face = shell.faces[first ? fa : fb];
        const std::vector<TrimmedSurface> pieces =
            divide(face, cutsAlong(face.surface, first ? chosen->uvA : chosen->uvB, true), 4.0 * tolerance);
        std::size_t kept = 0;
        for (const TrimmedSurface& piece : pieces) {
            bool atEdge = false;
            for (std::size_t loop = 0; loop <= piece.holes.size() && !atEdge; ++loop) {
                for (const std::pair<double, double>& uv : loop == 0 ? piece.outer : piece.holes[loop - 1]) {
                    if (toPolyline(piece.surface.at(uv.first, uv.second), edge.points) <= 8.0 * tolerance) {
                        atEdge = true;
                        break;
                    }
                }
            }
            if (atEdge) continue;
            faces.push_back(piece);
            ++kept;
        }
        if (kept == 0 || kept == pieces.size()) {
            cannot("nurbs::rounded: the line where the ball touches a face does not cut the strip along the edge off it (the radius is too large for the face?)");
        }
    }
    faces.push_back(trimmed(chosen->surface));
    Shell result = sew(std::move(faces), tolerance);
    if (!result.closed()) cannot("nurbs::rounded: the rounded edge does not fit the faces beside it");
    return result;
}

}  // namespace

Shell rounded(const Shell& shell, const std::vector<Vec3>& near, double radius) {
    if (shell.faces.empty()) bad("nurbs::rounded: the shell is empty");
    if (!shell.closed()) bad("nurbs::rounded: the shell must be closed");
    if (!(radius > 0.0)) bad("nurbs::rounded: the radius must be positive");
    Shell out = shell;
    for (const Vec3& where : near) out = roundedAt(out, where, radius);
    return out;
}

std::vector<Shell> Shell::parts() const {
    if (faces.empty()) return {};
    const ShellTopology topology = this->topology();
    // Faces that share an edge belong together.
    std::vector<int> group(faces.size());
    for (std::size_t f = 0; f < faces.size(); ++f) group[f] = static_cast<int>(f);
    const auto root = [&](int f) {
        while (group[static_cast<std::size_t>(f)] != f) f = group[static_cast<std::size_t>(f)];
        return f;
    };
    std::vector<int> user(topology.edges.size(), -1);
    for (std::size_t f = 0; f < faces.size(); ++f) {
        for (const ShellLoop& loop : topology.faces[f]) {
            for (const std::pair<int, bool>& use : loop.edges) {
                int& first = user[static_cast<std::size_t>(use.first)];
                if (first < 0) {
                    first = static_cast<int>(f);
                } else {
                    group[static_cast<std::size_t>(root(static_cast<int>(f)))] = root(first);
                }
            }
        }
    }
    std::map<int, std::size_t> place;
    std::vector<Shell> out;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        const int r = root(static_cast<int>(f));
        if (!place.count(r)) {
            place[r] = out.size();
            out.emplace_back();
            out.back().tolerance = tolerance;
        }
        Shell& part = out[place[r]];
        part.faces.push_back(faces[f]);
        part.reversed.push_back(reversed[f]);
    }
    // Open edges are counted for the whole only; a part of a closed shell is closed.
    if (!closed()) {
        for (Shell& part : out) {
            const Shell again = sew(part.faces, tolerance);
            part.openEdges = again.openEdges;
        }
    }
    return out;
}

// ---- flat faces and prisms

TrimmedSurface flat(const std::vector<Vec3>& outline) {
    std::vector<Vec3> points = outline;
    if (points.size() > 1 && (points.front() - points.back()).length() == 0.0) points.pop_back();
    if (points.size() < 3) bad("nurbs::flat: the outline needs at least three points");
    Vec3 centre;
    for (const Vec3& p : points) centre = centre + p;
    centre = centre / static_cast<double>(points.size());
    double size = 0.0;
    Vec3 normal;  // twice the area, along the normal (Newell)
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vec3 a = points[i] - centre, b = points[(i + 1) % points.size()] - centre;
        normal = normal + cad::cross(a, b);
        size = std::max(size, a.length());
    }
    if (!(normal.length() > 1e-12 * size * size)) bad("nurbs::flat: the outline encloses nothing");
    const Vec3 n = normal.normalized();
    Vec3 ex = points.front() - centre;
    ex = (ex - n * dot(ex, n));
    for (const Vec3& p : points) {  // the point furthest out gives the steadiest direction
        const Vec3 d = (p - centre) - n * dot(p - centre, n);
        if (d.length() > ex.length()) ex = d;
    }
    ex = ex.normalized();
    const Vec3 ey = cad::cross(n, ex);
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for (const Vec3& p : points) {
        const Vec3 d = p - centre;
        if (std::abs(dot(d, n)) > 1e-6 * size) bad("nurbs::flat: the outline does not lie in a plane");
        x0 = std::min(x0, dot(d, ex));
        x1 = std::max(x1, dot(d, ex));
        y0 = std::min(y0, dot(d, ey));
        y1 = std::max(y1, dot(d, ey));
    }
    // A plate a little larger than the outline, so that no edge of the
    // face is an edge of the plate.
    const double mx = 0.05 * (x1 - x0) + 0.013 * size, my = 0.05 * (y1 - y0) + 0.017 * size;
    x0 -= mx;
    x1 += mx;
    y0 -= my;
    y1 += my;
    const auto at = [&](double x, double y) { return centre + ex * x + ey * y; };
    TrimmedSurface face;
    face.surface = bilinear(at(x0, y0), at(x1, y0), at(x0, y1), at(x1, y1));
    const Surface& plate = face.surface;
    for (const Vec3& p : points) {
        const Vec3 d = p - centre;
        face.outer.emplace_back(plate.firstU() + (dot(d, ex) - x0) / (x1 - x0) * (plate.lastU() - plate.firstU()),
                                plate.firstV() + (dot(d, ey) - y0) / (y1 - y0) * (plate.lastV() - plate.firstV()));
    }
    return face;
}

std::vector<Vec3> polyline(const Curve& curve, double sag) {
    curve.validate();
    if (!(sag > 0.0)) bad("nurbs::polyline: the sag must be positive");
    std::vector<Vec3> out{curve.at(curve.knots.front())};
    // Span by span; each halved until its chords are close enough.
    const std::function<void(double, const Vec3&, double, const Vec3&, int)> between =
        [&](double t0, const Vec3& p0, double t1, const Vec3& p1, int depth) {
            const double tm = 0.5 * (t0 + t1);
            const Vec3 pm = curve.at(tm);
            const Vec3 q0 = curve.at(0.75 * t0 + 0.25 * t1), q1 = curve.at(0.25 * t0 + 0.75 * t1);
            const auto off = [&](const Vec3& q) {
                const Vec3 d = p1 - p0;
                const double l2 = dot(d, d);
                const Vec3 r = q - p0;
                return l2 > 0.0 ? (r - d * (dot(r, d) / l2)).length() : r.length();
            };
            if (depth < 12 && std::max({off(pm), off(q0), off(q1)}) > sag) {
                between(t0, p0, tm, pm, depth + 1);
                out.push_back(pm);
                between(tm, pm, t1, p1, depth + 1);
            }
        };
    for (std::size_t k = 0; k + 1 < curve.knots.size(); ++k) {
        const double t0 = curve.knots[k], t1 = curve.knots[k + 1];
        if (!(t1 > t0)) continue;
        // Twice at least: a span that comes back to where it began has no chord.
        const double tm = 0.5 * (t0 + t1);
        const Vec3 p0 = out.back(), pm = curve.at(tm), p1 = curve.at(t1);
        between(t0, p0, tm, pm, 0);
        out.push_back(pm);
        between(tm, pm, t1, p1, 0);
        out.push_back(p1);
    }
    return out;
}

Shell prism(const Curve& outline, const Vec3& along) {
    outline.validate();
    if (!(along.length() > 0.0)) bad("nurbs::prism: nowhere to push the outline");
    const Vec3 first = outline.at(outline.knots.front()), last = outline.at(outline.knots.back());
    double size = along.length();
    for (const Vec3& p : outline.points) size = std::max(size, (p - first).length());
    if ((first - last).length() > 1e-9 * size) bad("nurbs::prism: the outline is not closed");
    std::vector<Vec3> base = polyline(outline, 1e-5 * size);
    base.pop_back();  // the same as the first
    std::vector<Vec3> top = base;
    for (Vec3& p : top) p = p + along;
    // A wall for each smooth stretch of the outline. One surface round a
    // corner has a crease, and a line where it meets another surface
    // cannot be followed across a crease.
    std::vector<TrimmedSurface> faces;
    Curve rest = outline;
    const double range = outline.knots.back() - outline.knots.front();
    for (std::size_t k = static_cast<std::size_t>(outline.degree) + 1; k + 1 < outline.knots.size() - static_cast<std::size_t>(outline.degree); ++k) {
        const double t = outline.knots[k];
        if (t == outline.knots[k - 1] || !(t > rest.knots.front()) || !(t < rest.knots.back())) continue;
        const Vec3 here = outline.at(t);
        const Vec3 before = (here - outline.at(t - 1e-6 * range)).normalized();
        const Vec3 after = (outline.at(t + 1e-6 * range) - here).normalized();
        if (dot(before, after) > 0.99996) continue;  // within half a degree: no corner
        std::pair<Curve, Curve> parts = rest.split(t);
        faces.push_back(trimmed(extrude(parts.first, along)));
        rest = std::move(parts.second);
    }
    faces.push_back(trimmed(extrude(rest, along)));
    faces.push_back(flat(base));
    faces.push_back(flat(top));
    return sew(std::move(faces));
}

}  // namespace cad::nurbs

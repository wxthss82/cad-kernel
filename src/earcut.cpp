// Follows the algorithm and structure of earcut (https://github.com/mapbox/earcut):
//
// ISC License
//
// Copyright (c) 2016, Mapbox
//
// Permission to use, copy, modify, and/or distribute this software for any purpose
// with or without fee is hereby granted, provided that the above copyright notice
// and this permission notice appear in all copies.
//
// THE SOFTWARE IS PROVIDED "AS IS" AND ISC DISCLAIMS ALL WARRANTIES WITH REGARD TO
// THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS.
// IN NO EVENT SHALL ISC BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR
// CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA
// OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION,
// ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.

#include "earcut.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <stdexcept>

namespace cad::detail {
namespace {

struct Node {
    std::size_t i;  // index into the points
    double x, y;
    Node* prev = nullptr;
    Node* next = nullptr;
    std::int32_t z = 0;  // z-order of the point, for the index
    Node* prevZ = nullptr;
    Node* nextZ = nullptr;
    bool steiner = false;
};

// Twice the signed area of the triangle, negative where p, q, r turn
// counter-clockwise (a convex corner of a counter-clockwise loop).
double area(const Node* p, const Node* q, const Node* r) { return (q->y - p->y) * (r->x - q->x) - (q->x - p->x) * (r->y - q->y); }
bool equals(const Node* a, const Node* b) { return a->x == b->x && a->y == b->y; }
int sign(double v) { return v > 0.0 ? 1 : (v < 0.0 ? -1 : 0); }
bool onSegment(const Node* p, const Node* q, const Node* r) {
    return q->x <= std::max(p->x, r->x) && q->x >= std::min(p->x, r->x) && q->y <= std::max(p->y, r->y) && q->y >= std::min(p->y, r->y);
}
bool intersects(const Node* p1, const Node* q1, const Node* p2, const Node* q2) {
    const int o1 = sign(area(p1, q1, p2)), o2 = sign(area(p1, q1, q2)), o3 = sign(area(p2, q2, p1)), o4 = sign(area(p2, q2, q1));
    if (o1 != o2 && o3 != o4) return true;
    if (o1 == 0 && onSegment(p1, p2, q1)) return true;
    if (o2 == 0 && onSegment(p1, q2, q1)) return true;
    if (o3 == 0 && onSegment(p2, p1, q2)) return true;
    if (o4 == 0 && onSegment(p2, q1, q2)) return true;
    return false;
}
bool pointInTriangle(double ax, double ay, double bx, double by, double cx, double cy, double px, double py) {
    return (cx - px) * (ay - py) >= (ax - px) * (cy - py) && (ax - px) * (by - py) >= (bx - px) * (ay - py) && (bx - px) * (cy - py) >= (cx - px) * (by - py);
}
bool pointInTriangleExceptFirst(double ax, double ay, double bx, double by, double cx, double cy, double px, double py) {
    return !(ax == px && ay == py) && pointInTriangle(ax, ay, bx, by, cx, cy, px, py);
}
// Whether the diagonal from a towards b starts into the inside of the loop.
bool locallyInside(const Node* a, const Node* b) {
    return area(a->prev, a, a->next) < 0.0 ? area(a, b, a->next) >= 0.0 && area(a, a->prev, b) >= 0.0 : area(a, b, a->prev) < 0.0 || area(a, a->next, b) < 0.0;
}
bool middleInside(const Node* a, const Node* b) {
    const Node* p = a;
    bool inside = false;
    const double px = 0.5 * (a->x + b->x), py = 0.5 * (a->y + b->y);
    do {
        if (((p->y > py) != (p->next->y > py)) && p->next->y != p->y && (px < (p->next->x - p->x) * (py - p->y) / (p->next->y - p->y) + p->x)) inside = !inside;
        p = p->next;
    } while (p != a);
    return inside;
}
bool intersectsPolygon(const Node* a, const Node* b) {
    const Node* p = a;
    do {
        if (p->i != a->i && p->next->i != a->i && p->i != b->i && p->next->i != b->i && intersects(p, p->next, a, b)) return true;
        p = p->next;
    } while (p != a);
    return false;
}
bool isValidDiagonal(const Node* a, const Node* b) {
    return a->next->i != b->i && a->prev->i != b->i && !intersectsPolygon(a, b) &&
           ((locallyInside(a, b) && locallyInside(b, a) && middleInside(a, b) && (area(a->prev, a, b->prev) != 0.0 || area(a, b->prev, b) != 0.0)) ||
            (equals(a, b) && area(a->prev, a, a->next) > 0.0 && area(b->prev, b, b->next) > 0.0));
}
bool sectorContainsSector(const Node* m, const Node* p) { return area(m->prev, m, p->prev) < 0.0 && area(p->next, m, m->next) < 0.0; }

std::int32_t zOrder(double x0, double y0, double minX, double minY, double invSize) {
    auto x = static_cast<std::uint32_t>((x0 - minX) * invSize), y = static_cast<std::uint32_t>((y0 - minY) * invSize);
    x = (x | (x << 8)) & 0x00FF00FF;
    x = (x | (x << 4)) & 0x0F0F0F0F;
    x = (x | (x << 2)) & 0x33333333;
    x = (x | (x << 1)) & 0x55555555;
    y = (y | (y << 8)) & 0x00FF00FF;
    y = (y | (y << 4)) & 0x0F0F0F0F;
    y = (y | (y << 2)) & 0x33333333;
    y = (y | (y << 1)) & 0x55555555;
    return static_cast<std::int32_t>(x | (y << 1));
}

class Earcut {
public:
    Earcut(const std::vector<Vec2>& points) : points_(points) {}

    std::vector<std::array<std::size_t, 3>> run(const std::vector<std::vector<std::size_t>>& loops) {
        if (loops.empty() || loops[0].size() < 3) return {};
        Node* outer = linkedList(loops[0], true);
        if (outer == nullptr || outer->next == outer->prev) return {};
        std::size_t count = loops[0].size();
        if (loops.size() > 1) outer = eliminateHoles(loops, outer);
        for (std::size_t h = 1; h < loops.size(); ++h) count += loops[h].size();
        if (count > 80) {
            double minX = std::numeric_limits<double>::infinity(), minY = minX, maxX = -minX, maxY = -minX;
            for (const std::size_t i : loops[0]) {
                minX = std::min(minX, points_[i].x), minY = std::min(minY, points_[i].y);
                maxX = std::max(maxX, points_[i].x), maxY = std::max(maxY, points_[i].y);
            }
            const double size = std::max(maxX - minX, maxY - minY);
            minX_ = minX, minY_ = minY, invSize_ = size > 0.0 ? 32767.0 / size : 0.0;
        }
        earcutLinked(outer, 0);
        return std::move(triangles_);
    }

private:
    const std::vector<Vec2>& points_;
    std::deque<Node> nodes_;
    std::vector<std::array<std::size_t, 3>> triangles_;
    double minX_ = 0.0, minY_ = 0.0, invSize_ = 0.0;

    Node* make(std::size_t i, double x, double y) {
        nodes_.push_back(Node{i, x, y});
        return &nodes_.back();
    }
    Node* insert(std::size_t i, Node* last) {
        Node* p = make(i, points_[i].x, points_[i].y);
        if (last == nullptr) {
            p->prev = p->next = p;
        } else {
            p->next = last->next;
            p->prev = last;
            last->next->prev = p;
            last->next = p;
        }
        return p;
    }
    static void remove(Node* p) {
        p->next->prev = p->prev;
        p->prev->next = p->next;
        if (p->prevZ != nullptr) p->prevZ->nextZ = p->nextZ;
        if (p->nextZ != nullptr) p->nextZ->prevZ = p->prevZ;
    }

    // A ring through the loop, counter-clockwise for the outline and
    // clockwise for a hole, whichever way the loop was given.
    Node* linkedList(const std::vector<std::size_t>& loop, bool counterClockwise) {
        double twice = 0.0;
        for (std::size_t k = 0; k < loop.size(); ++k) {
            const Vec2& a = points_[loop[k]];
            const Vec2& b = points_[loop[(k + 1) % loop.size()]];
            twice += a.x * b.y - b.x * a.y;
        }
        Node* last = nullptr;
        if ((twice > 0.0) == counterClockwise) {
            for (const std::size_t i : loop) last = insert(i, last);
        } else {
            for (std::size_t k = loop.size(); k-- > 0;) last = insert(loop[k], last);
        }
        if (last != nullptr && equals(last, last->next)) {
            remove(last);
            last = last->next;
        }
        return last;
    }

    // Drops repeated points and straight corners.
    static Node* filterPoints(Node* start, Node* end = nullptr) {
        if (start == nullptr) return start;
        if (end == nullptr) end = start;
        Node* p = start;
        bool again = false;
        do {
            again = false;
            if (!p->steiner && (equals(p, p->next) || area(p->prev, p, p->next) == 0.0)) {
                remove(p);
                p = end = p->prev;
                if (p == p->next) break;
                again = true;
            } else {
                p = p->next;
            }
        } while (again || p != end);
        return end;
    }

    // Joins b to a by a pair of opposite edges, splitting the ring in two;
    // returns the copy of b in the second ring.
    Node* splitPolygon(Node* a, Node* b) {
        Node* a2 = make(a->i, a->x, a->y);
        Node* b2 = make(b->i, b->x, b->y);
        Node* an = a->next;
        Node* bp = b->prev;
        a->next = b;
        b->prev = a;
        a2->next = an;
        an->prev = a2;
        b2->next = a2;
        a2->prev = b2;
        bp->next = b2;
        b2->prev = bp;
        return b2;
    }

    static Node* leftmost(Node* start) {
        Node* p = start;
        Node* left = start;
        do {
            if (p->x < left->x || (p->x == left->x && p->y < left->y)) left = p;
            p = p->next;
        } while (p != start);
        return left;
    }

    Node* eliminateHoles(const std::vector<std::vector<std::size_t>>& loops, Node* outer) {
        std::vector<Node*> queue;
        for (std::size_t h = 1; h < loops.size(); ++h) {
            Node* list = linkedList(loops[h], false);
            if (list == nullptr) continue;
            if (list == list->next) list->steiner = true;
            queue.push_back(leftmost(list));
        }
        std::sort(queue.begin(), queue.end(), [](const Node* a, const Node* b) { return a->x != b->x ? a->x < b->x : a->y < b->y; });
        for (Node* hole : queue) {
            Node* bridge = findHoleBridge(hole, outer);
            if (bridge == nullptr) throw std::invalid_argument("cannot connect a hole to its outline");
            Node* reverse = splitPolygon(bridge, hole);
            filterPoints(reverse, reverse->next);
            outer = filterPoints(bridge, bridge->next);
        }
        return outer;
    }

    // The point of the outline a hole is joined to: along a ray to the left
    // from the hole's leftmost point, the nearest edge, and of the points
    // in the triangle that edge's end, the ray and the hole span, the one
    // at the smallest angle.
    static Node* findHoleBridge(Node* hole, Node* outer) {
        Node* p = outer;
        const double hx = hole->x, hy = hole->y;
        double qx = -std::numeric_limits<double>::infinity();
        Node* m = nullptr;
        do {
            if (hy <= p->y && hy >= p->next->y && p->next->y != p->y) {
                const double x = p->x + (hy - p->y) * (p->next->x - p->x) / (p->next->y - p->y);
                if (x <= hx && x > qx) {
                    qx = x;
                    m = p->x < p->next->x ? p : p->next;
                    if (x == hx) return m;
                }
            }
            p = p->next;
        } while (p != outer);
        if (m == nullptr) return nullptr;

        Node* stop = m;
        const double mx = m->x, my = m->y;
        double tanMin = std::numeric_limits<double>::infinity();
        p = m;
        do {
            if (hx >= p->x && p->x >= mx && hx != p->x && pointInTriangle(hy < my ? hx : qx, hy, mx, my, hy < my ? qx : hx, hy, p->x, p->y)) {
                const double tan = std::abs(hy - p->y) / (hx - p->x);
                if (locallyInside(p, hole) && (tan < tanMin || (tan == tanMin && (p->x > m->x || (p->x == m->x && sectorContainsSector(m, p)))))) {
                    m = p;
                    tanMin = tan;
                }
            }
            p = p->next;
        } while (p != stop);
        return m;
    }

    void indexCurve(Node* start) {
        Node* p = start;
        do {
            if (p->z == 0) p->z = zOrder(p->x, p->y, minX_, minY_, invSize_);
            p->prevZ = p->prev;
            p->nextZ = p->next;
            p = p->next;
        } while (p != start);
        p->prevZ->nextZ = nullptr;
        p->prevZ = nullptr;
        sortLinked(p);
    }

    // Merge sort of the z list.
    static Node* sortLinked(Node* list) {
        int inSize = 1;
        int numMerges = 0;
        do {
            Node* p = list;
            list = nullptr;
            Node* tail = nullptr;
            numMerges = 0;
            while (p != nullptr) {
                ++numMerges;
                Node* q = p;
                int pSize = 0;
                for (int i = 0; i < inSize; ++i) {
                    ++pSize;
                    q = q->nextZ;
                    if (q == nullptr) break;
                }
                int qSize = inSize;
                while (pSize > 0 || (qSize > 0 && q != nullptr)) {
                    Node* e = nullptr;
                    if (pSize != 0 && (qSize == 0 || q == nullptr || p->z <= q->z)) {
                        e = p;
                        p = p->nextZ;
                        --pSize;
                    } else {
                        e = q;
                        q = q->nextZ;
                        --qSize;
                    }
                    if (tail != nullptr) {
                        tail->nextZ = e;
                    } else {
                        list = e;
                    }
                    e->prevZ = tail;
                    tail = e;
                }
                p = q;
            }
            tail->nextZ = nullptr;
            inSize *= 2;
        } while (numMerges > 1);
        return list;
    }

    static bool isEar(const Node* ear) {
        const Node* a = ear->prev;
        const Node* b = ear;
        const Node* c = ear->next;
        if (area(a, b, c) >= 0.0) return false;
        const double x0 = std::min({a->x, b->x, c->x}), y0 = std::min({a->y, b->y, c->y}), x1 = std::max({a->x, b->x, c->x}), y1 = std::max({a->y, b->y, c->y});
        const Node* p = c->next;
        while (p != a) {
            if (p->x >= x0 && p->x <= x1 && p->y >= y0 && p->y <= y1 && pointInTriangleExceptFirst(a->x, a->y, b->x, b->y, c->x, c->y, p->x, p->y) &&
                area(p->prev, p, p->next) >= 0.0) {
                return false;
            }
            p = p->next;
        }
        return true;
    }

    bool isEarHashed(const Node* ear) const {
        const Node* a = ear->prev;
        const Node* b = ear;
        const Node* c = ear->next;
        if (area(a, b, c) >= 0.0) return false;
        const double x0 = std::min({a->x, b->x, c->x}), y0 = std::min({a->y, b->y, c->y}), x1 = std::max({a->x, b->x, c->x}), y1 = std::max({a->y, b->y, c->y});
        const std::int32_t minZ = zOrder(x0, y0, minX_, minY_, invSize_), maxZ = zOrder(x1, y1, minX_, minY_, invSize_);
        const auto blocks = [&](const Node* p) {
            return p->x >= x0 && p->x <= x1 && p->y >= y0 && p->y <= y1 && p != a && p != c && pointInTriangleExceptFirst(a->x, a->y, b->x, b->y, c->x, c->y, p->x, p->y) &&
                   area(p->prev, p, p->next) >= 0.0;
        };
        const Node* p = ear->prevZ;
        const Node* n = ear->nextZ;
        while (p != nullptr && p->z >= minZ && n != nullptr && n->z <= maxZ) {
            if (blocks(p)) return false;
            p = p->prevZ;
            if (blocks(n)) return false;
            n = n->nextZ;
        }
        while (p != nullptr && p->z >= minZ) {
            if (blocks(p)) return false;
            p = p->prevZ;
        }
        while (n != nullptr && n->z <= maxZ) {
            if (blocks(n)) return false;
            n = n->nextZ;
        }
        return true;
    }

    // Clips the two corners round a local self-intersection.
    Node* cureLocalIntersections(Node* start) {
        Node* p = start;
        do {
            Node* a = p->prev;
            Node* b = p->next->next;
            if (!equals(a, b) && intersects(a, p, p->next, b) && locallyInside(a, b) && locallyInside(b, a)) {
                triangles_.push_back({a->i, p->i, b->i});
                remove(p);
                remove(p->next);
                p = start = b;
            }
            p = p->next;
        } while (p != start);
        return filterPoints(p);
    }

    // Splits the ring along a valid diagonal and triangulates both halves.
    void splitEarcut(Node* start) {
        Node* a = start;
        do {
            Node* b = a->next->next;
            while (b != a->prev) {
                if (a->i != b->i && isValidDiagonal(a, b)) {
                    Node* c = splitPolygon(a, b);
                    a = filterPoints(a, a->next);
                    c = filterPoints(c, c->next);
                    earcutLinked(a, 0);
                    earcutLinked(c, 0);
                    return;
                }
                b = b->next;
            }
            a = a->next;
        } while (a != start);
    }

    void earcutLinked(Node* ear, int pass) {
        if (ear == nullptr) return;
        if (pass == 0 && invSize_ > 0.0) indexCurve(ear);
        Node* stop = ear;
        while (ear->prev != ear->next) {
            Node* prev = ear->prev;
            Node* next = ear->next;
            if (invSize_ > 0.0 ? isEarHashed(ear) : isEar(ear)) {
                triangles_.push_back({prev->i, ear->i, next->i});
                remove(ear);
                ear = next->next;
                stop = next->next;
                continue;
            }
            ear = next;
            if (ear == stop) {
                if (pass == 0) {
                    earcutLinked(filterPoints(ear), 1);
                } else if (pass == 1) {
                    earcutLinked(cureLocalIntersections(filterPoints(ear)), 2);
                } else {
                    splitEarcut(ear);
                }
                break;
            }
        }
    }
};

}  // namespace

std::vector<std::array<std::size_t, 3>> earcut(const std::vector<Vec2>& points, const std::vector<std::vector<std::size_t>>& loops) {
    return Earcut(points).run(loops);
}

}  // namespace cad::detail

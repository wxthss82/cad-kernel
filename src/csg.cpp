// Boolean operations on solids using BSP trees (after Naylor, Amanatides and
// Thibault, "Merging BSP Trees Yields Polyhedral Set Operations", 1990).

#include <memory>
#include <utility>
#include <vector>

#include "cad/solid.hpp"

namespace cad {
namespace {

enum : int { kCoplanar = 0, kFront = 1, kBack = 2, kSpanning = 3 };

// Classifies `poly` against `plane` and appends it (or its two halves) to the
// matching output lists.
void splitPolygon(const Plane& plane, const Polygon& poly, std::vector<Polygon>& coplanarFront,
                  std::vector<Polygon>& coplanarBack, std::vector<Polygon>& front,
                  std::vector<Polygon>& back) {
    int polygonType = kCoplanar;
    std::vector<int> types;
    types.reserve(poly.vertices.size());
    for (const auto& v : poly.vertices) {
        const double d = plane.signedDistance(v);
        const int type = d < -kPlaneEpsilon ? kBack : (d > kPlaneEpsilon ? kFront : kCoplanar);
        polygonType |= type;
        types.push_back(type);
    }

    switch (polygonType) {
        case kCoplanar:
            (dot(plane.normal, poly.plane.normal) > 0.0 ? coplanarFront : coplanarBack)
                .push_back(poly);
            break;
        case kFront:
            front.push_back(poly);
            break;
        case kBack:
            back.push_back(poly);
            break;
        default: {
            std::vector<Vec3> f;
            std::vector<Vec3> b;
            const std::size_t n = poly.vertices.size();
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t j = (i + 1) % n;
                const int ti = types[i];
                const int tj = types[j];
                const Vec3& vi = poly.vertices[i];
                const Vec3& vj = poly.vertices[j];
                if (ti != kBack) f.push_back(vi);
                if (ti != kFront) b.push_back(vi);
                if ((ti | tj) == kSpanning) {
                    const double t =
                        (plane.w - dot(plane.normal, vi)) / dot(plane.normal, vj - vi);
                    const Vec3 v = lerp(vi, vj, t);
                    f.push_back(v);
                    b.push_back(v);
                }
            }
            // Halves keep the parent's plane, which is more stable than
            // re-deriving it from thin slivers.
            if (f.size() >= 3) front.emplace_back(std::move(f), poly.plane);
            if (b.size() >= 3) back.emplace_back(std::move(b), poly.plane);
            break;
        }
    }
}

class Node {
public:
    Node() = default;
    explicit Node(std::vector<Polygon> polygons) { build(std::move(polygons)); }

    // Converts solid space to empty space and vice versa.
    void invert() {
        for (auto& p : polygons_) p.flip();
        plane_.flip();
        if (front_) front_->invert();
        if (back_) back_->invert();
        std::swap(front_, back_);
    }

    // Removes the parts of `polygons` that lie inside this tree's solid.
    std::vector<Polygon> clipPolygons(const std::vector<Polygon>& polygons) const {
        if (!hasPlane_) return polygons;
        std::vector<Polygon> front;
        std::vector<Polygon> back;
        for (const auto& p : polygons) splitPolygon(plane_, p, front, back, front, back);
        if (front_) front = front_->clipPolygons(front);
        if (back_) {
            back = back_->clipPolygons(back);
        } else {
            back.clear();
        }
        front.insert(front.end(), std::make_move_iterator(back.begin()),
                     std::make_move_iterator(back.end()));
        return front;
    }

    // Removes the parts of this tree's polygons that lie inside `other`.
    void clipTo(const Node& other) {
        polygons_ = other.clipPolygons(polygons_);
        if (front_) front_->clipTo(other);
        if (back_) back_->clipTo(other);
    }

    void collect(std::vector<Polygon>& out) const {
        out.insert(out.end(), polygons_.begin(), polygons_.end());
        if (front_) front_->collect(out);
        if (back_) back_->collect(out);
    }

    std::vector<Polygon> allPolygons() const {
        std::vector<Polygon> out;
        collect(out);
        return out;
    }

    void build(std::vector<Polygon> polygons) {
        if (polygons.empty()) return;
        if (!hasPlane_) {
            plane_ = polygons.front().plane;
            hasPlane_ = true;
        }
        std::vector<Polygon> front;
        std::vector<Polygon> back;
        for (const auto& p : polygons) splitPolygon(plane_, p, polygons_, polygons_, front, back);
        if (!front.empty()) {
            if (!front_) front_ = std::make_unique<Node>();
            front_->build(std::move(front));
        }
        if (!back.empty()) {
            if (!back_) back_ = std::make_unique<Node>();
            back_->build(std::move(back));
        }
    }

private:
    Plane plane_;
    bool hasPlane_ = false;
    std::vector<Polygon> polygons_;
    std::unique_ptr<Node> front_;
    std::unique_ptr<Node> back_;
};

}  // namespace

Solid Solid::unite(const Solid& other) const {
    if (empty()) return other;
    if (other.empty()) return *this;
    if (!bounds().overlaps(other.bounds())) {
        std::vector<Polygon> all = polygons_;
        all.insert(all.end(), other.polygons_.begin(), other.polygons_.end());
        return Solid(std::move(all));
    }
    Node a(polygons_);
    Node b(other.polygons_);
    a.clipTo(b);
    b.clipTo(a);
    b.invert();
    b.clipTo(a);
    b.invert();
    a.build(b.allPolygons());
    return Solid(a.allPolygons());
}

Solid Solid::subtract(const Solid& other) const {
    if (empty() || other.empty()) return *this;
    if (!bounds().overlaps(other.bounds())) return *this;
    Node a(polygons_);
    Node b(other.polygons_);
    a.invert();
    a.clipTo(b);
    b.clipTo(a);
    b.invert();
    b.clipTo(a);
    b.invert();
    a.build(b.allPolygons());
    a.invert();
    return Solid(a.allPolygons());
}

Solid Solid::intersect(const Solid& other) const {
    if (empty() || other.empty()) return Solid();
    if (!bounds().overlaps(other.bounds())) return Solid();
    Node a(polygons_);
    Node b(other.polygons_);
    a.invert();
    b.clipTo(a);
    b.invert();
    a.clipTo(b);
    b.clipTo(a);
    a.build(b.allPolygons());
    a.invert();
    return Solid(a.allPolygons());
}

}  // namespace cad

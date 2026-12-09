#include "cad/sdf.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "cad/mat4.hpp"
#include "cad/sweep.hpp"

namespace cad::sdf {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

AABB makeBounds(const Vec3& lo, const Vec3& hi) {
    AABB b;
    b.min = lo;
    b.max = hi;
    b.valid = true;
    return b;
}

AABB infiniteBounds() { return makeBounds({-kInf, -kInf, -kInf}, {kInf, kInf, kInf}); }

bool finite(const AABB& b) {
    return std::isfinite(b.min.x) && std::isfinite(b.min.y) && std::isfinite(b.min.z) &&
           std::isfinite(b.max.x) && std::isfinite(b.max.y) && std::isfinite(b.max.z);
}

AABB unionOf(const AABB& a, const AABB& b) {
    if (!a.valid) return b;
    if (!b.valid) return a;
    return makeBounds({std::min(a.min.x, b.min.x), std::min(a.min.y, b.min.y),
                       std::min(a.min.z, b.min.z)},
                      {std::max(a.max.x, b.max.x), std::max(a.max.y, b.max.y),
                       std::max(a.max.z, b.max.z)});
}

AABB intersectionOf(const AABB& a, const AABB& b) {
    if (!a.valid || !b.valid) return AABB{};
    const Vec3 lo{std::max(a.min.x, b.min.x), std::max(a.min.y, b.min.y),
                  std::max(a.min.z, b.min.z)};
    const Vec3 hi{std::min(a.max.x, b.max.x), std::min(a.max.y, b.max.y),
                  std::min(a.max.z, b.max.z)};
    if (lo.x > hi.x || lo.y > hi.y || lo.z > hi.z) return AABB{};
    return makeBounds(lo, hi);
}

AABB expanded(const AABB& b, double d) {
    if (!b.valid) return b;
    return makeBounds(b.min - Vec3{d, d, d}, b.max + Vec3{d, d, d});
}

// Moves a shape by a rigid transform; `inverse` maps world points back into
// the shape's own frame.
Field rigid(const Field& f, const Mat4& forward, const Mat4& inverse) {
    AABB bounds = f.bounds();
    if (bounds.valid) {
        if (!finite(bounds)) {
            bounds = infiniteBounds();
        } else {
            AABB moved;
            for (int i = 0; i < 8; ++i) {
                moved.expand(forward.transformPoint({(i & 1) ? bounds.max.x : bounds.min.x,
                                                     (i & 2) ? bounds.max.y : bounds.min.y,
                                                     (i & 4) ? bounds.max.z : bounds.min.z}));
            }
            bounds = moved;
        }
    }
    return Field([f, inverse](const Vec3& p) { return f(inverse.transformPoint(p)); }, bounds);
}

// Polynomial smooth minimum: equals min(a, b) when they differ by more than
// k and rounds the crease otherwise. 1-Lipschitz in both arguments.
double smoothMin(double a, double b, double k) {
    const double h = std::max(k - std::abs(a - b), 0.0) / k;
    return std::min(a, b) - h * h * k * 0.25;
}

double smoothMax(double a, double b, double k) { return -smoothMin(-a, -b, k); }

// Exact signed distance to a closed polygon; negative inside. With
// `skipAxisEdges`, edges lying on x = 0 decide inside from outside but are not
// surfaces to measure distance to: in a profile for revolving, the axis is
// interior, not a wall.
double polygonDistance(const std::vector<Vec2>& v, double px, double py, bool skipAxisEdges) {
    double d = kInf;
    double sign = 1.0;
    for (std::size_t i = 0, j = v.size() - 1; i < v.size(); j = i++) {
        const double ex = v[j].x - v[i].x;
        const double ey = v[j].y - v[i].y;
        const double wx = px - v[i].x;
        const double wy = py - v[i].y;
        if (!(skipAxisEdges && v[i].x == 0.0 && v[j].x == 0.0)) {
            const double t = std::clamp((wx * ex + wy * ey) / (ex * ex + ey * ey), 0.0, 1.0);
            const double bx = wx - ex * t;
            const double by = wy - ey * t;
            d = std::min(d, bx * bx + by * by);
        }
        const bool c1 = py >= v[i].y;
        const bool c2 = py < v[j].y;
        const bool c3 = ex * wy > ey * wx;
        if ((c1 && c2 && c3) || (!c1 && !c2 && !c3)) sign = -sign;
    }
    return sign * std::sqrt(d);
}

void validateProfile(const std::vector<Vec2>& profile, const char* what) {
    if (profile.size() < 3 || std::abs(signedArea(profile)) < 1e-14) {
        throw std::invalid_argument(what);
    }
}

}  // namespace

Field::Field(Fn fn, const AABB& bounds)
    : fn_(std::make_shared<const Fn>(std::move(fn))), bounds_(bounds) {}

bool Field::bounded() const { return !bounds_.valid || finite(bounds_); }

Field Field::translated(const Vec3& t) const {
    return rigid(*this, Mat4::translation(t), Mat4::translation(-t));
}

Field Field::rotated(const Vec3& axis, double angle) const {
    require(axis.length() > 0.0, "sdf: rotation axis must be non-zero");
    return rigid(*this, Mat4::rotation(axis, angle), Mat4::rotation(axis, -angle));
}

Field Field::mirrored(const Vec3& normal, double w) const {
    require(normal.length() > 0.0, "sdf: mirror normal must be non-zero");
    const Mat4 m = Mat4::reflection(normal, w);  // its own inverse
    return rigid(*this, m, m);
}

Field Field::scaled(double factor) const {
    require(factor > 0.0, "sdf: scale factor must be positive");
    AABB bounds = bounds_;
    if (bounds.valid) bounds = makeBounds(bounds.min * factor, bounds.max * factor);
    const Field f = *this;
    return Field([f, factor](const Vec3& p) { return f(p / factor) * factor; }, bounds);
}

Field Field::offset(double distance) const {
    const Field f = *this;
    return Field([f, distance](const Vec3& p) { return f(p) - distance; },
                 expanded(bounds_, std::max(distance, 0.0)));
}

Field Field::shell(double thickness) const {
    require(thickness > 0.0, "sdf: shell thickness must be positive");
    const Field f = *this;
    return Field(
        [f, thickness](const Vec3& p) {
            const double d = f(p);
            return std::max(d, -(d + thickness));
        },
        bounds_);
}

Field sphere(double radius) {
    require(radius > 0.0, "sdf::sphere: radius must be positive");
    return Field([radius](const Vec3& p) { return p.length() - radius; },
                 makeBounds({-radius, -radius, -radius}, {radius, radius, radius}));
}

Field roundedBox(const Vec3& size, double radius) {
    require(size.x > 0.0 && size.y > 0.0 && size.z > 0.0, "sdf::box: size must be positive");
    require(radius >= 0.0 && 2.0 * radius <= std::min({size.x, size.y, size.z}),
            "sdf::roundedBox: radius must be between 0 and half the smallest side");
    const Vec3 half = size / 2.0;
    const Vec3 inner = half - Vec3{radius, radius, radius};
    return Field(
        [inner, radius](const Vec3& p) {
            const Vec3 q{std::abs(p.x) - inner.x, std::abs(p.y) - inner.y,
                         std::abs(p.z) - inner.z};
            const Vec3 outside{std::max(q.x, 0.0), std::max(q.y, 0.0), std::max(q.z, 0.0)};
            return outside.length() + std::min(std::max({q.x, q.y, q.z}), 0.0) - radius;
        },
        makeBounds(-half, half));
}

Field box(const Vec3& size) { return roundedBox(size, 0.0); }

Field cylinder(double radius, double height) {
    require(radius > 0.0 && height > 0.0, "sdf::cylinder: radius and height must be positive");
    const double half = height / 2.0;
    return Field(
        [radius, half](const Vec3& p) {
            const double dr = std::hypot(p.x, p.y) - radius;
            const double dz = std::abs(p.z - half) - half;
            return std::min(std::max(dr, dz), 0.0) +
                   std::hypot(std::max(dr, 0.0), std::max(dz, 0.0));
        },
        makeBounds({-radius, -radius, 0.0}, {radius, radius, height}));
}

Field cone(double r1, double r2, double height) {
    require(r1 >= 0.0 && r2 >= 0.0 && (r1 > 0.0 || r2 > 0.0),
            "sdf::cone: radii must be non-negative and not both zero");
    require(height > 0.0, "sdf::cone: height must be positive");
    const double h = height / 2.0;
    const double rmax = std::max(r1, r2);
    return Field(
        [r1, r2, h](const Vec3& p) {
            const double qx = std::hypot(p.x, p.y);
            const double qy = p.z - h;
            const double k2x = r2 - r1;
            const double k2y = 2.0 * h;
            const double cax = qx - std::min(qx, qy < 0.0 ? r1 : r2);
            const double cay = std::abs(qy) - h;
            const double t = std::clamp(
                ((r2 - qx) * k2x + (h - qy) * k2y) / (k2x * k2x + k2y * k2y), 0.0, 1.0);
            const double cbx = qx - r2 + k2x * t;
            const double cby = qy - h + k2y * t;
            const double sign = (cbx < 0.0 && cay < 0.0) ? -1.0 : 1.0;
            return sign * std::sqrt(std::min(cax * cax + cay * cay, cbx * cbx + cby * cby));
        },
        makeBounds({-rmax, -rmax, 0.0}, {rmax, rmax, height}));
}

Field capsule(const Vec3& a, const Vec3& b, double radius) {
    require(radius > 0.0, "sdf::capsule: radius must be positive");
    AABB bounds;
    bounds.expand(a);
    bounds.expand(b);
    const Vec3 ab = b - a;
    const double len2 = ab.lengthSquared();
    return Field(
        [a, ab, len2, radius](const Vec3& p) {
            const Vec3 ap = p - a;
            const double t = len2 > 0.0 ? std::clamp(dot(ap, ab) / len2, 0.0, 1.0) : 0.0;
            return (ap - ab * t).length() - radius;
        },
        expanded(bounds, radius));
}

Field torus(double majorRadius, double minorRadius) {
    require(minorRadius > 0.0 && majorRadius > minorRadius,
            "sdf::torus: need majorRadius > minorRadius > 0");
    const double r = majorRadius + minorRadius;
    return Field(
        [majorRadius, minorRadius](const Vec3& p) {
            return std::hypot(std::hypot(p.x, p.y) - majorRadius, p.z) - minorRadius;
        },
        makeBounds({-r, -r, -minorRadius}, {r, r, minorRadius}));
}

Field halfSpace(const Vec3& normal, double w) {
    const double len = normal.length();
    require(len > 0.0, "sdf::halfSpace: normal must be non-zero");
    const Vec3 n = normal / len;
    const double d = w / len;
    return Field([n, d](const Vec3& p) { return dot(n, p) - d; }, infiniteBounds());
}

Field extrude(const std::vector<Vec2>& profile, double height) {
    validateProfile(profile, "sdf::extrude: profile needs 3 or more points and a non-zero area");
    require(height > 0.0, "sdf::extrude: height must be positive");
    AABB bounds;
    for (const auto& v : profile) {
        bounds.expand({v.x, v.y, 0.0});
        bounds.expand({v.x, v.y, height});
    }
    const double half = height / 2.0;
    return Field(
        [profile, half](const Vec3& p) {
            const double d2 = polygonDistance(profile, p.x, p.y, false);
            const double dz = std::abs(p.z - half) - half;
            return std::min(std::max(d2, dz), 0.0) +
                   std::hypot(std::max(d2, 0.0), std::max(dz, 0.0));
        },
        bounds);
}

Field revolve(const std::vector<Vec2>& profile) {
    validateProfile(profile, "sdf::revolve: profile needs 3 or more points and a non-zero area");
    double rmax = 0.0;
    double zmin = profile[0].y;
    double zmax = profile[0].y;
    for (const auto& v : profile) {
        require(v.x >= 0.0, "sdf::revolve: radius must be non-negative");
        rmax = std::max(rmax, v.x);
        zmin = std::min(zmin, v.y);
        zmax = std::max(zmax, v.y);
    }
    return Field(
        [profile](const Vec3& p) {
            return polygonDistance(profile, std::hypot(p.x, p.y), p.z, true);
        },
        makeBounds({-rmax, -rmax, zmin}, {rmax, rmax, zmax}));
}

Field unite(const Field& a, const Field& b) {
    return Field([a, b](const Vec3& p) { return std::min(a(p), b(p)); },
                 unionOf(a.bounds(), b.bounds()));
}

Field intersect(const Field& a, const Field& b) {
    return Field([a, b](const Vec3& p) { return std::max(a(p), b(p)); },
                 intersectionOf(a.bounds(), b.bounds()));
}

Field subtract(const Field& a, const Field& b) {
    return Field([a, b](const Vec3& p) { return std::max(a(p), -b(p)); }, a.bounds());
}

Field smoothUnite(const Field& a, const Field& b, double blend) {
    require(blend > 0.0, "sdf: blend must be positive");
    // The blend bulges past both shapes by at most blend / 4.
    return Field([a, b, blend](const Vec3& p) { return smoothMin(a(p), b(p), blend); },
                 expanded(unionOf(a.bounds(), b.bounds()), blend / 4.0));
}

Field smoothIntersect(const Field& a, const Field& b, double blend) {
    require(blend > 0.0, "sdf: blend must be positive");
    return Field([a, b, blend](const Vec3& p) { return smoothMax(a(p), b(p), blend); },
                 intersectionOf(a.bounds(), b.bounds()));
}

Field smoothSubtract(const Field& a, const Field& b, double blend) {
    require(blend > 0.0, "sdf: blend must be positive");
    return Field([a, b, blend](const Vec3& p) { return smoothMax(a(p), -b(p), blend); },
                 a.bounds());
}

Field linearPattern(const Field& shape, const Vec3& step, int count) {
    require(count >= 1, "sdf::linearPattern: count must be at least 1");
    Field result = shape;
    for (int i = 1; i < count; ++i) {
        result = unite(result, shape.translated(step * static_cast<double>(i)));
    }
    return result;
}

Field circularPattern(const Field& shape, const Vec3& axis, int count) {
    require(count >= 1, "sdf::circularPattern: count must be at least 1");
    Field result = shape;
    for (int i = 1; i < count; ++i) {
        result = unite(result, shape.rotated(axis, 2.0 * kPi * i / count));
    }
    return result;
}

Vec3 normalAt(const Field& f, const Vec3& p, double h) {
    return Vec3{f({p.x + h, p.y, p.z}) - f({p.x - h, p.y, p.z}),
                f({p.x, p.y + h, p.z}) - f({p.x, p.y - h, p.z}),
                f({p.x, p.y, p.z + h}) - f({p.x, p.y, p.z - h})}
        .normalized();
}

}  // namespace cad::sdf

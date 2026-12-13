// Boolean operations on B-Rep bodies.
//
// Each face of one body is cut along the curves in which its surface meets
// the surfaces of the other body. One point of every piece is then tested
// against the other body - inside, outside, or on its boundary - the pieces
// the operation wants are kept, and the result is sewn back into a body
// whose faces share their edges.
//
// What can be handled follows from the representation: edges are lines and
// circles, and a curved face is a rectangle in its surface's parameters. So
// the surfaces must meet in lines and circles, and a curved face can only be
// cut along its own circles and meridians. Everything else is refused.

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "brep_geom.hpp"
#include "cad/brep.hpp"

namespace cad::brep {
namespace {

using detail::distanceToSurface;
using detail::evaluate;
using detail::Local;
using detail::SurfacePoint;
using detail::toLocal;
using detail::vParameter;

constexpr double kTwoPi = 2.0 * kPi;
constexpr double kAngleTol = 1e-9;

double wrap(double a) {
    a = std::fmod(a, kTwoPi);
    return a < 0.0 ? a + kTwoPi : a;
}

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error("brep boolean: " + message);
}

// ---------------------------------------------------------------- 2D

struct P2 {
    double x = 0.0;
    double y = 0.0;
};
P2 operator+(const P2& a, const P2& b) { return {a.x + b.x, a.y + b.y}; }
P2 operator-(const P2& a, const P2& b) { return {a.x - b.x, a.y - b.y}; }
P2 operator*(const P2& a, double s) { return {a.x * s, a.y * s}; }
double dot2(const P2& a, const P2& b) { return a.x * b.x + a.y * b.y; }
double cross2(const P2& a, const P2& b) { return a.x * b.y - a.y * b.x; }
double norm(const P2& a) { return std::hypot(a.x, a.y); }
double angleOf(const P2& a) { return std::atan2(a.y, a.x); }
P2 onUnitCircle(double angle) { return {std::cos(angle), std::sin(angle)}; }
P2 normalized(const P2& a) {
    const double n = norm(a);
    return n > 0.0 ? a * (1.0 / n) : P2{};
}

void lineLine(const P2& p1, const P2& d1, const P2& p2, const P2& d2, std::vector<P2>& out) {
    const double den = cross2(d1, d2);
    if (std::abs(den) < 1e-12) return;  // parallel, or the same line
    out.push_back(p1 + d1 * (cross2(p2 - p1, d2) / den));
}

// A line that only grazes the circle gives its one point of contact.
void lineCircle(const P2& p, const P2& d, const P2& c, double r, double tol,
                std::vector<P2>& out) {
    const P2 foot = p + d * dot2(c - p, d);
    const double dist = norm(c - foot);
    if (dist > r + tol) return;
    const double h2 = r * r - dist * dist;
    if (dist > r - tol || h2 <= 0.0) {
        out.push_back(foot);
        return;
    }
    const double h = std::sqrt(h2);
    out.push_back(foot - d * h);
    out.push_back(foot + d * h);
}

void circleCircle(const P2& c1, double r1, const P2& c2, double r2, double tol,
                  std::vector<P2>& out) {
    const P2 d = c2 - c1;
    const double dist = norm(d);
    if (dist < tol) return;  // concentric: apart, or the same circle
    if (dist > r1 + r2 + tol || dist < std::abs(r1 - r2) - tol) return;
    const P2 e = d * (1.0 / dist);
    const double along = (dist * dist + r1 * r1 - r2 * r2) / (2.0 * dist);
    const P2 foot = c1 + e * along;
    const double h2 = r1 * r1 - along * along;
    if (dist > r1 + r2 - tol || dist < std::abs(r1 - r2) + tol || h2 <= 0.0) {
        out.push_back(foot);
        return;
    }
    const double h = std::sqrt(h2);
    out.push_back(foot + P2{-e.y, e.x} * h);
    out.push_back(foot - P2{-e.y, e.x} * h);
}

// ---------------------------------------------------------------- surfaces

bool parallel(const Vec3& a, const Vec3& b) { return std::abs(dot(a, b)) > 1.0 - 1e-12; }
bool perpendicular(const Vec3& a, const Vec3& b) { return std::abs(dot(a, b)) < 1e-9; }

double distanceToLine(const Vec3& p, const Vec3& onLine, const Vec3& dir) {
    const Vec3 q = p - onLine;
    return (q - dir * dot(q, dir)).length();
}

// A line (origin + t dir) or a circle (centre origin, axis dir).
struct Curve3 {
    bool circle = false;
    Vec3 origin;
    Vec3 dir;
    double radius = 0.0;
    // Lines: the stretch, in mm along dir from origin, outside which the
    // line cannot lie on the faces it was cut from (unbounded when unknown).
    double from = -std::numeric_limits<double>::infinity();
    double to = std::numeric_limits<double>::infinity();
};

struct Axis {
    Vec3 point;
    Vec3 dir;
};

// Cylinders, cones and tori turn about one fixed axis. A plane is a surface
// of revolution about any line along its normal, a sphere about any line
// through its centre.
bool hasFixedAxis(const Surface& s) {
    return s.type != SurfaceType::Plane && s.type != SurfaceType::Sphere;
}

bool commonAxis(const Surface& a, const Surface& b, double tol, Axis& axis) {
    const bool fa = hasFixedAxis(a);
    const bool fb = hasFixedAxis(b);
    if (fa || fb) {
        const Surface& fixed = fa ? a : b;
        const Surface& other = fa ? b : a;
        const bool fits =
            other.type == SurfaceType::Plane
                ? parallel(other.frame.z, fixed.frame.z)
                : (other.type == SurfaceType::Sphere || parallel(other.frame.z, fixed.frame.z)) &&
                      distanceToLine(other.frame.origin, fixed.frame.origin, fixed.frame.z) <= tol;
        if (!fits) return false;
        axis = {fixed.frame.origin, fixed.frame.z};
        return true;
    }
    if (a.type == SurfaceType::Plane && b.type == SurfaceType::Plane) return false;
    if (a.type == SurfaceType::Sphere && b.type == SurfaceType::Sphere) {
        const Vec3 d = b.frame.origin - a.frame.origin;
        axis = {a.frame.origin, d.length() > tol ? d.normalized() : a.frame.z};
        return true;
    }
    const Surface& plane = a.type == SurfaceType::Plane ? a : b;
    const Surface& sphere = a.type == SurfaceType::Plane ? b : a;
    axis = {sphere.frame.origin, plane.frame.z};
    return true;
}

// The outline of a surface of revolution in the half plane (distance from
// the axis, height along it): a line or a circle.
struct Profile {
    bool circle = false;
    P2 p;  // a point of the line, or the centre
    P2 d;  // direction of the line
    double r = 0.0;
};

Profile profileOf(const Surface& s, const Axis& axis) {
    const double h = dot(s.frame.origin - axis.point, axis.dir);
    switch (s.type) {
        case SurfaceType::Spline:  // refused before this is reached
            break;
        case SurfaceType::Plane:
            return {false, {0.0, h}, {1.0, 0.0}, 0.0};
        case SurfaceType::Cylinder:
            return {false, {s.radius, 0.0}, {0.0, 1.0}, 0.0};
        case SurfaceType::Cone: {
            const double slope =
                std::tan(s.semiAngle) * (dot(s.frame.z, axis.dir) > 0.0 ? 1.0 : -1.0);
            return {false, {s.radius, h}, normalized({slope, 1.0}), 0.0};
        }
        case SurfaceType::Sphere:
            return {true, {0.0, h}, {}, s.radius};
        case SurfaceType::Torus:
            return {true, {s.radius, h}, {}, s.minorRadius};
    }
    return {};
}

// The curves two surfaces have in common. False when they are not lines and
// circles. Surfaces that coincide or miss each other give no curves.
bool intersectSurfaces(const Surface& a, const Surface& b, double tol, std::vector<Curve3>& out) {
    Axis axis;
    if (commonAxis(a, b, tol, axis)) {
        // Circles about the axis, where the two outlines cross.
        const Profile pa = profileOf(a, axis);
        const Profile pb = profileOf(b, axis);
        std::vector<P2> points;
        if (!pa.circle && !pb.circle) {
            lineLine(pa.p, pa.d, pb.p, pb.d, points);
        } else if (pa.circle && pb.circle) {
            circleCircle(pa.p, pa.r, pb.p, pb.r, tol, points);
        } else {
            const Profile& line = pa.circle ? pb : pa;
            const Profile& circle = pa.circle ? pa : pb;
            lineCircle(line.p, line.d, circle.p, circle.r, tol, points);
        }
        for (const P2& q : points) {
            if (q.x > tol) out.push_back({true, axis.point + axis.dir * q.y, axis.dir, q.x});
        }
        return true;
    }
    if (b.type == SurfaceType::Plane && a.type != SurfaceType::Plane) {
        return intersectSurfaces(b, a, tol, out);
    }
    if (a.type == SurfaceType::Plane) {
        const Vec3& n = a.frame.z;
        const Vec3& z = b.frame.z;
        switch (b.type) {
            case SurfaceType::Spline:  // refused before this is reached
                break;
            case SurfaceType::Plane: {
                const Vec3 d = cross(n, z);
                if (d.length() < 1e-9) return true;  // parallel
                const Vec3 dir = d.normalized();
                const Vec3 across = cross(dir, n);  // in plane a, square to the line
                const double t = dot(b.frame.origin - a.frame.origin, z) / dot(across, z);
                out.push_back({false, a.frame.origin + across * t, dir, 0.0});
                return true;
            }
            case SurfaceType::Cylinder: {
                if (!perpendicular(n, z)) return false;  // a slanted cut: an ellipse
                const double d = dot(b.frame.origin - a.frame.origin, n);
                if (std::abs(d) > b.radius + tol) return true;
                const Vec3 foot = b.frame.origin - n * d;
                const double h2 = b.radius * b.radius - d * d;
                if (std::abs(d) > b.radius - tol || h2 <= 0.0) {
                    out.push_back({false, foot, z, 0.0});
                    return true;
                }
                const Vec3 w = cross(z, n) * std::sqrt(h2);
                out.push_back({false, foot + w, z, 0.0});
                out.push_back({false, foot - w, z, 0.0});
                return true;
            }
            case SurfaceType::Cone: {
                // Only a plane through the axis gives lines.
                if (!perpendicular(n, z) || std::abs(dot(b.frame.origin - a.frame.origin, n)) > tol) {
                    return false;
                }
                const Vec3 e = cross(z, n);
                const double k = std::tan(b.semiAngle);
                out.push_back({false, b.frame.origin + e * b.radius, (z + e * k).normalized(), 0.0});
                out.push_back({false, b.frame.origin - e * b.radius, (z - e * k).normalized(), 0.0});
                return true;
            }
            case SurfaceType::Torus: {
                if (!perpendicular(n, z) || std::abs(dot(b.frame.origin - a.frame.origin, n)) > tol) {
                    return false;
                }
                const Vec3 e = cross(z, n);
                out.push_back({true, b.frame.origin + e * b.radius, n, b.minorRadius});
                out.push_back({true, b.frame.origin - e * b.radius, n, b.minorRadius});
                return true;
            }
            case SurfaceType::Sphere:
                break;  // always has a common axis with a plane
        }
        return false;
    }
    if (a.type == SurfaceType::Cylinder && b.type == SurfaceType::Cylinder &&
        parallel(a.frame.z, b.frame.z)) {
        // Parallel cylinders: the lines through the crossings of two circles.
        const Vec3 x = a.frame.x;
        const Vec3 y = a.frame.y();
        const Vec3 d = b.frame.origin - a.frame.origin;
        std::vector<P2> points;
        circleCircle({0.0, 0.0}, a.radius, {dot(d, x), dot(d, y)}, b.radius, tol, points);
        for (const P2& q : points) {
            out.push_back({false, a.frame.origin + x * q.x + y * q.y, a.frame.z, 0.0});
        }
        return true;
    }
    return false;
}

// ---------------------------------------------------------------- faces

// One boundary edge of a planar face, in the face's own 2D frame.
struct Boundary2 {
    bool arc = false;
    P2 a, b;  // in the direction the loop runs
    P2 c;
    double r = 0.0;
    double t0 = 0.0;    // angle where the arc starts when followed counter-clockwise
    double span = 0.0;
    bool ccw = true;    // the loop runs along the arc counter-clockwise
};

// A circle of radius r about c in the plane with normal n, fattened by pad.
// The blobs of a face together contain it.
struct Blob {
    Vec3 c;
    double r = 0.0;
    Vec3 n;
    double pad = 0.0;
};

struct FaceInfo {
    const Face* face = nullptr;
    AABB box;  // may be generous
    std::vector<Blob> blobs;
    // Planar faces: a 2D frame seen from outside the solid.
    Vec3 origin, su, tv, normal;
    std::vector<Boundary2> boundary;

    P2 to2(const Vec3& p) const {
        const Vec3 q = p - origin;
        return {dot(q, su), dot(q, tv)};
    }
    Vec3 to3(const P2& q) const { return origin + su * q.x + tv * q.y; }
};

double parallelRadius(const Surface& s, double v) {
    switch (s.type) {
        case SurfaceType::Spline:  // refused before this is reached
            break;
        case SurfaceType::Cylinder:
            return s.radius;
        case SurfaceType::Cone:
            return s.radius + v * std::tan(s.semiAngle);
        case SurfaceType::Sphere:
            return s.radius * std::cos(v);
        case SurfaceType::Torus:
            return s.radius + s.minorRadius * std::cos(v);
        case SurfaceType::Plane:
            break;
    }
    return 0.0;
}

double parallelHeight(const Surface& s, double v) {
    if (s.type == SurfaceType::Sphere) return s.radius * std::sin(v);
    if (s.type == SurfaceType::Torus) return s.minorRadius * std::sin(v);
    return v;
}

// A length that says how big a curved face is across: its largest radius.
double faceScale(const Face& face) {
    const Surface& s = face.surface;
    if (s.type != SurfaceType::Cone) return std::max(s.radius, 1e-12);
    return std::max({std::abs(parallelRadius(s, face.v0)), std::abs(parallelRadius(s, face.v1)),
                     1e-12});
}

FaceInfo makeInfo(const Body& body, const Face& face) {
    FaceInfo info;
    info.face = &face;
    const Surface& s = face.surface;
    const auto grow = [&](const Vec3& centre, double r) {
        info.box.expand(centre - Vec3{r, r, r});
        info.box.expand(centre + Vec3{r, r, r});
    };
    switch (s.type) {
        case SurfaceType::Plane:
            break;
        case SurfaceType::Sphere:
            grow(s.frame.origin, s.radius);
            info.blobs.push_back({s.frame.origin, 0.0, s.frame.z, s.radius});
            return info;
        case SurfaceType::Torus:
            grow(s.frame.origin, s.radius + s.minorRadius);
            info.blobs.push_back({s.frame.origin, s.radius, s.frame.z, s.minorRadius});
            return info;
        default: {
            const double r = faceScale(face);
            for (const double v : {face.v0, face.v1}) {
                const Vec3 centre = s.frame.origin + s.frame.z * v;
                grow(centre, r);
                info.blobs.push_back({centre, std::abs(parallelRadius(s, v)), s.frame.z, 0.0});
            }
            return info;
        }
    }
    info.normal = face.sameSense ? s.frame.z : -s.frame.z;
    info.origin = s.frame.origin;
    info.su = s.frame.x;
    info.tv = cross(info.normal, info.su);
    for (const Loop& loop : face.loops) {
        for (const OrientedEdge& oe : loop.edges) {
            const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
            const Vec3& from = body.vertices[static_cast<std::size_t>(oe.forward ? e.start : e.end)];
            const Vec3& to = body.vertices[static_cast<std::size_t>(oe.forward ? e.end : e.start)];
            Boundary2 d;
            d.a = info.to2(from);
            d.b = info.to2(to);
            info.box.expand(from);
            info.box.expand(to);
            info.blobs.push_back({from, 0.0, info.normal, 0.0});
            if (e.type == CurveType::Circle) {
                d.arc = true;
                d.c = info.to2(e.frame.origin);
                d.r = e.radius;
                d.span = e.t1 - e.t0;
                d.ccw = (dot(e.frame.z, info.normal) > 0.0) == oe.forward;
                d.t0 = angleOf((d.ccw ? d.a : d.b) - d.c);
                grow(e.frame.origin, e.radius);
                info.blobs.push_back({e.frame.origin, e.radius, info.normal, 0.0});
            }
            info.boundary.push_back(d);
        }
    }
    return info;
}

bool boxesNear(const AABB& a, const AABB& b, double tol) {
    if (!a.valid || !b.valid) return false;
    return a.min.x <= b.max.x + tol && b.min.x <= a.max.x + tol && a.min.y <= b.max.y + tol &&
           b.min.y <= a.max.y + tol && a.min.z <= b.max.z + tol && b.min.z <= a.max.z + tol;
}

// The extent along d of the arc centre + r (cos t x + sin t y), t0 <= t <= t1.
void arcExtent(const Vec3& centre, const Vec3& x, const Vec3& y, double r, double t0, double t1,
               const Vec3& d, double& lo, double& hi) {
    const double base = dot(centre, d);
    const double dx = dot(x, d);
    const double dy = dot(y, d);
    const auto take = [&](double t) {
        const double value = base + r * (std::cos(t) * dx + std::sin(t) * dy);
        lo = std::min(lo, value);
        hi = std::max(hi, value);
    };
    take(t0);
    take(t1);
    const double peak = std::atan2(dy, dx);
    for (const double turn : {peak, peak + kPi}) {
        double t = turn;
        while (t < t0) t += kTwoPi;
        while (t > t0 + kTwoPi) t -= kTwoPi;
        if (t <= t1) take(t);
    }
}

// The extent of a curved face along a direction. Exact for cylinders, cones
// and spheres; for a torus possibly a little generous.
bool extentAlong(const Face& face, const Vec3& d, double& lo, double& hi) {
    const Surface& s = face.surface;
    const Frame& f = s.frame;
    lo = std::numeric_limits<double>::max();
    hi = -lo;
    if (s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone) {
        // The face lies between its two end arcs.
        for (const double v : {face.v0, face.v1}) {
            arcExtent(f.origin + f.z * v, f.x, f.y(), std::abs(parallelRadius(s, v)), face.u0,
                      face.u1, d, lo, hi);
        }
        return true;
    }
    if (s.type == SurfaceType::Torus) {
        // Distance from the axis and height each stay within a range over
        // the face, and so does the part of d that the angle picks up.
        double rlo = lo, rhi = hi, zlo = lo, zhi = hi, glo = lo, ghi = hi;
        arcExtent({s.radius, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, s.minorRadius, face.v0,
                  face.v1, {1.0, 0.0, 0.0}, rlo, rhi);
        arcExtent({}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, s.minorRadius, face.v0, face.v1,
                  {0.0, 1.0, 0.0}, zlo, zhi);
        arcExtent({}, f.x, f.y(), 1.0, face.u0, face.u1, d, glo, ghi);
        const double dz = dot(f.z, d);
        const double base = dot(f.origin, d);
        lo = base + std::min(zlo * dz, zhi * dz) +
             std::min({rlo * glo, rlo * ghi, rhi * glo, rhi * ghi});
        hi = base + std::max(zlo * dz, zhi * dz) +
             std::max({rlo * glo, rlo * ghi, rhi * glo, rhi * ghi});
        return true;
    }
    if (s.type != SurfaceType::Sphere) return false;
    // The four sides, and the two points that look straight along d if the
    // face holds them.
    for (const double v : {face.v0, face.v1}) {
        arcExtent(f.origin + f.z * (s.radius * std::sin(v)), f.x, f.y(), s.radius * std::cos(v),
                  face.u0, face.u1, d, lo, hi);
    }
    for (const double u : {face.u0, face.u1}) {
        arcExtent(f.origin, f.x * std::cos(u) + f.y() * std::sin(u), f.z, s.radius, face.v0,
                  face.v1, d, lo, hi);
    }
    for (const double sign : {1.0, -1.0}) {
        const Vec3 n = d.normalized() * sign;
        const double v = std::asin(std::clamp(dot(n, f.z), -1.0, 1.0));
        double u = std::atan2(dot(n, f.y()), dot(n, f.x));
        while (u < face.u0) u += kTwoPi;
        if (v >= face.v0 && v <= face.v1 && u <= face.u1) {
            lo = std::min(lo, dot(f.origin + n * s.radius, d));
            hi = std::max(hi, dot(f.origin + n * s.radius, d));
        }
    }
    return true;
}

// The least and greatest distance of a curved face from its own axis.
void radialRange(const Face& face, double& lo, double& hi) {
    const Surface& s = face.surface;
    lo = std::numeric_limits<double>::max();
    hi = -lo;
    if (s.type == SurfaceType::Torus) {
        arcExtent({s.radius, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, s.minorRadius, face.v0,
                  face.v1, {1.0, 0.0, 0.0}, lo, hi);
    } else if (s.type == SurfaceType::Sphere) {
        arcExtent({}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, s.radius, face.v0, face.v1,
                  {1.0, 0.0, 0.0}, lo, hi);
    } else {
        for (const double v : {face.v0, face.v1}) {
            lo = std::min(lo, std::abs(parallelRadius(s, v)));
            hi = std::max(hi, std::abs(parallelRadius(s, v)));
        }
    }
}

// Whether two curved faces stay clear of each other, or at most touch along
// a line or at a point of their borders. Seen along two directions, each
// face then lies wholly to its own side; a smooth face reaches such a corner
// only with its border, so neither face cuts the other.
bool onlyTouching(const Face& a, const Face& b, double tol) {
    const Vec3 e1 = a.surface.frame.z;
    Vec3 e2 = b.surface.frame.z - e1 * dot(b.surface.frame.z, e1);
    if (e2.length() < 1e-9) {
        // Parallel axes: look from one axis towards the other.
        const Vec3 across = b.surface.frame.origin - a.surface.frame.origin;
        e2 = across - e1 * dot(across, e1);
        // One face may ring the other without coming near it: compare how
        // far each reaches from the axis of the other.
        const double between = e2.length();
        const Face* faces[2] = {&a, &b};
        for (int k = 0; k < 2; ++k) {
            double ownLo, ownHi, otherLo, otherHi;
            radialRange(*faces[k], ownLo, ownHi);
            radialRange(*faces[1 - k], otherLo, otherHi);
            const double nearest = between > otherHi   ? between - otherHi
                                   : between < otherLo ? otherLo - between
                                                       : 0.0;
            if (nearest > ownHi + tol || between + otherHi < ownLo - tol) return true;
        }
        if (e2.length() < 1e-9) e2 = a.surface.frame.x;
    }
    e2 = e2.normalized();
    int apart = 0;
    for (const Vec3& d : {e1, e2, cross(e1, e2)}) {
        double alo, ahi, blo, bhi;
        if (!extentAlong(a, d, alo, ahi) || !extentAlong(b, d, blo, bhi)) return false;
        if (ahi < blo - tol || bhi < alo - tol) return true;
        if (ahi <= blo + tol || bhi <= alo + tol) ++apart;
    }
    return apart >= 2;
}

// Whether a face lies wholly to one side of a flat face's plane.
bool clearOfPlane(const FaceInfo& flat, const FaceInfo& other, double tol) {
    const Vec3& n = flat.normal;
    const double offset = dot(flat.origin, n);
    double lo = std::numeric_limits<double>::max();
    double hi = -lo;
    for (const Blob& b : other.blobs) {
        const double across = dot(b.n, n);
        const double reach = b.r * std::sqrt(std::max(0.0, 1.0 - across * across)) + b.pad;
        lo = std::min(lo, dot(b.c, n) - reach);
        hi = std::max(hi, dot(b.c, n) + reach);
    }
    return lo > offset + tol || hi < offset - tol;
}

// The extent of any face along a direction; generous where a flat face has
// arcs in its border.
bool faceExtent(const FaceInfo& info, const Vec3& d, double& lo, double& hi) {
    if (info.face->surface.type != SurfaceType::Plane) return extentAlong(*info.face, d, lo, hi);
    lo = std::numeric_limits<double>::max();
    hi = -lo;
    for (const Blob& b : info.blobs) {
        const double across = dot(b.n, d);
        const double reach = b.r * std::sqrt(std::max(0.0, 1.0 - across * across)) + b.pad;
        lo = std::min(lo, dot(b.c, d) - reach);
        hi = std::max(hi, dot(b.c, d) + reach);
    }
    return !info.blobs.empty();
}

// Whether a curved face and another face stay clear of each other or at
// most touch along their borders, judged by their extents along the axes of
// the curved face's frame (see onlyTouching).
bool apartAlongFrame(const FaceInfo& curved, const FaceInfo& other, double tol) {
    const Frame& f = curved.face->surface.frame;
    int touching = 0;
    for (const Vec3& d : {f.x, f.y(), f.z}) {
        double alo, ahi, blo, bhi;
        if (!faceExtent(curved, d, alo, ahi) || !faceExtent(other, d, blo, bhi)) return false;
        if (ahi < blo - tol || bhi < alo - tol) return true;
        if (ahi <= blo + tol || bhi <= alo + tol) ++touching;
    }
    return touching >= 2;
}

// Whether a curve stays clear of a face, judged by extents along the axes
// of the face's frame. The curve where two surfaces meet often misses the
// faces that lie on them.
bool curveMisses(const Curve3& c, const FaceInfo& info, double tol) {
    const Frame& f = info.face->surface.frame;
    for (const Vec3& d : {f.x, f.y(), f.z}) {
        double lo, hi;
        if (!faceExtent(info, d, lo, hi)) return false;
        const double along = dot(c.dir.normalized(), d);
        double reach = 0.0;
        if (c.circle) {
            reach = c.radius * std::sqrt(std::max(0.0, 1.0 - along * along));
        } else if (std::abs(along) > 1e-12) {
            continue;  // a line runs on for ever this way
        }
        const double at = dot(c.origin, d);
        if (at + reach < lo - tol || at - reach > hi + tol) return true;
    }
    return false;
}

double signedAngle(const P2& a, const P2& b) { return std::atan2(cross2(a, b), dot2(a, b)); }

// How many times a boundary winds around a point, as an angle. The angle an
// arc sweeps is that of its chord, plus a full turn when the point lies
// between the two.
double winding(const std::vector<Boundary2>& boundary, const P2& q) {
    double total = 0.0;
    for (const Boundary2& d : boundary) {
        if (!d.arc) {
            total += signedAngle(d.a - q, d.b - q);
            continue;
        }
        const P2& first = d.ccw ? d.a : d.b;
        const P2& second = d.ccw ? d.b : d.a;
        const bool inCircle = norm(q - d.c) < d.r;
        double swept;
        if (d.span >= kTwoPi - 1e-9) {
            swept = inCircle ? kTwoPi : 0.0;
        } else {
            swept = signedAngle(first - q, second - q);
            if (inCircle && cross2(second - first, q - first) < 0.0) swept += kTwoPi;
        }
        total += d.ccw ? swept : -swept;
    }
    return total;
}

bool inRegion(const std::vector<Boundary2>& boundary, const P2& q) {
    return std::abs(winding(boundary, q)) > kPi;
}

bool inRange(double x, double lo, double hi, bool periodic, double tol) {
    if (periodic) return lo + wrap(x - lo + tol) - tol <= hi + tol;
    return x >= lo - tol && x <= hi + tol;
}

// Whether a point of the face's surface lies within the face.
bool onFace(const FaceInfo& info, const Vec3& p, double lengthTol) {
    const Face& f = *info.face;
    const Surface& s = f.surface;
    if (s.type == SurfaceType::Plane) return inRegion(info.boundary, info.to2(p));
    const bool angular = s.type == SurfaceType::Sphere || s.type == SurfaceType::Torus;
    const double scale = faceScale(f);
    const double angleTol = lengthTol / scale;
    if (!inRange(vParameter(s, p), f.v0, f.v1, s.type == SurfaceType::Torus,
                 angular ? angleTol : lengthTol)) {
        return false;
    }
    const Local q = toLocal(s.frame, p);
    if (q.rr < 1e-9 * scale) return true;  // on the axis: a pole or a tip
    return inRange(q.angle, f.u0, f.u1, true, angleTol);
}

Vec3 outwardNormal(const FaceInfo& info, const Vec3& p) {
    const Face& f = *info.face;
    if (f.surface.type == SurfaceType::Plane) return info.normal;
    const SurfacePoint sp =
        evaluate(f.surface, toLocal(f.surface.frame, p).angle, vParameter(f.surface, p));
    return cross(sp.du, sp.dv).normalized() * (f.sameSense ? 1.0 : -1.0);
}

// ---------------------------------------------------------------- classify

double evalPoly(const std::vector<double>& c, double t) {
    double value = 0.0;
    for (std::size_t i = c.size(); i-- > 0;) value = value * t + c[i];
    return value;
}

// Real roots where the polynomial c[0] + c[1] t + ... changes sign, in
// ascending order: between the roots of the derivative the polynomial is
// monotonic, so bisection finds each one.
std::vector<double> realRoots(std::vector<double> c) {
    double largest = 0.0;
    for (const double v : c) largest = std::max(largest, std::abs(v));
    while (c.size() > 1 && std::abs(c.back()) <= 1e-14 * largest) c.pop_back();
    if (c.size() < 2) return {};
    if (c.size() == 2) return {-c[0] / c[1]};

    std::vector<double> derivative(c.size() - 1);
    for (std::size_t i = 1; i < c.size(); ++i) derivative[i - 1] = c[i] * static_cast<double>(i);
    double bound = 0.0;
    for (std::size_t i = 0; i + 1 < c.size(); ++i) bound = std::max(bound, std::abs(c[i] / c.back()));
    std::vector<double> stops = {-(bound + 1.0)};
    for (const double t : realRoots(derivative)) stops.push_back(t);
    stops.push_back(bound + 1.0);

    std::vector<double> roots;
    for (std::size_t i = 0; i + 1 < stops.size(); ++i) {
        double lo = stops[i];
        double hi = stops[i + 1];
        const double flo = evalPoly(c, lo);
        const double fhi = evalPoly(c, hi);
        if (flo == 0.0 || fhi == 0.0 || (flo < 0.0) == (fhi < 0.0)) continue;
        for (int k = 0; k < 100 && hi - lo > 1e-15 * (1.0 + std::abs(lo)); ++k) {
            const double mid = (lo + hi) / 2.0;
            if ((evalPoly(c, mid) < 0.0) == (flo < 0.0)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        roots.push_back((lo + hi) / 2.0);
    }
    return roots;
}

// How many times the ray p + t d, t > tMin, passes through the face.
int crossings(const FaceInfo& info, const Vec3& p, const Vec3& d, double tMin) {
    const Surface& s = info.face->surface;
    const Vec3 q = p - s.frame.origin;
    const Vec3 y = s.frame.y();
    const double ox = dot(q, s.frame.x), oy = dot(q, y), oz = dot(q, s.frame.z);
    const double dx = dot(d, s.frame.x), dy = dot(d, y), dz = dot(d, s.frame.z);
    const double k = s.type == SurfaceType::Cone ? std::tan(s.semiAngle) : 0.0;
    std::vector<double> c;
    switch (s.type) {
        case SurfaceType::Spline:  // refused before this is reached
            break;
        case SurfaceType::Plane:
            c = {oz, dz};
            break;
        case SurfaceType::Cylinder:
            c = {ox * ox + oy * oy - s.radius * s.radius, 2.0 * (ox * dx + oy * dy),
                 dx * dx + dy * dy};
            break;
        case SurfaceType::Sphere:
            c = {ox * ox + oy * oy + oz * oz - s.radius * s.radius,
                 2.0 * (ox * dx + oy * dy + oz * dz), dx * dx + dy * dy + dz * dz};
            break;
        case SurfaceType::Cone: {
            const double m = s.radius + k * oz;
            const double n = k * dz;
            c = {ox * ox + oy * oy - m * m, 2.0 * (ox * dx + oy * dy - m * n),
                 dx * dx + dy * dy - n * n};
            break;
        }
        case SurfaceType::Torus: {
            // (|x|^2 + R^2 - r^2)^2 = 4 R^2 (x^2 + y^2), for a unit direction.
            const double R2 = s.radius * s.radius;
            const double b = ox * dx + oy * dy + oz * dz;
            const double g = ox * ox + oy * oy + oz * oz + R2 - s.minorRadius * s.minorRadius;
            c = {g * g - 4.0 * R2 * (ox * ox + oy * oy),
                 4.0 * b * g - 8.0 * R2 * (ox * dx + oy * dy),
                 4.0 * b * b + 2.0 * g - 4.0 * R2 * (dx * dx + dy * dy), 4.0 * b, 1.0};
            break;
        }
    }
    int count = 0;
    for (const double t : realRoots(c)) {
        if (t <= tMin) continue;
        if (s.type == SurfaceType::Cone && s.radius + k * (oz + dz * t) < 0.0) continue;
        if (onFace(info, p + d * t, 0.0)) ++count;
    }
    return count;
}

enum class Where { Outside, Inside, OnSame, OnOpposite };

// Whether the ray p + t d (t >= 0) stays clear of a box grown by tol: the
// ray cannot then cross any face inside it.
bool rayMisses(const AABB& box, const Vec3& p, const Vec3& d, double tol) {
    double t0 = 0.0, t1 = std::numeric_limits<double>::infinity();
    const double o[3] = {p.x, p.y, p.z}, v[3] = {d.x, d.y, d.z};
    const double lo[3] = {box.min.x - tol, box.min.y - tol, box.min.z - tol}, hi[3] = {box.max.x + tol, box.max.y + tol, box.max.z + tol};
    for (int i = 0; i < 3; ++i) {
        if (std::abs(v[i]) < 1e-300) {
            if (o[i] < lo[i] || o[i] > hi[i]) return true;
            continue;
        }
        double a = (lo[i] - o[i]) / v[i], b = (hi[i] - o[i]) / v[i];
        if (a > b) std::swap(a, b);
        t0 = std::max(t0, a);
        t1 = std::min(t1, b);
        if (t0 > t1) return true;
    }
    return false;
}

// Where a point lies relative to a body. On the boundary, `normal` (the
// outward normal of the face the point was taken from) tells whether the
// two faces look the same way. `whole` is the box of all the faces: a point
// outside it is outside the body, found without casting a ray. Faces whose
// boxes a ray misses are not tried against it.
Where classify(const std::vector<FaceInfo>& faces, const AABB& whole, const Vec3& p, const Vec3& normal, double tol) {
    if (whole.valid && (p.x < whole.min.x - tol || p.x > whole.max.x + tol || p.y < whole.min.y - tol || p.y > whole.max.y + tol ||
                        p.z < whole.min.z - tol || p.z > whole.max.z + tol)) {
        return Where::Outside;
    }
    for (const FaceInfo& info : faces) {
        if (distanceToSurface(info.face->surface, p) > tol || !onFace(info, p, tol)) continue;
        const double d = dot(outwardNormal(info, p), normal);
        if (std::abs(d) > 1.0 - 1e-6) return d > 0.0 ? Where::OnSame : Where::OnOpposite;
    }
    // Three rays in unremarkable directions; a ray that happens to graze an
    // edge is outvoted.
    static const Vec3 kRays[3] = {Vec3{0.3713, 0.8125, 0.4496}.normalized(),
                                  Vec3{-0.6917, 0.2431, 0.6799}.normalized(),
                                  Vec3{0.1984, -0.5712, 0.7965}.normalized()};
    int votes = 0;
    for (const Vec3& ray : kRays) {
        int count = 0;
        for (const FaceInfo& info : faces) {
            if (info.box.valid && rayMisses(info.box, p, ray, tol)) continue;
            count += crossings(info, p, ray, tol);
        }
        votes += count & 1;
    }
    return votes >= 2 ? Where::Inside : Where::Outside;
}

// ---------------------------------------------------------------- output

// A piece of a face boundary as geometry, before edges are shared.
struct Seg3 {
    bool circle = false;
    Vec3 a, b;
    Vec3 centre, axis;  // counter-clockwise about axis from a to b
    double radius = 0.0;
    double span = 0.0;
    int va = -1, vb = -1;
};

struct FaceOut {
    Surface surface;
    bool sameSense = true;
    std::string name;
    std::vector<std::vector<Seg3>> loops;
    double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
};

void reverseLoop(std::vector<Seg3>& loop) {
    std::reverse(loop.begin(), loop.end());
    for (Seg3& seg : loop) {
        std::swap(seg.a, seg.b);
        seg.axis = -seg.axis;
    }
}

// Joins neighbouring stretches of a flat face's boundary that continue one
// another along the same line or circle. Cutting leaves such joints behind
// wherever a curve crossed that did not end up in the result.
void joinStraightOn(std::vector<Seg3>& loop, double tol) {
    for (bool changed = true; changed && loop.size() >= 2;) {
        changed = false;
        for (std::size_t i = 0; i < loop.size() && !changed; ++i) {
            const std::size_t j = (i + 1) % loop.size();
            Seg3 joined = loop[i];
            const Seg3& next = loop[j];
            if (joined.circle != next.circle) continue;
            if (joined.circle) {
                if ((joined.centre - next.centre).length() > tol ||
                    std::abs(joined.radius - next.radius) > tol ||
                    dot(joined.axis, next.axis) < 1.0 - 1e-12) {
                    continue;
                }
                joined.span += next.span;
                if (joined.span > kTwoPi - kAngleTol) joined.span = kTwoPi;
            } else if (dot((joined.b - joined.a).normalized(), (next.b - next.a).normalized()) <
                       1.0 - 1e-12) {
                continue;
            }
            joined.b = joined.circle && joined.span == kTwoPi ? joined.a : next.b;
            loop[i] = joined;
            loop.erase(loop.begin() + static_cast<std::ptrdiff_t>(j));
            changed = true;
        }
    }
}

struct Context {
    const std::vector<FaceInfo>& other;
    bool (*keep)(Where);
    bool flip;  // the kept faces bound the result from the other side
    double tol;
    double reach;  // a length larger than the model
    AABB box;      // of all the other body's faces
};

// The curves along which the other body's surfaces cut this face's surface.
// Whether a curved face passes through another face, found by walking a
// grid over the curved face and looking where it changes sides of the other
// surface. Only used for pairs of surfaces whose meeting curve cannot be
// computed: when the faces themselves stay apart, that curve is not needed.
bool passesThrough(const FaceInfo& curved, const FaceInfo& other, double tol) {
    const Face& face = *curved.face;
    const Surface& s = face.surface;
    if (s.type == SurfaceType::Plane) return false;
    constexpr int kSteps = 32;
    const auto at = [&](double i, double j) {
        return evaluate(s, face.u0 + (face.u1 - face.u0) * i / kSteps,
                        face.v0 + (face.v1 - face.v0) * j / kSteps)
            .p;
    };
    const auto side = [&](const Vec3& p) { return detail::signedDistance(other.face->surface, p); };
    const auto crosses = [&](double i0, double j0, double i1, double j1) {
        double a = side(at(i0, j0));
        const double b = side(at(i1, j1));
        if (std::abs(a) <= tol || std::abs(b) <= tol || (a > 0.0) == (b > 0.0)) return false;
        for (int round = 0; round < 50; ++round) {
            const double im = (i0 + i1) / 2.0;
            const double jm = (j0 + j1) / 2.0;
            const double m = side(at(im, jm));
            if ((m > 0.0) == (a > 0.0)) {
                i0 = im;
                j0 = jm;
                a = m;
            } else {
                i1 = im;
                j1 = jm;
            }
        }
        return onFace(other, at(i0, j0), tol);
    };
    for (int i = 0; i <= kSteps; ++i) {
        for (int j = 0; j <= kSteps; ++j) {
            if (i < kSteps && crosses(i, j, i + 1, j)) return true;
            if (j < kSteps && crosses(i, j, i, j + 1)) return true;
        }
    }
    return false;
}

std::vector<Curve3> cutCurves(const FaceInfo& info, const Context& ctx) {
    std::vector<Curve3> curves;
    for (const FaceInfo& g : ctx.other) {
        if (!boxesNear(info.box, g.box, ctx.tol)) continue;
        const bool flat = info.face->surface.type == SurfaceType::Plane;
        const bool otherFlat = g.face->surface.type == SurfaceType::Plane;
        if ((flat && clearOfPlane(info, g, ctx.tol)) || (otherFlat && clearOfPlane(g, info, ctx.tol))) {
            continue;
        }
        if ((!flat && apartAlongFrame(info, g, ctx.tol)) ||
            (!otherFlat && apartAlongFrame(g, info, ctx.tol))) {
            continue;
        }
        const std::size_t already = curves.size();
        const bool found = intersectSurfaces(info.face->surface, g.face->surface, ctx.tol, curves);
        for (std::size_t k = curves.size(); k-- > already;) {
            if (curveMisses(curves[k], info, ctx.tol) || curveMisses(curves[k], g, ctx.tol)) {
                curves.erase(curves.begin() + static_cast<std::ptrdiff_t>(k));
            } else if (!curves[k].circle && g.box.valid) {
                // A line cut from g lies within g's box. Bounding it keeps a
                // face cut by many small faces (the teeth of a gear) from
                // being crossed by as many lines from side to side, whose
                // crossings grow with the square of their number.
                Curve3& c = curves[k];
                const double length = c.dir.length();
                if (length > 0.0) {
                    c.dir = c.dir * (1.0 / length);
                    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
                    for (int corner = 0; corner < 8; ++corner) {
                        const Vec3 q{(corner & 1) ? g.box.max.x : g.box.min.x, (corner & 2) ? g.box.max.y : g.box.min.y,
                                     (corner & 4) ? g.box.max.z : g.box.min.z};
                        const double t = dot(q - c.origin, c.dir);
                        lo = std::min(lo, t);
                        hi = std::max(hi, t);
                    }
                    const double margin = 100.0 * ctx.tol;
                    c.from = lo - margin;
                    c.to = hi + margin;
                }
            }
        }
        if (!found) {
            if (onlyTouching(*info.face, *g.face, ctx.tol)) continue;
            if (!passesThrough(info, g, ctx.tol) && !passesThrough(g, info, ctx.tol)) continue;
            fail("faces '" + info.face->name + "' and '" + g.face->name +
                 "' meet in a curve that is neither a straight line nor a circle");
        }
    }
    // The same curve usually turns up several times; a line keeps the
    // stretch that covers all of its copies.
    std::vector<Curve3> unique;
    for (const Curve3& c : curves) {
        bool seen = false;
        for (Curve3& u : unique) {
            if (u.circle != c.circle || !parallel(u.dir, c.dir)) continue;
            seen = c.circle ? (u.origin - c.origin).length() <= ctx.tol &&
                                  std::abs(u.radius - c.radius) <= ctx.tol
                            : distanceToLine(c.origin, u.origin, u.dir) <= ctx.tol;
            if (seen) {
                if (!c.circle) {
                    if (std::isinf(c.from) || std::isinf(u.from)) {
                        u.from = -std::numeric_limits<double>::infinity();
                        u.to = std::numeric_limits<double>::infinity();
                    } else {
                        // c's stretch, measured along u.
                        const Vec3 ud = u.dir * (1.0 / u.dir.length());
                        const double shift = dot(c.origin - u.origin, ud);
                        const double sign = dot(c.dir, ud) >= 0.0 ? 1.0 : -1.0;
                        const double a = shift + sign * c.from, b = shift + sign * c.to;
                        u.from = std::min(u.from, std::min(a, b));
                        u.to = std::max(u.to, std::max(a, b));
                    }
                }
                break;
            }
        }
        if (!seen) unique.push_back(c);
    }
    return unique;
}

// ---------------------------------------------------------------- planar faces

// A piece of a line or circle in a face's plane. Arcs run counter-clockwise
// from angle t0; a whole circle has span 2 pi.
struct Piece {
    bool arc = false;
    bool own = false;  // part of the face's boundary
    P2 a, b;
    P2 c;
    double r = 0.0, t0 = 0.0, span = 0.0;
};

// Distance of a point along a piece from its start; false when off it.
bool locate(const Piece& p, const P2& q, double tol, double& at) {
    if (!p.arc) {
        const double length = norm(p.b - p.a);
        const P2 d = (p.b - p.a) * (1.0 / length);
        const double s = dot2(q - p.a, d);
        if (std::abs(cross2(q - p.a, d)) > tol || s < -tol || s > length + tol) return false;
        at = std::clamp(s, 0.0, length);
        return true;
    }
    if (std::abs(norm(q - p.c) - p.r) > tol) return false;
    const double eps = tol / p.r;
    const double rel = wrap(angleOf(q - p.c) - p.t0 + eps) - eps;
    if (rel > p.span + eps) return false;
    at = std::clamp(rel, 0.0, p.span) * p.r;
    return true;
}

// An undivided stretch of a piece between two arrangement points.
struct Atom {
    bool arc = false;
    int va = -1, vb = -1;  // a whole circle has va == vb
    P2 c;
    double r = 0.0, t0 = 0.0, span = 0.0;
    P2 mid;
    P2 tangent;  // at mid, from va to vb
};

// An atom followed in one direction.
struct Dir {
    int atom;
    bool forward;
};

class PlanarSplitter {
public:
    PlanarSplitter(const FaceInfo& info, const Context& ctx) : info_(info), ctx_(ctx) {}

    void run(std::vector<FaceOut>& out) {
        collectPieces();
        arrange();
        const std::vector<Dir> kept = chooseSides();
        if (kept.empty()) return;
        emit(traceLoops(kept), out);
    }

private:
    int pointIndex(const P2& q) {
        for (std::size_t i = 0; i < points_.size(); ++i) {
            if (norm(points_[i] - q) <= 2.0 * ctx_.tol) return static_cast<int>(i);
        }
        points_.push_back(q);
        return static_cast<int>(points_.size()) - 1;
    }

    void collectPieces() {
        P2 lo{std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
        P2 hi{-lo.x, -lo.y};
        const auto cover = [&](const P2& q, double r) {
            lo = {std::min(lo.x, q.x - r), std::min(lo.y, q.y - r)};
            hi = {std::max(hi.x, q.x + r), std::max(hi.y, q.y + r)};
        };
        for (const Boundary2& d : info_.boundary) {
            Piece p;
            p.own = true;
            p.arc = d.arc;
            p.a = d.ccw ? d.a : d.b;
            p.b = d.ccw ? d.b : d.a;
            p.c = d.c;
            p.r = d.r;
            p.t0 = d.t0;
            p.span = d.span;
            pieces_.push_back(p);
            if (d.arc) {
                cover(d.c, d.r);
            } else {
                cover(d.a, 0.0);
                cover(d.b, 0.0);
            }
        }
        const double margin = 0.05 * norm(hi - lo) + 100.0 * ctx_.tol;
        lo = lo - P2{margin, margin};
        hi = hi + P2{margin, margin};

        for (const Curve3& curve : cutCurves(info_, ctx_)) {
            Piece p;
            if (curve.circle) {
                if (std::abs(dot(curve.origin - info_.origin, info_.normal)) > 10.0 * ctx_.tol) continue;
                p.arc = true;
                p.c = info_.to2(curve.origin);
                p.r = curve.radius;
                if (p.c.x + p.r < lo.x || p.c.x - p.r > hi.x || p.c.y + p.r < lo.y ||
                    p.c.y - p.r > hi.y) {
                    continue;
                }
                p.t0 = 0.0;
                p.span = kTwoPi;
                p.a = p.b = p.c + P2{p.r, 0.0};
            } else {
                // The stretch of the line that passes the face.
                const P2 at = info_.to2(curve.origin);
                const P2 d = normalized({dot(curve.dir, info_.su), dot(curve.dir, info_.tv)});
                double tMin = std::numeric_limits<double>::max();
                double tMax = -tMin;
                double sideMin = tMin;
                double sideMax = -tMin;
                for (const P2& corner : {lo, P2{hi.x, lo.y}, hi, P2{lo.x, hi.y}}) {
                    const double t = dot2(corner - at, d);
                    const double side = cross2(d, corner - at);
                    tMin = std::min(tMin, t);
                    tMax = std::max(tMax, t);
                    sideMin = std::min(sideMin, side);
                    sideMax = std::max(sideMax, side);
                }
                if (sideMin > 0.0 || sideMax < 0.0) continue;  // passes the face by
                if (!std::isinf(curve.from)) {
                    // Only the stretch where the faces it was cut from are
                    // (dir is of unit length and lies in this plane, so d is
                    // dir and t is measured as from and to are).
                    tMin = std::max(tMin, curve.from);
                    tMax = std::min(tMax, curve.to);
                    if (tMax <= tMin) continue;
                }
                p.a = at + d * tMin;
                p.b = at + d * tMax;
            }
            pieces_.push_back(p);
        }
    }

    // Cuts every piece wherever another meets it, and keeps one copy of
    // each resulting stretch.
    void arrange() {
        const double tol = ctx_.tol;
        // The ends of a cut line are not points of the arrangement: they lie
        // where nothing meets the line (beyond the face, or just past the
        // face the line was cut from), and taken as points they could split
        // an edge they happen to lie on into slivers. Where a cut line
        // matters it crosses the boundary or other cuts.
        for (const Piece& p : pieces_) {
            if (!p.own && !p.arc) continue;
            pointIndex(p.a);
            pointIndex(p.b);
        }
        std::vector<P2> found;
        for (std::size_t i = 0; i < pieces_.size(); ++i) {
            for (std::size_t j = i + 1; j < pieces_.size(); ++j) {
                const Piece& p = pieces_[i];
                const Piece& q = pieces_[j];
                if (p.own && q.own) continue;  // boundary edges meet at their ends only
                found.clear();
                if (!p.arc && !q.arc) {
                    lineLine(p.a, normalized(p.b - p.a), q.a, normalized(q.b - q.a), found);
                } else if (p.arc && q.arc) {
                    circleCircle(p.c, p.r, q.c, q.r, tol, found);
                } else {
                    const Piece& line = p.arc ? q : p;
                    const Piece& circle = p.arc ? p : q;
                    lineCircle(line.a, normalized(line.b - line.a), circle.c, circle.r, tol, found);
                }
                for (const P2& x : found) {
                    double at;
                    if (locate(p, x, tol, at) && locate(q, x, tol, at)) pointIndex(x);
                }
            }
        }

        for (const Piece& p : pieces_) {
            const bool whole = p.arc && p.span >= kTwoPi - 1e-9;
            const double length = p.arc ? p.r * p.span : norm(p.b - p.a);
            std::vector<std::pair<double, int>> stops;
            for (std::size_t k = 0; k < points_.size(); ++k) {
                double at;
                if (locate(p, points_[k], 2.0 * tol, at)) stops.push_back({at, static_cast<int>(k)});
            }
            std::sort(stops.begin(), stops.end());
            // A point found twice (at both ends of a closed curve, or through
            // rounding) counts once.
            std::vector<std::pair<double, int>> unique;
            for (const auto& stop : stops) {
                bool seen = false;
                for (const auto& u : unique) seen = seen || u.second == stop.second;
                if (!seen) unique.push_back(stop);
            }
            if (unique.empty()) continue;
            if (whole) unique.push_back({length, unique.front().second});
            for (std::size_t k = 0; k + 1 < unique.size(); ++k) {
                Atom atom;
                atom.arc = p.arc;
                atom.va = unique[k].second;
                atom.vb = unique[k + 1].second;
                const double from = unique[k].first;
                const double to = unique[k + 1].first;
                if (atom.va == atom.vb && !(whole && unique.size() == 2)) continue;
                if (p.arc) {
                    atom.c = p.c;
                    atom.r = p.r;
                    atom.t0 = p.t0 + from / p.r;
                    atom.span = (to - from) / p.r;
                    const double half = atom.t0 + atom.span / 2.0;
                    atom.mid = p.c + onUnitCircle(half) * p.r;
                    atom.tangent = {-std::sin(half), std::cos(half)};
                } else {
                    atom.mid = (points_[static_cast<std::size_t>(atom.va)] +
                                points_[static_cast<std::size_t>(atom.vb)]) * 0.5;
                    atom.tangent = normalized(p.b - p.a);
                }
                bool seen = false;
                for (const Atom& other : atoms_) {
                    const bool sameEnds = (other.va == atom.va && other.vb == atom.vb) ||
                                          (other.va == atom.vb && other.vb == atom.va);
                    if (other.arc == atom.arc && sameEnds && norm(other.mid - atom.mid) <= 4.0 * tol) {
                        seen = true;
                        break;
                    }
                }
                if (!seen) atoms_.push_back(atom);
            }
        }
    }

    // Distance from m along n to the nearest atom.
    double clearance(const P2& m, const P2& n) const {
        double best = 2.0 * ctx_.reach;
        const auto consider = [&](double t) {
            if (t > ctx_.tol && t < best) best = t;
        };
        for (const Atom& atom : atoms_) {
            if (atom.arc) {
                const double along = dot2(atom.c - m, n);
                const double h2 = atom.r * atom.r - (dot2(atom.c - m, atom.c - m) - along * along);
                if (h2 < 0.0) continue;
                const double eps = ctx_.tol / atom.r;
                for (const double t : {along - std::sqrt(h2), along + std::sqrt(h2)}) {
                    const double rel = wrap(angleOf(m + n * t - atom.c) - atom.t0 + eps) - eps;
                    if (rel <= atom.span + eps) consider(t);
                }
            } else {
                const P2& a = points_[static_cast<std::size_t>(atom.va)];
                const P2& b = points_[static_cast<std::size_t>(atom.vb)];
                const double length = norm(b - a);
                if (length <= 0.0) continue;
                const P2 d = (b - a) * (1.0 / length);
                const double den = cross2(n, d);
                if (std::abs(den) < 1e-12) continue;
                const double s = cross2(a - m, n) / den;
                if (s < -ctx_.tol || s > length + ctx_.tol) continue;
                consider(cross2(a - m, d) / den);
            }
        }
        return best;
    }

    // Whether the part of the plane just beside an atom belongs to the result.
    bool keptBeside(const Atom& atom, double side) const {
        const P2 n = P2{-atom.tangent.y, atom.tangent.x} * side;
        // Half way to the next curve is safely inside one cell.
        const P2 q = atom.mid + n * std::min(clearance(atom.mid, n) / 2.0, ctx_.reach);
        if (!inRegion(info_.boundary, q)) return false;
        return ctx_.keep(classify(ctx_.other, ctx_.box, info_.to3(q), info_.normal, ctx_.tol));
    }

    // The atoms that separate what is kept from what is not, each directed
    // so that the kept side is on its left.
    std::vector<Dir> chooseSides() const {
        std::vector<Dir> kept;
        for (std::size_t i = 0; i < atoms_.size(); ++i) {
            const bool left = keptBeside(atoms_[i], 1.0);
            const bool right = keptBeside(atoms_[i], -1.0);
            if (left != right) kept.push_back({static_cast<int>(i), left});
        }
        return kept;
    }

    int startOf(const Dir& d) const {
        const Atom& a = atoms_[static_cast<std::size_t>(d.atom)];
        return d.forward ? a.va : a.vb;
    }
    int endOf(const Dir& d) const {
        const Atom& a = atoms_[static_cast<std::size_t>(d.atom)];
        return d.forward ? a.vb : a.va;
    }
    // Direction of travel at the start (atEnd false) or end of a directed atom.
    P2 heading(const Dir& d, bool atEnd) const {
        const Atom& a = atoms_[static_cast<std::size_t>(d.atom)];
        if (!a.arc) {
            const P2 along = normalized(points_[static_cast<std::size_t>(a.vb)] -
                                        points_[static_cast<std::size_t>(a.va)]);
            return d.forward ? along : along * -1.0;
        }
        const double angle = (d.forward == atEnd) ? a.t0 + a.span : a.t0;
        const P2 ccw{-std::sin(angle), std::cos(angle)};
        return d.forward ? ccw : ccw * -1.0;
    }

    std::vector<std::vector<Dir>> traceLoops(const std::vector<Dir>& kept) const {
        std::vector<bool> used(kept.size(), false);
        std::vector<std::vector<Dir>> loops;
        for (std::size_t first = 0; first < kept.size(); ++first) {
            if (used[first]) continue;
            std::vector<Dir> loop;
            std::size_t current = first;
            for (;;) {
                used[current] = true;
                loop.push_back(kept[current]);
                const int vertex = endOf(kept[current]);
                // Where several boundaries meet, the one that keeps the
                // region on the left is the first clockwise from the way
                // back.
                const double back = angleOf(heading(kept[current], true) * -1.0);
                std::size_t next = kept.size();
                double bestTurn = std::numeric_limits<double>::max();
                for (std::size_t k = 0; k < kept.size(); ++k) {
                    if ((used[k] && k != first) || startOf(kept[k]) != vertex) continue;
                    double turn = wrap(back - angleOf(heading(kept[k], false)));
                    if (turn < 1e-9) turn = kTwoPi;
                    if (turn < bestTurn) {
                        bestTurn = turn;
                        next = k;
                    }
                }
                if (next == kept.size()) {
                    fail("the cut boundary of face '" + info_.face->name + "' does not close");
                }
                if (next == first) break;
                current = next;
            }
            loops.push_back(std::move(loop));
        }
        return loops;
    }

    std::vector<Boundary2> asBoundary(const std::vector<Dir>& loop) const {
        std::vector<Boundary2> boundary;
        for (const Dir& d : loop) {
            const Atom& atom = atoms_[static_cast<std::size_t>(d.atom)];
            Boundary2 b;
            b.arc = atom.arc;
            b.a = points_[static_cast<std::size_t>(startOf(d))];
            b.b = points_[static_cast<std::size_t>(endOf(d))];
            b.c = atom.c;
            b.r = atom.r;
            b.t0 = atom.t0;
            b.span = atom.span;
            b.ccw = d.forward;
            boundary.push_back(b);
        }
        return boundary;
    }

    static double signedArea(const std::vector<Boundary2>& boundary) {
        double area = 0.0;
        for (const Boundary2& b : boundary) {
            area += cross2(b.a, b.b) / 2.0;
            if (b.arc) {
                const double cap = b.r * b.r * (b.span - std::sin(b.span)) / 2.0;
                area += b.ccw ? cap : -cap;
            }
        }
        return area;
    }

    void emit(const std::vector<std::vector<Dir>>& loops, std::vector<FaceOut>& out) const {
        struct Ring {
            std::vector<Boundary2> boundary;
            double area;
            std::vector<Seg3> segs;
        };
        std::vector<Ring> outlines;
        std::vector<Ring> holes;
        for (const auto& loop : loops) {
            Ring ring;
            ring.boundary = asBoundary(loop);
            ring.area = signedArea(ring.boundary);
            for (const Boundary2& b : ring.boundary) {
                Seg3 seg;
                seg.a = info_.to3(b.a);
                seg.b = info_.to3(b.b);
                if (b.arc) {
                    seg.circle = true;
                    seg.centre = info_.to3(b.c);
                    seg.axis = b.ccw ? info_.normal : -info_.normal;
                    seg.radius = b.r;
                    seg.span = b.span;
                }
                ring.segs.push_back(seg);
            }
            joinStraightOn(ring.segs, ctx_.tol);
            (ring.area > 0.0 ? outlines : holes).push_back(std::move(ring));
        }
        const std::size_t firstFace = out.size();
        for (const Ring& outline : outlines) {
            FaceOut face;
            face.surface = info_.face->surface;
            face.sameSense = info_.face->sameSense;
            face.name = info_.face->name;
            face.loops.push_back(outline.segs);
            out.push_back(std::move(face));
        }
        // A hole belongs to the smallest outline around it.
        for (const Ring& hole : holes) {
            const Boundary2& edge = hole.boundary.front();
            const P2 probe = edge.arc ? edge.c + onUnitCircle(edge.t0 + edge.span / 2.0) * edge.r
                                      : (edge.a + edge.b) * 0.5;
            std::size_t owner = outlines.size();
            for (std::size_t k = 0; k < outlines.size(); ++k) {
                if (!inRegion(outlines[k].boundary, probe)) continue;
                if (owner == outlines.size() || outlines[k].area < outlines[owner].area) owner = k;
            }
            if (owner == outlines.size()) {
                fail("a hole cut into face '" + info_.face->name + "' has no outline around it");
            }
            out[firstFace + owner].loops.push_back(hole.segs);
        }
        if (ctx_.flip) {
            for (std::size_t k = firstFace; k < out.size(); ++k) {
                out[k].sameSense = !out[k].sameSense;
                for (auto& loop : out[k].loops) reverseLoop(loop);
            }
        }
    }

    const FaceInfo& info_;
    const Context& ctx_;
    std::vector<Piece> pieces_;
    std::vector<P2> points_;
    std::vector<Atom> atoms_;
};

// ---------------------------------------------------------------- curved faces

// Where a curve runs on a curved surface: along a circle about the axis
// (constant v) or along a meridian (constant u). False for anything else.
bool parameterLines(const Surface& s, const Curve3& c, double tol, std::vector<double>& us,
                    std::vector<double>& vs) {
    const Frame& f = s.frame;
    const auto angleOfDirection = [&](const Vec3& d) {
        return std::atan2(dot(d, f.y()), dot(d, f.x));
    };
    if (c.circle) {
        if (parallel(c.dir, f.z) && distanceToLine(c.origin, f.origin, f.z) <= tol) {
            const Vec3 p = c.origin + f.x * c.radius;
            if (distanceToSurface(s, p) <= 10.0 * tol) vs.push_back(vParameter(s, p));
            return true;
        }
        // A circle in a plane through the axis.
        if (!perpendicular(c.dir, f.z) || std::abs(dot(f.origin - c.origin, c.dir)) > tol) {
            return false;
        }
        if (s.type == SurfaceType::Sphere) {
            if ((c.origin - f.origin).length() > tol) return false;
            const double u = angleOfDirection(cross(c.dir, f.z));
            us.push_back(u);
            us.push_back(u + kPi);
            return true;
        }
        if (s.type == SurfaceType::Torus) {
            const Vec3 d = c.origin - f.origin;
            if (std::abs(dot(d, f.z)) > tol || std::abs(d.length() - s.radius) > tol ||
                std::abs(c.radius - s.minorRadius) > tol) {
                return false;
            }
            us.push_back(angleOfDirection(d));
            return true;
        }
        return false;
    }
    if (s.type == SurfaceType::Cylinder) {
        if (!parallel(c.dir, f.z)) return false;
        const Local q = toLocal(f, c.origin);
        if (std::abs(q.rr - s.radius) <= 10.0 * tol) us.push_back(q.angle);
        return true;
    }
    if (s.type == SurfaceType::Cone) {
        // A line through the tip: find the point where the cone is as wide
        // as it is at its origin, or one unit wide for a cone that starts at
        // its tip.
        const double k = std::tan(s.semiAngle);
        const double climb = dot(c.dir, f.z);
        if (std::abs(climb) < 1e-9 || k <= 0.0) return false;
        const double width = s.radius > 10.0 * tol ? s.radius : 1.0;
        const double height = (width - s.radius) / k;
        const Vec3 p = c.origin + c.dir * ((height - toLocal(f, c.origin).h) / climb);
        if (distanceToSurface(s, p) > 10.0 * tol) return false;
        us.push_back(toLocal(f, p).angle);
        return true;
    }
    return false;
}

// The boundary of the patch [ua, ub] x [va, vb], counter-clockwise when
// seen against the surface's own normal.
std::vector<Seg3> patchLoop(const Surface& s, double ua, double ub, double va, double vb,
                            double tol) {
    const Frame& f = s.frame;
    const bool ruled = s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone;
    const auto point = [&](double u, double v) { return evaluate(s, u, v).p; };
    const auto parallelSeg = [&](double v, bool forward) {
        Seg3 seg;
        seg.circle = true;
        seg.centre = f.origin + f.z * parallelHeight(s, v);
        seg.radius = parallelRadius(s, v);
        seg.span = ub - ua;
        seg.axis = forward ? f.z : -f.z;
        seg.a = point(forward ? ua : ub, v);
        seg.b = seg.span >= kTwoPi - kAngleTol ? seg.a : point(forward ? ub : ua, v);
        return seg;
    };
    const auto meridianSeg = [&](double u, bool up) {
        Seg3 seg;
        seg.a = point(u, up ? va : vb);
        seg.b = point(u, up ? vb : va);
        if (ruled) return seg;
        const Vec3 radial = f.x * std::cos(u) + f.y() * std::sin(u);
        const Vec3 tangent = f.y() * std::cos(u) - f.x * std::sin(u);
        seg.circle = true;
        seg.centre = s.type == SurfaceType::Torus ? f.origin + radial * s.radius : f.origin;
        seg.radius = s.type == SurfaceType::Torus ? s.minorRadius : s.radius;
        seg.span = vb - va;
        seg.axis = up ? -tangent : tangent;  // v grows counter-clockwise about -tangent
        if (seg.span >= kTwoPi - kAngleTol) seg.b = seg.a;
        return seg;
    };
    std::vector<Seg3> loop;
    if (parallelRadius(s, va) > tol) loop.push_back(parallelSeg(va, true));
    loop.push_back(meridianSeg(ub, true));
    if (parallelRadius(s, vb) > tol) loop.push_back(parallelSeg(vb, false));
    loop.push_back(meridianSeg(ua, false));
    return loop;
}

void splitCurved(const FaceInfo& info, const Context& ctx, std::vector<FaceOut>& out) {
    const Face& face = *info.face;
    const Surface& s = face.surface;
    const bool torus = s.type == SurfaceType::Torus;
    const bool angularV = torus || s.type == SurfaceType::Sphere;

    std::vector<double> us, vs;
    for (const Curve3& curve : cutCurves(info, ctx)) {
        if (!parameterLines(s, curve, ctx.tol, us, vs)) {
            fail("the cut across face '" + face.name +
                 "' follows neither a circle about its axis nor a meridian");
        }
    }
    // Grid lines: the cuts that fall strictly inside the face.
    const auto gridLines = [](double lo, double hi, std::vector<double> cuts, bool periodic,
                              double eps) {
        std::vector<double> lines = {lo};
        for (double& c : cuts) {
            if (periodic) c = lo + wrap(c - lo);
        }
        std::sort(cuts.begin(), cuts.end());
        for (const double c : cuts) {
            if (c > lines.back() + eps && c < hi - eps) lines.push_back(c);
        }
        lines.push_back(hi);
        return lines;
    };
    const double angleEps = std::max(1e-9, ctx.tol / faceScale(face));
    const std::vector<double> U = gridLines(face.u0, face.u1, us, true, angleEps);
    const std::vector<double> V =
        gridLines(face.v0, face.v1, vs, torus, angularV ? angleEps : ctx.tol);
    const std::size_t nu = U.size() - 1;
    const std::size_t nv = V.size() - 1;

    // One point in the middle of each cell decides for the whole cell.
    std::vector<std::vector<char>> keep(nv, std::vector<char>(nu, 0));
    bool any = false;
    for (std::size_t j = 0; j < nv; ++j) {
        for (std::size_t i = 0; i < nu; ++i) {
            const SurfacePoint sp = evaluate(s, (U[i] + U[i + 1]) / 2.0, (V[j] + V[j + 1]) / 2.0);
            const Vec3 normal = cross(sp.du, sp.dv).normalized() * (face.sameSense ? 1.0 : -1.0);
            keep[j][i] = ctx.keep(classify(ctx.other, ctx.box, sp.p, normal, ctx.tol)) ? 1 : 0;
            any = any || keep[j][i];
        }
    }
    if (!any) return;

    // Join the kept cells into as few rectangles as a simple sweep finds:
    // runs along u first, then equal runs in neighbouring rows.
    struct Rect {
        double ua, ub, va, vb;
    };
    const bool fullU = face.u1 - face.u0 >= kTwoPi - kAngleTol;
    const bool fullV = torus && face.v1 - face.v0 >= kTwoPi - kAngleTol;
    std::vector<Rect> rects;
    std::vector<std::size_t> open;  // rectangles that reach the current row
    for (std::size_t j = 0; j < nv; ++j) {
        std::vector<std::pair<double, double>> runs;
        // On a closed face start after a gap, so a run across the seam stays whole.
        std::size_t start = 0;
        if (fullU) {
            while (start < nu && keep[j][start]) ++start;
        }
        if (start == nu) {
            runs.push_back({U.front(), U.back()});
        } else {
            for (std::size_t k = 0; k < nu;) {
                const std::size_t i = (start + k) % nu;
                if (!keep[j][i]) {
                    ++k;
                    continue;
                }
                std::size_t len = 1;
                while (k + len < nu && keep[j][(start + k + len) % nu]) ++len;
                const double ua = U[i];
                const std::size_t last = (start + k + len - 1) % nu;
                double ub = U[last + 1];
                if (ub <= ua) ub += kTwoPi;
                runs.push_back({ua, ub});
                k += len;
            }
        }
        std::vector<std::size_t> reached;
        for (const auto& run : runs) {
            std::size_t match = rects.size();
            for (const std::size_t k : open) {
                const double shift = wrap(rects[k].ua - run.first + kAngleTol);
                if (shift < 2.0 * kAngleTol &&
                    std::abs((rects[k].ub - rects[k].ua) - (run.second - run.first)) < 1e-9) {
                    match = k;
                }
            }
            if (match == rects.size()) {
                rects.push_back({run.first, run.second, V[j], V[j + 1]});
            } else {
                rects[match].vb = V[j + 1];
            }
            reached.push_back(match);
        }
        open = reached;
    }
    if (fullV) {
        // Around the tube the last row meets the first again.
        for (bool merged = true; merged;) {
            merged = false;
            for (std::size_t a = 0; a < rects.size() && !merged; ++a) {
                if (rects[a].va != V.front() || rects[a].vb == V.back()) continue;
                for (std::size_t b = 0; b < rects.size() && !merged; ++b) {
                    if (b == a || rects[b].vb != V.back()) continue;
                    if (wrap(rects[a].ua - rects[b].ua + kAngleTol) < 2.0 * kAngleTol &&
                        std::abs((rects[a].ub - rects[a].ua) - (rects[b].ub - rects[b].ua)) < 1e-9) {
                        rects[b].vb = rects[a].vb + kTwoPi;
                        rects.erase(rects.begin() + static_cast<std::ptrdiff_t>(a));
                        merged = true;
                    }
                }
            }
        }
    }

    const bool sense = face.sameSense != ctx.flip;
    for (const Rect& r : rects) {
        FaceOut piece;
        piece.surface = s;
        piece.sameSense = sense;
        piece.name = face.name;
        piece.u0 = r.ua;
        piece.u1 = r.ub;
        piece.v0 = r.va;
        piece.v1 = r.vb;
        piece.loops.push_back(patchLoop(s, r.ua, r.ub, r.va, r.vb, ctx.tol));
        if (!sense) reverseLoop(piece.loops.back());
        out.push_back(std::move(piece));
    }
}

// ---------------------------------------------------------------- sewing

// Removes vertices that merely divide one line or one circle in two.
void mergeSmoothVertices(Body& body, double tol) {
    std::vector<char> alive(body.edges.size(), 1);
    const auto sameCurve = [&](const Edge& a, const Edge& b) {
        if (a.type != b.type) return false;
        if (a.type == CurveType::Circle) {
            return (a.frame.origin - b.frame.origin).length() <= tol &&
                   std::abs(a.radius - b.radius) <= tol && parallel(a.frame.z, b.frame.z);
        }
        const auto dir = [&](const Edge& e) {
            return (body.vertices[static_cast<std::size_t>(e.end)] -
                    body.vertices[static_cast<std::size_t>(e.start)]).normalized();
        };
        return parallel(dir(a), dir(b));
    };

    // A sphere's pole or a cone's tip joins two sides of a face, even when
    // the edges on either side of it lie on one circle.
    const auto atPole = [&](int v, int edge) {
        for (const Face& face : body.faces) {
            if (face.surface.type == SurfaceType::Plane) continue;
            if (toLocal(face.surface.frame, body.vertices[static_cast<std::size_t>(v)]).rr > 10.0 * tol) {
                continue;
            }
            for (const Loop& loop : face.loops) {
                for (const OrientedEdge& oe : loop.edges) {
                    if (oe.edge == edge) return true;
                }
            }
        }
        return false;
    };

    const auto tryMerge = [&](int v, int e1, int e2) {
        const Edge a = body.edges[static_cast<std::size_t>(e1)];
        const Edge b = body.edges[static_cast<std::size_t>(e2)];
        // Follow e1 into the vertex and e2 out of it.
        const OrientedEdge in{e1, a.end == v};
        const OrientedEdge outgoing{e2, b.start == v};
        Edge merged;
        merged.type = a.type;
        merged.start = in.forward ? a.start : a.end;
        merged.end = outgoing.forward ? b.end : b.start;
        const Vec3& from = body.vertices[static_cast<std::size_t>(merged.start)];
        const Vec3& at = body.vertices[static_cast<std::size_t>(v)];
        const Vec3& to = body.vertices[static_cast<std::size_t>(merged.end)];
        if (a.type == CurveType::Line) {
            if (merged.start == merged.end || dot(at - from, to - at) <= 0.0) return false;
        } else {
            const Vec3 axis = in.forward ? a.frame.z : -a.frame.z;
            if (dot(axis, outgoing.forward ? b.frame.z : -b.frame.z) <= 0.0) return false;
            const Vec3 x = from - a.frame.origin;
            merged.frame.origin = a.frame.origin;
            merged.frame.z = axis;
            merged.frame.x = (x - axis * dot(x, axis)).normalized();
            merged.radius = a.radius;
            merged.t0 = 0.0;
            merged.t1 = merged.start == merged.end ? kTwoPi : (a.t1 - a.t0) + (b.t1 - b.t0);
        }
        const int index = static_cast<int>(body.edges.size());
        const auto same = [](const OrientedEdge& p, const OrientedEdge& q) {
            return p.edge == q.edge && p.forward == q.forward;
        };
        const OrientedEdge backFirst{e2, !outgoing.forward};
        const OrientedEdge backSecond{e1, !in.forward};

        std::vector<Face> faces = body.faces;
        for (Face& face : faces) {
            for (Loop& loop : face.loops) {
                const std::size_t n = loop.edges.size();
                std::vector<OrientedEdge> edges;
                std::vector<char> skip(n, 0);
                for (std::size_t i = 0; i < n; ++i) {
                    if (skip[i]) continue;
                    const OrientedEdge& x = loop.edges[i];
                    const std::size_t j = (i + 1) % n;
                    if (n >= 2 && !skip[j] && same(x, in) && same(loop.edges[j], outgoing)) {
                        edges.push_back({index, true});
                        skip[j] = 1;
                    } else if (n >= 2 && !skip[j] && same(x, backFirst) &&
                               same(loop.edges[j], backSecond)) {
                        edges.push_back({index, false});
                        skip[j] = 1;
                    } else {
                        edges.push_back(x);
                    }
                }
                // A pair that wraps round the end of the list was already
                // copied at position 0: take that copy out again.
                if (n >= 2 && skip[0] && !edges.empty() &&
                    (edges.front().edge == e1 || edges.front().edge == e2)) {
                    edges.erase(edges.begin());
                }
                for (const OrientedEdge& oe : edges) {
                    if (oe.edge == e1 || oe.edge == e2) return false;  // not a plain pass-through
                }
                loop.edges = std::move(edges);
            }
        }
        body.faces = std::move(faces);
        body.edges.push_back(merged);
        alive.push_back(1);
        alive[static_cast<std::size_t>(e1)] = 0;
        alive[static_cast<std::size_t>(e2)] = 0;
        return true;
    };

    for (bool changed = true; changed;) {
        changed = false;
        std::vector<std::vector<int>> around(body.vertices.size());
        for (std::size_t e = 0; e < body.edges.size(); ++e) {
            if (!alive[e]) continue;
            around[static_cast<std::size_t>(body.edges[e].start)].push_back(static_cast<int>(e));
            around[static_cast<std::size_t>(body.edges[e].end)].push_back(static_cast<int>(e));
        }
        for (std::size_t v = 0; v < around.size() && !changed; ++v) {
            if (around[v].size() != 2 || around[v][0] == around[v][1]) continue;
            const int e1 = around[v][0];
            const int e2 = around[v][1];
            if (!sameCurve(body.edges[static_cast<std::size_t>(e1)],
                           body.edges[static_cast<std::size_t>(e2)]) ||
                atPole(static_cast<int>(v), e1)) {
                continue;
            }
            changed = tryMerge(static_cast<int>(v), e1, e2) || tryMerge(static_cast<int>(v), e2, e1);
        }
    }

    // Drop what is no longer used.
    std::vector<int> edgeMap(body.edges.size(), -1);
    std::vector<int> vertexMap(body.vertices.size(), -1);
    std::vector<Edge> edges;
    std::vector<Vec3> vertices;
    const auto vertex = [&](int v) {
        int& mapped = vertexMap[static_cast<std::size_t>(v)];
        if (mapped < 0) {
            mapped = static_cast<int>(vertices.size());
            vertices.push_back(body.vertices[static_cast<std::size_t>(v)]);
        }
        return mapped;
    };
    for (Face& face : body.faces) {
        for (Loop& loop : face.loops) {
            for (OrientedEdge& oe : loop.edges) {
                int& mapped = edgeMap[static_cast<std::size_t>(oe.edge)];
                if (mapped < 0) {
                    Edge e = body.edges[static_cast<std::size_t>(oe.edge)];
                    e.start = vertex(e.start);
                    e.end = vertex(e.end);
                    mapped = static_cast<int>(edges.size());
                    edges.push_back(e);
                }
                oe.edge = mapped;
            }
        }
    }
    body.edges = std::move(edges);
    body.vertices = std::move(vertices);
}

// Turns loose faces into a body: welds their corners, cuts every boundary
// piece at the corners of its neighbours, and makes one edge of each piece
// that two faces share.
Body sew(std::vector<FaceOut>& faces, const std::string& name, double tol) {
    Body body;
    body.name = name;
    const double weld = 4.0 * tol;
    const auto vertexAt = [&](const Vec3& p) {
        for (std::size_t i = 0; i < body.vertices.size(); ++i) {
            if ((body.vertices[i] - p).length() <= weld) return static_cast<int>(i);
        }
        body.vertices.push_back(p);
        return static_cast<int>(body.vertices.size()) - 1;
    };
    for (FaceOut& face : faces) {
        for (auto& loop : face.loops) {
            for (Seg3& seg : loop) {
                seg.va = vertexAt(seg.a);
                seg.vb = vertexAt(seg.b);
            }
        }
    }

    std::map<std::pair<int, int>, std::vector<int>> byEnds;
    std::vector<Vec3> middles;
    std::vector<int> forwardUses;
    std::vector<int> backwardUses;
    // The edge for one stretch of a boundary, from vertex va to vb.
    const auto edgeFor = [&](const Seg3& seg, int va, int vb, double span, const Vec3& e1,
                             const Vec3& e2, double from) {
        const Vec3& a = body.vertices[static_cast<std::size_t>(va)];
        const Vec3& b = body.vertices[static_cast<std::size_t>(vb)];
        const double half = from + span / 2.0;
        const Vec3 middle = seg.circle
                                ? seg.centre + (e1 * std::cos(half) + e2 * std::sin(half)) * seg.radius
                                : (a + b) / 2.0;
        std::vector<int>& candidates = byEnds[std::minmax(va, vb)];
        for (const int k : candidates) {
            const Edge& e = body.edges[static_cast<std::size_t>(k)];
            if ((e.type == CurveType::Circle) != seg.circle) continue;
            if ((middles[static_cast<std::size_t>(k)] - middle).length() > 4.0 * weld) continue;
            const bool forward = seg.circle ? dot(seg.axis, e.frame.z) > 0.0 : e.start == va;
            ++(forward ? forwardUses : backwardUses)[static_cast<std::size_t>(k)];
            return OrientedEdge{k, forward};
        }
        Edge e;
        e.start = va;
        e.end = vb;
        if (seg.circle) {
            const Vec3 x = a - seg.centre;
            e.type = CurveType::Circle;
            e.frame.origin = seg.centre;
            e.frame.z = seg.axis;
            e.frame.x = (x - seg.axis * dot(x, seg.axis)).normalized();
            e.radius = seg.radius;
            e.t0 = 0.0;
            e.t1 = span;
        }
        body.edges.push_back(e);
        middles.push_back(middle);
        forwardUses.push_back(1);
        backwardUses.push_back(0);
        candidates.push_back(static_cast<int>(body.edges.size()) - 1);
        return OrientedEdge{candidates.back(), true};
    };

    for (const FaceOut& source : faces) {
        Face face;
        face.surface = source.surface;
        face.sameSense = source.sameSense;
        face.name = source.name;
        face.u0 = source.u0;
        face.u1 = source.u1;
        face.v0 = source.v0;
        face.v1 = source.v1;
        for (const auto& segs : source.loops) {
            Loop loop;
            for (const Seg3& seg : segs) {
                // Vertices of other faces that lie along this stretch.
                const Vec3& a = body.vertices[static_cast<std::size_t>(seg.va)];
                const Vec3& b = body.vertices[static_cast<std::size_t>(seg.vb)];
                std::vector<std::pair<double, int>> stops;
                Vec3 e1, e2;
                double total;
                if (seg.circle) {
                    const Vec3 x = a - seg.centre;
                    e1 = (x - seg.axis * dot(x, seg.axis)).normalized();
                    e2 = cross(seg.axis, e1);
                    total = seg.span;
                    const double eps = weld / seg.radius;
                    for (std::size_t k = 0; k < body.vertices.size(); ++k) {
                        const Vec3 q = body.vertices[k] - seg.centre;
                        const double along = dot(q, e1);
                        const double across = dot(q, e2);
                        if (std::abs(dot(q, seg.axis)) > weld ||
                            std::abs(std::hypot(along, across) - seg.radius) > weld) {
                            continue;
                        }
                        const double angle = wrap(std::atan2(across, along));
                        if (angle > eps && angle < total - eps) stops.push_back({angle, static_cast<int>(k)});
                    }
                } else {
                    total = (b - a).length();
                    const Vec3 d = (b - a) / total;
                    for (std::size_t k = 0; k < body.vertices.size(); ++k) {
                        const Vec3 q = body.vertices[k] - a;
                        const double along = dot(q, d);
                        if (along <= weld || along >= total - weld) continue;
                        if ((q - d * along).length() <= weld) stops.push_back({along, static_cast<int>(k)});
                    }
                }
                std::sort(stops.begin(), stops.end());
                stops.push_back({total, seg.vb});
                double from = 0.0;
                int va = seg.va;
                for (const auto& stop : stops) {
                    loop.edges.push_back(edgeFor(seg, va, stop.second, stop.first - from, e1, e2, from));
                    from = stop.first;
                    va = stop.second;
                }
            }
            face.loops.push_back(std::move(loop));
        }
        body.faces.push_back(std::move(face));
    }

    for (std::size_t k = 0; k < body.edges.size(); ++k) {
        if (forwardUses[k] != 1 || backwardUses[k] != 1) {
            fail("the pieces of the result do not close up into a solid "
                 "(the bodies may only touch along a line, or be too thin to tell apart)");
        }
    }
    mergeSmoothVertices(body, tol);
    return body;
}

// ---------------------------------------------------------------- driver

AABB boxOf(const std::vector<FaceInfo>& faces) {
    AABB box;
    for (const FaceInfo& info : faces) {
        if (!info.box.valid) continue;
        box.expand(info.box.min);
        box.expand(info.box.max);
    }
    return box;
}

std::vector<FaceInfo> infosOf(const Body& body) {
    std::vector<FaceInfo> infos;
    for (const Face& face : body.faces) infos.push_back(makeInfo(body, face));
    return infos;
}

// A whole sphere has no preferred axis, but its face has one, and cuts have
// to follow it. Turn the sphere so that the first surface to cut it does.
void alignSphere(Body& body, const Body& other, double tol) {
    if (body.faces.size() != 1 || body.faces[0].surface.type != SurfaceType::Sphere) return;
    const Face& face = body.faces[0];
    if (face.u1 - face.u0 < kTwoPi - kAngleTol || face.v1 - face.v0 < kPi - kAngleTol) return;
    const Surface s = face.surface;
    const FaceInfo self = makeInfo(body, face);
    for (const Face& g : other.faces) {
        if (!boxesNear(self.box, makeInfo(other, g).box, tol)) continue;
        Axis axis;
        if (!commonAxis(s, g.surface, tol, axis)) continue;
        if (g.surface.type == SurfaceType::Sphere &&
            (g.surface.frame.origin - s.frame.origin).length() <= tol) {
            continue;  // concentric spheres agree on any axis
        }
        if (parallel(axis.dir, s.frame.z)) return;
        Body turned = makeSphere(s.radius);
        const Vec3 about = cross(Vec3{0.0, 0.0, 1.0}, axis.dir);
        turned = turned.rotated(about, std::atan2(about.length(), axis.dir.z))
                     .translated(s.frame.origin);
        turned.name = body.name;
        turned.faces[0].name = face.name;
        turned.faces[0].sameSense = face.sameSense;
        body = turned;
        return;
    }
}

enum class Op { Unite, Subtract, Intersect };

Body combine(Body a, Body b, Op op) {
    Body empty;
    empty.name = a.name;
    if (a.faces.empty()) return op == Op::Unite ? b : empty;
    if (b.faces.empty()) return op == Op::Intersect ? empty : a;
    detail::requireAnalytic(a, "brep boolean");
    detail::requireAnalytic(b, "brep boolean");

    AABB all = boxOf(infosOf(a));
    const AABB boxB = boxOf(infosOf(b));
    all.expand(boxB.min);
    all.expand(boxB.max);
    const double reach = std::max(all.size().length(), 1e-9);
    const double tol = 1e-7 * reach;

    alignSphere(a, b, tol);
    alignSphere(b, a, tol);
    const std::vector<FaceInfo> infoA = infosOf(a);
    const std::vector<FaceInfo> infoB = infosOf(b);

    // Which pieces of each body bound the result. Where two faces coincide
    // the piece is taken from `a`, when it bounds the result at all.
    bool (*keepA)(Where) = nullptr;
    bool (*keepB)(Where) = nullptr;
    switch (op) {
        case Op::Unite:
            keepA = [](Where w) { return w == Where::Outside || w == Where::OnSame; };
            keepB = [](Where w) { return w == Where::Outside; };
            break;
        case Op::Intersect:
            keepA = [](Where w) { return w == Where::Inside || w == Where::OnSame; };
            keepB = [](Where w) { return w == Where::Inside; };
            break;
        case Op::Subtract:
            keepA = [](Where w) { return w == Where::Outside || w == Where::OnOpposite; };
            keepB = [](Where w) { return w == Where::Inside; };
            break;
    }

    std::vector<FaceOut> pieces;
    const auto split = [&](const std::vector<FaceInfo>& mine, const Context& ctx) {
        for (const FaceInfo& info : mine) {
            if (info.face->surface.type == SurfaceType::Plane) {
                PlanarSplitter(info, ctx).run(pieces);
            } else {
                splitCurved(info, ctx, pieces);
            }
        }
    };
    split(infoA, Context{infoB, keepA, false, tol, reach, boxOf(infoB)});
    split(infoB, Context{infoA, keepB, op == Op::Subtract, tol, reach, boxOf(infoA)});
    if (pieces.empty()) return empty;

    Body result = sew(pieces, a.name, tol);
    const Report report = result.validate();
    if (!report.ok()) fail("the result is not a valid solid: " + report.problems.front());
    return result;
}

}  // namespace

int detail::locate(const Body& body, const Vec3& p) {
    requireAnalytic(body, "brep::locate");
    const std::vector<FaceInfo> faces = infosOf(body);
    const double tol = 1e-7 * std::max(boxOf(faces).size().length(), 1e-9);
    switch (classify(faces, boxOf(faces), p, Vec3{0.0, 0.0, 1.0}, tol)) {
        case Where::Inside:
            return 1;
        case Where::Outside:
            return -1;
        default:
            return 0;
    }
}

Body unite(const Body& a, const Body& b) { return combine(a, b, Op::Unite); }
Body subtract(const Body& a, const Body& b) { return combine(a, b, Op::Subtract); }
Body intersect(const Body& a, const Body& b) { return combine(a, b, Op::Intersect); }

}  // namespace cad::brep

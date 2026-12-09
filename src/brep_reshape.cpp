// Offsetting, shelling and drafting B-Rep bodies.
//
// All three keep the topology of the body and change the surfaces under its
// faces: an offset moves every surface along its normal, a draft leans flat
// walls about a neutral line and turns upright cylinders into cones. The
// vertices are then found again as the points where the new surfaces around
// them meet, and the edges as the lines and circles through those points.
// Where the new surfaces would meet in some other curve, or not at all, the
// operation is refused. A shell is the body less a copy of itself offset
// inwards, with the faces to be opened left where they are.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "brep_geom.hpp"
#include "cad/brep.hpp"

namespace cad::brep {

using namespace detail;

namespace {

constexpr double kPi = 3.14159265358979323846264338;
constexpr double kTwoPi = 2.0 * kPi;

struct Task {
    const char* name;

    [[noreturn]] void bad(const std::string& message) const {
        throw std::invalid_argument(std::string("brep::") + name + ": " + message);
    }
    [[noreturn]] void cannot(const std::string& message) const {
        throw std::runtime_error(std::string("brep::") + name + ": " + message);
    }
};

}  // namespace

double detail::signedDistance(const Surface& s, const Vec3& p, Vec3* gradient) {
    const Local q = toLocal(s.frame, p);
    const Vec3 radial = s.frame.x * std::cos(q.angle) + s.frame.y() * std::sin(q.angle);
    switch (s.type) {
        case SurfaceType::Plane:
            if (gradient) *gradient = s.frame.z;
            return q.h;
        case SurfaceType::Cylinder:
            if (gradient) *gradient = radial;
            return q.rr - s.radius;
        case SurfaceType::Cone: {
            const double c = std::cos(s.semiAngle);
            if (gradient) *gradient = radial * c - s.frame.z * std::sin(s.semiAngle);
            return (q.rr - (s.radius + q.h * std::tan(s.semiAngle))) * c;
        }
        case SurfaceType::Sphere: {
            const double d = std::hypot(q.rr, q.h);
            if (gradient) {
                *gradient = d > 0.0 ? (radial * q.rr + s.frame.z * q.h) / d : s.frame.z;
            }
            return d - s.radius;
        }
        case SurfaceType::Torus: {
            const double d = std::hypot(q.rr - s.radius, q.h);
            if (gradient) {
                *gradient = d > 0.0 ? (radial * (q.rr - s.radius) + s.frame.z * q.h) / d : radial;
            }
            return d - s.minorRadius;
        }
        case SurfaceType::Spline:
            return splineSignedDistance(s, p, gradient);
    }
    return 0.0;
}

namespace {

// The step of least length that brings every residual to zero, to first
// order: -J^T (J J^T)^-1 r for up to three rows.
Vec3 leastStep(const std::vector<Vec3>& rows, const std::vector<double>& residual) {
    const std::size_t m = rows.size();
    double g[3][4] = {};
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) g[i][j] = dot(rows[i], rows[j]);
        g[i][m] = residual[i];
    }
    for (std::size_t col = 0; col < m; ++col) {
        std::size_t pivot = col;
        for (std::size_t row = col + 1; row < m; ++row) {
            if (std::abs(g[row][col]) > std::abs(g[pivot][col])) pivot = row;
        }
        if (std::abs(g[pivot][col]) < 1e-300) return {};
        for (std::size_t k = 0; k <= m; ++k) std::swap(g[col][k], g[pivot][k]);
        for (std::size_t row = 0; row < m; ++row) {
            if (row == col) continue;
            const double factor = g[row][col] / g[col][col];
            for (std::size_t k = col; k <= m; ++k) g[row][k] -= factor * g[col][k];
        }
    }
    Vec3 step;
    for (std::size_t i = 0; i < m; ++i) step = step - rows[i] * (g[i][m] / g[i][i]);
    return step;
}

// The body with the given surfaces under its faces.
Body resurface(const Body& body, const std::vector<Surface>& surfaces, const Task& task) {
    Body out = body;
    for (std::size_t f = 0; f < out.faces.size(); ++f) out.faces[f].surface = surfaces[f];

    AABB box;
    for (const Vec3& v : body.vertices) box.expand(v);
    const double scale = std::max(1.0, box.valid ? box.size().length() : 1.0);
    const double tight = 1e-8 * scale;

    // The faces around each vertex and on either side of each edge.
    std::vector<std::vector<int>> facesAt(body.vertices.size());
    std::vector<std::vector<int>> facesOn(body.edges.size());
    const auto note = [](std::vector<int>& list, int f) {
        if (std::find(list.begin(), list.end(), f) == list.end()) list.push_back(f);
    };
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        for (const Loop& loop : body.faces[f].loops) {
            for (const OrientedEdge& oe : loop.edges) {
                const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
                note(facesOn[static_cast<std::size_t>(oe.edge)], static_cast<int>(f));
                note(facesAt[static_cast<std::size_t>(e.start)], static_cast<int>(f));
                note(facesAt[static_cast<std::size_t>(e.end)], static_cast<int>(f));
            }
            if (loop.edges.empty() && loop.vertex >= 0) {
                note(facesAt[static_cast<std::size_t>(loop.vertex)], static_cast<int>(f));
            }
        }
    }

    for (std::size_t v = 0; v < body.vertices.size(); ++v) {
        Vec3 p = body.vertices[v];
        bool fixed = false;
        // The tip of a cone goes where the new cone has its tip.
        for (const int f : facesAt[v]) {
            const Surface& before = body.faces[static_cast<std::size_t>(f)].surface;
            const Surface& after = surfaces[static_cast<std::size_t>(f)];
            if (before.type != SurfaceType::Cone || toLocal(before.frame, p).rr > tight) continue;
            if (after.type != SurfaceType::Cone) task.cannot("the tip of a cone would be lost");
            p = after.frame.origin - after.frame.z * (after.radius / std::tan(after.semiAngle));
            fixed = true;
        }
        if (!fixed) {
            // Three surfaces that cross squarely enough pin the point down;
            // others around the vertex (tangent to one of the three, as the
            // faces of a fillet are) must then pass through it by themselves.
            std::vector<int> pins;
            std::vector<Vec3> normals;
            for (const int f : facesAt[v]) {
                Vec3 n;
                signedDistance(surfaces[static_cast<std::size_t>(f)], p, &n);
                const bool fresh =
                    normals.empty() ||
                    (normals.size() == 1 && cross(normals[0], n).length() > 1e-6) ||
                    (normals.size() == 2 && std::abs(dot(cross(normals[0], normals[1]), n)) > 1e-6);
                if (fresh && normals.size() < 3) {
                    pins.push_back(f);
                    normals.push_back(n);
                }
            }
            for (int round = 0; round < 80; ++round) {
                std::vector<Vec3> rows(pins.size());
                std::vector<double> residual(pins.size());
                double worst = 0.0;
                for (std::size_t i = 0; i < pins.size(); ++i) {
                    residual[i] =
                        signedDistance(surfaces[static_cast<std::size_t>(pins[i])], p, &rows[i]);
                    worst = std::max(worst, std::abs(residual[i]));
                }
                if (worst < 1e-14 * scale) break;
                p = p + leastStep(rows, residual);
            }
        }
        for (const int f : facesAt[v]) {
            if (std::abs(signedDistance(surfaces[static_cast<std::size_t>(f)], p)) > tight) {
                task.cannot("the faces around vertex " + std::to_string(v) +
                            " would no longer meet in one point");
            }
        }
        out.vertices[v] = p;
    }

    const double loose = 1e-7 * scale;
    const auto onFaces = [&](std::size_t edge, const Vec3& p) {
        for (const int f : facesOn[edge]) {
            if (std::abs(signedDistance(surfaces[static_cast<std::size_t>(f)], p)) > loose) {
                return false;
            }
        }
        return true;
    };
    const std::string tooMuch = "the amount is too large: ";
    for (std::size_t i = 0; i < body.edges.size(); ++i) {
        const Edge& before = body.edges[i];
        Edge& e = out.edges[i];
        const Vec3& a = out.vertices[static_cast<std::size_t>(e.start)];
        const Vec3& b = out.vertices[static_cast<std::size_t>(e.end)];
        const std::string which = "edge " + std::to_string(i);
        bool fits = true;
        if (e.type == CurveType::Line) {
            const Vec3 was = body.vertices[static_cast<std::size_t>(before.end)] -
                             body.vertices[static_cast<std::size_t>(before.start)];
            if ((b - a).length() < loose || dot(b - a, was) <= 0.0) {
                task.bad(tooMuch + which + " shrinks to nothing");
            }
            for (const double t : {0.25, 0.5, 0.75}) fits = fits && onFaces(i, lerp(a, b, t));
        } else {
            const Vec3& axis = before.frame.z;
            const Vec3 centre = before.frame.origin + axis * dot(a - before.frame.origin, axis);
            const double radius = (a - centre).length();
            if (radius < loose) task.bad(tooMuch + which + " shrinks to nothing");
            const Vec3 towards = (a - centre) / radius;
            e.frame.origin = centre;
            e.frame.x = towards * std::cos(e.t0) - cross(axis, towards) * std::sin(e.t0);
            e.radius = radius;
            if (e.start != e.end) {
                const Local q = toLocal(e.frame, b);
                if (std::abs(q.rr - radius) > loose || std::abs(q.h) > loose) fits = false;
                double span = std::fmod(q.angle - e.t0, kTwoPi);
                if (span <= 0.0) span += kTwoPi;
                const double was = before.t1 - before.t0;
                if (std::abs(span - was) > kPi) task.bad(tooMuch + which + " shrinks to nothing");
                e.t1 = e.t0 + span;
            }
            for (const double t : {0.25, 0.5, 0.75}) {
                fits = fits && onFaces(i, circlePoint(e, e.t0 + (e.t1 - e.t0) * t));
            }
        }
        if (!fits) {
            task.cannot("the faces along " + which +
                        " would no longer meet in a straight line or a circle");
        }
    }

    try {
        out.deriveDomains();
    } catch (const std::invalid_argument&) {
        task.cannot("a curved face would no longer be bounded by circles about its axis and "
                    "straight lines along it");
    }
    const Report report = out.validate();
    if (!report.ok()) {
        task.bad(tooMuch + "the result is not a valid solid (" + report.problems.front() + ")");
    }
    return out;
}

// A face's surface moved `distance` along the outward normal of the face.
Surface moved(const Face& face, double distance, const Task& task, std::size_t index) {
    Surface s = face.surface;
    const double d = face.sameSense ? distance : -distance;
    const std::string which = "face " + std::to_string(index);
    switch (s.type) {
        case SurfaceType::Spline:  // refused before this is reached
            break;
        case SurfaceType::Plane:
            s.frame.origin = s.frame.origin + s.frame.z * d;
            break;
        case SurfaceType::Cone:
            s.radius += d / std::cos(s.semiAngle);
            break;
        case SurfaceType::Cylinder:
        case SurfaceType::Sphere:
            s.radius += d;
            if (s.radius <= 0.0) task.bad("the amount is too large: " + which + " has a smaller radius");
            break;
        case SurfaceType::Torus:
            s.minorRadius += d;
            if (s.minorRadius <= 0.0 || s.minorRadius >= s.radius) {
                task.bad("the amount is too large for the torus of " + which);
            }
            break;
    }
    return s;
}

void checkBody(const Body& body, const Task& task) {
    if (hasSplines(body)) {
        task.bad("the body has spline faces or edges, and this operation works on planes, "
                 "cylinders, cones, spheres and tori only");
    }
    const Report report = body.validate();
    if (!report.ok()) task.bad("the body is not a valid solid: " + report.problems.front());
}

std::vector<char> chosen(const Body& body, const std::vector<int>& faces, const Task& task) {
    std::vector<char> mark(body.faces.size(), 0);
    for (const int f : faces) {
        if (f < 0 || static_cast<std::size_t>(f) >= body.faces.size()) {
            task.bad("there is no face " + std::to_string(f));
        }
        mark[static_cast<std::size_t>(f)] = 1;
    }
    return mark;
}

Body offsetBy(const Body& body, const std::vector<double>& distances, const Task& task) {
    if (distances.size() != body.faces.size()) {
        task.bad("one distance is needed for each of the " + std::to_string(body.faces.size()) +
                 " faces");
    }
    checkBody(body, task);
    std::vector<Surface> surfaces;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        if (!std::isfinite(distances[f])) task.bad("a distance is not a number");
        surfaces.push_back(moved(body.faces[f], distances[f], task, f));
    }
    return resurface(body, surfaces, task);
}

Vec3 turned(const Vec3& v, const Vec3& axis, double angle) {
    return v * std::cos(angle) + cross(axis, v) * std::sin(angle) +
           axis * (dot(axis, v) * (1.0 - std::cos(angle)));
}

}  // namespace

Body offsetFaces(const Body& body, const std::vector<double>& distances) {
    return offsetBy(body, distances, Task{"offsetFaces"});
}

Body offset(const Body& body, double distance) {
    return offsetBy(body, std::vector<double>(body.faces.size(), distance), Task{"offset"});
}

Body shell(const Body& body, const std::vector<int>& openFaces, double thickness) {
    const Task task{"shell"};
    if (!(thickness > 0.0) || !std::isfinite(thickness)) task.bad("the thickness must be positive");
    const std::vector<char> open = chosen(body, openFaces, task);
    std::vector<double> distances(body.faces.size());
    for (std::size_t f = 0; f < distances.size(); ++f) distances[f] = open[f] ? 0.0 : -thickness;
    Body inside = offsetBy(body, distances, task);
    if (!(inside.massProperties().volume < body.massProperties().volume)) {
        task.bad("the thickness is too large: nothing would be hollowed out");
    }
    for (Face& face : inside.faces) face.name = "inside";
    try {
        Body result = subtract(body, inside);
        result.name = body.name;
        return result;
    } catch (const std::runtime_error& error) {
        task.cannot(std::string("the inside cannot be cut out (") + error.what() + ")");
    }
}

Body draft(const Body& body, const std::vector<int>& faces, const Vec3& pullDirection,
           const Vec3& neutralPoint, double angle) {
    const Task task{"draft"};
    if (!std::isfinite(angle) || std::abs(angle) >= 0.49 * kPi) {
        task.bad("the angle must be less than 88 degrees either way");
    }
    if (!(pullDirection.length() > 0.0)) task.bad("the pull direction has no length");
    const Vec3 pull = pullDirection.normalized();
    const std::vector<char> pick = chosen(body, faces, task);
    checkBody(body, task);
    if (angle == 0.0) return body;

    std::vector<Surface> surfaces;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        const Face& face = body.faces[f];
        Surface s = face.surface;
        surfaces.push_back(s);
        if (!pick[f]) continue;
        const std::string which = "face " + std::to_string(f);
        const double sense = face.sameSense ? 1.0 : -1.0;
        if (s.type == SurfaceType::Plane) {
            // Lean the face about the line where it crosses the neutral
            // plane, its outward normal turning towards the pull.
            const Vec3 normal = s.frame.z * sense;
            const Vec3 hinge = cross(normal, pull);
            if (hinge.length() < 1e-9) {
                task.bad(which + " is square to the pull direction and cannot lean either way");
            }
            const Vec3 uphill = pull - normal * dot(pull, normal);
            const Vec3 onHinge = s.frame.origin +
                                 uphill * (dot(neutralPoint - s.frame.origin, pull) / dot(uphill, pull));
            s.frame.origin = onHinge;
            s.frame.z = turned(normal, hinge.normalized(), angle).normalized() * sense;
            s.frame.x = hinge.normalized();
        } else if (s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone) {
            // A wall of revolution about the pull direction opens or closes
            // as a cone, keeping its radius at the neutral plane.
            const double along = dot(s.frame.z, pull);
            if (std::abs(along) < 1.0 - 1e-9) {
                task.cannot(which + " is round about an axis that is not the pull direction");
            }
            const double height = dot(neutralPoint - s.frame.origin, s.frame.z);
            const double before = s.type == SurfaceType::Cone ? s.semiAngle : 0.0;
            const double kept = s.radius + height * std::tan(before);
            const double after = before - angle * sense * (along > 0.0 ? 1.0 : -1.0);
            if (std::abs(after) >= 0.49 * kPi) task.bad(which + " would lean over too far");
            if (std::abs(after) < 1e-12) {
                s.type = SurfaceType::Cylinder;
                s.semiAngle = 0.0;
                s.radius = kept;
            } else {
                s.type = SurfaceType::Cone;
                s.semiAngle = after;
                s.radius = kept - height * std::tan(after);
            }
        } else {
            task.cannot(which + " is a sphere or a torus; only flat faces, cylinders and cones "
                                "can be drafted");
        }
        surfaces.back() = s;
    }
    return resurface(body, surfaces, task);
}

std::vector<int> facesNamed(const Body& body, const std::string& name) {
    std::vector<int> found;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        if (body.faces[f].name == name) found.push_back(static_cast<int>(f));
    }
    return found;
}

std::vector<int> facesFacing(const Body& body, const Vec3& direction) {
    const Vec3 d = direction.normalized();
    std::vector<int> found;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        const Face& face = body.faces[f];
        if (face.surface.type != SurfaceType::Plane) continue;
        if (dot(face.surface.frame.z, d) * (face.sameSense ? 1.0 : -1.0) > 1.0 - 1e-9) {
            found.push_back(static_cast<int>(f));
        }
    }
    return found;
}

std::vector<int> facesAlong(const Body& body, const Vec3& direction) {
    const Vec3 d = direction.normalized();
    std::vector<int> found;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        const Surface& s = body.faces[f].surface;
        const double along = std::abs(dot(s.frame.z, d));
        const bool wall = s.type == SurfaceType::Plane
                              ? along < 1e-9
                              : (s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone) &&
                                    along > 1.0 - 1e-9;
        if (wall) found.push_back(static_cast<int>(f));
    }
    return found;
}

}  // namespace cad::brep

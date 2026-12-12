// Lofts and sweeps as B-Rep bodies.
//
// A sweep carries a profile along a path of straight pieces and arcs that
// run into each other smoothly. Along a straight piece the profile makes a
// prism (or a cylinder), around an arc a part of a solid of revolution (or
// of a torus); the pieces are joined with the exact booleans. A loft joins
// sections with ruled faces: polygons with flat faces, circles on one axis
// with cones.

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/brep.hpp"

namespace cad::brep {

namespace {

constexpr double kPi = 3.14159265358979323846264338;
constexpr double kTwoPi = 2.0 * kPi;

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }
[[noreturn]] void cannot(const std::string& message) { throw std::runtime_error(message); }

Vec3 turned(const Vec3& v, const Vec3& axis, double angle) {
    return v * std::cos(angle) + cross(axis, v) * std::sin(angle) +
           axis * (dot(axis, v) * (1.0 - std::cos(angle)));
}

Mat4 placement(const Vec3& x, const Vec3& y, const Vec3& z, const Vec3& origin) {
    Mat4 m;
    const Vec3 columns[3] = {x, y, z};
    for (int col = 0; col < 3; ++col) {
        m.at(0, col) = columns[col].x;
        m.at(1, col) = columns[col].y;
        m.at(2, col) = columns[col].z;
    }
    m.at(0, 3) = origin.x;
    m.at(1, 3) = origin.y;
    m.at(2, 3) = origin.z;
    return m;
}

// Some direction square to a given one.
Vec3 anySquareTo(const Vec3& d) {
    const Vec3 other = std::abs(d.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    return cross(other, d).normalized();
}

// Newell's normal of a polygon, its length twice the area.
Vec3 polygonNormal(const std::vector<Vec3>& points, const std::vector<int>& loop) {
    Vec3 n;
    for (std::size_t i = 0; i < loop.size(); ++i) {
        const Vec3& a = points[static_cast<std::size_t>(loop[i])];
        const Vec3& b = points[static_cast<std::size_t>(loop[(i + 1) % loop.size()])];
        n = n + cross(a, b);
    }
    return n;
}

double sizeOf(const std::vector<Vec3>& points) {
    AABB box;
    for (const Vec3& p : points) box.expand(p);
    return std::max(1e-12, box.valid ? box.size().length() : 0.0);
}

bool isFlat(const std::vector<Vec3>& points, const std::vector<int>& loop, double tol) {
    const Vec3 n = polygonNormal(points, loop);
    if (n.length() < 1e-300) return false;
    const Vec3 unit = n.normalized();
    const Vec3& first = points[static_cast<std::size_t>(loop[0])];
    for (const int i : loop) {
        if (std::abs(dot(points[static_cast<std::size_t>(i)] - first, unit)) > tol) return false;
    }
    return true;
}

// ---------------------------------------------------------------- sweeps

// The part of a solid about the Z axis between the angles 0 and `angle`.
// `reach` and the heights bound the solid; its seam is turned out of the way
// first, so that the cuts go through plain surface. The wedge is kept just
// larger than the solid. The cut is made with the solid scaled to reach 100
// units and the result scaled back: some of the boolean's tolerances do not
// grow with the size of the bodies, and the cuts of a torus bent on a radius
// of a few metres, with a thick tube, failed to close.
Body slice(const Body& whole, double angle, double reach, double low, double high) {
    const double f = 100.0 / reach;
    low *= f;
    high *= f;
    const int steps = std::max(1, static_cast<int>(std::ceil(angle / (kPi / 3.0) - 1e-9)));
    const double step = angle / steps;
    const double far = 1.02 * 100.0 / std::cos(step / 2.0) + 1.0;
    std::vector<Vec2> fan{{0.0, 0.0}};
    for (int k = 0; k <= steps; ++k) {
        fan.push_back({far * std::cos(k * step), far * std::sin(k * step)});
    }
    const double spare = 1.0 + 0.05 * (high - low);
    const Body wedge = brep::extrude(fan, high - low + 2.0 * spare).translated({0.0, 0.0, low - spare});
    return intersect(whole.scaled(f).rotated({0.0, 0.0, 1.0}, angle / 2.0 + kPi), wedge).scaled(1.0 / f);
}

// Makes coordinates that are equal but for rounding exactly equal, so that
// a side meant to sweep out a plane or a cylinder is not taken for a cone.
void snap(std::vector<Vec2>& points, double scale) {
    const double tol = 1e-12 * std::max(1.0, scale);
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(points[i].x - points[j].x) <= tol) points[i].x = points[j].x;
            if (std::abs(points[i].y - points[j].y) <= tol) points[i].y = points[j].y;
        }
    }
}

struct Outline {
    bool round = false;
    std::vector<Vec2> corners;
    double radius = 0.0;
};

Body sweepAlong(const Outline& outline, const Path& path, const char* name) {
    const std::string who = std::string("brep::") + name + ": ";
    if (path.pieces().empty()) bad(who + "the path has no pieces");
    if (outline.round && !(outline.radius > 0.0)) bad(who + "the radius must be positive");
    double reachOut = outline.radius;
    for (const Vec2& p : outline.corners) reachOut = std::max(reachOut, std::hypot(p.x, p.y));

    Body all;
    for (std::size_t k = 0; k < path.pieces().size(); ++k) {
        const Path::Piece& piece = path.pieces()[k];
        const Vec3 x = piece.x;
        const Vec3 y = cross(piece.tangent, x);
        const std::string which = "piece " + std::to_string(k) + " of the path";
        Body part;
        if (!piece.arc) {
            part = outline.round ? makeCylinder(outline.radius, piece.length)
                                   : brep::extrude(outline.corners, piece.length);
            part = part.transformed(placement(x, y, piece.tangent, piece.start));
        } else {
            // Seen from the axis of the bend: distance from it, and height
            // along it.
            const Vec3 n = piece.toward;
            const Vec3 axis = cross(piece.tangent, n);
            const double reach = piece.radius + reachOut;
            if (outline.round) {
                if (piece.radius <= outline.radius * (1.0 + 1e-9)) {
                    bad(who + which + " bends more tightly than the radius of the profile");
                }
                part = slice(makeTorus(piece.radius, outline.radius), piece.angle, reach,
                             -outline.radius, outline.radius);
            } else {
                std::vector<Vec2> section;
                double low = 0.0;
                double high = 0.0;
                for (const Vec2& p : outline.corners) {
                    const Vec3 q = x * p.x + y * p.y;
                    section.push_back({piece.radius - dot(q, n), dot(q, axis)});
                }
                snap(section, reach);
                for (const Vec2& p : section) {
                    if (p.x <= 1e-9 * reach) {
                        bad(who + which + " bends so tightly that the profile reaches its axis");
                    }
                    low = std::min(low, p.y);
                    high = std::max(high, p.y);
                }
                part = slice(brep::revolve(section), piece.angle, reach, low, high);
            }
            part = part.transformed(
                placement(-n, piece.tangent, axis, piece.start + n * piece.radius));
        }
        try {
            all = k == 0 ? part : unite(all, part);
        } catch (const std::runtime_error& error) {
            cannot(who + which + " cannot be joined to the ones before it (" + error.what() + ")");
        }
    }

    // The two ends, where the path is not closed.
    const Path::Piece& first = path.pieces().front();
    const Vec3 last = path.end();
    const Vec3 lastWay = path.endDirection();
    const double tol = 1e-7 * std::max(1.0, path.length() + reachOut);
    for (Face& face : all.faces) {
        face.name = "side";
        if (face.surface.type != SurfaceType::Plane) continue;
        const Vec3 normal = face.sameSense ? face.surface.frame.z : -face.surface.frame.z;
        const Vec3& on = face.surface.frame.origin;
        const bool atStart = dot(normal, first.tangent) < -1.0 + 1e-9 &&
                             std::abs(dot(on - first.start, normal)) < tol;
        const bool atEnd =
            dot(normal, lastWay) > 1.0 - 1e-9 && std::abs(dot(on - last, normal)) < tol;
        if (atStart && atEnd) {
            // After half a turn both ends lie in one plane, facing the same
            // way: the nearer end of the path decides.
            const Edge& e = all.edges[static_cast<std::size_t>(face.loops[0].edges[0].edge)];
            const Vec3& corner = all.vertices[static_cast<std::size_t>(e.start)];
            face.name = (corner - first.start).length() <= (corner - last).length() ? "start" : "end";
        } else if (atStart) {
            face.name = "start";
        } else if (atEnd) {
            face.name = "end";
        }
    }
    all.name = "sweep";
    return all;
}

// ---------------------------------------------------------------- lofts

Body loftCircles(const std::vector<Section>& sections) {
    const std::string who = "brep::loft: ";
    const Section* firstRound = nullptr;
    for (const Section& s : sections) {
        if (s.round && !firstRound) firstRound = &s;
    }
    if (!(firstRound->normal.length() > 0.0)) bad(who + "a circle's normal has no length");
    Vec3 axis = firstRound->normal.normalized();
    const Vec3 base = firstRound->centre;
    const auto centreOf = [](const Section& s) { return s.round ? s.centre : s.points[0]; };
    if (dot(centreOf(sections.back()) - centreOf(sections.front()), axis) < 0.0) axis = -axis;

    const double scale =
        std::max(1.0, (centreOf(sections.back()) - centreOf(sections.front())).length());
    std::vector<Vec2> profile;
    for (std::size_t k = 0; k < sections.size(); ++k) {
        const Section& s = sections[k];
        const std::string which = "section " + std::to_string(k);
        if (!s.round && (k != 0 && k + 1 != sections.size())) {
            bad(who + which + " is a point; only the first and last section may be");
        }
        const Vec3 at = centreOf(s);
        const double h = dot(at - base, axis);
        if ((at - base - axis * h).length() > 1e-9 * scale) {
            cannot(who + which + " is not centred on the axis of the first circle; a loft of "
                                 "circles is made of cones about one axis");
        }
        if (s.round) {
            if (!(s.radius > 0.0)) bad(who + which + " needs a positive radius");
            if (!(s.normal.length() > 0.0) ||
                std::abs(dot(s.normal.normalized(), axis)) < 1.0 - 1e-12) {
                cannot(who + which + " is tilted against the first circle");
            }
        }
        if (k > 0 && h <= profile.back().y + 1e-12 * scale) {
            bad(who + which + " is not beyond the one before it along the axis");
        }
        if (k == 0 && s.round) profile.push_back({0.0, h});
        profile.push_back({s.round ? s.radius : 0.0, h});
        if (k + 1 == sections.size() && s.round) profile.push_back({0.0, h});
    }
    const Vec3 x = anySquareTo(axis);
    Body body = brep::revolve(profile).transformed(placement(x, cross(axis, x), axis, base));
    const double low = profile.front().y;
    const double high = profile.back().y;
    for (Face& face : body.faces) {
        face.name = "side";
        if (face.surface.type != SurfaceType::Plane) continue;
        const double h = dot(face.surface.frame.origin - base, axis);
        face.name = std::abs(h - low) < std::abs(h - high) ? "start" : "end";
    }
    body.name = "loft";
    return body;
}

Body loftPolygons(const std::vector<Section>& sections) {
    const std::string who = "brep::loft: ";
    std::size_t corners = 0;
    for (std::size_t k = 0; k < sections.size(); ++k) {
        const std::size_t n = sections[k].points.size();
        const bool end = k == 0 || k + 1 == sections.size();
        const std::string which = "section " + std::to_string(k);
        if (n == 1) {
            if (!end) bad(who + which + " is a point; only the first and last section may be");
            continue;
        }
        if (n < 3) bad(who + which + " needs three or more corners");
        if (corners != 0 && n != corners) {
            bad(who + which + " has " + std::to_string(n) + " corners, the ones before it " +
                std::to_string(corners) + "; sections are joined corner to corner");
        }
        corners = n;
    }
    if (corners == 0) bad(who + "a loft needs more than two points");

    // All corners in one list, equal ones only once.
    std::vector<Vec3> every;
    for (const Section& s : sections) every.insert(every.end(), s.points.begin(), s.points.end());
    const double scale = sizeOf(every);
    const double weld = 1e-10 * scale;
    std::vector<Vec3> points;
    std::vector<std::vector<int>> index(sections.size());
    for (std::size_t k = 0; k < sections.size(); ++k) {
        for (const Vec3& p : sections[k].points) {
            int found = -1;
            for (std::size_t i = 0; i < points.size() && found < 0; ++i) {
                if ((points[i] - p).length() <= weld) found = static_cast<int>(i);
            }
            if (found < 0) {
                points.push_back(p);
                found = static_cast<int>(points.size()) - 1;
            }
            index[k].push_back(found);
        }
    }

    std::vector<std::vector<int>> faces;
    std::vector<std::string> names;
    const auto add = [&](const std::vector<int>& loop, const std::string& name) {
        std::vector<int> kept;
        for (const int i : loop) {
            if (kept.empty() || kept.back() != i) kept.push_back(i);
        }
        while (kept.size() > 1 && kept.front() == kept.back()) kept.pop_back();
        if (kept.size() < 3) return;
        faces.push_back(kept);
        names.push_back(name);
    };
    const double flat = 1e-9 * scale;
    const auto distance = [&](int a, int b) {
        return (points[static_cast<std::size_t>(a)] - points[static_cast<std::size_t>(b)]).length();
    };
    if (index.front().size() > 1) {
        if (!isFlat(points, index.front(), flat)) bad(who + "section 0 is not flat");
        add(std::vector<int>(index.front().rbegin(), index.front().rend()), "start");
    }
    for (std::size_t k = 0; k + 1 < sections.size(); ++k) {
        const std::vector<int>& lower = index[k];
        const std::vector<int>& upper = index[k + 1];
        for (std::size_t i = 0; i < corners; ++i) {
            const std::size_t j = (i + 1) % corners;
            const int a = lower[lower.size() == 1 ? 0 : i];
            const int b = lower[lower.size() == 1 ? 0 : j];
            const int c = upper[upper.size() == 1 ? 0 : j];
            const int d = upper[upper.size() == 1 ? 0 : i];
            const bool quad = a != b && c != d && a != d && b != c;
            if (!quad || isFlat(points, {a, b, c, d}, flat)) {
                add({a, b, c, d}, "side");
            } else if (distance(a, c) <= distance(b, d)) {
                // A twisted side is folded along its shorter diagonal.
                add({a, b, c}, "side");
                add({a, c, d}, "side");
            } else {
                add({a, b, d}, "side");
                add({b, c, d}, "side");
            }
        }
    }
    if (index.back().size() > 1) {
        const std::string which = "section " + std::to_string(sections.size() - 1);
        if (!isFlat(points, index.back(), flat)) bad(who + which + " is not flat");
        add(index.back(), "end");
    }

    // The sections may wind either way: turn the faces to look outwards.
    double sixVolumes = 0.0;
    for (const std::vector<int>& loop : faces) {
        for (std::size_t i = 1; i + 1 < loop.size(); ++i) {
            sixVolumes += dot(points[static_cast<std::size_t>(loop[0])],
                              cross(points[static_cast<std::size_t>(loop[i])],
                                    points[static_cast<std::size_t>(loop[i + 1])]));
        }
    }
    if (sixVolumes < 0.0) {
        for (std::vector<int>& loop : faces) std::reverse(loop.begin(), loop.end());
    }
    Body body;
    try {
        body = makePolyhedron(points, faces);
    } catch (const std::invalid_argument& error) {
        bad(who + "the sections do not join into a solid (" + error.what() + ")");
    }
    for (std::size_t f = 0; f < body.faces.size(); ++f) body.faces[f].name = names[f];
    body.name = "loft";
    return body;
}

}  // namespace

// ---------------------------------------------------------------- polyhedra

Body makePolyhedron(const std::vector<Vec3>& points, const std::vector<std::vector<int>>& faces) {
    const std::string who = "brep::makePolyhedron: ";
    if (faces.size() < 4) bad(who + "a solid needs four or more faces");
    const double scale = sizeOf(points);
    Body body;
    body.name = "polyhedron";
    body.vertices = points;
    std::map<std::pair<int, int>, int> edgeOf;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        const std::vector<int>& loop = faces[f];
        const std::string which = "face " + std::to_string(f);
        if (loop.size() < 3) bad(who + which + " needs three or more corners");
        for (const int i : loop) {
            if (i < 0 || static_cast<std::size_t>(i) >= points.size()) {
                bad(who + which + " names a point that does not exist");
            }
        }
        const Vec3 normal = polygonNormal(points, loop);
        if (normal.length() < 1e-12 * scale * scale) bad(who + which + " has no area");
        if (!isFlat(points, loop, 1e-9 * scale)) bad(who + which + " is not flat");

        Face face;
        face.name = which;
        face.surface.frame.origin = points[static_cast<std::size_t>(loop[0])];
        face.surface.frame.z = normal.normalized();
        Vec3 along;
        for (std::size_t i = 1; i < loop.size() && along.length() < 1e-9 * scale; ++i) {
            along = points[static_cast<std::size_t>(loop[i])] - face.surface.frame.origin;
            along = along - face.surface.frame.z * dot(along, face.surface.frame.z);
        }
        face.surface.frame.x = along.normalized();
        Loop outline;
        for (std::size_t i = 0; i < loop.size(); ++i) {
            const int a = loop[i];
            const int b = loop[(i + 1) % loop.size()];
            if (a == b) bad(who + which + " repeats a corner");
            const std::pair<int, int> key{std::min(a, b), std::max(a, b)};
            auto found = edgeOf.find(key);
            if (found == edgeOf.end()) {
                Edge e;
                e.start = key.first;
                e.end = key.second;
                body.edges.push_back(e);
                found = edgeOf.emplace(key, static_cast<int>(body.edges.size()) - 1).first;
            }
            outline.edges.push_back({found->second, a < b});
        }
        face.loops.push_back(outline);
        body.faces.push_back(face);
    }
    const Report report = body.validate();
    if (!report.ok()) bad(who + "the faces do not make a valid solid: " + report.problems.front());
    return body;
}

// ---------------------------------------------------------------- sections, paths

Section Section::polygon(std::vector<Vec3> corners) {
    Section s;
    s.points = std::move(corners);
    return s;
}

Section Section::polygon(const std::vector<Vec2>& corners, double z) {
    Section s;
    for (const Vec2& p : corners) s.points.push_back({p.x, p.y, z});
    return s;
}

Section Section::circle(const Vec3& centre, const Vec3& normal, double radius) {
    Section s;
    s.round = true;
    s.centre = centre;
    s.normal = normal;
    s.radius = radius;
    return s;
}

Section Section::point(const Vec3& at) {
    Section s;
    s.points = {at};
    return s;
}

Path::Path(const Vec3& start, const Vec3& direction)
    : Path(start, direction,
           direction.length() > 0.0 ? anySquareTo(direction.normalized()) : Vec3{1.0, 0.0, 0.0}) {}

Path::Path(const Vec3& start, const Vec3& direction, const Vec3& profileX) : at_(start) {
    if (!(direction.length() > 0.0)) bad("brep::Path: the direction has no length");
    way_ = direction.normalized();
    const Vec3 across = profileX - way_ * dot(profileX, way_);
    if (!(across.length() > 1e-9 * std::max(1.0, profileX.length()))) {
        bad("brep::Path: the profile's x direction runs along the path");
    }
    x_ = across.normalized();
}

Path& Path::line(double length) {
    if (!(length > 0.0) || !std::isfinite(length)) {
        bad("brep::Path::line: the length must be positive");
    }
    Piece piece;
    piece.start = at_;
    piece.tangent = way_;
    piece.x = x_;
    piece.length = length;
    pieces_.push_back(piece);
    at_ = at_ + way_ * length;
    return *this;
}

Path& Path::arc(double radius, double angle, const Vec3& toward) {
    if (!(radius > 0.0) || !std::isfinite(radius)) {
        bad("brep::Path::arc: the radius must be positive");
    }
    if (!(angle > 0.0) || angle > kTwoPi - 1e-3) {
        bad("brep::Path::arc: the angle must be more than 0 and less than a full turn");
    }
    const Vec3 across = toward - way_ * dot(toward, way_);
    if (!(across.length() > 1e-9 * std::max(1.0, toward.length()))) {
        bad("brep::Path::arc: the direction to bend towards runs along the path");
    }
    Piece piece;
    piece.arc = true;
    piece.start = at_;
    piece.tangent = way_;
    piece.x = x_;
    piece.radius = radius;
    piece.angle = angle;
    piece.toward = across.normalized();
    piece.length = radius * angle;
    pieces_.push_back(piece);
    const Vec3 axis = cross(way_, piece.toward);
    const Vec3 centre = at_ + piece.toward * radius;
    at_ = centre + turned(at_ - centre, axis, angle);
    way_ = turned(way_, axis, angle).normalized();
    x_ = turned(x_, axis, angle);
    x_ = (x_ - way_ * dot(x_, way_)).normalized();
    return *this;
}

double Path::length() const {
    double total = 0.0;
    for (const Piece& piece : pieces_) total += piece.length;
    return total;
}

Body sweep(const std::vector<Vec2>& profile, const Path& path) {
    Outline outline;
    outline.corners = profile;
    return sweepAlong(outline, path, "sweep");
}

Body sweepCircle(double radius, const Path& path) {
    Outline outline;
    outline.round = true;
    outline.radius = radius;
    return sweepAlong(outline, path, "sweepCircle");
}

Body loft(const std::vector<Section>& sections) {
    const std::string who = "brep::loft: ";
    if (sections.size() < 2) bad(who + "two or more sections are needed");
    bool anyRound = false;
    bool anyPolygon = false;
    for (std::size_t k = 0; k < sections.size(); ++k) {
        const Section& s = sections[k];
        if (!s.round && s.points.empty()) bad(who + "section " + std::to_string(k) + " is empty");
        anyRound = anyRound || s.round;
        anyPolygon = anyPolygon || (!s.round && s.points.size() > 1);
    }
    if (anyRound && anyPolygon) {
        cannot(who + "circles and polygons cannot be joined: the face between them would be "
                     "neither flat nor a cone");
    }
    return anyRound ? loftCircles(sections) : loftPolygons(sections);
}

}  // namespace cad::brep

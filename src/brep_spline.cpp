// Faces on NURBS surfaces and edges on NURBS curves: the geometry the rest of
// the B-Rep code asks of them, and the makers that build solids out of them.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "brep_geom.hpp"
#include "cad/brep.hpp"
#include "cad/nurbs.hpp"

namespace cad::brep {
namespace detail {

struct PatchSides {
    nurbs::Curve curve[4];
    bool collapsed[4] = {};
    bool closed[4] = {};
    double scale = 1.0;
};

namespace {

const nurbs::Curve& curveOf(const Edge& e) {
    if (!e.spline) throw std::invalid_argument("brep: a spline edge has no curve");
    return *e.spline;
}

const nurbs::Surface& surfaceOf(const Surface& s) {
    if (!s.spline) throw std::invalid_argument("brep: a spline face has no surface");
    return *s.spline;
}

std::vector<double> breaksOf(const std::vector<double>& knots) {
    std::vector<double> out;
    for (const double k : knots) {
        if (out.empty() || k > out.back()) out.push_back(k);
    }
    return out;
}

}  // namespace

void requireAnalytic(const Body& body, const char* operation) {
    if (hasSplines(body)) {
        throw std::invalid_argument(std::string(operation) +
                                    ": the body has spline faces or edges, and this operation "
                                    "works on planes, cylinders, cones, spheres and tori only");
    }
}

Vec3 splinePoint(const Edge& e, double t) { return curveOf(e).at(t); }

Vec3 splineTangent(const Edge& e, double t) { return curveOf(e).derivatives(t, 1)[1]; }

std::vector<double> splineEdgeBreaks(const Edge& e) {
    std::vector<double> out{e.t0};
    for (const double k : breaksOf(curveOf(e).knots)) {
        if (k > e.t0 + 1e-12 && k < e.t1 - 1e-12) out.push_back(k);
    }
    out.push_back(e.t1);
    return out;
}

std::vector<Vec3> edgePoints(const Body& body, const OrientedEdge& oe, int n) {
    const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
    std::vector<Vec3> points;
    if (e.type == CurveType::Spline) {
        const std::vector<double> breaks = splineEdgeBreaks(e);
        points.push_back(splinePoint(e, e.t0));
        for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
            for (int k = 1; k <= n; ++k) {
                points.push_back(splinePoint(
                    e, k == n ? breaks[i + 1] : breaks[i] + (breaks[i + 1] - breaks[i]) * k / n));
            }
        }
    } else {
        for (int k = 0; k <= n; ++k) {
            const double f = static_cast<double>(k) / n;
            points.push_back(e.type == CurveType::Line
                                 ? lerp(body.vertices[static_cast<std::size_t>(e.start)],
                                        body.vertices[static_cast<std::size_t>(e.end)], f)
                                 : circlePoint(e, e.t0 + (e.t1 - e.t0) * f));
        }
    }
    if (!oe.forward) std::reverse(points.begin(), points.end());
    return points;
}

SurfacePoint splineEvaluate(const Surface& s, double u, double v) {
    const nurbs::SurfacePoint q = surfaceOf(s).evaluate(u, v);
    return {q.p, q.du, q.dv};
}

double splineDistance(const Surface& s, const Vec3& p) {
    const nurbs::Surface& surface = surfaceOf(s);
    const std::pair<double, double> uv = surface.closestParameters(p);
    return (surface.at(uv.first, uv.second) - p).length();
}

double splineSignedDistance(const Surface& s, const Vec3& p, Vec3* normal) {
    const nurbs::Surface& surface = surfaceOf(s);
    const std::pair<double, double> uv = surface.closestParameters(p);
    const Vec3 n = surface.normal(uv.first, uv.second);
    if (normal) *normal = n;
    return dot(p - surface.at(uv.first, uv.second), n);
}

void splineDomain(const Surface& s, double& u0, double& u1, double& v0, double& v1) {
    const nurbs::Surface& surface = surfaceOf(s);
    u0 = surface.firstU();
    u1 = surface.lastU();
    v0 = surface.firstV();
    v1 = surface.lastV();
}

std::vector<double> splineBreaks(const Surface& s, bool alongU) {
    return breaksOf(alongU ? surfaceOf(s).knotsU : surfaceOf(s).knotsV);
}

std::shared_ptr<const PatchSides> sidesOf(const Surface& s) {
    const nurbs::Surface& surface = surfaceOf(s);
    auto sides = std::make_shared<PatchSides>();
    sides->curve[0] = surface.isoV(surface.firstV());
    sides->curve[1] = surface.isoU(surface.lastU());
    sides->curve[2] = surface.isoV(surface.lastV());
    sides->curve[3] = surface.isoU(surface.firstU());
    AABB box;
    for (const Vec3& p : surface.points) box.expand(p);
    sides->scale = std::max(1e-12, box.size().length());
    for (int k = 0; k < 4; ++k) {
        const nurbs::Curve& c = sides->curve[k];
        // A curve lies within the hull of its control points.
        double spread = 0.0;
        for (const Vec3& p : c.points) spread = std::max(spread, (p - c.points.front()).length());
        sides->collapsed[k] = spread < 1e-9 * sides->scale;
        sides->closed[k] = !sides->collapsed[k] &&
                           (c.at(c.first()) - c.at(c.last())).length() < 1e-9 * sides->scale;
    }
    return sides;
}

bool sideCollapsed(const PatchSides& sides, int side) { return sides.collapsed[side]; }

double patchScale(const PatchSides& sides) { return sides.scale; }

Placement placeOnPatch(const PatchSides& sides, const std::vector<Vec3>& along, bool sameSense,
                       double tolerance) {
    Placement fallback;
    for (int k = 0; k < 4; ++k) {
        if (sides.collapsed[k]) continue;
        const nurbs::Curve& c = sides.curve[k];
        bool on = true;
        std::vector<double> at;
        for (const Vec3& p : along) {
            at.push_back(c.closestParameter(p));
            if ((c.at(at.back()) - p).length() > tolerance) {
                on = false;
                break;
            }
        }
        if (!on) continue;
        // Inside points tell the direction: the ends of a closed side are
        // at both ends of its range at once.
        const bool rising = at[at.size() - 2] > at[1];
        // Counter-clockwise about the surface normal the boundary runs up
        // sides 0 and 1 and back down 2 and 3; a face seen from the other
        // side goes round the other way. Two sides that coincide (a seam)
        // are told apart by this.
        const bool expected = (k < 2) == sameSense;
        if (rising == expected) return {k, rising};
        if (fallback.side < 0) fallback = {k, rising};
    }
    return fallback;
}

std::vector<double> sideParameters(const PatchSides& sides, const Placement& where,
                                   const std::vector<Vec3>& points, double tolerance) {
    const nurbs::Curve& c = sides.curve[where.side];
    std::vector<double> at;
    for (const Vec3& p : points) at.push_back(c.closestParameter(p));
    if (sides.closed[where.side] && !points.empty()) {
        const Vec3 joint = c.at(c.first());
        if ((points.front() - joint).length() < tolerance) {
            at.front() = where.rising ? c.first() : c.last();
        }
        if (points.size() > 1 && (points.back() - joint).length() < tolerance) {
            at.back() = where.rising ? c.last() : c.first();
        }
    }
    return at;
}

}  // namespace detail

using namespace detail;

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

Vec3 anyPerpendicular(const Vec3& z) {
    const Vec3 seed = std::abs(z.x) < 0.9 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
    return (seed - z * dot(seed, z)).normalized();
}

// A face seen from its other side.
void turnOver(Face& face) {
    for (Loop& loop : face.loops) {
        std::reverse(loop.edges.begin(), loop.edges.end());
        for (OrientedEdge& oe : loop.edges) oe.forward = !oe.forward;
    }
    if (face.surface.type == SurfaceType::Plane) {
        face.surface.frame.z = -face.surface.frame.z;
    } else {
        face.sameSense = !face.sameSense;
    }
}

}  // namespace

bool hasSplines(const Body& body) {
    for (const Edge& e : body.edges) {
        if (e.type == CurveType::Spline) return true;
    }
    for (const Face& f : body.faces) {
        if (f.surface.type == SurfaceType::Spline) return true;
    }
    return false;
}

Body sew(const std::vector<nurbs::Surface>& patches, bool cap) {
    const std::string who = "brep::sew: ";
    require(!patches.empty(), who + "there are no patches");
    AABB box;
    for (const nurbs::Surface& patch : patches) {
        patch.validate();
        for (const Vec3& p : patch.points) box.expand(p);
    }
    const double tol = 1e-7 * std::max(1.0, box.size().length());

    Body body;
    body.name = "sewn";
    const auto vertexAt = [&](const Vec3& p) {
        for (std::size_t i = 0; i < body.vertices.size(); ++i) {
            if ((body.vertices[i] - p).length() < tol) return static_cast<int>(i);
        }
        body.vertices.push_back(p);
        return static_cast<int>(body.vertices.size()) - 1;
    };

    // The edge a side lies on, made if no earlier side lies there, and
    // whether the side runs the way the edge does.
    const auto edgeFor = [&](const nurbs::Curve& side) {
        const int a = vertexAt(side.at(side.first()));
        const int b = vertexAt(side.at(side.last()));
        const double span = side.last() - side.first();
        const Vec3 probes[3] = {side.at(side.first() + 0.25 * span),
                                side.at(side.first() + 0.5 * span),
                                side.at(side.first() + 0.75 * span)};
        for (std::size_t i = 0; i < body.edges.size(); ++i) {
            const Edge& e = body.edges[i];
            if (!((e.start == a && e.end == b) || (e.start == b && e.end == a))) continue;
            double at[3];
            bool same = true;
            for (int k = 0; k < 3 && same; ++k) {
                at[k] = e.spline->closestParameter(probes[k]);
                same = (e.spline->at(at[k]) - probes[k]).length() < tol;
            }
            if (!same) continue;
            return std::make_pair(static_cast<int>(i), at[2] > at[0]);
        }
        Edge e;
        e.start = a;
        e.end = b;
        e.type = CurveType::Spline;
        e.spline = std::make_shared<nurbs::Curve>(side);
        e.t0 = side.first();
        e.t1 = side.last();
        body.edges.push_back(std::move(e));
        return std::make_pair(static_cast<int>(body.edges.size()) - 1, true);
    };

    for (std::size_t i = 0; i < patches.size(); ++i) {
        Face face;
        face.name = "patch" + std::to_string(i);
        face.surface.type = SurfaceType::Spline;
        face.surface.spline = std::make_shared<nurbs::Surface>(patches[i]);
        const std::shared_ptr<const PatchSides> sides = sidesOf(face.surface);
        Loop loop;
        for (int k = 0; k < 4; ++k) {
            if (sides->collapsed[k]) continue;
            const std::pair<int, bool> found = edgeFor(sides->curve[k]);
            // Round the patch: along sides 0 and 1, back along 2 and 3.
            loop.edges.push_back({found.first, found.second == (k < 2)});
        }
        require(!loop.edges.empty(), who + "patch " + std::to_string(i) + " has no extent");
        face.loops.push_back(std::move(loop));
        body.faces.push_back(std::move(face));
    }

    struct Use {
        int face;
        bool forward;
    };
    const auto usesOf = [&] {
        std::vector<std::vector<Use>> uses(body.edges.size());
        for (std::size_t f = 0; f < body.faces.size(); ++f) {
            for (const Loop& loop : body.faces[f].loops) {
                for (const OrientedEdge& oe : loop.edges) {
                    uses[static_cast<std::size_t>(oe.edge)].push_back(
                        {static_cast<int>(f), oe.forward});
                }
            }
        }
        return uses;
    };

    // Openings: chains of edges that only one side lies on.
    std::vector<std::vector<Use>> uses = usesOf();
    std::vector<bool> open(body.edges.size(), false);
    bool anyOpen = false;
    for (std::size_t e = 0; e < uses.size(); ++e) {
        open[e] = uses[e].size() == 1;
        anyOpen = anyOpen || open[e];
    }
    require(cap || !anyOpen,
            who + "the patches do not close up: a side meets no other (capping is off)");
    for (std::size_t first = 0; first < open.size(); ++first) {
        if (!open[first]) continue;
        // Walk the ring of open edges; which way round is settled below,
        // when all the faces are turned to agree.
        const auto startOf = [&](const OrientedEdge& oe) {
            const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
            return oe.forward ? e.start : e.end;
        };
        const auto endOf = [&](const OrientedEdge& oe) {
            const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
            return oe.forward ? e.end : e.start;
        };
        Loop loop;
        loop.edges.push_back({static_cast<int>(first), true});
        open[first] = false;
        while (endOf(loop.edges.back()) != startOf(loop.edges.front())) {
            bool found = false;
            for (std::size_t e = 0; e < open.size() && !found; ++e) {
                if (!open[e]) continue;
                const int at = endOf(loop.edges.back());
                if (body.edges[e].start != at && body.edges[e].end != at) continue;
                loop.edges.push_back({static_cast<int>(e), body.edges[e].start == at});
                open[e] = false;
                found = true;
            }
            require(found, who + "the patches do not close up: an opening is not a closed ring");
        }
        std::vector<Vec3> ring;
        for (const OrientedEdge& oe : loop.edges) {
            std::vector<Vec3> points = edgePoints(body, oe, 8);
            points.pop_back();
            ring.insert(ring.end(), points.begin(), points.end());
        }
        Vec3 centre;
        Vec3 normal;
        for (std::size_t i = 0; i < ring.size(); ++i) {
            centre = centre + ring[i] / static_cast<double>(ring.size());
            normal = normal + cross(ring[i], ring[(i + 1) % ring.size()]);
        }
        require(normal.length() > tol * tol,
                who + "an opening encloses no area, so it cannot be capped");
        normal = normal.normalized();
        for (const Vec3& p : ring) {
            require(std::abs(dot(p - centre, normal)) < 100.0 * tol,
                    who + "the patches leave an opening that is not flat, so it cannot be capped");
        }
        Face face;
        face.name = "cap";
        face.surface.type = SurfaceType::Plane;
        face.surface.frame.origin = centre;
        face.surface.frame.z = normal;
        face.surface.frame.x = anyPerpendicular(normal);
        face.loops.push_back(std::move(loop));
        body.faces.push_back(std::move(face));
    }

    // Turn the faces so that each edge is taken once each way, shell by
    // shell, then turn whole shells that came out inside out.
    uses = usesOf();
    for (std::size_t e = 0; e < uses.size(); ++e) {
        require(uses[e].size() == 2,
                who + "edge " + std::to_string(e) + " is shared by " +
                    std::to_string(uses[e].size()) + " sides; a solid needs exactly two");
        require(uses[e][0].face != uses[e][1].face || uses[e][0].forward != uses[e][1].forward,
                who + "a patch meets itself the wrong way round");
    }
    std::vector<int> shellOf(body.faces.size(), -1);
    std::vector<bool> turned(body.faces.size(), false);
    int shells = 0;
    for (std::size_t seed = 0; seed < body.faces.size(); ++seed) {
        if (shellOf[seed] >= 0) continue;
        std::vector<std::size_t> queue{seed};
        shellOf[seed] = shells;
        while (!queue.empty()) {
            const std::size_t f = queue.back();
            queue.pop_back();
            for (const OrientedEdge& oe : body.faces[f].loops[0].edges) {
                const std::vector<Use>& pair = uses[static_cast<std::size_t>(oe.edge)];
                if (pair[0].face == pair[1].face) continue;
                const Use& mine = pair[0].face == static_cast<int>(f) ? pair[0] : pair[1];
                const Use& other = pair[0].face == static_cast<int>(f) ? pair[1] : pair[0];
                const auto g = static_cast<std::size_t>(other.face);
                const bool turn = turned[f] != (mine.forward == other.forward);
                if (shellOf[g] < 0) {
                    shellOf[g] = shells;
                    turned[g] = turn;
                    queue.push_back(g);
                } else {
                    require(turned[g] == turn,
                            who + "the patches form a one-sided surface, which bounds no solid");
                }
            }
        }
        ++shells;
    }
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        if (turned[f]) turnOver(body.faces[f]);
    }
    body.deriveDomains();
    for (int shell = 0; shell < shells; ++shell) {
        Body part;
        part.vertices = body.vertices;
        part.edges = body.edges;
        for (std::size_t f = 0; f < body.faces.size(); ++f) {
            if (shellOf[f] == shell) part.faces.push_back(body.faces[f]);
        }
        if (part.massProperties().volume >= 0.0) continue;
        for (std::size_t f = 0; f < body.faces.size(); ++f) {
            if (shellOf[f] == shell) turnOver(body.faces[f]);
        }
    }
    return body;
}

Body extrude(const nurbs::Curve& profile, const Vec3& along) {
    profile.validate();
    require(profile.closed(), "brep::extrude: the curve must be closed");
    require(along.length() > 0.0, "brep::extrude: the vector has no length");
    Body body = sew({nurbs::extrude(profile, along)}, true);
    body.name = "extrusion";
    const Vec3 middle = profile.at(profile.first()) + along / 2.0;
    for (Face& face : body.faces) {
        if (face.surface.type == SurfaceType::Plane) {
            face.name = dot(face.surface.frame.origin - middle, along) < 0.0 ? "bottom" : "top";
        } else {
            face.name = "side";
        }
    }
    return body;
}

Body revolve(const nurbs::Curve& profile, const Vec3& axisPoint, const Vec3& axisDirection) {
    profile.validate();
    require(axisDirection.length() > 0.0, "brep::revolve: the axis has no direction");
    Body body = sew({nurbs::revolve(profile, axisPoint, axisDirection)}, true);
    body.name = "revolution";
    for (Face& face : body.faces) {
        if (face.surface.type == SurfaceType::Spline) face.name = "side";
    }
    return body;
}

Body skin(const std::vector<nurbs::Curve>& sections, int degree) {
    require(sections.size() >= 2, "brep::skin: need at least two curves");
    for (const nurbs::Curve& c : sections) {
        c.validate();
        require(c.closed(), "brep::skin: every curve must be closed");
    }
    Body body = sew({nurbs::loft(sections, degree)}, true);
    body.name = "skin";
    const Vec3 first = sections.front().at(sections.front().first());
    const Vec3 last = sections.back().at(sections.back().first());
    for (Face& face : body.faces) {
        if (face.surface.type == SurfaceType::Plane) {
            const Vec3& o = face.surface.frame.origin;
            face.name = (o - first).length() < (o - last).length() ? "start" : "end";
        } else {
            face.name = "side";
        }
    }
    return body;
}

Body toSplines(const Body& body) {
    Body out = body;
    for (std::size_t f = 0; f < out.faces.size(); ++f) {
        Face& face = out.faces[f];
        if (face.surface.type == SurfaceType::Plane || face.surface.type == SurfaceType::Spline) {
            continue;
        }
        const double u = (face.u0 + face.u1) / 2.0;
        const double v = (face.v0 + face.v1) / 2.0;
        const SurfacePoint analytic = evaluate(face.surface, u, v);
        auto spline =
            std::make_shared<nurbs::Surface>(nurbs::fromFace(body, static_cast<int>(f)));
        const std::pair<double, double> uv = spline->closestParameters(analytic.p);
        // The outward side stays where it was, whichever way the patch runs.
        if (dot(spline->normal(uv.first, uv.second), cross(analytic.du, analytic.dv)) < 0.0) {
            face.sameSense = !face.sameSense;
        }
        face.surface = Surface{};
        face.surface.type = SurfaceType::Spline;
        face.surface.spline = std::move(spline);
    }
    out.deriveDomains();
    return out;
}

}  // namespace cad::brep

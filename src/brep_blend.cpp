// Chamfers and fillets on B-Rep bodies.
//
// Both are done with the exact booleans. Along each chosen edge a small
// solid is built from the geometry of the two faces that meet there: for a
// chamfer the triangle between the edge and the two setback lines, for a
// fillet the region between the edge and the rolling circle. On a convex
// edge that solid is cut away; in a concave one it is added. A straight edge
// gives a prism (less a cylinder for a fillet), a circular edge a solid of
// revolution (less a torus). Where three fillets meet at a square corner, a
// cube less a sphere rounds the corner off.

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "brep_geom.hpp"
#include "cad/brep.hpp"

namespace cad::brep {

using namespace detail;

namespace {

constexpr double kTwoPi = 6.283185307179586476925287;

// One of the two places an edge is used.
struct Use {
    int face = -1;
    bool forward = true;
};

std::vector<std::vector<Use>> usesOf(const Body& body) {
    std::vector<std::vector<Use>> uses(body.edges.size());
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        for (const Loop& loop : body.faces[f].loops) {
            for (const OrientedEdge& oe : loop.edges) {
                if (oe.edge < 0 || static_cast<std::size_t>(oe.edge) >= uses.size()) continue;
                uses[static_cast<std::size_t>(oe.edge)].push_back({static_cast<int>(f), oe.forward});
            }
        }
    }
    return uses;
}

Vec3 outwardNormalAt(const Face& face, const Vec3& p) {
    const Surface& s = face.surface;
    Vec3 n = s.frame.z;
    if (s.type == SurfaceType::Spline) {
        splineSignedDistance(s, p, &n);
    } else if (s.type != SurfaceType::Plane) {
        const SurfacePoint sp = evaluate(s, toLocal(s.frame, p).angle, vParameter(s, p));
        n = cross(sp.du, sp.dv).normalized();
    }
    return face.sameSense ? n : -n;
}

// The corner an edge makes, seen at its middle.
struct Corner {
    bool sharp = false;   // has two different faces that meet at an angle
    bool convex = false;  // material fills less than half the space around
    Vec3 middle;
    Vec3 along;       // direction of the edge
    Vec3 into[2];     // from the edge into each face, square to the edge
    int face[2] = {-1, -1};
};

Corner cornerOf(const Body& body, int index, const std::vector<Use>& uses) {
    Corner c;
    const Edge& e = body.edges[static_cast<std::size_t>(index)];
    const Vec3& start = body.vertices[static_cast<std::size_t>(e.start)];
    const Vec3& end = body.vertices[static_cast<std::size_t>(e.end)];
    if (e.type == CurveType::Line) {
        c.middle = (start + end) / 2.0;
        c.along = (end - start).normalized();
    } else if (e.type == CurveType::Spline) {
        const double t = (e.t0 + e.t1) / 2.0;
        c.middle = splinePoint(e, t);
        c.along = splineTangent(e, t).normalized();
    } else {
        const double t = (e.t0 + e.t1) / 2.0;
        c.middle = circlePoint(e, t);
        c.along = circleTangent(e, t).normalized();
    }
    if (uses.size() != 2 || uses[0].face == uses[1].face) return c;
    Vec3 normal[2];
    for (int k = 0; k < 2; ++k) {
        c.face[k] = uses[static_cast<std::size_t>(k)].face;
        normal[k] = outwardNormalAt(body.faces[static_cast<std::size_t>(c.face[k])], c.middle);
        // A loop runs with the face on its left, seen from outside.
        c.into[k] = cross(normal[k], uses[static_cast<std::size_t>(k)].forward ? c.along : -c.along)
                        .normalized();
    }
    c.sharp = std::abs(dot(normal[0], normal[1])) < 1.0 - 1e-9;
    c.convex = dot(c.into[0], normal[1]) < 0.0;
    return c;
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

// A solid to cut away or to add.
struct Piece {
    Body solid;
    bool remove = true;
    int edge = -1;  // the edge it belongs to, for messages
};

struct Blend {
    bool fillet = false;
    double size = 0.0;  // setback of a chamfer, radius of a fillet
    const char* name = "";

    [[noreturn]] void bad(const std::string& message) const {
        throw std::invalid_argument(std::string("brep::") + name + ": " + message);
    }
    [[noreturn]] void cannot(const std::string& message) const {
        throw std::runtime_error(std::string("brep::") + name + ": " + message);
    }
};

// The section of the blend solid in the plane square to the edge, with the
// edge at the origin: the triangle of a chamfer, or the kite between the
// edge, the two tangent points and the centre of the rolling circle.
struct Section {
    std::vector<Vec2> outline;
    Vec2 centre;  // of the rolling circle; fillets only
};

Section sectionOf(const Blend& blend, const Vec2& b1, const Vec2& b2) {
    Section s;
    if (!blend.fillet) {
        s.outline = {{0.0, 0.0}, {blend.size * b1.x, blend.size * b1.y},
                     {blend.size * b2.x, blend.size * b2.y}};
        return s;
    }
    const double cosine = std::clamp(b1.x * b2.x + b1.y * b2.y, -1.0, 1.0);
    const double half = std::acos(cosine) / 2.0;
    const double setback = blend.size / std::tan(half);
    const double reach = blend.size / std::sin(half);
    const double bx = b1.x + b2.x;
    const double by = b1.y + b2.y;
    const double length = std::hypot(bx, by);
    s.centre = {reach * bx / length, reach * by / length};
    s.outline = {{0.0, 0.0}, {setback * b1.x, setback * b1.y}, s.centre,
                 {setback * b2.x, setback * b2.y}};
    return s;
}

// Names the faces of a blend solid: the one face that replaces the edge
// after the blend itself, the others (which only show where the solid ends
// against open space) with " end" added. `edgePoint` is a point of the edge
// and `along` its direction there, as the solid stands.
void nameFaces(Body& solid, const Blend& blend, const Vec3& edgePoint, const Vec3& along) {
    const double tol = 1e-9 * std::max(1.0, blend.size);
    for (Face& face : solid.faces) {
        const Surface& s = face.surface;
        bool replaces = false;
        if (blend.fillet) {
            replaces = s.type != SurfaceType::Plane && s.type != SurfaceType::Cone;
        } else {
            const bool cap = s.type == SurfaceType::Plane && std::abs(dot(s.frame.z, along)) > 0.5;
            replaces = !cap && distanceToSurface(s, edgePoint) > tol;
        }
        face.name = replaces ? blend.name : std::string(blend.name) + " end";
    }
}

// The blend solid of a straight edge between two flat faces, from `from` to
// `to` along the edge, measured from its start.
Body straightPiece(const Blend& blend, const Corner& c, const Vec3& start, double from, double to) {
    const Vec3 e1 = c.into[0];
    const Vec3 e2 = cross(c.along, e1);
    const Section s = sectionOf(blend, {1.0, 0.0}, {dot(c.into[1], e1), dot(c.into[1], e2)});
    Body solid = extrude(s.outline, to - from);
    if (blend.fillet) {
        const double spare = blend.size;
        solid = subtract(solid, makeCylinder(blend.size, to - from + 2.0 * spare)
                                    .translated({s.centre.x, s.centre.y, -spare}));
    }
    nameFaces(solid, blend, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
    return solid.transformed(placement(e1, e2, c.along, start + c.along * from));
}

// The blend solid of a full circle between faces of revolution about the
// circle's own axis.
Body roundPiece(const Blend& blend, const Body& body, int index, const Corner& c) {
    const Edge& e = body.edges[static_cast<std::size_t>(index)];
    const std::string which = "edge " + std::to_string(index);
    if (e.t1 - e.t0 < kTwoPi - 1e-9) {
        blend.cannot(which + " is an arc; of the round edges only full circles can be blended");
    }
    const double tol = 1e-9 * std::max(1.0, e.radius);
    for (const int f : c.face) {
        const Surface& s = body.faces[static_cast<std::size_t>(f)].surface;
        const bool flat = s.type == SurfaceType::Plane;
        const bool ruled = s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone;
        const bool sameAxis = std::abs(dot(s.frame.z, e.frame.z)) > 1.0 - 1e-12 &&
                              (flat || toLocal(e.frame, s.frame.origin).rr <= tol);
        if (!(flat || ruled) || !sameAxis) {
            blend.cannot(which + " lies on a sphere, a torus or a face about another axis; a "
                                 "round edge must join planes, cylinders and cones on its own axis");
        }
    }
    const Vec3 outward = (c.middle - e.frame.origin).normalized();
    const Vec2 b1{dot(c.into[0], outward), dot(c.into[0], e.frame.z)};
    const Vec2 b2{dot(c.into[1], outward), dot(c.into[1], e.frame.z)};
    Section s = sectionOf(blend, b1, b2);
    // Horizontal and vertical sides must be exactly so, or the plane or
    // cylinder they sweep out turns into a cone of no slope.
    const double snap = 1e-12 * std::max({1.0, e.radius, blend.size});
    for (std::size_t i = 0; i < s.outline.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(s.outline[i].x - s.outline[j].x) <= snap) s.outline[i].x = s.outline[j].x;
            if (std::abs(s.outline[i].y - s.outline[j].y) <= snap) s.outline[i].y = s.outline[j].y;
        }
    }
    if (blend.fillet) s.centre = s.outline[2];
    for (Vec2& p : s.outline) {
        p.x += e.radius;
        if (p.x < -tol) blend.bad(which + ": the size is too large for a circle of this radius");
        p.x = std::max(p.x, 0.0);
    }
    Body solid = brep::revolve(s.outline);
    if (blend.fillet) {
        const double major = s.centre.x + e.radius;
        if (major <= blend.size + tol) {
            blend.bad(which + ": the radius is too large for a circle of this radius");
        }
        solid = subtract(solid, makeTorus(major, blend.size).translated({0.0, 0.0, s.centre.y}));
    }
    nameFaces(solid, blend, {e.radius, 0.0, 0.0}, {0.0, 1.0, 0.0});
    return solid.transformed(placement(e.frame.x, e.frame.y(), e.frame.z, e.frame.origin));
}

// The box round a body, its circles included, widened by `margin`.
AABB boxOfBody(const Body& b, double margin) {
    AABB box;
    for (const Vec3& v : b.vertices) box.expand(v);
    for (const Edge& e : b.edges) {
        if (e.type != CurveType::Circle) continue;
        box.expand(e.frame.origin - Vec3{e.radius, e.radius, e.radius});
        box.expand(e.frame.origin + Vec3{e.radius, e.radius, e.radius});
    }
    for (const Face& f : b.faces) {
        if (f.surface.type == SurfaceType::Sphere || f.surface.type == SurfaceType::Torus) {
            const double r = f.surface.radius + f.surface.minorRadius;
            box.expand(f.surface.frame.origin - Vec3{r, r, r});
            box.expand(f.surface.frame.origin + Vec3{r, r, r});
        }
    }
    box.expand(box.min - Vec3{margin, margin, margin});
    box.expand(box.max + Vec3{margin, margin, margin});
    return box;
}

// Another body's shells added to a body (they must not touch).
void appendBody(Body& into, const Body& b) {
    const int vertexBase = static_cast<int>(into.vertices.size());
    const int edgeBase = static_cast<int>(into.edges.size());
    into.vertices.insert(into.vertices.end(), b.vertices.begin(), b.vertices.end());
    for (Edge e : b.edges) {
        e.start += vertexBase;
        e.end += vertexBase;
        into.edges.push_back(e);
    }
    for (Face f : b.faces) {
        for (Loop& loop : f.loops) {
            for (OrientedEdge& oe : loop.edges) oe.edge += edgeBase;
            if (loop.vertex >= 0) loop.vertex += vertexBase;
        }
        into.faces.push_back(std::move(f));
    }
}

Body apply(const Body& body, const std::vector<int>& chosen, const Blend& blend) {
    if (!(blend.size > 0.0) || !std::isfinite(blend.size)) blend.bad("the size must be positive");
    if (hasSplines(body)) {
        blend.bad("the body has spline faces or edges, and this operation works on planes, "
                  "cylinders, cones, spheres and tori only");
    }
    std::vector<int> edges;
    for (const int e : chosen) {
        if (e < 0 || static_cast<std::size_t>(e) >= body.edges.size()) {
            blend.bad("there is no edge " + std::to_string(e));
        }
        if (std::find(edges.begin(), edges.end(), e) == edges.end()) edges.push_back(e);
    }
    if (edges.empty()) return body;
    {
        const Report report = body.validate();
        if (!report.ok()) blend.bad("the body is not a valid solid: " + report.problems.front());
    }

    const std::vector<std::vector<Use>> uses = usesOf(body);
    std::map<int, Corner> corners;
    std::map<int, std::vector<int>> straightAt;  // vertex -> chosen straight edges
    for (const int index : edges) {
        const Corner c = cornerOf(body, index, uses[static_cast<std::size_t>(index)]);
        const std::string which = "edge " + std::to_string(index);
        if (c.face[0] < 0 || c.face[1] < 0) {
            blend.bad(which + " is a seam inside one face, not a corner between two");
        }
        if (!c.sharp) blend.bad(which + " is smooth: its faces meet without a corner");
        const Edge& e = body.edges[static_cast<std::size_t>(index)];
        if (e.type == CurveType::Line) {
            for (const int f : c.face) {
                if (body.faces[static_cast<std::size_t>(f)].surface.type != SurfaceType::Plane) {
                    blend.cannot(which + " runs along a curved face; a straight edge must join "
                                         "two flat faces");
                }
            }
            straightAt[e.start].push_back(index);
            straightAt[e.end].push_back(index);
        }
        corners[index] = c;
    }

    // Where fillets meet. Three at a square corner get a piece of a sphere;
    // other meetings would need surfaces this kernel does not have.
    std::vector<Piece> pieces;
    std::vector<Piece> balls;
    std::map<int, bool> rounded;  // vertex -> has a ball
    if (blend.fillet) {
        for (const auto& [vertex, meeting] : straightAt) {
            if (meeting.size() < 2) continue;
            const Vec3& at = body.vertices[static_cast<std::size_t>(vertex)];
            std::vector<Vec3> away;
            bool square = meeting.size() == 3;
            for (const int index : meeting) {
                const Edge& e = body.edges[static_cast<std::size_t>(index)];
                const Corner& c = corners[index];
                away.push_back(e.start == vertex ? c.along : -c.along);
                square = square && c.convex && std::abs(dot(c.into[0], c.into[1])) < 1e-9;
            }
            for (std::size_t i = 0; square && i < 3; ++i) {
                square = std::abs(dot(away[i], away[(i + 1) % 3])) < 1e-9;
            }
            if (!square) {
                blend.cannot("edges " + std::to_string(meeting[0]) + " and " +
                             std::to_string(meeting[1]) + " meet at a vertex; fillets can only " +
                             "meet three at a time, at a convex corner where all is square");
            }
            if (dot(cross(away[0], away[1]), away[2]) < 0.0) std::swap(away[0], away[1]);
            const double r = blend.size;
            Body ball = subtract(makeBox({r, r, r}, {r / 2.0, r / 2.0, r / 2.0}),
                                 makeSphere(r).translated({r, r, r}));
            nameFaces(ball, blend, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
            balls.push_back({ball.transformed(placement(away[0], away[1], away[2], at)), true,
                             meeting[0]});
            rounded[vertex] = true;
        }
    }

    for (const int index : edges) {
        const Corner& c = corners[index];
        const Edge& e = body.edges[static_cast<std::size_t>(index)];
        Piece piece;
        piece.remove = c.convex;
        piece.edge = index;
        if (e.type == CurveType::Circle) {
            piece.solid = roundPiece(blend, body, index, c);
            pieces.push_back(piece);
            continue;
        }
        const Vec3& start = body.vertices[static_cast<std::size_t>(e.start)];
        const double length = (body.vertices[static_cast<std::size_t>(e.end)] - start).length();
        // Each end stops square at the vertex, runs on past it where there
        // is nothing beyond to damage, or stops short to leave room for the
        // ball of a rounded corner.
        double from = 0.0;
        double to = length;
        const auto settle = [&](int vertex, double& station, double outward) {
            if (rounded.count(vertex)) {
                station -= outward * blend.size;
                return;
            }
            if (!c.convex) return;
            const Vec3 beyond = start + c.along * (station + outward * 0.01 * blend.size);
            if (locate(body, beyond) < 0) station += outward * 4.0 * blend.size;
        };
        settle(e.start, from, -1.0);
        settle(e.end, to, 1.0);
        const double slack = 1e-9 * std::max(1.0, length);
        if (to - from < -slack) {
            blend.bad("edge " + std::to_string(index) + " is too short for fillets of this " +
                      "radius at both of its ends");
        }
        if (to - from <= slack) continue;  // the two balls meet: nothing in between
        piece.solid = straightPiece(blend, c, start, from, to);
        pieces.push_back(piece);
    }
    pieces.insert(pieces.end(), balls.begin(), balls.end());

    // One boolean per piece costs as many passes over the whole body as
    // there are edges: thousands on a gear. Pieces that do not touch are
    // taken off (or put on) together, as one body of several shells. A
    // piece joins an earlier batch of its own kind when it misses every
    // piece of that batch and every piece of the other kind that comes
    // after it, so the result is as if they were done one by one.
    struct Batch {
        bool remove = true;
        std::vector<std::size_t> members;
    };
    std::vector<AABB> boxes;
    for (const Piece& piece : pieces) boxes.push_back(boxOfBody(piece.solid, 1e-6 * std::max(1.0, blend.size)));
    std::vector<Batch> batches;
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        std::size_t chosen = batches.size();
        for (std::size_t b = batches.size(); b-- > 0;) {
            bool touches = false;
            for (const std::size_t j : batches[b].members) touches = touches || boxes[i].overlaps(boxes[j]);
            if (batches[b].remove == pieces[i].remove) {
                if (!touches) chosen = b;
            } else if (touches) {
                break;  // cannot be done before this one
            }
        }
        if (chosen == batches.size()) batches.push_back({pieces[i].remove, {}});
        batches[chosen].members.push_back(i);
    }

    Body result = body;
    const auto one = [&](const Piece& piece) {
        try {
            result = piece.remove ? subtract(result, piece.solid) : unite(result, piece.solid);
        } catch (const std::runtime_error& error) {
            blend.cannot("edge " + std::to_string(piece.edge) + " cannot be blended here (" +
                         error.what() + ")");
        }
        if (result.faces.empty()) blend.bad("the size is so large that nothing is left");
    };
    for (const Batch& batch : batches) {
        if (batch.members.size() == 1) {
            one(pieces[batch.members.front()]);
            continue;
        }
        Body together;
        for (const std::size_t i : batch.members) appendBody(together, pieces[i].solid);
        try {
            Body next = batch.remove ? subtract(result, together) : unite(result, together);
            if (next.faces.empty()) blend.bad("the size is so large that nothing is left");
            result = std::move(next);
        } catch (const std::runtime_error&) {
            // Done one by one, to say which edge cannot be blended.
            for (const std::size_t i : batch.members) one(pieces[i]);
        }
    }
    result.name = body.name;
    return result;
}

}  // namespace

Body chamfer(const Body& body, const std::vector<int>& edges, double distance) {
    return apply(body, edges, Blend{false, distance, "chamfer"});
}

Body fillet(const Body& body, const std::vector<int>& edges, double radius) {
    return apply(body, edges, Blend{true, radius, "fillet"});
}

std::vector<int> sharpEdges(const Body& body) {
    const std::vector<std::vector<Use>> uses = usesOf(body);
    std::vector<int> sharp;
    for (std::size_t e = 0; e < body.edges.size(); ++e) {
        if (cornerOf(body, static_cast<int>(e), uses[e]).sharp) sharp.push_back(static_cast<int>(e));
    }
    return sharp;
}

std::vector<int> edgesOfFace(const Body& body, const std::string& faceName) {
    const std::vector<std::vector<Use>> uses = usesOf(body);
    std::vector<int> found;
    for (std::size_t e = 0; e < body.edges.size(); ++e) {
        bool onFace = false;
        for (const Use& use : uses[e]) {
            onFace = onFace || body.faces[static_cast<std::size_t>(use.face)].name == faceName;
        }
        if (onFace && cornerOf(body, static_cast<int>(e), uses[e]).sharp) {
            found.push_back(static_cast<int>(e));
        }
    }
    return found;
}

}  // namespace cad::brep

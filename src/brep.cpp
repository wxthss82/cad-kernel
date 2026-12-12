#include "cad/brep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

#include "brep_geom.hpp"
#include "cad/nurbs.hpp"
#include "cad/sweep.hpp"

namespace cad::brep {
namespace {

constexpr double kTwoPi = 2.0 * kPi;

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

}  // namespace

// ---------------------------------------------------------------- geometry

namespace detail {

Vec3 circlePoint(const Edge& e, double t) {
    return e.frame.origin + (e.frame.x * std::cos(t) + e.frame.y() * std::sin(t)) * e.radius;
}

Vec3 circleTangent(const Edge& e, double t) {
    return (e.frame.y() * std::cos(t) - e.frame.x * std::sin(t)) * e.radius;
}

SurfacePoint evaluate(const Surface& s, double u, double v) {
    const Vec3& o = s.frame.origin;
    const Vec3& x = s.frame.x;
    const Vec3 y = s.frame.y();
    const Vec3& z = s.frame.z;
    const Vec3 radial = x * std::cos(u) + y * std::sin(u);
    const Vec3 tangent = y * std::cos(u) - x * std::sin(u);
    switch (s.type) {
        case SurfaceType::Plane:
            return {o + x * u + y * v, x, y};
        case SurfaceType::Cylinder:
            return {o + radial * s.radius + z * v, tangent * s.radius, z};
        case SurfaceType::Cone: {
            const double slope = std::tan(s.semiAngle);
            const double rho = s.radius + v * slope;
            return {o + radial * rho + z * v, tangent * rho, radial * slope + z};
        }
        case SurfaceType::Sphere:
            return {o + (radial * std::cos(v) + z * std::sin(v)) * s.radius,
                    tangent * (s.radius * std::cos(v)),
                    (z * std::cos(v) - radial * std::sin(v)) * s.radius};
        case SurfaceType::Torus: {
            const double rho = s.radius + s.minorRadius * std::cos(v);
            return {o + radial * rho + z * (s.minorRadius * std::sin(v)), tangent * rho,
                    (z * std::cos(v) - radial * std::sin(v)) * s.minorRadius};
        }
        case SurfaceType::Spline:
            return splineEvaluate(s, u, v);
    }
    return {};
}

Local toLocal(const Frame& f, const Vec3& p) {
    const Vec3 q = p - f.origin;
    const double h = dot(q, f.z);
    const double a = dot(q, f.x);
    const double b = dot(q, f.y());
    return {std::hypot(a, b), h, std::atan2(b, a)};
}

double distanceToSurface(const Surface& s, const Vec3& p) {
    const Local q = toLocal(s.frame, p);
    switch (s.type) {
        case SurfaceType::Plane:
            return std::abs(q.h);
        case SurfaceType::Cylinder:
            return std::abs(q.rr - s.radius);
        case SurfaceType::Cone:
            return std::abs(q.rr - (s.radius + q.h * std::tan(s.semiAngle))) *
                   std::cos(s.semiAngle);
        case SurfaceType::Sphere:
            return std::abs(std::hypot(q.rr, q.h) - s.radius);
        case SurfaceType::Torus:
            return std::abs(std::hypot(q.rr - s.radius, q.h) - s.minorRadius);
        case SurfaceType::Spline:
            return splineDistance(s, p);
    }
    return 0.0;
}

// The v parameter of a point on a curved surface.
double vParameter(const Surface& s, const Vec3& p) {
    const Local q = toLocal(s.frame, p);
    switch (s.type) {
        case SurfaceType::Sphere:
            return std::asin(std::clamp(q.h / s.radius, -1.0, 1.0));
        case SurfaceType::Torus:
            return std::atan2(q.h, q.rr - s.radius);
        default:
            return q.h;
    }
}

}  // namespace detail

using namespace detail;

namespace {

double wrapAngle(double a) {
    a = std::fmod(a, kTwoPi);
    return a < 0.0 ? a + kTwoPi : a;
}

// A circle about the surface's axis: a line of constant v.
bool isParallel(const Surface& s, const Edge& e) {
    return e.type == CurveType::Circle && std::abs(dot(e.frame.z, s.frame.z)) > 1.0 - 1e-9 &&
           toLocal(s.frame, e.frame.origin).rr < 1e-6 * std::max(1.0, s.radius);
}

// Whether an edge that runs along a meridian of the surface (a line of
// constant u) climbs in v when followed from its start to its end.
bool meridianClimbs(const Body& body, const Surface& s, const Edge& e) {
    if (e.type == CurveType::Line) {
        return toLocal(s.frame, body.vertices[static_cast<std::size_t>(e.end)]).h >
               toLocal(s.frame, body.vertices[static_cast<std::size_t>(e.start)]).h;
    }
    // On spheres and tori v grows counter-clockwise about minus the
    // direction of increasing u.
    const double a = toLocal(s.frame, circlePoint(e, (e.t0 + e.t1) / 2.0)).angle;
    const Vec3 tangent = s.frame.y() * std::cos(a) - s.frame.x * std::sin(a);
    return dot(e.frame.z, tangent) < 0.0;
}

int segmentsFor(double angle, int perTurn) {
    return std::max(1, static_cast<int>(std::ceil(perTurn * angle / kTwoPi - 1e-9)));
}

// ---------------------------------------------------------------- quadrature

constexpr double kGaussX[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
                               -0.1834346424956498, 0.1834346424956498,  0.5255324099163290,
                               0.7966664774136267,  0.9602898564975363};
constexpr double kGaussW[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
                               0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
                               0.2223810344533745, 0.1012285362903763};

// Surface integrands whose integrals give, by the divergence theorem: area,
// volume, the three first moments and the six second moments of the solid.
using Moments = std::array<double, 11>;

Moments integrand(const Vec3& p, const Vec3& n) {
    return {1.0,
            dot(p, n) / 3.0,
            p.x * p.x * n.x / 2.0,
            p.y * p.y * n.y / 2.0,
            p.z * p.z * n.z / 2.0,
            p.x * p.x * p.x * n.x / 3.0,
            p.y * p.y * p.y * n.y / 3.0,
            p.z * p.z * p.z * n.z / 3.0,
            p.x * p.x * p.y * n.x / 2.0,
            p.x * p.x * p.z * n.x / 2.0,
            p.y * p.y * p.z * n.y / 2.0};
}

void accumulate(Moments& total, const Moments& value, double weight) {
    for (std::size_t i = 0; i < total.size(); ++i) total[i] += value[i] * weight;
}

// Number of pieces to split an angular range into so that 8-point Gauss
// quadrature of trigonometric integrands is exact to rounding.
int piecesFor(double range) {
    return std::max(1, static_cast<int>(std::ceil(std::abs(range) / (kPi / 4.0) - 1e-9)));
}

void integratePatch(const Face& face, Moments& total) {
    const Surface& s = face.surface;
    const bool ruled = s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone;
    const int nu = piecesFor(face.u1 - face.u0);
    const int nv = ruled ? 1 : piecesFor(face.v1 - face.v0);
    const double hu = (face.u1 - face.u0) / nu / 2.0;
    const double hv = (face.v1 - face.v0) / nv / 2.0;
    const double sense = face.sameSense ? 1.0 : -1.0;
    for (int iu = 0; iu < nu; ++iu) {
        for (int iv = 0; iv < nv; ++iv) {
            const double uMid = face.u0 + hu * (2 * iu + 1);
            const double vMid = face.v0 + hv * (2 * iv + 1);
            for (int a = 0; a < 8; ++a) {
                for (int b = 0; b < 8; ++b) {
                    const SurfacePoint sp =
                        evaluate(s, uMid + hu * kGaussX[a], vMid + hv * kGaussX[b]);
                    const Vec3 normal = cross(sp.du, sp.dv);
                    const double jacobian = normal.length();
                    if (!(jacobian > 0.0)) continue;
                    accumulate(total, integrand(sp.p, normal * (sense / jacobian)),
                               jacobian * hu * hv * kGaussW[a] * kGaussW[b]);
                }
            }
        }
    }
}

// A spline patch, piece by piece between its knots. The integrands are
// polynomials only when the surface is, so each piece is quartered until the
// quarters add up to the whole.
void integrateSpline(const Face& face, Moments& total) {
    const Surface& s = face.surface;
    const double sense = face.sameSense ? 1.0 : -1.0;
    double reach = 0.0;
    const auto rule = [&](double u0, double u1, double v0, double v1) {
        Moments m{};
        const double hu = (u1 - u0) / 2.0;
        const double hv = (v1 - v0) / 2.0;
        for (int a = 0; a < 8; ++a) {
            for (int b = 0; b < 8; ++b) {
                const SurfacePoint sp =
                    evaluate(s, u0 + hu * (1.0 + kGaussX[a]), v0 + hv * (1.0 + kGaussX[b]));
                const Vec3 normal = cross(sp.du, sp.dv);
                const double jacobian = normal.length();
                reach = std::max(reach, sp.p.length());
                if (!(jacobian > 0.0)) continue;
                accumulate(m, integrand(sp.p, normal * (sense / jacobian)),
                           jacobian * hu * hv * kGaussW[a] * kGaussW[b]);
            }
        }
        return m;
    };
    struct Cell {
        double u0, u1, v0, v1;
    };
    const auto refine = [&](const auto& self, const Cell& c, const Moments& whole,
                            int depth) -> void {
        const double um = (c.u0 + c.u1) / 2.0;
        const double vm = (c.v0 + c.v1) / 2.0;
        const Cell cells[4] = {{c.u0, um, c.v0, vm}, {um, c.u1, c.v0, vm},
                               {c.u0, um, vm, c.v1}, {um, c.u1, vm, c.v1}};
        Moments parts[4];
        Moments sum{};
        for (int k = 0; k < 4; ++k) {
            parts[k] = rule(cells[k].u0, cells[k].u1, cells[k].v0, cells[k].v1);
            accumulate(sum, parts[k], 1.0);
        }
        bool settled = true;
        for (std::size_t i = 0; i < sum.size(); ++i) {
            // Area, then area times length, length squared and length cubed.
            const int power = i == 0 ? 0 : i == 1 ? 1 : i < 5 ? 2 : 3;
            const double size = std::max(std::abs(sum[i]), sum[0] * std::pow(reach, power));
            settled = settled && std::abs(sum[i] - whole[i]) <= 1e-12 * size;
        }
        if (settled || depth >= 4) {
            accumulate(total, sum, 1.0);
            return;
        }
        for (int k = 0; k < 4; ++k) self(self, cells[k], parts[k], depth + 1);
    };
    const std::vector<double> us = splineBreaks(s, true);
    const std::vector<double> vs = splineBreaks(s, false);
    for (std::size_t i = 0; i + 1 < us.size(); ++i) {
        for (std::size_t j = 0; j + 1 < vs.size(); ++j) {
            const Cell cell{us[i], us[i + 1], vs[j], vs[j + 1]};
            refine(refine, cell, rule(cell.u0, cell.u1, cell.v0, cell.v1), 0);
        }
    }
}

// Integrates over a planar face bounded by lines and circular arcs, using
// Green's theorem: the area integral of g equals the boundary integral of
// G dt, where G(s, t) is the integral of g from 0 to s.
void integratePlanar(const Body& body, const Face& face, Moments& total) {
    const Frame& f = face.surface.frame;
    const Vec3 normal = face.sameSense ? f.z : -f.z;
    const Vec3 su = f.x;
    const Vec3 tv = cross(normal, su);

    const auto boundaryPoint = [&](const Vec3& p, const Vec3& tangent, double weight) {
        const Vec3 q = p - f.origin;
        const double s = dot(q, su);
        const double t = dot(q, tv);
        Moments inner{};
        for (int k = 0; k < 8; ++k) {
            const double sigma = s * (kGaussX[k] + 1.0) / 2.0;
            accumulate(inner, integrand(f.origin + su * sigma + tv * t, normal),
                       kGaussW[k] / 2.0);
        }
        accumulate(total, inner, s * dot(tangent, tv) * weight);
    };

    for (const Loop& loop : face.loops) {
        for (const OrientedEdge& oe : loop.edges) {
            const Edge& e = body.edges[static_cast<std::size_t>(oe.edge)];
            const double direction = oe.forward ? 1.0 : -1.0;
            if (e.type == CurveType::Line) {
                const Vec3& a = body.vertices[static_cast<std::size_t>(e.start)];
                const Vec3 d = body.vertices[static_cast<std::size_t>(e.end)] - a;
                for (int k = 0; k < 8; ++k) {
                    boundaryPoint(a + d * ((kGaussX[k] + 1.0) / 2.0), d,
                                  direction * kGaussW[k] / 2.0);
                }
            } else if (e.type == CurveType::Spline) {
                // Four stretches to each polynomial piece of the curve.
                const std::vector<double> breaks = splineEdgeBreaks(e);
                for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
                    const double half = (breaks[i + 1] - breaks[i]) / 8.0;
                    for (int piece = 0; piece < 4; ++piece) {
                        const double mid = breaks[i] + half * (2 * piece + 1);
                        for (int k = 0; k < 8; ++k) {
                            const double t = mid + half * kGaussX[k];
                            boundaryPoint(splinePoint(e, t), splineTangent(e, t),
                                          direction * half * kGaussW[k]);
                        }
                    }
                }
            } else {
                const int pieces = piecesFor(e.t1 - e.t0);
                const double half = (e.t1 - e.t0) / pieces / 2.0;
                for (int i = 0; i < pieces; ++i) {
                    const double mid = e.t0 + half * (2 * i + 1);
                    for (int k = 0; k < 8; ++k) {
                        const double t = mid + half * kGaussX[k];
                        boundaryPoint(circlePoint(e, t), circleTangent(e, t),
                                      direction * half * kGaussW[k]);
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------- building

int addVertex(Body& body, const Vec3& p) {
    body.vertices.push_back(p);
    return static_cast<int>(body.vertices.size()) - 1;
}

int addFullCircle(Body& body, int vertex, const Frame& frame, double radius) {
    Edge e;
    e.start = e.end = vertex;
    e.type = CurveType::Circle;
    e.frame = frame;
    e.radius = radius;
    e.t0 = 0.0;
    e.t1 = kTwoPi;
    body.edges.push_back(e);
    return static_cast<int>(body.edges.size()) - 1;
}

// Straight edges shared between the faces of a polyhedral body.
class LineEdges {
public:
    explicit LineEdges(Body& body) : body_(body) {}

    OrientedEdge between(int from, int to) {
        const auto key = std::minmax(from, to);
        auto found = edges_.find(key);
        if (found == edges_.end()) {
            Edge e;
            e.start = from;
            e.end = to;
            body_.edges.push_back(e);
            found = edges_.emplace(key, static_cast<int>(body_.edges.size()) - 1).first;
        }
        const Edge& e = body_.edges[static_cast<std::size_t>(found->second)];
        return {found->second, e.start == from};
    }

    Loop loop(const std::vector<int>& ring) {
        Loop result;
        for (std::size_t i = 0; i < ring.size(); ++i) {
            result.edges.push_back(between(ring[i], ring[(i + 1) % ring.size()]));
        }
        return result;
    }

    // A planar face from rings of vertices: the outline counter-clockwise
    // seen from outside, then the holes clockwise.
    void planarFace(const std::vector<int>& outline, const std::vector<std::vector<int>>& holes,
                    const std::string& name) {
        Vec3 normal;
        for (std::size_t i = 0; i < outline.size(); ++i) {
            normal += cross(body_.vertices[static_cast<std::size_t>(outline[i])],
                            body_.vertices[static_cast<std::size_t>(
                                outline[(i + 1) % outline.size()])]);
        }
        Face face;
        face.name = name;
        face.surface.type = SurfaceType::Plane;
        face.surface.frame.origin = body_.vertices[static_cast<std::size_t>(outline[0])];
        face.surface.frame.z = normal.normalized();
        face.surface.frame.x = (body_.vertices[static_cast<std::size_t>(outline[1])] -
                                body_.vertices[static_cast<std::size_t>(outline[0])])
                                   .normalized();
        face.loops.push_back(loop(outline));
        for (const auto& hole : holes) face.loops.push_back(loop(hole));
        body_.faces.push_back(std::move(face));
    }

private:
    Body& body_;
    std::map<std::pair<int, int>, int> edges_;
};

std::vector<Vec2> counterClockwise(std::vector<Vec2> profile) {
    if (signedArea(profile) < 0.0) std::reverse(profile.begin(), profile.end());
    return profile;
}

void validateProfile(const std::vector<Vec2>& profile, const char* message) {
    if (profile.size() < 3 || std::abs(signedArea(profile)) < 1e-14) {
        throw std::invalid_argument(message);
    }
}

// Groups the faces into shells: sets of faces joined through shared edges.
// Returns the shell number of each face and the number of shells.
std::pair<std::vector<int>, int> faceComponents(const Body& body) {
    std::vector<int> parent(body.faces.size());
    for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = static_cast<int>(i);
    const auto find = [&](int i) {
        while (parent[static_cast<std::size_t>(i)] != i) {
            parent[static_cast<std::size_t>(i)] =
                parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(i)])];
            i = parent[static_cast<std::size_t>(i)];
        }
        return i;
    };
    std::vector<int> firstUser(body.edges.size(), -1);
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        for (const Loop& loop : body.faces[f].loops) {
            for (const OrientedEdge& oe : loop.edges) {
                if (oe.edge < 0 || oe.edge >= static_cast<int>(body.edges.size())) continue;
                int& first = firstUser[static_cast<std::size_t>(oe.edge)];
                if (first < 0) {
                    first = static_cast<int>(f);
                } else {
                    parent[static_cast<std::size_t>(find(static_cast<int>(f)))] = find(first);
                }
            }
        }
    }
    std::vector<int> shellOf(body.faces.size(), -1);
    std::vector<int> label(body.faces.size(), -1);
    int count = 0;
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        int& l = label[static_cast<std::size_t>(find(static_cast<int>(f)))];
        if (l < 0) l = count++;
        shellOf[f] = l;
    }
    return {shellOf, count};
}

}  // namespace

// ---------------------------------------------------------------- Body

std::vector<Body> Body::shells() const {
    const auto [shellOf, count] = faceComponents(*this);
    if (count <= 1) return {*this};
    std::vector<Body> parts(static_cast<std::size_t>(count));
    for (int k = 0; k < count; ++k) {
        Body& part = parts[static_cast<std::size_t>(k)];
        part.name = name;
        std::vector<int> vertexMap(vertices.size(), -1);
        std::vector<int> edgeMap(edges.size(), -1);
        const auto vertex = [&](int v) {
            int& mapped = vertexMap[static_cast<std::size_t>(v)];
            if (mapped < 0) {
                mapped = static_cast<int>(part.vertices.size());
                part.vertices.push_back(vertices[static_cast<std::size_t>(v)]);
            }
            return mapped;
        };
        for (std::size_t f = 0; f < faces.size(); ++f) {
            if (shellOf[f] != k) continue;
            Face face = faces[f];
            for (Loop& loop : face.loops) {
                if (loop.vertex >= 0) loop.vertex = vertex(loop.vertex);
                for (OrientedEdge& oe : loop.edges) {
                    int& mapped = edgeMap[static_cast<std::size_t>(oe.edge)];
                    if (mapped < 0) {
                        Edge e = edges[static_cast<std::size_t>(oe.edge)];
                        e.start = vertex(e.start);
                        e.end = vertex(e.end);
                        mapped = static_cast<int>(part.edges.size());
                        part.edges.push_back(e);
                    }
                    oe.edge = mapped;
                }
            }
            part.faces.push_back(std::move(face));
        }
    }
    return parts;
}

Vec3 Body::edgePoint(int edge, double t) const {
    const Edge& e = edges[static_cast<std::size_t>(edge)];
    if (e.type == CurveType::Circle) return circlePoint(e, t);
    if (e.type == CurveType::Spline) return splinePoint(e, t);
    return lerp(vertices[static_cast<std::size_t>(e.start)],
                vertices[static_cast<std::size_t>(e.end)], t);
}

void Body::deriveDomains() {
    for (Face& face : faces) {
        const Surface& s = face.surface;
        if (s.type == SurfaceType::Plane) continue;
        const bool ruled = s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone;
        const bool torus = s.type == SurfaceType::Torus;
        const double scale = std::max(1.0, s.radius);
        const auto trimmed = [&] {
            return std::invalid_argument("brep: face '" + face.name +
                                         "' is a trimmed curved face, which is not supported");
        };

        if (s.type == SurfaceType::Spline) {
            // A spline face is its whole surface: every edge has to run
            // along one of the four sides.
            splineDomain(s, face.u0, face.u1, face.v0, face.v1);
            const std::shared_ptr<const PatchSides> sides = sidesOf(s);
            const double tol = 1e-6 * std::max(1.0, patchScale(*sides));
            const auto cut = [&] {
                return std::invalid_argument(
                    "brep: face '" + face.name +
                    "' is a trimmed spline face: its boundary does not follow the four sides of "
                    "its surface, which is not supported");
            };
            if (face.loops.size() != 1) throw cut();
            for (const OrientedEdge& oe : face.loops[0].edges) {
                if (oe.edge < 0 || oe.edge >= static_cast<int>(edges.size())) continue;
                if (placeOnPatch(*sides, edgePoints(*this, oe, 4), face.sameSense, tol).side < 0) {
                    throw cut();
                }
            }
            continue;
        }

        double vMin = 0.0;
        double vMax = 0.0;
        bool anyVertex = false;
        const auto addVertexV = [&](int vertex) {
            const double v = vParameter(s, vertices[static_cast<std::size_t>(vertex)]);
            vMin = anyVertex ? std::min(vMin, v) : v;
            vMax = anyVertex ? std::max(vMax, v) : v;
            anyVertex = true;
        };

        // The four sides of the patch are told apart by which way the loop
        // runs along them. Seen with the surface normal towards the viewer
        // the boundary goes along the low-v side in +u, up the high-u side,
        // back along the high-v side and down the low-u side; a face whose
        // outward normal opposes the surface's runs the other way round.
        // Edges may be cut into several pieces: only the side matters.
        struct Side {
            bool seen = false;
            double at = 0.0;
        };
        Side uLow, uHigh, vLow, vHigh;
        const auto note = [&](Side& side, double value, bool periodic) {
            if (side.seen) {
                double d = std::abs(value - side.at);
                if (periodic) d = std::min(wrapAngle(d), kTwoPi - wrapAngle(d));
                if (d > (periodic ? 1e-7 : 1e-6 * scale)) throw trimmed();
                return;
            }
            side.seen = true;
            side.at = value;
        };

        const Edge* firstParallel = nullptr;
        bool firstPlusU = true;
        for (const Loop& loop : face.loops) {
            if (loop.vertex >= 0) addVertexV(loop.vertex);
            for (const OrientedEdge& oe : loop.edges) {
                const Edge& e = edges[static_cast<std::size_t>(oe.edge)];
                addVertexV(e.start);
                addVertexV(e.end);
                if (isParallel(s, e)) {
                    const bool plusU = (dot(e.frame.z, s.frame.z) > 0.0) == oe.forward;
                    note(plusU == face.sameSense ? vLow : vHigh,
                         vParameter(s, vertices[static_cast<std::size_t>(e.start)]), torus);
                    if (!firstParallel) {
                        firstParallel = &e;
                        firstPlusU = plusU;
                    }
                    continue;
                }
                // Everything else must run along a meridian: straight on
                // cylinders and cones, an arc on spheres and tori.
                if ((e.type == CurveType::Line) != ruled) throw trimmed();
                const Vec3& a = vertices[static_cast<std::size_t>(e.start)];
                const Vec3& b = vertices[static_cast<std::size_t>(e.end)];
                const Local q = toLocal(
                    s.frame, e.type == CurveType::Circle ? circlePoint(e, (e.t0 + e.t1) / 2.0)
                                                         : (a + b) / 2.0);
                if (q.rr < 1e-9 * scale) throw trimmed();
                const Vec3 tangent = s.frame.y() * std::cos(q.angle) - s.frame.x * std::sin(q.angle);
                if (e.type == CurveType::Line
                        ? std::abs(dot(b - a, tangent)) > 1e-6 * (b - a).length()
                        : std::abs(dot(e.frame.z, s.frame.z)) > 1e-6) {
                    throw trimmed();
                }
                const bool up = meridianClimbs(*this, s, e) == oe.forward;
                note(up == face.sameSense ? uHigh : uLow, q.angle, true);
            }
        }

        // Angular range.
        if (uLow.seen != uHigh.seen) throw trimmed();
        if (uLow.seen) {
            double span = wrapAngle(uHigh.at - uLow.at);
            if (span < 1e-7 || span > kTwoPi - 1e-7) span = kTwoPi;  // closes on a seam
            face.u0 = uLow.at;
            face.u1 = uLow.at + span;
        } else {
            face.u0 = 0.0;
            if (firstParallel) {
                const Local q =
                    toLocal(s.frame, vertices[static_cast<std::size_t>(firstParallel->start)]);
                if (q.rr > 1e-9 * scale) face.u0 = q.angle;
            }
            face.u1 = face.u0 + kTwoPi;
        }

        // Range along the meridian.
        const bool flat = !anyVertex || vMax - vMin < 1e-9;
        if (torus) {
            if (vLow.seen && vHigh.seen) {
                double span = wrapAngle(vHigh.at - vLow.at);
                if (span < 1e-7 || span > kTwoPi - 1e-7) span = kTwoPi;
                face.v0 = vLow.at;
                face.v1 = vLow.at + span;
            } else {
                face.v0 = anyVertex ? vMin : 0.0;
                face.v1 = face.v0 + kTwoPi;
            }
        } else if (s.type == SurfaceType::Sphere && flat) {
            if (firstParallel) {
                // A cap bounded by one circle and no seam: the side follows
                // from which way the loop runs around the outward normal.
                const bool north = firstPlusU == face.sameSense;
                face.v0 = north ? vMin : -kPi / 2.0;
                face.v1 = north ? kPi / 2.0 : vMin;
            } else {
                face.v0 = -kPi / 2.0;
                face.v1 = kPi / 2.0;
            }
        } else {
            face.v0 = vMin;
            face.v1 = vMax;
        }
    }
}

Report Body::validate() const {
    Report report;
    report.vertices = vertices.size();
    report.edges = edges.size();
    report.faces = faces.size();
    const auto problem = [&](const std::string& text) {
        if (report.problems.size() < 20) report.problems.push_back(text);
    };
    if (faces.empty()) {
        problem("the body has no faces");
        return report;
    }

    AABB box;
    for (const auto& v : vertices) box.expand(v);
    const double tol = 1e-6 * std::max(1.0, box.valid ? box.size().length() : 1.0);
    const auto vertexOk = [&](int v) { return v >= 0 && v < static_cast<int>(vertices.size()); };

    // Edges: valid vertices, and circles that pass through them.
    std::vector<bool> edgeOk(edges.size(), true);
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const Edge& e = edges[i];
        const std::string label = "edge " + std::to_string(i);
        if (!vertexOk(e.start) || !vertexOk(e.end)) {
            problem(label + " refers to a vertex that does not exist");
            edgeOk[i] = false;
            continue;
        }
        const Vec3& a = vertices[static_cast<std::size_t>(e.start)];
        const Vec3& b = vertices[static_cast<std::size_t>(e.end)];
        if (e.type == CurveType::Line) {
            if ((b - a).length() < tol) problem(label + " has zero length");
        } else if (e.type == CurveType::Spline) {
            if (!e.spline || !(e.t1 > e.t0)) {
                problem(label + " is a spline with no curve or an empty range");
                edgeOk[i] = false;
            } else if ((splinePoint(e, e.t0) - a).length() > tol ||
                       (splinePoint(e, e.t1) - b).length() > tol) {
                problem(label + " does not pass through its vertices");
            }
        } else {
            if (!(e.radius > 0.0) || !(e.t1 > e.t0)) {
                problem(label + " is a circle with a bad radius or range");
            } else if ((circlePoint(e, e.t0) - a).length() > tol ||
                       (circlePoint(e, e.t1) - b).length() > tol) {
                problem(label + " does not pass through its vertices");
            }
        }
    }

    // Faces and loops.
    std::vector<int> forwardUses(edges.size(), 0);
    std::vector<int> backwardUses(edges.size(), 0);
    for (std::size_t f = 0; f < faces.size(); ++f) {
        const Face& face = faces[f];
        const std::string label =
            "face " + std::to_string(f) + (face.name.empty() ? "" : " '" + face.name + "'");
        if (face.loops.empty()) problem(label + " has no boundary");
        report.loops += face.loops.size();
        if (face.surface.type == SurfaceType::Spline && !face.surface.spline) {
            problem(label + " is a spline face with no surface");
            continue;
        }
        const auto onSurface = [&](int v) {
            if (distanceToSurface(face.surface, vertices[static_cast<std::size_t>(v)]) > tol) {
                problem(label + ": vertex " + std::to_string(v) + " is not on the surface");
            }
        };
        for (const Loop& loop : face.loops) {
            if (loop.edges.empty()) {
                if (!vertexOk(loop.vertex)) {
                    problem(label + " has an empty loop");
                } else {
                    onSurface(loop.vertex);
                }
                continue;
            }
            bool usable = true;
            for (const OrientedEdge& oe : loop.edges) {
                if (oe.edge < 0 || oe.edge >= static_cast<int>(edges.size()) ||
                    !edgeOk[static_cast<std::size_t>(oe.edge)]) {
                    problem(label + " uses an edge that does not exist or is broken");
                    usable = false;
                    continue;
                }
                ++(oe.forward ? forwardUses : backwardUses)[static_cast<std::size_t>(oe.edge)];
            }
            if (!usable) continue;
            const auto startOf = [&](const OrientedEdge& oe) {
                const Edge& e = edges[static_cast<std::size_t>(oe.edge)];
                return oe.forward ? e.start : e.end;
            };
            const auto endOf = [&](const OrientedEdge& oe) {
                const Edge& e = edges[static_cast<std::size_t>(oe.edge)];
                return oe.forward ? e.end : e.start;
            };
            for (std::size_t i = 0; i < loop.edges.size(); ++i) {
                const OrientedEdge& next = loop.edges[(i + 1) % loop.edges.size()];
                if (endOf(loop.edges[i]) != startOf(next)) {
                    problem(label + " has a loop that is not closed");
                    break;
                }
            }
            for (const OrientedEdge& oe : loop.edges) onSurface(startOf(oe));
        }
        if (face.surface.type != SurfaceType::Plane &&
            (!(face.u1 > face.u0) || !(face.v1 > face.v0))) {
            problem(label + " covers no area of its surface (call deriveDomains)");
        }
    }

    // A closed solid uses every edge exactly once in each direction.
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (!edgeOk[i] || (forwardUses[i] == 1 && backwardUses[i] == 1)) continue;
        problem("edge " + std::to_string(i) + " is used " + std::to_string(forwardUses[i]) +
                " time(s) forward and " + std::to_string(backwardUses[i]) +
                " backward; a closed solid needs one of each");
    }

    // Around a vertex the faces must form a single fan. Every corner of a
    // loop joins two edge ends; following the corners from any edge end at
    // a vertex has to reach all the others there.
    if (report.ok()) {
        std::vector<int> parent(2 * edges.size());
        for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = static_cast<int>(i);
        const auto find = [&](int i) {
            while (parent[static_cast<std::size_t>(i)] != i) i = parent[static_cast<std::size_t>(i)];
            return i;
        };
        for (const Face& face : faces) {
            for (const Loop& loop : face.loops) {
                for (std::size_t i = 0; i < loop.edges.size(); ++i) {
                    const OrientedEdge& here = loop.edges[i];
                    const OrientedEdge& next = loop.edges[(i + 1) % loop.edges.size()];
                    const int arriving = 2 * here.edge + (here.forward ? 1 : 0);
                    const int leaving = 2 * next.edge + (next.forward ? 0 : 1);
                    parent[static_cast<std::size_t>(find(arriving))] = find(leaving);
                }
            }
        }
        std::vector<int> fanAt(vertices.size(), -1);
        std::vector<bool> reported(vertices.size(), false);
        for (std::size_t e = 0; e < edges.size(); ++e) {
            for (int end = 0; end < 2; ++end) {
                const auto v = static_cast<std::size_t>(end ? edges[e].end : edges[e].start);
                const int fan = find(2 * static_cast<int>(e) + end);
                if (fanAt[v] < 0) fanAt[v] = fan;
                if (fanAt[v] != fan && !reported[v]) {
                    reported[v] = true;
                    problem("vertex " + std::to_string(v) +
                            " joins parts of the surface that meet nowhere else: the solid is "
                            "pinched to nothing there");
                }
            }
        }
    }

    // Euler-Poincare, summed over the shells: V - E + 2F - L = 2 (shells - genus).
    report.shells = static_cast<std::size_t>(faceComponents(*this).second);
    const long euler = static_cast<long>(report.vertices) - static_cast<long>(report.edges) +
                       2 * static_cast<long>(report.faces) - static_cast<long>(report.loops);
    const long genus = static_cast<long>(report.shells) - euler / 2;
    if (euler % 2 != 0 || genus < 0) {
        problem("the counts of vertices, edges, faces and loops do not describe a closed solid");
    } else {
        report.genus = static_cast<int>(genus);
    }

    if (report.ok()) {
        for (const Face& face : faces) {
            if (face.surface.type != SurfaceType::Plane) continue;
            Moments one{};
            integratePlanar(*this, face, one);
            // Outlines must run counter-clockwise around the outward normal.
            if (!(one[0] > 0.0)) {
                problem("a planar face has its boundary wound the wrong way round");
                break;
            }
        }
        if (report.ok() && !(massProperties().volume > 0.0)) {
            problem("the body is inside out: its volume is not positive");
        }
    }
    return report;
}

MassProperties Body::massProperties() const {
    Moments m{};
    for (const Face& face : faces) {
        if (face.surface.type == SurfaceType::Plane) {
            integratePlanar(*this, face, m);
        } else if (face.surface.type == SurfaceType::Spline) {
            integrateSpline(face, m);
        } else {
            integratePatch(face, m);
        }
    }
    MassProperties mp;
    mp.surfaceArea = m[0];
    mp.volume = m[1];
    if (std::abs(mp.volume) > 1e-300) {
        const double v = mp.volume;
        mp.centroid = Vec3{m[2], m[3], m[4]} / v;
        const Vec3& g = mp.centroid;
        const double sxx = m[5] - v * g.x * g.x;
        const double syy = m[6] - v * g.y * g.y;
        const double szz = m[7] - v * g.z * g.z;
        mp.inertia = {syy + szz,           sxx + szz,           sxx + syy,
                      m[8] - v * g.x * g.y, m[9] - v * g.x * g.z, m[10] - v * g.y * g.z};
    }
    return mp;
}

Solid Body::tessellate(int segments) const {
    std::vector<Polygon> all;
    for (const Solid& face : tessellateFaces(segments)) {
        all.insert(all.end(), face.polygons().begin(), face.polygons().end());
    }
    return Solid(std::move(all));
}

std::vector<Solid> Body::tessellateFaces(int segments) const {
    require(segments >= 3, "brep::tessellate: need at least 3 segments per turn");
    std::vector<Polygon> polygons;
    std::vector<std::size_t> starts;  // where each face's polygons begin
    // Patches collapse to a point at sphere poles and cone tips: drop the
    // repeated corners there, and whatever has no area left.
    const auto addPolygon = [&](const std::vector<Vec3>& corners) {
        std::vector<Vec3> kept;
        for (const Vec3& p : corners) {
            if (kept.empty() || (p - kept.back()).length() > 1e-12) kept.push_back(p);
        }
        while (kept.size() > 1 && (kept.front() - kept.back()).length() <= 1e-12) kept.pop_back();
        if (kept.size() < 3) return;
        Polygon polygon(std::move(kept));
        if (!polygon.degenerate()) polygons.push_back(std::move(polygon));
    };

    // Every edge is sampled the same way wherever it is used, so the faces
    // on either side of it meet point for point.
    const auto edgeSamples = [&](const OrientedEdge& oe) {
        const Edge& e = edges[static_cast<std::size_t>(oe.edge)];
        std::vector<Vec3> points;
        if (e.type == CurveType::Line) {
            points = {vertices[static_cast<std::size_t>(e.start)],
                      vertices[static_cast<std::size_t>(e.end)]};
        } else if (e.type == CurveType::Spline) {
            points = edgePoints(*this, {oe.edge, true}, std::max(2, segments / 4));
        } else {
            const int n = segmentsFor(e.t1 - e.t0, segments);
            for (int k = 0; k <= n; ++k) {
                points.push_back(circlePoint(e, e.t0 + (e.t1 - e.t0) * k / n));
            }
        }
        if (!oe.forward) std::reverse(points.begin(), points.end());
        return points;
    };
    const auto edgePolyline = [&](const OrientedEdge& oe) {
        std::vector<Vec3> points = edgeSamples(oe);
        points.pop_back();  // the next edge starts here
        return points;
    };

    for (const Face& face : faces) {
        starts.push_back(polygons.size());
        const Surface& s = face.surface;
        if (s.type == SurfaceType::Plane) {
            const Vec3 normal = face.sameSense ? s.frame.z : -s.frame.z;
            const Vec3 su = s.frame.x;
            const Vec3 tv = cross(normal, su);
            std::vector<Vec3> points;
            std::vector<Vec2> flat;
            std::vector<std::vector<std::size_t>> loops;
            std::vector<double> areas;
            for (const Loop& loop : face.loops) {
                std::vector<Vec3> ringPoints;
                for (const OrientedEdge& oe : loop.edges) {
                    for (const Vec3& p : edgePolyline(oe)) ringPoints.push_back(p);
                }
                if (ringPoints.size() < 3) continue;
                std::vector<std::size_t> ring;
                std::vector<Vec2> ringFlat;
                for (const Vec3& p : ringPoints) {
                    ring.push_back(points.size());
                    points.push_back(p);
                    ringFlat.push_back({dot(p - s.frame.origin, su), dot(p - s.frame.origin, tv)});
                }
                areas.push_back(signedArea(ringFlat));
                flat.insert(flat.end(), ringFlat.begin(), ringFlat.end());
                loops.push_back(std::move(ring));
            }
            if (loops.empty()) continue;
            // Outline first and counter-clockwise, holes clockwise.
            std::size_t outline = 0;
            for (std::size_t i = 1; i < loops.size(); ++i) {
                if (std::abs(areas[i]) > std::abs(areas[outline])) outline = i;
            }
            std::swap(loops[0], loops[outline]);
            std::swap(areas[0], areas[outline]);
            for (std::size_t i = 0; i < loops.size(); ++i) {
                if ((areas[i] > 0.0) != (i == 0)) std::reverse(loops[i].begin(), loops[i].end());
            }
            for (const auto& t : triangulateLoops(flat, loops)) {
                addPolygon({points[t[0]], points[t[1]], points[t[2]]});
            }
            continue;
        }

        // A curved face is a patch [u0, u1] x [v0, v1] of its surface. Its
        // boundary points come from the edges, which neighbouring faces may
        // have cut into pieces of their own, so each side of the patch can
        // carry any number of points; the inside gets a regular grid, and
        // the two are stitched together.
        const bool ruled = s.type == SurfaceType::Cylinder || s.type == SurfaceType::Cone;
        const double uSpan = face.u1 - face.u0;
        const double vSpan = face.v1 - face.v0;
        struct Sample {
            double t;  // u along the v-sides, v along the u-sides
            Vec3 p;
        };
        std::vector<Sample> bottom, top, left, right;
        const bool spline = s.type == SurfaceType::Spline;
        const auto notWhole = [&] {
            return std::runtime_error("brep::tessellate: face '" + face.name +
                                      "' is not a whole patch of its surface");
        };
        if (spline) {
            const std::shared_ptr<const PatchSides> sides = sidesOf(s);
            const double tol = 1e-6 * std::max(1.0, patchScale(*sides));
            for (const Loop& loop : face.loops) {
                for (const OrientedEdge& oe : loop.edges) {
                    const Placement where =
                        placeOnPatch(*sides, edgePoints(*this, oe, 4), face.sameSense, tol);
                    if (where.side < 0) throw notWhole();
                    const std::vector<Vec3> pts = edgeSamples(oe);
                    const std::vector<double> at = sideParameters(*sides, where, pts, tol);
                    auto& side = where.side == 0   ? bottom
                                 : where.side == 1 ? right
                                 : where.side == 2 ? top
                                                   : left;
                    for (std::size_t k = 0; k < pts.size(); ++k) side.push_back({at[k], pts[k]});
                }
            }
        }
        for (const Loop& loop : face.loops) {
            if (spline) break;
            for (const OrientedEdge& oe : loop.edges) {
                const Edge& e = edges[static_cast<std::size_t>(oe.edge)];
                const std::vector<Vec3> pts = edgeSamples(oe);
                const double last = static_cast<double>(pts.size() - 1);
                // A point on the seam belongs to both ends of the range:
                // which one follows from the direction of travel.
                const auto place = [&](double at, double lo, double hi, bool rising) {
                    return rising ? lo + wrapAngle(at - lo + 1e-9) - 1e-9
                                  : hi - wrapAngle(hi - at + 1e-9) + 1e-9;
                };
                if (isParallel(s, e)) {
                    const bool plusU = (dot(e.frame.z, s.frame.z) > 0.0) == oe.forward;
                    const double start =
                        place(toLocal(s.frame, pts.front()).angle, face.u0, face.u1, plusU);
                    const double step = (plusU ? 1.0 : -1.0) * (e.t1 - e.t0) / last;
                    auto& side = plusU == face.sameSense ? bottom : top;
                    for (std::size_t k = 0; k < pts.size(); ++k) {
                        side.push_back({start + step * static_cast<double>(k), pts[k]});
                    }
                } else {
                    const bool up = meridianClimbs(*this, s, e) == oe.forward;
                    auto& side = up == face.sameSense ? right : left;
                    if (s.type == SurfaceType::Torus) {
                        const double start =
                            place(vParameter(s, pts.front()), face.v0, face.v1, up);
                        const double step = (up ? 1.0 : -1.0) * (e.t1 - e.t0) / last;
                        for (std::size_t k = 0; k < pts.size(); ++k) {
                            side.push_back({start + step * static_cast<double>(k), pts[k]});
                        }
                    } else {
                        for (const Vec3& p : pts) side.push_back({vParameter(s, p), p});
                    }
                }
            }
        }
        for (auto* side : {&bottom, &top, &left, &right}) {
            std::sort(side->begin(), side->end(),
                      [](const Sample& a, const Sample& b) { return a.t < b.t; });
            side->erase(std::unique(side->begin(), side->end(),
                                    [](const Sample& a, const Sample& b) {
                                        return std::abs(a.t - b.t) < 1e-9;
                                    }),
                        side->end());
        }
        if (!spline && left.empty() != right.empty()) throw notWhole();
        // Grid lines: evenly spaced on an analytic surface, and so many to
        // each polynomial piece of a spline one, whose knots may be creases.
        std::vector<double> us, vs;
        if (spline) {
            const int per = std::max(2, segments / 4);
            for (const bool alongU : {true, false}) {
                const std::vector<double> breaks = splineBreaks(s, alongU);
                std::vector<double>& lines = alongU ? us : vs;
                lines.push_back(breaks.front());
                for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
                    for (int k = 1; k <= per; ++k) {
                        lines.push_back(k == per ? breaks[i + 1]
                                                 : breaks[i] + (breaks[i + 1] - breaks[i]) * k / per);
                    }
                }
            }
        } else {
            const int countU = segmentsFor(uSpan, segments);
            const int countV = ruled ? 1 : segmentsFor(vSpan, segments);
            for (int i = 0; i <= countU; ++i) us.push_back(face.u0 + uSpan * i / countU);
            for (int j = 0; j <= countV; ++j) vs.push_back(face.v0 + vSpan * j / countV);
        }
        const int nu = static_cast<int>(us.size()) - 1;
        const int nv = static_cast<int>(vs.size()) - 1;
        if (spline) {
            // A side with no edge is either shrunk to a point or one of a
            // pair that coincide with no seam edge between them.
            const auto corner = [&](bool highU, bool highV) {
                const auto& along = highU ? right : left;
                const auto& across = highV ? top : bottom;
                if (!along.empty()) return highV ? along.back().p : along.front().p;
                if (!across.empty()) return highU ? across.back().p : across.front().p;
                return evaluate(s, highU ? face.u1 : face.u0, highV ? face.v1 : face.v0).p;
            };
            const Vec3 c00 = corner(false, false), c10 = corner(true, false);
            const Vec3 c01 = corner(false, true), c11 = corner(true, true);
            const std::shared_ptr<const PatchSides> sides = sidesOf(s);
            const double tol = 1e-6 * std::max(1.0, patchScale(*sides));
            const auto seam = [&](std::vector<Sample>& low, std::vector<Sample>& high, bool alongV,
                                  int lowSide, const Vec3& first, const Vec3& last) {
                if (!low.empty() || !high.empty()) return;
                if (sideCollapsed(*sides, lowSide) && sideCollapsed(*sides, (lowSide + 2) % 4)) {
                    return;
                }
                const std::vector<double>& lines = alongV ? vs : us;
                for (std::size_t k = 0; k < lines.size(); ++k) {
                    const Vec3 a = alongV ? evaluate(s, face.u0, lines[k]).p
                                          : evaluate(s, lines[k], face.v0).p;
                    const Vec3 b = alongV ? evaluate(s, face.u1, lines[k]).p
                                          : evaluate(s, lines[k], face.v1).p;
                    if ((a - b).length() > tol) throw notWhole();
                    low.push_back({lines[k], k == 0 ? first : k + 1 == lines.size() ? last : a});
                }
                high = low;
            };
            seam(left, right, true, 3, c00, c01);
            seam(bottom, top, false, 0, c00, c10);
            const auto shrunk = [&](std::vector<Sample>& side, int index, double from, double to,
                                    const Vec3& first, const Vec3& last) {
                if (!side.empty()) return;
                if (!sideCollapsed(*sides, index)) throw notWhole();
                side = {{from, first}, {to, last}};
            };
            shrunk(bottom, 0, face.u0, face.u1, c00, c10);
            shrunk(top, 2, face.u0, face.u1, c01, c11);
            shrunk(left, 3, face.v0, face.v1, c00, c01);
            shrunk(right, 1, face.v0, face.v1, c10, c11);
        }
        if (left.empty()) {
            // The face closes on itself with no seam edge: make one up.
            for (int j = 0; j <= nv; ++j) {
                const double v = face.v0 + vSpan * j / nv;
                left.push_back({v, evaluate(s, face.u0, v).p});
                right.push_back(left.back());
            }
        }
        // A side with no edge is a pole or a cone tip.
        if (bottom.empty()) bottom = {{face.u0, left.front().p}, {face.u1, right.front().p}};
        if (top.empty()) top = {{face.u0, left.back().p}, {face.u1, right.back().p}};

        std::vector<Vec2> uv;
        std::vector<Vec3> xyz;
        const auto add = [&](double u, double v, const Vec3& p) {
            uv.push_back({u, v});
            xyz.push_back(p);
            return uv.size() - 1;
        };
        using Chain = std::vector<std::size_t>;
        Chain b, t, l, r;
        for (const Sample& q : bottom) b.push_back(add(q.t, face.v0, q.p));
        for (const Sample& q : top) t.push_back(add(q.t, face.v1, q.p));
        for (const Sample& q : left) l.push_back(add(face.u0, q.t, q.p));
        for (const Sample& q : right) r.push_back(add(face.u1, q.t, q.p));

        const auto emit = [&](std::size_t i, std::size_t j, std::size_t k) {
            const double area = (uv[j].x - uv[i].x) * (uv[k].y - uv[i].y) -
                                (uv[j].y - uv[i].y) * (uv[k].x - uv[i].x);
            if (std::abs(area) < 1e-14) return;
            // Counter-clockwise in (u, v) faces along the surface normal.
            if ((area > 0.0) == face.sameSense) {
                addPolygon({xyz[i], xyz[j], xyz[k]});
            } else {
                addPolygon({xyz[i], xyz[k], xyz[j]});
            }
        };
        // Triangles between two rows of points that run the same way.
        const auto stitch = [&](const Chain& p, std::size_t p0, std::size_t p1, const Chain& q,
                                std::size_t q0, std::size_t q1, bool byU) {
            if (p0 >= p1 || q0 >= q1) return;
            const auto key = [&](std::size_t i) { return byU ? uv[i].x : uv[i].y; };
            std::size_t i = p0;
            std::size_t j = q0;
            while (i + 1 < p1 || j + 1 < q1) {
                const bool stepP = j + 1 >= q1 || (i + 1 < p1 && key(p[i + 1]) <= key(q[j + 1]));
                if (stepP) {
                    emit(p[i], p[i + 1], q[j]);
                    ++i;
                } else {
                    emit(p[i], q[j + 1], q[j]);
                    ++j;
                }
            }
        };
        const auto fan = [&](const Chain& side, std::size_t apex) {
            for (std::size_t k = 0; k + 1 < side.size(); ++k) emit(side[k], side[k + 1], apex);
        };

        if (nu >= 2 && nv >= 2) {
            // Grid points strictly inside, joined to each of the four sides.
            std::vector<Chain> grid(static_cast<std::size_t>(nu - 1));
            for (int i = 1; i < nu; ++i) {
                for (int j = 1; j < nv; ++j) {
                    const double u = us[static_cast<std::size_t>(i)];
                    const double v = vs[static_cast<std::size_t>(j)];
                    grid[static_cast<std::size_t>(i - 1)].push_back(add(u, v, evaluate(s, u, v).p));
                }
            }
            Chain rowLow, rowHigh;
            for (const Chain& column : grid) {
                rowLow.push_back(column.front());
                rowHigh.push_back(column.back());
            }
            stitch(b, 0, b.size(), rowLow, 0, rowLow.size(), true);
            stitch(t, 0, t.size(), rowHigh, 0, rowHigh.size(), true);
            stitch(l, 0, l.size(), grid.front(), 0, grid.front().size(), false);
            stitch(r, 0, r.size(), grid.back(), 0, grid.back().size(), false);
            for (std::size_t i = 0; i + 1 < grid.size(); ++i) {
                for (std::size_t j = 0; j + 1 < grid[i].size(); ++j) {
                    emit(grid[i][j], grid[i + 1][j], grid[i + 1][j + 1]);
                    emit(grid[i][j], grid[i + 1][j + 1], grid[i][j + 1]);
                }
            }
        } else {
            // Too narrow for inside points: join two opposite sides, after
            // taking up whatever extra points the other two carry.
            const bool rows = nv < 2;
            const Chain& p = rows ? b : l;
            const Chain& q = rows ? t : r;
            const Chain& s0 = rows ? l : b;
            const Chain& s1 = rows ? r : t;
            std::size_t p0 = 0, p1 = p.size(), q0 = 0, q1 = q.size();
            if (s0.size() > 2) {
                fan(s0, p[1]);
                p0 = 1;
            }
            if (s1.size() > 2) {
                if (p1 - p0 >= 2) {
                    fan(s1, p[p1 - 2]);
                    --p1;
                } else {
                    fan(s1, q[q1 - 2]);
                    --q1;
                }
            }
            stitch(p, p0, p1, q, q0, q1, rows);
        }
    }
    starts.push_back(polygons.size());
    std::vector<Solid> out;
    for (std::size_t f = 0; f + 1 < starts.size(); ++f) {
        out.emplace_back(std::vector<Polygon>(
            polygons.begin() + static_cast<std::ptrdiff_t>(starts[f]),
            polygons.begin() + static_cast<std::ptrdiff_t>(starts[f + 1])));
    }
    return out;
}

Body Body::transformed(const Mat4& m) const {
    // Circles stay circles and angles stay angles under rotations,
    // translations and scaling by the same factor every way; radii and
    // lengths along the axes then grow by that factor.
    const Vec3 cx = m.transformVector({1.0, 0.0, 0.0});
    const Vec3 cy = m.transformVector({0.0, 1.0, 0.0});
    const Vec3 cz = m.transformVector({0.0, 0.0, 1.0});
    const double scale = cx.length();
    const double eps = 1e-9 * std::max(scale, 1.0);
    const bool similar = scale > 1e-12 && std::abs(cy.length() - scale) < eps && std::abs(cz.length() - scale) < eps &&
                         std::abs(dot(cx, cy)) < eps * scale && std::abs(dot(cx, cz)) < eps * scale &&
                         std::abs(dot(cy, cz)) < eps * scale && m.linearDeterminant() > 0.0;
    require(similar, "brep: only rotations, translations and scaling by the same factor every way can be applied to a body");

    const auto moveFrame = [&](Frame& f) {
        f.origin = m.transformPoint(f.origin);
        f.z = m.transformVector(f.z) / scale;
        f.x = m.transformVector(f.x) / scale;
    };
    Body out = *this;
    for (Vec3& v : out.vertices) v = m.transformPoint(v);
    for (Edge& e : out.edges) {
        moveFrame(e.frame);
        e.radius *= scale;
        if (e.spline) e.spline = std::make_shared<nurbs::Curve>(e.spline->transformed(m));
    }
    for (Face& f : out.faces) {
        moveFrame(f.surface.frame);
        f.surface.radius *= scale;
        f.surface.minorRadius *= scale;
        if (f.surface.spline) {
            f.surface.spline = std::make_shared<nurbs::Surface>(f.surface.spline->transformed(m));
        }
    }
    // Lengths along an axis (the v of cylinders and cones) scale too.
    if (std::abs(scale - 1.0) > 1e-12) out.deriveDomains();
    return out;
}

// ---------------------------------------------------------------- makers

Body makeBox(const Vec3& size, const Vec3& center) {
    require(size.x > 0.0 && size.y > 0.0 && size.z > 0.0, "brep::makeBox: size must be positive");
    Body body;
    body.name = "box";
    const Vec3 h = size / 2.0;
    for (int i = 0; i < 8; ++i) {
        addVertex(body, {center.x + h.x * ((i & 1) ? 1.0 : -1.0),
                         center.y + h.y * ((i & 2) ? 1.0 : -1.0),
                         center.z + h.z * ((i & 4) ? 1.0 : -1.0)});
    }
    LineEdges lines(body);
    lines.planarFace({0, 4, 6, 2}, {}, "x-");
    lines.planarFace({1, 3, 7, 5}, {}, "x+");
    lines.planarFace({0, 1, 5, 4}, {}, "y-");
    lines.planarFace({2, 6, 7, 3}, {}, "y+");
    lines.planarFace({0, 2, 3, 1}, {}, "z-");
    lines.planarFace({4, 5, 7, 6}, {}, "z+");
    return body;
}

Body extrude(const std::vector<Vec2>& profileIn, double height,
             const std::vector<std::vector<Vec2>>& holesIn) {
    validateProfile(profileIn, "brep::extrude: profile needs 3 or more points and a non-zero area");
    require(height > 0.0, "brep::extrude: height must be positive");

    // Rings of bottom-vertex indices: the outline counter-clockwise, holes
    // clockwise. The matching top vertex is `count` further on.
    const std::vector<Vec2> outline = counterClockwise(profileIn);
    std::vector<Vec2> points = outline;
    std::vector<std::vector<int>> rings(1);
    for (std::size_t i = 0; i < outline.size(); ++i) rings[0].push_back(static_cast<int>(i));
    for (const auto& holeIn : holesIn) {
        validateProfile(holeIn, "brep::extrude: a hole needs 3 or more points and a non-zero area");
        std::vector<Vec2> hole = counterClockwise(holeIn);
        std::reverse(hole.begin(), hole.end());
        std::vector<int> ring;
        for (const Vec2& p : hole) {
            require(pointInPolygon(p, outline), "brep::extrude: a hole lies outside the profile");
            ring.push_back(static_cast<int>(points.size()));
            points.push_back(p);
        }
        rings.push_back(std::move(ring));
    }

    Body body;
    body.name = "extrusion";
    const int count = static_cast<int>(points.size());
    for (const Vec2& p : points) addVertex(body, {p.x, p.y, 0.0});
    for (const Vec2& p : points) addVertex(body, {p.x, p.y, height});

    LineEdges lines(body);
    const auto raised = [&](std::vector<int> ring) {
        for (int& v : ring) v += count;
        return ring;
    };
    const auto reversed = [](std::vector<int> ring) {
        std::reverse(ring.begin(), ring.end());
        return ring;
    };
    std::vector<std::vector<int>> bottomHoles;
    std::vector<std::vector<int>> topHoles;
    for (std::size_t i = 1; i < rings.size(); ++i) {
        bottomHoles.push_back(reversed(rings[i]));
        topHoles.push_back(raised(rings[i]));
    }
    lines.planarFace(reversed(rings[0]), bottomHoles, "bottom");
    lines.planarFace(raised(rings[0]), topHoles, "top");
    for (std::size_t r = 0; r < rings.size(); ++r) {
        const auto& ring = rings[r];
        for (std::size_t i = 0; i < ring.size(); ++i) {
            const int a = ring[i];
            const int b = ring[(i + 1) % ring.size()];
            lines.planarFace({a, b, b + count, a + count}, {},
                             (r == 0 ? "side " : "hole ") + std::to_string(i));
        }
    }
    return body;
}

Body revolve(const std::vector<Vec2>& profileIn) {
    validateProfile(profileIn, "brep::revolve: profile needs 3 or more points and a non-zero area");
    const std::vector<Vec2> profile = counterClockwise(profileIn);
    const std::size_t n = profile.size();
    for (std::size_t i = 0; i < n; ++i) {
        require(profile[i].x >= 0.0, "brep::revolve: radius must be non-negative");
        const Vec2& next = profile[(i + 1) % n];
        require(profile[i].x != next.x || profile[i].y != next.y,
                "brep::revolve: two consecutive profile points coincide");
    }

    Body body;
    body.name = "revolution";
    // One vertex per profile point, at angle zero, and one circle through it
    // unless the point is on the axis. Both are made on first use.
    std::vector<int> vertexOf(n, -1);
    std::vector<int> circleOf(n, -1);
    const auto vertex = [&](std::size_t k) {
        if (vertexOf[k] < 0) vertexOf[k] = addVertex(body, {profile[k].x, 0.0, profile[k].y});
        return vertexOf[k];
    };
    const auto circle = [&](std::size_t k) {
        if (circleOf[k] < 0) {
            Frame frame;
            frame.origin = {0.0, 0.0, profile[k].y};
            circleOf[k] = addFullCircle(body, vertex(k), frame, profile[k].x);
        }
        return circleOf[k];
    };

    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t k1 = (k + 1) % n;
        const Vec2& p = profile[k];
        const Vec2& q = profile[k1];
        if (p.x == 0.0 && q.x == 0.0) continue;  // on the axis: sweeps no surface
        const double dr = q.x - p.x;
        const double dz = q.y - p.y;

        // The profile runs counter-clockwise, so outside is to its right:
        // (dz, -dr) in the (radius, z) plane. Seen from there the face's
        // boundary is: p's circle forwards, up the meridian, q's circle
        // backwards, down the meridian.
        Face face;
        if (dz == 0.0) {
            // An annulus or disc. No meridian needed: the circles are its
            // outer and inner boundaries.
            face.name = "plane " + std::to_string(k);
            face.surface.type = SurfaceType::Plane;
            face.surface.frame.origin = {0.0, 0.0, p.y};
            face.surface.frame.z = {0.0, 0.0, dr > 0.0 ? -1.0 : 1.0};
            Loop pLoop;
            Loop qLoop;
            if (p.x > 0.0) pLoop.edges.push_back({circle(k), true});
            if (q.x > 0.0) qLoop.edges.push_back({circle(k1), false});
            const bool pOuter = p.x > q.x;
            for (const Loop* loop : {pOuter ? &pLoop : &qLoop, pOuter ? &qLoop : &pLoop}) {
                if (!loop->edges.empty()) face.loops.push_back(*loop);
            }
        } else {
            Edge line;
            line.start = vertex(k);
            line.end = vertex(k1);
            body.edges.push_back(line);
            const int meridian = static_cast<int>(body.edges.size()) - 1;
            Loop loop;
            if (p.x > 0.0) loop.edges.push_back({circle(k), true});
            loop.edges.push_back({meridian, true});
            if (q.x > 0.0) loop.edges.push_back({circle(k1), false});
            loop.edges.push_back({meridian, false});
            face.loops.push_back(std::move(loop));
            // Cylinders and cones have their own normal pointing away from
            // the axis, which is outward exactly when the profile climbs.
            face.sameSense = dz > 0.0;
            if (dr == 0.0) {
                face.name = "cylinder " + std::to_string(k);
                face.surface.type = SurfaceType::Cylinder;
                face.surface.frame.origin = {0.0, 0.0, std::min(p.y, q.y)};
                face.surface.radius = p.x;
            } else {
                // STEP cones widen along their axis: put the origin at the
                // narrow end and point the axis at the wide one.
                const Vec2& narrow = p.x < q.x ? p : q;
                const Vec2& wide = p.x < q.x ? q : p;
                face.name = "cone " + std::to_string(k);
                face.surface.type = SurfaceType::Cone;
                face.surface.frame.origin = {0.0, 0.0, narrow.y};
                face.surface.frame.z = {0.0, 0.0, wide.y > narrow.y ? 1.0 : -1.0};
                face.surface.radius = narrow.x;
                face.surface.semiAngle = std::atan2(wide.x - narrow.x, std::abs(dz));
            }
        }
        body.faces.push_back(std::move(face));
    }
    body.deriveDomains();
    return body;
}

Body makeCylinder(double radius, double height) {
    require(radius > 0.0 && height > 0.0, "brep::makeCylinder: radius and height must be positive");
    Body body = brep::revolve({{0.0, 0.0}, {radius, 0.0}, {radius, height}, {0.0, height}});
    body.name = "cylinder";
    return body;
}

Body makeCone(double baseRadius, double topRadius, double height) {
    require(baseRadius >= 0.0 && topRadius >= 0.0 && (baseRadius > 0.0 || topRadius > 0.0),
            "brep::makeCone: radii must be non-negative and not both zero");
    require(height > 0.0, "brep::makeCone: height must be positive");
    std::vector<Vec2> profile = {{0.0, 0.0}};
    if (baseRadius > 0.0) profile.push_back({baseRadius, 0.0});
    if (topRadius > 0.0) profile.push_back({topRadius, height});
    profile.push_back({0.0, height});
    Body body = brep::revolve(profile);  // qualified: cad::revolve would also match
    body.name = "cone";
    return body;
}

Body makeSphere(double radius) {
    require(radius > 0.0, "brep::makeSphere: radius must be positive");
    Body body;
    body.name = "sphere";
    const int south = addVertex(body, {0.0, 0.0, -radius});
    const int north = addVertex(body, {0.0, 0.0, radius});
    // One meridian from pole to pole through (radius, 0, 0); the face closes
    // on itself along it.
    Edge seam;
    seam.start = south;
    seam.end = north;
    seam.type = CurveType::Circle;
    seam.frame.z = {0.0, -1.0, 0.0};
    seam.frame.x = {0.0, 0.0, -1.0};
    seam.radius = radius;
    seam.t0 = 0.0;
    seam.t1 = kPi;
    body.edges.push_back(seam);

    Face face;
    face.name = "sphere";
    face.surface.type = SurfaceType::Sphere;
    face.surface.radius = radius;
    face.loops.push_back(Loop{{{0, true}, {0, false}}, -1});
    body.faces.push_back(std::move(face));
    body.deriveDomains();
    return body;
}

Body makeTorus(double majorRadius, double minorRadius) {
    require(minorRadius > 0.0 && majorRadius > minorRadius,
            "brep::makeTorus: need majorRadius > minorRadius > 0");
    Body body;
    body.name = "torus";
    const int v = addVertex(body, {majorRadius + minorRadius, 0.0, 0.0});
    const int around = addFullCircle(body, v, Frame{}, majorRadius + minorRadius);
    Frame tube;
    tube.origin = {majorRadius, 0.0, 0.0};
    tube.z = {0.0, -1.0, 0.0};
    tube.x = {1.0, 0.0, 0.0};
    const int through = addFullCircle(body, v, tube, minorRadius);

    Face face;
    face.name = "torus";
    face.surface.type = SurfaceType::Torus;
    face.surface.radius = majorRadius;
    face.surface.minorRadius = minorRadius;
    face.loops.push_back(
        Loop{{{around, true}, {through, true}, {around, false}, {through, false}}, -1});
    body.faces.push_back(std::move(face));
    body.deriveDomains();
    return body;
}

}  // namespace cad::brep

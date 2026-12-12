#pragma once

// Boundary representation with explicit topology: named faces on analytic
// surfaces, bounded by loops of edges that neighbouring faces share. Unlike a
// mesh or a distance field, nothing here is sampled: a cylinder is a cylinder,
// and its volume comes out as pi * r^2 * h to rounding error.
//
// The conventions follow ISO 10303 (STEP), which is also how bodies are
// exchanged with other CAD systems: see writeStep() and readStep().

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "cad/mat4.hpp"
#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad::nurbs {
struct Curve;
struct Surface;
}  // namespace cad::nurbs

namespace cad::brep {

// A right-handed coordinate frame (STEP: AXIS2_PLACEMENT_3D).
struct Frame {
    Vec3 origin;
    Vec3 z{0.0, 0.0, 1.0};
    Vec3 x{1.0, 0.0, 0.0};
    Vec3 y() const { return cross(z, x); }
};

enum class CurveType { Line, Circle, Spline };

// A piece of a curve between two vertices.
//   Line:   from `start` to `end`, parameter 0..1.
//   Circle: origin + radius * (cos t * x + sin t * y), counter-clockwise about
//           frame.z from angle t0 at `start` to t1 at `end`. A full circle
//           has start == end and t1 == t0 + 2 pi.
//   Spline: the NURBS curve `spline` from its parameter t0 at `start` to t1
//           at `end`; a closed curve taken whole has start == end.
struct Edge {
    int start = -1;
    int end = -1;
    CurveType type = CurveType::Line;
    Frame frame;
    double radius = 0.0;
    double t0 = 0.0;
    double t1 = 1.0;
    std::shared_ptr<const nurbs::Curve> spline;  // Spline only (include cad/nurbs.hpp)
};

struct OrientedEdge {
    int edge = -1;
    bool forward = true;
};

// A closed chain of edges, counter-clockwise around the face when seen from
// outside the solid (holes run clockwise). A loop may instead be a single
// vertex, as on a sphere that has no edges.
struct Loop {
    std::vector<OrientedEdge> edges;
    int vertex = -1;
};

enum class SurfaceType { Plane, Cylinder, Cone, Sphere, Torus, Spline };

// Analytic surfaces, parametrised as in STEP (R = radial direction at angle u):
//   Plane:    origin + u x + v y
//   Cylinder: origin + radius R(u) + v z
//   Cone:     origin + (radius + v tan(semiAngle)) R(u) + v z
//   Sphere:   origin + radius (cos v R(u) + sin v z),  v in [-pi/2, pi/2]
//   Torus:    origin + (radius + minorRadius cos v) R(u) + minorRadius sin v z
// A Spline surface is the NURBS surface `spline`, with its own parameters and
// its own normal du x dv; the frame and radii are not used.
struct Surface {
    SurfaceType type = SurfaceType::Plane;
    Frame frame;
    double radius = 0.0;
    double minorRadius = 0.0;
    double semiAngle = 0.0;
    std::shared_ptr<const nurbs::Surface> spline;  // Spline only (include cad/nurbs.hpp)
};

struct Face {
    Surface surface;
    // False when the solid's outward normal opposes the surface's own normal
    // (the inside of a bore, for example).
    bool sameSense = true;
    std::vector<Loop> loops;  // outer loop first
    std::string name;
    // For curved faces, the patch of the surface the face covers. Filled in
    // by Body::deriveDomains().
    double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
};

struct Report {
    std::size_t vertices = 0;
    std::size_t edges = 0;
    std::size_t faces = 0;
    std::size_t loops = 0;
    // Separate closed surfaces: more than one for a body in several pieces
    // or with a cavity inside.
    std::size_t shells = 0;
    // Number of handles, from the Euler-Poincare formula
    // V - E + F - (L - F) = 2 (shells - genus); -1 when the counts do not fit.
    int genus = -1;
    std::vector<std::string> problems;

    bool ok() const { return problems.empty(); }
};

class Body {
public:
    std::string name = "part";
    std::vector<Vec3> vertices;
    std::vector<Edge> edges;
    std::vector<Face> faces;

    Vec3 edgePoint(int edge, double t) const;

    // Checks that the body is a closed solid: every edge is used exactly
    // once in each direction, loops are closed, vertices lie on their curves
    // and surfaces, and the Euler-Poincare formula holds.
    Report validate() const;

    // Volume, area, centroid and inertia integrated over the analytic faces
    // (Gauss quadrature of smooth integrands: accurate to rounding error, no
    // tessellation involved).
    MassProperties massProperties() const;

    // Polygon approximation with `segments` steps per full turn; its
    // triangulate() is watertight. Throws std::invalid_argument when
    // segments < 3, and std::runtime_error for a curved face that is not a
    // whole patch (see deriveDomains).
    Solid tessellate(int segments = 48) const;
    // The same polygons face by face, in the order of `faces`: for showing or
    // picking single faces. Neighbouring faces meet point for point.
    std::vector<Solid> tessellateFaces(int segments = 48) const;

    // Rotations, translations and scaling by one factor every way (radii and
    // lengths grow by it, angles stay); throws std::invalid_argument for
    // scaling by different factors, shear or mirroring.
    Body transformed(const Mat4& m) const;
    Body scaled(double factor) const { return transformed(Mat4::scaling({factor, factor, factor})); }
    Body translated(const Vec3& t) const { return transformed(Mat4::translation(t)); }
    Body rotated(const Vec3& axis, double angleRadians) const {
        return transformed(Mat4::rotation(axis, angleRadians));
    }

    // The body split into its shells, each a body of its own. A cavity comes
    // out as a body with negative volume.
    std::vector<Body> shells() const;

    // Recomputes the parameter ranges of curved faces from their loops. The
    // makers and readStep() call this; call it after editing a body by hand.
    // Curved faces must be untrimmed patches: bounded by circles about the
    // surface axis and by meridians, and a spline face by the four sides of
    // its surface. Throws std::invalid_argument otherwise.
    void deriveDomains();
};

// ---- Free-form solids -------------------------------------------------------
//
// A face may lie on a NURBS surface, and an edge on a NURBS curve. Such a face
// is always a whole patch: it covers the surface from its first to its last
// knot both ways, and its loop runs along the four sides. A side shrunk to a
// point (a pole) has no edge; two sides that coincide (a tube closing on
// itself) share one seam edge. Flat faces may be bounded by spline edges.
//
// Spline bodies are validated, measured (volume, area, centroid, inertia by
// Gauss quadrature on the surfaces themselves), meshed, moved and written to
// and read from STEP like any other. The booleans, chamfer, fillet, shell and
// draft work on analytic bodies only and throw std::invalid_argument for a
// body with a spline face or edge.

// True when the body has a face on a NURBS surface or an edge on a NURBS curve.
bool hasSplines(const Body& body);

// Joins patches into a solid. Sides of different patches that coincide over
// their whole length become shared edges, however each is parametrised; with
// `cap` set, every opening that is left and lies in a plane is closed by a
// flat face. The patches may face either way: they are turned so that every
// shell faces outward. Throws std::invalid_argument when the result is not
// closed: a side that meets nothing and cannot be capped, more than two
// patches along one side, or a one-sided surface.
Body sew(const std::vector<nurbs::Surface>& patches, bool cap = true);

// A closed flat NURBS curve pushed along a vector: one spline side face and
// two flat ends named "bottom" and "top".
Body extrude(const nurbs::Curve& profile, const Vec3& along);
// A NURBS curve turned a full turn about an axis it does not cross. Ends on
// the axis become poles, ends off it flat discs; a closed curve gives a ring.
Body revolve(const nurbs::Curve& profile, const Vec3& axisPoint, const Vec3& axisDirection);
// A smooth skin through closed flat NURBS curves, with a flat face at each end.
Body skin(const std::vector<nurbs::Curve>& sections, int degree = 3);

// The same body with every curved analytic face moved onto the NURBS surface
// that represents it exactly; flat faces and all edges stay as they are.
Body toSplines(const Body& body);

// Makers. Positions match the other kernels: boxes, spheres and tori are
// centred on the origin (or `center`); cylinders and cones stand on z = 0.
// All throw std::invalid_argument on bad sizes.
Body makeBox(const Vec3& size, const Vec3& center = {});
Body makeCylinder(double radius, double height);
Body makeCone(double baseRadius, double topRadius, double height);
Body makeSphere(double radius);
Body makeTorus(double majorRadius, double minorRadius);

// Simple closed profile in the XY plane (either winding) extruded from z = 0
// to height, with optional holes strictly inside it.
Body extrude(const std::vector<Vec2>& profile, double height,
             const std::vector<std::vector<Vec2>>& holes = {});

// Profile of straight segments through (radius, z) points, revolved a full
// turn around the Z axis. Horizontal segments become planes, vertical ones
// cylinders and slanted ones cones.
Body revolve(const std::vector<Vec2>& profile);

// Boolean operations on exact geometry. The faces of the result lie on the
// surfaces of the operands: nothing is approximated. Bodies may touch, share
// faces, or miss each other; the result can be empty (no faces), in several
// pieces, or have cavities (see Report::shells).
//
// Supported are bodies whose faces meet in straight lines and circles:
// planes with planes and spheres; planes square or parallel to a cylinder's
// axis, square to or through a cone's or torus's axis; surfaces of
// revolution on a common axis; cylinders with parallel axes. A cut across a
// sphere must be square to or through the sphere's axis, unless the sphere is
// whole, in which case it is turned to suit. Anything else - a slanted cut
// through a cylinder, two crossing bores - would need ellipses or higher
// curves and throws std::runtime_error, as does a result that cannot be
// closed up (bodies touching along a line of tangency, for example).
Body unite(const Body& a, const Body& b);
Body subtract(const Body& a, const Body& b);
Body intersect(const Body& a, const Body& b);
inline Body operator|(const Body& a, const Body& b) { return unite(a, b); }
inline Body operator-(const Body& a, const Body& b) { return subtract(a, b); }
inline Body operator&(const Body& a, const Body& b) { return intersect(a, b); }

// Chamfers and fillets along edges, given as indices into body.edges. A
// chamfer replaces the edge by a flat (or conical) face set back `distance`
// on both sides; a fillet by a round face of `radius`, tangent to both
// sides. Convex edges lose material, concave ones gain it. The new faces are
// named "chamfer" and "fillet" (and "chamfer end" / "fillet end" where a
// blend in a concave edge stops flush with a neighbouring face). Edge
// indices are those of the body passed in; the result numbers its edges
// afresh.
//
// An edge can be blended when it is a straight line between two flat faces,
// or a full circle between planes, cylinders and cones on the circle's own
// axis (the rim of a hole, a boss or a shaft). Any number of chamfers may
// meet at a vertex. Fillets may meet only three at a time, at a convex corner
// where the edges and faces are square to each other; the corner becomes a
// piece of a sphere. Bad indices, seams, smooth edges and sizes too large
// for the edge throw std::invalid_argument; edges of other kinds, and blends
// whose faces would not be planes, cylinders, cones, spheres or tori, throw
// std::runtime_error. The size is not checked against the neighbouring
// faces: a blend wider than a face next to it cuts into whatever is there.
Body chamfer(const Body& body, const std::vector<int>& edges, double distance);
Body fillet(const Body& body, const std::vector<int>& edges, double radius);

// Edges to choose from: all where two faces meet at an angle (seams and
// tangent joins are left out), and those of them around the faces of a name.
std::vector<int> sharpEdges(const Body& body);
std::vector<int> edgesOfFace(const Body& body, const std::string& faceName);

// The body with every face moved along its outward normal: outwards for a
// positive distance, inwards for a negative one. Planes shift, cylinders and
// spheres change radius, cones and tori follow suit; corners stay sharp. The
// topology is kept: each vertex is found again where the moved faces around
// it meet. offsetFaces takes one distance per face.
//
// Throws std::invalid_argument when the distance is too large for the body
// (a radius or an edge would shrink to nothing), and std::runtime_error when
// the moved faces would no longer meet in straight lines and circles, or
// when more than three of them meet at a vertex and no longer share a point.
// A body that folds through itself somewhere else is not detected.
Body offset(const Body& body, double distance);
Body offsetFaces(const Body& body, const std::vector<double>& distances);

// The body hollowed out to walls of `thickness`, open at the faces given as
// indices into body.faces: the body less a copy of itself offset inwards,
// whose faces are named "inside". With no open faces a closed cavity is
// left. Throws as offset does; an open face cannot be tangent to its
// neighbours (the top of a block whose top edges are filleted, say).
Body shell(const Body& body, const std::vector<int>& openFaces, double thickness);

// Draft for moulding: the chosen faces lean by `angle` (radians) so that
// their outward normals turn towards the pull direction - outer walls taper
// in along the pull, holes widen. Each face keeps the line or circle where
// it crosses the neutral plane, the plane through `neutralPoint` square to
// the pull. A negative angle leans them the other way. Flat faces may stand
// at any angle but square to the pull; cylinders and cones must have the
// pull direction as their axis, and become cones. Throws as offset does.
Body draft(const Body& body, const std::vector<int>& faces, const Vec3& pullDirection,
           const Vec3& neutralPoint, double angle);

// Faces to choose from: by name, flat ones whose outward normal is a given
// direction, and the walls that run along a direction (flat faces parallel
// to it, cylinders and cones about it).
std::vector<int> facesNamed(const Body& body, const std::string& name);
std::vector<int> facesFacing(const Body& body, const Vec3& direction);
std::vector<int> facesAlong(const Body& body, const Vec3& direction);

// A solid with flat faces. Each face lists its corners as indices into
// `points`, counter-clockwise seen from outside; every edge must be shared
// by exactly two faces, running opposite ways. Throws std::invalid_argument
// when a face is not flat or the faces do not close up into a valid solid.
Body makePolyhedron(const std::vector<Vec3>& points, const std::vector<std::vector<int>>& faces);

// One section of a loft: a flat polygon given by its corners, a circle, or
// a single point for a loft that ends in a tip.
struct Section {
    std::vector<Vec3> points;
    bool round = false;
    Vec3 centre;
    Vec3 normal{0.0, 0.0, 1.0};
    double radius = 0.0;

    static Section polygon(std::vector<Vec3> corners);
    static Section polygon(const std::vector<Vec2>& corners, double z);  // in the plane at height z
    static Section circle(const Vec3& centre, const Vec3& normal, double radius);
    static Section point(const Vec3& at);
};

// A solid through the sections, in order, with straight sides between each
// section and the next. The first and last sections close it and are named
// "start" and "end"; the other faces are "side".
//
// Polygons must all have the same number of corners and are joined corner to
// corner in the order given (either winding, but the same for all). A side
// whose four corners lie in a plane is one flat face; a twisted one is folded
// along its shorter diagonal into two triangles. Circles must be square to
// one common axis with their centres on it, each beyond the one before; the
// sides are cones and cylinders. Either kind may begin or end in a point.
// Throws std::invalid_argument for sections that do not fit these rules or
// do not make a valid solid, and std::runtime_error for lofts that would
// need other surfaces: circles to polygons, circles off the axis or tilted.
// A loft that passes through itself is not detected.
Body loft(const std::vector<Section>& sections);

// A path for sweeps: straight pieces and arcs, each starting where and in
// the direction the one before ended, so the path has no corners.
class Path {
public:
    struct Piece {
        bool arc = false;
        Vec3 start;
        Vec3 tangent;  // direction at the start
        Vec3 x;        // where the profile's x axis points at the start
        double length = 0.0;
        double radius = 0.0;  // arcs: of the bend
        double angle = 0.0;   // arcs: turned through, radians
        Vec3 toward;          // arcs: from the start towards the centre
    };

    // Starts at a point, heading in a direction. `profileX` says where the x
    // axis of a profile points (its part square to the direction is used);
    // the y axis is direction x profileX. Left out, some square direction is
    // chosen. Along the path the profile turns only as the bends turn it.
    Path(const Vec3& start, const Vec3& direction);
    Path(const Vec3& start, const Vec3& direction, const Vec3& profileX);

    Path& line(double length);
    // Bends through `angle` (radians, less than a full turn) on a circle of
    // `radius`, turning towards the given direction.
    Path& arc(double radius, double angle, const Vec3& toward);

    const std::vector<Piece>& pieces() const { return pieces_; }
    Vec3 end() const { return at_; }
    Vec3 endDirection() const { return way_; }
    double length() const;

private:
    std::vector<Piece> pieces_;
    Vec3 at_;
    Vec3 way_;
    Vec3 x_;
};

// A profile carried along a path: a simple polygon in the plane square to
// the path, with the path through its origin (sweep), or a circle about the
// path (sweepCircle: a rod or, after shell(), a pipe). Straight pieces give
// flat faces or cylinders; bends give planes, cylinders and cones about the
// axis of the bend, or part of a torus. The ends are named "start" and
// "end", the other faces "side"; a path that closes on itself leaves no ends.
// Throws std::invalid_argument when a bend is so tight that the profile
// would reach its axis, and std::runtime_error when the pieces cannot be
// joined. A sweep that passes through itself is not detected.
Body sweep(const std::vector<Vec2>& profile, const Path& path);
Body sweepCircle(double radius, const Path& path);

// STEP (ISO 10303-21) exchange, application protocol 214, millimetres.
// A body in several pieces is written as several solids. Writers throw
// std::runtime_error when the file cannot be written, and for a body with a
// cavity, which this writer cannot express.
std::string stepText(const std::vector<Body>& bodies);
void writeStep(const std::vector<Body>& bodies, const std::string& path);
void writeStep(const Body& body, const std::string& path);

// Reads every MANIFOLD_SOLID_BREP whose faces lie on planes, cylinders,
// cones, spheres or tori and whose edges are lines or circles. Lengths are
// taken as written (no unit conversion). Throws std::runtime_error for
// unreadable files, syntax errors, files without a solid, and geometry
// outside that set (splines, ellipses, trimmed curved faces).
std::vector<Body> parseStep(const std::string& text);
std::vector<Body> readStep(const std::string& path);

}  // namespace cad::brep

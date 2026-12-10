#pragma once

// NURBS curves and surfaces: free-form shapes given by control points,
// weights and knots. With all weights equal they are ordinary B-splines;
// with weights they also describe circles, ellipses, spheres and the other
// analytic shapes exactly.
//
// Knot vectors are clamped: the first and last knot are each repeated
// degree + 1 times, so a curve starts at its first control point and ends at
// its last. A knot inside the range may be repeated up to `degree` times; at
// a knot repeated k times the curve is degree - k times differentiable.
//
// Functions throw std::invalid_argument for data that breaks these rules and
// std::runtime_error when a computation cannot be carried out.

#include <string>
#include <utility>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mat4.hpp"
#include "cad/solid.hpp"
#include "cad/vec3.hpp"

namespace cad::nurbs {

struct Curve {
    int degree = 1;
    std::vector<Vec3> points;     // control points
    std::vector<double> weights;  // one per control point, positive
    std::vector<double> knots;    // points.size() + degree + 1 of them, not decreasing

    // Throws std::invalid_argument when the data does not describe a curve.
    void validate() const;

    double first() const { return knots.front(); }  // parameter range
    double last() const { return knots.back(); }
    bool rational() const;  // weights differ
    bool closed() const;    // ends where it starts

    // Parameters outside the range are taken to its nearer end.
    Vec3 at(double t) const;
    // The point and its derivatives up to `order`: result[k] is the k-th.
    std::vector<Vec3> derivatives(double t, int order) const;
    Vec3 tangent(double t) const;  // unit length
    double curvature(double t) const;
    double length() const;
    double length(double from, double to) const;
    // n + 1 points at evenly spaced parameters.
    std::vector<Vec3> sample(int n) const;
    // Parameter of the point of the curve nearest to p.
    double closestParameter(const Vec3& p) const;

    // The same curve with more control points: a knot inserted `times` times,
    // or every knot of a list. Throws when a knot would be repeated more
    // than `degree` times or lies outside the open parameter range.
    Curve withKnot(double t, int times = 1) const;
    Curve refined(const std::vector<double>& newKnots) const;
    // The same curve at a higher degree.
    Curve elevated(int times = 1) const;
    // The reverse of withKnot: the curve with a knot taken out `times` times.
    // Only a knot the curve does not need can go: throws std::runtime_error
    // when the curve would move by more than `tolerance`.
    Curve withoutKnot(double t, int times = 1, double tolerance = 1e-9) const;
    // The curve with every knot taken out that can go without moving the
    // curve by more than `tolerance` at each step: fewer control points for
    // the same shape, or with a looser tolerance for nearly the same shape.
    Curve simplified(double tolerance = 1e-9) const;
    // The two parts before and after a parameter strictly inside the range.
    std::pair<Curve, Curve> split(double t) const;
    // The Bezier pieces between the knots.
    std::vector<Curve> bezierPieces() const;
    // The same points run through backwards, over the same parameter range.
    Curve reversed() const;
    // The same shape over another parameter range.
    Curve reparametrised(double first, double last) const;
    // Any affine map: unlike the analytic bodies, a NURBS may be scaled
    // unevenly or sheared.
    Curve transformed(const Mat4& m) const;
};

// A curve from its data; weights left out are all 1. Validates.
Curve makeCurve(int degree, std::vector<Vec3> points, std::vector<double> knots,
                std::vector<double> weights = {});
// A curve from knots that need not be clamped, as periodic splines from
// other systems are given: any knot vector that does not decrease. The
// result is the same curve over the same parameters (from knot `degree` to
// knot `points.size()`), with clamped knots and other control points.
Curve fromUnclamped(int degree, std::vector<Vec3> points, std::vector<double> knots,
                    std::vector<double> weights = {});
// A Bezier curve: degree points.size() - 1, parameter 0..1.
Curve bezier(std::vector<Vec3> points, std::vector<double> weights = {});
// A B-spline with evenly spaced knots, parameter 0..1.
Curve uniform(int degree, std::vector<Vec3> points);
Curve line(const Vec3& from, const Vec3& to);
// centre + cos(a) x + sin(a) y for a from `from` to `to` (radians, at most a
// full turn): an arc of a circle when x and y are square and equally long,
// of an ellipse otherwise. Exact; parameter 0..1, not proportional to angle.
Curve arc(const Vec3& centre, const Vec3& x, const Vec3& y, double from, double to);
Curve circle(const Vec3& centre, const Vec3& normal, double radius);
// The smooth curve of the given degree through all the points, in order.
// Consecutive points must differ.
Curve interpolate(const std::vector<Vec3>& points, int degree = 3);
// The curve with `count` control points that starts at the first point, ends
// at the last and otherwise lies as close to the points as it can (least
// squares). Fewer control points give a smoother, less faithful curve.
Curve approximate(const std::vector<Vec3>& points, int degree, int count);
// The curve of an edge of a B-Rep body, exactly.
Curve fromEdge(const brep::Body& body, int edge);
// Copies of the curves, brought to one degree, the parameter range 0..1 and
// one knot vector, as lofting and ruling need.
std::vector<Curve> compatible(const std::vector<Curve>& curves);

// A point of a surface with its first and second derivatives.
struct SurfacePoint {
    Vec3 p;
    Vec3 du, dv;
    Vec3 duu, duv, dvv;

    Vec3 normal() const { return cross(du, dv).normalized(); }
    // Product and mean of the two principal curvatures. The sign of the
    // mean follows the normal: negative where the surface bends away from it.
    double gaussianCurvature() const;
    double meanCurvature() const;
};

struct Surface {
    int degreeU = 1;
    int degreeV = 1;
    int countU = 0;  // control points along u and along v
    int countV = 0;
    std::vector<Vec3> points;  // countU * countV, the point (i, j) at i * countV + j
    std::vector<double> weights;
    std::vector<double> knotsU;
    std::vector<double> knotsV;

    void validate() const;

    const Vec3& point(int i, int j) const {
        return points[static_cast<std::size_t>(i * countV + j)];
    }
    double weight(int i, int j) const { return weights[static_cast<std::size_t>(i * countV + j)]; }
    double firstU() const { return knotsU.front(); }
    double lastU() const { return knotsU.back(); }
    double firstV() const { return knotsV.front(); }
    double lastV() const { return knotsV.back(); }
    bool rational() const;

    Vec3 at(double u, double v) const;
    SurfacePoint evaluate(double u, double v) const;
    Vec3 normal(double u, double v) const;  // along du x dv, unit length
    double area() const;
    // Parameters (u, v) of the point of the surface nearest to p.
    std::pair<double, double> closestParameters(const Vec3& p) const;

    // The curve on the surface at a fixed u (running along v), or a fixed v.
    Curve isoU(double u) const;
    Curve isoV(double v) const;

    // The same surface with more control points or a higher degree.
    Surface withKnotU(double u, int times = 1) const;
    Surface withKnotV(double v, int times = 1) const;
    Surface elevatedU(int times = 1) const;
    Surface elevatedV(int times = 1) const;
    // Every knot of a list put in along u or along v.
    Surface refinedU(const std::vector<double>& newKnots) const;
    Surface refinedV(const std::vector<double>& newKnots) const;
    // The reverse: a knot taken out `times` times. Throws std::runtime_error
    // when the surface would move by more than `tolerance`.
    Surface withoutKnotU(double u, int times = 1, double tolerance = 1e-9) const;
    Surface withoutKnotV(double v, int times = 1, double tolerance = 1e-9) const;
    // The surface with every knot taken out that can go without moving it by
    // more than `tolerance` at each step.
    Surface simplified(double tolerance = 1e-9) const;

    // The two parts on either side of a parameter strictly inside the range.
    // Each keeps its parameters: s.splitU(u).second starts at u.
    std::pair<Surface, Surface> splitU(double u) const;
    std::pair<Surface, Surface> splitV(double v) const;
    // The part over u0..u1 by v0..v1, which must lie within the range.
    Surface patch(double u0, double u1, double v0, double v1) const;
    // The Bezier patches between the knots: spansU() * spansV() of them, the
    // one over the i-th stretch of u and the j-th of v at i * spansV() + j.
    std::vector<Surface> bezierPatches() const;
    int spansU() const;  // stretches between distinct knots
    int spansV() const;

    // One direction run through backwards over the same parameter range:
    // the same shape with the normal turned round.
    Surface reversedU() const;
    Surface reversedV() const;
    // The same shape over other parameter ranges.
    Surface reparametrised(double firstU, double lastU, double firstV, double lastV) const;
    // u and v exchanged: the same shape with the normal turned round.
    Surface transposed() const;
    Surface transformed(const Mat4& m) const;

    // Triangles over the surface: each stretch between two knots is cut into
    // `perSpanU` by `perSpanV` cells. Edges of the patch that coincide (the
    // seam of a surface of revolution) or shrink to a point (the poles of a
    // sphere) are welded, so a closed surface gives a watertight mesh.
    TriMesh tessellate(int perSpanU = 8, int perSpanV = 8) const;
};

// A surface from its data; weights left out are all 1. Validates.
Surface makeSurface(int degreeU, int degreeV, int countU, int countV, std::vector<Vec3> points,
                    std::vector<double> knotsU, std::vector<double> knotsV,
                    std::vector<double> weights = {});
// The same for a surface whose knots are not clamped along u, v or both.
Surface fromUnclamped(int degreeU, int degreeV, int countU, int countV, std::vector<Vec3> points,
                      std::vector<double> knotsU, std::vector<double> knotsV,
                      std::vector<double> weights = {});
// A Bezier patch from a grid of control points, grid[i][j] along u and v.
Surface bezierPatch(const std::vector<std::vector<Vec3>>& grid);
// The flat or twisted patch between four corners.
Surface bilinear(const Vec3& p00, const Vec3& p10, const Vec3& p01, const Vec3& p11);
// The curve (along u) pushed along a vector (v).
Surface extrude(const Curve& curve, const Vec3& along);
// The curve (along v) turned about an axis by `angle` radians (u), at most a
// full turn. Exact. The normal points away from the axis where the curve
// runs along the axis direction.
Surface revolve(const Curve& curve, const Vec3& axisPoint, const Vec3& axisDirection,
                double angle = 2.0 * kPi);
// Straight lines from each point of one curve (v = 0) to the other (v = 1).
Surface ruled(const Curve& a, const Curve& b);
// The smooth surface through the curves (each along u), in order, of the
// given degree across them (lowered when there are too few curves).
Surface loft(const std::vector<Curve>& curves, int degree = 3);
// The smooth surface through a grid of points, grid[i][j] along u and v.
Surface interpolate(const std::vector<std::vector<Vec3>>& grid, int degreeU = 3, int degreeV = 3);
// The same as patches side by side along v: each is smooth, and they meet
// exactly along the given columns of the grid (grid[i][crease] for every i),
// where the whole may have a crease. The columns are inner ones, in rising order.
std::vector<Surface> interpolateCreased(const std::vector<std::vector<Vec3>>& grid, const std::vector<int>& creases,
                                        int degreeU = 3, int degreeV = 3);
Surface sphere(const Vec3& centre, double radius);
Surface cylinder(const Vec3& base, const Vec3& axis, double radius, double height);
Surface torus(const Vec3& centre, const Vec3& axis, double majorRadius, double minorRadius);
// The patch u0..u1 by v0..v1 of an analytic B-Rep surface, exactly, or the
// patch a curved face of a body covers. The shape and the normal agree with
// the analytic surface; the parameters do not (they run from 0 to 1).
Surface fromSurface(const brep::Surface& surface, double u0, double u1, double v0, double v1);
Surface fromFace(const brep::Body& body, int face);

// Where two shapes meet. Found by cutting the shapes into ever smaller
// pieces whose control points are apart or not, then refining; a meeting
// counts when the shapes come within about 1e-8 of their size. Results are
// in order along the (first) curve. Shapes that run along each other for a
// stretch, instead of meeting at separate points, give std::runtime_error.
struct CurveCurveHit {
    double a = 0.0;  // parameter on the first curve
    double b = 0.0;  // and on the second
    Vec3 point;
};
struct CurveSurfaceHit {
    double t = 0.0;  // parameter on the curve
    double u = 0.0;  // parameters on the surface
    double v = 0.0;
    Vec3 point;
};
std::vector<CurveCurveHit> intersect(const Curve& a, const Curve& b);
std::vector<CurveSurfaceHit> intersect(const Curve& curve, const Surface& surface);
// Parameters at which a curve passes through or touches a plane.
std::vector<double> intersectPlane(const Curve& curve, const Vec3& point, const Vec3& normal);

// A curve on a surface, as an intersection leaves it: points in order, each
// with its parameters on the surface. Every point lies on the surface and on
// what cut it; the straight line between two neighbours stays within the
// tolerance of the true curve.
struct Section {
    std::vector<Vec3> points;
    std::vector<std::pair<double, double>> uv;  // (u, v) of each point
    bool closed = false;                        // the last point joins the first

    double length() const;
    // The smooth curve through the points (closed when the section is).
    Curve curve(int degree = 3) const;
};
struct SectionOptions {
    // How far the lines between the points may stray from the true curve;
    // 0 means a millionth of the size of the surface.
    double tolerance = 0.0;
    // The search looks at this many cells along each stretch between knots:
    // a loop or a wiggle smaller than a cell can be missed.
    int cellsPerSpan = 16;
};
// The curves along which a plane cuts a surface. A curve runs so that the
// side the plane's normal points to lies on its left, seen from the tip of
// the surface's normal. Pieces that meet at a seam or a pole of the surface
// come back joined. Where the surface only touches the plane there is no
// curve; where the cut crosses itself (a plane through a saddle point) it
// comes back as separate pieces that touch. A surface that lies in the plane
// over a stretch gives std::runtime_error.
std::vector<Section> intersectPlane(const Surface& surface, const Vec3& point, const Vec3& normal,
                                    const SectionOptions& options = {});

// A curve along which two surfaces meet: points in order, each with its
// parameters on both surfaces. Every point lies on both; the straight line
// between two neighbours stays within the tolerance of the true curve.
struct IntersectionCurve {
    std::vector<Vec3> points;
    std::vector<std::pair<double, double>> uvA;  // (u, v) on the first surface
    std::vector<std::pair<double, double>> uvB;  // and on the second
    bool closed = false;

    double length() const;
    Curve curve(int degree = 3) const;
};
// The curves along which two surfaces cut through each other. A curve ends
// where it leaves one of the surfaces, or is closed. It runs along
// (normal of a) x (normal of b). Pieces that meet at a seam of a surface
// come back joined. `cellsPerSpan` is the fineness of the search on the
// first surface: a loop smaller than one of its cells can be missed. Where
// the surfaces only touch there is no curve, or pieces of one; where they
// lie on each other along a curve of the search or over a stretch,
// std::runtime_error.
std::vector<IntersectionCurve> intersect(const Surface& a, const Surface& b,
                                         const SectionOptions& options = {});

// ---- surfaces through a network of curves

struct NetworkOptions {
    // How far apart two curves may be where they are meant to cross;
    // 0 stands for a millionth of the size of the network.
    double tolerance = 0.0;
    // Curves that do not reach the crossings at the same parameters are
    // drawn again: through this many points between neighbouring crossings,
    // then twice as many, until the new curves keep within `fit` of the
    // old ones (0 stands for a hundred-thousandth of the size) or there
    // are 256 points between crossings.
    int samples = 8;
    double fit = 0.0;
};

struct CurveNetwork {
    Surface surface;             // parameters 0..1 both ways
    std::vector<double> guideU;  // guide l is surface.isoU(guideU[l])
    std::vector<double> profileV;  // profile k is surface.isoV(profileV[k])
};

// The surface through two families of curves that cross each other
// (Gordon's): every profile meets every guide, the profiles in the order
// the guides are given and the other way round. The surface ends at the
// outer curves. Curves that are not rational and reach the crossings at
// the same share of their parameters lie in the surface exactly; any others
// are first drawn again as cubic splines through points of them, which the
// surface then holds exactly and the originals as closely as that fit.
// std::runtime_error when two curves do not meet or meet out of order.
CurveNetwork gordonNetwork(const std::vector<Curve>& profiles, const std::vector<Curve>& guides,
                           const NetworkOptions& options = {});
Surface gordon(const std::vector<Curve>& profiles, const std::vector<Curve>& guides,
               const NetworkOptions& options = {});
// The patch between four curves that meet at four corners (Coons's,
// blended linearly): bottom and top run along u, left and right along v.
// A curve given the other way round is turned.
Surface coons(const Curve& bottom, const Curve& top, const Curve& left, const Curve& right,
              const NetworkOptions& options = {});

// ---- offsets and extensions

struct OffsetOptions {
    // How far the result may be from the true offset; 0 stands for a
    // millionth of the size.
    double tolerance = 0.0;
};

// The surface at a constant distance along the normal (du x dv): a cubic
// spline over the same parameters, fitted to the true offset within the
// tolerance. std::runtime_error when the distance is more than the surface
// curves towards that side (the offset would fold), or when the surface has
// a crease that no fit can follow.
Surface offset(const Surface& surface, double distance, const OffsetOptions& options = {});
// The same for a curve in a plane with the given normal: positive distances
// go to the right of the direction of travel seen from the tip of the
// normal, which is outwards for a circle that runs anticlockwise.
Curve offset(const Curve& curve, double distance, const Vec3& planeNormal, const OffsetOptions& options = {});

// How a curve or surface goes on past its end: as the polynomial (or
// rational) piece it ends with, which keeps every derivative and keeps an
// arc on its circle, or straight on in the direction it ends with.
enum class Extension { Natural, Tangent };
enum class SurfaceEdge { FirstU, LastU, FirstV, LastV };

// The curve made longer at its end (or its start) by about `length`: the
// parameter range grows by `length` over the speed at that end, exactly
// `length` for a straight piece. The old part keeps its shape and
// parameters.
Curve extend(const Curve& curve, double length, bool atEnd = true, Extension mode = Extension::Natural);
// The surface made wider across one of its four edges, by about `length`
// at the average speed across that edge.
Surface extend(const Surface& surface, SurfaceEdge edge, double length, Extension mode = Extension::Natural);

// ---- trimmed surfaces

// A line drawn on a surface, as the parameters (u, v) of its points.
using UvPath = std::vector<std::pair<double, double>>;

// Part of a surface: what lies inside the outer loop and outside the holes.
// The loops are closed lines of straight pieces in the parameters (the last
// point joins the first); which way round they run does not matter.
struct TrimmedSurface {
    Surface surface;
    UvPath outer;
    std::vector<UvPath> holes;

    bool contains(double u, double v) const;
    // The points of a loop in space: 0 for the outer one, then the holes.
    std::vector<Vec3> outline(int loop = 0) const;
    // By integrating over triangles in the parameters; as good as the loops
    // follow the true boundary.
    double area() const;
    // Triangles that fill the piece and keep to its loops, with at least
    // this many along every span of the surface.
    TriMesh tessellate(int perSpanU = 8, int perSpanV = 8) const;    // The same piece of the surface after an affine transformation.
    TrimmedSurface transformed(const Mat4& m) const;
};

// Divides a surface along cuts drawn on it. A cut is either closed (its
// last point is its first) or runs from the border of the parameters to the
// border; the cuts must not cross each other. Gives every piece: with no
// cuts, the whole surface as one. On a closed surface the seam is a border,
// so a piece that lies over the seam comes as two.
// std::runtime_error for a cut that ends inside the surface.
std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<UvPath>& cuts);

// The same along the curves of an intersection (`first` says whether the
// surface was the first or the second of the two that were intersected) or
// along plane sections. Curves that end inside the surface, which do not
// divide it, are left out.
std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<IntersectionCurve>& curves,
                                  bool first = true);
std::vector<TrimmedSurface> split(const Surface& surface, const std::vector<Section>& sections);

// The curves as lines in the parameters of the surface, broken where they
// go over a seam.
std::vector<UvPath> cutsOf(const Surface& surface, const std::vector<IntersectionCurve>& curves,
                           bool first = true);
std::vector<UvPath> cutsOf(const Surface& surface, const std::vector<Section>& sections);

// The whole of a surface as a trimmed surface: its outer loop is the border
// of the parameters.
TrimmedSurface trimmed(const Surface& surface);

// ---- shells

// How the faces of a shell hang together: the edges they share and the
// points where edges end.
struct ShellEdge {
    int start = 0;  // vertices
    int end = 0;
    std::vector<Vec3> points;  // along the edge, from start to end
};
struct ShellLoop {
    // Edges in the order the face goes round them (with the inside on the
    // left, seen against the normal of its surface), and whether along the edge.
    std::vector<std::pair<int, bool>> edges;
};
struct ShellTopology {
    std::vector<Vec3> vertices;
    std::vector<ShellEdge> edges;
    std::vector<std::vector<ShellLoop>> faces;  // for each face its loops, the outer one first
};

// Trimmed surfaces joined along their edges. Made by sew.
struct Shell {
    std::vector<TrimmedSurface> faces;  // their loops refined so that neighbours share points
    std::vector<char> reversed;         // per face: its outside is against its normal (du x dv)
    double tolerance = 0.0;             // points this close were taken for one
    int openEdges = 0;                  // stretches of the loops that do not lie on exactly one other

    bool closed() const { return openEdges == 0; }
    double area() const;
    // What a closed shell holds, by integrating over its faces: as good as
    // their loops follow the true edges. std::runtime_error when open.
    double volume() const;
    // One mesh of all the faces, in one piece along the shared edges, the
    // triangles turned outwards; watertight when the shell is closed.
    TriMesh tessellate(int perSpanU = 8, int perSpanV = 8) const;
    // Its vertices, edges and loops. An edge two faces share is one edge,
    // gone along by one and against by the other; the seam of a closed
    // surface is one edge its face uses both ways. An edge of a surface
    // that shrinks to a point (the pole of a sphere) is no edge at all.
    ShellTopology topology() const;
    // Whether a point is inside a closed shell (not in a cavity of it).
    // Judged on a mesh of the shell: unsure within a mesh sag of the faces.
    bool contains(const Vec3& point) const;
    // The pieces that hang together, each a shell: separate bodies have a
    // positive volume, cavities a negative one.
    std::vector<Shell> parts() const;
    // The centre of gravity of what a closed shell holds.
    Vec3 centroid() const;
    // The lowest and the highest corner of a box around it (from a mesh of
    // the faces: a curved face may reach a mesh sag further).
    std::pair<Vec3, Vec3> bounds() const;
    // The shell moved, turned, scaled or mirrored. Mirroring turns every
    // face over, so that the outside stays outside.
    Shell transformed(const Mat4& m) const;
    Shell translated(const Vec3& by) const { return transformed(Mat4::translation(by)); }
    // Turned about the axis through `point`, by an angle in radians.
    Shell rotated(const Vec3& point, const Vec3& axis, double angle) const {
        return transformed(Mat4::translation(point) * Mat4::rotation(axis, angle) * Mat4::translation(point * -1.0));
    }
    Shell scaled(double factor) const { return transformed(Mat4::scaling({factor, factor, factor})); }
    // Its image in the plane dot(normal, p) == w.
    Shell mirrored(const Vec3& normal, double w = 0.0) const { return transformed(Mat4::reflection(normal, w)); }
};

// One half and its mirror image in the plane dot(normal, p) == w as one
// shell. The half may be open (its edges in the plane meet their images)
// or closed (its faces in the plane, which would end up inside, are left
// out). The half must lie on one side of the plane.
Shell symmetric(const Shell& half, const Vec3& normal, double w = 0.0);

// Joins faces whose edges lie on each other within the tolerance (0 stands
// for a ten-thousandth of the size): gives the loops of every face the
// points its neighbours have along the shared edges, and turns the faces so
// that they agree about which side is out; out is the side that makes the
// volume positive when the shell is closed. Faces that do not touch any
// other are kept as they are; `openEdges` tells whether anything is left open.
// With `refine` false the loops are taken to follow their edges already (as
// those read from a file, whose faces carry the same points along the edges
// they share): no points are added along them but the neighbours' that lie
// on them.
Shell sew(std::vector<TrimmedSurface> faces, double tolerance = 0.0, bool refine = true);

// The flat face inside a closed outline of points in one plane (the last
// point need not repeat the first): a plate with the outline as its loop.
TrimmedSurface flat(const std::vector<Vec3>& outline);
// Points along a curve, from its first to its last, with chords that stay
// within `sag` of it.
std::vector<Vec3> polyline(const Curve& curve, double sag);
// The solid a closed curve in a plane sweeps when pushed along a vector
// (not in that plane): the wall and a flat face on either end.
Shell prism(const Curve& outline, const Vec3& along);

// What two closed shells make together: everything either holds, what both
// hold, or what the first holds and the second does not. The faces of each
// are cut along where they pass through the other; the pieces on the right
// side are sewn into a new shell, whose outside is out (the walls of a
// cavity face inwards). Empty (no faces) when nothing is left.
// For shells in general position: faces that lie on each other, or that
// only touch, are not handled (see the limits of intersect).
enum class BooleanOp { Union, Intersection, Difference };
Shell boolean(const Shell& a, const Shell& b, BooleanOp op, const SectionOptions& options = {});
inline Shell unite(const Shell& a, const Shell& b) { return boolean(a, b, BooleanOp::Union); }
inline Shell common(const Shell& a, const Shell& b) { return boolean(a, b, BooleanOp::Intersection); }
inline Shell subtract(const Shell& a, const Shell& b) { return boolean(a, b, BooleanOp::Difference); }
// A shell with what another holds of it taken out, and the part taken out:
// subtract and common in one go, for the work of one. The piece keeps the
// outer faces it had, flush with what is left.
struct Carved {
    Shell rest;   // a without b
    Shell piece;  // a within b
};
Carved carve(const Shell& a, const Shell& b, const SectionOptions& options = {});

// A closed shell with edges rounded: for each point given, the edge nearest
// to it is replaced by the surface a ball of the given radius sweeps out
// rolling along it, touching the two faces that met there. An edge that
// sticks out loses material, one in a corner gains it. For now only an edge
// that runs all the way round between the same two faces (the rim of a hole
// or of a boss, the edge round a window), with room on both faces for the
// ball; anything else is refused.
Shell rounded(const Shell& shell, const std::vector<Vec3>& near, double radius);

// ---- assemblies

// A part: a shell under a name, with the colour it is shown in (red, green
// and blue, each from 0 to 1).
struct Part {
    std::string name;
    Shell shell;
    Vec3 colour{0.7, 0.7, 0.7};
};
// A part set down somewhere: moved, turned, and also scaled or mirrored
// (the right-hand part as the image of the left-hand one).
struct Instance {
    std::string name;
    int part = 0;
    Mat4 placement;
};
struct Interference {
    int one = 0, other = 0;  // instances
    double volume = 0.0;     // of what both hold
};
struct Assembly {
    std::string name = "assembly";
    std::vector<Part> parts;
    std::vector<Instance> instances;

    // A new part; says which number it has. Nothing is shown until it is placed.
    int add(const std::string& partName, const Shell& shell, const Vec3& colour = {0.7, 0.7, 0.7});
    // The part set down once more; says which instance. Without a name it
    // is called after its part ("wheel", "wheel 2", ...).
    int place(int part, const Mat4& placement = Mat4::identity(), const std::string& instanceName = {});
    // The shell of an instance where it stands.
    Shell placed(int instance) const;

    double area() const;
    // What the instances hold, added up (parts that run into each other
    // count twice), and the centre of gravity of that. Closed parts only.
    double volume() const;
    Vec3 centroid() const;
    std::pair<Vec3, Vec3> bounds() const;
    // All the instances as one mesh, each watertight by itself.
    TriMesh tessellate(int perSpanU = 8, int perSpanV = 8) const;
    // The volume two instances both hold: zero when they stay clear of each
    // other. By the boolean of shells, with its limits (parts whose faces
    // lie on each other cannot be judged).
    double interference(int one, int other) const;
    // Every pair that shares more than `least`.
    std::vector<Interference> interferences(double least = 0.0) const;
};

// ---- blends and fillets

struct BlendOptions {
    // How far the blend runs on in the direction it leaves each surface
    // with before turning towards the other: 1 gives an even curve, more a
    // fuller one, less a flatter one.
    double tensionA = 1.0;
    double tensionB = 1.0;
    // How closely the edges are followed; 0 stands for a millionth of the size.
    double tolerance = 0.0;
};

// The surface from an edge of one surface to an edge of another that leaves
// the first and arrives at the second in their tangent planes (a cubic
// across; tangent, not curvature, continuous). Its u runs along the edges,
// from the same end as the first edge; its v from the first surface (0) to
// the second (1). The edges are paired by their share of the parameter,
// the second turned round when its ends lie the other way.
Surface blend(const Surface& a, SurfaceEdge edgeA, const Surface& b, SurfaceEdge edgeB,
              const BlendOptions& options = {});

struct FilletOptions {
    // The ball lies on the side the normal (du x dv) of each surface points
    // to; flipped, on the other side.
    bool flipA = false;
    bool flipB = false;
    // 0 stands for a hundred-thousandth of the size.
    double tolerance = 0.0;
};

struct Fillet {
    // u runs along the fillet; v across it from the first surface (0) to
    // the second (1), along an arc of the ball's radius.
    Surface surface;
    // The lines along which it touches the two surfaces: in space, and as
    // parameters of each, ready to cut the surfaces along (see split).
    std::vector<Vec3> onA, onB;
    UvPath uvA, uvB;
    bool closed = false;
};

// The surfaces a ball of the given radius sweeps out when it rolls along
// touching both surfaces: one for every stretch where it can. Empty when it
// never touches both. The two surfaces themselves are left as they are.
std::vector<Fillet> fillet(const Surface& a, const Surface& b, double radius, const FilletOptions& options = {});

// The same along a line already known to run near where the ball goes (the
// edge two faces meet in): at each place the ball is set down with its
// centre in the plane through `in` across `across` (which points the way
// the places follow each other), starting from a guess of where it touches
// each surface. One surface for the whole line, closed
// if the line is; much quicker than looking for every place the ball fits.
struct FilletSeed {
    Vec3 in, across;
    std::pair<double, double> uvA, uvB;
    // How far from `in` the centre of the ball may come to rest (elsewhere
    // it has found some other place where it fits); 0 for eight radii.
    double within = 0.0;
};
Fillet fillet(const Surface& a, const Surface& b, double radius, const std::vector<FilletSeed>& seeds, bool closed,
              const FilletOptions& options = {});

// STEP (ISO 10303-21) exchange of free-form geometry, application protocol
// 214: curves and surfaces as B_SPLINE_CURVE_WITH_KNOTS and
// B_SPLINE_SURFACE_WITH_KNOTS (with RATIONAL_B_SPLINE_... when weighted) in
// a geometric set. These are bare curves and surfaces, not solids: for
// solids see brep::writeStep.
struct Geometry {
    std::vector<Curve> curves;
    std::vector<Surface> surfaces;
};
std::string stepText(const Geometry& geometry);
void writeStep(const Geometry& geometry, const std::string& path);
// Every B-spline curve and surface of a file, wherever it is used in it
// (also those under the faces and edges of a solid, without their
// trimming). Lengths are taken as written. Throws
// std::runtime_error for unreadable files, for files without any, and for
// splines given without knots (the QUASI_UNIFORM and BEZIER forms).
// Periodic splines, whose knots are not clamped, come back clamped.
// A shell as a B-Rep: when it is closed a solid for each separate body
// (MANIFOLD_SOLID_BREP, or BREP_WITH_VOIDS for one with cavities), a
// surface model (SHELL_BASED_SURFACE_MODEL) when it is open. Every face is
// its B-spline surface with its loops; every edge a spline through its points.
std::string stepText(const Shell& shell);
void writeStep(const Shell& shell, const std::string& path);
// An assembly with its structure: a product for the whole and one for each
// part, every instance an occurrence of its part with its placement, the
// faces in the colour of the part. An instance that is mirrored or scaled
// cannot be said as a placement and is written as a part of its own.
std::string stepText(const Assembly& assembly);
void writeStep(const Assembly& assembly, const std::string& path);
Geometry parseStep(const std::string& text);
Geometry readStep(const std::string& path);

// A whole assembly from a STEP file (AP203, AP214 or AP242, as CAD systems
// write them): the tree of products flattened into parts and instances (a
// part for every solid, an instance wherever the tree puts it, placed by
// the placements on the way down), the colours given to solids or faces,
// lengths in millimetres whatever unit the file uses. Every face becomes the
// exact NURBS patch of its surface (plane, cylinder, cone, sphere, torus,
// B-spline) trimmed by its loops, which follow the edges (lines, circles,
// ellipses, B-spline curves) to within `sag` (millimetres); the faces of a
// solid are sewn into a shell. What cannot be read is left out and said in
// `notes`: other kinds of surface and curve, faceted solids, faces that go
// round a torus the short way or round a closed spline surface.
struct StepImport {
    Assembly assembly;
    int solids = 0;         // read
    int solidsLeftOut = 0;  // none of whose faces could be read
    int openSolids = 0;     // whose faces did not sew into a closed shell
    int faces = 0;          // in the solids read
    int facesLeftOut = 0;
    std::vector<std::string> notes;  // what was left out, and why (the first 200)
};
StepImport importStep(const std::string& path, double sag = 0.01);
StepImport importStepText(const std::string& text, double sag = 0.01);

}  // namespace cad::nurbs

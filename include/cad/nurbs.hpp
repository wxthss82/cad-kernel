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
Geometry parseStep(const std::string& text);
Geometry readStep(const std::string& path);

}  // namespace cad::nurbs

#pragma once

// Surface and curve evaluation shared by the B-Rep source files. Internal:
// not part of the public interface.

#include <memory>
#include <vector>

#include "cad/brep.hpp"

namespace cad::brep::detail {

struct SurfacePoint {
    Vec3 p;
    Vec3 du;  // cross(du, dv) is the surface's own normal, unnormalised
    Vec3 dv;
};

// Cylindrical coordinates of a point in a frame.
struct Local {
    double rr;     // distance from the axis
    double h;      // height along the axis
    double angle;  // about the axis, from frame.x
};

Vec3 circlePoint(const Edge& e, double t);
Vec3 circleTangent(const Edge& e, double t);
SurfacePoint evaluate(const Surface& s, double u, double v);
Local toLocal(const Frame& f, const Vec3& p);
double distanceToSurface(const Surface& s, const Vec3& p);
// The v parameter of a point on a curved surface.
double vParameter(const Surface& s, const Vec3& p);

// ---- spline faces and edges (brep_spline.cpp) ----

// Throws std::invalid_argument naming the operation when the body has a
// spline face or edge.
void requireAnalytic(const Body& body, const char* operation);

// Point and derivative of a spline edge at its own parameter.
Vec3 splinePoint(const Edge& e, double t);
Vec3 splineTangent(const Edge& e, double t);
// The parameters at which a spline edge passes from one polynomial piece to
// the next, from t0 to t1 inclusive.
std::vector<double> splineEdgeBreaks(const Edge& e);
// Points along an edge in the direction the loop takes it, evenly spaced in
// the edge's own parameter: n steps, or n to each polynomial piece of a
// spline edge.
std::vector<Vec3> edgePoints(const Body& body, const OrientedEdge& oe, int n);

SurfacePoint splineEvaluate(const Surface& s, double u, double v);
double splineDistance(const Surface& s, const Vec3& p);
// Distance from a spline surface, positive on the side of its normal, and
// the normal at the nearest point.
double splineSignedDistance(const Surface& s, const Vec3& p, Vec3* normal);
// The parameter range of a spline surface, and its pieces each way.
void splineDomain(const Surface& s, double& u0, double& u1, double& v0, double& v1);
std::vector<double> splineBreaks(const Surface& s, bool alongU);

// The four sides of a spline face: 0 low v (running along u), 1 high u
// (along v), 2 high v, 3 low u.
struct PatchSides;
std::shared_ptr<const PatchSides> sidesOf(const Surface& s);
bool sideCollapsed(const PatchSides& sides, int side);
// Which side an edge of the face's loop lies on, from points along it in
// loop direction (at least five); side is -1 when it lies on none. `rising`
// tells whether the loop takes the side towards larger parameters.
struct Placement {
    int side = -1;
    bool rising = true;
};
Placement placeOnPatch(const PatchSides& sides, const std::vector<Vec3>& along, bool sameSense,
                       double tolerance);
// Parameters along the placed side of points in loop direction.
std::vector<double> sideParameters(const PatchSides& sides, const Placement& where,
                                   const std::vector<Vec3>& points, double tolerance);
double patchScale(const PatchSides& sides);

// Distance from a surface, positive on the side its own normal points to,
// and optionally the direction in which that distance grows.
double signedDistance(const Surface& s, const Vec3& p, Vec3* gradient = nullptr);

// Where a point lies relative to a valid body: 1 inside, 0 on its boundary,
// -1 outside.
int locate(const Body& body, const Vec3& p);

}  // namespace cad::brep::detail

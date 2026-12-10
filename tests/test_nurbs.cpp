// Tests for NURBS curves and surfaces.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <map>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mesh.hpp"
#include "cad/nurbs.hpp"
#include "harness.hpp"

using namespace cad;
using nurbs::Curve;
using nurbs::Surface;

namespace {

#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-9 * std::max(1.0, std::abs(expected)))

const Vec3 kOrigin{0.0, 0.0, 0.0};
const Vec3 kX{1.0, 0.0, 0.0};
const Vec3 kY{0.0, 1.0, 0.0};
const Vec3 kZ{0.0, 0.0, 1.0};

// Largest distance between two curves at the same fractions of their ranges.
double apart(const Curve& a, const Curve& b, int samples = 60) {
    double worst = 0.0;
    for (int i = 0; i <= samples; ++i) {
        const double s = static_cast<double>(i) / samples;
        worst = std::max(worst, (a.at(a.first() + (a.last() - a.first()) * s) -
                                 b.at(b.first() + (b.last() - b.first()) * s)).length());
    }
    return worst;
}

// Largest distance between two surfaces at the same parameters.
double apart(const Surface& a, const Surface& b, int samples = 12) {
    double worst = 0.0;
    for (int i = 0; i <= samples; ++i) {
        for (int j = 0; j <= samples; ++j) {
            const double u = a.firstU() + (a.lastU() - a.firstU()) * i / samples;
            const double v = a.firstV() + (a.lastV() - a.firstV()) * j / samples;
            worst = std::max(worst, (a.at(u, v) - b.at(u, v)).length());
        }
    }
    return worst;
}

// How far a point is from a surface.
double distanceTo(const Surface& s, const Vec3& p) {
    const std::pair<double, double> uv = s.closestParameters(p);
    return (s.at(uv.first, uv.second) - p).length();
}

// A wavy cubic with an uneven knot vector and uneven weights.
Curve wavy() {
    return nurbs::makeCurve(3,
                            {{0, 0, 0}, {1, 2, 0}, {3, 3, 1}, {4, 0, 2}, {6, -1, 1}, {7, 2, 0}, {9, 1, -1}},
                            {0, 0, 0, 0, 0.2, 0.5, 0.75, 1, 1, 1, 1}, {1, 0.8, 1.5, 1, 2, 0.7, 1});
}

}  // namespace

TEST(nurbs_curve_evaluation) {
    // A quadratic Bezier: the parabola through its ends.
    const Curve parabola = nurbs::bezier({{0, 0, 0}, {1, 2, 0}, {2, 0, 0}});
    CHECK_NEAR((parabola.at(0.5) - Vec3{1, 1, 0}).length(), 0.0, 1e-15);
    CHECK_NEAR((parabola.at(0.0) - Vec3{0, 0, 0}).length(), 0.0, 1e-15);
    CHECK_NEAR((parabola.at(1.0) - Vec3{2, 0, 0}).length(), 0.0, 1e-15);
    CHECK_NEAR((parabola.derivatives(0.0, 1)[1] - Vec3{2, 4, 0}).length(), 0.0, 1e-14);
    CHECK_NEAR((parabola.derivatives(0.3, 2)[2] - Vec3{0, -8, 0}).length(), 0.0, 1e-13);
    CHECK(!parabola.rational());
    // Out of range parameters stop at the ends.
    CHECK_NEAR((parabola.at(-3.0) - Vec3{0, 0, 0}).length(), 0.0, 1e-15);
    CHECK_NEAR((parabola.at(7.0) - Vec3{2, 0, 0}).length(), 0.0, 1e-15);

    // Derivatives of a rational curve against differences of its points.
    const Curve c = wavy();
    CHECK(c.rational());
    for (const double t : {0.05, 0.2, 0.37, 0.5, 0.9}) {
        const double h = 1e-5;
        const std::vector<Vec3> d = c.derivatives(t + (t == 0.2 || t == 0.5 ? 1e-3 : 0.0), 3);
        const double at = t + (t == 0.2 || t == 0.5 ? 1e-3 : 0.0);
        const Vec3 first = (c.at(at + h) - c.at(at - h)) / (2.0 * h);
        const Vec3 second = (c.at(at + h) - c.at(at) * 2.0 + c.at(at - h)) / (h * h);
        CHECK_NEAR((d[1] - first).length(), 0.0, 1e-6);
        CHECK_NEAR((d[2] - second).length(), 0.0, 1e-3);
        CHECK(d.size() == 4);
    }
    // The curve stays inside the hull of its control points, here a box.
    for (const Vec3& p : c.sample(100)) {
        CHECK(p.x >= -1e-12 && p.x <= 9.0 + 1e-12 && p.y >= -1.0 - 1e-12 && p.y <= 3.0 + 1e-12);
    }
    // A straight line: length, tangent, no curvature.
    const Curve straight = nurbs::line({1, 1, 1}, {4, 5, 1});
    CHECK_REL(straight.length(), 5.0);
    CHECK_NEAR((straight.tangent(0.3) - Vec3{0.6, 0.8, 0.0}).length(), 0.0, 1e-14);
    CHECK_NEAR(straight.curvature(0.3), 0.0, 1e-14);
    CHECK_REL(straight.length(0.2, 0.7), 2.5);
    // Evenly spaced knots.
    const Curve even = nurbs::uniform(2, {{0, 0, 0}, {1, 1, 0}, {2, 0, 0}, {3, 1, 0}, {4, 0, 0}});
    CHECK(even.knots == (std::vector<double>{0, 0, 0, 1.0 / 3.0, 2.0 / 3.0, 1, 1, 1}));
    CHECK(!even.closed());

    // Data that is not a curve.
    CHECK_THROWS(nurbs::makeCurve(3, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 0, 0, 1, 1, 1}));
    CHECK_THROWS(nurbs::makeCurve(2, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 0, 1, 1}));
    CHECK_THROWS(nurbs::makeCurve(2, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 1, 1, 1, 1}));
    CHECK_THROWS(nurbs::makeCurve(2, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 0, 1, 1, 0.5}));
    CHECK_THROWS(nurbs::makeCurve(2, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 0, 1, 1, 1}, {1, -1, 1}));
    CHECK_THROWS(nurbs::makeCurve(2, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {0, 0, 0, 1, 1, 1}, {1, 1}));
    CHECK_THROWS(nurbs::makeCurve(1, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}}, {0, 0, 0.5, 0.5, 1, 1}));
    CHECK_THROWS(nurbs::bezier({{0, 0, 0}}));
}

TEST(nurbs_circles_are_exact) {
    const Vec3 centre{1.0, -2.0, 0.5};
    const Vec3 normal = Vec3{1.0, 2.0, 2.0}.normalized();
    const Curve ring = nurbs::circle(centre, normal, 3.0);
    CHECK(ring.rational());
    CHECK(ring.closed());
    CHECK(ring.degree == 2);
    CHECK(ring.points.size() == 9);
    for (const Vec3& p : ring.sample(200)) {
        CHECK_NEAR((p - centre).length(), 3.0, 1e-13);
        CHECK_NEAR(dot(p - centre, normal), 0.0, 1e-13);
    }
    CHECK_REL(ring.length(), 6.0 * kPi);
    for (const double t : {0.0, 0.1, 0.25, 0.6, 1.0}) CHECK_NEAR(ring.curvature(t), 1.0 / 3.0, 1e-12);

    // Arcs of any extent, starting anywhere.
    for (const double degrees : {30.0, 90.0, 135.0, 200.0, 359.0}) {
        const Curve part = nurbs::arc(centre, kX * 2.0, kY * 2.0, radians(20.0), radians(20.0 + degrees));
        CHECK_REL(part.length(), 2.0 * radians(degrees));
        CHECK_NEAR((part.at(0.0) - (centre + Vec3{std::cos(radians(20.0)), std::sin(radians(20.0)), 0} * 2.0)).length(),
                   0.0, 1e-14);
        for (const Vec3& p : part.sample(50)) CHECK_NEAR((p - centre).length(), 2.0, 1e-13);
    }
    // Unequal axes: an ellipse.
    const Curve oval = nurbs::arc(kOrigin, kX * 5.0, kY * 2.0, 0.0, 2.0 * kPi);
    for (const Vec3& p : oval.sample(200)) {
        CHECK_NEAR(p.x * p.x / 25.0 + p.y * p.y / 4.0, 1.0, 1e-13);
    }
    CHECK_NEAR(oval.curvature(0.0), 5.0 / 4.0, 1e-12);   // a / b^2 at the end of the long axis
    CHECK_NEAR(oval.curvature(0.25), 2.0 / 25.0, 1e-12);  // b / a^2 at the end of the short one
    // Any affine map of a NURBS is the NURBS of the mapped control points.
    const Curve squashed = nurbs::circle(kOrigin, kZ, 1.0).transformed(Mat4::scaling({5.0, 2.0, 1.0}));
    for (const Vec3& p : squashed.sample(100)) {
        CHECK_NEAR(p.x * p.x / 25.0 + p.y * p.y / 4.0, 1.0, 1e-13);
    }

    CHECK_THROWS(nurbs::circle(kOrigin, kZ, 0.0));
    CHECK_THROWS(nurbs::arc(kOrigin, kX, kY, 1.0, 1.0));
    CHECK_THROWS(nurbs::arc(kOrigin, kX, kY, 0.0, 7.0));
    CHECK_THROWS(nurbs::arc(kOrigin, kX, kX * 2.0, 0.0, 1.0));
}

TEST(nurbs_curve_refinement_keeps_the_shape) {
    const Curve c = wavy();
    const double length = c.length();

    // More knots.
    const Curve one = c.withKnot(0.4);
    CHECK(one.points.size() == c.points.size() + 1);
    CHECK_NEAR(apart(c, one), 0.0, 1e-13);
    const Curve repeated = c.withKnot(0.5, 2);  // already there once: now three times
    CHECK(repeated.points.size() == c.points.size() + 2);
    CHECK_NEAR(apart(c, repeated), 0.0, 1e-13);
    // With a knot repeated `degree` times the curve passes through a control point.
    bool through = false;
    for (const Vec3& p : repeated.points) through = through || (p - c.at(0.5)).length() < 1e-13;
    CHECK(through);
    const Curve many = c.refined({0.1, 0.3, 0.3, 0.6, 0.9});
    CHECK(many.points.size() == c.points.size() + 5);
    CHECK_NEAR(apart(c, many), 0.0, 1e-13);
    CHECK_THROWS(c.withKnot(0.5, 3));
    CHECK_THROWS(c.withKnot(0.0));
    CHECK_THROWS(c.withKnot(1.5));

    // A higher degree.
    const Curve higher = c.elevated();
    CHECK(higher.degree == 4);
    CHECK(higher.points.size() == c.points.size() + 4);  // one more for each stretch
    CHECK_NEAR(apart(c, higher), 0.0, 1e-11);
    CHECK_NEAR(apart(c, c.elevated(3)), 0.0, 1e-10);
    CHECK_REL(higher.length(), length);
    const Curve ring = nurbs::circle(kOrigin, kZ, 2.0).elevated();
    for (const Vec3& p : ring.sample(100)) CHECK_NEAR(p.length(), 2.0, 1e-12);

    // Two parts.
    const std::pair<Curve, Curve> halves = c.split(0.37);
    CHECK_REL(halves.first.length() + halves.second.length(), length);
    CHECK_NEAR((halves.first.points.back() - c.at(0.37)).length(), 0.0, 1e-13);
    CHECK_NEAR((halves.second.points.front() - c.at(0.37)).length(), 0.0, 1e-13);
    CHECK_NEAR(halves.first.last(), 0.37, 1e-15);
    for (int i = 0; i <= 20; ++i) {
        const double t = 0.37 * i / 20;
        CHECK_NEAR((halves.first.at(t) - c.at(t)).length(), 0.0, 1e-13);
        const double s = 0.37 + 0.63 * i / 20;
        CHECK_NEAR((halves.second.at(s) - c.at(s)).length(), 0.0, 1e-13);
    }
    // At a knot that is already there.
    const std::pair<Curve, Curve> atKnot = c.split(0.5);
    CHECK_REL(atKnot.first.length(), c.length(0.0, 0.5));
    CHECK_THROWS(c.split(0.0));
    CHECK_THROWS(c.split(1.0));

    // Bezier pieces, one between each two knots.
    const std::vector<Curve> pieces = c.bezierPieces();
    CHECK(pieces.size() == 4);
    double sum = 0.0;
    for (const Curve& piece : pieces) {
        CHECK(piece.points.size() == 4);
        sum += piece.length();
        const double mid = 0.5 * (piece.first() + piece.last());
        CHECK_NEAR((piece.at(mid) - c.at(mid)).length(), 0.0, 1e-13);
    }
    CHECK_REL(sum, length);

    // Backwards, and over another range.
    const Curve back = c.reversed();
    for (int i = 0; i <= 20; ++i) {
        CHECK_NEAR((back.at(i / 20.0) - c.at(1.0 - i / 20.0)).length(), 0.0, 1e-13);
    }
    const Curve moved = c.reparametrised(2.0, 6.0);
    CHECK_NEAR(apart(c, moved), 0.0, 1e-13);
    CHECK_NEAR(moved.first(), 2.0, 0.0);
    CHECK_NEAR(moved.last(), 6.0, 0.0);
    CHECK_THROWS(c.reparametrised(1.0, 1.0));

    // Different curves on common ground.
    const std::vector<Curve> same = nurbs::compatible({c, nurbs::line({0, 0, 5}, {9, 0, 5}),
                                                       nurbs::circle({4, 0, 9}, kZ, 2.0)});
    CHECK(same.size() == 3);
    for (const Curve& s : same) {
        CHECK(s.degree == 3);
        CHECK(s.knots == same[0].knots);
        CHECK(s.points.size() == same[0].points.size());
    }
    CHECK_NEAR(apart(same[0], c), 0.0, 1e-12);
    CHECK_REL(same[1].length(), 9.0);
    CHECK_REL(same[2].length(), 4.0 * kPi);
}

TEST(nurbs_curve_fitting) {
    // Through points.
    const std::vector<Vec3> points{{0, 0, 0}, {1, 2, 0}, {3, 3, 1}, {5, 1, 2}, {6, -1, 2}, {8, 0, 1}, {9, 3, 0}};
    for (const int degree : {1, 2, 3, 5}) {
        const Curve c = nurbs::interpolate(points, degree);
        CHECK(c.degree == degree);
        CHECK(c.points.size() == points.size());
        for (const Vec3& p : points) {
            CHECK_NEAR((c.at(c.closestParameter(p)) - p).length(), 0.0, 1e-9);
        }
    }
    // Too few points for the degree: the degree gives way.
    CHECK(nurbs::interpolate({{0, 0, 0}, {1, 1, 0}}, 3).degree == 1);
    // Unevenly spaced points of a straight line give that line, run through
    // at an even speed.
    const Curve again =
        nurbs::interpolate({{0, 0, 0}, {1, 2, 2}, {1.5, 3, 3}, {4, 8, 8}, {5, 10, 10}}, 3);
    for (int k = 0; k <= 20; ++k) {
        CHECK_NEAR((again.at(k / 20.0) - Vec3{5, 10, 10} * (k / 20.0)).length(), 0.0, 1e-12);
    }
    CHECK_THROWS(nurbs::interpolate({{0, 0, 0}}, 3));
    CHECK_THROWS(nurbs::interpolate({{0, 0, 0}, {1, 0, 0}, {1, 0, 0}, {2, 0, 0}}, 2));
    CHECK_THROWS(nurbs::interpolate({{1, 1, 1}, {1, 1, 1}}, 1));

    // Close to many points with few control points: a noisy quarter circle.
    std::vector<Vec3> noisy;
    for (int i = 0; i <= 60; ++i) {
        const double a = radians(1.5 * i);
        const double r = 10.0 + 0.02 * std::sin(37.0 * i);
        noisy.push_back({r * std::cos(a), r * std::sin(a), 0.0});
    }
    double before = 1e300;
    for (const int controls : {4, 6, 10}) {
        const Curve fit = nurbs::approximate(noisy, 3, controls);
        CHECK(fit.points.size() == static_cast<std::size_t>(controls));
        CHECK_NEAR((fit.at(0.0) - noisy.front()).length(), 0.0, 1e-12);
        CHECK_NEAR((fit.at(1.0) - noisy.back()).length(), 0.0, 1e-12);
        double worst = 0.0;
        for (const Vec3& p : noisy) {
            worst = std::max(worst, (fit.at(fit.closestParameter(p)) - p).length());
        }
        CHECK(worst < 0.06);
        CHECK(worst < before + 1e-3);
        before = worst;
        // Smooth: it stays near the circle the noise was added to.
        for (const Vec3& p : fit.sample(50)) CHECK_NEAR(p.length(), 10.0, 0.05);
    }
    // As many control points as points: interpolation.
    const Curve all = nurbs::approximate(points, 3, static_cast<int>(points.size()));
    for (const Vec3& p : points) CHECK_NEAR((all.at(all.closestParameter(p)) - p).length(), 0.0, 1e-9);
    CHECK_THROWS(nurbs::approximate(points, 3, 3));
    CHECK_THROWS(nurbs::approximate(points, 3, 8));

    // The nearest point of a curve.
    const Curve ring = nurbs::circle(kOrigin, kZ, 2.0);
    for (const double a : {0.3, 1.9, 3.5, 5.8}) {
        const Vec3 away{5.0 * std::cos(a), 5.0 * std::sin(a), 1.0};
        const Vec3 near = ring.at(ring.closestParameter(away));
        CHECK_NEAR((near - Vec3{2.0 * std::cos(a), 2.0 * std::sin(a), 0.0}).length(), 0.0, 1e-9);
    }
    const Curve c = wavy();
    for (const double t : {0.0, 0.13, 0.5, 0.77, 1.0}) {
        CHECK_NEAR(c.closestParameter(c.at(t)), t, 1e-7);
    }
}

TEST(nurbs_surfaces_of_revolution_are_exact) {
    const Vec3 centre{1.0, 2.0, 3.0};
    const Surface ball = nurbs::sphere(centre, 2.0);
    CHECK(ball.rational());
    CHECK(ball.degreeU == 2 && ball.degreeV == 2);
    CHECK(ball.countU == 9 && ball.countV == 5);
    for (int i = 0; i <= 20; ++i) {
        for (int j = 0; j <= 20; ++j) {
            const double u = i / 20.0;
            const double v = j / 20.0;
            CHECK_NEAR((ball.at(u, v) - centre).length(), 2.0, 1e-13);
            if (j == 0 || j == 20) continue;  // no normal at the poles
            // The normal points out.
            CHECK_NEAR((ball.normal(u, v) - (ball.at(u, v) - centre) / 2.0).length(), 0.0, 1e-11);
            const nurbs::SurfacePoint s = ball.evaluate(u, v);
            CHECK_NEAR(s.gaussianCurvature(), 0.25, 1e-10);
            CHECK_NEAR(s.meanCurvature(), -0.5, 1e-10);
        }
    }
    CHECK_REL(ball.area(), 16.0 * kPi);

    const Surface tube = nurbs::cylinder({0, 0, 1}, kX, 1.5, 4.0);
    CHECK_REL(tube.area(), 2.0 * kPi * 1.5 * 4.0);
    for (int i = 0; i <= 10; ++i) {
        const Vec3 p = tube.at(i / 10.0, 0.3);
        CHECK_NEAR(std::hypot(p.y, p.z - 1.0), 1.5, 1e-13);
        CHECK_NEAR(p.x, 1.2, 1e-13);
        const nurbs::SurfacePoint s = tube.evaluate(i / 10.0 * 0.99 + 0.003, 0.3);
        CHECK_NEAR(s.gaussianCurvature(), 0.0, 1e-12);
        CHECK_NEAR(s.meanCurvature(), -1.0 / 3.0, 1e-10);
    }

    const Surface ring = nurbs::torus(kOrigin, kZ, 5.0, 1.0);
    CHECK_REL(ring.area(), 4.0 * kPi * kPi * 5.0);
    for (int i = 0; i <= 12; ++i) {
        for (int j = 0; j <= 12; ++j) {
            const Vec3 p = ring.at(i / 12.0, j / 12.0);
            CHECK_NEAR(std::hypot(std::hypot(p.x, p.y) - 5.0, p.z), 1.0, 1e-13);
        }
    }
    // Curvature where the tube is furthest from and nearest to the axis.
    CHECK_NEAR(ring.evaluate(0.1, 0.0).gaussianCurvature(), 1.0 / 6.0, 1e-10);
    CHECK_NEAR(ring.evaluate(0.1, 0.5).gaussianCurvature(), -1.0 / 4.0, 1e-10);

    // Part of a turn, of any curve: a vase from a spline profile.
    const Curve profile = nurbs::interpolate({{2, 0, 0}, {3, 0, 2}, {1.5, 0, 4}, {2.5, 0, 6}}, 3);
    const Surface vase = nurbs::revolve(profile, kOrigin, kZ, radians(240.0));
    for (int i = 0; i <= 8; ++i) {
        for (int j = 0; j <= 8; ++j) {
            const Vec3 p = vase.at(i / 8.0, j / 8.0);
            const Vec3 q = profile.at(j / 8.0);
            CHECK_NEAR(std::hypot(p.x, p.y), q.x, 1e-13);
            CHECK_NEAR(p.z, q.z, 1e-13);
        }
    }
    CHECK_NEAR((vase.at(1.0, 0.0) - Vec3{2.0 * std::cos(radians(240.0)), 2.0 * std::sin(radians(240.0)), 0}).length(),
               0.0, 1e-13);
    // Pappus: the area is the length of the profile times the path of its centroid;
    // here checked against a full turn being 1.5 times as much.
    CHECK_REL(nurbs::revolve(profile, kOrigin, kZ).area(), 1.5 * vase.area());

    CHECK_THROWS(nurbs::sphere(kOrigin, 0.0));
    CHECK_THROWS(nurbs::torus(kOrigin, kZ, 1.0, 2.0));
    CHECK_THROWS(nurbs::revolve(profile, kOrigin, kZ, 0.0));
    CHECK_THROWS(nurbs::revolve(profile, kOrigin, kOrigin));
}

TEST(nurbs_surface_meshes) {
    // Closed surfaces give closed meshes: seams and poles are welded.
    const Surface ball = nurbs::sphere(kOrigin, 2.0);
    double error = 1.0;
    for (const int cells : {4, 16}) {
        const TriMesh mesh = ball.tessellate(cells, cells);
        const MeshReport report = inspect(mesh);
        CHECK(report.isSolid());
        CHECK(report.genus == 0);
        CHECK(report.components == 1);
        const double volume = massProperties(mesh).volume;
        const double exact = 4.0 / 3.0 * kPi * 8.0;
        CHECK(volume > 0.0);  // facing outwards
        CHECK(volume < exact);
        CHECK(std::abs(volume - exact) < error * exact);
        error = std::abs(volume - exact) / exact;
        for (const Vec3& p : mesh.vertices) CHECK_NEAR(p.length(), 2.0, 1e-13);
    }
    CHECK(error < 0.005);

    const TriMesh ringMesh = nurbs::torus(kOrigin, kZ, 5.0, 1.0).tessellate(12, 12);
    CHECK(inspect(ringMesh).isSolid());
    CHECK(inspect(ringMesh).genus == 1);
    CHECK_NEAR(massProperties(ringMesh).volume, 2.0 * kPi * kPi * 5.0, 0.02 * 2.0 * kPi * kPi * 5.0);

    // An open patch has a rim.
    const Surface sheet = nurbs::bilinear({0, 0, 0}, {2, 0, 0}, {0, 3, 0}, {2, 3, 1});
    const TriMesh sheetMesh = sheet.tessellate(4, 5);
    const MeshReport sheetReport = inspect(sheetMesh);
    CHECK(!sheetReport.isSolid());
    CHECK(sheetReport.boundaryEdges == 18);
    CHECK(sheetMesh.vertices.size() == 30);
    CHECK(sheetMesh.triangles.size() == 40);
    // A cylinder is closed round but open at both ends.
    const MeshReport tubeReport = inspect(nurbs::cylinder(kOrigin, kZ, 1.0, 2.0).tessellate(6, 3));
    CHECK(tubeReport.boundaryEdges == 48);
    CHECK(tubeReport.nonManifoldEdges == 0);
    CHECK(tubeReport.inconsistentEdges == 0);
    // Turned inside out.
    CHECK(massProperties(ball.transposed().tessellate(8, 8)).volume < 0.0);
    // Stretched unevenly: an ellipsoid, still closed, with semi-axes 6, 4 and 2.
    const TriMesh egg = ball.transformed(Mat4::scaling({3.0, 2.0, 1.0})).tessellate(16, 16);
    CHECK(inspect(egg).isSolid());
    CHECK_NEAR(massProperties(egg).volume, 4.0 / 3.0 * kPi * 48.0, 0.005 * 4.0 / 3.0 * kPi * 48.0);
}

TEST(nurbs_surface_refinement_keeps_the_shape) {
    const Curve profile = wavy();
    const Surface s = nurbs::revolve(profile.transformed(Mat4::translation({12.0, 0.0, 0.0})),
                                     kOrigin, kY, radians(150.0));
    const double area = s.area();

    const Surface moreU = s.withKnotU(0.3, 2);
    CHECK(moreU.countU == s.countU + 2);
    CHECK(moreU.countV == s.countV);
    CHECK_NEAR(apart(s, moreU), 0.0, 1e-12);
    const Surface moreV = s.withKnotV(0.6);
    CHECK(moreV.countV == s.countV + 1);
    CHECK_NEAR(apart(s, moreV), 0.0, 1e-12);
    const Surface higherU = s.elevatedU();
    CHECK(higherU.degreeU == 3);
    CHECK_NEAR(apart(s, higherU), 0.0, 1e-10);
    const Surface higherV = s.elevatedV(2);
    CHECK(higherV.degreeV == 5);
    CHECK_NEAR(apart(s, higherV), 0.0, 1e-9);
    CHECK_REL(higherU.area(), area);
    CHECK_THROWS(s.withKnotU(0.0));
    CHECK_THROWS(s.withKnotV(2.0));

    // u and v exchanged.
    const Surface t = s.transposed();
    CHECK(t.countU == s.countV && t.degreeU == s.degreeV);
    CHECK_NEAR((t.at(0.3, 0.8) - s.at(0.8, 0.3)).length(), 0.0, 1e-13);
    CHECK_NEAR((t.normal(0.3, 0.8) + s.normal(0.8, 0.3)).length(), 0.0, 1e-12);
    CHECK_REL(t.area(), area);

    // Curves on the surface.
    const Curve acrossV = s.isoU(0.4);
    const Curve acrossU = s.isoV(0.7);
    CHECK(acrossV.degree == s.degreeV);
    CHECK(acrossU.degree == s.degreeU);
    for (int i = 0; i <= 10; ++i) {
        CHECK_NEAR((acrossV.at(i / 10.0) - s.at(0.4, i / 10.0)).length(), 0.0, 1e-13);
        CHECK_NEAR((acrossU.at(i / 10.0) - s.at(i / 10.0, 0.7)).length(), 0.0, 1e-13);
    }
    // Round the axis every point keeps its distance: the curve is an arc.
    CHECK_NEAR(acrossU.curvature(0.2), acrossU.curvature(0.9), 1e-10);

    // Derivatives against differences.
    const double h = 1e-5;
    const nurbs::SurfacePoint d = s.evaluate(0.37, 0.61);
    CHECK_NEAR((d.du - (s.at(0.37 + h, 0.61) - s.at(0.37 - h, 0.61)) / (2 * h)).length(), 0.0, 1e-6);
    CHECK_NEAR((d.dv - (s.at(0.37, 0.61 + h) - s.at(0.37, 0.61 - h)) / (2 * h)).length(), 0.0, 1e-6);
    CHECK_NEAR((d.duu - (s.at(0.37 + h, 0.61) - s.at(0.37, 0.61) * 2.0 + s.at(0.37 - h, 0.61)) / (h * h)).length(),
               0.0, 1e-2);
    CHECK_NEAR((d.duv - (s.at(0.37 + h, 0.61 + h) - s.at(0.37 + h, 0.61 - h) - s.at(0.37 - h, 0.61 + h) +
                         s.at(0.37 - h, 0.61 - h)) / (4 * h * h)).length(),
               0.0, 1e-2);

    // The nearest point of a surface.
    for (const std::pair<double, double> uv :
         {std::pair<double, double>{0.2, 0.3}, {0.5, 0.5}, {0.85, 0.1}, {0.0, 1.0}}) {
        const nurbs::SurfacePoint on = s.evaluate(uv.first, uv.second);
        CHECK_NEAR(distanceTo(s, on.p), 0.0, 1e-9);
        // A point off the surface along the normal comes back to where it left.
        if (uv.first > 0.0 && uv.first < 1.0) {
            const std::pair<double, double> back = s.closestParameters(on.p + on.normal() * 0.05);
            CHECK_NEAR((s.at(back.first, back.second) - on.p).length(), 0.0, 1e-7);
        }
    }
}

TEST(nurbs_surface_cutting) {
    // Rational, with uneven knots both ways.
    const Surface s = nurbs::revolve(wavy().transformed(Mat4::translation({12.0, 0.0, 0.0})),
                                     kOrigin, kY, radians(150.0));
    const double area = s.area();
    // Largest distance between a part and the whole over the part's range.
    const auto offWhole = [&](const Surface& part) {
        double worst = 0.0;
        for (int i = 0; i <= 8; ++i) {
            for (int j = 0; j <= 8; ++j) {
                const double u = part.firstU() + (part.lastU() - part.firstU()) * i / 8;
                const double v = part.firstV() + (part.lastV() - part.firstV()) * j / 8;
                worst = std::max(worst, (part.at(u, v) - s.at(u, v)).length());
            }
        }
        return worst;
    };

    // Cut in two along u and along v: each part keeps its parameters.
    const std::pair<Surface, Surface> byU = s.splitU(0.4);
    CHECK_NEAR(byU.first.firstU(), 0.0, 0.0);
    CHECK_NEAR(byU.first.lastU(), 0.4, 0.0);
    CHECK_NEAR(byU.second.firstU(), 0.4, 0.0);
    CHECK_NEAR(byU.second.lastU(), 1.0, 0.0);
    CHECK_NEAR(offWhole(byU.first), 0.0, 1e-12);
    CHECK_NEAR(offWhole(byU.second), 0.0, 1e-12);
    CHECK_REL(byU.first.area() + byU.second.area(), area);
    const std::pair<Surface, Surface> byV = s.splitV(0.5);  // at a knot
    CHECK_NEAR(byV.first.lastV(), 0.5, 0.0);
    CHECK_NEAR(offWhole(byV.first), 0.0, 1e-12);
    CHECK_NEAR(offWhole(byV.second), 0.0, 1e-12);
    CHECK_REL(byV.first.area() + byV.second.area(), area);
    // The two parts meet along the curve of the cut.
    const Curve cut = s.isoV(0.5);
    for (int i = 0; i <= 6; ++i) {
        CHECK_NEAR((byV.first.at(i / 6.0, 0.5) - cut.at(i / 6.0)).length(), 0.0, 1e-12);
        CHECK_NEAR((byV.second.at(i / 6.0, 0.5) - cut.at(i / 6.0)).length(), 0.0, 1e-12);
    }
    CHECK_THROWS(s.splitU(0.0));
    CHECK_THROWS(s.splitV(1.0));
    CHECK_THROWS(s.splitU(1.5));

    // A part in the middle, and the parts that touch the border.
    const Surface middle = s.patch(0.1, 0.6, 0.3, 0.9);
    CHECK_NEAR(middle.firstU(), 0.1, 0.0);
    CHECK_NEAR(middle.lastV(), 0.9, 0.0);
    CHECK_NEAR(offWhole(middle), 0.0, 1e-12);
    const Surface whole = s.patch(0.0, 1.0, 0.0, 1.0);
    CHECK(whole.countU == s.countU && whole.countV == s.countV);
    CHECK_NEAR(apart(s, whole), 0.0, 0.0);
    const Surface corner = s.patch(0.0, 0.25, 0.8, 1.0);
    CHECK_NEAR(offWhole(corner), 0.0, 1e-12);
    // Four quarters make the whole.
    double quarters = 0.0;
    for (const double u0 : {0.0, 0.35}) {
        for (const double v0 : {0.0, 0.62}) {
            quarters += s.patch(u0, u0 == 0.0 ? 0.35 : 1.0, v0, v0 == 0.0 ? 0.62 : 1.0).area();
        }
    }
    CHECK_REL(quarters, area);
    CHECK_THROWS(s.patch(0.5, 0.5, 0.0, 1.0));
    CHECK_THROWS(s.patch(0.2, 0.1, 0.0, 1.0));
    CHECK_THROWS(s.patch(0.0, 1.2, 0.0, 1.0));

    // Bezier patches: one for each stretch between knots, no knots inside.
    const std::vector<Surface> patches = s.bezierPatches();
    CHECK(s.spansV() == 4);  // the profile has knots at 0.2, 0.5 and 0.75
    CHECK(s.spansU() >= 2);  // 150 degrees takes more than one arc
    CHECK(static_cast<int>(patches.size()) == s.spansU() * s.spansV());
    double patchArea = 0.0;
    double before = -1.0;
    for (std::size_t k = 0; k < patches.size(); ++k) {
        const Surface& b = patches[k];
        CHECK(b.countU == b.degreeU + 1 && b.countV == b.degreeV + 1);
        CHECK(b.degreeU == s.degreeU && b.degreeV == s.degreeV);
        CHECK(b.spansU() == 1 && b.spansV() == 1);
        CHECK_NEAR(offWhole(b), 0.0, 1e-12);
        patchArea += b.area();
        // In order: v runs fastest.
        if (k % static_cast<std::size_t>(s.spansV()) != 0) CHECK(b.firstV() > before);
        before = b.firstV();
    }
    CHECK_REL(patchArea, area);
    CHECK_NEAR(patches.front().firstU(), 0.0, 0.0);
    CHECK_NEAR(patches.back().lastU(), 1.0, 0.0);
    CHECK_NEAR(patches.back().lastV(), 1.0, 0.0);
    // A surface without inner knots is its own only patch.
    const Surface flat = nurbs::bilinear({0, 0, 0}, {2, 0, 0}, {0, 3, 0}, {2, 3, 1});
    CHECK(flat.bezierPatches().size() == 1);
    CHECK_NEAR(apart(flat, flat.bezierPatches().front()), 0.0, 1e-15);

    // Backwards along u or v: the same points, the normal turned round.
    const Surface backU = s.reversedU();
    const Surface backV = s.reversedV();
    for (const std::pair<double, double> uv :
         {std::pair<double, double>{0.13, 0.27}, {0.5, 0.5}, {0.9, 0.05}, {0.0, 1.0}}) {
        CHECK_NEAR((backU.at(1.0 - uv.first, uv.second) - s.at(uv.first, uv.second)).length(), 0.0, 1e-12);
        CHECK_NEAR((backV.at(uv.first, 1.0 - uv.second) - s.at(uv.first, uv.second)).length(), 0.0, 1e-12);
        CHECK_NEAR((backU.normal(1.0 - uv.first, uv.second) + s.normal(uv.first, uv.second)).length(), 0.0, 1e-10);
        CHECK_NEAR((backV.normal(uv.first, 1.0 - uv.second) + s.normal(uv.first, uv.second)).length(), 0.0, 1e-10);
    }
    CHECK_NEAR(apart(s, backU.reversedU()), 0.0, 1e-13);
    CHECK_NEAR(apart(s, backU.reversedV().reversedU().reversedV()), 0.0, 1e-13);
    CHECK_REL(backV.area(), area);

    // Other parameter ranges for the same shape.
    const Surface moved = s.reparametrised(2.0, 5.0, -1.0, 1.0);
    CHECK_NEAR(moved.firstU(), 2.0, 0.0);
    CHECK_NEAR(moved.lastV(), 1.0, 0.0);
    CHECK_NEAR((moved.at(2.0 + 3.0 * 0.3, -1.0 + 2.0 * 0.8) - s.at(0.3, 0.8)).length(), 0.0, 1e-12);
    CHECK_REL(moved.area(), area);
    CHECK_THROWS(s.reparametrised(1.0, 1.0, 0.0, 1.0));

    // Knots in by the list, and out again.
    const Surface more = s.refinedU({0.3, 0.3, 0.8}).refinedV({0.1, 0.6});
    CHECK(more.countU == s.countU + 3 && more.countV == s.countV + 2);
    CHECK_NEAR(apart(s, more), 0.0, 1e-12);
    const Surface fewer = more.withoutKnotU(0.3, 2).withoutKnotV(0.6);
    CHECK(fewer.countU == s.countU + 1 && fewer.countV == s.countV + 1);
    CHECK_NEAR(apart(s, fewer), 0.0, 1e-9);
    const Surface least = more.simplified();
    CHECK(least.countU == s.countU && least.countV == s.countV);
    CHECK_NEAR(apart(s, least), 0.0, 1e-8);
    CHECK_REL(least.area(), area);
    // A knot the shape needs stays: taking it out is refused and
    // simplifying leaves it.
    CHECK_THROWS(s.withoutKnotV(0.5));
    CHECK_THROWS(s.withoutKnotU(0.37));  // not a knot at all
    const Surface same = s.simplified();
    CHECK(same.countU == s.countU && same.countV == s.countV);
}

TEST(nurbs_surfaces_from_curves_and_points) {
    // Pushed along a vector.
    const Curve c = wavy();
    const Surface wall = nurbs::extrude(c, {0.0, 0.0, 5.0});
    CHECK(wall.degreeU == 3 && wall.degreeV == 1);
    CHECK_NEAR((wall.at(0.3, 0.4) - (c.at(0.3) + Vec3{0, 0, 2})).length(), 0.0, 1e-13);
    CHECK_THROWS(nurbs::extrude(c, kOrigin));
    const Surface drum = nurbs::extrude(nurbs::circle(kOrigin, kZ, 2.0), {0.0, 0.0, 3.0});
    CHECK_REL(drum.area(), 12.0 * kPi);

    // Straight lines between two curves of different kinds.
    const Curve top = nurbs::circle({0, 0, 4}, kZ, 1.0);
    const Curve bottom = nurbs::circle(kOrigin, kZ, 2.0);
    const Surface cone = nurbs::ruled(bottom, top);
    CHECK_REL(cone.area(), kPi * 3.0 * std::sqrt(17.0));  // pi (r1 + r2) slant
    const Surface mixed = nurbs::ruled(nurbs::line({0, 0, 0}, {4, 0, 0}), c.transformed(Mat4::translation({0, 5, 0})));
    CHECK(mixed.degreeU == 3);
    for (int i = 0; i <= 10; ++i) {
        const double u = i / 10.0;
        CHECK_NEAR((mixed.at(u, 0.0) - Vec3{4.0 * u, 0, 0}).length(), 0.0, 1e-12);
        CHECK_NEAR((mixed.at(u, 1.0) - (c.at(u) + Vec3{0, 5, 0})).length(), 0.0, 1e-12);
        // Between them, on the straight line from one to the other (though not
        // half way: the curve's weights pull the parameter along).
        const Vec3 from = mixed.at(u, 0.0);
        const Vec3 to = mixed.at(u, 1.0);
        const Vec3 between = mixed.at(u, 0.5);
        CHECK_NEAR(cross(between - from, to - from).length(), 0.0, 1e-11);
        CHECK(dot(between - from, to - from) > 0.0 && dot(between - to, from - to) > 0.0);
    }

    // A smooth skin through sections: circles of changing size, then a lobed curve.
    std::vector<Curve> sections{nurbs::circle({0, 0, 0}, kZ, 2.0), nurbs::circle({0, 0, 2}, kZ, 1.0),
                                nurbs::circle({0.5, 0, 4}, kZ, 1.5), nurbs::circle({0, 0, 6}, kZ, 2.5)};
    const Surface skin = nurbs::loft(sections);
    CHECK(skin.degreeV == 3);
    CHECK(skin.countV == 4);
    for (const Curve& section : sections) {
        for (const Vec3& p : section.sample(16)) CHECK_NEAR(distanceTo(skin, p), 0.0, 1e-8);
    }
    CHECK_NEAR(apart(skin.isoV(0.0), sections.front()), 0.0, 1e-12);
    CHECK_NEAR(apart(skin.isoV(1.0), sections.back()), 0.0, 1e-12);
    // Closed round, open at the ends: its mesh has two rims.
    const MeshReport skinReport = inspect(skin.tessellate(6, 6));
    CHECK(skinReport.nonManifoldEdges == 0);
    CHECK(skinReport.boundaryEdges == 48);
    // Degree 1 across: the sections joined by straight lines.
    const Surface facets = nurbs::loft(sections, 1);
    CHECK(facets.degreeV == 1);
    CHECK_REL(facets.area(), kPi * (3.0 * std::sqrt(5.0)) +
                                 nurbs::ruled(sections[1], sections[2]).area() +
                                 nurbs::ruled(sections[2], sections[3]).area());
    // Sections of different degree and knots.
    const Surface blendOfKinds = nurbs::loft({nurbs::line({0, 0, 0}, {6, 0, 0}),
                                              c.transformed(Mat4::translation({0, 3, 0})),
                                              nurbs::arc({3, 6, 0}, kX * -3.0, kZ * 3.0, 0.0, kPi)});
    CHECK(blendOfKinds.degreeV == 2);
    for (const Vec3& p : c.transformed(Mat4::translation({0, 3, 0})).sample(12)) {
        CHECK_NEAR(distanceTo(blendOfKinds, p), 0.0, 1e-8);
    }
    CHECK_THROWS(nurbs::loft({c}));
    CHECK_THROWS(nurbs::loft({c, c}));

    // Through a grid of points: a bumpy sheet.
    std::vector<std::vector<Vec3>> grid;
    for (int i = 0; i < 6; ++i) {
        grid.emplace_back();
        for (int j = 0; j < 5; ++j) {
            grid.back().push_back({1.0 * i, 1.5 * j, std::sin(0.9 * i) * std::cos(0.7 * j)});
        }
    }
    const Surface sheet = nurbs::interpolate(grid);
    CHECK(sheet.countU == 6 && sheet.countV == 5);
    CHECK(sheet.degreeU == 3 && sheet.degreeV == 3);
    CHECK(!sheet.rational());
    for (const std::vector<Vec3>& row : grid) {
        for (const Vec3& p : row) CHECK_NEAR(distanceTo(sheet, p), 0.0, 1e-9);
    }
    CHECK_NEAR((sheet.at(0.0, 0.0) - grid[0][0]).length(), 0.0, 1e-13);
    CHECK_NEAR((sheet.at(1.0, 1.0) - grid[5][4]).length(), 0.0, 1e-13);
    // Points of a plane give a plane.
    std::vector<std::vector<Vec3>> flat;
    for (int i = 0; i < 4; ++i) {
        flat.emplace_back();
        for (int j = 0; j < 4; ++j) flat.back().push_back({i * i * 1.0, j * 2.0, i * i + j * 2.0});
    }
    const Surface plane = nurbs::interpolate(flat, 3, 2);
    CHECK_NEAR(plane.evaluate(0.3, 0.6).gaussianCurvature(), 0.0, 1e-10);
    CHECK_REL(plane.area(), 9.0 * 6.0 * std::sqrt(3.0));
    CHECK_THROWS(nurbs::interpolate({{{0, 0, 0}, {1, 0, 0}}, {{0, 1, 0}}}));
    CHECK_THROWS(nurbs::interpolate(std::vector<std::vector<Vec3>>{{{0, 0, 0}, {1, 0, 0}}}));

    // A Bezier patch and its corners.
    const Surface patch = nurbs::bezierPatch({{{0, 0, 0}, {0, 1, 1}, {0, 2, 0}},
                                              {{1, 0, 1}, {1, 1, 3}, {1, 2, 1}},
                                              {{2, 0, 0}, {2, 1, 1}, {2, 2, 0}}});
    CHECK(patch.degreeU == 2 && patch.degreeV == 2);
    CHECK_NEAR((patch.at(1.0, 0.0) - Vec3{2, 0, 0}).length(), 0.0, 1e-15);
    CHECK_NEAR((patch.at(0.5, 0.5) - Vec3{1, 1, 1.25}).length(), 0.0, 1e-14);

    // Data that is not a surface.
    CHECK_THROWS(nurbs::makeSurface(1, 1, 2, 2, {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {0, 0, 1, 1}, {0, 0, 1, 1}));
    CHECK_THROWS(nurbs::makeSurface(1, 1, 2, 2, {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}}, {0, 0, 1, 1},
                                    {0, 1, 1, 1}));
}

TEST(nurbs_from_brep) {
    // Every face of these bodies is curved: the patches add up to the body.
    for (const brep::Body& body : {brep::makeSphere(3.0), brep::makeTorus(5.0, 1.5)}) {
        double area = 0.0;
        for (std::size_t f = 0; f < body.faces.size(); ++f) {
            area += nurbs::fromFace(body, static_cast<int>(f)).area();
        }
        CHECK_REL(area, body.massProperties().surfaceArea);
    }
    // A cone frustum, moved somewhere: its side and its two rims.
    const brep::Body frustum =
        brep::makeCone(3.0, 1.0, 4.0).rotated({1.0, 1.0, 0.0}, 0.7).translated({2.0, -1.0, 5.0});
    double curved = 0.0;
    double flat = 0.0;
    for (std::size_t f = 0; f < frustum.faces.size(); ++f) {
        if (frustum.faces[f].surface.type == brep::SurfaceType::Plane) {
            CHECK_THROWS(nurbs::fromFace(frustum, static_cast<int>(f)));
            flat += 1.0;
        } else {
            const Surface side = nurbs::fromFace(frustum, static_cast<int>(f));
            curved += side.area();
            // The NURBS normal is the analytic surface's own, here outwards.
            const Vec3 axis = frustum.faces[f].surface.frame.z;
            const Vec3 onAxis = frustum.faces[f].surface.frame.origin;
            const nurbs::SurfacePoint s = side.evaluate(0.3, 0.4);
            const Vec3 fromAxis = (s.p - onAxis) - axis * dot(s.p - onAxis, axis);
            CHECK(dot(s.normal(), fromAxis) > 0.0);
        }
    }
    CHECK(flat == 2.0);
    CHECK_REL(curved, kPi * 4.0 * std::sqrt(20.0));
    double rims = 0.0;
    for (std::size_t e = 0; e < frustum.edges.size(); ++e) {
        const Curve edge = nurbs::fromEdge(frustum, static_cast<int>(e));
        if (frustum.edges[e].type == brep::CurveType::Circle) rims += edge.length();
        CHECK_NEAR((edge.at(edge.first()) - frustum.vertices[static_cast<std::size_t>(frustum.edges[e].start)]).length(),
                   0.0, 1e-12);
        CHECK_NEAR((edge.at(edge.last()) - frustum.vertices[static_cast<std::size_t>(frustum.edges[e].end)]).length(),
                   0.0, 1e-12);
    }
    CHECK_REL(rims, 2.0 * kPi * 4.0);

    // A fillet face is a piece of a cylinder or a torus; as a NURBS it still
    // touches both neighbours.
    const brep::Body block = brep::makeBox({10.0, 8.0, 6.0});
    const brep::Body soft = brep::fillet(block, brep::sharpEdges(block), 1.0);
    double total = 0.0;
    for (std::size_t f = 0; f < soft.faces.size(); ++f) {
        if (soft.faces[f].surface.type == brep::SurfaceType::Plane) continue;
        total += nurbs::fromFace(soft, static_cast<int>(f)).area();
    }
    // 12 quarter cylinders of radius 1 and one whole sphere in eight parts.
    CHECK_REL(total, 0.5 * kPi * 4.0 * (8.0 + 6.0 + 4.0) + 4.0 * kPi);

    // Patches of the analytic surfaces, by parameters.
    brep::Surface plane;
    const Surface rectangle = nurbs::fromSurface(plane, -1.0, 2.0, 0.0, 4.0);
    CHECK_REL(rectangle.area(), 12.0);
    CHECK_NEAR((rectangle.normal(0.5, 0.5) - kZ).length(), 0.0, 1e-14);
    brep::Surface ball;
    ball.type = brep::SurfaceType::Sphere;
    ball.radius = 2.0;
    // The cap above 30 degrees of latitude, a third of the way round.
    const Surface cap = nurbs::fromSurface(ball, 0.0, 2.0 * kPi / 3.0, kPi / 6.0, kPi / 2.0);
    CHECK_REL(cap.area(), 2.0 * kPi * 4.0 * 0.5 / 3.0);
    CHECK_THROWS(nurbs::fromSurface(ball, 1.0, 1.0, 0.0, 1.0));
    CHECK_THROWS(nurbs::fromSurface(ball, 0.0, 7.0, 0.0, 1.0));
    CHECK_THROWS(nurbs::fromFace(block, 99));
    CHECK_THROWS(nurbs::fromEdge(block, -1));
}

TEST(nurbs_knot_removal) {
    const Curve c = wavy();
    // Knots put in can be taken out again, and the control points come back.
    const Curve more = c.withKnot(0.4);
    const Curve less = more.withoutKnot(0.4);
    CHECK(less.knots == c.knots);
    for (std::size_t i = 0; i < c.points.size(); ++i) {
        CHECK_NEAR((less.points[i] - c.points[i]).length(), 0.0, 1e-12);
        CHECK_NEAR(less.weights[i], c.weights[i], 1e-12);
    }
    const Curve many = c.refined({0.1, 0.3, 0.3, 0.6, 0.9}).withKnot(0.5);
    CHECK(many.points.size() == c.points.size() + 6);
    const Curve tidy = many.simplified();
    CHECK(tidy.points.size() == c.points.size());
    CHECK(tidy.knots == c.knots);
    CHECK_NEAR(apart(c, tidy), 0.0, 1e-12);
    // Splitting into Bezier pieces and tidying one piece changes nothing.
    CHECK(c.bezierPieces()[1].simplified().points.size() == 4);
    // A knot the curve needs stays; one that is not there cannot go.
    CHECK_THROWS(c.withoutKnot(0.5));
    CHECK_THROWS(c.withoutKnot(0.33));
    CHECK_THROWS(more.withoutKnot(0.4, 2));
    CHECK(c.simplified().points.size() == c.points.size());
    // A straight line raised to a cubic and cut up needs only four control points.
    const Curve straight = nurbs::line({0, 0, 0}, {6, 6, 0}).elevated(2).refined({0.2, 0.2, 0.5, 0.7});
    CHECK(straight.points.size() == 8);
    CHECK(straight.simplified().points.size() == 4);
    CHECK_REL(straight.simplified().length(), 6.0 * std::sqrt(2.0));
    // An interpolated curve through many points of a gentle arc: with a
    // looser tolerance most of its control points can go.
    std::vector<Vec3> dense;
    for (int i = 0; i <= 40; ++i) {
        const double a = radians(2.0 * i);
        dense.push_back({10.0 * std::cos(a), 10.0 * std::sin(a), 0.0});
    }
    const Curve through = nurbs::interpolate(dense, 3);
    const Curve light = through.simplified(1e-3);
    CHECK(light.points.size() < through.points.size() / 2);
    CHECK(through.simplified(1e-12).points.size() > light.points.size());
    for (const Vec3& p : light.sample(80)) CHECK_NEAR(p.length(), 10.0, 0.05);
    CHECK_NEAR((light.at(0.0) - dense.front()).length(), 0.0, 1e-12);
    CHECK_NEAR((light.at(1.0) - dense.back()).length(), 0.0, 1e-12);
}

TEST(nurbs_intersections) {
    const Curve ring = nurbs::circle(kOrigin, kZ, 2.0);

    // A line across a circle.
    const std::vector<nurbs::CurveCurveHit> chord = nurbs::intersect(ring, nurbs::line({-3, 1, 0}, {3, 1, 0}));
    CHECK(chord.size() == 2);
    if (chord.size() == 2) {
        CHECK(chord[0].a < chord[1].a);
        for (const nurbs::CurveCurveHit& h : chord) {
            CHECK_NEAR(std::abs(h.point.x), std::sqrt(3.0), 1e-9);
            CHECK_NEAR(h.point.y, 1.0, 1e-9);
            CHECK_NEAR((ring.at(h.a) - h.point).length(), 0.0, 1e-12);
            CHECK_NEAR((nurbs::line({-3, 1, 0}, {3, 1, 0}).at(h.b) - h.point).length(), 0.0, 1e-8);
        }
    }
    // Circles that cross, touch, and miss.
    CHECK(nurbs::intersect(ring, nurbs::circle({2, 0, 0}, kZ, 2.0)).size() == 2);
    const std::vector<nurbs::CurveCurveHit> kiss = nurbs::intersect(ring, nurbs::circle({4, 0, 0}, kZ, 2.0));
    CHECK(kiss.size() == 1);
    if (!kiss.empty()) CHECK_NEAR((kiss[0].point - Vec3{2, 0, 0}).length(), 0.0, 1e-6);
    CHECK(nurbs::intersect(ring, nurbs::circle({5, 0, 0}, kZ, 2.0)).empty());
    CHECK(nurbs::intersect(ring, nurbs::circle({0, 0, 1}, kZ, 2.0)).empty());
    // Through the place where the circle closes: once, not twice.
    const Vec3 seam = ring.at(0.0);
    CHECK(nurbs::intersect(ring, nurbs::line(seam * 0.5, seam * 1.5)).size() == 1);
    // Free curves: a wave against a line, counted by its crossings of zero.
    std::vector<Vec3> wavePoints;
    for (int i = 0; i <= 24; ++i) wavePoints.push_back({0.5 * i, std::sin(0.5 * i), 0.0});
    const Curve wave = nurbs::interpolate(wavePoints, 3);
    const std::vector<nurbs::CurveCurveHit> zeros = nurbs::intersect(wave, nurbs::line({0.5, 0, 0}, {12, 0, 0}));
    CHECK(zeros.size() == 3);  // near pi, 2 pi and 3 pi
    for (std::size_t i = 0; i < zeros.size(); ++i) {
        CHECK_NEAR(zeros[i].point.x, kPi * static_cast<double>(i + 1), 0.01);
        CHECK_NEAR(zeros[i].point.y, 0.0, 1e-8);
    }
    // Curves that share a stretch do not meet at points.
    CHECK_THROWS(nurbs::intersect(ring, ring));
    CHECK_THROWS(nurbs::intersect(nurbs::line({0, 0, 0}, {4, 0, 0}), nurbs::line({1, 0, 0}, {6, 0, 0})));

    // A line through a sphere, wherever it goes: in general, through the
    // poles, through the seam.
    const Surface ball = nurbs::sphere(kOrigin, 2.0);
    for (const std::pair<Vec3, Vec3>& ends :
         {std::pair<Vec3, Vec3>{{-5, 0.5, 0.3}, {5, 0.5, 0.3}}, {{0, 0, -5}, {0, 0, 5}},
          {{-5, 0, 0}, {5, 0, 0}}, {{3, -4, 1}, {-2, 5, -1}}}) {
        const Curve through = nurbs::line(ends.first, ends.second);
        const std::vector<nurbs::CurveSurfaceHit> hits = nurbs::intersect(through, ball);
        CHECK(hits.size() == 2);
        for (const nurbs::CurveSurfaceHit& h : hits) {
            CHECK_NEAR(h.point.length(), 2.0, 1e-8);
            CHECK_NEAR((through.at(h.t) - h.point).length(), 0.0, 1e-12);
            CHECK_NEAR((ball.at(h.u, h.v) - h.point).length(), 0.0, 1e-7);
        }
    }
    CHECK(nurbs::intersect(nurbs::line({-5, 2, 0}, {5, 2, 0}), ball).size() == 1);  // touching
    CHECK(nurbs::intersect(nurbs::line({-5, 2.1, 0}, {5, 2.1, 0}), ball).empty());
    // Four times through a torus; a circle through a plane patch; a spline
    // through a lofted skin.
    CHECK(nurbs::intersect(nurbs::line({-9, 0.2, 0.1}, {9, 0.2, 0.1}), nurbs::torus(kOrigin, kZ, 5.0, 1.0)).size() == 4);
    const Surface floor = nurbs::bilinear({-5, -5, 0}, {5, -5, 0}, {-5, 5, 0}, {5, 5, 0});
    const std::vector<nurbs::CurveSurfaceHit> dips = nurbs::intersect(nurbs::circle({0, 0, 1}, kX, 2.0), floor);
    CHECK(dips.size() == 2);
    for (const nurbs::CurveSurfaceHit& h : dips) {
        CHECK_NEAR(h.point.z, 0.0, 1e-8);
        CHECK_NEAR(std::abs(h.point.y), std::sqrt(3.0), 1e-8);
    }
    const Surface skin = nurbs::loft({nurbs::circle({0, 0, 0}, kZ, 2.0), nurbs::circle({0, 0, 2}, kZ, 1.0),
                                      nurbs::circle({0.5, 0, 4}, kZ, 1.5), nurbs::circle({0, 0, 6}, kZ, 2.5)});
    const Curve probe = nurbs::interpolate({{-4, 0.3, 1}, {-1, 0.2, 2.5}, {1, -0.1, 3}, {4, 0.1, 4.5}}, 3);
    const std::vector<nurbs::CurveSurfaceHit> pierced = nurbs::intersect(probe, skin);
    CHECK(pierced.size() == 2);
    for (const nurbs::CurveSurfaceHit& h : pierced) {
        CHECK_NEAR((skin.at(h.u, h.v) - probe.at(h.t)).length(), 0.0, 1e-7);
    }
    // A line lying in a surface.
    CHECK_THROWS(nurbs::intersect(nurbs::line({-1, 0, 0}, {1, 0, 0}), floor));

    // Planes.
    const Curve c = wavy();
    const std::vector<double> crossings = nurbs::intersectPlane(c, {4, 0, 0}, kX);
    CHECK(crossings.size() == 1);
    for (const double t : crossings) CHECK_NEAR(c.at(t).x, 4.0, 1e-8);
    const std::vector<double> levels = nurbs::intersectPlane(wave, {0, 0.5, 0}, kY);
    CHECK(levels.size() == 4);
    for (const double t : levels) CHECK_NEAR(wave.at(t).y, 0.5, 1e-8);
    CHECK(nurbs::intersectPlane(ring, {0, 0.5, 0}, kY).size() == 2);
    CHECK(nurbs::intersectPlane(ring, {0, 2.0, 0}, kY).size() == 1);
    CHECK(nurbs::intersectPlane(ring, {0, 2.5, 0}, kY).empty());
    CHECK_THROWS(nurbs::intersectPlane(ring, kOrigin, kZ));
    CHECK_THROWS(nurbs::intersectPlane(ring, kOrigin, kOrigin));
}

namespace {

// How well the curves of a cut keep to the plane and to the surface.
struct CutCheck {
    double offPlane = 0.0;    // of the points
    double offSurface = 0.0;  // of the points, at the parameters they come with
    double sag = 0.0;         // of the middles of the lines between points, from the surface
    double length = 0.0;      // of all curves together
    int closed = 0;
    int open = 0;
};

CutCheck checkCut(const Surface& s, const std::vector<nurbs::Section>& cuts, const Vec3& point,
                  const Vec3& normal) {
    CutCheck c;
    const Vec3 n = normal.normalized();
    for (const nurbs::Section& cut : cuts) {
        (cut.closed ? c.closed : c.open) += 1;
        c.length += cut.length();
        if (cut.points.size() != cut.uv.size() || cut.points.size() < 2) c.offSurface = 1e300;
        for (std::size_t i = 0; i < cut.points.size(); ++i) {
            c.offPlane = std::max(c.offPlane, std::abs(dot(cut.points[i] - point, n)));
            c.offSurface = std::max(c.offSurface,
                                    (s.at(cut.uv[i].first, cut.uv[i].second) - cut.points[i]).length());
        }
        // Every so often is enough: finding the nearest point is slow.
        const std::size_t n2 = cut.points.size();
        const std::size_t step = std::max<std::size_t>(1, n2 / 12);
        for (std::size_t i = 0; i + 1 < n2 || (cut.closed && i < n2); i += step) {
            c.sag = std::max(c.sag, distanceTo(s, (cut.points[i] + cut.points[(i + 1) % n2]) * 0.5));
        }
    }
    return c;
}

// Twice the area a closed run of points goes round, seen against `axis`.
double turning(const std::vector<Vec3>& points, const Vec3& centre, const Vec3& axis) {
    double sum = 0.0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        sum += dot(cross(points[i] - centre, points[(i + 1) % points.size()] - centre), axis);
    }
    return sum;
}

}  // namespace

TEST(nurbs_plane_sections) {
    nurbs::SectionOptions loose;
    loose.tolerance = 1e-4;

    // A sphere: every plane cuts it in a circle.
    const Vec3 centre{1.0, 2.0, 3.0};
    const Surface ball = nurbs::sphere(centre, 5.0);
    {
        const Vec3 at = centre + kZ * 3.0;
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(ball, at, kZ, loose);
        CHECK(cuts.size() == 1);
        const CutCheck c = checkCut(ball, cuts, at, kZ);
        CHECK(c.closed == 1 && c.open == 0);
        CHECK_NEAR(c.offPlane, 0.0, 1e-10);
        CHECK_NEAR(c.offSurface, 0.0, 1e-12);
        CHECK(c.sag <= 2e-4);
        CHECK_NEAR(c.length, 2.0 * kPi * 4.0, 1e-3);
        for (const Vec3& p : cuts.front().points) CHECK_NEAR((p - at).length(), 4.0, 1e-9);
        // The plane turned over: the same circle the other way round.
        const std::vector<nurbs::Section> turned = nurbs::intersectPlane(ball, at, -kZ, loose);
        CHECK(turned.size() == 1);
        CHECK(turning(cuts.front().points, at, kZ) * turning(turned.front().points, at, kZ) < 0.0);
        // As a smooth curve.
        const Curve circle = cuts.front().curve();
        CHECK(circle.closed());
        for (int i = 0; i <= 40; ++i) CHECK_NEAR((circle.at(circle.last() * i / 40.0) - at).length(), 4.0, 1e-4);
        // The usual tolerance: a millionth of the size.
        const std::vector<nurbs::Section> fine = nurbs::intersectPlane(ball, at, kZ);
        CHECK(fine.size() == 1 && fine.front().points.size() > cuts.front().points.size());
        // Chords 1.7e-5 inside the circle are shorter by up to twice that in all.
        CHECK_NEAR(fine.front().length(), 2.0 * kPi * 4.0, 5e-5);
        CHECK(fine.front().length() < 2.0 * kPi * 4.0);
    }
    // Planes through the poles, along and across the seam, and the equator:
    // the cut goes through nodes of the grid, over the seam and through poles.
    for (const Vec3& n : {kX, kY, Vec3{1.0, 1.0, 0.0}, Vec3{1.0, -2.0, 0.0}, kZ, Vec3{1.0, 2.0, 3.0}}) {
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(ball, centre, n, loose);
        const CutCheck c = checkCut(ball, cuts, centre, n);
        CHECK(cuts.size() == 1);
        CHECK(c.closed == 1);
        CHECK_NEAR(c.offPlane, 0.0, 1e-10);
        CHECK_NEAR(c.offSurface, 0.0, 1e-12);
        CHECK_NEAR(c.length, 2.0 * kPi * 5.0, 1e-3);
    }
    // Past the sphere, and only touching it.
    CHECK(nurbs::intersectPlane(ball, centre + kZ * 6.0, kZ).empty());
    CHECK(nurbs::intersectPlane(ball, centre + kZ * 5.0, kZ).empty());
    CHECK(nurbs::intersectPlane(ball, centre + kX * 5.0, kX).empty());

    // A cylinder: an ellipse on a slant, two lines along the axis.
    const Surface tube = nurbs::cylinder(kOrigin, kZ, 2.0, 6.0);
    {
        const Vec3 at{0.0, 0.0, 3.0};
        const Vec3 n{0.0, 1.0, 1.0};
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(tube, at, n, loose);
        const CutCheck c = checkCut(tube, cuts, at, n);
        CHECK(cuts.size() == 1 && c.closed == 1);
        CHECK_NEAR(c.offPlane, 0.0, 1e-10);
        CHECK(c.sag <= 2e-4);
        // The ellipse with half axes 2 and 2 sqrt(2), by adding up short steps.
        double around = 0.0;
        const int steps = 20000;
        Vec3 before{2.0, 0.0, 3.0};
        for (int i = 1; i <= steps; ++i) {
            const double a = 2.0 * kPi * i / steps;
            const Vec3 now{2.0 * std::cos(a), 2.0 * std::sin(a), 3.0 - 2.0 * std::sin(a)};
            around += (now - before).length();
            before = now;
        }
        CHECK_NEAR(c.length, around, 1e-3);
    }
    for (const Vec3& n : {kX, kY, Vec3{1.0, 1.0, 0.0}}) {
        // Through the axis: one of these planes holds the seam of the cylinder.
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(tube, kOrigin, n, loose);
        const CutCheck c = checkCut(tube, cuts, kOrigin, n);
        CHECK(cuts.size() == 2);
        CHECK(c.open == 2);
        CHECK_NEAR(c.offPlane, 0.0, 1e-10);
        CHECK_NEAR(c.length, 12.0, 1e-9);
    }
    {
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(tube, {1.0, 0.0, 0.0}, kX, loose);
        CHECK(cuts.size() == 2);
        CHECK_NEAR(checkCut(tube, cuts, {1.0, 0.0, 0.0}, kX).length, 12.0, 1e-9);
        for (const nurbs::Section& cut : cuts) CHECK_NEAR(std::abs(cut.points.front().y), std::sqrt(3.0), 1e-9);
        // Across the axis: a circle, open where the cylinder ends.
        CHECK(nurbs::intersectPlane(tube, {0.0, 0.0, 7.0}, kZ).empty());
        const std::vector<nurbs::Section> ring = nurbs::intersectPlane(tube, {0.0, 0.0, 2.5}, kZ, loose);
        CHECK(ring.size() == 1 && ring.front().closed);
        CHECK_NEAR(ring.front().length(), 4.0 * kPi, 1e-3);
    }

    // A torus: two circles across the axis and through it, one or two ovals
    // beside it.
    const Surface ring = nurbs::torus(kOrigin, kZ, 5.0, 1.5);
    {
        const std::vector<nurbs::Section> flat = nurbs::intersectPlane(ring, kOrigin, kZ, loose);
        const CutCheck c = checkCut(ring, flat, kOrigin, kZ);
        CHECK(flat.size() == 2 && c.closed == 2);
        CHECK_NEAR(c.length, 2.0 * kPi * (6.5 + 3.5), 2e-3);
        CHECK_NEAR(c.offSurface, 0.0, 1e-12);
        for (const Vec3& n : {kX, kY, Vec3{1.0, 3.0, 0.0}}) {
            const std::vector<nurbs::Section> through = nurbs::intersectPlane(ring, kOrigin, n, loose);
            const CutCheck t = checkCut(ring, through, kOrigin, n);
            CHECK(through.size() == 2 && t.closed == 2);
            CHECK_NEAR(t.length, 2.0 * (2.0 * kPi * 1.5), 2e-3);
            CHECK_NEAR(t.offPlane, 0.0, 1e-10);
        }
        const std::vector<nurbs::Section> one = nurbs::intersectPlane(ring, {5.0, 0.0, 0.0}, kX, loose);
        CHECK(one.size() == 1 && one.front().closed);
        const std::vector<nurbs::Section> two = nurbs::intersectPlane(ring, {2.0, 0.0, 0.0}, kX, loose);
        const CutCheck t = checkCut(ring, two, {2.0, 0.0, 0.0}, kX);
        CHECK(two.size() == 2 && t.closed == 2);
        CHECK(t.sag <= 2e-4);
        CHECK(nurbs::intersectPlane(ring, {0.0, 0.0, 2.0}, kZ).empty());
    }

    // A free-form surface: hills and hollows through a grid of points.
    {
        std::vector<std::vector<Vec3>> grid;
        for (int i = 0; i <= 8; ++i) {
            grid.emplace_back();
            for (int j = 0; j <= 8; ++j) {
                grid.back().push_back({i * 1.0, j * 1.0, std::sin(i * 0.9) * std::cos(j * 0.7)});
            }
        }
        const Surface hills = nurbs::interpolate(grid);
        for (const double height : {-0.5, 0.0, 0.2, 0.6}) {
            const Vec3 at{0.0, 0.0, height};
            const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(hills, at, kZ, loose);
            const CutCheck c = checkCut(hills, cuts, at, kZ);
            CHECK(!cuts.empty());
            CHECK_NEAR(c.offPlane, 0.0, 1e-10);
            CHECK_NEAR(c.offSurface, 0.0, 1e-12);
            CHECK(c.sag <= 2e-4);
            // A finer search finds the same curves.
            nurbs::SectionOptions finer = loose;
            finer.cellsPerSpan = 40;
            const std::vector<nurbs::Section> again = nurbs::intersectPlane(hills, at, kZ, finer);
            CHECK(again.size() == cuts.size());
            CHECK_NEAR(checkCut(hills, again, at, kZ).length, c.length, 1e-3);
        }
        // A slanted plane through all of it: one curve from border to border.
        const std::vector<nurbs::Section> slant = nurbs::intersectPlane(hills, {4.0, 4.0, 0.0}, {1.0, 0.3, 0.2}, loose);
        CHECK(slant.size() == 1 && !slant.front().closed);
        CHECK(nurbs::intersectPlane(hills, {0.0, 0.0, 5.0}, kZ).empty());
    }

    // A saddle, z = x y: beside the middle two bent curves, through the
    // middle two lines that cross, which come back as two pieces that touch.
    {
        const Surface saddle = nurbs::bilinear({-1, -1, 1}, {1, -1, -1}, {-1, 1, -1}, {1, 1, 1});
        const std::vector<nurbs::Section> beside = nurbs::intersectPlane(saddle, {0.0, 0.0, 0.25}, kZ, loose);
        const CutCheck b = checkCut(saddle, beside, {0.0, 0.0, 0.25}, kZ);
        CHECK(beside.size() == 2 && b.open == 2);
        CHECK(b.sag <= 2e-4);
        for (const nurbs::Section& cut : beside) {
            for (const Vec3& p : cut.points) CHECK_NEAR(p.x * p.y, 0.25, 1e-10);
        }
        const std::vector<nurbs::Section> through = nurbs::intersectPlane(saddle, kOrigin, kZ, loose);
        const CutCheck t = checkCut(saddle, through, kOrigin, kZ);
        CHECK(through.size() == 2);
        CHECK_NEAR(t.offPlane, 0.0, 1e-10);
        CHECK_NEAR(t.length, 4.0, 1e-3);
        for (const nurbs::Section& cut : through) {
            for (const Vec3& p : cut.points) CHECK_NEAR(p.x * p.y, 0.0, 1e-10);
        }
    }

    // A flat patch: cut along a line, missed, or lying in the plane.
    {
        const Surface flat = nurbs::bilinear({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0});
        const std::vector<nurbs::Section> line = nurbs::intersectPlane(flat, {0.3, 0.0, 0.0}, kX, loose);
        CHECK(line.size() == 1 && !line.front().closed);
        CHECK_NEAR(line.front().length(), 1.0, 1e-12);
        CHECK(nurbs::intersectPlane(flat, {0.0, 0.0, 1.0}, kZ).empty());
        CHECK_THROWS(nurbs::intersectPlane(flat, kOrigin, kZ));
        CHECK_THROWS(nurbs::intersectPlane(flat, kOrigin, Vec3{}));
        nurbs::SectionOptions wrong;
        wrong.cellsPerSpan = 0;
        CHECK_THROWS(nurbs::intersectPlane(flat, kOrigin, kX, wrong));
        wrong = {};
        wrong.tolerance = -1.0;
        CHECK_THROWS(nurbs::intersectPlane(flat, kOrigin, kX, wrong));
    }
}

namespace {

// How well the curves where two surfaces meet keep to both of them.
struct MeetCheck {
    double offA = 0.0;  // of the points, at the parameters they come with
    double offB = 0.0;
    double sag = 0.0;   // of the middles of the lines between points, from either surface
    double length = 0.0;
    int closed = 0;
    int open = 0;
};

MeetCheck checkMeet(const Surface& a, const Surface& b, const std::vector<nurbs::IntersectionCurve>& curves) {
    MeetCheck c;
    for (const nurbs::IntersectionCurve& curve : curves) {
        (curve.closed ? c.closed : c.open) += 1;
        c.length += curve.length();
        const std::size_t n = curve.points.size();
        if (n < 2 || curve.uvA.size() != n || curve.uvB.size() != n) c.offA = 1e300;
        for (std::size_t i = 0; i < n; ++i) {
            c.offA = std::max(c.offA, (a.at(curve.uvA[i].first, curve.uvA[i].second) - curve.points[i]).length());
            c.offB = std::max(c.offB, (b.at(curve.uvB[i].first, curve.uvB[i].second) - curve.points[i]).length());
        }
        const std::size_t step = std::max<std::size_t>(1, n / 8);
        for (std::size_t i = 0; i + 1 < n || (curve.closed && i < n); i += step) {
            const Vec3 middle = (curve.points[i] + curve.points[(i + 1) % n]) * 0.5;
            c.sag = std::max({c.sag, distanceTo(a, middle), distanceTo(b, middle)});
        }
    }
    return c;
}

}  // namespace

TEST(nurbs_surface_intersections) {
    nurbs::SectionOptions loose;
    loose.tolerance = 1e-4;
    const Surface ball = nurbs::sphere(kOrigin, 5.0);

    // Two spheres meet in a circle, whichever comes first.
    {
        const Surface other = nurbs::sphere({6.0, 0.0, 0.0}, 5.0);
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? other : ball;
            const Surface& b = swapped ? ball : other;
            const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(a, b, loose);
            const MeetCheck c = checkMeet(a, b, curves);
            CHECK(curves.size() == 1 && c.closed == 1);
            CHECK_NEAR(c.offA, 0.0, 1e-9);
            CHECK_NEAR(c.offB, 0.0, 1e-9);
            CHECK(c.sag <= 2e-4);
            CHECK_NEAR(c.length, 2.0 * kPi * 4.0, 1e-3);
            for (const Vec3& p : curves.front().points) {
                CHECK_NEAR(p.x, 3.0, 1e-9);
                CHECK_NEAR(std::hypot(p.y, p.z), 4.0, 1e-9);
            }
        }
        // The usual tolerance, and the curve as a spline.
        const std::vector<nurbs::IntersectionCurve> fine = nurbs::intersect(ball, other);
        CHECK(fine.size() == 1);
        CHECK_NEAR(fine.front().length(), 2.0 * kPi * 4.0, 1e-4);
        const Curve circle = fine.front().curve();
        CHECK(circle.closed());
        for (int i = 0; i <= 20; ++i) {
            const Vec3 p = circle.at(circle.last() * i / 20.0);
            CHECK_NEAR(std::hypot(p.y, p.z), 4.0, 1e-4);
        }
        // Swapping the surfaces turns the curve round.
        const std::vector<nurbs::IntersectionCurve> back = nurbs::intersect(other, ball);
        CHECK(turning(fine.front().points, {3.0, 0.0, 0.0}, kX) * turning(back.front().points, {3.0, 0.0, 0.0}, kX) < 0.0);
    }

    // A cylinder through a sphere: two circles along the axis, two closed
    // curves when it goes through off the middle or sideways.
    {
        const Surface tube = nurbs::cylinder({0.0, 0.0, -8.0}, kZ, 1.0, 16.0);
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? tube : ball;
            const Surface& b = swapped ? ball : tube;
            const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(a, b, loose);
            const MeetCheck c = checkMeet(a, b, curves);
            CHECK(curves.size() == 2 && c.closed == 2);
            CHECK_NEAR(c.length, 2.0 * (2.0 * kPi * 1.0), 1e-3);
            for (const nurbs::IntersectionCurve& curve : curves) {
                for (const Vec3& p : curve.points) CHECK_NEAR(std::abs(p.z), std::sqrt(24.0), 1e-9);
            }
        }
        for (const Surface& through : {nurbs::cylinder({0.3, 0.2, -8.0}, kZ, 2.0, 16.0),
                                       nurbs::cylinder({-8.0, 0.4, 0.7}, kX, 2.0, 16.0)}) {
            const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(ball, through, loose);
            const MeetCheck c = checkMeet(ball, through, curves);
            CHECK(curves.size() == 2 && c.closed == 2);
            CHECK_NEAR(c.offA, 0.0, 1e-9);
            CHECK_NEAR(c.offB, 0.0, 1e-9);
            CHECK(c.sag <= 2e-4);
            const MeetCheck back = checkMeet(through, ball, nurbs::intersect(through, ball, loose));
            CHECK(back.closed == 2);
            CHECK_NEAR(back.length, c.length, 1e-3);
        }
    }

    // Pipes of different width crossing: two closed curves, or one when the
    // thin one only cuts into the side of the other.
    {
        const Surface wide = nurbs::cylinder({0.0, 0.0, -6.0}, kZ, 2.0, 12.0);
        const Surface thin = nurbs::cylinder({-6.0, 0.0, 0.0}, kX, 1.0, 12.0);
        const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(wide, thin, loose);
        const MeetCheck c = checkMeet(wide, thin, curves);
        CHECK(curves.size() == 2 && c.closed == 2);
        CHECK(c.sag <= 2e-4);
        for (const nurbs::IntersectionCurve& curve : curves) {
            for (const Vec3& p : curve.points) {
                CHECK_NEAR(std::hypot(p.x, p.y), 2.0, 1e-9);
                CHECK_NEAR(std::hypot(p.y, p.z), 1.0, 1e-9);
            }
        }
        CHECK_NEAR(checkMeet(thin, wide, nurbs::intersect(thin, wide, loose)).length, c.length, 1e-3);
        const Surface skew = nurbs::cylinder({-6.0, 0.5, 0.3}, {1.0, 0.2, 0.1}, 1.0, 12.0);
        // Its axis passes the other axis at a distance, so it comes out on
        // one side only... or on both: the count is what both orders agree on.
        const std::vector<nurbs::IntersectionCurve> one = nurbs::intersect(wide, skew, loose);
        const std::vector<nurbs::IntersectionCurve> other = nurbs::intersect(skew, wide, loose);
        CHECK(!one.empty() && one.size() == other.size());
        CHECK_NEAR(checkMeet(wide, skew, one).length, checkMeet(skew, wide, other).length, 1e-3);
        CHECK(checkMeet(wide, skew, one).open == 0);
    }

    // A curve that ends where it leaves the smaller surface, and one found
    // over the seam of the second surface.
    {
        const Surface flat = nurbs::bilinear({2, -1, 0}, {6, -1, 0}, {2, 1, 0}, {6, 1, 0});
        for (const bool swapped : {false, true}) {
            const Surface& a = swapped ? flat : ball;
            const Surface& b = swapped ? ball : flat;
            const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(a, b, loose);
            CHECK(curves.size() == 1 && !curves.front().closed);
            CHECK_NEAR(curves.front().length(), 10.0 * std::asin(0.2), 1e-4);
            CHECK_NEAR(std::abs(curves.front().points.front().y), 1.0, 1e-9);
            CHECK_NEAR(std::abs(curves.front().points.back().y), 1.0, 1e-9);
        }
        const Surface sheet = nurbs::bilinear({-9, -9, 3}, {9, -9, 3}, {-9, 9, 3}, {9, 9, 3});
        CHECK_NEAR(checkMeet(ball, sheet, nurbs::intersect(ball, sheet, loose)).length, 2.0 * kPi * 4.0, 1e-3);
        const std::vector<nurbs::IntersectionCurve> onSheet = nurbs::intersect(sheet, ball, loose);
        CHECK(onSheet.size() == 1 && onSheet.front().closed);
        CHECK_NEAR(onSheet.front().length(), 2.0 * kPi * 4.0, 1e-3);
    }

    // A torus: with a sphere on its tube, a cylinder along its axis, a
    // cylinder through both sides of it.
    {
        const Surface ring = nurbs::torus(kOrigin, kZ, 5.0, 1.5);
        const Surface bead = nurbs::sphere({5.0, 0.0, 0.0}, 2.5);
        const MeetCheck onTube = checkMeet(ring, bead, nurbs::intersect(ring, bead, loose));
        CHECK(onTube.closed == 2 && onTube.open == 0);
        CHECK(onTube.sag <= 2e-4);
        const Surface sleeve = nurbs::cylinder({0.0, 0.0, -4.0}, kZ, 5.0, 8.0);
        const MeetCheck top = checkMeet(ring, sleeve, nurbs::intersect(ring, sleeve, loose));
        CHECK(top.closed == 2 && top.open == 0);
        CHECK_NEAR(top.length, 2.0 * (2.0 * kPi * 5.0), 2e-3);
        const Surface spit = nurbs::cylinder({-9.0, 0.0, 0.3}, kX, 1.0, 18.0);
        const MeetCheck four = checkMeet(ring, spit, nurbs::intersect(ring, spit, loose));
        CHECK(four.closed == 4 && four.open == 0);
        CHECK_NEAR(four.offB, 0.0, 1e-9);
        CHECK_NEAR(checkMeet(spit, ring, nurbs::intersect(spit, ring, loose)).length, four.length, 2e-3);
    }

    // Two free-form surfaces over the same square: the same curves either
    // way round, each ending on the border of both.
    {
        std::vector<std::vector<Vec3>> high, low;
        for (int i = 0; i <= 8; ++i) {
            high.emplace_back();
            low.emplace_back();
            for (int j = 0; j <= 8; ++j) {
                high.back().push_back({i * 1.0, j * 1.0, std::sin(i * 0.9) * std::cos(j * 0.7)});
                low.back().push_back({i * 1.0, j * 1.0, 0.3 * std::cos(i * 0.5 + j * 0.8)});
            }
        }
        const Surface hills = nurbs::interpolate(high);
        const Surface waves = nurbs::interpolate(low);
        const std::vector<nurbs::IntersectionCurve> one = nurbs::intersect(hills, waves, loose);
        const std::vector<nurbs::IntersectionCurve> other = nurbs::intersect(waves, hills, loose);
        const MeetCheck c = checkMeet(hills, waves, one);
        CHECK(one.size() == 5 && other.size() == 5);
        CHECK(c.open == 5);
        CHECK_NEAR(c.offA, 0.0, 1e-9);
        CHECK_NEAR(c.offB, 0.0, 1e-9);
        CHECK(c.sag <= 2e-4);
        CHECK_NEAR(checkMeet(waves, hills, other).length, c.length, 1e-3);
        for (const nurbs::IntersectionCurve& curve : one) {
            for (const Vec3& end : {curve.points.front(), curve.points.back()}) {
                const double toBorder = std::min({end.x, 8.0 - end.x, end.y, 8.0 - end.y});
                CHECK_NEAR(toBorder, 0.0, 1e-7);
            }
        }
        // Against the cut by a plane, which is found another way.
        const Surface slab = nurbs::bilinear({-1, -1, 0.2}, {9, -1, 0.2}, {-1, 9, 0.2}, {9, 9, 0.2});
        double byPlane = 0.0;
        const std::vector<nurbs::Section> cuts = nurbs::intersectPlane(hills, {0.0, 0.0, 0.2}, kZ, loose);
        for (const nurbs::Section& cut : cuts) byPlane += cut.length();
        const std::vector<nurbs::IntersectionCurve> bySlab = nurbs::intersect(hills, slab, loose);
        CHECK(bySlab.size() == cuts.size());
        CHECK_NEAR(checkMeet(hills, slab, bySlab).length, byPlane, 1e-3);
    }

    // Nothing in common, and too much.
    CHECK(nurbs::intersect(ball, nurbs::sphere({20.0, 0.0, 0.0}, 5.0)).empty());
    CHECK(nurbs::intersect(ball, nurbs::sphere({7.5, 7.5, 0.0}, 5.0)).empty());
    CHECK_THROWS(nurbs::intersect(ball, ball));
    nurbs::SectionOptions wrong;
    wrong.cellsPerSpan = 0;
    CHECK_THROWS(nurbs::intersect(ball, nurbs::sphere({6.0, 0.0, 0.0}, 5.0), wrong));
}

namespace {

// What a mesh of triangles amounts to: its area, how many edges only one
// triangle has (its rim), and how many have more than two.
struct MeshSum {
    double area = 0.0;
    int rim = 0;
    int crowded = 0;
};

MeshSum sumOf(const cad::TriMesh& mesh) {
    MeshSum sum;
    std::map<std::pair<std::uint32_t, std::uint32_t>, int> uses;
    for (const auto& t : mesh.triangles) {
        sum.area += 0.5 * cross(mesh.vertices[t[1]] - mesh.vertices[t[0]], mesh.vertices[t[2]] - mesh.vertices[t[0]]).length();
        for (int e = 0; e < 3; ++e) {
            const std::uint32_t a = t[static_cast<std::size_t>(e)], b = t[static_cast<std::size_t>((e + 1) % 3)];
            uses[{std::min(a, b), std::max(a, b)}] += 1;
        }
    }
    for (const auto& use : uses) {
        sum.rim += use.second == 1;
        sum.crowded += use.second > 2;
    }
    return sum;
}

double areaOf(const std::vector<nurbs::TrimmedSurface>& pieces) {
    double sum = 0.0;
    for (const nurbs::TrimmedSurface& piece : pieces) sum += piece.area();
    return sum;
}

}  // namespace

TEST(nurbs_trimmed_surfaces) {
    nurbs::SectionOptions loose;
    loose.tolerance = 1e-4;
    const Surface plate = nurbs::bilinear({0, 0, 0}, {10, 0, 0}, {0, 10, 0}, {10, 10, 0});

    // Nothing to cut along: the whole surface.
    {
        const std::vector<nurbs::TrimmedSurface> whole = nurbs::split(plate, std::vector<nurbs::UvPath>{});
        CHECK(whole.size() == 1 && whole.front().holes.empty());
        CHECK_NEAR(whole.front().area(), 100.0, 1e-9);
        CHECK(whole.front().contains(0.5, 0.5));
        const MeshSum mesh = sumOf(whole.front().tessellate(4, 4));
        CHECK_NEAR(mesh.area, 100.0, 1e-9);
        CHECK(mesh.crowded == 0);
    }

    // A straight cut, by hand and by a plane.
    {
        const std::vector<nurbs::TrimmedSurface> two = nurbs::split(plate, {{{0.3, 0.0}, {0.3, 1.0}}});
        CHECK(two.size() == 2);
        std::vector<double> areas{two[0].area(), two[1].area()};
        std::sort(areas.begin(), areas.end());
        CHECK_NEAR(areas[0], 30.0, 1e-9);
        CHECK_NEAR(areas[1], 70.0, 1e-9);
        CHECK(two[0].contains(0.1, 0.5) != two[1].contains(0.1, 0.5));
        CHECK(two[0].contains(0.9, 0.5) != two[0].contains(0.1, 0.5));

        const std::vector<nurbs::TrimmedSurface> slanted =
            nurbs::split(plate, nurbs::intersectPlane(plate, {2.0, 0.0, 0.0}, Vec3{1.0, 1.0, 0.0}));
        CHECK(slanted.size() == 2);
        CHECK_NEAR(std::min(slanted[0].area(), slanted[1].area()), 2.0, 1e-9);
        CHECK_NEAR(areaOf(slanted), 100.0, 1e-9);

        // Two cuts that do not cross: three pieces.
        const std::vector<nurbs::TrimmedSurface> three =
            nurbs::split(plate, {{{0.3, 0.0}, {0.3, 1.0}}, {{1.0, 0.8}, {0.6, 0.5}, {1.0, 0.2}}});
        CHECK(three.size() == 3);
        CHECK_NEAR(areaOf(three), 100.0, 1e-9);
        double smallest = 1e300;
        for (const nurbs::TrimmedSurface& piece : three) smallest = std::min(smallest, piece.area());
        CHECK_NEAR(smallest, 12.0, 1e-9);
    }

    // A round hole: the disc, and the plate round it.
    {
        const Surface drill = nurbs::cylinder({4.0, 5.0, -3.0}, kZ, 2.0, 6.0);
        const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(plate, drill, loose);
        const std::vector<nurbs::TrimmedSurface> pieces = nurbs::split(plate, curves);
        CHECK(pieces.size() == 2);
        const nurbs::TrimmedSurface& rest = pieces[0].holes.empty() ? pieces[1] : pieces[0];
        const nurbs::TrimmedSurface& disc = pieces[0].holes.empty() ? pieces[0] : pieces[1];
        CHECK(rest.holes.size() == 1 && disc.holes.empty());
        CHECK_NEAR(disc.area(), kPi * 4.0, 2e-3);
        CHECK_NEAR(rest.area(), 100.0 - kPi * 4.0, 2e-3);
        CHECK(disc.contains(0.4, 0.5) && !rest.contains(0.4, 0.5));
        CHECK(!disc.contains(0.9, 0.9) && rest.contains(0.9, 0.9));
        CHECK(!rest.contains(1.5, 0.5));
        for (const Vec3& p : rest.outline(1)) CHECK_NEAR(std::hypot(p.x - 4.0, p.y - 5.0), 2.0, 1e-9);
        CHECK_THROWS(rest.outline(2));

        // The triangles fill the piece: its area, a rim round the outside
        // and round the hole, no edge with three triangles, nothing in the hole.
        const cad::TriMesh mesh = rest.tessellate(6, 6);
        const MeshSum sum = sumOf(mesh);
        CHECK_NEAR(sum.area, 100.0 - kPi * 4.0, 2e-3);
        CHECK(sum.crowded == 0 && sum.rim > 0);
        for (const auto& t : mesh.triangles) {
            const Vec3 middle = (mesh.vertices[t[0]] + mesh.vertices[t[1]] + mesh.vertices[t[2]]) / 3.0;
            CHECK(std::hypot(middle.x - 4.0, middle.y - 5.0) > 2.0 - 1e-3);
            for (int e = 0; e < 3; ++e) {
                const Vec3 side = mesh.vertices[t[static_cast<std::size_t>((e + 1) % 3)]] - mesh.vertices[t[static_cast<std::size_t>(e)]];
                CHECK(std::hypot(side.x, side.y) <= 10.0 / 6.0 + 1e-9);
            }
        }
        const MeshSum discSum = sumOf(disc.tessellate(6, 6));
        CHECK_NEAR(discSum.area, kPi * 4.0, 2e-3);
        CHECK(discSum.crowded == 0);

        // The cylinder, as the second surface: below the plate, above it.
        const std::vector<nurbs::TrimmedSurface> halves = nurbs::split(drill, curves, false);
        CHECK(halves.size() == 2);
        CHECK_NEAR(halves[0].area(), 2.0 * kPi * 2.0 * 3.0, 2e-3);
        CHECK_NEAR(halves[1].area(), 2.0 * kPi * 2.0 * 3.0, 2e-3);

        // Two holes.
        const Surface other = nurbs::cylinder({8.0, 2.0, -3.0}, kZ, 1.0, 6.0);
        std::vector<nurbs::UvPath> cuts = nurbs::cutsOf(plate, curves);
        for (nurbs::UvPath& cut : nurbs::cutsOf(plate, nurbs::intersect(plate, other, loose))) cuts.push_back(cut);
        const std::vector<nurbs::TrimmedSurface> withTwo = nurbs::split(plate, cuts);
        CHECK(withTwo.size() == 3);
        for (const nurbs::TrimmedSurface& piece : withTwo) {
            if (piece.holes.size() != 2) continue;
            CHECK_NEAR(piece.area(), 100.0 - kPi * 5.0, 3e-3);
            const MeshSum twoSum = sumOf(piece.tessellate(6, 6));
            CHECK_NEAR(twoSum.area, 100.0 - kPi * 5.0, 3e-3);
            CHECK(twoSum.crowded == 0);
        }
        CHECK_NEAR(areaOf(withTwo), 100.0, 1e-6);
    }

    // A sphere cut by a plane: the cap has the area 2 pi r h.
    const Surface ball = nurbs::sphere(kOrigin, 5.0);
    {
        const std::vector<nurbs::TrimmedSurface> pieces =
            nurbs::split(ball, nurbs::intersectPlane(ball, {0.0, 0.0, 3.0}, kZ, loose));
        CHECK(pieces.size() == 2);
        std::vector<double> areas{pieces[0].area(), pieces[1].area()};
        std::sort(areas.begin(), areas.end());
        CHECK_NEAR(areas[0], 2.0 * kPi * 5.0 * 2.0, 1e-4 * std::abs(2.0 * kPi * 5.0 * 2.0));
        CHECK_NEAR(areas[1], 2.0 * kPi * 5.0 * 8.0, 1e-4 * std::abs(2.0 * kPi * 5.0 * 8.0));
        // A plane that does not go along a line of the parameters.
        const Vec3 tilted = Vec3{0.3, -0.5, 0.8}.normalized();
        const std::vector<nurbs::TrimmedSurface> skew =
            nurbs::split(ball, nurbs::intersectPlane(ball, tilted * 4.0, tilted, loose));
        double cap = 0.0;
        for (const nurbs::TrimmedSurface& piece : skew) {
            bool above = true;
            for (const Vec3& p : piece.tessellate(4, 4).vertices) above = above && dot(p, tilted) > 4.0 - 1e-3;
            if (above) cap += piece.area();
        }
        CHECK_NEAR(cap, 2.0 * kPi * 5.0 * 1.0, 2e-4 * std::abs(2.0 * kPi * 5.0 * 1.0));
        CHECK_NEAR(areaOf(skew), 4.0 * kPi * 25.0, 1e-4 * std::abs(4.0 * kPi * 25.0));
    }

    // A pipe through a sphere, across its seam: the pieces of each surface
    // add up to the whole of it, and what the pipe cuts out of the sphere
    // is what lies inside the pipe.
    {
        const Surface pipe = nurbs::cylinder({-8.0, 0.4, 0.7}, kX, 2.0, 16.0);
        const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(ball, pipe, loose);
        const std::vector<nurbs::TrimmedSurface> ofBall = nurbs::split(ball, curves);
        const std::vector<nurbs::TrimmedSurface> ofPipe = nurbs::split(pipe, curves, false);
        CHECK(ofBall.size() >= 3 && ofPipe.size() == 3);
        CHECK_NEAR(areaOf(ofBall), 4.0 * kPi * 25.0, 1e-4 * std::abs(4.0 * kPi * 25.0));
        CHECK_NEAR(areaOf(ofPipe), 2.0 * kPi * 2.0 * 16.0, 1e-4 * std::abs(2.0 * kPi * 2.0 * 16.0));
        double within = 0.0, meshWithin = 0.0;
        for (const nurbs::TrimmedSurface& piece : ofBall) {
            const cad::TriMesh mesh = piece.tessellate(8, 8);
            int in = 0, out = 0;
            for (const auto& t : mesh.triangles) {
                const Vec3 middle = (mesh.vertices[t[0]] + mesh.vertices[t[1]] + mesh.vertices[t[2]]) / 3.0;
                (std::hypot(middle.y - 0.4, middle.z - 0.7) < 2.0 ? in : out) += 1;
            }
            CHECK(in == 0 || out == 0);  // a piece is on one side of the pipe
            CHECK(sumOf(mesh).crowded == 0);
            if (out == 0) {
                within += piece.area();
                meshWithin += sumOf(mesh).area;
            }
        }
        CHECK(within > 20.0 && within < 30.0);  // two caps of radius about two
        CHECK_NEAR(meshWithin, within, 5e-3 * std::abs(within));
        // The middle of the pipe is the piece inside the sphere.
        double inside = 0.0;
        for (const nurbs::TrimmedSurface& piece : ofPipe) {
            bool all = true;
            for (const Vec3& p : piece.tessellate(4, 4).vertices) all = all && p.length() < 5.0 + 1e-3;
            if (all) inside += piece.area();
        }
        CHECK(inside > 2.0 * kPi * 2.0 * 8.0 && inside < 2.0 * kPi * 2.0 * 10.0);
    }

    // What cannot be divided along.
    CHECK_THROWS(nurbs::split(plate, {{{0.3, 0.0}, {0.3, 0.5}}}));
    CHECK_THROWS(nurbs::split(plate, {{{0.3, 0.0}, {1.3, 0.5}}}));
    CHECK_THROWS(nurbs::split(plate, {{{0.3, 0.0}}}));
    nurbs::TrimmedSurface empty;
    empty.surface = plate;
    CHECK_THROWS(empty.area());
    // A curve that ends inside the surface is left out when the cuts come
    // from an intersection.
    const Surface fin = nurbs::bilinear({5, 5, -1}, {20, 5, -1}, {5, 5, 1}, {20, 5, 1});
    CHECK(nurbs::split(plate, nurbs::intersect(plate, fin, loose)).size() == 1);
}

namespace {

// How far a curve is from the line of a surface it is meant to be: the
// largest distance at evenly spaced shares of both.
double offIso(const Curve& curve, const Curve& iso) {
    double worst = 0.0;
    for (int i = 0; i <= 40; ++i) {
        const double s = i / 40.0;
        worst = std::max(worst, (curve.at(curve.first() + (curve.last() - curve.first()) * s) -
                                 iso.at(iso.first() + (iso.last() - iso.first()) * s)).length());
    }
    return worst;
}

// How far a curve is from a surface, wherever on it.
double offSurface(const Curve& curve, const Surface& surface) {
    double worst = 0.0;
    for (int i = 0; i <= 40; ++i) {
        worst = std::max(worst, distanceTo(surface, curve.at(curve.first() + (curve.last() - curve.first()) * i / 40.0)));
    }
    return worst;
}

}  // namespace

TEST(nurbs_curve_networks) {
    // Four straight sides: the bilinear patch.
    {
        const Vec3 a{0, 0, 0}, b{4, 0, 1}, c{0, 3, 2}, d{5, 4, -1};
        const Surface patch = nurbs::coons(nurbs::line(a, b), nurbs::line(c, d), nurbs::line(a, c), nurbs::line(b, d));
        const Surface flat = nurbs::bilinear(a, b, c, d);
        for (int i = 0; i <= 4; ++i) {
            for (int j = 0; j <= 4; ++j) {
                CHECK_NEAR((patch.at(i / 4.0, j / 4.0) - flat.at(i / 4.0, j / 4.0)).length(), 0.0, 1e-12);
            }
        }
    }

    // Four curved sides: each is an edge of the patch, whichever way round
    // it was given.
    {
        const Curve bottom = nurbs::interpolate({{0, 0, 0}, {1, 0, 0.6}, {2.2, 0, 0.9}, {3, 0, 0.2}, {4, 0, 0}});
        const Curve top = nurbs::interpolate({{0, 3, 1}, {1.5, 3.2, 1.8}, {3, 3.1, 1.6}, {4, 3, 0.5}});
        const Curve left = nurbs::interpolate({{0, 0, 0}, {-0.2, 1, 0.8}, {0.1, 2, 1.1}, {0, 3, 1}});
        const Curve right = nurbs::bezier({{4, 0, 0}, {4.5, 1, 0.5}, {4.2, 2, 0.9}, {4, 3, 0.5}});
        const Surface patch = nurbs::coons(bottom, top, left, right);
        CHECK(!patch.rational());
        CHECK_NEAR(offIso(bottom, patch.isoV(0.0)), 0.0, 1e-10);
        CHECK_NEAR(offIso(top, patch.isoV(1.0)), 0.0, 1e-10);
        CHECK_NEAR(offIso(left, patch.isoU(0.0)), 0.0, 1e-10);
        CHECK_NEAR(offIso(right, patch.isoU(1.0)), 0.0, 1e-10);
        const Surface turned = nurbs::coons(bottom, top.reversed(), left.reversed(), right);
        for (int i = 0; i <= 5; ++i) {
            for (int j = 0; j <= 5; ++j) {
                CHECK_NEAR((patch.at(i / 5.0, j / 5.0) - turned.at(i / 5.0, j / 5.0)).length(), 0.0, 1e-10);
            }
        }
        // A side that does not reach its corner.
        CHECK_THROWS(nurbs::coons(bottom, top, left, right.transformed(Mat4::translation({0.0, 0.0, 0.3}))));
    }

    // One curve moved along another: the patch is that surface.
    {
        const Curve c = nurbs::interpolate({{0, 0, 0}, {1, 0.3, 0.5}, {2, -0.2, 0.8}, {3, 0, 0.1}});
        const Curve d = nurbs::interpolate({{0, 0, 0}, {0.2, 1, 0.4}, {-0.1, 2, 0.3}, {0.3, 3, 1.0}});
        const Vec3 alongC = c.at(c.last()) - c.at(c.first());
        const Vec3 alongD = d.at(d.last()) - d.at(d.first());
        const Surface patch = nurbs::coons(c, c.transformed(Mat4::translation(alongD)), d,
                                           d.transformed(Mat4::translation(alongC)));
        for (int i = 0; i <= 6; ++i) {
            for (int j = 0; j <= 6; ++j) {
                const Vec3 expected = c.at(c.first() + (c.last() - c.first()) * i / 6.0) +
                                      d.at(d.first() + (d.last() - d.first()) * j / 6.0) - c.at(c.first());
                CHECK_NEAR((patch.at(i / 6.0, j / 6.0) - expected).length(), 0.0, 1e-10);
            }
        }
    }

    // Sides that are arcs are rational, so they are drawn again: close, not exact.
    {
        const Curve bottom = nurbs::arc({0, 0, 0}, {2, 0, 0}, {0, 0, 2}, 0.0, kPi);   // from (2,0,0) over the top to (-2,0,0)
        const Curve top = nurbs::arc({0, 5, 0}, {2, 0, 0}, {0, 0, 2}, 0.0, kPi);
        const Surface vault = nurbs::coons(bottom, top, nurbs::line({2, 0, 0}, {2, 5, 0}), nurbs::line({-2, 0, 0}, {-2, 5, 0}));
        double worst = 0.0;
        for (int i = 0; i <= 12; ++i) {
            for (int j = 0; j <= 4; ++j) {
                const Vec3 p = vault.at(i / 12.0, j / 4.0);
                worst = std::max(worst, std::abs(std::hypot(p.x, p.z) - 2.0));
                CHECK_NEAR(p.y, 5.0 * j / 4.0, 1e-9);
            }
        }
        CHECK(worst < 2e-4);
        nurbs::NetworkOptions finer;
        finer.fit = 1e-7;
        const Surface better = nurbs::coons(bottom, top, nurbs::line({2, 0, 0}, {2, 5, 0}), nurbs::line({-2, 0, 0}, {-2, 5, 0}), finer);
        double less = 0.0;
        for (int i = 0; i <= 12; ++i) less = std::max(less, std::abs(std::hypot(better.at(i / 12.0, 0.5).x, better.at(i / 12.0, 0.5).z) - 2.0));
        CHECK(less < 1e-6);
    }

    // A network cut out of a surface: every curve of it lies in the result,
    // and the more curves, the closer the result is to the surface.
    {
        std::vector<std::vector<Vec3>> grid;
        for (int i = 0; i <= 8; ++i) {
            grid.emplace_back();
            for (int j = 0; j <= 8; ++j) grid.back().push_back({i * 1.0, j * 1.0, std::sin(i * 0.9) * std::cos(j * 0.7)});
        }
        const Surface hills = nurbs::interpolate(grid);
        const auto along = [&](double s, bool u) {
            return u ? hills.firstU() + (hills.lastU() - hills.firstU()) * s
                     : hills.firstV() + (hills.lastV() - hills.firstV()) * s;
        };
        double before = 1e300;
        for (const int count : {3, 5, 9}) {
            std::vector<Curve> profiles, guides;
            for (int k = 0; k < count; ++k) {
                profiles.push_back(hills.isoV(along(k / (count - 1.0), false)));
                guides.push_back(hills.isoU(along(k / (count - 1.0), true)));
            }
            const nurbs::CurveNetwork net = nurbs::gordonNetwork(profiles, guides);
            CHECK(static_cast<int>(net.guideU.size()) == count && static_cast<int>(net.profileV.size()) == count);
            for (int k = 0; k < count; ++k) {
                CHECK_NEAR(offIso(profiles[static_cast<std::size_t>(k)], net.surface.isoV(net.profileV[static_cast<std::size_t>(k)])), 0.0, 1e-9);
                CHECK_NEAR(offIso(guides[static_cast<std::size_t>(k)], net.surface.isoU(net.guideU[static_cast<std::size_t>(k)])), 0.0, 1e-9);
            }
            double worst = 0.0;
            for (int i = 0; i <= 16; ++i) {
                for (int j = 0; j <= 16; ++j) {
                    worst = std::max(worst, distanceTo(net.surface, hills.at(along(i / 16.0, true), along(j / 16.0, false))));
                }
            }
            CHECK(worst < before * 0.6);
            before = worst;
        }
        CHECK(before < 0.02);
    }

    // Curves drawn independently, each with its own parameters, some the
    // other way round, running on past the outer curves: the surface still
    // passes through all of them, between the outer ones.
    {
        const auto height = [](double x, double y) { return 0.4 * std::sin(0.5 * x) + 0.05 * y * y - 0.02 * x * y; };
        std::vector<Curve> profiles, guides;
        const double ys[] = {0.0, 1.5, 2.5, 4.0};
        const double xs[] = {0.0, 2.0, 3.0, 6.0};
        for (int k = 0; k < 4; ++k) {
            std::vector<Vec3> points;
            for (int i = -1; i <= 8 + k; ++i) {  // more points on some, and past both ends
                const double s = static_cast<double>(i) / (7 + k);
                const double x = 6.0 * (k % 2 == 0 ? s : s * s * (3.0 - 2.0 * s) + 0.0) ;
                points.push_back({x, ys[k], height(x, ys[k])});
            }
            if (k == 2) std::reverse(points.begin(), points.end());
            profiles.push_back(nurbs::interpolate(points));
        }
        for (int l = 0; l < 4; ++l) {
            std::vector<Vec3> points;
            for (int j = 0; j <= 9; ++j) {
                const double y = 4.0 * std::pow(j / 9.0, 1.0 + 0.3 * l);
                points.push_back({xs[l], y, height(xs[l], y)});
            }
            if (l == 1) std::reverse(points.begin(), points.end());
            guides.push_back(nurbs::interpolate(points));
        }
        nurbs::NetworkOptions options;
        options.tolerance = 2e-3;  // the curves are fits of the same shape, not the same curve
        const nurbs::CurveNetwork net = nurbs::gordonNetwork(profiles, guides, options);
        // The surface ends at the outer curves.
        CHECK_NEAR(net.surface.at(0.0, 0.0).x, 0.0, 1e-3);
        CHECK_NEAR(net.surface.at(1.0, 1.0).x, 6.0, 1e-3);
        CHECK_NEAR(net.surface.at(1.0, 1.0).y, 4.0, 1e-3);
        for (const Curve& guide : guides) CHECK(offSurface(guide, net.surface) < 3e-3);
        for (std::size_t k = 0; k < 4; ++k) {
            // The stretch of the profile between the outer guides.
            const Curve iso = net.surface.isoV(net.profileV[k]);
            double worst = 0.0;
            for (int i = 0; i <= 30; ++i) {
                const Vec3 p = iso.at(i / 30.0);
                worst = std::max(worst, (profiles[k].at(profiles[k].closestParameter(p)) - p).length());
            }
            CHECK(worst < 3e-3);
        }
        // And it is the shape the curves were taken from.
        double worst = 0.0;
        for (int i = 0; i <= 12; ++i) {
            for (int j = 0; j <= 12; ++j) {
                const Vec3 p = net.surface.at(i / 12.0, j / 12.0);
                worst = std::max(worst, std::abs(p.z - height(p.x, p.y)));
            }
        }
        CHECK(worst < 0.02);
        nurbs::NetworkOptions more = options;
        more.samples = 24;
        const Surface finer = nurbs::gordon(profiles, guides, more);
        for (const Curve& guide : guides) CHECK(offSurface(guide, finer) < 3e-3);
    }

    // What is not a network.
    const Curve one = nurbs::line({0, 0, 0}, {1, 0, 0});
    const Curve two = nurbs::line({0, 1, 0}, {1, 1, 0});
    CHECK_THROWS(nurbs::gordon({one}, {nurbs::line({0, 0, 0}, {0, 1, 0}), nurbs::line({1, 0, 0}, {1, 1, 0})}));
    CHECK_THROWS(nurbs::gordon({one, two}, {nurbs::line({0, 0, 0}, {0, 1, 0}), nurbs::line({1, 0, 1}, {1, 1, 1})}));
    nurbs::NetworkOptions few;
    few.samples = 1;
    CHECK_THROWS(nurbs::gordon({one, two}, {nurbs::line({0, 0, 0}, {0, 1, 0}), nurbs::line({1, 0, 0}, {1, 1, 0})}, few));
}

TEST(nurbs_offsets_and_extensions) {
    // ---- offsets
    // A flat patch moves along its normal.
    {
        const Surface plate = nurbs::bilinear({0, 0, 0}, {4, 0, 0}, {0, 3, 0}, {4, 3, 0});
        const Surface up = nurbs::offset(plate, 0.5);
        const Vec3 n = plate.normal(0.5, 0.5);
        for (int i = 0; i <= 4; ++i) {
            for (int j = 0; j <= 4; ++j) {
                CHECK_NEAR((up.at(i / 4.0, j / 4.0) - plate.at(i / 4.0, j / 4.0) - n * 0.5).length(), 0.0, 1e-9);
            }
        }
        CHECK_NEAR((nurbs::offset(plate, 0.0).at(0.3, 0.7) - plate.at(0.3, 0.7)).length(), 0.0, 1e-15);
    }
    // A cylinder and a sphere become wider or narrower by the distance;
    // further in than the axis they would fold.
    {
        const Surface tube = nurbs::cylinder(kOrigin, kZ, 2.0, 5.0);
        const Vec3 at = tube.at(0.3, 0.4);
        const double outwards = dot(tube.normal(0.3, 0.4), Vec3{at.x, at.y, 0.0}) > 0.0 ? 1.0 : -1.0;
        for (const double d : {0.5, -0.5}) {
            const Surface shell = nurbs::offset(tube, d);
            CHECK(!shell.rational());
            CHECK_NEAR(shell.firstU(), tube.firstU(), 0.0);
            CHECK_NEAR(shell.lastV(), tube.lastV(), 0.0);
            double worst = 0.0;
            for (int i = 0; i <= 40; ++i) {
                for (int j = 0; j <= 4; ++j) {
                    const Vec3 p = shell.at(tube.firstU() + (tube.lastU() - tube.firstU()) * i / 40.0,
                                            tube.firstV() + (tube.lastV() - tube.firstV()) * j / 4.0);
                    worst = std::max(worst, std::abs(std::hypot(p.x, p.y) - (2.0 + outwards * d)));
                }
            }
            CHECK(worst < 2e-5);
        }
        CHECK_THROWS(nurbs::offset(tube, -outwards * 3.0));
        nurbs::OffsetOptions fine;
        fine.tolerance = 1e-8;
        const Vec3 q = nurbs::offset(tube, 0.5, fine).at(0.37, 0.61);
        CHECK_NEAR(std::hypot(q.x, q.y), 2.0 + outwards * 0.5, 1e-7);

        const Surface ball = nurbs::sphere({1.0, 2.0, 3.0}, 4.0);
        const Vec3 b = ball.at(0.3, 0.4) - Vec3{1.0, 2.0, 3.0};
        const double out = dot(ball.normal(0.3, 0.4), b) > 0.0 ? 1.0 : -1.0;
        const Surface skin = nurbs::offset(ball, out * 0.25);
        double worst = 0.0;
        for (int i = 0; i <= 24; ++i) {
            for (int j = 0; j <= 24; ++j) {  // from pole to pole
                const Vec3 p = skin.at(ball.firstU() + (ball.lastU() - ball.firstU()) * i / 24.0,
                                       ball.firstV() + (ball.lastV() - ball.firstV()) * j / 24.0);
                worst = std::max(worst, std::abs((p - Vec3{1.0, 2.0, 3.0}).length() - 4.25));
            }
        }
        CHECK(worst < 5e-5);
    }
    // A free-form surface: every point of the offset is the distance away
    // from the surface, on the side the normal points to.
    {
        std::vector<std::vector<Vec3>> grid;
        for (int i = 0; i <= 6; ++i) {
            grid.emplace_back();
            for (int j = 0; j <= 6; ++j) grid.back().push_back({i * 1.0, j * 1.0, 0.5 * std::sin(i * 0.8) * std::cos(j * 0.6)});
        }
        const Surface hills = nurbs::interpolate(grid);
        for (const double d : {0.3, -0.3}) {
            const Surface shell = nurbs::offset(hills, d);
            double worst = 0.0;
            for (int i = 1; i < 12; ++i) {
                for (int j = 1; j < 12; ++j) {
                    const double u = hills.firstU() + (hills.lastU() - hills.firstU()) * i / 12.0;
                    const double v = hills.firstV() + (hills.lastV() - hills.firstV()) * j / 12.0;
                    const Vec3 p = shell.at(u, v);
                    worst = std::max(worst, std::abs(distanceTo(hills, p) - 0.3));
                    CHECK(dot(p - hills.at(u, v), hills.normal(u, v)) * d > 0.0);
                }
            }
            CHECK(worst < 2e-5);
        }
        CHECK_THROWS(nurbs::offset(hills, 0.3, nurbs::OffsetOptions{-1.0}));
    }
    // Curves in a plane: a circle grows or shrinks, a line moves sideways.
    {
        const Curve ring = nurbs::circle({1.0, 1.0, 0.0}, kZ, 3.0);
        const Vec3 start = ring.at(ring.first()) - Vec3{1.0, 1.0, 0.0};
        const double turn = dot(cross(start, ring.tangent(ring.first())), kZ) > 0.0 ? 1.0 : -1.0;  // anticlockwise?
        for (const double d : {0.5, -1.0}) {
            const Curve other = nurbs::offset(ring, d, kZ);
            double worst = 0.0;
            for (int i = 0; i <= 60; ++i) {
                const Vec3 p = other.at(other.first() + (other.last() - other.first()) * i / 60.0);
                worst = std::max(worst, std::abs(std::hypot(p.x - 1.0, p.y - 1.0) - (3.0 + turn * d)));
                CHECK_NEAR(p.z, 0.0, 1e-12);
            }
            CHECK(worst < 1e-5);
        }
        CHECK_THROWS(nurbs::offset(ring, -turn * 4.0, kZ));
        const Curve moved = nurbs::offset(nurbs::line({0, 0, 0}, {4, 0, 0}), 1.0, kZ);
        CHECK_NEAR((moved.at(moved.first()) - Vec3{0.0, -1.0, 0.0}).length(), 0.0, 1e-12);
        CHECK_NEAR((moved.at(moved.last()) - Vec3{4.0, -1.0, 0.0}).length(), 0.0, 1e-12);
        CHECK_THROWS(nurbs::offset(nurbs::line({0, 0, 0}, {0, 0, 4}), 1.0, kZ));
    }

    // ---- extensions
    // A polynomial goes on as itself.
    {
        const auto cubic = [](double t) { return Vec3{t, t * t, t * t * t - t}; };
        // (t, t^2, t^3 - t) over 0..1, as a Bezier curve.
        const Curve piece = nurbs::bezier({{0, 0, 0}, {1.0 / 3.0, 0, -1.0 / 3.0}, {2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0}, {1, 1, 0}});
        CHECK_NEAR((piece.at(0.4) - cubic(0.4)).length(), 0.0, 1e-12);
        const double speed = piece.derivatives(piece.last(), 1)[1].length();
        const Curve longer = nurbs::extend(piece, 2.0);
        CHECK(longer.points.size() == piece.points.size());
        CHECK_NEAR(longer.first(), piece.first(), 0.0);
        CHECK_NEAR(longer.last(), piece.last() + 2.0 / speed, 1e-12);
        for (int i = 0; i <= 10; ++i) {
            const double t = piece.first() + (piece.last() - piece.first()) * i / 10.0;
            CHECK_NEAR((longer.at(t) - piece.at(t)).length(), 0.0, 1e-12);
        }
        // It is a cubic in x: wherever the longer piece is, it is on the curve.
        for (int i = 0; i <= 10; ++i) {
            const Vec3 p = longer.at(longer.first() + (longer.last() - longer.first()) * i / 10.0);
            CHECK_NEAR((p - cubic(p.x)).length(), 0.0, 1e-9);
        }
        CHECK(longer.at(longer.last()).x > 1.2);
        const Curve earlier = nurbs::extend(piece, 1.0, false);
        CHECK_NEAR(earlier.last(), piece.last(), 1e-12);
        CHECK(earlier.first() < piece.first());
        CHECK(earlier.at(earlier.first()).x < -0.1);
        const Vec3 e = earlier.at(earlier.first());
        CHECK_NEAR((e - cubic(e.x)).length(), 0.0, 1e-9);
        CHECK_NEAR((earlier.at(piece.first() + 0.3) - piece.at(piece.first() + 0.3)).length(), 0.0, 1e-9);
    }
    // A spline of several spans keeps its old part and its smoothness.
    {
        const Curve wavy = nurbs::interpolate({{0, 0, 0}, {1, 1, 0}, {2, -0.5, 0.3}, {3, 0.8, 0.1}, {4, 0, 0}, {5, 0.6, -0.2}});
        const Curve longer = nurbs::extend(wavy, 1.5);
        CHECK(longer.points.size() == wavy.points.size());  // the knot put in is taken out again
        for (int i = 0; i <= 20; ++i) {
            const double t = wavy.first() + (wavy.last() - wavy.first()) * i / 20.0;
            CHECK_NEAR((longer.at(t) - wavy.at(t)).length(), 0.0, 1e-9);
        }
        const double b = wavy.last();
        const std::vector<Vec3> before = longer.derivatives(b - 1e-6, 3), after = longer.derivatives(b + 1e-6, 3);
        CHECK_NEAR((before[3] - after[3]).length(), 0.0, 1e-6 * before[3].length() + 1e-9);
        CHECK(longer.length() > wavy.length() + 0.5);  // "about": the curve speeds up or slows down

        // Straight on: exactly the length, along the tangent.
        const Curve straight = nurbs::extend(wavy, 1.5, true, nurbs::Extension::Tangent);
        const Vec3 end = wavy.at(b), along = wavy.tangent(b);
        CHECK_NEAR((straight.at(straight.last()) - (end + along * 1.5)).length(), 0.0, 1e-9);
        CHECK_NEAR(straight.length() - wavy.length(), 1.5, 1e-6);
        CHECK_NEAR((straight.at(0.5 * (b + straight.last())) - (end + along * 0.75)).length(), 0.0, 1e-9);
        CHECK_NEAR((straight.tangent(b - 1e-9) - straight.tangent(b + 1e-9)).length(), 0.0, 1e-6);
        const Curve backwards = nurbs::extend(wavy, 2.0, false, nurbs::Extension::Tangent);
        CHECK_NEAR((backwards.at(backwards.first()) - (wavy.at(wavy.first()) - wavy.tangent(wavy.first()) * 2.0)).length(), 0.0, 1e-9);
        CHECK_THROWS(nurbs::extend(wavy, 0.0));
    }
    // An arc stays on its circle.
    {
        const Curve quarter = nurbs::arc({0, 0, 0}, {2, 0, 0}, {0, 2, 0}, 0.0, kPi / 2.0);
        const Curve more = nurbs::extend(quarter, 1.0);
        for (int i = 0; i <= 20; ++i) {
            const Vec3 p = more.at(more.first() + (more.last() - more.first()) * i / 20.0);
            CHECK_NEAR(std::hypot(p.x, p.y), 2.0, 1e-9);
        }
        CHECK(more.at(more.last()).x < -0.3);
    }
    // Surfaces: a cylinder made taller, a free-form sheet made wider on
    // every side.
    {
        const Surface tube = nurbs::cylinder(kOrigin, kZ, 2.0, 5.0);
        // Which of its parameters runs along the axis.
        const bool vIsHeight = std::abs(tube.at(tube.firstU(), tube.lastV()).z - tube.at(tube.firstU(), tube.firstV()).z) > 1.0;
        const nurbs::SurfaceEdge top = vIsHeight ? nurbs::SurfaceEdge::LastV : nurbs::SurfaceEdge::LastU;
        const nurbs::SurfaceEdge bottom = vIsHeight ? nurbs::SurfaceEdge::FirstV : nurbs::SurfaceEdge::FirstU;
        for (const nurbs::Extension mode : {nurbs::Extension::Natural, nurbs::Extension::Tangent}) {
            const Surface taller = nurbs::extend(nurbs::extend(tube, top, 1.5, mode), bottom, 0.5, mode);
            double low = 1e300, high = -1e300;
            for (int i = 0; i <= 16; ++i) {
                for (int j = 0; j <= 16; ++j) {
                    const Vec3 p = taller.at(taller.firstU() + (taller.lastU() - taller.firstU()) * i / 16.0,
                                             taller.firstV() + (taller.lastV() - taller.firstV()) * j / 16.0);
                    CHECK_NEAR(std::hypot(p.x, p.y), 2.0, 1e-9);
                    low = std::min(low, p.z);
                    high = std::max(high, p.z);
                }
            }
            CHECK_NEAR(low, -0.5, 1e-9);
            CHECK_NEAR(high, 6.5, 1e-9);
        }

        std::vector<std::vector<Vec3>> grid;
        for (int i = 0; i <= 5; ++i) {
            grid.emplace_back();
            for (int j = 0; j <= 5; ++j) grid.back().push_back({i * 1.0, j * 1.0, 0.3 * std::sin(i * 0.7 + j * 0.5)});
        }
        const Surface sheet = nurbs::interpolate(grid);
        Surface wider = sheet;
        for (const nurbs::SurfaceEdge edge : {nurbs::SurfaceEdge::FirstU, nurbs::SurfaceEdge::LastU,
                                              nurbs::SurfaceEdge::FirstV, nurbs::SurfaceEdge::LastV}) {
            wider = nurbs::extend(wider, edge, 0.8);
        }
        CHECK(wider.countU == sheet.countU && wider.countV == sheet.countV);
        CHECK(wider.firstU() < sheet.firstU() && wider.lastU() > sheet.lastU());
        CHECK(wider.firstV() < sheet.firstV() && wider.lastV() > sheet.lastV());
        for (int i = 0; i <= 8; ++i) {
            for (int j = 0; j <= 8; ++j) {
                const double u = sheet.firstU() + (sheet.lastU() - sheet.firstU()) * i / 8.0;
                const double v = sheet.firstV() + (sheet.lastV() - sheet.firstV()) * j / 8.0;
                CHECK_NEAR((wider.at(u, v) - sheet.at(u, v)).length(), 0.0, 1e-9);
            }
        }
        const Vec3 corner = wider.at(wider.firstU(), wider.firstV()), far = wider.at(wider.lastU(), wider.lastV());
        CHECK(corner.x < -0.5 && corner.y < -0.5 && far.x > 5.5 && far.y > 5.5);
        // Straight on: the new strip is ruled, and meets the old sheet without a kink.
        const Surface flatOn = nurbs::extend(sheet, nurbs::SurfaceEdge::LastU, 1.0, nurbs::Extension::Tangent);
        const double v = 0.5 * (sheet.firstV() + sheet.lastV());
        const Vec3 a = flatOn.at(sheet.lastU(), v), c = flatOn.at(flatOn.lastU(), v);
        CHECK_NEAR((flatOn.at(0.5 * (sheet.lastU() + flatOn.lastU()), v) - (a + c) * 0.5).length(), 0.0, 1e-9);
        CHECK_NEAR((flatOn.normal(sheet.lastU() - 1e-9, v) - flatOn.normal(sheet.lastU() + 1e-9, v)).length(), 0.0, 1e-6);
        CHECK_NEAR((flatOn.at(sheet.firstU() + 0.3, v) - sheet.at(sheet.firstU() + 0.3, v)).length(), 0.0, 1e-12);
        CHECK_THROWS(nurbs::extend(sheet, nurbs::SurfaceEdge::LastU, -1.0));
    }
}

namespace {

// How well a surface joins another along one of its own edges (v = 0 or
// v = 1): the largest gap, and the largest angle between the normals.
struct Joint {
    double gap = 0.0;
    double angle = 0.0;
};

Joint jointOf(const Surface& strip, double v, const Surface& other) {
    Joint joint;
    for (int i = 0; i <= 24; ++i) {
        const double u = strip.firstU() + (strip.lastU() - strip.firstU()) * (0.02 + 0.96 * i / 24.0);
        const Vec3 p = strip.at(u, v);
        const std::pair<double, double> uv = other.closestParameters(p);
        joint.gap = std::max(joint.gap, (other.at(uv.first, uv.second) - p).length());
        const double cosine = std::abs(dot(strip.normal(u, v), other.normal(uv.first, uv.second)));
        joint.angle = std::max(joint.angle, std::acos(std::min(1.0, cosine)));
    }
    return joint;
}

// The radius of the circle through three points.
double radiusThrough(const Vec3& a, const Vec3& b, const Vec3& c) {
    return (b - a).length() * (c - b).length() * (a - c).length() / (2.0 * cross(b - a, c - a).length());
}

}  // namespace

TEST(nurbs_blends_and_fillets) {
    // ---- blends
    const Surface floor = nurbs::bilinear({0, 0, 0}, {2, 0, 0}, {0, 3, 0}, {2, 3, 0});
    const Surface ramp = nurbs::bilinear({3, 0, 0.5}, {5, 0, 2.5}, {3, 3, 0.5}, {5, 3, 2.5});
    {
        const Surface bridge = nurbs::blend(floor, nurbs::SurfaceEdge::LastU, ramp, nurbs::SurfaceEdge::FirstU);
        const Joint atFloor = jointOf(bridge, 0.0, floor), atRamp = jointOf(bridge, 1.0, ramp);
        CHECK_NEAR(atFloor.gap, 0.0, 1e-9);
        CHECK_NEAR(atRamp.gap, 0.0, 1e-9);
        CHECK_NEAR(atFloor.angle, 0.0, 1e-7);
        CHECK_NEAR(atRamp.angle, 0.0, 1e-7);
        // It leaves the floor going on in x, level, and arrives going up the ramp.
        const nurbs::SurfacePoint start = bridge.evaluate(0.5, 0.0), end = bridge.evaluate(0.5, 1.0);
        CHECK_NEAR((start.dv.normalized() - kX).length(), 0.0, 1e-9);
        CHECK_NEAR((end.dv.normalized() - Vec3{1.0, 0.0, 1.0}.normalized()).length(), 0.0, 1e-9);
        CHECK_NEAR(bridge.at(0.25, 0.0).y, 0.75, 1e-9);
        // The second edge given the other way round: the same surface.
        const Surface again = nurbs::blend(floor, nurbs::SurfaceEdge::LastU, ramp.reversedV(), nurbs::SurfaceEdge::FirstU);
        for (int i = 0; i <= 4; ++i) {
            for (int j = 0; j <= 4; ++j) {
                CHECK_NEAR((bridge.at(i / 4.0, j / 4.0) - again.at(i / 4.0, j / 4.0)).length(), 0.0, 1e-9);
            }
        }
        // More tension, a fuller curve: further along x before it rises.
        nurbs::BlendOptions full;
        full.tensionA = 2.0;
        full.tensionB = 2.0;
        const Surface fuller = nurbs::blend(floor, nurbs::SurfaceEdge::LastU, ramp, nurbs::SurfaceEdge::FirstU, full);
        CHECK(fuller.at(0.5, 0.3).z < bridge.at(0.5, 0.3).z);
        CHECK_NEAR(jointOf(fuller, 1.0, ramp).angle, 0.0, 1e-7);
        nurbs::BlendOptions none;
        none.tensionA = 0.0;
        CHECK_THROWS(nurbs::blend(floor, nurbs::SurfaceEdge::LastU, ramp, nurbs::SurfaceEdge::FirstU, none));
    }
    // Between free-form sheets, by other edges.
    {
        std::vector<std::vector<Vec3>> left, right;
        for (int i = 0; i <= 5; ++i) {
            left.emplace_back();
            right.emplace_back();
            for (int j = 0; j <= 5; ++j) {
                left.back().push_back({i * 1.0, j * 1.0, 0.3 * std::sin(i * 0.7 + j * 0.5)});
                right.back().push_back({j * 1.0 - 0.3, 7.0 + i * 1.0, 1.0 + 0.2 * std::cos(i * 0.6) * (1.0 + 0.1 * j)});
            }
        }
        const Surface near = nurbs::interpolate(left), far = nurbs::interpolate(right);
        // The far sheet's u runs away in y, so its near edge is FirstU; the near sheet ends at LastV.
        const Surface bridge = nurbs::blend(near, nurbs::SurfaceEdge::LastV, far, nurbs::SurfaceEdge::FirstU);
        const Joint a = jointOf(bridge, 0.0, near), b = jointOf(bridge, 1.0, far);
        CHECK(a.gap < 2e-5 && b.gap < 2e-5);
        CHECK(a.angle < 1e-4 && b.angle < 1e-4);
    }
    // From the rim of a wide cylinder to the rim of a narrow one above it.
    {
        const Surface wide = nurbs::cylinder(kOrigin, kZ, 2.0, 3.0);
        const Surface narrow = nurbs::cylinder({0.0, 0.0, 5.0}, kZ, 1.0, 2.0);
        const bool vIsHeight = std::abs(wide.at(wide.firstU(), wide.lastV()).z - wide.at(wide.firstU(), wide.firstV()).z) > 1.0;
        const Surface neck = nurbs::blend(wide, vIsHeight ? nurbs::SurfaceEdge::LastV : nurbs::SurfaceEdge::LastU,
                                          narrow, vIsHeight ? nurbs::SurfaceEdge::FirstV : nurbs::SurfaceEdge::FirstU);
        const Joint a = jointOf(neck, 0.0, wide), b = jointOf(neck, 1.0, narrow);
        CHECK(a.gap < 2e-5 && b.gap < 2e-5);
        CHECK(a.angle < 1e-4 && b.angle < 1e-4);
        for (int i = 0; i <= 12; ++i) {  // round all the way, narrowing evenly
            const Vec3 p = neck.at(i / 12.0, 0.5);
            CHECK_NEAR(std::hypot(p.x, p.y), 1.5, 1e-4);
            CHECK_NEAR(p.z, 4.0, 1e-4);
        }
    }

    // ---- fillets
    // A floor and a wall: a quarter of a cylinder in the corner.
    {
        const Surface ground = nurbs::bilinear({-4, 0, 0}, {4, 0, 0}, {-4, 5, 0}, {4, 5, 0});  // normal +z
        const Surface wall = nurbs::bilinear({0, -1, -3}, {0, 6, -3}, {0, -1, 3}, {0, 6, 3});  // normal +x
        CHECK_NEAR((ground.normal(0.5, 0.5) - kZ).length(), 0.0, 1e-12);
        CHECK_NEAR((wall.normal(0.5, 0.5) - kX).length(), 0.0, 1e-12);
        for (const bool below : {false, true}) {
            nurbs::FilletOptions options;
            options.flipA = below;
            const std::vector<nurbs::Fillet> made = nurbs::fillet(ground, wall, 1.0, options);
            CHECK(made.size() == 1 && !made.front().closed);
            const nurbs::Fillet& f = made.front();
            const double side = below ? -1.0 : 1.0;
            for (int i = 0; i <= 10; ++i) {
                for (int j = 0; j <= 10; ++j) {
                    const Vec3 p = f.surface.at(i / 10.0, j / 10.0);
                    CHECK_NEAR(std::hypot(p.x - 1.0, p.z - side), 1.0, 1e-6);
                    CHECK(p.x >= -1e-6 && p.x <= 1.0 + 1e-6 && p.z * side >= -1e-6);
                }
            }
            for (const Vec3& p : f.onA) CHECK_NEAR((Vec3{p.x, 0.0, p.z} - Vec3{1.0, 0.0, 0.0}).length(), 0.0, 1e-6);
            for (const Vec3& p : f.onB) CHECK_NEAR((Vec3{p.x, 0.0, p.z} - Vec3{0.0, 0.0, side}).length(), 0.0, 1e-6);
            CHECK(jointOf(f.surface, 0.0, ground).angle < 1e-5);
            CHECK(jointOf(f.surface, 1.0, wall).angle < 1e-5);
            // The line of contact cuts the floor in two.
            const std::vector<nurbs::TrimmedSurface> parts = nurbs::split(ground, {f.uvA});
            CHECK(parts.size() == 2);
            if (parts.size() == 2) {
                CHECK_NEAR(std::min(parts[0].area(), parts[1].area()), 15.0, 1e-4);
                CHECK_NEAR(std::max(parts[0].area(), parts[1].area()), 25.0, 1e-4);
            }
        }
        CHECK_THROWS(nurbs::fillet(ground, wall, 0.0));
        // A wall too far away for the ball to touch both.
        const Surface away = nurbs::bilinear({0, 20, -3}, {0, 26, -3}, {0, 20, 3}, {0, 26, 3});
        CHECK(nurbs::fillet(ground, away, 1.0).empty());
    }
    // A post standing on a plate: part of a torus round its foot.
    {
        const Surface plate = nurbs::bilinear({-5, -5, 0}, {5, -5, 0}, {-5, 5, 0}, {5, 5, 0});
        const Surface post = nurbs::cylinder({0.0, 0.0, -1.0}, kZ, 2.0, 5.0);
        const Vec3 at = post.at(0.3, 0.4);
        nurbs::FilletOptions options;
        options.flipB = dot(post.normal(0.3, 0.4), Vec3{at.x, at.y, 0.0}) < 0.0;  // the ball outside the post
        const std::vector<nurbs::Fillet> made = nurbs::fillet(plate, post, 0.5, options);
        CHECK(made.size() == 1 && made.front().closed);
        const nurbs::Fillet& f = made.front();
        double worst = 0.0;
        for (int i = 0; i <= 48; ++i) {
            for (int j = 0; j <= 6; ++j) {
                const Vec3 p = f.surface.at(i / 48.0, j / 6.0);
                worst = std::max(worst, std::abs(std::hypot(std::hypot(p.x, p.y) - 2.5, p.z - 0.5) - 0.5));
            }
        }
        CHECK(worst < 3e-4);
        for (const Vec3& p : f.onA) CHECK_NEAR(std::hypot(p.x, p.y), 2.5, 1e-4);
        for (const Vec3& p : f.onB) CHECK_NEAR(p.z, 0.5, 1e-4);
        // What the plate loses under the post and its fillet.
        const std::vector<nurbs::TrimmedSurface> parts = nurbs::split(plate, {f.uvA});
        CHECK(parts.size() == 2);
        if (parts.size() == 2) CHECK_NEAR(std::min(parts[0].area(), parts[1].area()), kPi * 2.5 * 2.5, 2e-3);
    }
    // Two free-form surfaces: the fillet lies on both along its edges,
    // tangent to them, and is round across with the radius.
    {
        std::vector<std::vector<Vec3>> grid;
        for (int i = 0; i <= 6; ++i) {
            grid.emplace_back();
            for (int j = 0; j <= 6; ++j) grid.back().push_back({i * 1.0, j * 1.0, 0.3 * std::sin(i * 0.8) * std::cos(j * 0.6)});
        }
        const Surface hills = nurbs::interpolate(grid);
        std::vector<std::vector<Vec3>> other;
        for (int i = 0; i <= 4; ++i) {
            other.emplace_back();
            for (int j = 0; j <= 4; ++j) {
                other.back().push_back({3.0 + 0.2 * std::sin(j * 0.9) + 0.25 * (i - 2), -1.0 + j * 2.0, -2.0 + i * 1.0});
            }
        }
        const Surface fin = nurbs::interpolate(other);  // stands across the hills, leaning
        const std::vector<nurbs::Fillet> made = nurbs::fillet(hills, fin, 0.4);
        CHECK(made.size() == 1);
        if (made.size() == 1) {
            const nurbs::Fillet& f = made.front();
            const Joint a = jointOf(f.surface, 0.0, hills), b = jointOf(f.surface, 1.0, fin);
            CHECK(a.gap < 2e-4 && b.gap < 2e-4);
            CHECK(a.angle < 2e-3 && b.angle < 2e-3);
            for (int i = 1; i < 10; ++i) {
                const double u = i / 10.0;
                CHECK_NEAR(radiusThrough(f.surface.at(u, 0.0), f.surface.at(u, 0.5), f.surface.at(u, 1.0)), 0.4, 2e-3);
                CHECK_NEAR(radiusThrough(f.surface.at(u, 0.2), f.surface.at(u, 0.6), f.surface.at(u, 0.9)), 0.4, 2e-3);
            }
            CHECK(f.onA.size() == f.uvA.size() && f.onB.size() == f.uvB.size() && f.onA.size() >= 2);
        }
    }
}

TEST(nurbs_shells) {
    nurbs::SectionOptions loose;
    loose.tolerance = 1e-4;

    // Six plates: a box, whichever way round the plates were given.
    {
        const Vec3 c[8] = {{0, 0, 0}, {4, 0, 0}, {0, 3, 0}, {4, 3, 0}, {0, 0, 2}, {4, 0, 2}, {0, 3, 2}, {4, 3, 2}};
        std::vector<nurbs::TrimmedSurface> plates;
        const int sides[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 4, 5}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
        for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
        const nurbs::Shell box = nurbs::sew(plates);
        CHECK(box.closed());
        CHECK_NEAR(box.volume(), 24.0, 1e-9);
        CHECK_NEAR(box.area(), 52.0, 1e-9);
        const cad::TriMesh mesh = box.tessellate(3, 3);
        CHECK(mesh.isWatertight());
        const MeshSum sum = sumOf(mesh);
        CHECK(sum.rim == 0 && sum.crowded == 0);
        CHECK_NEAR(sum.area, 52.0, 1e-9);
        // Opposite plates were given facing the same way: one of each pair is turned.
        CHECK(box.reversed[0] != box.reversed[1] && box.reversed[2] != box.reversed[3] && box.reversed[4] != box.reversed[5]);
        // Without its lid it is open, and holds nothing.
        plates.pop_back();
        const nurbs::Shell open = nurbs::sew(plates);
        CHECK(!open.closed() && open.openEdges > 0);
        CHECK_THROWS(open.volume());
        CHECK_NEAR(open.area(), 46.0, 1e-9);
        CHECK(!open.tessellate(2, 2).isWatertight());
    }

    // A whole sphere closes on itself along its seam and at its poles.
    {
        const nurbs::Shell ball = nurbs::sew({nurbs::trimmed(nurbs::sphere({1.0, 2.0, 3.0}, 2.0))});
        CHECK(ball.closed());
        CHECK_NEAR(ball.volume(), 4.0 / 3.0 * kPi * 8.0, 1e-3);
        CHECK_NEAR(ball.area(), 4.0 * kPi * 4.0, 1e-3);
        const cad::TriMesh mesh = ball.tessellate(8, 8);
        CHECK(mesh.isWatertight());
        for (const Vec3& p : mesh.vertices) CHECK_NEAR((p - Vec3{1.0, 2.0, 3.0}).length(), 2.0, 1e-9);
    }

    // A can: the stretch of a tube between two plates, and the two discs
    // the tube cuts out of them.
    {
        const Surface tube = nurbs::cylinder({0.3, 0.2, -1.0}, kZ, 2.0, 7.0);
        const Surface lower = nurbs::bilinear({-4, -4, 0}, {4, -4, 0}, {-4, 4, 0}, {4, 4, 0});
        const Surface upper = nurbs::bilinear({-4, -4, 5}, {4, -4, 5}, {-4, 4, 5}, {4, 4, 5});
        const std::vector<nurbs::IntersectionCurve> atLower = nurbs::intersect(tube, lower, loose);
        const std::vector<nurbs::IntersectionCurve> atUpper = nurbs::intersect(tube, upper, loose);
        std::vector<nurbs::UvPath> cuts = nurbs::cutsOf(tube, atLower);
        for (const nurbs::UvPath& cut : nurbs::cutsOf(tube, atUpper)) cuts.push_back(cut);
        std::vector<nurbs::TrimmedSurface> faces;
        for (const nurbs::TrimmedSurface& piece : nurbs::split(tube, cuts)) {
            const Vec3 p = piece.tessellate(2, 2).vertices.front();
            bool between = true;
            for (const Vec3& v : piece.tessellate(2, 2).vertices) between = between && v.z > -1e-6 && v.z < 5.0 + 1e-6;
            (void)p;
            if (between) faces.push_back(piece);
        }
        CHECK(faces.size() == 1);
        for (const auto& plateAndCurves : {std::make_pair(&lower, &atLower), std::make_pair(&upper, &atUpper)}) {
            for (const nurbs::TrimmedSurface& piece : nurbs::split(*plateAndCurves.first, *plateAndCurves.second, false)) {
                if (piece.holes.empty()) faces.push_back(piece);
            }
        }
        CHECK(faces.size() == 3);
        const nurbs::Shell can = nurbs::sew(faces);
        CHECK(can.closed());
        CHECK_NEAR(can.volume(), kPi * 4.0 * 5.0, 5e-3);
        CHECK_NEAR(can.area(), 2.0 * kPi * 4.0 + 2.0 * kPi * 2.0 * 5.0, 5e-3);
        const cad::TriMesh mesh = can.tessellate(6, 6);
        CHECK(mesh.isWatertight());
        CHECK_NEAR(sumOf(mesh).area, can.area(), 0.2);
        // Out is out: the discs face down and up.
        for (std::size_t f = 0; f < can.faces.size(); ++f) {
            const nurbs::TrimmedSurface& face = can.faces[f];
            if (face.surface.degreeU != 1) continue;
            const Vec3 n = face.surface.normal(0.5, 0.5) * (can.reversed[f] ? -1.0 : 1.0);
            const double z = face.surface.at(0.5, 0.5).z;
            CHECK_NEAR(n.z, z > 2.5 ? 1.0 : -1.0, 1e-12);
        }
    }

    // A lens: what two spheres have in common, each cut by the other. The
    // caps lie over the seams of the spheres, so they come in halves.
    {
        const Surface one = nurbs::sphere(kOrigin, 5.0);
        const Surface two = nurbs::sphere({6.0, 0.3, 0.2}, 5.0);
        const Vec3 centreTwo{6.0, 0.3, 0.2};
        const std::vector<nurbs::IntersectionCurve> curves = nurbs::intersect(one, two, loose);
        std::vector<nurbs::TrimmedSurface> faces;
        for (const nurbs::TrimmedSurface& piece : nurbs::split(one, curves)) {
            bool inside = true;
            for (const Vec3& v : piece.tessellate(2, 2).vertices) inside = inside && (v - centreTwo).length() < 5.0 + 1e-3;
            if (inside) faces.push_back(piece);
        }
        for (const nurbs::TrimmedSurface& piece : nurbs::split(two, curves, false)) {
            bool inside = true;
            for (const Vec3& v : piece.tessellate(2, 2).vertices) inside = inside && v.length() < 5.0 + 1e-3;
            if (inside) faces.push_back(piece);
        }
        CHECK(faces.size() >= 2);
        const nurbs::Shell lens = nurbs::sew(faces);
        CHECK(lens.closed());
        const double apart = centreTwo.length();
        const double h = 5.0 - apart / 2.0;
        CHECK_NEAR(lens.volume(), 2.0 * kPi * h * h * (15.0 - h) / 3.0, 2e-2);
        CHECK_NEAR(lens.area(), 2.0 * 2.0 * kPi * 5.0 * h, 2e-2);
        CHECK(lens.tessellate(6, 6).isWatertight());
    }
    CHECK_THROWS(nurbs::sew({}));
}

namespace {

int countOf(const std::string& text, const std::string& word) {
    int n = 0;
    for (std::size_t at = text.find(word); at != std::string::npos; at = text.find(word, at + word.size())) ++n;
    return n;
}

// How often each edge of a shell is gone along and against, with the faces
// that are turned over counted the other way.
bool everyEdgeBothWays(const nurbs::Shell& shell, const nurbs::ShellTopology& topology) {
    std::vector<int> along(topology.edges.size(), 0), against(topology.edges.size(), 0);
    for (std::size_t f = 0; f < topology.faces.size(); ++f) {
        for (const nurbs::ShellLoop& loop : topology.faces[f]) {
            for (const std::pair<int, bool>& use : loop.edges) {
                ((use.second != static_cast<bool>(shell.reversed[f])) ? along : against)[static_cast<std::size_t>(use.first)] += 1;
            }
        }
    }
    for (std::size_t e = 0; e < topology.edges.size(); ++e) {
        if (along[e] != 1 || against[e] != 1) return false;
    }
    return true;
}

}  // namespace

TEST(nurbs_shell_topology_and_step) {
    nurbs::SectionOptions loose;
    loose.tolerance = 1e-4;
    // A box: eight corners, twelve edges, six faces of four edges each.
    const Vec3 c[8] = {{0, 0, 0}, {4, 0, 0}, {0, 3, 0}, {4, 3, 0}, {0, 0, 2}, {4, 0, 2}, {0, 3, 2}, {4, 3, 2}};
    const int sides[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 4, 5}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
    std::vector<nurbs::TrimmedSurface> plates;
    for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
    const nurbs::Shell box = nurbs::sew(plates);
    {
        const nurbs::ShellTopology t = box.topology();
        CHECK(t.vertices.size() == 8 && t.edges.size() == 12 && t.faces.size() == 6);
        for (const auto& loops : t.faces) CHECK(loops.size() == 1 && loops.front().edges.size() == 4);
        CHECK(everyEdgeBothWays(box, t));
        for (const nurbs::ShellEdge& edge : t.edges) {
            CHECK_NEAR((edge.points.front() - t.vertices[static_cast<std::size_t>(edge.start)]).length(), 0.0, 1e-12);
            CHECK_NEAR((edge.points.back() - t.vertices[static_cast<std::size_t>(edge.end)]).length(), 0.0, 1e-12);
            const Vec3 d = edge.points.back() - edge.points.front();
            CHECK(std::abs(d.length() - 4.0) < 1e-9 || std::abs(d.length() - 3.0) < 1e-9 || std::abs(d.length() - 2.0) < 1e-9);
        }
        const std::string text = nurbs::stepText(box);
        CHECK(countOf(text, "MANIFOLD_SOLID_BREP(") == 1 && countOf(text, "CLOSED_SHELL(") == 1);
        CHECK(countOf(text, "ADVANCED_FACE(") == 6 && countOf(text, "EDGE_CURVE(") == 12);
        CHECK(countOf(text, "ORIENTED_EDGE(") == 24 && countOf(text, "VERTEX_POINT(") == 8);
        CHECK(countOf(text, "FACE_OUTER_BOUND(") == 6 && countOf(text, "FACE_BOUND(") == 0);
        // The surfaces and edge curves come back out of the file.
        const nurbs::Geometry back = nurbs::parseStep(text);
        CHECK(back.surfaces.size() == 6 && back.curves.size() == 12);
        // And the solid reads as a B-Rep body.
        const std::vector<cad::brep::Body> bodies = cad::brep::parseStep(text);
        CHECK(bodies.size() == 1);
        if (bodies.size() == 1) {
            CHECK(bodies.front().faces.size() == 6 && bodies.front().edges.size() == 12 && bodies.front().vertices.size() == 8);
        }
    }
    // A whole sphere: one face, one edge (its seam, used both ways), the two poles.
    {
        const nurbs::Shell ball = nurbs::sew({nurbs::trimmed(nurbs::sphere(kOrigin, 2.0))});
        const nurbs::ShellTopology t = ball.topology();
        CHECK(t.vertices.size() == 2 && t.edges.size() == 1 && t.faces.size() == 1);
        CHECK(t.faces.front().size() == 1 && t.faces.front().front().edges.size() == 2);
        CHECK(everyEdgeBothWays(ball, t));
        CHECK_NEAR(std::abs(t.vertices[0].z), 2.0, 1e-9);
        CHECK_NEAR(std::abs(t.vertices[1].z), 2.0, 1e-9);
        const std::string text = nurbs::stepText(ball);
        CHECK(countOf(text, "RATIONAL_B_SPLINE_SURFACE(") == 1 && countOf(text, "ORIENTED_EDGE(") == 2);
    }
    // A can and what is left of the plate it was cut out of.
    {
        const Surface tube = nurbs::cylinder({0.3, 0.2, -1.0}, kZ, 2.0, 7.0);
        const Surface lower = nurbs::bilinear({-4, -4, 0}, {4, -4, 0}, {-4, 4, 0}, {4, 4, 0});
        const Surface upper = nurbs::bilinear({-4, -4, 5}, {4, -4, 5}, {-4, 4, 5}, {4, 4, 5});
        const std::vector<nurbs::IntersectionCurve> atLower = nurbs::intersect(tube, lower, loose);
        const std::vector<nurbs::IntersectionCurve> atUpper = nurbs::intersect(tube, upper, loose);
        std::vector<nurbs::UvPath> cuts = nurbs::cutsOf(tube, atLower);
        for (const nurbs::UvPath& cut : nurbs::cutsOf(tube, atUpper)) cuts.push_back(cut);
        std::vector<nurbs::TrimmedSurface> faces, holed;
        for (const nurbs::TrimmedSurface& piece : nurbs::split(tube, cuts)) {
            bool between = true;
            for (const Vec3& v : piece.tessellate(2, 2).vertices) between = between && v.z > -1e-6 && v.z < 5.0 + 1e-6;
            if (between) faces.push_back(piece);
        }
        for (const nurbs::TrimmedSurface& piece : nurbs::split(lower, atLower, false)) (piece.holes.empty() ? faces : holed).push_back(piece);
        for (const nurbs::TrimmedSurface& piece : nurbs::split(upper, atUpper, false)) {
            if (piece.holes.empty()) faces.push_back(piece);
        }
        const nurbs::Shell can = nurbs::sew(faces);
        const nurbs::ShellTopology t = can.topology();
        // Two circles and the seam between them; the circles end where the seam meets them.
        CHECK(t.vertices.size() == 2 && t.edges.size() == 3 && t.faces.size() == 3);
        CHECK(everyEdgeBothWays(can, t));
        const std::string text = nurbs::stepText(can);
        CHECK(countOf(text, "MANIFOLD_SOLID_BREP(") == 1 && countOf(text, "ADVANCED_FACE(") == 3);
        CHECK(countOf(text, "EDGE_CURVE(") == 3 && countOf(text, "ORIENTED_EDGE(") == 6);

        // Open: a surface model; the square outside has four edges for its four corners.
        CHECK(holed.size() == 1);
        const nurbs::Shell rest = nurbs::sew(holed);
        const nurbs::ShellTopology open = rest.topology();
        CHECK(!rest.closed());
        CHECK(open.vertices.size() == 5 && open.edges.size() == 5);
        CHECK(open.faces.front().size() == 2 && open.faces.front()[0].edges.size() == 4 && open.faces.front()[1].edges.size() == 1);
        const std::string openText = nurbs::stepText(rest);
        CHECK(countOf(openText, "SHELL_BASED_SURFACE_MODEL(") == 1 && countOf(openText, "OPEN_SHELL(") == 1);
        CHECK(countOf(openText, "MANIFOLD_SOLID_BREP(") == 0);
        CHECK(countOf(openText, "FACE_OUTER_BOUND(") == 1 && countOf(openText, "FACE_BOUND(") == 1);
    }
}

namespace {

nurbs::Shell boxShell(const Vec3& o, const Vec3& d) {
    const Vec3 c[8] = {o, o + Vec3{d.x, 0, 0}, o + Vec3{0, d.y, 0}, o + Vec3{d.x, d.y, 0},
                       o + Vec3{0, 0, d.z}, o + Vec3{d.x, 0, d.z}, o + Vec3{0, d.y, d.z}, o + d};
    const int sides[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 4, 5}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
    std::vector<nurbs::TrimmedSurface> plates;
    for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
    return nurbs::sew(plates);
}

nurbs::Shell ballShell(const Vec3& centre, double radius) {
    return nurbs::sew({nurbs::trimmed(nurbs::sphere(centre, radius))});
}

// An upright rod: a tube with a flat disc on either end.
nurbs::Shell rodShell(const Vec3& base, double r, double h) {
    std::vector<nurbs::TrimmedSurface> faces{nurbs::trimmed(nurbs::cylinder(base, kZ, r, h))};
    const Surface longer = nurbs::cylinder(base - kZ, kZ, r, h + 2.0);
    nurbs::SectionOptions fine;
    fine.tolerance = 1e-5 * r;
    for (const double z : {0.0, h}) {
        const Vec3 c = base + Vec3{0.013 * r, 0.007 * r, z};
        const Surface plate = nurbs::bilinear(c + Vec3{-2 * r, -2 * r, 0}, c + Vec3{2 * r, -2 * r, 0},
                                              c + Vec3{-2 * r, 2 * r, 0}, c + Vec3{2 * r, 2 * r, 0});
        for (const nurbs::TrimmedSurface& piece : nurbs::split(plate, nurbs::intersect(longer, plate, fine), false)) {
            if (piece.holes.empty()) faces.push_back(piece);
        }
    }
    return nurbs::sew(faces);
}

// Whether every edge of a mesh is gone along once each way.
bool watertight(const TriMesh& mesh) {
    std::map<std::pair<std::uint32_t, std::uint32_t>, int> balance;
    for (const auto& t : mesh.triangles) {
        for (std::size_t k = 0; k < 3; ++k) {
            const std::uint32_t a = t[k], b = t[(k + 1) % 3];
            balance[{std::min(a, b), std::max(a, b)}] += a < b ? 1 : -1;
        }
    }
    for (const auto& entry : balance) {
        if (entry.second != 0) return false;
    }
    return !mesh.triangles.empty();
}

// A closed result with the volume it should have.
void checkSolid(const nurbs::Shell& shell, double volume, double relative) {
    CHECK(!shell.faces.empty() && shell.closed());
    if (shell.faces.empty() || !shell.closed()) return;
    CHECK_NEAR(shell.volume(), volume, relative * volume);
    CHECK(watertight(shell.tessellate(2, 2)));
}

}  // namespace

TEST(nurbs_small_hole_in_wide_plate) {
    // A pin hole through a plate many times its size: the search for where
    // the hole's wall meets the plate must not lose the little loop (it
    // went over a grid on the plate, whose cells were wider than the hole).
    for (const double size : {150.0, 200.0, 400.0, 1000.0}) {
        for (const double x : {0.0, 13.0, 35.0}) {
            const nurbs::Shell plate = boxShell({-size / 2, -size / 2, -50}, {size, size, 100});
            // The pin: a wall ruled between two circles, closed by flat ends.
            const double r = 5.05;
            const Vec3 base{x, x / 2, -30};
            const Curve low = nurbs::arc(base, Vec3{r, 0, 0}, Vec3{0, r, 0}, 0.0, 2.0 * kPi);
            const Curve high = nurbs::arc(base + Vec3{0, 0, 85}, Vec3{r, 0, 0}, Vec3{0, r, 0}, 0.0, 2.0 * kPi);
            std::vector<nurbs::TrimmedSurface> faces{nurbs::trimmed(nurbs::ruled(low, high))};
            for (const Curve* end : {&low, &high}) {
                std::vector<Vec3> ring = nurbs::polyline(*end, 1e-4);
                ring.pop_back();
                faces.push_back(nurbs::flat(ring));
            }
            const nurbs::Shell pin = nurbs::sew(faces);
            CHECK(pin.closed());
            checkSolid(nurbs::subtract(plate, pin), size * size * 100.0 - kPi * r * r * 80.0, 1e-4);
        }
    }
}

TEST(nurbs_shell_booleans) {
    // Two boxes, one shifted against the other: all three exact.
    {
        const nurbs::Shell a = boxShell({0, 0, 0}, {4, 3, 2}), b = boxShell({1.3, 1.1, 0.7}, {4, 3, 2});
        const double both = 2.7 * 1.9 * 1.3;
        const nurbs::Shell all = nurbs::unite(a, b), shared = nurbs::common(a, b), rest = nurbs::subtract(a, b);
        checkSolid(all, 48.0 - both, 1e-9);
        checkSolid(shared, both, 1e-9);
        checkSolid(rest, 24.0 - both, 1e-9);
        CHECK(all.faces.size() == 12 && shared.faces.size() == 6 && rest.faces.size() == 9);
        CHECK_NEAR(shared.area(), 2.0 * (2.7 * 1.9 + 1.9 * 1.3 + 2.7 * 1.3), 1e-9);
        CHECK_NEAR(rest.area(), 52.0, 1e-9);  // what the notch takes away it gives back
        CHECK(rest.contains({0.5, 0.5, 0.5}) && !rest.contains({2.0, 2.0, 1.5}) && !rest.contains({9, 9, 9}));
    }
    // A ball through the top of a block: caps of a sphere.
    {
        const nurbs::Shell a = boxShell({-3, -3, -3}, {6, 6, 3.4}), b = ballShell({0.1, 0.2, 0}, 2.0);
        const double h = 2.0 - 0.4, cap = kPi * h * h * (6.0 - h) / 3.0, whole = 4.0 * kPi * 8.0 / 3.0;
        checkSolid(nurbs::unite(a, b), 122.4 + cap, 1e-4);
        checkSolid(nurbs::common(a, b), whole - cap, 1e-4);
        checkSolid(nurbs::subtract(a, b), 122.4 - (whole - cap), 1e-4);
        const nurbs::Shell dome = nurbs::subtract(b, a);
        checkSolid(dome, cap, 1e-4);
        CHECK(dome.faces.size() == 2);
        CHECK_NEAR(dome.area(), 2.0 * kPi * 2.0 * h + kPi * (4.0 - 0.16), 1e-3 * dome.area());
    }
    // Two balls.
    {
        const nurbs::Shell a = ballShell(kOrigin, 5.0), b = ballShell({6.0, 0.3, 0.2}, 5.0);
        const double d = std::sqrt(36.0 + 0.09 + 0.04), h = 5.0 - d / 2.0;
        const double lens = 2.0 * kPi * h * h * (15.0 - h) / 3.0, whole = 4.0 * kPi * 125.0 / 3.0;
        checkSolid(nurbs::unite(a, b), 2.0 * whole - lens, 1e-4);
        checkSolid(nurbs::common(a, b), lens, 2e-4);
        checkSolid(nurbs::subtract(a, b), whole - lens, 1e-4);
    }
    // One wholly inside the other: a cavity, the inner one, the outer one.
    {
        const nurbs::Shell a = boxShell({-3, -3, -3}, {6, 6, 6}), b = ballShell({0.1, 0.2, 0.3}, 2.0);
        const double whole = 4.0 * kPi * 8.0 / 3.0;
        const nurbs::Shell hollow = nurbs::subtract(a, b);
        checkSolid(hollow, 216.0 - whole, 1e-4);
        CHECK(hollow.contains({2.8, 0, 0}) && !hollow.contains({0.1, 0.2, 0.3}) && !hollow.contains({9, 0, 0}));
        const std::vector<nurbs::Shell> parts = hollow.parts();
        CHECK(parts.size() == 2);
        if (parts.size() == 2) {
            CHECK_NEAR(std::max(parts[0].volume(), parts[1].volume()), 216.0, 1e-9);
            CHECK_NEAR(std::min(parts[0].volume(), parts[1].volume()), -whole, 1e-4 * whole);
        }
        const std::string text = nurbs::stepText(hollow);
        CHECK(countOf(text, "BREP_WITH_VOIDS(") == 1 && countOf(text, "ORIENTED_CLOSED_SHELL(") == 1);
        CHECK(countOf(text, "CLOSED_SHELL(") == 3 && countOf(text, "MANIFOLD_SOLID_BREP(") == 0);
        checkSolid(nurbs::common(a, b), whole, 1e-4);
        checkSolid(nurbs::unite(a, b), 216.0, 1e-9);
    }
    // Apart: nothing in common, nothing taken away.
    {
        const nurbs::Shell a = boxShell({0, 0, 0}, {1, 1, 1}), b = ballShell({5, 5, 5}, 1.0);
        const nurbs::Shell none = nurbs::common(a, b);
        CHECK(none.faces.empty());
        CHECK_NEAR(none.volume(), 0.0, 1e-300);
        checkSolid(nurbs::subtract(a, b), 1.0, 1e-9);
        const nurbs::Shell two = nurbs::unite(a, b);
        CHECK(two.parts().size() == 2);
        CHECK(countOf(nurbs::stepText(two), "MANIFOLD_SOLID_BREP(") == 2);
    }
    // One after another on the same block: a hole drilled through, a corner
    // taken off, a ball put over another corner, a slot across the hole.
    {
        const nurbs::Shell block = boxShell({-4, -3, 0}, {8, 6, 3});
        const nurbs::Shell drill = rodShell({0.3, 0.2, -1.0}, 1.0, 5.0);
        checkSolid(drill, 5.0 * kPi, 1e-4);
        const nurbs::Shell drilled = nurbs::subtract(block, drill);
        checkSolid(drilled, 144.0 - 3.0 * kPi, 1e-4);
        CHECK(drilled.faces.size() == 7);
        CHECK(!drilled.contains({0.3, 0.2, 1.5}) && drilled.contains({-3, 0, 1.5}));
        checkSolid(nurbs::common(block, drill), 3.0 * kPi, 2e-4);
        checkSolid(nurbs::unite(block, drill), 144.0 + 2.0 * kPi, 1e-4);
        const nurbs::Shell notched = nurbs::subtract(drilled, boxShell({2.5, 1.5, 1.2}, {5, 5, 5}));
        checkSolid(notched, 144.0 - 3.0 * kPi - 1.5 * 1.5 * 1.8, 1e-4);
        // The ball's lowest point is close to two faces of the block, where
        // lines straight in its parameters are far from straight.
        const nurbs::Shell lumpy = nurbs::unite(notched, ballShell({-3.9, -2.8, 2.9}, 1.5));
        CHECK(lumpy.closed() && lumpy.faces.size() == 11);
        const nurbs::Shell slotted = nurbs::subtract(lumpy, boxShell({-5, -0.3, 1.0}, {10, 0.9, 1.0}));
        // The slot takes its own volume less the part of the hole it crosses.
        const auto segment = [](double y) { return y * std::sqrt(1.0 - y * y) + std::asin(y); };
        const double slot = 8.0 * 0.9 - (segment(0.4) - segment(-0.5));
        CHECK(slotted.closed() && slotted.parts().size() == 1);
        if (lumpy.closed() && slotted.closed()) {
            CHECK_NEAR(lumpy.volume() - slotted.volume(), slot, 1e-3 * slot);
            CHECK(watertight(slotted.tessellate(2, 2)));
        }
        // Sawn in two.
        const nurbs::Shell sawn = nurbs::subtract(drilled, boxShell({2.0, -4, -1}, {0.5, 8, 5}));
        checkSolid(sawn, 144.0 - 3.0 * kPi - 9.0, 1e-4);
        CHECK(sawn.parts().size() == 2);
    }
    // Both sides of a cut at once.
    {
        const nurbs::Shell block = boxShell({-3, -3, -3}, {6, 6, 3.4}), ball = ballShell({0.1, 0.2, 0}, 2.0);
        const nurbs::Carved carved = nurbs::carve(block, ball);
        checkSolid(carved.rest, nurbs::subtract(block, ball).volume(), 1e-12);
        checkSolid(carved.piece, nurbs::common(block, ball).volume(), 1e-12);
        CHECK_NEAR(carved.rest.volume() + carved.piece.volume(), 122.4, 1e-4 * 122.4);
    }
    // Only closed shells.
    {
        std::vector<nurbs::TrimmedSurface> plates = boxShell({0, 0, 0}, {1, 1, 1}).faces;
        plates.pop_back();
        CHECK_THROWS(nurbs::unite(nurbs::sew(plates), ballShell({0.5, 0.5, 0.5}, 0.8)));
    }
}

TEST(nurbs_booleans_with_faces_in_one_plane) {
    // Two pockets of the same depth, one after the other: the floor of the
    // second lies in the plane of the floor of the first, clear of it.
    // Faces in one plane that do not reach each other do not cut each other.
    const nurbs::Shell block = boxShell({0, 0, 0}, {10, 6, 4});
    const nurbs::Shell first = boxShell({1.03, 1.07, 2.5}, {3, 3.5, 3});
    const nurbs::Shell second = boxShell({5.51, 1.21, 2.5}, {3.2, 3.1, 3});
    const nurbs::Shell once = nurbs::subtract(block, first);
    CHECK(once.closed());
    CHECK_NEAR(once.volume(), 240.0 - 3 * 3.5 * 1.5, 1e-6);
    const nurbs::Shell twice = nurbs::subtract(once, second);
    CHECK(twice.closed());
    CHECK_NEAR(twice.volume(), 240.0 - 3 * 3.5 * 1.5 - 3.2 * 3.1 * 1.5, 1e-6);
    CHECK(watertight(twice.tessellate(4, 4)));
    // Where the faces in one plane do overlap the case is still refused.
    CHECK_THROWS(nurbs::subtract(once, boxShell({3.0, 2.0, 2.5}, {3, 2, 3})));
}

TEST(nurbs_booleans_with_cutters_of_one_length) {
    // Two round holes drilled through a block by cutters of the same
    // length. The wall the first leaves in the block is part of a surface
    // that ends in the planes of the second cutter's ends, far outside the
    // block: the face itself comes nowhere near them.
    const nurbs::Shell block = boxShell({0, 0, 0}, {10, 2, 4});
    const auto drill = [](double x, double z, double r) {
        return nurbs::prism(nurbs::circle({x, -3, z}, {0, 1, 0}, r), Vec3{0, 8, 0}).rotated({x, 0, z}, {0, 1, 0}, 0.3);
    };
    const nurbs::Shell once = nurbs::subtract(block, drill(2.6, 2.1, 1.1));
    CHECK(once.closed());
    const nurbs::Shell twice = nurbs::subtract(once, drill(6.9, 1.9, 1.3));
    CHECK(twice.closed());
    CHECK_NEAR(twice.volume(), 80.0 - 2.0 * kPi * (1.1 * 1.1 + 1.3 * 1.3), 1e-4 * 80.0);
    CHECK(watertight(twice.tessellate(4, 4)));
}

TEST(nurbs_sewing_at_a_sharp_edge) {
    // A wedge with a very sharp edge (8 degrees). Near that edge its two
    // sides are closer than the tolerance, so a point on one side and the
    // point opposite it are taken for one, and the end face between them
    // runs out to the edge and back through the same points. That spur
    // holds nothing and must not keep the wedge from closing.
    const Vec3 tip0{0, 0, 0}, tip1{0, 0, 4}, a0{10, 0.7, 0}, a1{10, 0.7, 4}, b0{10, -0.7, 0}, b1{10, -0.7, 4};
    const double near = 0.012 / a1.x;  // 0.012 from the edge: the sides are 0.0017 apart there
    const Vec3 onA = tip1 + (a1 - tip1) * near, onB = tip1 + (b1 - tip1) * near;
    const nurbs::Shell wedge = nurbs::sew({nurbs::flat({tip0, a0, a1, onA, tip1}), nurbs::flat({tip0, tip1, onB, b1, b0}),
                                           nurbs::flat({a0, b0, b1, a1}), nurbs::flat({tip0, b0, a0}),
                                           nurbs::flat({tip1, onA, a1, b1, onB})});
    CHECK(wedge.tolerance * 2.0 > (onA - onB).length());
    CHECK(wedge.tolerance * 2.0 < (onA - tip1).length());
    CHECK(wedge.closed());
    // The end face now ends at one of the two points taken for one: it is
    // off by no more than the tolerance along that side.
    CHECK_NEAR(wedge.volume(), 28.0, 4.0 * 10.0 * wedge.tolerance);
    CHECK(watertight(wedge.tessellate(2, 2)));
}

TEST(nurbs_welding_loops_drawn_finer_than_the_tolerance) {
    // A small part cut out of a large body keeps the tolerance of the
    // body. Here that is 0.5, and the round floor of a blind hole is drawn
    // with points 0.8 apart: each within the welding distance of the next,
    // all the way round. Taken for one point, the rim of the floor would
    // be no edge at all: the plug would count as closed while its floor
    // hung on nothing, and would be written to a file without it.
    const auto half = [](double side) {
        const Vec3 c[8] = {{0, 0, 300},   {200, 0, 300}, {0, side * 400, 300}, {200, side * 400, 300},
                           {0, 0, 800},   {200, 0, 800}, {0, side * 400, 800}, {200, side * 400, 800}};
        const int sides[5][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
        std::vector<nurbs::TrimmedSurface> plates;
        for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
        return plates;
    };
    std::vector<nurbs::TrimmedSurface> plates = half(1.0);
    for (nurbs::TrimmedSurface& plate : half(-1.0)) plates.push_back(std::move(plate));
    const nurbs::Shell block = nurbs::sew(std::move(plates), 0.5);
    CHECK(block.closed());
    const double radius = 64.0, depth = 60.0;
    const nurbs::Shell cutter = nurbs::prism(nurbs::circle({-40, 0, 533}, {1, 0, 0}, radius), Vec3{40 + depth, 0, 0})
                                    .rotated({0, 0, 533}, {1, 0, 0}, 0.4);
    const nurbs::Carved carved = nurbs::carve(block, cutter);
    CHECK(carved.piece.closed());
    CHECK(carved.rest.closed());
    CHECK_NEAR(carved.piece.volume(), kPi * radius * radius * depth, 2e-5 * kPi * radius * radius * depth);
    CHECK_NEAR(carved.piece.volume() + carved.rest.volume(), block.volume(), 1e-6 * block.volume());
    for (const nurbs::Shell* shell : {&carved.piece, &carved.rest}) {
        const nurbs::ShellTopology topology = shell->topology();
        std::vector<int> uses(topology.edges.size(), 0);
        double round = 0.0;  // the length of the edges that close on themselves
        for (const std::vector<nurbs::ShellLoop>& loops : topology.faces) {
            for (const nurbs::ShellLoop& loop : loops) {
                CHECK(!loop.edges.empty());
                for (const std::pair<int, bool>& use : loop.edges) ++uses[static_cast<std::size_t>(use.first)];
            }
        }
        for (std::size_t e = 0; e < topology.edges.size(); ++e) {
            CHECK(uses[e] == 2);
            const nurbs::ShellEdge& edge = topology.edges[e];
            if (edge.start != edge.end) continue;
            for (std::size_t k = 0; k + 1 < edge.points.size(); ++k) round += (edge.points[k + 1] - edge.points[k]).length();
        }
        // The rim of the floor, once: a polygon inside the circle.
        CHECK(round > 0.995 * 2.0 * kPi * radius);
        CHECK(round < 2.0 * kPi * radius + 1e-9);
    }
}

TEST(nurbs_booleans_with_cornered_prisms) {
    // A three-pointed star pushed into a block. Its prism has a flat wall
    // for every side of the outline: one wall round all the corners would
    // be a creased surface. Each wall meets the face of the block in a
    // straight line given by its two ends, which lie a whole wall apart:
    // such a step used to be taken for a jump over a seam and left out, so
    // that most of the star's outline never cut the block.
    std::vector<Vec3> outline;
    for (int k = 0; k < 6; ++k) {
        const double angle = kPi / 6.0 + k * kPi / 3.0, reach = k % 2 == 0 ? 11.0 : 57.0;
        for (const double side : {-1.0, 1.0}) {
            const double a = angle + side * 2.5 / reach;
            outline.push_back({-40.0, reach * std::cos(a), 33.0 + reach * std::sin(a)});
        }
    }
    double area = 0.0;  // of the outline, by the shoelace formula
    for (std::size_t i = 0; i < outline.size(); ++i) {
        const Vec3& p = outline[i];
        const Vec3& q = outline[(i + 1) % outline.size()];
        area += 0.5 * (p.y * (q.z - 33.0) - q.y * (p.z - 33.0));
    }
    outline.push_back(outline.front());
    const nurbs::Shell star = nurbs::prism(nurbs::uniform(1, outline), Vec3{70, 0, 0});
    CHECK(star.closed());
    CHECK(star.faces.size() == 14);  // twelve walls and two ends
    CHECK_NEAR(star.volume(), area * 70.0, 1e-6 * area * 70.0);
    // (A smooth outline still gets one wall.)
    CHECK(nurbs::prism(nurbs::circle({0, 0, 0}, {1, 0, 0}, 5.0), Vec3{3, 0, 0}).faces.size() == 3);

    const Vec3 c[8] = {{0, -90, -70}, {200, -90, -70}, {0, 110, -70}, {200, 110, -70},
                       {0, -90, 130}, {200, -90, 130}, {0, 110, 130}, {200, 110, 130}};
    const int sides[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 4, 5}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
    std::vector<nurbs::TrimmedSurface> plates;
    for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
    const nurbs::Shell block = nurbs::sew(std::move(plates));
    CHECK(block.closed());
    const nurbs::Carved carved = nurbs::carve(block, star);
    CHECK(carved.piece.closed());
    CHECK(carved.rest.closed());
    CHECK(carved.piece.faces.size() == 14);
    CHECK_NEAR(carved.piece.volume(), area * 30.0, 1e-5 * area * 30.0);
    CHECK_NEAR(carved.piece.volume() + carved.rest.volume(), block.volume(), 1e-7 * block.volume());
}

TEST(nurbs_rounded_edges_of_shells) {
    // A block with a blind round hole. The rim of the hole sticks out:
    // rounding it takes away a ring whose section is a square corner less a
    // quarter circle. The foot of the hole is a corner: rounding it adds
    // such a ring. (Pappus: section area times the way its centroid goes.)
    const Vec3 kZ{0, 0, 1};
    const double R = 2.0, r = 0.4, depth = 1.5;
    const nurbs::Shell block = boxShell({0, 0, 0}, {10, 8, 3});
    const nurbs::Shell drill =
        nurbs::prism(nurbs::circle({4.1, 3.9, 3.0 - depth}, kZ, R), kZ * 4.0).rotated({4.1, 3.9, 0}, kZ, 0.3);
    const nurbs::Shell holed = nurbs::subtract(block, drill);
    CHECK(holed.closed());
    const double section = r * r * (1.0 - kPi / 4.0);
    const double fromWall = r * (10.0 - 3.0 * kPi) / (12.0 - 3.0 * kPi);  // of the centroid of that section
    const double before = 240.0 - kPi * R * R * depth;

    const nurbs::Shell rim = nurbs::rounded(holed, {{4.1 + R, 3.9, 3.0}}, r);
    CHECK(rim.closed());
    CHECK(rim.faces.size() == holed.faces.size() + 1);
    const double afterRim = before - 2.0 * kPi * (R + fromWall) * section;
    CHECK_NEAR(rim.volume(), afterRim, 2e-3);
    CHECK(watertight(rim.tessellate(4, 4)));

    const nurbs::Shell both = nurbs::rounded(rim, {{4.1 + R, 3.9, 3.0 - depth}}, r);
    CHECK(both.closed());
    CHECK_NEAR(both.volume(), afterRim + 2.0 * kPi * (R - fromWall) * section, 2e-3);
    CHECK(watertight(both.tessellate(4, 4)));
    // The same two edges in one call.
    const nurbs::Shell atOnce = nurbs::rounded(holed, {{4.1 + R, 3.9, 3.0}, {4.1 + R, 3.9, 3.0 - depth}}, r);
    CHECK_NEAR(atOnce.volume(), both.volume(), 1e-9);
    CHECK(nurbs::stepText(both).find("MANIFOLD_SOLID_BREP") != std::string::npos);

    // Refused: an edge that ends at corners, and a ball too large for the hole's wall.
    CHECK_THROWS(nurbs::rounded(holed, {{5.0, 0.0, 0.0}}, r));
    CHECK_THROWS(nurbs::rounded(holed, {{4.1 + R, 3.9, 3.0}}, 1.8));
    CHECK_THROWS(nurbs::rounded(holed, {{4.1 + R, 3.9, 3.0}}, 0.0));
}

TEST(nurbs_grids_with_creases) {
    // A roof with a ridge that rises and falls along its length.
    const int nu = 7, nv = 9, ridge = 4;
    const auto height = [](double x, double y) {
        return 3.0 - 0.5 * std::abs(y) + 0.3 * std::sin(kPi * x / 6.0) * (1.0 - std::abs(y) / 4.0);
    };
    std::vector<std::vector<Vec3>> grid(nu);
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nv; ++j) grid[i].push_back({1.0 * i, -4.0 + j, height(i, -4.0 + j)});
    }
    const std::vector<Surface> halves = nurbs::interpolateCreased(grid, {ridge});
    CHECK(halves.size() == 2);
    const Surface& a = halves[0];
    const Surface& b = halves[1];
    // Each passes through its points, and both have the ridge as an edge: the same curve.
    double off = 0.0, apart = 0.0, smoothest = 1.0;
    for (const int i : {0, 3, 6}) {  // where the parameter is known: the ends and, by symmetry, the middle
        const double u = a.firstU() + (a.lastU() - a.firstU()) * i / (nu - 1);
        off = std::max(off, (a.at(u, a.firstV()) - grid[i][0]).length());
        off = std::max(off, (a.at(u, a.lastV()) - grid[i][ridge]).length());
        off = std::max(off, (b.at(u, b.lastV()) - grid[i][nv - 1]).length());
    }
    for (int k = 0; k <= 200; ++k) {
        const double u = a.firstU() + (a.lastU() - a.firstU()) * k / 200.0;
        apart = std::max(apart, (a.at(u, a.lastV()) - b.at(u, b.firstV())).length());
        smoothest = std::min(smoothest, 1.0 - dot(a.normal(u, a.lastV()), b.normal(u, b.firstV())));
        // Neither side rises above the ridge it ends at.
        CHECK(a.at(u, a.lastV() - 0.05 * (a.lastV() - a.firstV())).z < a.at(u, a.lastV()).z);
    }
    CHECK_NEAR(off, 0.0, 1e-12);
    CHECK_NEAR(apart, 0.0, 1e-12);
    CHECK(smoothest > 0.05);  // a real corner all along
    // One smooth surface through the same points rounds the ridge off and
    // swings out beside it instead.
    const Surface smooth = nurbs::interpolate(grid);
    const double mid = 0.5 * (smooth.firstV() + smooth.lastV());
    CHECK(1.0 - dot(smooth.normal(smooth.firstU(), mid - 1e-6), smooth.normal(smooth.firstU(), mid + 1e-6)) < 1e-6);

    // The halves close a solid with flat ends, walls and floor.
    const auto end = [&](double x) {
        return nurbs::flat({{x, -4, 0}, {x, 4, 0}, {x, 4, 1}, {x, 0, 3}, {x, -4, 1}});
    };
    const nurbs::Shell house = nurbs::sew({nurbs::trimmed(a), nurbs::trimmed(b), end(0.0), end(6.0),
                                           nurbs::flat({{0, -4, 0}, {6, -4, 0}, {6, -4, 1}, {0, -4, 1}}),
                                           nurbs::flat({{0, 4, 0}, {6, 4, 0}, {6, 4, 1}, {0, 4, 1}}),
                                           nurbs::flat({{0, -4, 0}, {6, -4, 0}, {6, 4, 0}, {0, 4, 0}})});
    CHECK(house.closed());
    CHECK(house.faces.size() == 7);
    CHECK_NEAR(std::abs(house.volume()), 6.0 * 16.0 + 1.2 * 12.0 / kPi, 0.05);
    // A hole drilled down through the ridge cuts both halves.
    const nurbs::Shell drill = nurbs::prism(nurbs::circle({3.1, 0.07, -1.0}, {0, 0, 1}, 0.9), Vec3{0, 0, 6});
    const nurbs::Shell drilled = nurbs::subtract(house, drill);
    CHECK(drilled.closed());
    CHECK(std::abs(drilled.volume()) < std::abs(house.volume()) - 6.0);

    CHECK_THROWS(nurbs::interpolateCreased(grid, {0}));
    CHECK_THROWS(nurbs::interpolateCreased(grid, {nv - 1}));
    CHECK_THROWS(nurbs::interpolateCreased(grid, {5, 3}));
}

TEST(nurbs_faces_with_many_holes) {
    // A plate with a grid of holes of different sizes, and a notch in its
    // rim between two of them: every hole has to be joined to the rim (or
    // to a hole joined before it) by a bridge that crosses nothing.
    const Surface plate = nurbs::bilinear({0, 0, 0}, {10, 0, 0}, {0, 8, 0}, {10, 8, 0});
    nurbs::TrimmedSurface face;
    face.surface = plate;
    const auto uv = [](double x, double y) { return std::pair<double, double>{x / 10.0, y / 8.0}; };
    face.outer = {uv(0, 0), uv(10, 0), uv(10, 3.4), uv(7.4, 3.7), uv(7.3, 4.4), uv(10, 4.6), uv(10, 8), uv(0, 8)};
    double holes = 0.0;
    const int sides = 37;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double cx = 1.3 + 2.3 * i + 0.17 * j, cy = 1.2 + 2.6 * j + 0.11 * i, r = 0.35 + 0.09 * ((i + 2 * j) % 4);
            if (std::abs(cx - 8.2) < 1.0 && std::abs(cy - 4.0) < 1.0) continue;  // where the notch is
            nurbs::UvPath hole;
            for (int k = 0; k < sides; ++k) {
                const double t = 2.0 * kPi * k / sides;
                hole.push_back(uv(cx + r * std::cos(t), cy + r * std::sin(t)));
            }
            face.holes.push_back(hole);
            holes += 0.5 * sides * r * r * std::sin(2.0 * kPi / sides);
        }
    }
    CHECK(face.holes.size() >= 10);
    // The notch as a polygon, by the shoelace rule.
    const double nx[4] = {10, 7.4, 7.3, 10}, ny[4] = {3.4, 3.7, 4.4, 4.6};
    double shoelace = 0.0;
    for (int k = 0; k < 4; ++k) shoelace += nx[k] * ny[(k + 1) % 4] - nx[(k + 1) % 4] * ny[k];
    const double want = 80.0 - 0.5 * std::abs(shoelace) - holes;
    CHECK_NEAR(face.area(), want, 1e-9 * want);
    const MeshSum sum = sumOf(face.tessellate(4, 4));
    CHECK_NEAR(sum.area, want, 1e-9 * want);
    // Loops that cross are refused instead of meshed wrongly.
    nurbs::TrimmedSurface crossed;
    crossed.surface = plate;
    crossed.outer = {uv(1, 1), uv(9, 1), uv(9, 7), uv(1, 7)};
    crossed.holes = {{uv(8, 2), uv(8, 6), uv(11, 6), uv(11, 2)}};  // half outside the outer loop
    CHECK_THROWS(crossed.area());
}

TEST(nurbs_flat_faces_and_prisms) {
    // An L-shaped face, tilted in space.
    {
        const Vec3 o{1, 2, 3}, x = Vec3{1, 0.2, 0.1}.normalized(), y = cross(Vec3{0.1, -0.3, 1}.normalized(), x).normalized();
        const double corners[6][2] = {{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 3}, {0, 3}};
        std::vector<Vec3> outline;
        for (const auto& c : corners) outline.push_back(o + x * c[0] + y * c[1]);
        const nurbs::TrimmedSurface face = nurbs::flat(outline);
        CHECK_NEAR(face.area(), 6.0, 1e-9);
        CHECK(face.outer.size() == 6 && face.holes.empty());
        const std::vector<Vec3> back = face.outline(0);
        for (std::size_t i = 0; i < 6; ++i) CHECK_NEAR((back[i] - outline[i]).length(), 0.0, 1e-12);
        outline[2] = outline[2] + cross(x, y) * 0.01;
        CHECK_THROWS(nurbs::flat(outline));
        CHECK_THROWS(nurbs::flat({o, o + x, o + x * 2.0}));
    }
    // Chords of a circle within a sag.
    {
        const Curve ring = nurbs::circle({1, 1, 1}, kZ, 2.0);
        const std::vector<Vec3> points = nurbs::polyline(ring, 1e-3);
        CHECK_NEAR((points.front() - points.back()).length(), 0.0, 1e-12);
        double worst = 0.0;
        for (std::size_t i = 0; i + 1 < points.size(); ++i) {
            const Vec3 middle = (points[i] + points[i + 1]) * 0.5 - Vec3{1, 1, 1};
            worst = std::max(worst, 2.0 - middle.length());
        }
        CHECK(worst <= 1e-3 && worst > 1e-5 && points.size() < 200);
    }
    // A round bar and a bar with a rounded-triangle section.
    {
        const nurbs::Shell bar = nurbs::prism(nurbs::circle({1, 2, 3}, kY, 1.5), kY * 4.0);
        checkSolid(bar, kPi * 2.25 * 4.0, 1e-4);
        CHECK(bar.faces.size() == 3);
        CHECK_NEAR((bar.centroid() - Vec3{1, 4, 3}).length(), 0.0, 1e-4);
        // A quadratic spline on a closed control polygon, begun at the middle of a side.
        const Curve section = nurbs::uniform(2, {{1.5, 0, 0}, {3, 0, 0}, {0, 0, 3}, {0, 0, 0}, {1.5, 0, 0}});
        const nurbs::Shell wedge = nurbs::prism(section, Vec3{0.3, 2.0, 0.1});
        CHECK(wedge.closed() && wedge.volume() > 0.0);
        if (wedge.closed()) {
            CHECK_NEAR(wedge.volume(), nurbs::flat(nurbs::polyline(section, 1e-5)).area() * 2.0, 1e-4 * wedge.volume());
            CHECK(watertight(wedge.tessellate(2, 2)));
        }
        // It cuts like any other solid.
        checkSolid(nurbs::subtract(boxShell({-2, 3, 0}, {6, 2, 6}), bar), 72.0 - kPi * 2.25 * 2.0, 1e-4);
        CHECK_THROWS(nurbs::prism(nurbs::line({0, 0, 0}, {1, 0, 0}), kZ));
    }
}

TEST(nurbs_assemblies) {
    // A block with a hole off its middle: moved, turned, scaled and mirrored.
    const nurbs::Shell drilled = nurbs::subtract(boxShell({-4, -3, 0}, {8, 6, 3}), rodShell({1.3, 0.7, -1.0}, 1.0, 5.0));
    const double v = 144.0 - 3.0 * kPi;
    const Vec3 centre{-1.3 * 3.0 * kPi / v, -0.7 * 3.0 * kPi / v, 1.5};
    {
        CHECK_NEAR(drilled.volume(), v, 1e-4 * v);
        CHECK_NEAR((drilled.centroid() - centre).length(), 0.0, 1e-4);
        const std::pair<Vec3, Vec3> box = drilled.bounds();
        CHECK_NEAR((box.first - Vec3{-4, -3, 0}).length(), 0.0, 1e-9);
        CHECK_NEAR((box.second - Vec3{4, 3, 3}).length(), 0.0, 1e-9);

        const nurbs::Shell moved = drilled.translated({10, 20, 30});
        CHECK(moved.closed());
        CHECK_NEAR(moved.volume(), drilled.volume(), 1e-9 * v);
        CHECK_NEAR((moved.centroid() - (drilled.centroid() + Vec3{10, 20, 30})).length(), 0.0, 1e-7);

        const Mat4 turn = Mat4::translation({1, 2, 3}) * Mat4::rotation(Vec3{1, 1, 1}.normalized(), 0.8) *
                          Mat4::translation({-1, -2, -3});
        const nurbs::Shell turned = drilled.rotated({1, 2, 3}, Vec3{1, 1, 1}.normalized(), 0.8);
        CHECK_NEAR(turned.volume(), drilled.volume(), 1e-9 * v);
        CHECK_NEAR((turned.centroid() - turn.transformPoint(centre)).length(), 0.0, 1e-4);
        CHECK(watertight(turned.tessellate(2, 2)));

        const nurbs::Shell larger = drilled.scaled(2.0);
        CHECK_NEAR(larger.volume(), 8.0 * drilled.volume(), 1e-9 * v);
        CHECK_NEAR(larger.area(), 4.0 * drilled.area(), 1e-9 * drilled.area());
        CHECK_NEAR(larger.tolerance, 2.0 * drilled.tolerance, 1e-12);

        // In a mirror the outside is still outside: the volume stays positive.
        const nurbs::Shell image = drilled.mirrored({1, 0, 0}, 5.0);
        CHECK(image.closed());
        CHECK_NEAR(image.volume(), drilled.volume(), 1e-9 * v);
        CHECK_NEAR((image.centroid() - Vec3{10.0 - centre.x, centre.y, 1.5}).length(), 0.0, 1e-4);
        CHECK(!image.contains({10.0 - 1.3, 0.7, 1.5}) && image.contains({13.5, 0.0, 1.5}));
        CHECK(watertight(image.tessellate(2, 2)));
        // And it can be worked on like any other.
        const nurbs::Shell notched = nurbs::subtract(image, boxShell({12.5, 1.5, 1.2}, {5, 5, 5}));
        checkSolid(notched, v - 1.5 * 1.5 * 1.8, 1e-4);
        CHECK_THROWS(drilled.transformed(Mat4::scaling({1, 1, 0})));
    }
    // Half a body and its image. The half has half a hole on the plane; the
    // tool is turned about its own axis so that its seam is off the plane.
    const nurbs::Shell tool = rodShell({1, 0, -1}, 1.0, 4.0).rotated({1, 0, 0}, kZ, 0.7);
    const nurbs::Shell half = nurbs::subtract(boxShell({-4, 0, 0}, {8, 3, 2}), tool);
    checkSolid(half, 48.0 - kPi, 1e-4);
    const nurbs::Shell whole = nurbs::symmetric(half, kY);
    {
        checkSolid(whole, 96.0 - 2.0 * kPi, 1e-4);
        CHECK_NEAR(whole.centroid().y, 0.0, 1e-9);
        CHECK(whole.parts().size() == 1);
        // The faces in the plane are gone: none of the whole lies in it.
        for (const nurbs::TrimmedSurface& face : whole.faces) {
            double far = 0.0;
            for (const Vec3& p : face.tessellate(2, 2).vertices) far = std::max(far, std::abs(p.y));
            CHECK(far > 0.5);
        }
        // An open half (the same without its faces in the plane) closes too.
        std::vector<nurbs::TrimmedSurface> skin;
        for (const nurbs::TrimmedSurface& face : half.faces) {
            double far = 0.0;
            for (const Vec3& p : face.tessellate(2, 2).vertices) far = std::max(far, std::abs(p.y));
            if (far > 1e-6) skin.push_back(face);
        }
        const nurbs::Shell open = nurbs::sew(skin);
        CHECK(!open.closed());
        checkSolid(nurbs::symmetric(open, kY), 96.0 - 2.0 * kPi, 1e-4);
        // A half that stays open keeps the side it had.
        const nurbs::Shell plate = nurbs::sew({nurbs::trimmed(nurbs::bilinear({0, 0, 0}, {2, 0, 0}, {0, 1, 0.3}, {2, 1, 0.3}))});
        const nurbs::Shell both = nurbs::symmetric(plate, kY);
        CHECK(both.faces.size() == 2 && !both.closed());
        CHECK(both.reversed[0] == plate.reversed[0] && both.reversed[1] != both.reversed[0]);
        CHECK_NEAR(both.area(), 2.0 * plate.area(), 1e-12);
    }
    // A cart: the body and four wheels, the right-hand ones images of the left.
    {
        nurbs::Assembly cart;
        cart.name = "cart";
        const int body = cart.add("body", whole.translated({0, 0, 1.0}), {0.75, 0.1, 0.1});
        const nurbs::Shell wheel = rodShell(kOrigin, 0.9, 0.5).rotated(kOrigin, kX, -kPi / 2.0);  // along y, from 0 to 0.5
        const int tyre = cart.add("wheel", wheel, {0.1, 0.1, 0.1});
        CHECK(cart.place(body) == 0);
        cart.place(tyre, Mat4::translation({-2.5, 3.2, 0.9}), "front left");
        cart.place(tyre, Mat4::translation({2.5, 3.2, 0.9}));
        cart.place(tyre, Mat4::reflection(kY) * Mat4::translation({-2.5, 3.2, 0.9}), "front right");
        cart.place(tyre, Mat4::reflection(kY) * Mat4::translation({2.5, 3.2, 0.9}), "rear right");
        CHECK(cart.instances[0].name == "body" && cart.instances[2].name == "wheel 2");
        const double wheels = 4.0 * kPi * 0.81 * 0.5, bodyVolume = 96.0 - 2.0 * kPi;
        CHECK_NEAR(cart.volume(), bodyVolume + wheels, 1e-4 * (bodyVolume + wheels));
        // The hole is at x = 1; the wheels balance each other but sit lower than the body.
        const Vec3 c = cart.centroid();
        CHECK_NEAR(c.x, -2.0 * kPi / (bodyVolume + wheels), 1e-4);
        CHECK_NEAR(c.y, 0.0, 1e-9);
        CHECK_NEAR(c.z, (2.0 * bodyVolume + 0.9 * wheels) / (bodyVolume + wheels), 1e-4);
        const std::pair<Vec3, Vec3> box = cart.bounds();
        CHECK_NEAR((box.first - Vec3{-4, -3.7, 0}).length(), 0.0, 1e-6);
        CHECK_NEAR((box.second - Vec3{4, 3.7, 3}).length(), 0.0, 1e-6);
        CHECK_NEAR(cart.area(), whole.area() + 4.0 * wheel.area(), 1e-9 * cart.area());
        CHECK(watertight(cart.tessellate(2, 2)));
        const nurbs::Shell right = cart.placed(3);
        CHECK(right.closed() && right.volume() > 0.0);
        CHECK_NEAR(right.centroid().y, -3.45, 1e-5);

        // Nothing runs into anything, until a wheel is pushed 0.2 into the body's side.
        CHECK(cart.interferences().empty());
        const int pushed = cart.place(tyre, Mat4::translation({0.0, 2.8, 1.7}), "pushed in");
        const double below = 0.81 * std::acos(0.7 / 0.9) - 0.7 * std::sqrt(0.81 - 0.49);  // of the disc, under the body
        const std::vector<nurbs::Interference> hits = cart.interferences();
        CHECK(hits.size() == 1);
        if (hits.size() == 1) {
            CHECK(hits[0].one == body && hits[0].other == pushed);
            CHECK_NEAR(hits[0].volume, (kPi * 0.81 - below) * 0.2, 2e-3 * hits[0].volume);
        }
        cart.instances.pop_back();

        // In STEP: a product for the whole, one for each part, one more for
        // each image; five occurrences; a colour for each written part.
        const std::string text = nurbs::stepText(cart);
        CHECK(countOf(text, "=PRODUCT(") == 5 && countOf(text, "NEXT_ASSEMBLY_USAGE_OCCURRENCE(") == 5);
        CHECK(countOf(text, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(") == 5 && countOf(text, "ITEM_DEFINED_TRANSFORMATION(") == 5);
        CHECK(countOf(text, "MANIFOLD_SOLID_BREP(") == 4 && countOf(text, "COLOUR_RGB(") == 4);
        CHECK(countOf(text, "STYLED_ITEM(") == 4 && countOf(text, "'front right'") >= 2 && countOf(text, "'rear left'") == 0);
        CHECK(countOf(text, "'wheel 2'") == 1);

        CHECK_THROWS(cart.place(7));
        CHECK_THROWS(cart.place(tyre, Mat4::scaling({1, 0, 1})));
        CHECK_THROWS(cart.add("nothing", nurbs::Shell{}));
        CHECK_THROWS(nurbs::stepText(nurbs::Assembly{}));
    }
}

TEST(nurbs_step_import) {
    // Solids on planes, cylinders, cones, spheres and tori, as the B-Rep
    // writer puts them, read back as shells of trimmed NURBS faces.
    {
        const std::vector<brep::Body> bodies{brep::makeBox({4, 3, 2}), brep::makeCylinder(1.0, 3.0), brep::makeCone(2.0, 1.0, 3.0),
                                             brep::makeSphere(1.5), brep::makeTorus(3.0, 1.0)};
        const double volumes[] = {24.0, 3.0 * kPi, 7.0 * kPi, 4.5 * kPi, 6.0 * kPi * kPi};
        const nurbs::StepImport in = nurbs::importStepText(brep::stepText(bodies), 1e-4);
        CHECK(in.solids == 5 && in.solidsLeftOut == 0 && in.openSolids == 0 && in.facesLeftOut == 0);
        CHECK(in.assembly.parts.size() == 5 && in.assembly.instances.size() == 5);
        if (in.assembly.parts.size() == 5) {
            for (std::size_t i = 0; i < 5; ++i) {
                const nurbs::Shell& shell = in.assembly.parts[i].shell;
                CHECK(shell.closed());
                if (shell.closed()) CHECK_NEAR(shell.volume(), volumes[i], 1e-3 * volumes[i]);
            }
        }
    }
    // An assembly as the assembly writer puts it: the parts once, placed
    // three times, read back with the same placements.
    {
        nurbs::Assembly out;
        out.name = "jig";
        const int block = out.add("block", boxShell({0, 0, 0}, {4, 3, 2}), {0.8, 0.2, 0.2});
        const int ball = out.add("ball", ballShell({0, 0, 0}, 1.0));
        out.place(block);
        out.place(block, Mat4::translation({10, 0, 0}) * Mat4::rotation(kZ, 0.7));
        out.place(ball, Mat4::translation({2, 1.5, 4}));
        const nurbs::StepImport in = nurbs::importStepText(nurbs::stepText(out), 1e-4);
        CHECK(in.assembly.parts.size() == 2 && in.assembly.instances.size() == 3);
        CHECK(in.openSolids == 0 && in.facesLeftOut == 0);
        if (in.assembly.parts.size() == 2 && in.assembly.instances.size() == 3) {
            CHECK(in.assembly.parts[0].name == "block" && in.assembly.parts[1].name == "ball");
            CHECK_NEAR(in.assembly.parts[0].colour.x, 0.8, 1e-9);
            for (int i = 0; i < 3; ++i) {
                const Vec3 a = out.placed(i).centroid(), b = in.assembly.placed(i).centroid();
                CHECK_NEAR((a - b).length(), 0.0, 1e-3);
                CHECK_NEAR(in.assembly.placed(i).volume(), out.placed(i).volume(), 1e-3 * out.placed(i).volume());
            }
        }
    }
}

TEST(nurbs_step_round_trip) {
    nurbs::Geometry out;
    out.curves = {wavy(), nurbs::circle({1, 2, 3}, kZ, 2.0), nurbs::line({0, 0, 0}, {1, 1, 1}),
                  nurbs::interpolate({{0, 0, 0}, {1, 2, 0}, {3, 3, 1}, {5, 1, 2}, {6, 0, 0}}, 3)};
    out.surfaces = {nurbs::sphere(kOrigin, 2.0), nurbs::bilinear({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 1}),
                    nurbs::revolve(wavy(), {0, -5, 0}, kX, 2.0), nurbs::extrude(wavy(), {0, 0, 3}),
                    nurbs::torus(kOrigin, kZ, 5.0, 1.0)};
    const std::string text = nurbs::stepText(out);
    CHECK(text.find("ISO-10303-21;") == 0);
    CHECK(text.find("B_SPLINE_CURVE_WITH_KNOTS(''") != std::string::npos);
    CHECK(text.find("RATIONAL_B_SPLINE_CURVE(") != std::string::npos);
    CHECK(text.find("B_SPLINE_SURFACE_WITH_KNOTS(''") != std::string::npos);
    CHECK(text.find("RATIONAL_B_SPLINE_SURFACE(") != std::string::npos);
    CHECK(text.find("GEOMETRIC_SET(") != std::string::npos);
    // A circle of four quarter arcs: each inner knot twice.
    CHECK(text.find("(3,2,2,2,3),(0.,0.25,0.5,0.75,1.)") != std::string::npos);

    const nurbs::Geometry in = nurbs::parseStep(text);
    CHECK(in.curves.size() == out.curves.size());
    CHECK(in.surfaces.size() == out.surfaces.size());
    if (in.curves.size() != out.curves.size() || in.surfaces.size() != out.surfaces.size()) return;
    for (std::size_t i = 0; i < out.curves.size(); ++i) {
        CHECK(in.curves[i].degree == out.curves[i].degree);
        CHECK(in.curves[i].knots == out.curves[i].knots);
        CHECK(in.curves[i].rational() == out.curves[i].rational());
        CHECK_NEAR(apart(in.curves[i], out.curves[i]), 0.0, 1e-12);
    }
    for (std::size_t i = 0; i < out.surfaces.size(); ++i) {
        CHECK(in.surfaces[i].countU == out.surfaces[i].countU);
        CHECK(in.surfaces[i].countV == out.surfaces[i].countV);
        CHECK(in.surfaces[i].knotsU == out.surfaces[i].knotsU);
        CHECK(in.surfaces[i].knotsV == out.surfaces[i].knotsV);
        CHECK_NEAR(apart(in.surfaces[i], out.surfaces[i]), 0.0, 1e-12);
    }
    // Written again, the same text but for the time stamp.
    const std::string again = nurbs::stepText(in);
    CHECK(again.substr(again.find("DATA;")) == text.substr(text.find("DATA;")));

    // Splines as other systems lay them out: spread over lines, with
    // comments, the parts of a rational one in another order.
    const std::string foreign =
        "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=CARTESIAN_POINT('',(1.,1.,0.));\n"
        "#3=CARTESIAN_POINT('',(2.,0.,0.));\n"
        "#10 = B_SPLINE_CURVE_WITH_KNOTS ( 'arc', 2, ( #1, #2, #3 ),\n"
        "   .UNSPECIFIED., .F., .F., ( 3, 3 ), ( 0.E+00, 1.E+00 ), .UNSPECIFIED. ) ;\n"
        "/* a quarter circle */\n"
        "#11=(B_SPLINE_CURVE(2,(#3,#12,#13),.CIRCULAR_ARC.,.F.,.F.)\n"
        "  RATIONAL_B_SPLINE_CURVE((1.,0.707106781186548,1.))\n"
        "  B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)\n"
        "  BOUNDED_CURVE() CURVE() GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM(''));\n"
        "#12=CARTESIAN_POINT('',(2.,2.,0.));\n#13=CARTESIAN_POINT('',(0.,2.,0.));\n"
        "ENDSEC;\nEND-ISO-10303-21;\n";
    const nurbs::Geometry read = nurbs::parseStep(foreign);
    CHECK(read.curves.size() == 2);
    CHECK(read.surfaces.empty());
    if (read.curves.size() == 2) {
        CHECK_NEAR((read.curves[0].at(0.5) - Vec3{1, 0.5, 0}).length(), 0.0, 1e-15);
        for (const Vec3& p : read.curves[1].sample(20)) CHECK_NEAR((p - Vec3{0, 0, 0}).length(), 2.0, 1e-13);
        CHECK_REL(read.curves[1].length(), kPi);
    }

    // Files it cannot use.
    CHECK_THROWS(nurbs::parseStep("not a step file"));
    CHECK_THROWS(nurbs::parseStep(brep::stepText({brep::makeBox({1, 1, 1})})));
    CHECK_THROWS(nurbs::stepText(nurbs::Geometry{}));
    // A periodic spline, as other systems write closed curves: knots not
    // clamped, the first control points repeated at the end. It is read as
    // the same curve with clamped knots. Here a closed quadratic through the
    // midpoints of a square's sides.
    const std::string periodic =
        "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(1.,1.,0.));\n#2=CARTESIAN_POINT('',(-1.,1.,0.));\n"
        "#3=CARTESIAN_POINT('',(-1.,-1.,0.));\n#4=CARTESIAN_POINT('',(1.,-1.,0.));\n"
        "#10=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#2,#3,#4,#1,#2),.UNSPECIFIED.,.T.,.F.,"
        "(1,1,1,1,1,1,1,1,1),(-2.,-1.,0.,1.,2.,3.,4.,5.,6.),.UNSPECIFIED.);\n"
        "ENDSEC;\nEND-ISO-10303-21;\n";
    const nurbs::Geometry loop = nurbs::parseStep(periodic);
    CHECK(loop.curves.size() == 1);
    if (loop.curves.size() == 1) {
        const Curve& c = loop.curves[0];
        c.validate();
        CHECK_NEAR(c.first(), 0.0, 0.0);
        CHECK_NEAR(c.last(), 4.0, 0.0);
        CHECK(c.closed());
        // A uniform quadratic passes through the middle of each leg of its polygon.
        CHECK_NEAR((c.at(0.0) - Vec3{0, 1, 0}).length(), 0.0, 1e-14);
        CHECK_NEAR((c.at(1.0) - Vec3{-1, 0, 0}).length(), 0.0, 1e-14);
        CHECK_NEAR((c.at(2.0) - Vec3{0, -1, 0}).length(), 0.0, 1e-14);
        CHECK_NEAR((c.at(0.5) - Vec3{-0.75, 0.75, 0}).length(), 0.0, 1e-14);
        // Smooth across the place where it closes.
        CHECK_NEAR((c.tangent(0.0) - c.tangent(4.0)).length(), 0.0, 1e-13);
    }
    // The same through the functions themselves, for a surface too: a tube
    // whose section is that closed curve.
    const Surface tube = nurbs::fromUnclamped(
        2, 1, 6, 2,
        {{1, 1, 0}, {1, 1, 3}, {-1, 1, 0}, {-1, 1, 3}, {-1, -1, 0}, {-1, -1, 3},
         {1, -1, 0}, {1, -1, 3}, {1, 1, 0}, {1, 1, 3}, {-1, 1, 0}, {-1, 1, 3}},
        {-2, -1, 0, 1, 2, 3, 4, 5, 6}, {0, 0, 1, 1});
    CHECK_NEAR((tube.at(0.5, 0.5) - Vec3{-0.75, 0.75, 1.5}).length(), 0.0, 1e-14);
    CHECK(inspect(tube.tessellate(4, 2)).boundaryEdges == 32);  // closed round: only the two rims
    CHECK_THROWS(nurbs::fromUnclamped(2, {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}, {0, 1, 2, 2, 2, 3}));
    CHECK_THROWS(nurbs::fromUnclamped(2, {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}, {0, 1, 2, 3, 4}));
    // An ellipse as one polynomial piece of high degree: its length needs
    // more than one round of quadrature.
    const Curve oval = nurbs::arc(kOrigin, kX * 5.0, kY * 2.0, 0.0, 2.0 * kPi);
    CHECK_REL(oval.elevated(4).length(), oval.length());
    CHECK_NEAR(oval.length(), 23.0131125957, 1e-9);
    std::string dangling = foreign;
    dangling.replace(dangling.find("( #1, #2, #3 )"), 14, "( #1, #2, #99 )");
    CHECK_THROWS(nurbs::parseStep(dangling));
    // The B-Rep reader still finds its solids and ignores free geometry.
    CHECK_THROWS(brep::parseStep(text));
}

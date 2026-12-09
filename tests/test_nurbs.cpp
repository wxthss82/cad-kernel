// Tests for NURBS curves and surfaces.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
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

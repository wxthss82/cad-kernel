// Polygon kernel tests, and main() for the whole suite.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "cad/cad.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

// Area of a regular n-gon inscribed in a circle of radius r.
double ngonArea(int n, double r) { return 0.5 * n * r * r * std::sin(2.0 * kPi / n); }

// ---------------------------------------------------------------- math

TEST(vec3_basics) {
    const Vec3 a{1, 2, 3};
    const Vec3 b{4, 5, 6};
    CHECK_NEAR(dot(a, b), 32.0, 1e-12);
    const Vec3 c = cross(a, b);
    CHECK_NEAR(c.x, -3.0, 1e-12);
    CHECK_NEAR(c.y, 6.0, 1e-12);
    CHECK_NEAR(c.z, -3.0, 1e-12);
    CHECK_NEAR((Vec3{3, 4, 0}).length(), 5.0, 1e-12);
    CHECK_NEAR(Vec3{}.normalized().length(), 0.0, 1e-12);
}

TEST(mat4_transforms) {
    const Mat4 r = Mat4::rotation({0, 0, 1}, radians(90.0));
    const Vec3 p = r.transformPoint({1, 0, 0});
    CHECK_NEAR(p.x, 0.0, 1e-12);
    CHECK_NEAR(p.y, 1.0, 1e-12);

    // (A * B) applies B first.
    const Mat4 m = Mat4::translation({10, 0, 0}) * r;
    const Vec3 q = m.transformPoint({1, 0, 0});
    CHECK_NEAR(q.x, 10.0, 1e-12);
    CHECK_NEAR(q.y, 1.0, 1e-12);

    CHECK_NEAR(Mat4::scaling({2, 3, -1}).linearDeterminant(), -6.0, 1e-12);
}

// ---------------------------------------------------------------- primitives

TEST(box_properties) {
    const Solid box = makeBox({2, 3, 4}, {1, 1, 1});
    const MassProperties mp = box.massProperties();
    CHECK_NEAR(mp.volume, 24.0, 1e-12);
    CHECK_NEAR(mp.surfaceArea, 52.0, 1e-12);
    CHECK_NEAR(mp.centroid.x, 1.0, 1e-12);
    CHECK_NEAR(mp.centroid.y, 1.0, 1e-12);
    CHECK_NEAR(mp.centroid.z, 1.0, 1e-12);
    const AABB b = box.bounds();
    CHECK_NEAR(b.min.x, 0.0, 1e-12);
    CHECK_NEAR(b.max.z, 3.0, 1e-12);
    CHECK(box.triangulate().isWatertight());
    CHECK(box.triangulate().vertices.size() == 8);
    CHECK(box.triangulate().triangles.size() == 12);
}

TEST(sphere_properties) {
    const double r = 2.0;
    const Solid sphere = makeSphere(r, 64, 32, {1, 2, 3});
    const MassProperties mp = sphere.massProperties();
    const double exactVolume = 4.0 / 3.0 * kPi * r * r * r;
    CHECK_NEAR(mp.volume, exactVolume, 0.01 * exactVolume);
    CHECK(mp.volume < exactVolume);  // inscribed polyhedron
    CHECK_NEAR(mp.surfaceArea, 4.0 * kPi * r * r, 0.01 * 4.0 * kPi * r * r);
    CHECK_NEAR(mp.centroid.x, 1.0, 1e-9);
    CHECK_NEAR(mp.centroid.y, 2.0, 1e-9);
    CHECK_NEAR(mp.centroid.z, 3.0, 1e-9);
    CHECK(sphere.triangulate().isWatertight());
}

TEST(cylinder_and_cone_properties) {
    const int n = 32;
    const Solid cyl = makeCylinder(1.5, 4.0, n);
    CHECK_NEAR(cyl.volume(), ngonArea(n, 1.5) * 4.0, 1e-10);
    CHECK_NEAR(cyl.massProperties().centroid.z, 2.0, 1e-10);
    CHECK(cyl.triangulate().isWatertight());

    const Solid cone = makeCone(2.0, 0.0, 3.0, n);
    CHECK_NEAR(cone.volume(), ngonArea(n, 2.0) * 3.0 / 3.0, 1e-10);
    CHECK_NEAR(cone.massProperties().centroid.z, 0.75, 1e-10);
    CHECK(cone.triangulate().isWatertight());

    const Solid inverted = makeCone(0.0, 2.0, 3.0, n);
    CHECK_NEAR(inverted.volume(), cone.volume(), 1e-10);

    const Solid frustum = makeCone(2.0, 1.0, 3.0, n);
    CHECK_NEAR(frustum.volume(), ngonArea(n, 1.0) * 3.0 * (4.0 + 2.0 + 1.0) / 3.0, 1e-10);
}

TEST(torus_properties) {
    const Solid torus = makeTorus(3.0, 1.0, 64, 32);
    const double exact = 2.0 * kPi * kPi * 3.0 * 1.0 * 1.0;
    CHECK_NEAR(torus.volume(), exact, 0.02 * exact);
    CHECK(torus.volume() > 0.0);
    CHECK(torus.triangulate().isWatertight());
}

TEST(primitive_argument_validation) {
    CHECK_THROWS(makeBox({1, 0, 1}));
    CHECK_THROWS(makeSphere(-1.0));
    CHECK_THROWS(makeSphere(1.0, 2, 8));
    CHECK_THROWS(makeCylinder(1.0, 0.0));
    CHECK_THROWS(makeCone(0.0, 0.0, 1.0));
    CHECK_THROWS(makeTorus(1.0, 2.0));
}

// ---------------------------------------------------------------- transforms

TEST(transforms_preserve_orientation) {
    const Solid box = makeBox({1, 2, 3});
    const Solid moved = box.translated({5, 6, 7}).rotated({0, 0, 1}, radians(90.0));
    const MassProperties mp = moved.massProperties();
    CHECK_NEAR(mp.volume, 6.0, 1e-10);
    CHECK_NEAR(mp.centroid.x, -6.0, 1e-10);
    CHECK_NEAR(mp.centroid.y, 5.0, 1e-10);
    CHECK_NEAR(mp.centroid.z, 7.0, 1e-10);

    CHECK_NEAR(box.scaled({2, 2, 2}).volume(), 48.0, 1e-10);
    // Mirroring must not turn the solid inside out.
    CHECK_NEAR(box.scaled({-1, 1, 1}).volume(), 6.0, 1e-10);
}

// ---------------------------------------------------------------- sweeps

TEST(ear_clipping_concave) {
    const std::vector<Vec2> l = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    CHECK_NEAR(signedArea(l), 5.0, 1e-12);
    const auto tris = triangulatePolygon(l);
    CHECK(tris.size() == 4);
    double area = 0.0;
    for (const auto& t : tris) area += signedArea({l[t[0]], l[t[1]], l[t[2]]});
    CHECK_NEAR(area, 5.0, 1e-12);
}

// A perforated plate: a square with 400 round holes on a grid. The
// triangles must cover the square less the holes exactly, all turn
// counter-clockwise, and come quickly.
TEST(triangulate_many_holes) {
    std::vector<Vec2> points{{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    std::vector<std::vector<std::size_t>> loops{{0, 1, 2, 3}};
    const int sides = 24;
    double holes = 0.0;
    for (int i = 0; i < 20; ++i) {
        for (int j = 0; j < 20; ++j) {
            std::vector<Vec2> ring;
            for (int k = 0; k < sides; ++k) {
                const double a = -2.0 * kPi * k / sides;  // clockwise
                ring.push_back({5.0 * i + 2.5 + 1.5 * std::cos(a), 5.0 * j + 2.5 + 1.5 * std::sin(a)});
            }
            holes += -signedArea(ring);
            std::vector<std::size_t> loop;
            for (const Vec2& p : ring) {
                loop.push_back(points.size());
                points.push_back(p);
            }
            loops.push_back(loop);
        }
    }
    const auto tris = triangulateLoops(points, loops);
    double area = 0.0;
    bool allCounterClockwise = true;
    for (const auto& t : tris) {
        const double a = signedArea({points[t[0]], points[t[1]], points[t[2]]});
        area += a;
        allCounterClockwise = allCounterClockwise && a > 0.0;
    }
    CHECK(allCounterClockwise);
    CHECK_NEAR(area, 100.0 * 100.0 - holes, 1e-6);
    CHECK(tris.size() == points.size() + 2 * 400 - 2);
}

TEST(extrude_concave_profile) {
    const std::vector<Vec2> l = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    const Solid solid = extrude(l, 2.0);
    CHECK_NEAR(solid.volume(), 10.0, 1e-10);
    CHECK_NEAR(solid.surfaceArea(), 2.0 * 5.0 + 12.0 * 2.0, 1e-10);
    CHECK(solid.triangulate().isWatertight());

    // Clockwise input gives the same solid.
    const std::vector<Vec2> reversed(l.rbegin(), l.rend());
    CHECK_NEAR(extrude(reversed, 2.0).volume(), 10.0, 1e-10);

    CHECK_THROWS(extrude({{0, 0}, {1, 0}}, 1.0));
    CHECK_THROWS(extrude(l, 0.0));
    CHECK_THROWS(extrude({{0, 0}, {1, 0}, {2, 0}}, 1.0));
}

TEST(revolve_profiles) {
    const int n = 48;
    // Washer: 1 <= r <= 2, 0 <= z <= 1.
    const Solid washer = revolve({{1, 0}, {2, 0}, {2, 1}, {1, 1}}, n);
    CHECK_NEAR(washer.volume(), (ngonArea(n, 2.0) - ngonArea(n, 1.0)) * 1.0, 1e-10);
    CHECK(washer.triangulate().isWatertight());

    // Profile touching the axis: a cone.
    const Solid cone = revolve({{0, 0}, {2, 0}, {0, 3}}, n);
    CHECK_NEAR(cone.volume(), ngonArea(n, 2.0) * 3.0 / 3.0, 1e-10);
    CHECK(cone.triangulate().isWatertight());

    CHECK_THROWS(revolve({{-1, 0}, {2, 0}, {2, 1}}, n));
    CHECK_THROWS(revolve({{1, 0}, {2, 0}, {2, 1}}, 2));
}

// ---------------------------------------------------------------- booleans

TEST(boolean_overlapping_boxes) {
    const Solid a = makeBox({2, 2, 2}, {1, 1, 1});  // [0,2]^3
    const Solid b = makeBox({2, 2, 2}, {2, 2, 2});  // [1,3]^3
    CHECK_NEAR((a | b).volume(), 15.0, 1e-9);
    CHECK_NEAR((a - b).volume(), 7.0, 1e-9);
    CHECK_NEAR((b - a).volume(), 7.0, 1e-9);
    CHECK_NEAR((a & b).volume(), 1.0, 1e-9);
    const MassProperties mp = (a & b).massProperties();
    CHECK_NEAR(mp.centroid.x, 1.5, 1e-9);
    CHECK_NEAR(mp.surfaceArea, 6.0, 1e-9);
}

TEST(boolean_coplanar_faces) {
    const Solid a = makeBox({1, 1, 1}, {0.5, 0.5, 0.5});
    const Solid b = makeBox({1, 1, 1}, {1.5, 0.5, 0.5});  // shares the x = 1 face
    const Solid u = a | b;
    CHECK_NEAR(u.volume(), 2.0, 1e-9);
    CHECK_NEAR(u.surfaceArea(), 10.0, 1e-9);  // the shared face is removed
    CHECK_NEAR((a & b).volume(), 0.0, 1e-9);
    CHECK_NEAR((a - b).volume(), 1.0, 1e-9);

    // Identical solids.
    CHECK_NEAR((a | a).volume(), 1.0, 1e-9);
    CHECK_NEAR((a & a).volume(), 1.0, 1e-9);
    CHECK_NEAR((a - a).volume(), 0.0, 1e-9);
}

TEST(boolean_disjoint_and_empty) {
    const Solid a = makeBox({1, 1, 1});
    const Solid far = makeBox({1, 1, 1}, {10, 0, 0});
    CHECK_NEAR((a | far).volume(), 2.0, 1e-12);
    CHECK_NEAR((a - far).volume(), 1.0, 1e-12);
    CHECK((a & far).empty());

    const Solid none;
    CHECK_NEAR((a | none).volume(), 1.0, 1e-12);
    CHECK_NEAR((none | a).volume(), 1.0, 1e-12);
    CHECK_NEAR((a - none).volume(), 1.0, 1e-12);
    CHECK((none - a).empty());
    CHECK((a & none).empty());
}

TEST(boolean_nested) {
    const Solid outer = makeBox({4, 4, 4});
    const Solid inner = makeBox({1, 1, 1});
    CHECK_NEAR((outer | inner).volume(), 64.0, 1e-9);
    CHECK_NEAR((outer & inner).volume(), 1.0, 1e-9);
    CHECK_NEAR((outer - inner).volume(), 63.0, 1e-9);  // internal cavity
    CHECK_NEAR((outer - inner).surfaceArea(), 96.0 + 6.0, 1e-9);
    CHECK((inner - outer).empty());
}

TEST(boolean_drilled_plate) {
    const int n = 32;
    const Solid plate = makeBox({4, 4, 1}, {0, 0, 0.5});
    const Solid drill = makeCylinder(1.0, 3.0, n).translated({0, 0, -1});
    const Solid drilled = plate - drill;
    CHECK_NEAR(drilled.volume(), 16.0 - ngonArea(n, 1.0), 1e-8);
    const MassProperties mp = drilled.massProperties();
    CHECK_NEAR(mp.centroid.x, 0.0, 1e-8);
    CHECK_NEAR(mp.centroid.z, 0.5, 1e-8);
}

TEST(boolean_inclusion_exclusion) {
    const Solid sphere = makeSphere(1.0, 32, 16);
    const Solid box = makeBox({1.5, 1.5, 1.5}, {0.4, 0.3, 0.2});
    const double vs = sphere.volume();
    const double vb = box.volume();
    const double vu = (sphere | box).volume();
    const double vi = (sphere & box).volume();
    CHECK(vi > 0.0 && vi < vs && vi < vb);
    CHECK_NEAR(vu, vs + vb - vi, 1e-7);
    CHECK_NEAR((sphere - box).volume(), vs - vi, 1e-7);
    CHECK_NEAR((box - sphere).volume(), vb - vi, 1e-7);

    const Solid torus = makeTorus(1.0, 0.4, 32, 16).rotated({1, 0, 0}, radians(35.0));
    const double vt = torus.volume();
    const double vti = (torus & sphere).volume();
    CHECK_NEAR((torus | sphere).volume(), vt + vs - vti, 1e-7);
}

// ---------------------------------------------------------------- advanced

TEST(boolean_results_are_watertight) {
    const Solid a = makeBox({2, 2, 2}, {1, 1, 1});
    const Solid b = makeBox({2, 2, 2}, {2, 2, 2});
    CHECK((a | b).triangulate().isWatertight());
    CHECK((a - b).triangulate().isWatertight());
    CHECK((a & b).triangulate().isWatertight());

    const Solid plate = makeBox({4, 4, 1}, {0, 0, 0.5});
    const Solid drill = makeCylinder(1.0, 3.0, 32).translated({0, 0, -1});
    CHECK((plate - drill).triangulate().isWatertight());

    const Solid sphere = makeSphere(1.0, 32, 16);
    const Solid box = makeBox({1.5, 1.5, 1.5}, {0.4, 0.3, 0.2});
    CHECK((sphere | box).triangulate().isWatertight());
    CHECK((sphere - box).triangulate().isWatertight());
    CHECK((sphere & box).triangulate().isWatertight());

    const Solid cavity = makeBox({4, 4, 4}) - makeBox({1, 1, 1});
    CHECK(cavity.triangulate().isWatertight());
}

TEST(inertia_tensor) {
    // Box a x b x c: Ixx = V (b^2 + c^2) / 12, independent of position.
    const Solid box = makeBox({2, 3, 4}, {5, -6, 7});
    const Inertia i = box.massProperties().inertia;
    CHECK_NEAR(i.xx, 24.0 * (9.0 + 16.0) / 12.0, 1e-9);
    CHECK_NEAR(i.yy, 24.0 * (4.0 + 16.0) / 12.0, 1e-9);
    CHECK_NEAR(i.zz, 24.0 * (4.0 + 9.0) / 12.0, 1e-9);
    CHECK_NEAR(i.xy, 0.0, 1e-9);
    CHECK_NEAR(i.xz, 0.0, 1e-9);
    CHECK_NEAR(i.yz, 0.0, 1e-9);

    // Solid sphere: I = 2/5 V r^2 about any axis.
    const Solid sphere = makeSphere(1.0, 96, 48);
    const MassProperties mp = sphere.massProperties();
    CHECK_NEAR(mp.inertia.xx, 0.4 * mp.volume, 0.005 * mp.volume);
    CHECK_NEAR(mp.inertia.zz, 0.4 * mp.volume, 0.005 * mp.volume);

    // Rotating a body 45 degrees about Z gives a non-zero product of inertia.
    const Inertia r = makeBox({4, 1, 1}).rotated({0, 0, 1}, radians(45.0)).massProperties().inertia;
    CHECK_NEAR(r.xy, 4.0 * (16.0 - 1.0) / 12.0 / 2.0, 1e-9);
}

TEST(revolve_partial_angle) {
    const int n = 48;
    const std::vector<Vec2> profile = {{1, 0}, {2, 0}, {2, 1}, {1, 1}};
    const Solid quarter = revolve(profile, n, radians(90.0));
    CHECK_NEAR(quarter.volume(), (ngonArea(n, 2.0) - ngonArea(n, 1.0)) / 4.0, 1e-10);
    CHECK(quarter.triangulate().isWatertight());
    const AABB b = quarter.bounds();
    CHECK_NEAR(b.min.x, 0.0, 1e-9);
    CHECK_NEAR(b.min.y, 0.0, 1e-9);
    CHECK_NEAR(b.max.x, 2.0, 1e-9);
    CHECK_NEAR(b.max.y, 2.0, 1e-9);

    // A profile on the axis, swept three quarters of a turn.
    const Solid wedge = revolve({{0, 0}, {2, 0}, {0, 3}}, n, radians(270.0));
    CHECK_NEAR(wedge.volume(), ngonArea(n, 2.0) * 0.75, 1e-10);
    CHECK(wedge.triangulate().isWatertight());

    CHECK_THROWS(revolve(profile, n, 0.0));
    CHECK_THROWS(revolve(profile, n, 7.0));
}

TEST(extrude_taper_and_twist) {
    const std::vector<Vec2> square = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};

    ExtrudeOptions taper;
    taper.scale = 0.5;
    const Solid frustum = extrude(square, 2.0, taper);
    CHECK_NEAR(frustum.volume(), 2.0 / 3.0 * (4.0 + 1.0 + 2.0), 1e-10);
    CHECK(frustum.triangulate().isWatertight());
    CHECK_NEAR(frustum.bounds().max.z, 2.0, 1e-12);

    ExtrudeOptions twist;
    twist.twist = radians(90.0);
    twist.slices = 32;
    const Solid twisted = extrude(square, 5.0, twist);
    CHECK_NEAR(twisted.volume(), 20.0, 0.002 * 20.0);
    CHECK(twisted.triangulate().isWatertight());
    // The top face is the square turned by 90 degrees: same footprint.
    CHECK_NEAR(twisted.bounds().max.x, std::sqrt(2.0), 1e-3);

    ExtrudeOptions bad;
    bad.scale = 0.0;
    CHECK_THROWS(extrude(square, 1.0, bad));
}

TEST(extrude_with_holes) {
    const std::vector<Vec2> outer = {{0, 0}, {4, 0}, {4, 4}, {0, 4}};
    ExtrudeOptions opts;
    opts.holes = {{{1, 1}, {2, 1}, {2, 2}, {1, 2}}, {{2.5, 2.5}, {3.5, 2.5}, {3, 3.5}}};
    const Solid solid = extrude(outer, 2.0, opts);
    CHECK_NEAR(solid.volume(), (16.0 - 1.0 - 0.5) * 2.0, 1e-9);
    const double holePerimeter = 4.0 + 1.0 + 2.0 * std::sqrt(1.25);
    CHECK_NEAR(solid.surfaceArea(), 2.0 * 14.5 + 16.0 * 2.0 + holePerimeter * 2.0, 1e-9);
    CHECK(solid.triangulate().isWatertight());

    // Holes follow the twist.
    ExtrudeOptions twisted = opts;
    twisted.twist = radians(60.0);
    twisted.slices = 24;
    const Solid t = extrude(outer, 2.0, twisted);
    CHECK_NEAR(t.volume(), 29.0, 0.02 * 29.0);
    CHECK(t.triangulate().isWatertight());

    ExtrudeOptions badHole;
    badHole.holes = {{{1, 1}, {2, 1}}};
    CHECK_THROWS(extrude(outer, 2.0, badHole));
    ExtrudeOptions outside;
    outside.holes = {{{5, 5}, {6, 5}, {6, 6}}};
    CHECK_THROWS(extrude(outer, 2.0, outside));

    // A concave outline with a hole in each arm.
    const std::vector<Vec2> l = {{0, 0}, {6, 0}, {6, 2}, {2, 2}, {2, 6}, {0, 6}};
    ExtrudeOptions arms;
    arms.holes = {{{4, 0.5}, {5, 0.5}, {5, 1.5}, {4, 1.5}}, {{0.5, 4}, {1.5, 4}, {1.5, 5}, {0.5, 5}}};
    const Solid bracket = extrude(l, 1.0, arms);
    CHECK_NEAR(bracket.volume(), 20.0 - 2.0, 1e-9);
    CHECK(bracket.triangulate().isWatertight());
}

TEST(patterns_and_mirror) {
    const Solid unit = makeBox({1, 1, 1});
    const Solid row = linearPattern(unit, {2, 0, 0}, 3);
    CHECK_NEAR(row.volume(), 3.0, 1e-12);
    CHECK_NEAR(row.massProperties().centroid.x, 2.0, 1e-12);
    // Overlapping copies are merged, not double counted.
    CHECK_NEAR(linearPattern(unit, {0.5, 0, 0}, 3).volume(), 2.0, 1e-9);

    const Solid ring = circularPattern(unit.translated({3, 0, 0}), {0, 0, 1}, 4);
    const MassProperties mp = ring.massProperties();
    CHECK_NEAR(mp.volume, 4.0, 1e-9);
    CHECK_NEAR(mp.centroid.x, 0.0, 1e-9);
    CHECK_NEAR(mp.centroid.y, 0.0, 1e-9);

    // A partial arc puts copies at both ends.
    const Solid arc = circularPattern(unit.translated({3, 0, 0}), {0, 0, 1}, 3, radians(180.0));
    CHECK_NEAR(arc.bounds().min.x, -3.5, 1e-9);
    CHECK_NEAR(arc.bounds().max.y, 3.5, 1e-9);

    CHECK_THROWS(linearPattern(unit, {1, 0, 0}, 0));
    CHECK_THROWS(circularPattern(unit, {0, 0, 0}, 3));

    const Solid mirrored = unit.translated({1.5, 0, 0}).mirrored({1, 0, 0});
    CHECK_NEAR(mirrored.volume(), 1.0, 1e-12);
    CHECK_NEAR(mirrored.massProperties().centroid.x, -1.5, 1e-12);
    // Mirror across the plane x = 3.
    const Solid shifted = unit.mirrored({2, 0, 0}, 6.0);
    CHECK_NEAR(shifted.massProperties().centroid.x, 6.0, 1e-12);
}

TEST(plane_cut) {
    const Solid box = makeBox({2, 2, 2});
    const Solid kept = box.cut({1, 0, 0}, 0.5);
    CHECK_NEAR(kept.volume(), 6.0, 1e-9);
    CHECK_NEAR(kept.bounds().max.x, 0.5, 1e-9);
    CHECK_NEAR(kept.surfaceArea(), 2.0 * 4.0 + 4.0 * 3.0, 1e-9);
    CHECK(kept.triangulate().isWatertight());

    // Opposite normal keeps the other part; a non-unit normal scales w.
    CHECK_NEAR(box.cut({-2, 0, 0}, -1.0).volume(), 2.0, 1e-9);
    CHECK_NEAR(box.cut({0, 0, -1}, 0.0).massProperties().centroid.z, 0.5, 1e-9);

    // Diagonal plane through the centre halves the box.
    CHECK_NEAR(box.cut({1, 1, 1}, 0.0).volume(), 4.0, 1e-9);

    const Solid sphere = makeSphere(1.0, 32, 16);
    const Solid half = sphere.cut({0, 0, 1}, 0.0);
    CHECK_NEAR(half.volume(), sphere.volume() / 2.0, 1e-9);
    CHECK(half.triangulate().isWatertight());

    // Planes that miss the solid keep everything or nothing.
    CHECK_NEAR(box.cut({1, 0, 0}, 5.0).volume(), 8.0, 1e-9);
    CHECK_NEAR(box.cut({1, 0, 0}, -5.0).volume(), 0.0, 1e-9);
    CHECK_THROWS(box.cut({0, 0, 0}, 1.0));
}

TEST(stl_round_trip) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "cad_kernel_roundtrip";
    fs::create_directories(dir);

    const Solid part = makeBox({4, 4, 1}, {0, 0, 0.5}) -
                       makeCylinder(1.0, 3.0, 32).translated({0, 0, -1});
    const TriMesh mesh = part.triangulate();
    const double volume = part.volume();

    writeStlBinary(mesh, (dir / "part.stl").string());
    const Solid fromBinary = readStl((dir / "part.stl").string());
    CHECK(fromBinary.polygons().size() == mesh.triangles.size());
    CHECK_NEAR(fromBinary.volume(), volume, 1e-5);
    CHECK(fromBinary.triangulate().isWatertight());

    writeStlAscii(mesh, (dir / "part_ascii.stl").string(), "part");
    const Solid fromAscii = readStl((dir / "part_ascii.stl").string());
    CHECK(fromAscii.polygons().size() == mesh.triangles.size());
    CHECK_NEAR(fromAscii.volume(), volume, 1e-7);

    // An imported solid takes part in booleans like any other.
    CHECK_NEAR((fromBinary & makeBox({2, 8, 8}, {1, 0, 0})).volume(), volume / 2.0, 1e-5);

    CHECK_THROWS(readStl((dir / "missing.stl").string()));
    writeObj(mesh, (dir / "not_stl.obj").string());
    CHECK_THROWS(readStl((dir / "not_stl.obj").string()));
    fs::remove_all(dir);
}

// ---------------------------------------------------------------- export

TEST(export_files) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "cad_kernel_tests";
    fs::create_directories(dir);

    const TriMesh mesh = makeBox({1, 1, 1}).triangulate();

    const fs::path stl = dir / "box.stl";
    writeStlBinary(mesh, stl.string());
    CHECK(fs::file_size(stl) == 84 + 50 * mesh.triangles.size());

    const fs::path ascii = dir / "box_ascii.stl";
    writeStlAscii(mesh, ascii.string(), "box");
    CHECK(fs::file_size(ascii) > 0);

    const fs::path obj = dir / "box.obj";
    writeObj(mesh, obj.string());
    CHECK(fs::file_size(obj) > 0);

    CHECK_THROWS(writeObj(mesh, (dir / "missing_dir" / "box.obj").string()));
    fs::remove_all(dir);
}

}  // namespace

int main(int argc, char** argv) {
    // Optional arguments select tests whose name contains one of them.
    const auto selected = [&](const char* name) {
        if (argc < 2) return true;
        for (int i = 1; i < argc; ++i) {
            if (std::string(name).find(argv[i]) != std::string::npos) return true;
        }
        return false;
    };
    int ran = 0;
    int failedTests = 0;
    for (const auto& test : testing::registry()) {
        if (!selected(test.name)) continue;
        ++ran;
        const int before = testing::g_failures;
        try {
            test.fn();
        } catch (const std::exception& e) {
            ++testing::g_failures;
            std::printf("    EXCEPTION: %s\n", e.what());
        }
        const bool ok = testing::g_failures == before;
        if (!ok) ++failedTests;
        std::printf("[%s] %s\n", ok ? " OK " : "FAIL", test.name);
    }
    std::printf("\n%d tests, %d failed\n", ran, failedTests);
    return failedTests == 0 && ran > 0 ? 0 : 1;
}

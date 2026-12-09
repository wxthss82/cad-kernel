// Tests for boolean operations on B-Rep bodies.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mesh.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

// The results are exact geometry, so closed forms should be met closely; the
// tolerance leaves room for the welding of nearly equal points.
#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-9 * std::max(1.0, std::abs(expected)))

// Everything a result should be: a valid solid with the expected topology,
// that meshes watertight, and that survives a trip through STEP.
void checkSolid(const brep::Body& body, std::size_t shells, int genus, bool cavity = false) {
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) {
        std::printf("    problem: %s\n", problem.c_str());
    }
    CHECK(report.ok());
    CHECK(report.shells == shells);
    CHECK(report.genus == genus);
    if (!report.ok()) return;

    const MassProperties exact = body.massProperties();
    for (const int segments : {12, 40}) {
        const TriMesh mesh = body.tessellate(segments).triangulate();
        const MeshReport meshReport = inspect(mesh);
        if (!meshReport.isSolid()) {
            std::printf("    mesh at %d segments: %zu boundary, %zu non-manifold, %zu inconsistent\n",
                        segments, meshReport.boundaryEdges, meshReport.nonManifoldEdges,
                        meshReport.inconsistentEdges);
        }
        CHECK(meshReport.isSolid());
        CHECK(meshReport.components == static_cast<int>(shells));
        CHECK(meshReport.genus == genus);
        if (segments == 40) {
            CHECK_NEAR(massProperties(mesh).volume, exact.volume, 0.02 * exact.volume);
        }
    }

    if (cavity) {
        CHECK_THROWS(brep::stepText({body}));
        return;
    }
    const std::vector<brep::Body> back = brep::parseStep(brep::stepText({body}));
    CHECK(back.size() == shells);
    double volume = 0.0;
    double area = 0.0;
    std::size_t faces = 0;
    for (const brep::Body& part : back) {
        const brep::Report r = part.validate();
        for (const std::string& problem : r.problems) {
            std::printf("    after STEP: %s\n", problem.c_str());
        }
        CHECK(r.ok());
        volume += part.massProperties().volume;
        area += part.massProperties().surfaceArea;
        faces += part.faces.size();
    }
    CHECK(faces == body.faces.size());
    CHECK_REL(volume, exact.volume);
    CHECK_REL(area, exact.surfaceArea);
}

brep::Body boxBetween(const Vec3& lo, const Vec3& hi) {
    return brep::makeBox(hi - lo, (lo + hi) / 2.0);
}

}  // namespace

// ---------------------------------------------------------------- flat faces

TEST(brep_boolean_overlapping_boxes) {
    const brep::Body a = boxBetween({-1, -1, -1}, {1, 1, 1});
    const brep::Body b = boxBetween({0, 0, 0}, {2, 2, 2});

    const brep::Body both = brep::unite(a, b);
    checkSolid(both, 1, 0);
    CHECK_REL(both.massProperties().volume, 15.0);
    CHECK_REL(both.massProperties().surfaceArea, 42.0);
    CHECK(both.faces.size() == 12);
    CHECK(both.vertices.size() == 20);
    CHECK(both.edges.size() == 30);

    const brep::Body common = brep::intersect(a, b);
    checkSolid(common, 1, 0);
    CHECK_REL(common.massProperties().volume, 1.0);
    // Nothing is left over from the cutting: a plain box.
    CHECK(common.faces.size() == 6);
    CHECK(common.edges.size() == 12);
    CHECK(common.vertices.size() == 8);
    CHECK_REL(common.massProperties().centroid.x, 0.5);

    const brep::Body notch = brep::subtract(a, b);
    checkSolid(notch, 1, 0);
    CHECK_REL(notch.massProperties().volume, 7.0);
    CHECK_REL(notch.massProperties().surfaceArea, 24.0);
    CHECK(notch.faces.size() == 9);

    // The operators are the same operations.
    CHECK_REL((a | b).massProperties().volume, 15.0);
    CHECK_REL((a & b).massProperties().volume, 1.0);
    CHECK_REL((a - b).massProperties().volume, 7.0);
    CHECK_REL((b - a).massProperties().volume, 7.0);
}

TEST(brep_boolean_touching_and_equal_bodies) {
    const brep::Body a = boxBetween({0, 0, 0}, {1, 1, 1});
    const brep::Body b = boxBetween({1, 0, 0}, {2, 1, 1});

    // Face to face: the shared wall disappears.
    const brep::Body bar = brep::unite(a, b);
    checkSolid(bar, 1, 0);
    CHECK_REL(bar.massProperties().volume, 2.0);
    CHECK_REL(bar.massProperties().surfaceArea, 10.0);
    CHECK(brep::intersect(a, b).faces.empty());
    const brep::Body same = brep::subtract(a, b);
    checkSolid(same, 1, 0);
    CHECK_REL(same.massProperties().volume, 1.0);
    CHECK(same.faces.size() == 6);

    // A smaller block against the side of a larger one.
    const brep::Body step = brep::unite(a, boxBetween({1, 0.25, 0.25}, {1.5, 0.75, 0.75}));
    checkSolid(step, 1, 0);
    CHECK_REL(step.massProperties().volume, 1.125);
    CHECK_REL(step.massProperties().surfaceArea, 6.0 + 4.0 * 0.25);

    // A body with itself.
    const brep::Body twice = brep::unite(a, a);
    checkSolid(twice, 1, 0);
    CHECK_REL(twice.massProperties().volume, 1.0);
    CHECK(twice.faces.size() == 6);
    CHECK_REL(brep::intersect(a, a).massProperties().volume, 1.0);
    CHECK(brep::subtract(a, a).faces.empty());

    // A pocket that shares one wall with the block.
    const brep::Body pocket = brep::subtract(a, boxBetween({0.5, 0.25, 0.25}, {1, 0.75, 0.75}));
    checkSolid(pocket, 1, 0);
    CHECK_REL(pocket.massProperties().volume, 1.0 - 0.125);
}

TEST(brep_boolean_separate_and_nested_bodies) {
    const brep::Body a = boxBetween({0, 0, 0}, {1, 1, 1});
    const brep::Body far = boxBetween({3, 0, 0}, {4, 2, 1});
    const brep::Body pair = brep::unite(a, far);
    checkSolid(pair, 2, 0);
    CHECK_REL(pair.massProperties().volume, 3.0);
    CHECK(pair.shells().size() == 2);
    CHECK(brep::intersect(a, far).faces.empty());
    CHECK_REL(brep::subtract(a, far).massProperties().volume, 1.0);

    const brep::Body inner = boxBetween({0.25, 0.25, 0.25}, {0.75, 0.75, 0.75});
    const brep::Body hollow = brep::subtract(a, inner);
    checkSolid(hollow, 2, 0, true);
    CHECK_REL(hollow.massProperties().volume, 1.0 - 0.125);
    CHECK_REL(hollow.massProperties().surfaceArea, 6.0 + 1.5);
    double smallest = 1.0;
    for (const brep::Body& shell : hollow.shells()) {
        smallest = std::min(smallest, shell.massProperties().volume);
    }
    CHECK_REL(smallest, -0.125);  // the cavity
    CHECK_REL(brep::unite(a, inner).massProperties().volume, 1.0);
    CHECK_REL(brep::intersect(a, inner).massProperties().volume, 0.125);
    CHECK(brep::subtract(inner, a).faces.empty());

    // A hollow ball.
    const brep::Body shell = brep::subtract(brep::makeSphere(2.0), brep::makeSphere(1.0));
    checkSolid(shell, 2, 0, true);
    CHECK_REL(shell.massProperties().volume, 4.0 / 3.0 * kPi * 7.0);

    // Nothing on either side.
    const brep::Body none;
    CHECK(brep::intersect(a, none).faces.empty());
    CHECK_REL(brep::unite(none, a).massProperties().volume, 1.0);
    CHECK_REL(brep::subtract(a, none).massProperties().volume, 1.0);
}

// ---------------------------------------------------------------- holes and bosses

TEST(brep_boolean_drilled_plate) {
    const brep::Body plate = brep::makeBox({4.0, 4.0, 1.0});
    const brep::Body drill = brep::makeCylinder(1.0, 3.0).translated({0.0, 0.0, -1.5});

    const brep::Body drilled = brep::subtract(plate, drill);
    checkSolid(drilled, 1, 1);
    const MassProperties mp = drilled.massProperties();
    CHECK_REL(mp.volume, 16.0 - kPi);
    CHECK_REL(mp.surfaceArea, 2.0 * (16.0 - kPi) + 16.0 + 2.0 * kPi);
    CHECK_NEAR(mp.centroid.length(), 0.0, 1e-9);
    CHECK_REL(mp.inertia.zz, 16.0 * 32.0 / 12.0 - kPi / 2.0);
    // Six flat faces and the bore; the bore brings two circles and a seam.
    CHECK(drilled.faces.size() == 7);
    CHECK(drilled.edges.size() == 15);
    CHECK(drilled.vertices.size() == 10);
    int bores = 0;
    for (const brep::Face& face : drilled.faces) {
        if (face.surface.type != brep::SurfaceType::Cylinder) continue;
        ++bores;
        CHECK(!face.sameSense);  // the material is outside the cylinder
        CHECK_REL(face.v1 - face.v0, 1.0);
    }
    CHECK(bores == 1);

    // The slug that was drilled out.
    const brep::Body slug = brep::intersect(plate, drill);
    checkSolid(slug, 1, 0);
    CHECK_REL(slug.massProperties().volume, kPi);
    CHECK(slug.faces.size() == 3);

    // A blind hole stops inside the plate.
    const brep::Body blind = brep::subtract(plate, brep::makeCylinder(1.0, 2.0));
    checkSolid(blind, 1, 0);
    CHECK_REL(blind.massProperties().volume, 16.0 - kPi / 2.0);
    CHECK(blind.faces.size() == 8);

    // A tool that ends flush with the top face.
    const brep::Body flush =
        brep::subtract(plate, brep::makeCylinder(1.0, 0.75).translated({0.0, 0.0, -0.25}));
    checkSolid(flush, 1, 0);
    CHECK_REL(flush.massProperties().volume, 16.0 - 0.75 * kPi);
}

TEST(brep_boolean_bosses_and_steps) {
    const brep::Body plate = brep::makeBox({4.0, 4.0, 1.0});
    // A boss standing on the top face, and one sunk half way in.
    const brep::Body standing =
        brep::unite(plate, brep::makeCylinder(1.0, 2.0).translated({0.0, 0.0, 0.5}));
    checkSolid(standing, 1, 0);
    CHECK_REL(standing.massProperties().volume, 16.0 + 2.0 * kPi);
    CHECK_REL(standing.massProperties().surfaceArea, 48.0 + 4.0 * kPi);
    CHECK(standing.faces.size() == 8);

    const brep::Body sunk = brep::unite(plate, brep::makeCylinder(1.0, 2.0));
    checkSolid(sunk, 1, 0);
    CHECK_REL(sunk.massProperties().volume, 16.0 + 1.5 * kPi);
    CHECK(sunk.faces.size() == 8);

    // Two cylinders on one axis, standing on the same plane, then bored.
    const brep::Body stepped =
        brep::unite(brep::makeCylinder(2.0, 1.0), brep::makeCylinder(1.0, 3.0));
    checkSolid(stepped, 1, 0);
    CHECK_REL(stepped.massProperties().volume, 6.0 * kPi);
    CHECK(stepped.faces.size() == 5);
    const brep::Body bushing =
        brep::subtract(stepped, brep::makeCylinder(0.5, 5.0).translated({0.0, 0.0, -1.0}));
    checkSolid(bushing, 1, 1);
    CHECK_REL(bushing.massProperties().volume, 6.0 * kPi - 0.75 * kPi);
    CHECK(bushing.faces.size() == 6);
}

TEST(brep_boolean_many_holes) {
    brep::Body part = brep::makeBox({10.0, 10.0, 2.0});
    const brep::Body drill = brep::makeCylinder(1.0, 4.0).translated({0.0, 0.0, -2.0});
    int holes = 0;
    for (const double x : {-3.0, 3.0}) {
        for (const double y : {-3.0, 3.0}) {
            part = brep::subtract(part, drill.translated({x, y, 0.0}));
            ++holes;
            CHECK(part.validate().genus == holes);
        }
    }
    checkSolid(part, 1, 4);
    CHECK_REL(part.massProperties().volume, 200.0 - 4.0 * 2.0 * kPi);
    CHECK(part.faces.size() == 10);
    CHECK_NEAR(part.massProperties().centroid.length(), 0.0, 1e-9);

    // The flange of the demo: disc and hub, a bore, six bolt holes.
    brep::Body flange = brep::unite(brep::makeCylinder(40.0, 8.0), brep::makeCylinder(18.0, 30.0));
    flange = brep::subtract(flange, brep::makeCylinder(12.0, 40.0).translated({0.0, 0.0, -5.0}));
    const brep::Body bolt = brep::makeCylinder(4.0, 20.0).translated({30.0, 0.0, -5.0});
    for (int k = 0; k < 6; ++k) {
        flange = brep::subtract(flange, bolt.rotated({0.0, 0.0, 1.0}, radians(60.0 * k)));
    }
    checkSolid(flange, 1, 7);
    CHECK_REL(flange.massProperties().volume,
              kPi * (1600.0 * 8.0 + 324.0 * 22.0 - 144.0 * 30.0 - 6.0 * 16.0 * 8.0));
}

// ---------------------------------------------------------------- curved bodies

TEST(brep_boolean_sphere_with_a_hole) {
    const double R = 2.0;
    const double r = 1.0;
    const double height = 2.0 * std::sqrt(R * R - r * r);
    const brep::Body ball = brep::makeSphere(R);
    const brep::Body drill = brep::makeCylinder(r, 6.0).translated({0.0, 0.0, -3.0});

    // What is left has a volume that depends on its height alone.
    const brep::Body bead = brep::subtract(ball, drill);
    checkSolid(bead, 1, 1);
    CHECK_REL(bead.massProperties().volume, kPi * height * height * height / 6.0);
    CHECK_REL(bead.massProperties().surfaceArea, 2.0 * kPi * (R + r) * height);
    CHECK(bead.faces.size() == 2);

    // Drilled along another direction, the sphere is turned to suit.
    const brep::Body across = brep::subtract(ball, drill.rotated({1.0, 2.0, 0.5}, 1.3));
    checkSolid(across, 1, 1);
    CHECK_REL(across.massProperties().volume, kPi * height * height * height / 6.0);

    const brep::Body plug = brep::intersect(ball, drill);
    checkSolid(plug, 1, 0);
    CHECK_REL(plug.massProperties().volume,
              4.0 / 3.0 * kPi * R * R * R - kPi * height * height * height / 6.0);
    CHECK(plug.faces.size() == 3);
}

TEST(brep_boolean_cut_spheres) {
    const double R = 2.0;
    const double ballVolume = 4.0 / 3.0 * kPi * R * R * R;
    const brep::Body ball = brep::makeSphere(R);
    const brep::Body below = boxBetween({-5, -5, -5}, {5, 5, 0});

    const brep::Body dome = brep::subtract(ball, below);
    checkSolid(dome, 1, 0);
    CHECK_REL(dome.massProperties().volume, ballVolume / 2.0);
    CHECK_REL(dome.massProperties().surfaceArea, 3.0 * kPi * R * R);
    CHECK_REL(dome.massProperties().centroid.z, 3.0 * R / 8.0);
    CHECK(dome.faces.size() == 2);

    const brep::Body bowl = brep::intersect(ball, below);
    checkSolid(bowl, 1, 0);
    CHECK_REL(bowl.massProperties().centroid.z, -3.0 * R / 8.0);

    // A cap of height 1, cut by a plane that faces along X.
    const brep::Body cap = brep::intersect(ball, boxBetween({1, -5, -5}, {5, 5, 5}));
    checkSolid(cap, 1, 0);
    CHECK_REL(cap.massProperties().volume, kPi * (3.0 * R - 1.0) / 3.0);
    CHECK_REL(cap.massProperties().surfaceArea, 2.0 * kPi * R + kPi * (R * R - 1.0));

    // A slice between two parallel planes.
    const brep::Body slice = brep::intersect(ball, boxBetween({-5, -5, -1}, {5, 5, 1}));
    checkSolid(slice, 1, 0);
    CHECK_REL(slice.massProperties().volume, 2.0 * kPi * (R * R - 1.0 / 3.0));
    CHECK(slice.faces.size() == 3);

    // A quarter cut out by two planes through the centre.
    const brep::Body wedge = brep::subtract(ball, boxBetween({0, 0, -5}, {5, 5, 5}));
    checkSolid(wedge, 1, 0);
    CHECK_REL(wedge.massProperties().volume, 0.75 * ballVolume);
    CHECK_REL(wedge.massProperties().surfaceArea, 3.0 * kPi * R * R + kPi * R * R);

    // Two overlapping balls: a lens and its union.
    const brep::Body other = brep::makeSphere(R).translated({0.0, 2.0, 0.0});
    const double lensVolume = 2.0 * kPi * (3.0 * R - 1.0) / 3.0;  // two caps of height 1
    const brep::Body lens = brep::intersect(ball, other);
    checkSolid(lens, 1, 0);
    CHECK_REL(lens.massProperties().volume, lensVolume);
    const brep::Body peanut = brep::unite(ball, other);
    checkSolid(peanut, 1, 0);
    CHECK_REL(peanut.massProperties().volume, 2.0 * ballVolume - lensVolume);
}

TEST(brep_boolean_cones_and_tori) {
    // A slab cuts a frustum out of a cone.
    const brep::Body cone = brep::makeCone(2.0, 0.0, 4.0);
    const brep::Body frustum = brep::intersect(cone, boxBetween({-5, -5, -1}, {5, 5, 2}));
    checkSolid(frustum, 1, 0);
    const MassProperties expected = brep::makeCone(2.0, 1.0, 2.0).massProperties();
    CHECK_REL(frustum.massProperties().volume, expected.volume);
    CHECK_REL(frustum.massProperties().surfaceArea, expected.surfaceArea);
    CHECK_REL(frustum.massProperties().centroid.z, expected.centroid.z);
    CHECK(frustum.faces.size() == 3);

    // Half a cone, split through its axis.
    const brep::Body halfCone = brep::subtract(cone, boxBetween({0, -5, -5}, {5, 5, 5}));
    checkSolid(halfCone, 1, 0);
    CHECK_REL(halfCone.massProperties().volume, kPi * 4.0 * 4.0 / 6.0);

    // A countersink: a cone on the axis of a bore.
    const brep::Body bored = brep::subtract(
        brep::makeBox({6.0, 6.0, 2.0}), brep::makeCylinder(0.5, 4.0).translated({0.0, 0.0, -2.0}));
    const brep::Body sink =
        brep::subtract(bored, brep::makeCone(0.0, 2.0, 2.0).translated({0.0, 0.0, -0.5}));
    checkSolid(sink, 1, 1);
    // The cone widens from radius 0.5 at z = 0 to 1.5 at the top face; the
    // bore inside it was gone already.
    CHECK_REL(sink.massProperties().volume,
              72.0 - kPi * 0.25 * 2.0 - (kPi * (0.25 + 0.75 + 2.25) / 3.0 - kPi * 0.25));

    const double R = 3.0;
    const double r = 1.0;
    const brep::Body torus = brep::makeTorus(R, r);
    const double half = kPi * kPi * R * r * r;
    // Cut square to the axis: a ring with a flat bottom.
    const brep::Body upper = brep::subtract(torus, boxBetween({-6, -6, -6}, {6, 6, 0}));
    checkSolid(upper, 1, 1);
    CHECK_REL(upper.massProperties().volume, half);
    CHECK_REL(upper.massProperties().surfaceArea, 2.0 * kPi * kPi * R * r + kPi * (16.0 - 4.0));
    // Cut through the axis: an arch with two round ends.
    const brep::Body arch = brep::subtract(torus, boxBetween({-6, -6, -6}, {0, 6, 6}));
    checkSolid(arch, 1, 0);
    CHECK_REL(arch.massProperties().volume, half);
    CHECK_REL(arch.massProperties().surfaceArea, 2.0 * kPi * kPi * R * r + 2.0 * kPi * r * r);
    CHECK(arch.faces.size() == 3);
    // A quarter.
    const brep::Body quarter = brep::intersect(torus, boxBetween({0, 0, -6}, {6, 6, 6}));
    checkSolid(quarter, 1, 0);
    CHECK_REL(quarter.massProperties().volume, half / 2.0);
}

TEST(brep_boolean_cylinders_cut_lengthwise) {
    // A flat milled along a shaft.
    const brep::Body shaft = brep::makeCylinder(1.0, 2.0);
    const brep::Body flat = brep::subtract(shaft, boxBetween({0.5, -2, -1}, {3, 2, 3}));
    checkSolid(flat, 1, 0);
    const double segment = std::acos(0.5) - 0.5 * std::sqrt(0.75);
    CHECK_REL(flat.massProperties().volume, 2.0 * (kPi - segment));
    CHECK(flat.faces.size() == 4);

    // Two shafts side by side, overlapping.
    const double lens = 2.0 * std::acos(0.5) - 0.5 * std::sqrt(3.0);
    const brep::Body twin = brep::unite(shaft, shaft.translated({1.0, 0.0, 0.0}));
    checkSolid(twin, 1, 0);
    CHECK_REL(twin.massProperties().volume, 2.0 * (2.0 * kPi - lens));
    const brep::Body overlap = brep::intersect(shaft, shaft.translated({1.0, 0.0, 0.0}));
    checkSolid(overlap, 1, 0);
    CHECK_REL(overlap.massProperties().volume, 2.0 * lens);

    // A keyway: a slot along the bore of a hub.
    const brep::Body hub = brep::subtract(brep::makeCylinder(3.0, 2.0),
                                          brep::makeCylinder(1.0, 4.0).translated({0.0, 0.0, -1.0}));
    const brep::Body keyed = brep::subtract(hub, boxBetween({0, -0.25, -1}, {1.5, 0.25, 3}));
    checkSolid(keyed, 1, 1);
    // The slot takes a strip 0.5 wide out to x = 1.5, less what the bore
    // had already removed.
    const double inBore = 0.25 * std::sqrt(1.0 - 0.0625) + std::asin(0.25);
    CHECK_REL(keyed.massProperties().volume, 2.0 * (8.0 * kPi - (0.75 - inBore)));
}

TEST(brep_boolean_awkward_contacts) {
    const brep::Body block = boxBetween({-2, -2, 0}, {2, 2, 2});
    const brep::Body pin = brep::makeCylinder(1.0, 4.0).translated({0.0, 0.0, -1.0});

    // A hole that breaks out through a wall, and one through a corner.
    const brep::Body notch = brep::subtract(block, pin.translated({2.0, 0.0, 0.0}));
    checkSolid(notch, 1, 0);
    CHECK_REL(notch.massProperties().volume, 32.0 - kPi);
    const brep::Body corner = brep::subtract(block, pin.translated({2.0, 2.0, 0.0}));
    checkSolid(corner, 1, 0);
    CHECK_REL(corner.massProperties().volume, 32.0 - kPi / 2.0);
    CHECK(corner.faces.size() == 7);

    // Two holes that run into each other make one hole.
    const double lens = 2.0 * std::acos(0.5) - 0.5 * std::sqrt(3.0);
    const brep::Body wide = boxBetween({-4, -2, 0}, {4, 2, 2});
    const brep::Body slot = brep::subtract(
        brep::subtract(wide, pin.translated({-0.5, 0.0, 0.0})), pin.translated({0.5, 0.0, 0.0}));
    checkSolid(slot, 1, 1);
    CHECK_REL(slot.massProperties().volume, 64.0 - 2.0 * (2.0 * kPi - lens));
    CHECK(slot.faces.size() == 8);

    // A cut that opens a window into an existing one.
    const brep::Body frame =
        brep::extrude({{0, 0}, {10, 0}, {10, 10}, {0, 10}}, 2.0, {{{2, 2}, {4, 2}, {4, 4}, {2, 4}}});
    const brep::Body opened = brep::subtract(frame, boxBetween({3, 3, -1}, {8, 3.5, 3}));
    checkSolid(opened, 1, 1);
    CHECK_REL(opened.massProperties().volume, 188.0);

    // An angle bracket drilled along two directions.
    const brep::Body bracket =
        brep::extrude({{0, 0}, {60, 0}, {60, 8}, {8, 8}, {8, 50}, {0, 50}}, 30.0);
    const brep::Body drill = brep::makeCylinder(4.0, 20.0);
    const brep::Body drilled =
        bracket - drill.rotated({1.0, 0.0, 0.0}, radians(-90.0)).translated({40.0, -5.0, 15.0}) -
        drill.rotated({0.0, 1.0, 0.0}, radians(90.0)).translated({-5.0, 32.0, 15.0});
    checkSolid(drilled, 1, 2);
    CHECK_REL(drilled.massProperties().volume, (60.0 * 8.0 + 8.0 * 42.0) * 30.0 - 2.0 * kPi * 16.0 * 8.0);

    // A ball half sunk into a face, as a pocket and as a bump.
    const brep::Body below = boxBetween({-2, -2, -4}, {2, 2, 0});
    const brep::Body dimple = brep::subtract(below, brep::makeSphere(1.0));
    checkSolid(dimple, 1, 0);
    CHECK_REL(dimple.massProperties().volume, 64.0 - 2.0 / 3.0 * kPi);
    const brep::Body bump = brep::unite(below, brep::makeSphere(1.0));
    checkSolid(bump, 1, 0);
    CHECK_REL(bump.massProperties().volume, 64.0 + 2.0 / 3.0 * kPi);

    // A round bar touching a wall along a line stays a separate piece.
    const brep::Body beside = brep::unite(block, brep::makeCylinder(1.0, 2.0).translated({3.0, 0.0, 0.0}));
    checkSolid(beside, 2, 0);
    CHECK_REL(beside.massProperties().volume, 32.0 + 2.0 * kPi);
    CHECK(beside.faces.size() == 9);
    CHECK(beside.edges.size() == 15);

    // A hole that only grazes the wall from inside would leave a wall of
    // no thickness: that is not a solid, and is refused.
    CHECK_THROWS(brep::subtract(block, pin.translated({1.0, 0.0, 0.0})));
}

TEST(brep_validate_catches_a_pinched_vertex) {
    // Two boxes that share only a corner point, described with that one
    // vertex in common: every edge is fine, but it is not a solid.
    const brep::Body a = boxBetween({0, 0, 0}, {1, 1, 1});
    const brep::Body b = boxBetween({1, 1, 1}, {2, 2, 2});
    brep::Body both = a;
    int sharedA = -1;
    int sharedB = -1;
    for (std::size_t i = 0; i < a.vertices.size(); ++i) {
        if ((a.vertices[i] - Vec3{1, 1, 1}).length() < 1e-12) sharedA = static_cast<int>(i);
        if ((b.vertices[i] - Vec3{1, 1, 1}).length() < 1e-12) sharedB = static_cast<int>(i);
    }
    CHECK(sharedA >= 0 && sharedB >= 0);
    const int vertexOffset = static_cast<int>(a.vertices.size());
    const int edgeOffset = static_cast<int>(a.edges.size());
    const auto remap = [&](int v) { return v == sharedB ? sharedA : v + vertexOffset; };
    both.vertices.insert(both.vertices.end(), b.vertices.begin(), b.vertices.end());
    for (brep::Edge edge : b.edges) {
        edge.start = remap(edge.start);
        edge.end = remap(edge.end);
        both.edges.push_back(edge);
    }
    for (brep::Face face : b.faces) {
        for (brep::Loop& loop : face.loops) {
            for (brep::OrientedEdge& oe : loop.edges) oe.edge += edgeOffset;
        }
        both.faces.push_back(face);
    }
    const brep::Report report = both.validate();
    CHECK(!report.ok());
    bool pinched = false;
    for (const std::string& problem : report.problems) {
        pinched = pinched || problem.find("pinched") != std::string::npos;
    }
    CHECK(pinched);
    // The boolean will not hand such a body out.
    CHECK_THROWS(brep::unite(a, b));
}

// ---------------------------------------------------------------- placement, refusals

TEST(brep_boolean_does_not_depend_on_placement) {
    const brep::Body plate = brep::makeBox({4.0, 4.0, 1.0});
    const brep::Body drill = brep::makeCylinder(1.0, 3.0).translated({0.5, -0.25, -1.5});
    const Vec3 axis{0.3, -1.0, 0.7};
    const Vec3 shift{12.5, -7.25, 3.0};
    const auto moved = [&](const brep::Body& body) {
        return body.rotated(axis, 0.9).translated(shift);
    };
    const brep::Body reference = brep::subtract(plate, drill);
    const brep::Body result = brep::subtract(moved(plate), moved(drill));
    checkSolid(result, 1, 1);
    CHECK(result.faces.size() == reference.faces.size());
    CHECK(result.edges.size() == reference.edges.size());
    CHECK_REL(result.massProperties().volume, reference.massProperties().volume);
    CHECK_REL(result.massProperties().surfaceArea, reference.massProperties().surfaceArea);
    const Vec3 expected =
        Mat4::rotation(axis, 0.9).transformPoint(reference.massProperties().centroid) + shift;
    CHECK_NEAR((result.massProperties().centroid - expected).length(), 0.0, 1e-9);

    const brep::Body torus = brep::makeTorus(3.0, 1.0);
    const brep::Body block = boxBetween({-6, -6, -6}, {0, 6, 6});
    const brep::Body arch = brep::subtract(moved(torus), moved(block));
    checkSolid(arch, 1, 0);
    CHECK_REL(arch.massProperties().volume, kPi * kPi * 3.0);
}

TEST(brep_boolean_refuses_what_it_cannot_represent) {
    const brep::Body shaft = brep::makeCylinder(1.0, 4.0).translated({0.0, 0.0, -2.0});
    // A slanted cut through a cylinder is an ellipse.
    const brep::Body tilted =
        brep::makeBox({6.0, 6.0, 2.0}).rotated({1.0, 0.0, 0.0}, radians(30.0));
    CHECK_THROWS(brep::intersect(shaft, tilted));
    CHECK_THROWS(brep::subtract(tilted, shaft));
    // Two bores that cross.
    CHECK_THROWS(brep::unite(shaft, shaft.rotated({1.0, 0.0, 0.0}, radians(90.0))));
    // A sphere off the axis of a cylinder.
    CHECK_THROWS(brep::subtract(brep::makeSphere(2.0), shaft.translated({0.5, 0.0, 0.0})));
    // A sphere cut by a corner whose second plane misses the centre.
    CHECK_THROWS(brep::subtract(brep::makeSphere(2.0), boxBetween({0.5, 0.5, -5}, {5, 5, 5})));
    try {
        brep::intersect(shaft, tilted);
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("neither a straight line nor a circle") !=
              std::string::npos);
    }
    // The same shapes are fine when they do not come near each other.
    const brep::Body apart = brep::unite(shaft, tilted.translated({20.0, 0.0, 0.0}));
    checkSolid(apart, 2, 0);
}

// Tests for the B-Rep kernel and STEP exchange.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mesh.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

// Relative comparison: the quadrature is exact to rounding, so the closed
// forms should be met to many digits.
#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-10 * std::max(1.0, std::abs(expected)))

void checkCounts(const brep::Body& body, std::size_t vertices, std::size_t edges,
                 std::size_t faces, int genus) {
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) {
        std::printf("    problem in %s: %s\n", body.name.c_str(), problem.c_str());
    }
    CHECK(report.ok());
    CHECK(report.vertices == vertices);
    CHECK(report.edges == edges);
    CHECK(report.faces == faces);
    CHECK(report.genus == genus);
}

void checkSameMass(const brep::Body& a, const brep::Body& b) {
    const MassProperties ma = a.massProperties();
    const MassProperties mb = b.massProperties();
    const double tol = 1e-9 * std::max(1.0, std::abs(ma.volume));
    CHECK_NEAR(mb.volume, ma.volume, tol);
    CHECK_NEAR(mb.surfaceArea, ma.surfaceArea, tol);
    CHECK_NEAR((mb.centroid - ma.centroid).length(), 0.0, 1e-9);
    const double itol = 1e-9 * std::max(1.0, std::abs(ma.inertia.xx + ma.inertia.yy));
    CHECK_NEAR(mb.inertia.xx, ma.inertia.xx, itol);
    CHECK_NEAR(mb.inertia.yy, ma.inertia.yy, itol);
    CHECK_NEAR(mb.inertia.zz, ma.inertia.zz, itol);
    CHECK_NEAR(mb.inertia.xy, ma.inertia.xy, itol);
    CHECK_NEAR(mb.inertia.xz, ma.inertia.xz, itol);
    CHECK_NEAR(mb.inertia.yz, ma.inertia.yz, itol);
}

std::vector<Vec2> square(double x0, double y0, double side) {
    return {{x0, y0}, {x0 + side, y0}, {x0 + side, y0 + side}, {x0, y0 + side}};
}

brep::Body plateWithTwoHoles() {
    return brep::extrude(square(0.0, 0.0, 4.0), 2.0,
                         {square(0.5, 0.5, 1.0), square(2.5, 2.5, 1.0)});
}

std::vector<brep::Body> oneOfEach() {
    return {brep::makeBox({2.0, 3.0, 4.0}, {1.0, -2.0, 0.5}),
            brep::makeCylinder(1.5, 4.0),
            brep::makeCone(2.0, 1.0, 3.0),
            brep::makeCone(2.0, 0.0, 3.0),
            brep::makeSphere(2.0),
            brep::makeTorus(3.0, 1.0),
            plateWithTwoHoles(),
            brep::revolve({{1.0, 0.0}, {3.0, 0.0}, {3.0, 2.0}, {1.0, 2.0}}),
            brep::revolve({{2.0, 0.0}, {4.0, 0.0}, {3.0, 2.0}})};
}

}  // namespace

// ---------------------------------------------------------------- topology

TEST(brep_box_topology_and_mass) {
    const brep::Body box = brep::makeBox({2.0, 3.0, 4.0}, {1.0, -2.0, 0.5});
    checkCounts(box, 8, 12, 6, 0);
    CHECK(box.faces[0].name == "x-");
    const MassProperties mp = box.massProperties();
    CHECK_REL(mp.volume, 24.0);
    CHECK_REL(mp.surfaceArea, 52.0);
    CHECK_REL(mp.centroid.x, 1.0);
    CHECK_REL(mp.centroid.y, -2.0);
    CHECK_REL(mp.centroid.z, 0.5);
    CHECK_REL(mp.inertia.xx, 24.0 * (9.0 + 16.0) / 12.0);
    CHECK_REL(mp.inertia.yy, 24.0 * (4.0 + 16.0) / 12.0);
    CHECK_REL(mp.inertia.zz, 24.0 * (4.0 + 9.0) / 12.0);
    CHECK_NEAR(mp.inertia.xy, 0.0, 1e-10);
    CHECK_THROWS(brep::makeBox({1.0, 0.0, 1.0}));
}

TEST(brep_cylinder_is_exact) {
    const double r = 1.5;
    const double h = 4.0;
    const brep::Body body = brep::makeCylinder(r, h);
    // Two vertices, two circles and the seam; two caps and the wall.
    checkCounts(body, 2, 3, 3, 0);
    const MassProperties mp = body.massProperties();
    const double volume = kPi * r * r * h;
    CHECK_REL(mp.volume, volume);
    CHECK_REL(mp.surfaceArea, 2.0 * kPi * r * r + 2.0 * kPi * r * h);
    CHECK_NEAR(mp.centroid.x, 0.0, 1e-12);
    CHECK_NEAR(mp.centroid.y, 0.0, 1e-12);
    CHECK_REL(mp.centroid.z, h / 2.0);
    CHECK_REL(mp.inertia.zz, volume * r * r / 2.0);
    CHECK_REL(mp.inertia.xx, volume * (3.0 * r * r + h * h) / 12.0);
    CHECK_REL(mp.inertia.yy, volume * (3.0 * r * r + h * h) / 12.0);
    CHECK_THROWS(brep::makeCylinder(0.0, 1.0));
}

TEST(brep_cones_are_exact) {
    const double a = 2.0;
    const double b = 1.0;
    const double h = 3.0;
    const brep::Body frustum = brep::makeCone(a, b, h);
    checkCounts(frustum, 2, 3, 3, 0);
    MassProperties mp = frustum.massProperties();
    const double q = a * a + a * b + b * b;
    CHECK_REL(mp.volume, kPi * h * q / 3.0);
    CHECK_REL(mp.surfaceArea,
              kPi * (a * a + b * b) + kPi * (a + b) * std::sqrt((a - b) * (a - b) + h * h));
    CHECK_REL(mp.centroid.z, h * (a * a + 2.0 * a * b + 3.0 * b * b) / (4.0 * q));

    // A pointed cone has a tip vertex instead of a top circle and cap.
    const brep::Body pointed = brep::makeCone(a, 0.0, h);
    checkCounts(pointed, 2, 2, 2, 0);
    mp = pointed.massProperties();
    CHECK_REL(mp.volume, kPi * a * a * h / 3.0);
    CHECK_REL(mp.surfaceArea, kPi * a * a + kPi * a * std::sqrt(a * a + h * h));
    CHECK_REL(mp.centroid.z, h / 4.0);
    CHECK_REL(mp.inertia.zz, 0.3 * mp.volume * a * a);

    const brep::Body upsideDown = brep::makeCone(0.0, a, h);
    checkCounts(upsideDown, 2, 2, 2, 0);
    mp = upsideDown.massProperties();
    CHECK_REL(mp.volume, kPi * a * a * h / 3.0);
    CHECK_REL(mp.centroid.z, 0.75 * h);

    CHECK_THROWS(brep::makeCone(0.0, 0.0, 1.0));
    CHECK_THROWS(brep::makeCone(1.0, 1.0, -1.0));
}

TEST(brep_sphere_is_exact) {
    const double r = 2.0;
    const brep::Body body = brep::makeSphere(r);
    // One face that closes on itself along a single pole-to-pole seam.
    checkCounts(body, 2, 1, 1, 0);
    const MassProperties mp = body.massProperties();
    const double volume = 4.0 / 3.0 * kPi * r * r * r;
    CHECK_REL(mp.volume, volume);
    CHECK_REL(mp.surfaceArea, 4.0 * kPi * r * r);
    CHECK_NEAR(mp.centroid.length(), 0.0, 1e-12);
    CHECK_REL(mp.inertia.xx, 0.4 * volume * r * r);
    CHECK_REL(mp.inertia.yy, 0.4 * volume * r * r);
    CHECK_REL(mp.inertia.zz, 0.4 * volume * r * r);
}

TEST(brep_torus_is_exact_and_has_a_handle) {
    const double R = 3.0;
    const double r = 1.0;
    const brep::Body body = brep::makeTorus(R, r);
    checkCounts(body, 1, 2, 1, 1);
    const MassProperties mp = body.massProperties();
    const double volume = 2.0 * kPi * kPi * R * r * r;
    CHECK_REL(mp.volume, volume);
    CHECK_REL(mp.surfaceArea, 4.0 * kPi * kPi * R * r);
    CHECK_NEAR(mp.centroid.length(), 0.0, 1e-12);
    CHECK_REL(mp.inertia.zz, volume * (4.0 * R * R + 3.0 * r * r) / 4.0);
    CHECK_REL(mp.inertia.xx, volume * (4.0 * R * R + 5.0 * r * r) / 8.0);
    CHECK_THROWS(brep::makeTorus(1.0, 1.0));
}

TEST(brep_extrude_counts_holes_as_handles) {
    const brep::Body plate = plateWithTwoHoles();
    // 12 profile points: 24 vertices, 36 edges, 2 caps + 12 walls.
    checkCounts(plate, 24, 36, 14, 2);
    const MassProperties mp = plate.massProperties();
    CHECK_REL(mp.volume, (16.0 - 2.0) * 2.0);
    CHECK_REL(mp.surfaceArea, 2.0 * 14.0 + 16.0 * 2.0 + 2.0 * 4.0 * 2.0);
    CHECK_REL(mp.centroid.x, 2.0);
    CHECK_REL(mp.centroid.y, 2.0);
    CHECK_REL(mp.centroid.z, 1.0);

    // The winding of the input does not matter.
    std::vector<Vec2> clockwise = square(0.0, 0.0, 4.0);
    std::reverse(clockwise.begin(), clockwise.end());
    const brep::Body block = brep::extrude(clockwise, 2.0);
    checkCounts(block, 8, 12, 6, 0);
    CHECK_REL(block.massProperties().volume, 32.0);

    CHECK_THROWS(brep::extrude({{0.0, 0.0}, {1.0, 0.0}}, 1.0));
    CHECK_THROWS(brep::extrude(square(0.0, 0.0, 1.0), 0.0));
    CHECK_THROWS(brep::extrude(square(0.0, 0.0, 1.0), 1.0, {square(5.0, 5.0, 1.0)}));
}

TEST(brep_revolve_matches_pappus) {
    // A tube: planes with a hole, an outer and an inner cylinder.
    const brep::Body tube = brep::revolve({{1.0, 0.0}, {3.0, 0.0}, {3.0, 2.0}, {1.0, 2.0}});
    checkCounts(tube, 4, 6, 4, 1);
    MassProperties mp = tube.massProperties();
    CHECK_REL(mp.volume, kPi * (9.0 - 1.0) * 2.0);
    CHECK_REL(mp.surfaceArea, 2.0 * kPi * 8.0 + 2.0 * kPi * 3.0 * 2.0 + 2.0 * kPi * 1.0 * 2.0);
    CHECK_REL(mp.centroid.z, 1.0);
    CHECK_REL(mp.inertia.zz, mp.volume * (9.0 + 1.0) / 2.0);
    bool inwardFace = false;
    for (const brep::Face& face : tube.faces) inwardFace = inwardFace || !face.sameSense;
    CHECK(inwardFace);  // the bore faces the axis

    // A ring with a triangular section: area 2, centroid at radius 3.
    const brep::Body ring = brep::revolve({{2.0, 0.0}, {4.0, 0.0}, {3.0, 2.0}});
    checkCounts(ring, 3, 5, 3, 1);
    mp = ring.massProperties();
    CHECK_REL(mp.volume, 2.0 * kPi * 3.0 * 2.0);
    CHECK_REL(mp.centroid.z, 2.0 / 3.0);
    // Area by Pappus too: each side's length times its mid radius.
    const double side = std::sqrt(5.0);
    CHECK_REL(mp.surfaceArea, 2.0 * kPi * (2.0 * 3.0 + side * 3.5 + side * 2.5));

    // Clockwise input gives the same body.
    CHECK_REL(brep::revolve({{3.0, 2.0}, {4.0, 0.0}, {2.0, 0.0}}).massProperties().volume,
              mp.volume);
    CHECK_THROWS(brep::revolve({{-1.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}}));
    CHECK_THROWS(brep::revolve({{1.0, 0.0}, {2.0, 0.0}}));
}

// ---------------------------------------------------------------- operations

TEST(brep_rigid_motion_keeps_the_body_valid) {
    const Vec3 shift{5.0, -1.0, 2.0};
    for (const brep::Body& body : oneOfEach()) {
        const brep::Body moved = body.rotated({1.0, 1.0, 1.0}, 0.7).translated(shift);
        const brep::Report before = body.validate();
        const brep::Report after = moved.validate();
        CHECK(after.ok());
        CHECK(after.genus == before.genus);
        const MassProperties a = body.massProperties();
        const MassProperties b = moved.massProperties();
        CHECK_REL(b.volume, a.volume);
        CHECK_REL(b.surfaceArea, a.surfaceArea);
        const Vec3 expected =
            Mat4::rotation({1.0, 1.0, 1.0}, 0.7).transformPoint(a.centroid) + shift;
        CHECK_NEAR((b.centroid - expected).length(), 0.0, 1e-10);
        // The trace of the inertia tensor does not depend on orientation.
        CHECK_REL(b.inertia.xx + b.inertia.yy + b.inertia.zz,
                  a.inertia.xx + a.inertia.yy + a.inertia.zz);
    }

    // A quarter turn about X lays the torus axis along Y.
    const brep::Body torus = brep::makeTorus(3.0, 1.0);
    const brep::Body turned = torus.rotated({1.0, 0.0, 0.0}, kPi / 2.0);
    CHECK_REL(turned.massProperties().inertia.yy, torus.massProperties().inertia.zz);
    CHECK_REL(turned.massProperties().inertia.zz, torus.massProperties().inertia.xx);

    // Scaled the same every way, every kind of face stays what it is.
    for (const brep::Body& body : oneOfEach()) {
        const brep::Body big = body.scaled(2.0).rotated({1.0, 2.0, 3.0}, 0.4).translated({5.0, -2.0, 1.0});
        CHECK(big.validate().ok());
        CHECK_REL(big.massProperties().volume, 8.0 * body.massProperties().volume);
        CHECK_REL(big.massProperties().surfaceArea, 4.0 * body.massProperties().surfaceArea);
        const brep::Body small = body.scaled(0.25);
        CHECK(small.validate().ok());
        CHECK_REL(small.massProperties().volume, body.massProperties().volume / 64.0);
    }
    CHECK_THROWS(torus.transformed(Mat4::scaling({2.0, 2.0, 1.0})));
    CHECK_THROWS(torus.transformed(Mat4::reflection({0.0, 0.0, 1.0}, 0.0)));
}

TEST(brep_tessellation_is_watertight_and_converges) {
    for (const brep::Body& body : oneOfEach()) {
        const double exact = body.massProperties().volume;
        const int genus = body.validate().genus;
        double previousError = 0.0;
        for (const int segments : {16, 64}) {
            const Solid solid = body.tessellate(segments);
            const TriMesh mesh = solid.triangulate();
            const MeshReport report = inspect(mesh);
            if (!report.isSolid()) {
                std::printf("    %s at %d segments: %zu boundary, %zu non-manifold edges\n",
                            body.name.c_str(), segments, report.boundaryEdges,
                            report.nonManifoldEdges);
            }
            CHECK(report.isSolid());
            CHECK(report.components == 1);
            CHECK(report.genus == genus);
            const double error = std::abs(solid.volume() - exact);
            CHECK(error <= 0.10 * exact);
            if (segments == 64) {
                CHECK(error <= 0.006 * exact);
                CHECK(error < previousError || previousError < 1e-9);
            }
            previousError = error;
        }
    }
    // Flat-faced bodies come out exact.
    CHECK_REL(plateWithTwoHoles().tessellate(8).volume(), 28.0);
    CHECK_THROWS(brep::makeSphere(1.0).tessellate(2));
}

TEST(brep_tessellation_feeds_the_polygon_kernel) {
    const Solid cylinder = brep::makeCylinder(1.0, 2.0).tessellate(64);
    const Solid lower = cylinder.cut({0.0, 0.0, 1.0}, 0.5);
    CHECK_NEAR(lower.volume(), cylinder.volume() / 4.0, 1e-9);
    CHECK(lower.triangulate().isWatertight());
}

TEST(brep_validate_reports_broken_bodies) {
    const brep::Body box = brep::makeBox({1.0, 1.0, 1.0});

    brep::Body open = box;
    open.faces.pop_back();
    CHECK(!open.validate().ok());

    brep::Body bent = box;
    bent.vertices[0].x -= 0.25;
    CHECK(!bent.validate().ok());

    brep::Body twisted = box;
    for (brep::OrientedEdge& oe : twisted.faces[0].loops[0].edges) oe.forward = !oe.forward;
    CHECK(!twisted.validate().ok());

    brep::Body dangling = box;
    dangling.edges[3].end = 99;
    CHECK(!dangling.validate().ok());

    brep::Body offCurve = brep::makeCylinder(1.0, 1.0);
    offCurve.edges[0].radius = 1.5;
    CHECK(!offCurve.validate().ok());

    CHECK(!brep::Body().validate().ok());
}

// ---------------------------------------------------------------- STEP

TEST(step_text_has_the_expected_entities) {
    const std::string text = brep::stepText({brep::makeBox({2.0, 3.0, 4.0})});
    CHECK(text.rfind("ISO-10303-21;", 0) == 0);
    CHECK(text.find("AUTOMOTIVE_DESIGN") != std::string::npos);
    CHECK(text.find("MANIFOLD_SOLID_BREP('box'") != std::string::npos);
    CHECK(text.find("ADVANCED_FACE('z+'") != std::string::npos);
    // Reals carry a decimal point, whole numbers included.
    CHECK(text.find("CARTESIAN_POINT('',(1.,1.5,2.))") != std::string::npos);
    CHECK(text.find("END-ISO-10303-21;") != std::string::npos);

    const std::string curved =
        brep::stepText({brep::makeCone(2.0, 1.0, 3.0), brep::makeTorus(3.0, 1.0)});
    CHECK(curved.find("CONICAL_SURFACE") != std::string::npos);
    CHECK(curved.find("TOROIDAL_SURFACE") != std::string::npos);
    CHECK(curved.find("CIRCLE(") != std::string::npos);
}

TEST(step_round_trip_preserves_every_body) {
    const std::vector<brep::Body> bodies = oneOfEach();
    const std::vector<brep::Body> back = brep::parseStep(brep::stepText(bodies));
    CHECK(back.size() == bodies.size());
    for (std::size_t i = 0; i < bodies.size() && i < back.size(); ++i) {
        const brep::Report a = bodies[i].validate();
        const brep::Report b = back[i].validate();
        for (const std::string& problem : b.problems) {
            std::printf("    %s after reading: %s\n", bodies[i].name.c_str(), problem.c_str());
        }
        CHECK(b.ok());
        CHECK(back[i].name == bodies[i].name);
        CHECK(b.vertices == a.vertices);
        CHECK(b.edges == a.edges);
        CHECK(b.faces == a.faces);
        CHECK(b.loops == a.loops);
        CHECK(b.genus == a.genus);
        CHECK(back[i].faces.front().name == bodies[i].faces.front().name);
        checkSameMass(bodies[i], back[i]);
    }
}

TEST(step_round_trip_of_moved_bodies) {
    for (const brep::Body& body : oneOfEach()) {
        const brep::Body moved =
            body.rotated({0.3, -1.0, 0.5}, 1.1).translated({10.0, 20.0, -5.0});
        const std::vector<brep::Body> back = brep::parseStep(brep::stepText({moved}));
        CHECK(back.size() == 1);
        if (back.empty()) continue;
        CHECK(back[0].validate().ok());
        checkSameMass(moved, back[0]);
        CHECK(inspect(back[0].tessellate(24).triangulate()).isSolid());
    }
}

TEST(step_file_round_trip) {
    const std::string path =
        (std::filesystem::temp_directory_path() / "cad_test_brep_round_trip.step").string();
    const brep::Body body = plateWithTwoHoles();
    brep::writeStep(body, path);
    const std::vector<brep::Body> back = brep::readStep(path);
    std::filesystem::remove(path);
    CHECK(back.size() == 1);
    if (!back.empty()) checkSameMass(body, back[0]);
    CHECK_THROWS(brep::readStep("/nonexistent-directory/missing.step"));
    CHECK_THROWS(brep::writeStep(body, "/nonexistent-directory/out.step"));
}

// A cylinder written the way other systems write it: spaces and comments,
// an edge and a bound used against their sense, a curve wrapped in a
// SURFACE_CURVE, a placement without a reference direction, directions that
// are not unit length, and entities this reader has no use for.
TEST(step_reads_a_foreign_dialect) {
    const std::string text = R"(ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('hand','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
/* radius 1, height 2 */
#1 = CARTESIAN_POINT ( '', ( 0., 0., 0. ) ) ;
#2 = DIRECTION('', (0., 0., 2.));
#3 = DIRECTION('', (1., 0., 0.1));
#4 = AXIS2_PLACEMENT_3D('', #1, #2, #3);
#5 = CARTESIAN_POINT('', (0., 0., 2.E0));
#6 = AXIS2_PLACEMENT_3D('', #5,
       #2, $);
#10 = CARTESIAN_POINT('', (1., 0., 0.));
#11 = CARTESIAN_POINT('', (1., 0., 2.));
#12 = VERTEX_POINT('', #10);
#13 = VERTEX_POINT('', #11);
#20 = CIRCLE('', #4, 1.);
#21 = CIRCLE('', #6, 1.);
#22 = VECTOR('', #2, 1.);
#23 = LINE('', #10, #22);
#24 = SURFACE_CURVE('', #23, (), .CURVE_3D.);
#30 = EDGE_CURVE('', #12, #12, #20, .T.);
#31 = EDGE_CURVE('', #13, #13, #21, .F.);
#32 = EDGE_CURVE('', #12, #13, #24, .T.);
#40 = ORIENTED_EDGE('', *, *, #30, .F.);
#41 = EDGE_LOOP('', (#40));
#42 = FACE_OUTER_BOUND('', #41, .T.);
#43 = PLANE('', #4);
#44 = ADVANCED_FACE('bottom', (#42), #43, .F.);
#50 = ORIENTED_EDGE('', *, *, #31, .F.);
#51 = EDGE_LOOP('', (#50));
#52 = FACE_OUTER_BOUND('', #51, .T.);
#53 = PLANE('', #6);
#54 = ADVANCED_FACE('top', (#52), #53, .T.);
#60 = ORIENTED_EDGE('', *, *, #32, .T.);
#61 = ORIENTED_EDGE('', *, *, #31, .F.);
#62 = ORIENTED_EDGE('', *, *, #32, .F.);
#63 = ORIENTED_EDGE('', *, *, #30, .F.);
#64 = EDGE_LOOP('', (#60, #61, #62, #63));
#65 = FACE_BOUND('', #64, .F.);
#66 = CYLINDRICAL_SURFACE('', #4, 1.);
#67 = ADVANCED_FACE('wall', (#65), #66, .T.);
#70 = CLOSED_SHELL('', (#44, #54, #67));
#71 = MANIFOLD_SOLID_BREP('it''s handmade', #70);
#80 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($, .RADIAN.) );
#81 = PRODUCT('p', 'p', $, ());
ENDSEC;
END-ISO-10303-21;
)";
    const std::vector<brep::Body> bodies = brep::parseStep(text);
    CHECK(bodies.size() == 1);
    if (bodies.empty()) return;
    const brep::Body& body = bodies[0];
    CHECK(body.name == "it's handmade");
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) std::printf("    %s\n", problem.c_str());
    CHECK(report.ok());
    CHECK(report.vertices == 2);
    CHECK(report.edges == 3);
    CHECK(report.faces == 3);
    CHECK(report.genus == 0);
    const MassProperties mp = body.massProperties();
    CHECK_REL(mp.volume, 2.0 * kPi);
    CHECK_REL(mp.surfaceArea, 6.0 * kPi);
    CHECK_REL(mp.centroid.z, 1.0);
    CHECK(inspect(body.tessellate(32).triangulate()).isSolid());
}

TEST(step_rejects_what_it_cannot_read) {
    CHECK_THROWS(brep::parseStep("solid ascii\nendsolid\n"));
    CHECK_THROWS(brep::parseStep(""));

    const std::string good = brep::stepText({brep::makeBox({1.0, 1.0, 1.0})});
    const auto replaced = [&](const std::string& from, const std::string& to) {
        std::string text = good;
        const std::size_t at = text.find(from);
        CHECK(at != std::string::npos);
        if (at != std::string::npos) text.replace(at, from.size(), to);
        return text;
    };
    CHECK(brep::parseStep(good).size() == 1);
    // No solid in the file.
    CHECK_THROWS(brep::parseStep(replaced("MANIFOLD_SOLID_BREP(", "SHELL_BASED_SURFACE_MODEL(")));
    // Geometry outside the supported set.
    CHECK_THROWS(brep::parseStep(replaced("=PLANE(", "=B_SPLINE_SURFACE(")));
    CHECK_THROWS(brep::parseStep(replaced("=LINE(", "=ELLIPSE(")));
    // Syntax errors.
    CHECK_THROWS(brep::parseStep(replaced("=VERTEX_POINT(''", "=VERTEX_POINT('")));
    CHECK_THROWS(brep::parseStep(replaced("ENDSEC;\nEND-ISO", "END-ISO")));
    CHECK_THROWS(brep::parseStep(good.substr(0, good.size() / 2)));
    // A reference to an entity that is not there.
    CHECK_THROWS(brep::parseStep(replaced("=CLOSED_SHELL('',(", "=CLOSED_SHELL('',(#999999,")));

    // The message says which entity is the trouble.
    try {
        brep::parseStep(replaced("=PLANE(", "=B_SPLINE_SURFACE("));
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("B_SPLINE_SURFACE") != std::string::npos);
    }
}

TEST(step_cones_have_positive_angles) {
    // A cone that narrows along its axis has a negative semi-angle here, but
    // STEP allows only positive ones: other systems (checked with FreeCAD)
    // read a negative angle as a cylinder. It is written from the other end.
    for (const brep::Body& body : {brep::makeCone(3.0, 1.0, 4.0), brep::makeCone(1.0, 3.0, 4.0)}) {
        const std::string text = brep::stepText({body});
        std::size_t at = 0;
        int cones = 0;
        while ((at = text.find("CONICAL_SURFACE(", at)) != std::string::npos) {
            const std::size_t end = text.find(");", at);
            const std::size_t comma = text.rfind(',', end);
            CHECK(std::stod(text.substr(comma + 1, end - comma - 1)) > 0.0);
            ++cones;
            at = end;
        }
        CHECK(cones == 1);
        const std::vector<brep::Body> back = brep::parseStep(text);
        CHECK(back.size() == 1);
        CHECK(back[0].validate().ok());
        CHECK_NEAR(back[0].massProperties().volume, kPi * 4.0 / 3.0 * 13.0, 1e-9);
        CHECK_NEAR(back[0].massProperties().surfaceArea, body.massProperties().surfaceArea, 1e-9);
        CHECK(inspect(back[0].tessellate(24).triangulate()).isSolid());
    }
}

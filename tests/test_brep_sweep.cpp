// Tests for lofts, sweeps and polyhedra as B-Rep bodies.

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
using brep::Path;
using brep::Section;

namespace {

#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-9 * std::max(1.0, std::abs(expected)))

// A valid solid of the expected topology that meshes watertight and survives
// a trip through STEP.
void checkSolid(const brep::Body& body, int genus) {
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) {
        std::printf("    problem: %s\n", problem.c_str());
    }
    CHECK(report.ok());
    CHECK(report.shells == 1);
    CHECK(report.genus == genus);
    if (!report.ok()) return;

    const MassProperties exact = body.massProperties();
    for (const int segments : {12, 48}) {
        const TriMesh mesh = body.tessellate(segments).triangulate();
        const MeshReport meshReport = inspect(mesh);
        CHECK(meshReport.isSolid());
        CHECK(meshReport.genus == genus);
        if (segments == 48) {
            CHECK_NEAR(massProperties(mesh).volume, exact.volume, 0.01 * exact.volume);
        }
    }
    const std::vector<brep::Body> back = brep::parseStep(brep::stepText({body}));
    CHECK(back.size() == 1);
    if (back.size() != 1) return;
    CHECK(back[0].validate().ok());
    CHECK(back[0].faces.size() == body.faces.size());
    CHECK_REL(back[0].massProperties().volume, exact.volume);
    CHECK_REL(back[0].massProperties().surfaceArea, exact.surfaceArea);
}

int facesOfType(const brep::Body& body, brep::SurfaceType type) {
    int count = 0;
    for (const brep::Face& face : body.faces) count += face.surface.type == type ? 1 : 0;
    return count;
}

std::vector<Vec2> square(double half) {
    return {{-half, -half}, {half, -half}, {half, half}, {-half, half}};
}

// Volume between two parallel sections of areas a and b whose sizes change
// evenly over a height.
double frustum(double a, double b, double height) {
    return height / 3.0 * (a + b + std::sqrt(a * b));
}

const Vec3 kUp{0.0, 0.0, 1.0};
const Vec3 kAlongX{1.0, 0.0, 0.0};
const Vec3 kAlongY{0.0, 1.0, 0.0};

}  // namespace

TEST(brep_polyhedron_from_faces) {
    // A tetrahedron.
    const brep::Body tetra = brep::makePolyhedron(
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}});
    checkSolid(tetra, 0);
    CHECK_REL(tetra.massProperties().volume, 1.0 / 6.0);
    CHECK(tetra.faces.size() == 4);
    CHECK(tetra.edges.size() == 6);
    CHECK(brep::sharpEdges(tetra).size() == 6);

    // A house: a box with a ridge roof, faces of three, four and five corners.
    const std::vector<Vec3> points{{0, 0, 0}, {4, 0, 0}, {4, 2, 0}, {0, 2, 0}, {0, 0, 2},
                                   {4, 0, 2}, {4, 2, 2}, {0, 2, 2}, {0, 1, 3}, {4, 1, 3}};
    const brep::Body house = brep::makePolyhedron(
        points, {{3, 2, 1, 0}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 9, 5}, {3, 0, 4, 8, 7},
                 {4, 5, 9, 8}, {6, 7, 8, 9}});
    checkSolid(house, 0);
    CHECK_REL(house.massProperties().volume, 16.0 + 4.0);
    // It takes the other operations like any other body.
    const brep::Body chimney = brep::makeBox({0.5, 0.5, 2.0}, {1.0, 1.0, 3.0});
    const brep::Body withChimney = house | chimney;
    checkSolid(withChimney, 0);
    CHECK(withChimney.massProperties().volume > 20.0);

    // Faces that look inwards, are not flat, or leave a gap.
    CHECK_THROWS(brep::makePolyhedron({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                                      {{0, 1, 2}, {0, 3, 1}, {1, 3, 2}, {0, 2, 3}}));
    CHECK_THROWS(brep::makePolyhedron({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                                      {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}}));
    CHECK_THROWS(brep::makePolyhedron({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                                      {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 7}}));
    CHECK_THROWS(brep::makePolyhedron(
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0.5}, {0, 1, 0}, {0, 0, 1}},
        {{3, 2, 1, 0}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}}));
}

TEST(brep_loft_between_polygons) {
    const std::vector<Vec2> big = square(2.0);
    const std::vector<Vec2> small = square(1.0);

    // Similar squares: a frustum with four flat sides.
    const brep::Body taper = brep::loft({Section::polygon(big, 0.0), Section::polygon(small, 4.0)});
    checkSolid(taper, 0);
    CHECK_REL(taper.massProperties().volume, frustum(16.0, 4.0, 4.0));
    CHECK(taper.faces.size() == 6);
    CHECK(brep::facesNamed(taper, "start").size() == 1);
    CHECK(brep::facesNamed(taper, "end").size() == 1);
    CHECK(brep::facesNamed(taper, "side").size() == 4);
    CHECK(brep::facesFacing(taper, kUp) == brep::facesNamed(taper, "end"));
    // The sections may wind the other way.
    std::vector<Vec2> bigBack(big.rbegin(), big.rend());
    std::vector<Vec2> smallBack(small.rbegin(), small.rend());
    CHECK_REL(brep::loft({Section::polygon(bigBack, 0.0), Section::polygon(smallBack, 4.0)})
                  .massProperties().volume,
              frustum(16.0, 4.0, 4.0));

    // To a point: a pyramid.
    const brep::Body pyramid = brep::loft({Section::polygon(big, 0.0), Section::point({0, 0, 4})});
    checkSolid(pyramid, 0);
    CHECK_REL(pyramid.massProperties().volume, 16.0 * 4.0 / 3.0);
    CHECK(pyramid.faces.size() == 5);
    CHECK(brep::facesNamed(pyramid, "end").empty());
    // From a point through a section to a point: two pyramids base to base.
    const brep::Body gem =
        brep::loft({Section::point({0, 0, -3}), Section::polygon(big, 0.0), Section::point({0, 0, 2})});
    checkSolid(gem, 0);
    CHECK_REL(gem.massProperties().volume, 16.0 * 5.0 / 3.0);
    CHECK(gem.faces.size() == 8);

    // Several sections: a waist.
    const brep::Body waist = brep::loft(
        {Section::polygon(big, 0.0), Section::polygon(small, 3.0), Section::polygon(big, 6.0)});
    checkSolid(waist, 0);
    CHECK_REL(waist.massProperties().volume, 2.0 * frustum(16.0, 4.0, 3.0));
    CHECK(waist.faces.size() == 10);

    // A hopper: rectangles of different shape, off centre. Their sides are
    // parallel, so the faces between them are still flat.
    const brep::Body hopper = brep::loft(
        {Section::polygon({{-3, -2}, {3, -2}, {3, 2}, {-3, 2}}, 0.0),
         Section::polygon({{0, -1}, {2, -1}, {2, 1}, {0, 1}}, 5.0)});
    checkSolid(hopper, 0);
    CHECK(hopper.faces.size() == 6);
    // Sections of width 6 - 4s and depth 4 - 2s.
    CHECK_REL(hopper.massProperties().volume, 5.0 * (24.0 - 14.0 + 8.0 / 3.0));

    // A twist: the sides are no longer flat, and fold into two triangles.
    std::vector<Vec2> turned;
    for (const Vec2& p : small) {
        turned.push_back({p.x * std::cos(0.5) - p.y * std::sin(0.5),
                          p.x * std::sin(0.5) + p.y * std::cos(0.5)});
    }
    const brep::Body twist = brep::loft({Section::polygon(small, 0.0), Section::polygon(turned, 4.0)});
    checkSolid(twist, 0);
    CHECK(twist.faces.size() == 10);
    // Folding along the shorter diagonals bulges the sides outwards a little.
    CHECK(twist.massProperties().volume > 16.0);
    CHECK(twist.massProperties().volume < 18.0);
    CHECK_NEAR(twist.massProperties().centroid.z, 2.0, 1e-9);

    // Sections in planes that are not parallel: a mitred bend.
    const brep::Body bend = brep::loft(
        {Section::polygon({{0, -1, -1}, {0, 1, -1}, {0, 1, 1}, {0, -1, 1}}),
         Section::polygon({{6, -1, -1}, {4, 1, -1}, {4, 1, 1}, {6, -1, 1}}),
         Section::polygon({{6, 5, -1}, {4, 5, -1}, {4, 5, 1}, {6, 5, 1}})});
    checkSolid(bend, 0);
    // Two prisms of section 2 x 2, each of mean length 5 and 5.
    CHECK_REL(bend.massProperties().volume, 4.0 * 5.0 + 4.0 * 5.0);

    // The result is a body like any other.
    const brep::Body softened = brep::chamfer(taper, brep::edgesOfFace(taper, "end"), 0.2);
    checkSolid(softened, 0);
    const brep::Body bin = brep::shell(taper, brep::facesNamed(taper, "start"), 0.25);
    checkSolid(bin, 0);
    CHECK(bin.massProperties().volume < 0.5 * taper.massProperties().volume);
}

TEST(brep_loft_between_circles) {
    // Cones and cylinders on one axis.
    const brep::Body vase = brep::loft({Section::circle({0, 0, 0}, kUp, 2.0),
                                        Section::circle({0, 0, 3}, kUp, 1.0),
                                        Section::circle({0, 0, 5}, -kUp, 3.0),
                                        Section::circle({0, 0, 6}, kUp, 3.0)});
    checkSolid(vase, 0);
    const auto disc = [](double r) { return kPi * r * r; };
    CHECK_REL(vase.massProperties().volume,
              frustum(disc(2.0), disc(1.0), 3.0) + frustum(disc(1.0), disc(3.0), 2.0) + disc(3.0));
    CHECK(vase.faces.size() == 5);
    CHECK(facesOfType(vase, brep::SurfaceType::Cone) == 2);
    CHECK(facesOfType(vase, brep::SurfaceType::Cylinder) == 1);
    CHECK(brep::facesNamed(vase, "start").size() == 1);
    CHECK(brep::facesNamed(vase, "end") == brep::facesFacing(vase, kUp));

    // Along any axis, ending in a tip.
    const brep::Body cone =
        brep::loft({Section::circle({1, 1, 1}, kAlongX, 2.0), Section::point({6, 1, 1})});
    checkSolid(cone, 0);
    CHECK_REL(cone.massProperties().volume, kPi * 4.0 * 5.0 / 3.0);
    CHECK_REL(cone.massProperties().centroid.x, 1.0 + 5.0 / 4.0);
    CHECK(cone.faces.size() == 2);
    // Given from the far end, the same solid.
    const brep::Body coneBack =
        brep::loft({Section::point({6, 1, 1}), Section::circle({1, 1, 1}, kAlongX, 2.0)});
    CHECK_REL(coneBack.massProperties().volume, kPi * 4.0 * 5.0 / 3.0);
    CHECK(brep::facesNamed(coneBack, "end").size() == 1);

    // Tips at both ends.
    const brep::Body spindle =
        brep::loft({Section::point({0, 0, 0}), Section::circle({0, 0, 2}, kUp, 1.5),
                    Section::circle({0, 0, 4}, kUp, 1.5), Section::point({0, 0, 6})});
    checkSolid(spindle, 0);
    CHECK_REL(spindle.massProperties().volume, disc(1.5) * (2.0 / 3.0 + 2.0 + 2.0 / 3.0));

    // Hollowed out from the wide end: a funnel.
    const brep::Body funnel = brep::shell(vase, brep::facesNamed(vase, "end"), 0.2);
    checkSolid(funnel, 0);
    CHECK(funnel.massProperties().volume < 0.4 * vase.massProperties().volume);
}

TEST(brep_loft_refuses_bad_sections) {
    const std::vector<Vec2> sq = square(1.0);
    CHECK_THROWS(brep::loft({}));
    CHECK_THROWS(brep::loft({Section::polygon(sq, 0.0)}));
    CHECK_THROWS(brep::loft({Section::point({0, 0, 0}), Section::point({0, 0, 1})}));
    // Corner counts must agree.
    CHECK_THROWS(brep::loft({Section::polygon(sq, 0.0),
                             Section::polygon({{0, 0}, {1, 0}, {0, 1}}, 2.0)}));
    // A point only at an end.
    CHECK_THROWS(brep::loft({Section::polygon(sq, 0.0), Section::point({0, 0, 1}),
                             Section::polygon(sq, 2.0)}));
    // A section that is not flat.
    CHECK_THROWS(brep::loft({Section::polygon({{0, 0, 0}, {1, 0, 0}, {1, 1, 0.5}, {0, 1, 0}}),
                             Section::polygon(sq, 3.0)}));
    // The same section twice leaves nothing between.
    CHECK_THROWS(brep::loft({Section::polygon(sq, 0.0), Section::polygon(sq, 0.0)}));

    // Circles to polygons, off the axis, tilted or out of order.
    CHECK_THROWS(brep::loft({Section::circle({0, 0, 0}, kUp, 2.0), Section::polygon(sq, 4.0)}));
    CHECK_THROWS(brep::loft({Section::circle({0, 0, 0}, kUp, 2.0), Section::circle({1, 0, 3}, kUp, 1.0)}));
    CHECK_THROWS(brep::loft({Section::circle({0, 0, 0}, kUp, 2.0),
                             Section::circle({0, 0, 3}, {0.0, 0.2, 1.0}, 1.0)}));
    CHECK_THROWS(brep::loft({Section::circle({0, 0, 0}, kUp, 2.0), Section::circle({0, 0, 3}, kUp, 1.0),
                             Section::circle({0, 0, 2}, kUp, 1.0)}));
    CHECK_THROWS(brep::loft({Section::circle({0, 0, 0}, kUp, -1.0), Section::circle({0, 0, 3}, kUp, 1.0)}));
    try {
        brep::loft({Section::circle({0, 0, 0}, kUp, 2.0), Section::polygon(sq, 4.0)});
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("circles and polygons") != std::string::npos);
    }
}

TEST(brep_path_keeps_its_bearings) {
    Path path({0, 0, 0}, kUp, kAlongX);
    path.line(10.0).arc(5.0, kPi / 2.0, kAlongX).line(8.0);
    CHECK(path.pieces().size() == 3);
    CHECK_REL(path.length(), 18.0 + 2.5 * kPi);
    CHECK_NEAR((path.end() - Vec3{13, 0, 15}).length(), 0.0, 1e-12);
    CHECK_NEAR((path.endDirection() - kAlongX).length(), 0.0, 1e-12);
    // The profile's x axis was turned by the bend, from +x to -z.
    CHECK_NEAR((path.pieces()[2].x - Vec3{0, 0, -1}).length(), 0.0, 1e-12);
    // A bend sideways leaves an axis along the bend's own axis alone.
    path.arc(4.0, kPi / 2.0, kAlongY);
    CHECK_NEAR((path.endDirection() - kAlongY).length(), 0.0, 1e-12);
    CHECK_NEAR((path.end() - Vec3{17, 4, 15}).length(), 0.0, 1e-12);

    CHECK_THROWS(Path({0, 0, 0}, {0, 0, 0}));
    CHECK_THROWS(Path({0, 0, 0}, kUp, kUp));
    CHECK_THROWS(Path({0, 0, 0}, kUp).line(0.0));
    CHECK_THROWS(Path({0, 0, 0}, kUp).arc(-1.0, 1.0, kAlongX));
    CHECK_THROWS(Path({0, 0, 0}, kUp).arc(1.0, 7.0, kAlongX));
    CHECK_THROWS(Path({0, 0, 0}, kUp).arc(1.0, 1.0, kUp));
}

TEST(brep_sweep_polygons) {
    const std::vector<Vec2> sq = square(1.0);
    const auto start = [] { return Path({0, 0, 0}, kUp, kAlongX); };

    // Straight: a prism.
    const brep::Body bar = brep::sweep(sq, start().line(10.0));
    checkSolid(bar, 0);
    CHECK_REL(bar.massProperties().volume, 40.0);
    CHECK(bar.faces.size() == 6);

    // Round a bend: flat sides above and below, cylinders inside and out.
    const brep::Body quarter = brep::sweep(sq, start().arc(5.0, kPi / 2.0, kAlongX));
    checkSolid(quarter, 0);
    CHECK_REL(quarter.massProperties().volume, 4.0 * 5.0 * kPi / 2.0);
    CHECK_REL(quarter.massProperties().surfaceArea, 8.0 * 5.0 * kPi / 2.0 + 8.0);
    CHECK(quarter.faces.size() == 6);
    CHECK(facesOfType(quarter, brep::SurfaceType::Cylinder) == 2);
    CHECK(brep::facesNamed(quarter, "start").size() == 1);
    CHECK(brep::facesNamed(quarter, "end") == brep::facesFacing(quarter, kAlongX));
    // Further round.
    for (const double degrees : {180.0, 270.0, 350.0}) {
        const brep::Body turn = brep::sweep(sq, start().arc(5.0, radians(degrees), kAlongX));
        checkSolid(turn, 0);
        CHECK_REL(turn.massProperties().volume, 4.0 * 5.0 * radians(degrees));
        CHECK(brep::facesNamed(turn, "start").size() == 1);
        CHECK(brep::facesNamed(turn, "end").size() == 1);
    }

    // A bracket: straight, bend, straight. The volume is the section times
    // the length of the path when the path runs through the centre.
    const Path elbow = start().line(10.0).arc(5.0, kPi / 2.0, kAlongX).line(8.0);
    const brep::Body bracket = brep::sweep(sq, elbow);
    checkSolid(bracket, 0);
    CHECK_REL(bracket.massProperties().volume, 4.0 * elbow.length());
    CHECK(bracket.faces.size() == 14);
    // An S, and bends in two planes.
    const Path snake =
        start().line(4.0).arc(5.0, kPi / 3.0, kAlongX).arc(5.0, kPi / 3.0, -kAlongX).line(4.0);
    const brep::Body wiggle = brep::sweep(sq, snake);
    checkSolid(wiggle, 0);
    CHECK_REL(wiggle.massProperties().volume, 4.0 * snake.length());
    CHECK_NEAR((snake.endDirection() - kUp).length(), 0.0, 1e-12);
    const Path corner = start().line(6.0).arc(4.0, kPi / 2.0, kAlongX).line(6.0).arc(4.0, kPi / 2.0, kAlongY).line(6.0);
    const brep::Body rail = brep::sweep(sq, corner);
    checkSolid(rail, 0);
    CHECK_REL(rail.massProperties().volume, 4.0 * corner.length());

    // A triangle bent askew: cones as well. Its centroid is on the path.
    const std::vector<Vec2> triangle{{-1, -1}, {2, -1}, {-1, 2}};
    const Path skew = start().line(5.0).arc(6.0, kPi / 2.0, {1.0, 1.0, 0.0}).line(5.0);
    const brep::Body wedge = brep::sweep(triangle, skew);
    checkSolid(wedge, 0);
    CHECK_REL(wedge.massProperties().volume, 4.5 * skew.length());
    CHECK(facesOfType(wedge, brep::SurfaceType::Cone) >= 1);

    // A profile to one side of the path: the outside of the bend is longer.
    const std::vector<Vec2> offCentre{{1, -1}, {3, -1}, {3, 1}, {1, 1}};
    const brep::Body outer = brep::sweep(offCentre, start().arc(5.0, kPi / 2.0, -kAlongX));
    checkSolid(outer, 0);
    CHECK_REL(outer.massProperties().volume, 4.0 * 7.0 * kPi / 2.0);

    // A path that comes back to its start: a ring with no ends.
    const Path track = Path({0, 0, 0}, kAlongX, kUp)
                           .line(10.0).arc(5.0, kPi, kAlongY).line(10.0).arc(5.0, kPi, -kAlongY);
    CHECK_NEAR(track.end().length(), 0.0, 1e-12);
    const brep::Body ring = brep::sweep(sq, track);
    checkSolid(ring, 1);
    CHECK_REL(ring.massProperties().volume, 4.0 * track.length());
    CHECK(brep::facesNamed(ring, "start").empty());
    CHECK(brep::facesNamed(ring, "end").empty());

    // Bends too tight for the profile, and profiles that are not polygons.
    CHECK_THROWS(brep::sweep(sq, start().arc(1.0, 1.0, kAlongX)));
    CHECK_THROWS(brep::sweep(sq, start().arc(0.5, 1.0, kAlongX)));
    CHECK_THROWS(brep::sweep({{0, 0}, {1, 0}}, start().line(1.0)));
    CHECK_THROWS(brep::sweep(sq, start()));
}

TEST(brep_sweep_circles) {
    const auto start = [] { return Path({0, 0, 0}, kUp); };
    const double section = kPi;

    const brep::Body rod = brep::sweepCircle(1.0, start().line(10.0));
    checkSolid(rod, 0);
    CHECK_REL(rod.massProperties().volume, section * 10.0);
    CHECK(rod.faces.size() == 3);

    // An elbow: cylinder, part of a torus, cylinder.
    const Path elbow = start().line(10.0).arc(5.0, kPi / 2.0, kAlongX).line(8.0);
    const brep::Body bent = brep::sweepCircle(1.0, elbow);
    checkSolid(bent, 0);
    CHECK_REL(bent.massProperties().volume, section * elbow.length());
    CHECK_REL(bent.massProperties().surfaceArea, 2.0 * kPi * elbow.length() + 2.0 * section);
    CHECK(bent.faces.size() == 5);
    CHECK(facesOfType(bent, brep::SurfaceType::Torus) == 1);
    CHECK(facesOfType(bent, brep::SurfaceType::Cylinder) == 2);
    CHECK(brep::sharpEdges(bent).size() == 2);  // only the two ends

    // A U and bends in two planes.
    const Path u = start().line(5.0).arc(3.0, kPi, kAlongX).line(5.0);
    const brep::Body hook = brep::sweepCircle(1.0, u);
    checkSolid(hook, 0);
    CHECK_REL(hook.massProperties().volume, section * u.length());
    CHECK(brep::facesNamed(hook, "start").size() == 1);
    CHECK(brep::facesNamed(hook, "end").size() == 1);
    const Path corner = start().line(6.0).arc(4.0, kPi / 2.0, kAlongX).line(6.0).arc(4.0, kPi / 2.0, kAlongY).line(6.0);
    const brep::Body run = brep::sweepCircle(1.0, corner);
    checkSolid(run, 0);
    CHECK_REL(run.massProperties().volume, section * corner.length());

    // Hollowed out through both ends: a pipe.
    std::vector<int> ends = brep::facesNamed(bent, "start");
    ends.push_back(brep::facesNamed(bent, "end")[0]);
    const brep::Body pipe = brep::shell(bent, ends, 0.2);
    checkSolid(pipe, 1);
    CHECK_REL(pipe.massProperties().volume, kPi * (1.0 - 0.64) * elbow.length());
    CHECK(facesOfType(pipe, brep::SurfaceType::Torus) == 2);

    // A closed loop of rod.
    const Path track = Path({0, 0, 0}, kAlongX)
                           .line(10.0).arc(5.0, kPi, kAlongY).line(10.0).arc(5.0, kPi, -kAlongY);
    const brep::Body link = brep::sweepCircle(1.0, track);
    checkSolid(link, 1);
    CHECK_REL(link.massProperties().volume, section * track.length());
    CHECK(brep::sharpEdges(link).empty());

    // A large bend: a cable tube of radius 280 bent on 3 m. A wedge twice
    // the bend's size used to make the boolean's tolerance too coarse for it.
    const Path tube = start().line(5000.0).arc(3000.0, kPi / 2.0, kAlongX).line(4000.0);
    const brep::Body jTube = brep::sweepCircle(280.0, tube);
    checkSolid(jTube, 0);
    CHECK_REL(jTube.massProperties().volume, kPi * 280.0 * 280.0 * tube.length());
    // A thick tube on a tight, large bend (a draft tube elbow): failed to
    // close until the bend was cut out at a normalised size.
    const Path elbowLarge = start().arc(5000.0, kPi / 2.0, kAlongX);
    const brep::Body draftTube = brep::sweepCircle(3200.0, elbowLarge);
    checkSolid(draftTube, 0);
    CHECK_REL(draftTube.massProperties().volume, kPi * 3200.0 * 3200.0 * elbowLarge.length());

    CHECK_THROWS(brep::sweepCircle(0.0, start().line(1.0)));
    CHECK_THROWS(brep::sweepCircle(1.0, start().arc(1.0, 1.0, kAlongX)));
    CHECK_THROWS(brep::sweepCircle(1.0, start()));
}

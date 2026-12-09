// Tests for chamfers and fillets on B-Rep bodies.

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

int countNamed(const brep::Body& body, const std::string& name) {
    int count = 0;
    for (const brep::Face& face : body.faces) count += face.name == name ? 1 : 0;
    return count;
}

int facesOfType(const brep::Body& body, brep::SurfaceType type) {
    int count = 0;
    for (const brep::Face& face : body.faces) count += face.surface.type == type ? 1 : 0;
    return count;
}

// The sharp edges that run along a direction.
std::vector<int> edgesAlong(const brep::Body& body, const Vec3& direction) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 d = (body.vertices[static_cast<std::size_t>(edge.end)] -
                        body.vertices[static_cast<std::size_t>(edge.start)])
                           .normalized();
        if (std::abs(dot(d, direction.normalized())) > 1.0 - 1e-9) found.push_back(e);
    }
    return found;
}

// The edges that end at a point.
std::vector<int> edgesAt(const brep::Body& body, const Vec3& point) {
    std::vector<int> found;
    for (std::size_t e = 0; e < body.edges.size(); ++e) {
        const brep::Edge& edge = body.edges[e];
        if ((body.vertices[static_cast<std::size_t>(edge.start)] - point).length() < 1e-9 ||
            (body.vertices[static_cast<std::size_t>(edge.end)] - point).length() < 1e-9) {
            found.push_back(static_cast<int>(e));
        }
    }
    return found;
}

// The sharp full circles of a radius at a height.
std::vector<int> circlesAt(const brep::Body& body, double radius, double z) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - radius) < 1e-9 &&
            std::abs(edge.frame.origin.z - z) < 1e-9) {
            found.push_back(e);
        }
    }
    return found;
}

brep::Body cube(double side) {
    return brep::makeBox({side, side, side}, {side / 2.0, side / 2.0, side / 2.0});
}

// Area between a square corner and the circle of radius r rolled into it.
double spandrel(double r) { return r * r * (1.0 - kPi / 4.0); }

// Volume of that area swept around an axis, with the corner at `corner`
// from the axis and the circle's centre at `centre` (by Pappus).
double sweptSpandrel(double r, double corner, double centre) {
    const double towardsCorner = corner > centre ? 1.0 : -1.0;
    return 2.0 * kPi * (spandrel(r) * centre + towardsCorner * r * r * r / 6.0);
}

}  // namespace

TEST(brep_edge_selection) {
    const brep::Body box = cube(4.0);
    CHECK(brep::sharpEdges(box).size() == 12);
    CHECK(brep::edgesOfFace(box, "z+").size() == 4);
    CHECK(brep::edgesOfFace(box, "no such face").empty());
    CHECK(edgesAlong(box, {0, 0, 1}).size() == 4);
    CHECK(edgesAt(box, {0, 0, 0}).size() == 3);

    // A cylinder has two rims; its seam is not a corner.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    CHECK(shaft.edges.size() == 3);
    CHECK(brep::sharpEdges(shaft).size() == 2);
    // A sphere and a torus have no corners at all.
    CHECK(brep::sharpEdges(brep::makeSphere(1.0)).empty());
    CHECK(brep::sharpEdges(brep::makeTorus(3.0, 1.0)).empty());
    // The tangent joins of a fillet are not sharp either.
    const brep::Body rounded = brep::fillet(box, edgesAlong(box, {0, 0, 1}), 1.0);
    CHECK(rounded.edges.size() == 24);
    CHECK(brep::sharpEdges(rounded).size() == 16);
}

TEST(brep_chamfer_straight_edges) {
    const double a = 4.0;
    const brep::Body box = cube(a);

    // One edge: a triangular prism comes off.
    const double d = 1.0;
    const brep::Body one = brep::chamfer(box, {edgesAlong(box, {1, 0, 0})[0]}, d);
    checkSolid(one, 0);
    CHECK_REL(one.massProperties().volume, a * a * a - d * d / 2.0 * a);
    CHECK_REL(one.massProperties().surfaceArea,
              6.0 * a * a - 2.0 * d * a - d * d + std::sqrt(2.0) * d * a);
    CHECK(one.faces.size() == 7);
    CHECK(one.edges.size() == 15);
    CHECK(one.vertices.size() == 10);
    CHECK(countNamed(one, "chamfer") == 1);

    // Around the top: the prisms overlap in the corners.
    const brep::Body top = brep::chamfer(box, brep::edgesOfFace(box, "z+"), d);
    checkSolid(top, 0);
    CHECK_REL(top.massProperties().volume, a * a * a - 4.0 * d * d / 2.0 * a + 4.0 * d * d * d / 3.0);
    CHECK(top.faces.size() == 10);
    CHECK(countNamed(top, "chamfer") == 4);

    // All twelve edges.
    const double e = 0.5;
    const brep::Body all = brep::chamfer(box, brep::sharpEdges(box), e);
    checkSolid(all, 0);
    CHECK_REL(all.massProperties().volume,
              a * a * a - 12.0 * e * e / 2.0 * a + 8.0 * (e * e * e - e * e * e / 4.0));
    CHECK(all.faces.size() == 18);
    CHECK(countNamed(all, "chamfer") == 12);
    const Vec3 centre = all.massProperties().centroid;
    CHECK_NEAR((centre - Vec3{2, 2, 2}).length(), 0.0, 1e-9);

    // Faces that are not square to each other.
    const brep::Body wedge = brep::extrude({{0, 0}, {4, 0}, {0, 3}}, 2.0);
    const brep::Body trimmed = brep::chamfer(wedge, brep::sharpEdges(wedge), 0.3);
    checkSolid(trimmed, 0);
    CHECK(countNamed(trimmed, "chamfer") == 9);
    CHECK(trimmed.massProperties().volume < wedge.massProperties().volume);
    // The upright edges alone: each loses a triangle with two sides of 0.3.
    const brep::Body upright = brep::chamfer(wedge, edgesAlong(wedge, {0, 0, 1}), 0.3);
    checkSolid(upright, 0);
    const double sines = 1.0 + 0.6 + 0.8;  // of the angles of a 3-4-5 triangle
    CHECK_REL(upright.massProperties().volume, 12.0 - 2.0 * 0.5 * 0.09 * sines);
}

TEST(brep_fillet_straight_edges) {
    const double a = 4.0;
    const double r = 1.0;
    const brep::Body box = cube(a);

    const brep::Body one = brep::fillet(box, {edgesAlong(box, {0, 1, 0})[0]}, r);
    checkSolid(one, 0);
    CHECK_REL(one.massProperties().volume, a * a * a - spandrel(r) * a);
    CHECK_REL(one.massProperties().surfaceArea,
              6.0 * a * a - 2.0 * r * a - 2.0 * spandrel(r) + kPi / 2.0 * r * a);
    CHECK(one.faces.size() == 7);
    CHECK(countNamed(one, "fillet") == 1);
    for (const brep::Face& face : one.faces) {
        if (face.name != "fillet") continue;
        CHECK(face.surface.type == brep::SurfaceType::Cylinder);
        CHECK(face.sameSense);
        CHECK_REL(face.surface.radius, r);
        CHECK_REL(face.u1 - face.u0, kPi / 2.0);
    }

    // Four parallel edges: a block with rounded sides.
    const brep::Body sides = brep::fillet(box, edgesAlong(box, {0, 0, 1}), r);
    checkSolid(sides, 0);
    CHECK_REL(sides.massProperties().volume, a * a * a - 4.0 * spandrel(r) * a);
    CHECK(sides.faces.size() == 10);

    // Other angles: the upright edges of a 3-4-5 wedge.
    const brep::Body wedge = brep::extrude({{0, 0}, {4, 0}, {0, 3}}, 2.0);
    const double rho = 0.4;
    const brep::Body smooth = brep::fillet(wedge, edgesAlong(wedge, {0, 0, 1}), rho);
    checkSolid(smooth, 0);
    // Each corner of angle t loses r^2 (cot(t/2) - (pi - t)/2); the half
    // angles of a 3-4-5 triangle have tangents 1, 1/2 and 1/3.
    const double lost = rho * rho * ((1.0 + 2.0 + 3.0) - (3.0 * kPi - kPi) / 2.0);
    CHECK_REL(smooth.massProperties().volume, 2.0 * (6.0 - lost));
    CHECK(countNamed(smooth, "fillet") == 3);
}

TEST(brep_fillet_rounds_square_corners) {
    const double a = 4.0;
    const double r = 1.0;
    const brep::Body box = cube(a);
    const double cornerLoss = r * r * r - kPi * r * r * r / 6.0;
    const double expected = a * a * a - 12.0 * spandrel(r) * (a - 2.0 * r) - 8.0 * cornerLoss;
    const double area = 6.0 * (a - 2.0 * r) * (a - 2.0 * r) + 12.0 * kPi / 2.0 * r * (a - 2.0 * r) +
                        4.0 * kPi * r * r;

    const brep::Body soft = brep::fillet(box, brep::sharpEdges(box), r);
    checkSolid(soft, 0);
    CHECK_REL(soft.massProperties().volume, expected);
    CHECK_REL(soft.massProperties().surfaceArea, area);
    CHECK(soft.faces.size() == 26);
    CHECK(soft.edges.size() == 48);
    CHECK(soft.vertices.size() == 24);
    CHECK(facesOfType(soft, brep::SurfaceType::Plane) == 6);
    CHECK(facesOfType(soft, brep::SurfaceType::Cylinder) == 12);
    CHECK(facesOfType(soft, brep::SurfaceType::Sphere) == 8);
    CHECK(countNamed(soft, "fillet") == 20);
    CHECK(brep::sharpEdges(soft).empty());
    CHECK_NEAR((soft.massProperties().centroid - Vec3{2, 2, 2}).length(), 0.0, 1e-9);

    // Wherever the box stands.
    const brep::Body moved = box.rotated({1.0, 2.0, 3.0}, 0.7).translated({5.0, -3.0, 2.0});
    const brep::Body softMoved = brep::fillet(moved, brep::sharpEdges(moved), r);
    checkSolid(softMoved, 0);
    CHECK_REL(softMoved.massProperties().volume, expected);
    CHECK_REL(softMoved.massProperties().surfaceArea, area);
    CHECK(softMoved.faces.size() == 26);

    // A radius of half the side leaves a ball.
    const brep::Body ball = brep::fillet(box, brep::sharpEdges(box), a / 2.0);
    checkSolid(ball, 0);
    CHECK_REL(ball.massProperties().volume, 4.0 / 3.0 * kPi * 8.0);
    CHECK_REL(ball.massProperties().surfaceArea, 16.0 * kPi);
    CHECK(facesOfType(ball, brep::SurfaceType::Sphere) == 8);
    CHECK(ball.faces.size() == 8);

    // One corner only: three fillets and an eighth of a sphere.
    const brep::Body corner = brep::fillet(box, edgesAt(box, {0, 0, 0}), r);
    checkSolid(corner, 0);
    CHECK_REL(corner.massProperties().volume, a * a * a - 3.0 * spandrel(r) * (a - r) - cornerLoss);
    CHECK(facesOfType(corner, brep::SurfaceType::Sphere) == 1);
    CHECK(facesOfType(corner, brep::SurfaceType::Cylinder) == 3);
}

TEST(brep_blend_round_edges) {
    const double R = 2.0;
    const double h = 3.0;
    const brep::Body shaft = brep::makeCylinder(R, h);
    const double whole = kPi * R * R * h;

    const double d = 0.5;
    const brep::Body bevelled = brep::chamfer(shaft, brep::sharpEdges(shaft), d);
    checkSolid(bevelled, 0);
    CHECK_REL(bevelled.massProperties().volume, whole - 2.0 * kPi * d * d * (R - d / 3.0));
    CHECK(bevelled.faces.size() == 5);
    CHECK(facesOfType(bevelled, brep::SurfaceType::Cone) == 2);
    CHECK(countNamed(bevelled, "chamfer") == 2);

    const double r = 0.5;
    const brep::Body eased = brep::fillet(shaft, brep::sharpEdges(shaft), r);
    checkSolid(eased, 0);
    CHECK_REL(eased.massProperties().volume, whole - 2.0 * sweptSpandrel(r, R, R - r));
    CHECK(eased.faces.size() == 5);
    CHECK(facesOfType(eased, brep::SurfaceType::Torus) == 2);
    CHECK(countNamed(eased, "fillet") == 2);

    // A plate with a boss and a bore: two hole rims and the top of the boss
    // lose material, the foot of the boss gains it.
    const brep::Body part =
        (brep::makeBox({8.0, 8.0, 1.0}, {0.0, 0.0, 0.5}) | brep::makeCylinder(2.0, 3.0)) -
        brep::makeCylinder(1.0, 5.0).translated({0.0, 0.0, -1.0});
    const double before = 64.0 + 8.0 * kPi - 3.0 * kPi;
    CHECK_REL(part.massProperties().volume, before);
    std::vector<int> rims;
    for (const int e : brep::sharpEdges(part)) {
        if (part.edges[static_cast<std::size_t>(e)].type == brep::CurveType::Circle) rims.push_back(e);
    }
    CHECK(rims.size() == 4);
    const double q = 0.25;
    const brep::Body easedPart = brep::fillet(part, rims, q);
    checkSolid(easedPart, 1);
    CHECK_REL(easedPart.massProperties().volume,
              before - 2.0 * sweptSpandrel(q, 1.0, 1.0 + q)  // the rims of the bore
                  - sweptSpandrel(q, 2.0, 2.0 - q)           // the top of the boss
                  + sweptSpandrel(q, 2.0, 2.0 + q));         // its foot
    CHECK(facesOfType(easedPart, brep::SurfaceType::Torus) == 4);

    const brep::Body bevelledPart = brep::chamfer(part, rims, q);
    checkSolid(bevelledPart, 1);
    CHECK_REL(bevelledPart.massProperties().volume,
              before - 2.0 * kPi * q * q * (1.0 + q / 3.0) - kPi * q * q * (2.0 - q / 3.0) +
                  kPi * q * q * (2.0 + q / 3.0));
    CHECK(facesOfType(bevelledPart, brep::SurfaceType::Cone) == 4);

    // Only the foot of the boss, chosen by where it is.
    const brep::Body footed = brep::fillet(part, circlesAt(part, 2.0, 1.0), 0.5);
    checkSolid(footed, 1);
    CHECK_REL(footed.massProperties().volume, before + sweptSpandrel(0.5, 2.0, 2.5));

    // The rims of a frustum meet their faces at other angles.
    const brep::Body frustum = brep::makeCone(2.0, 1.0, 2.0);
    const brep::Body easedFrustum = brep::fillet(frustum, brep::sharpEdges(frustum), 0.3);
    checkSolid(easedFrustum, 0);
    CHECK(facesOfType(easedFrustum, brep::SurfaceType::Torus) == 2);
    CHECK(easedFrustum.massProperties().volume < frustum.massProperties().volume);
    CHECK(easedFrustum.massProperties().volume > 0.95 * frustum.massProperties().volume);

    // Everything at once on a mixed part: straight and round edges.
    const brep::Body everything = brep::chamfer(part, brep::sharpEdges(part), 0.25);
    checkSolid(everything, 1);
    CHECK(countNamed(everything, "chamfer") == 16);
}

TEST(brep_blend_concave_edges) {
    // An angle section: five convex upright edges and one concave.
    const brep::Body angle = brep::extrude({{0, 0}, {6, 0}, {6, 2}, {2, 2}, {2, 6}, {0, 6}}, 4.0);
    const std::vector<int> upright = edgesAlong(angle, {0, 0, 1});
    CHECK(upright.size() == 6);
    const double r = 0.5;

    const brep::Body eased = brep::fillet(angle, upright, r);
    checkSolid(eased, 0);
    CHECK_REL(eased.massProperties().volume, 80.0 - 5.0 * spandrel(r) * 4.0 + spandrel(r) * 4.0);
    CHECK(countNamed(eased, "fillet") == 6);
    CHECK(facesOfType(eased, brep::SurfaceType::Cylinder) == 6);
    int inward = 0;
    for (const brep::Face& face : eased.faces) {
        if (face.surface.type == brep::SurfaceType::Cylinder && !face.sameSense) ++inward;
    }
    CHECK(inward == 1);  // the fillet in the inside corner is hollow

    const brep::Body bevelled = brep::chamfer(angle, upright, r);
    checkSolid(bevelled, 0);
    CHECK_REL(bevelled.massProperties().volume, 80.0 - 5.0 * r * r / 2.0 * 4.0 + r * r / 2.0 * 4.0);
    CHECK(countNamed(bevelled, "chamfer") == 6);
}

TEST(brep_blend_finishes_whole_parts) {
    // A flange: disc, hub, bore and six bolt holes. The blends pass close
    // by faces they have nothing to do with.
    brep::Body flange = brep::makeCylinder(40.0, 8.0) | brep::makeCylinder(18.0, 30.0);
    flange = flange - brep::makeCylinder(12.0, 40.0).translated({0.0, 0.0, -5.0});
    const brep::Body bolt = brep::makeCylinder(4.0, 20.0).translated({30.0, 0.0, -5.0});
    for (int k = 0; k < 6; ++k) {
        flange = flange - bolt.rotated({0.0, 0.0, 1.0}, radians(60.0 * k));
    }
    const double before = flange.massProperties().volume;

    const brep::Body footed = brep::fillet(flange, circlesAt(flange, 18.0, 8.0), 4.0);
    checkSolid(footed, 7);
    CHECK_REL(footed.massProperties().volume, before + sweptSpandrel(4.0, 18.0, 22.0));

    std::vector<int> rims = circlesAt(footed, 40.0, 0.0);
    for (const int e : circlesAt(footed, 40.0, 8.0)) rims.push_back(e);
    for (const int e : circlesAt(footed, 18.0, 30.0)) rims.push_back(e);
    CHECK(rims.size() == 3);
    const brep::Body finished = brep::chamfer(footed, rims, 1.0);
    checkSolid(finished, 7);
    CHECK_REL(finished.massProperties().volume,
              before + sweptSpandrel(4.0, 18.0, 22.0) - 2.0 * kPi * (40.0 - 1.0 / 3.0) -
                  kPi * (18.0 - 1.0 / 3.0));
    CHECK(countNamed(finished, "fillet") == 1);
    CHECK(countNamed(finished, "chamfer") == 3);

    // The mouths of the bolt holes, twelve circles off the main axis.
    std::vector<int> mouths;
    for (const int e : brep::sharpEdges(flange)) {
        const brep::Edge& edge = flange.edges[static_cast<std::size_t>(e)];
        if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - 4.0) < 1e-9) {
            mouths.push_back(e);
        }
    }
    CHECK(mouths.size() == 12);
    const brep::Body countersunk = brep::chamfer(flange, mouths, 0.5);
    checkSolid(countersunk, 7);
    CHECK_REL(countersunk.massProperties().volume, before - 12.0 * kPi * 0.25 * (4.0 + 0.5 / 3.0));

    // A plate with a boss and a blind hole, every sharp edge rounded: flat
    // faces, cylinders, tori and the eight corners of the plate.
    const brep::Body part =
        (brep::makeBox({40.0, 40.0, 10.0}) | brep::makeCylinder(12.0, 20.0).translated({0, 0, 5})) -
        brep::makeCylinder(8.0, 30.0).translated({0.0, 0.0, -15.0});
    const brep::Body soft = brep::fillet(part, brep::sharpEdges(part), 2.0);
    checkSolid(soft, 0);
    CHECK(facesOfType(soft, brep::SurfaceType::Sphere) == 8);
    CHECK(facesOfType(soft, brep::SurfaceType::Torus) == 4);
    CHECK(brep::sharpEdges(soft).empty());
    const double corners = 8.0 * (8.0 - kPi * 8.0 / 6.0);
    const double straight = spandrel(2.0) * (8.0 * 36.0 + 4.0 * 6.0);
    CHECK_REL(soft.massProperties().volume,
              part.massProperties().volume - corners - straight
                  - sweptSpandrel(2.0, 8.0, 10.0)      // the mouth of the hole
                  + sweptSpandrel(2.0, 8.0, 6.0)       // its floor
                  + sweptSpandrel(2.0, 12.0, 14.0)     // the foot of the boss
                  - sweptSpandrel(2.0, 12.0, 10.0));   // its top
}

TEST(brep_blend_refuses_bad_requests) {
    const brep::Body box = cube(4.0);
    const std::vector<int> all = brep::sharpEdges(box);
    // Nothing chosen changes nothing.
    CHECK(brep::fillet(box, {}, 1.0).faces.size() == 6);
    // Sizes and indices.
    CHECK_THROWS(brep::fillet(box, all, 0.0));
    CHECK_THROWS(brep::chamfer(box, all, -1.0));
    CHECK_THROWS(brep::chamfer(box, {99}, 0.5));
    CHECK_THROWS(brep::chamfer(box, {-1}, 0.5));
    // Too large for the edges between the corners.
    CHECK_THROWS(brep::fillet(box, all, 2.5));

    // Two fillets meeting at a vertex would need a surface we do not have.
    const std::vector<int> top = brep::edgesOfFace(box, "z+");
    CHECK_THROWS(brep::fillet(box, top, 0.5));
    try {
        brep::fillet(box, top, 0.5);
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("meet at a vertex") != std::string::npos);
    }

    // A seam is not a corner.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    std::vector<int> every(shaft.edges.size());
    for (std::size_t i = 0; i < every.size(); ++i) every[i] = static_cast<int>(i);
    CHECK_THROWS(brep::fillet(shaft, every, 0.5));
    // A rim cannot be rounded further than its own radius allows.
    CHECK_THROWS(brep::fillet(shaft, brep::sharpEdges(shaft), 2.5));

    // After rounding the sides, the top edge is made of lines and arcs: the
    // arcs cannot be blended.
    const brep::Body sides = brep::fillet(box, edgesAlong(box, {0, 0, 1}), 1.0);
    CHECK_THROWS(brep::fillet(sides, brep::edgesOfFace(sides, "z+"), 0.5));

    // Repeating an edge does not blend it twice.
    const brep::Body once = brep::chamfer(box, {all[0], all[0]}, 1.0);
    CHECK_REL(once.massProperties().volume, 62.0);
}

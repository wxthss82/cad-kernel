// Tests for solids with faces on NURBS surfaces and edges on NURBS curves.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mesh.hpp"
#include "cad/nurbs.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-9 * std::max(1.0, std::abs(expected)))

int count(const brep::Body& body, brep::SurfaceType type) {
    return static_cast<int>(
        std::count_if(body.faces.begin(), body.faces.end(),
                      [&](const brep::Face& f) { return f.surface.type == type; }));
}

// A valid solid of the expected topology whose mesh is watertight and close
// to the exact volume, and which comes back the same from STEP.
void checkSolid(const brep::Body& body, int genus) {
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) {
        std::printf("    problem: %s\n", problem.c_str());
    }
    CHECK(report.ok());
    CHECK(report.genus == genus);
    CHECK(report.shells == 1);
    const MassProperties exact = body.massProperties();
    CHECK(exact.volume > 0.0);

    const Solid mesh = body.tessellate(48);
    CHECK(inspect(mesh.triangulate()).isSolid());
    CHECK_NEAR(mesh.volume(), exact.volume, 0.02 * exact.volume);
    CHECK_NEAR(body.tessellate(192).volume(), exact.volume, 0.002 * exact.volume);

    const std::vector<brep::Body> back = brep::parseStep(brep::stepText({body}));
    CHECK(back.size() == 1);
    if (back.size() != 1) return;
    CHECK(back[0].validate().ok());
    CHECK(back[0].faces.size() == body.faces.size());
    CHECK(back[0].edges.size() == body.edges.size());
    CHECK(count(back[0], brep::SurfaceType::Spline) == count(body, brep::SurfaceType::Spline));
    const MassProperties again = back[0].massProperties();
    CHECK_REL(again.volume, exact.volume);
    CHECK_REL(again.surfaceArea, exact.surfaceArea);
    CHECK(inspect(back[0].tessellate(24).triangulate()).isSolid());
}

const brep::Face* faceNamed(const brep::Body& body, const std::string& name) {
    for (const brep::Face& f : body.faces) {
        if (f.name == name) return &f;
    }
    return nullptr;
}

// A closed free-form outline in the plane z = 0.
nurbs::Curve blob() {
    return nurbs::interpolate({{3.0, 0.0, 0.0},
                               {2.0, 2.0, 0.0},
                               {0.0, 3.0, 0.0},
                               {-2.0, 1.5, 0.0},
                               {-3.0, 0.0, 0.0},
                               {-1.0, -2.0, 0.0},
                               {1.0, -2.5, 0.0},
                               {3.0, 0.0, 0.0}},
                              3);
}

nurbs::Curve vaseProfile() {
    return nurbs::interpolate(
        {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.5}, {3.0, 0.0, 3.0}, {1.5, 0.0, 6.0}, {2.0, 0.0, 8.0}}, 3);
}

}  // namespace

TEST(spline_extrusions_match_exact_solids) {
    // A NURBS circle is an exact circle, so the prism on it is a cylinder.
    const brep::Body rod =
        brep::extrude(nurbs::circle({0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 2.0), {0.0, 0.0, 5.0});
    checkSolid(rod, 0);
    CHECK(brep::hasSplines(rod));
    CHECK(rod.faces.size() == 3);
    CHECK(rod.edges.size() == 3);  // two rims and a seam
    CHECK(rod.vertices.size() == 2);
    CHECK(count(rod, brep::SurfaceType::Spline) == 1);
    CHECK(count(rod, brep::SurfaceType::Plane) == 2);
    const MassProperties m = rod.massProperties();
    CHECK_REL(m.volume, kPi * 4.0 * 5.0);
    CHECK_REL(m.surfaceArea, 2.0 * kPi * 4.0 + 2.0 * kPi * 2.0 * 5.0);
    CHECK_NEAR(m.centroid.x, 0.0, 1e-9);
    CHECK_NEAR(m.centroid.z, 2.5, 1e-9);
    // Inertia about the axis: m r^2 / 2.
    CHECK_REL(m.inertia.zz, m.volume * 4.0 / 2.0);

    // The ends are flat, named, and face away from each other.
    const brep::Face* bottom = faceNamed(rod, "bottom");
    const brep::Face* top = faceNamed(rod, "top");
    CHECK(bottom && top && faceNamed(rod, "side"));
    if (bottom && top) {
        CHECK_NEAR(bottom->surface.frame.z.z, -1.0, 1e-9);
        CHECK_NEAR(top->surface.frame.z.z, 1.0, 1e-9);
        CHECK_NEAR(top->surface.frame.origin.z, 5.0, 1e-9);
    }

    // A free-form outline: the volume is the outline's area times the
    // height, whichever way the curve runs.
    const nurbs::Curve outline = blob();
    const brep::Body prism = brep::extrude(outline, {0.0, 0.0, 4.0});
    checkSolid(prism, 0);
    double area = 0.0;  // Green's theorem on a fine polyline
    const std::vector<Vec3> ring = outline.sample(20000);
    for (std::size_t i = 0; i + 1 < ring.size(); ++i) {
        area += (ring[i].x * ring[i + 1].y - ring[i + 1].x * ring[i].y) / 2.0;
    }
    CHECK_NEAR(prism.massProperties().volume, std::abs(area) * 4.0, 1e-5);
    CHECK_NEAR(prism.massProperties().surfaceArea, 2.0 * std::abs(area) + outline.length() * 4.0,
               1e-5);
    const brep::Body other = brep::extrude(outline.reversed(), {0.0, 0.0, 4.0});
    CHECK(other.validate().ok());
    CHECK_REL(other.massProperties().volume, prism.massProperties().volume);
    // Slanted: the volume goes with the height, not the length.
    const brep::Body slanted = brep::extrude(outline, {3.0, 0.0, 4.0});
    checkSolid(slanted, 0);
    CHECK_REL(slanted.massProperties().volume, prism.massProperties().volume);

    CHECK_THROWS(brep::extrude(nurbs::line({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}), {0.0, 0.0, 1.0}));
    CHECK_THROWS(brep::extrude(outline, {0.0, 0.0, 0.0}));
    // A closed curve that is not flat leaves openings that cannot be capped.
    CHECK_THROWS(brep::extrude(nurbs::interpolate({{3.0, 0.0, 0.0},
                                                   {0.0, 3.0, 1.0},
                                                   {-3.0, 0.0, 0.0},
                                                   {0.0, -3.0, 1.0},
                                                   {3.0, 0.0, 0.0}},
                                                  3),
                               {0.0, 0.0, 4.0}));
}

TEST(spline_revolutions) {
    const Vec3 o{0.0, 0.0, 0.0};
    const Vec3 z{0.0, 0.0, 1.0};
    // Half a circle from pole to pole: a sphere of one face and one seam.
    const brep::Body ball =
        brep::revolve(nurbs::arc(o, {0.0, 0.0, -3.0}, {3.0, 0.0, 0.0}, 0.0, kPi), o, z);
    checkSolid(ball, 0);
    CHECK(ball.faces.size() == 1 && ball.edges.size() == 1 && ball.vertices.size() == 2);
    CHECK_REL(ball.massProperties().volume, 4.0 / 3.0 * kPi * 27.0);
    CHECK_REL(ball.massProperties().surfaceArea, 4.0 * kPi * 9.0);

    // A whole circle off the axis: a ring with two seams and a handle.
    const brep::Body ring =
        brep::revolve(nurbs::circle({5.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.5), o, z);
    checkSolid(ring, 1);
    CHECK(ring.faces.size() == 1 && ring.edges.size() == 2 && ring.vertices.size() == 1);
    CHECK_REL(ring.massProperties().volume, 2.0 * kPi * kPi * 5.0 * 1.5 * 1.5);

    // A line to the axis is a cone with a flat base; a line that stops short
    // of it a frustum with two.
    const brep::Body cone = brep::revolve(nurbs::line({2.0, 0.0, 0.0}, {0.0, 0.0, 4.0}), o, z);
    checkSolid(cone, 0);
    CHECK(cone.faces.size() == 2);
    CHECK_REL(cone.massProperties().volume, kPi * 4.0 * 4.0 / 3.0);
    const brep::Body frustum = brep::revolve(nurbs::line({2.0, 0.0, 0.0}, {1.0, 0.0, 4.0}), o, z);
    checkSolid(frustum, 0);
    CHECK(frustum.faces.size() == 3);
    CHECK_REL(frustum.massProperties().volume, kPi * 4.0 / 3.0 * (4.0 + 2.0 + 1.0));
    CHECK_REL(frustum.massProperties().centroid.z,
              4.0 * (4.0 + 2.0 * 2.0 + 3.0 * 1.0) / (4.0 * 7.0));

    // A free-form profile: a vase. Stacked thin frusta give its volume.
    const nurbs::Curve profile = vaseProfile();
    const brep::Body vase = brep::revolve(profile, o, z);
    checkSolid(vase, 0);
    CHECK(vase.faces.size() == 2);  // a pole at the bottom, a disc on top
    double discs = 0.0;
    const std::vector<Vec3> pts = profile.sample(20000);
    for (std::size_t i = 0; i + 1 < pts.size(); ++i) {
        const double r0 = pts[i].x, r1 = pts[i + 1].x;
        discs += kPi * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0 * (pts[i + 1].z - pts[i].z);
    }
    CHECK_NEAR(vase.massProperties().volume, discs, 1e-5);
}

TEST(spline_skins) {
    const Vec3 z{0.0, 0.0, 1.0};
    // Through equal circles the skin is a cylinder.
    const brep::Body rod = brep::skin({nurbs::circle({0.0, 0.0, 0.0}, z, 2.0),
                                       nurbs::circle({0.0, 0.0, 3.0}, z, 2.0),
                                       nurbs::circle({0.0, 0.0, 5.0}, z, 2.0)},
                                      2);
    checkSolid(rod, 0);
    CHECK_REL(rod.massProperties().volume, kPi * 4.0 * 5.0);
    CHECK(faceNamed(rod, "start") && faceNamed(rod, "end") && faceNamed(rod, "side"));

    // Two circles joined by straight lines: a frustum, exactly.
    const brep::Body frustum = brep::skin(
        {nurbs::circle({0.0, 0.0, 0.0}, z, 2.0), nurbs::circle({0.0, 0.0, 4.0}, z, 1.0)}, 1);
    checkSolid(frustum, 0);
    CHECK_REL(frustum.massProperties().volume, kPi * 4.0 / 3.0 * 7.0);

    // Different sections, off centre.
    const brep::Body vase = brep::skin({nurbs::circle({0.0, 0.0, 0.0}, z, 3.0),
                                        nurbs::circle({0.0, 0.0, 4.0}, z, 1.5),
                                        nurbs::circle({1.0, 0.0, 8.0}, z, 2.5)},
                                       2);
    checkSolid(vase, 0);
    const brep::Face* end = faceNamed(vase, "end");
    CHECK(end != nullptr);
    if (end) {
        CHECK_NEAR(end->surface.frame.origin.z, 8.0, 1e-9);
        CHECK_NEAR(end->surface.frame.z.z, 1.0, 1e-9);
    }

    CHECK_THROWS(brep::skin({nurbs::circle({0.0, 0.0, 0.0}, z, 2.0)}));
    CHECK_THROWS(brep::skin(
        {nurbs::circle({0.0, 0.0, 0.0}, z, 2.0), nurbs::line({0.0, 0.0, 4.0}, {1.0, 0.0, 4.0})}));
}

TEST(spline_sewing) {
    // A box from six flat patches, each facing whichever way it was drawn.
    const Vec3 c[8] = {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 3.0, 0.0}, {0.0, 3.0, 0.0},
                       {0.0, 0.0, 4.0}, {2.0, 0.0, 4.0}, {2.0, 3.0, 4.0}, {0.0, 3.0, 4.0}};
    const std::vector<nurbs::Surface> sides = {
        nurbs::bilinear(c[0], c[1], c[3], c[2]), nurbs::bilinear(c[4], c[5], c[7], c[6]),
        nurbs::bilinear(c[0], c[1], c[4], c[5]), nurbs::bilinear(c[3], c[2], c[7], c[6]),
        nurbs::bilinear(c[0], c[3], c[4], c[7]), nurbs::bilinear(c[1], c[2], c[5], c[6])};
    const brep::Body box = brep::sew(sides, false);
    checkSolid(box, 0);
    CHECK(box.vertices.size() == 8 && box.edges.size() == 12 && box.faces.size() == 6);
    CHECK_REL(box.massProperties().volume, 24.0);
    CHECK_REL(box.massProperties().surfaceArea, 52.0);
    int turned = 0;
    for (const brep::Face& f : box.faces) turned += f.sameSense ? 0 : 1;
    CHECK(turned > 0 && turned < 6);  // some had to be turned over

    // Five of them leave a flat opening, which is capped; without capping
    // that is an error.
    const std::vector<nurbs::Surface> five(sides.begin() + 1, sides.end());
    const brep::Body capped = brep::sew(five);
    checkSolid(capped, 0);
    CHECK(count(capped, brep::SurfaceType::Plane) == 1);
    CHECK_REL(capped.massProperties().volume, 24.0);
    CHECK_THROWS(brep::sew(five, false));
    CHECK_THROWS(brep::sew({}));

    // Sides that coincide but are parametrised differently still join: the
    // same patch refined and transposed, another with its parameters stretched.
    std::vector<nurbs::Surface> mixed = sides;
    mixed[0] = mixed[0].elevatedU().withKnotV(0.3).transposed();
    for (double& k : mixed[2].knotsU) k = 5.0 + 3.0 * k;
    const brep::Body same = brep::sew(mixed, false);
    checkSolid(same, 0);
    CHECK(same.edges.size() == 12);
    CHECK_REL(same.massProperties().volume, 24.0);

    // Two half pipes: sewn along both seams, capped at both ends by faces
    // bounded by two arcs each.
    const nurbs::Curve wall = nurbs::line({2.0, 0.0, 0.0}, {2.0, 0.0, 5.0});
    const nurbs::Surface half = nurbs::revolve(wall, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, kPi);
    const brep::Body pipe =
        brep::sew({half, half.transformed(Mat4::rotation({0.0, 0.0, 1.0}, kPi))});
    checkSolid(pipe, 0);
    CHECK(pipe.faces.size() == 4 && pipe.edges.size() == 6 && pipe.vertices.size() == 4);
    CHECK_REL(pipe.massProperties().volume, kPi * 4.0 * 5.0);

    // A cushion: two free-form sheets through the same rim, bulging apart.
    std::vector<std::vector<Vec3>> up, down;
    for (int i = 0; i <= 4; ++i) {
        up.emplace_back();
        down.emplace_back();
        for (int j = 0; j <= 4; ++j) {
            const double x = i - 2.0, y = j - 2.0;
            const double bulge = (4.0 - x * x) * (4.0 - y * y) / 16.0;
            up.back().push_back({x, y, bulge});
            down.back().push_back({x, y, -0.5 * bulge});
        }
    }
    const brep::Body cushion = brep::sew({nurbs::interpolate(up), nurbs::interpolate(down)}, false);
    checkSolid(cushion, 0);
    CHECK(cushion.faces.size() == 2 && cushion.edges.size() == 4 && cushion.vertices.size() == 4);
    CHECK(cushion.massProperties().volume > 8.0 && cushion.massProperties().volume < 16.0);

    // Whole closed surfaces sew to themselves; two apart are two shells.
    const brep::Body ball = brep::sew({nurbs::sphere({1.0, 2.0, 3.0}, 2.0)});
    checkSolid(ball, 0);
    CHECK_REL(ball.massProperties().volume, 4.0 / 3.0 * kPi * 8.0);
    CHECK_NEAR(ball.massProperties().centroid.y, 2.0, 1e-9);
    const brep::Body pair = brep::sew({nurbs::sphere({0.0, 0.0, 0.0}, 1.0),
                                       nurbs::torus({9.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 3.0, 1.0)});
    const brep::Report report = pair.validate();
    CHECK(report.ok());
    CHECK(report.shells == 2);
    CHECK(report.genus == 1);
    CHECK_REL(pair.massProperties().volume, 4.0 / 3.0 * kPi + 2.0 * kPi * kPi * 3.0);

    // Three sheets along one edge bound no solid, and a single warped sheet
    // has a rim that is not flat.
    std::vector<nurbs::Surface> fin = sides;
    fin.push_back(nurbs::bilinear(c[0], c[1], {0.0, -1.0, -1.0}, {2.0, -1.0, -1.0}));
    CHECK_THROWS(brep::sew(fin, true));
    CHECK_THROWS(brep::sew({nurbs::bilinear(c[0], c[1], c[3], {2.0, 3.0, 1.0})}, true));
}

TEST(spline_faces_from_analytic_bodies) {
    // Every curved face moved onto its exact NURBS surface: the same solid.
    const brep::Body drilled =
        brep::subtract(brep::makeBox({10.0, 10.0, 6.0}),
                       brep::makeCylinder(2.0, 10.0).translated({0.0, 0.0, -5.0}));
    const std::vector<std::pair<brep::Body, int>> cases = {
        {brep::makeCylinder(2.0, 5.0), 0},  {brep::makeSphere(3.0), 0},
        {brep::makeTorus(5.0, 1.5), 1},     {brep::makeCone(2.0, 1.0, 4.0), 0},
        {brep::makeCone(2.0, 0.0, 4.0), 0}, {drilled, 1}};
    for (const auto& entry : cases) {
        const brep::Body& body = entry.first;
        const brep::Body splines = brep::toSplines(body);
        checkSolid(splines, entry.second);
        CHECK(brep::hasSplines(splines));
        CHECK(splines.faces.size() == body.faces.size());
        CHECK(count(splines, brep::SurfaceType::Plane) == count(body, brep::SurfaceType::Plane));
        CHECK(count(splines, brep::SurfaceType::Spline) + count(splines, brep::SurfaceType::Plane) ==
              static_cast<int>(splines.faces.size()));
        const MassProperties a = body.massProperties();
        const MassProperties b = splines.massProperties();
        CHECK_REL(b.volume, a.volume);
        CHECK_REL(b.surfaceArea, a.surfaceArea);
        CHECK_NEAR((b.centroid - a.centroid).length(), 0.0, 1e-9);
        CHECK_NEAR(b.inertia.xx, a.inertia.xx, 1e-7);
        CHECK_NEAR(b.inertia.yy, a.inertia.yy, 1e-7);
        CHECK_NEAR(b.inertia.zz, a.inertia.zz, 1e-7);
        CHECK_NEAR(b.inertia.xy, a.inertia.xy, 1e-7);
        CHECK_NEAR(b.inertia.xz, a.inertia.xz, 1e-7);
        CHECK_NEAR(b.inertia.yz, a.inertia.yz, 1e-7);
    }
    CHECK(!brep::hasSplines(brep::makeBox({1.0, 1.0, 1.0})));
    CHECK(!brep::hasSplines(brep::toSplines(brep::makeBox({1.0, 1.0, 1.0}))));
}

TEST(spline_bodies_move_and_refuse) {
    const brep::Body prism = brep::extrude(blob(), {0.0, 0.0, 4.0});
    const MassProperties before = prism.massProperties();

    // Rigid motions carry the surfaces and curves along.
    const Mat4 move = Mat4::translation({5.0, -2.0, 1.0}) * Mat4::rotation({1.0, 2.0, 3.0}, 0.7);
    const brep::Body moved = prism.transformed(move);
    CHECK(moved.validate().ok());
    CHECK_REL(moved.massProperties().volume, before.volume);
    CHECK_REL(moved.massProperties().surfaceArea, before.surfaceArea);
    CHECK_NEAR((moved.massProperties().centroid - move.transformPoint(before.centroid)).length(),
               0.0, 1e-9);
    CHECK(inspect(moved.tessellate(24).triangulate()).isSolid());
    CHECK_THROWS(prism.transformed(Mat4::scaling({2.0, 1.0, 1.0})));

    // Sharp edges are found on spline bodies too: both rims, not the seam.
    CHECK(brep::sharpEdges(prism).size() == 2);
    CHECK(brep::sharpEdges(brep::sew({nurbs::sphere({0.0, 0.0, 0.0}, 1.0)})).empty());

    // What works on analytic surfaces only says so.
    const brep::Body box = brep::makeBox({2.0, 2.0, 2.0});
    CHECK_THROWS(brep::unite(prism, box));
    CHECK_THROWS(brep::subtract(box, prism));
    CHECK_THROWS(brep::intersect(prism, prism));
    CHECK_THROWS(brep::chamfer(prism, {0}, 0.1));
    CHECK_THROWS(brep::fillet(prism, {0}, 0.1));
    CHECK_THROWS(brep::offset(prism, 0.1));

    // A spline face that lost its surface, or a vertex off its curves, is
    // reported; a face whose edges leave the sides of its surface is refused.
    brep::Body broken = prism;
    for (brep::Face& f : broken.faces) f.surface.spline.reset();
    CHECK(!broken.validate().ok());
    brep::Body shifted = prism;
    shifted.vertices[0] = shifted.vertices[0] + Vec3{0.0, 0.0, 0.5};
    CHECK(!shifted.validate().ok());
    brep::Body trimmed = prism;
    for (brep::Edge& e : trimmed.edges) {
        if (e.spline) {
            e.spline = std::make_shared<nurbs::Curve>(
                e.spline->transformed(Mat4::translation({0.0, 0.0, 0.3})));
        }
    }
    CHECK_THROWS(trimmed.deriveDomains());
}

TEST(spline_step_files) {
    const brep::Body vase = brep::revolve(vaseProfile(), {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
    const std::string text = brep::stepText({vase});
    CHECK(text.find("MANIFOLD_SOLID_BREP") != std::string::npos);
    CHECK(text.find("ADVANCED_FACE") != std::string::npos);
    CHECK(text.find("B_SPLINE_SURFACE_WITH_KNOTS") != std::string::npos);
    CHECK(text.find("RATIONAL_B_SPLINE_SURFACE") != std::string::npos);
    CHECK(text.find("B_SPLINE_CURVE_WITH_KNOTS") != std::string::npos);

    // What is read is what was written (the file rounds 1e-16 to nothing).
    const brep::Body once = brep::parseStep(text).at(0);
    CHECK(once.faces.size() == vase.faces.size());
    for (std::size_t f = 0; f < once.faces.size() && f < vase.faces.size(); ++f) {
        CHECK(once.faces[f].sameSense == vase.faces[f].sameSense);
        CHECK(once.faces[f].name == vase.faces[f].name);
        if (vase.faces[f].surface.type != brep::SurfaceType::Spline) continue;
        CHECK(once.faces[f].surface.type == brep::SurfaceType::Spline);
        if (once.faces[f].surface.type != brep::SurfaceType::Spline) continue;
        const nurbs::Surface& a = *vase.faces[f].surface.spline;
        const nurbs::Surface& b = *once.faces[f].surface.spline;
        CHECK(a.knotsU == b.knotsU && a.knotsV == b.knotsV && a.weights == b.weights);
        CHECK(a.points.size() == b.points.size());
        for (std::size_t i = 0; i < a.points.size() && i < b.points.size(); ++i) {
            CHECK((a.points[i] - b.points[i]).length() < 1e-14);
        }
    }

    // The free-form reader sees the same surfaces and curves in a solid file.
    const nurbs::Geometry loose = nurbs::parseStep(text);
    CHECK(loose.surfaces.size() == 1);
    CHECK(loose.curves.size() == vase.edges.size());

    // The surface of a spline face and the curve of a spline edge convert
    // back like any other.
    for (std::size_t f = 0; f < vase.faces.size(); ++f) {
        if (vase.faces[f].surface.type != brep::SurfaceType::Spline) continue;
        const nurbs::Surface patch = nurbs::fromFace(vase, static_cast<int>(f));
        CHECK_REL(patch.area() + kPi * 4.0, vase.massProperties().surfaceArea);
    }
    for (std::size_t e = 0; e < vase.edges.size(); ++e) {
        const nurbs::Curve curve = nurbs::fromEdge(vase, static_cast<int>(e));
        const Vec3& start = vase.vertices[static_cast<std::size_t>(vase.edges[e].start)];
        CHECK((curve.at(curve.first()) - start).length() < 1e-9);
    }
}

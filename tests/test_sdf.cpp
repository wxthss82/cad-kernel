// Signed distance fields, the mesher, mesh inspection and rendering.

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include "cad/cad.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

sdf::MeshOptions atResolution(int resolution) {
    sdf::MeshOptions options;
    options.resolution = resolution;
    return options;
}

double meshedVolume(const sdf::Field& field, int resolution) {
    return massProperties(sdf::mesh(field, atResolution(resolution))).volume;
}

TEST(sdf_primitive_distances) {
    const sdf::Field s = sdf::sphere(2.0);
    CHECK_NEAR(s({0, 0, 0}), -2.0, 1e-12);
    CHECK_NEAR(s({5, 0, 0}), 3.0, 1e-12);

    const sdf::Field b = sdf::box({2, 4, 6});
    CHECK_NEAR(b({0, 0, 0}), -1.0, 1e-12);
    CHECK_NEAR(b({3, 0, 0}), 2.0, 1e-12);
    CHECK_NEAR(b({4, 6, 3}), 5.0, 1e-12);  // from the corner (1, 2, 3)

    const sdf::Field c = sdf::cylinder(1.0, 4.0);  // stands on z = 0
    CHECK_NEAR(c({0, 0, 2}), -1.0, 1e-12);
    CHECK_NEAR(c({3, 0, 2}), 2.0, 1e-12);
    CHECK_NEAR(c({0, 0, -1}), 1.0, 1e-12);
    CHECK_NEAR(c({0, 0, 5.5}), 1.5, 1e-12);

    const sdf::Field t = sdf::torus(3.0, 1.0);
    CHECK_NEAR(t({3, 0, 0}), -1.0, 1e-12);
    CHECK_NEAR(t({0, 0, 0}), 2.0, 1e-12);

    const sdf::Field cap = sdf::capsule({0, 0, 0}, {0, 0, 4}, 1.0);
    CHECK_NEAR(cap({0, 0, 6}), 1.0, 1e-12);
    CHECK_NEAR(cap({2, 0, 2}), 1.0, 1e-12);

    // A cone with equal radii is a cylinder.
    const sdf::Field k = sdf::cone(1.0, 1.0, 4.0);
    CHECK_NEAR(k({3, 0, 2}), 2.0, 1e-12);
    CHECK_NEAR(k({0, 0, 2}), -1.0, 1e-12);

    const sdf::Field h = sdf::halfSpace({0, 0, 2}, 2.0);  // z <= 1
    CHECK_NEAR(h({7, 7, 0}), -1.0, 1e-12);
    CHECK(!h.bounded());

    CHECK_THROWS(sdf::sphere(0.0));
    CHECK_THROWS(sdf::box({1, -1, 1}));
    CHECK_THROWS(sdf::roundedBox({2, 2, 2}, 1.5));
    CHECK_THROWS(sdf::torus(1.0, 2.0));
}

TEST(sdf_operators) {
    const sdf::Field a = sdf::sphere(1.0);
    const sdf::Field b = sdf::sphere(1.0).translated({1.5, 0, 0});
    CHECK_NEAR((a | b)({1.5, 0, 0}), -1.0, 1e-12);
    CHECK_NEAR((a & b)({0.75, 0, 0}), -0.25, 1e-12);
    CHECK((a - b)({1.0, 0, 0}) > 0.0);
    CHECK((a - b)({-0.5, 0, 0}) < 0.0);

    // A smooth union adds material in the crease and nowhere else.
    const sdf::Field blended = sdf::smoothUnite(a, b, 0.5);
    CHECK(blended({0.75, 0.7, 0}) < (a | b)({0.75, 0.7, 0}));
    CHECK_NEAR(blended({-1, 0, 0}), 0.0, 1e-12);

    CHECK_NEAR(a.offset(0.5)({2, 0, 0}), 0.5, 1e-12);
    CHECK_NEAR(a.scaled(3.0)({4, 0, 0}), 1.0, 1e-12);
    CHECK_NEAR(a.translated({0, 0, 5})({0, 0, 5}), -1.0, 1e-12);
    CHECK_NEAR(sdf::box({2, 2, 8}).rotated({0, 1, 0}, radians(90.0))({4, 0, 0}), 0.0, 1e-12);
    CHECK_NEAR(b.mirrored({1, 0, 0})({-1.5, 0, 0}), -1.0, 1e-12);

    // A shell is solid only within `thickness` of the surface.
    const sdf::Field hollow = sdf::sphere(2.0).shell(0.5);
    CHECK(hollow({0, 0, 0}) > 0.0);
    CHECK(hollow({1.75, 0, 0}) < 0.0);
    CHECK(hollow({2.5, 0, 0}) > 0.0);

    // Bounds follow the operators.
    CHECK_NEAR((a | b).bounds().max.x, 2.5, 1e-12);
    CHECK_NEAR((a & b).bounds().min.x, 0.5, 1e-12);
    CHECK(!(a & sdf::sphere(1.0).translated({5, 0, 0})).bounds().valid);
    CHECK((sdf::halfSpace({0, 0, 1}) & a).bounded());
    CHECK(!sdf::halfSpace({0, 0, 1}).rotated({1, 0, 0}, 1.0).bounded());
}

TEST(sdf_profiles) {
    const std::vector<Vec2> l = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    const sdf::Field e = sdf::extrude(l, 2.0);
    CHECK(e({0.5, 2.0, 1.0}) < 0.0);
    CHECK(e({2.0, 2.0, 1.0}) > 0.0);  // in the notch of the L
    CHECK_NEAR(e({2.0, 2.0, 1.0}), 1.0, 1e-12);
    CHECK_NEAR(e({0.5, 0.5, 3.0}), 1.0, 1e-12);
    // Winding does not matter.
    const std::vector<Vec2> reversed(l.rbegin(), l.rend());
    CHECK_NEAR(sdf::extrude(reversed, 2.0)({2.0, 2.0, 1.0}), 1.0, 1e-12);

    const sdf::Field washer = sdf::revolve({{1, 0}, {2, 0}, {2, 1}, {1, 1}});
    CHECK(washer({1.5, 0, 0.5}) < 0.0);
    CHECK(washer({0, -1.5, 0.5}) < 0.0);
    CHECK_NEAR(washer({0, 0, 0.5}), 1.0, 1e-12);

    // The axis of a revolved profile is interior, not a surface: on the axis
    // of a cone the nearest surface is the base, and a shell of it has no
    // wall down the middle.
    const sdf::Field solidCone = sdf::revolve({{0, 0}, {2, 0}, {0, 3}});
    CHECK_NEAR(solidCone({0, 0, 1}), -1.0, 1e-12);
    CHECK_NEAR(solidCone({0, 0, 4}), 1.0, 1e-12);
    CHECK(solidCone.shell(0.2)({0, 0, 1}) > 0.0);

    CHECK_THROWS(sdf::extrude({{0, 0}, {1, 0}}, 1.0));
    CHECK_THROWS(sdf::revolve({{-1, 0}, {2, 0}, {2, 1}}));
}

TEST(mesher_sphere_converges) {
    const sdf::Field s = sdf::sphere(1.0);
    const double exact = 4.0 / 3.0 * kPi;
    double previous = 1.0;
    for (const int resolution : {12, 24, 48, 96}) {
        const TriMesh mesh = sdf::mesh(s, atResolution(resolution));
        const MeshReport report = inspect(mesh);
        CHECK(report.isSolid());
        CHECK(mesh.isWatertight());
        CHECK(report.components == 1);
        CHECK(report.eulerCharacteristic == 2);
        CHECK(report.genus == 0);
        // The error must shrink at every refinement, not merely be small.
        const double error = std::abs(massProperties(mesh).volume - exact) / exact;
        CHECK(error < previous / 2.0);
        previous = error;
    }
    CHECK(previous < 5e-4);
    const MassProperties mp = massProperties(sdf::mesh(s, atResolution(64)));
    CHECK_NEAR(mp.surfaceArea, 4.0 * kPi, 0.01 * 4.0 * kPi);
    CHECK_NEAR(mp.centroid.length(), 0.0, 1e-3);
}

TEST(mesher_topology) {
    const MeshReport torus = inspect(sdf::mesh(sdf::torus(3.0, 1.0), atResolution(48)));
    CHECK(torus.isSolid());
    CHECK(torus.genus == 1);
    CHECK(torus.eulerCharacteristic == 0);

    const sdf::Field two = sdf::sphere(1.0) | sdf::sphere(1.0).translated({4, 0, 0});
    const MeshReport pair = inspect(sdf::mesh(two, atResolution(48)));
    CHECK(pair.isSolid());
    CHECK(pair.components == 2);
    CHECK(pair.eulerCharacteristic == 4);
    CHECK(pair.genus == 0);

    // A hollow sphere has an outer and an inner surface.
    const MeshReport hollow = inspect(sdf::mesh(sdf::sphere(2.0).shell(0.5), atResolution(48)));
    CHECK(hollow.isSolid());
    CHECK(hollow.components == 2);

    // A plate with two through holes has two handles.
    const sdf::Field plate =
        sdf::box({8, 4, 1}) - sdf::cylinder(1.0, 4.0).translated({-2, 0, -2}) -
        sdf::cylinder(1.0, 4.0).translated({2, 0, -2});
    const MeshReport drilled = inspect(sdf::mesh(plate, atResolution(64)));
    CHECK(drilled.isSolid());
    CHECK(drilled.genus == 2);
}

TEST(mesher_grid_aligned_shapes) {
    // Surfaces that land exactly on grid samples are the classic way to
    // break a marching mesher, and also what people type first.
    for (const double cell : {0.5, 0.25, 0.125}) {
        sdf::MeshOptions options;
        options.cellSize = cell;
        const TriMesh mesh = sdf::mesh(sdf::box({2, 2, 2}), options);
        const MeshReport report = inspect(mesh);
        CHECK(report.isSolid());
        CHECK(report.genus == 0);
        const double volume = massProperties(mesh).volume;
        CHECK(volume > 0.0 && volume <= 8.0 + 1e-9);
        CHECK_NEAR(volume, 8.0, 8.0 * 1.5 * cell);  // edges are chamfered by up to a cell
    }
    sdf::MeshOptions options;
    options.cellSize = 0.25;
    const sdf::Field touching = sdf::sphere(1.0) | sdf::sphere(1.0).translated({2, 0, 0});
    CHECK(inspect(sdf::mesh(touching, options)).isSolid());
    CHECK(inspect(sdf::mesh(sdf::cylinder(1.0, 2.0), options)).isSolid());
}

TEST(mesher_volumes) {
    CHECK_NEAR(meshedVolume(sdf::box({2, 3, 4}), 96), 24.0, 0.01 * 24.0);
    CHECK_NEAR(meshedVolume(sdf::cylinder(1.5, 4.0), 96), kPi * 2.25 * 4.0, 0.01 * kPi * 9.0);
    CHECK_NEAR(meshedVolume(sdf::cone(2.0, 0.0, 3.0), 96), kPi * 4.0, 0.015 * kPi * 4.0);
    CHECK_NEAR(meshedVolume(sdf::torus(3.0, 1.0), 96), 6.0 * kPi * kPi, 0.005 * 6.0 * kPi * kPi);

    const std::vector<Vec2> l = {{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    CHECK_NEAR(meshedVolume(sdf::extrude(l, 2.0), 96), 10.0, 0.02 * 10.0);
    CHECK_NEAR(meshedVolume(sdf::revolve({{1, 0}, {2, 0}, {2, 1}, {1, 1}}), 96), 3.0 * kPi,
               0.02 * 3.0 * kPi);

    // Offsetting a sphere is a bigger sphere; a shell is the difference of two.
    const double r3 = 4.0 / 3.0 * kPi;
    CHECK_NEAR(meshedVolume(sdf::sphere(1.0).offset(0.5), 64), r3 * 3.375, 0.005 * r3 * 3.375);
    CHECK_NEAR(meshedVolume(sdf::sphere(2.0).shell(0.5), 96), r3 * (8.0 - 3.375),
               0.005 * r3 * 4.625);

    // Inclusion-exclusion holds for the meshed booleans too.
    const sdf::Field a = sdf::sphere(1.0);
    const sdf::Field b = sdf::box({1.5, 1.5, 1.5}).translated({0.4, 0.3, 0.2});
    const double sum = meshedVolume(a, 96) + meshedVolume(b, 96);
    CHECK_NEAR(meshedVolume(a | b, 96) + meshedVolume(a & b, 96), sum, 0.01 * sum);
    // A fillet only adds material.
    CHECK(meshedVolume(sdf::smoothUnite(a, b, 0.4), 96) > meshedVolume(a | b, 96));
}

TEST(mesher_refusals) {
    CHECK_THROWS(sdf::mesh(sdf::halfSpace({0, 0, 1})));
    sdf::MeshOptions tooFine;
    tooFine.cellSize = 1e-4;
    CHECK_THROWS(sdf::mesh(sdf::sphere(1.0), tooFine));
    CHECK_THROWS(sdf::mesh(sdf::sphere(1.0), atResolution(1)));
    // An empty intersection is an empty mesh, not an error.
    const sdf::Field nothing = sdf::sphere(1.0) & sdf::sphere(1.0).translated({5, 0, 0});
    CHECK(sdf::mesh(nothing).triangles.empty());
    CHECK(!inspect(sdf::mesh(nothing)).isSolid());
}

TEST(mesh_inspection_finds_defects) {
    TriMesh mesh = makeBox({1, 1, 1}).triangulate();
    CHECK(inspect(mesh).isSolid());
    CHECK(inspect(mesh).vertices == 8);
    CHECK(inspect(mesh).edges == 18);
    CHECK(inspect(mesh).genus == 0);

    TriMesh flipped = mesh;
    std::swap(flipped.triangles[0][1], flipped.triangles[0][2]);
    CHECK(inspect(flipped).inconsistentEdges == 3);
    CHECK(!inspect(flipped).isSolid());
    CHECK(inspect(flipped).genus == -1);

    TriMesh open = mesh;
    open.triangles.pop_back();
    CHECK(inspect(open).boundaryEdges == 3);
    CHECK(!inspect(open).isSolid());

    TriMesh doubled = mesh;
    doubled.triangles.push_back(doubled.triangles[0]);
    CHECK(inspect(doubled).nonManifoldEdges == 3);
}

TEST(sdf_meets_polygon_kernel) {
    // A meshed field is an ordinary solid: cut it, and the pieces add up.
    // The cut plane is tried on and off the sampling grid.
    for (const int resolution : {12, 16, 32, 48}) {
        const Solid ball = toSolid(sdf::mesh(sdf::sphere(1.0), atResolution(resolution)));
        const double whole = ball.volume();
        for (const double height : {0.1, 0.0, 0.25}) {
            const Solid lower = ball.cut({0, 0, 1}, height);
            const Solid upper = ball.cut({0, 0, -1}, -height);
            CHECK_NEAR(lower.volume() + upper.volume(), whole, 1e-9);
            CHECK(inspect(lower.triangulate()).isSolid());
            CHECK(inspect(upper.triangulate()).isSolid());
            CHECK_NEAR(lower.bounds().max.z, height, 1e-9);
        }
    }

    // A section through a hollow part has a hole in it.
    const Solid hollow = toSolid(sdf::mesh(sdf::sphere(2.0).shell(0.5), atResolution(48)));
    const Solid bowl = hollow.cut({0, 0, 1}, 0.0);
    const MeshReport report = inspect(bowl.triangulate());
    CHECK(report.isSolid());
    CHECK(report.components == 1);
    CHECK(report.genus == 0);
    CHECK_NEAR(bowl.volume(), hollow.volume() / 2.0, 1e-6);
    // Cap area: the ring between radius 1.5 and 2.
    const double ring = kPi * (4.0 - 2.25);
    CHECK_NEAR(bowl.surfaceArea() - hollow.surfaceArea() / 2.0, ring, 0.01 * ring);

    // Small meshes still go through the BSP booleans.
    const Solid coarse = toSolid(sdf::mesh(sdf::sphere(1.0), atResolution(8)));
    CHECK_NEAR((coarse & makeBox({4, 4, 4}, {2, 0, 0})).volume(), coarse.volume() / 2.0,
               0.01 * coarse.volume());
}

TEST(render_and_png) {
    namespace fs = std::filesystem;
    RenderOptions options;
    options.width = 64;
    options.height = 48;
    options.samples = 1;
    const Image image = render(sdf::sphere(1.0), options);
    CHECK(image.rgb.size() == 64u * 48u * 3u);

    const auto pixel = [&](int x, int y) { return &image.rgb[static_cast<std::size_t>(y * 64 + x) * 3]; };
    // The corner is background (bluish, light); the centre is the lit model.
    CHECK(pixel(0, 0)[2] > pixel(0, 0)[0]);
    CHECK(pixel(32, 24)[0] != pixel(0, 0)[0]);
    // Lit from the upper left: that side of the ball is brighter.
    CHECK(pixel(27, 19)[1] > pixel(37, 29)[1]);
    // Rendering is deterministic, threads or not.
    CHECK(render(sdf::sphere(1.0), options).rgb == image.rgb);

    const fs::path file = fs::temp_directory_path() / "cad_kernel_render.png";
    writePng(image, file.string());
    std::ifstream in(file, std::ios::binary);
    const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::size_t raw = (64u * 3u + 1u) * 48u;
    CHECK(bytes.size() == 8 + 25 + (12 + 2 + 5 + raw + 4) + 12);
    CHECK(bytes.compare(0, 8, "\x89PNG\r\n\x1a\n") == 0);
    CHECK(bytes.compare(bytes.size() - 8, 4, "IEND") == 0);
    fs::remove(file);

    CHECK_THROWS(render(sdf::halfSpace({0, 0, 1}), options));
    Image bad;
    bad.width = 2;
    bad.height = 2;
    CHECK_THROWS(writePng(bad, file.string()));
}

}  // namespace

// Builds a few sample parts and writes them to an output directory.
//
//   cad_demo [output-dir]     (default: ./out)

#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include "cad/cad.hpp"

using namespace cad;

namespace {

void report(const std::string& name, const Solid& solid, const std::string& file) {
    const MassProperties mp = solid.massProperties();
    const AABB box = solid.bounds();
    const Vec3 size = box.size();
    std::printf("%-12s volume %10.4f  area %10.4f  size %.2f x %.2f x %.2f  polygons %5zu  %s  -> %s\n",
                name.c_str(), mp.volume, mp.surfaceArea, size.x, size.y, size.z,
                solid.polygons().size(),
                solid.triangulate().isWatertight() ? "watertight" : "OPEN MESH", file.c_str());
}

// The classic CSG sample: a rounded cube with three orthogonal bores.
Solid makeCsgClassic() {
    const Solid body = makeBox({2.0, 2.0, 2.0}) & makeSphere(1.35, 48, 24);
    const Solid boreZ = makeCylinder(0.7, 3.0, 48).translated({0.0, 0.0, -1.5});
    const Solid boreX = boreZ.rotated({0.0, 1.0, 0.0}, radians(90.0));
    const Solid boreY = boreZ.rotated({1.0, 0.0, 0.0}, radians(90.0));
    return body - (boreZ | boreX | boreY);
}

// A pipe flange: disc + hub, centre bore, six bolt holes.
Solid makeFlange() {
    Solid flange = makeCylinder(40.0, 8.0, 64) | makeCylinder(18.0, 30.0, 48);
    flange = flange - makeCylinder(12.0, 40.0, 48).translated({0.0, 0.0, -5.0});
    const Solid hole = makeCylinder(4.0, 20.0, 24).translated({30.0, 0.0, -5.0});
    return flange - circularPattern(hole, {0.0, 0.0, 1.0}, 6);
}

// A hexagonal column with a square bore, twisted 120 degrees and tapered.
Solid makeTwistedColumn() {
    std::vector<Vec2> hexagon;
    for (int i = 0; i < 6; ++i) {
        hexagon.push_back({20.0 * std::cos(radians(60.0 * i)), 20.0 * std::sin(radians(60.0 * i))});
    }
    ExtrudeOptions options;
    options.twist = radians(120.0);
    options.scale = 0.6;
    options.slices = 40;
    options.holes = {{{-6, -6}, {6, -6}, {6, 6}, {-6, 6}}};
    return extrude(hexagon, 80.0, options);
}

// Three quarters of a pulley, showing a partial revolve and its section.
Solid makePulleySection() {
    const std::vector<Vec2> profile = {{5, 0},   {30, 0},  {30, 3},  {24, 7},
                                       {30, 11}, {30, 14}, {5, 14}};
    return revolve(profile, 72, radians(270.0));
}

// An L-shaped bracket extruded from a concave profile, with mounting holes.
Solid makeBracket() {
    const std::vector<Vec2> profile = {{0, 0}, {60, 0}, {60, 8}, {8, 8}, {8, 50}, {0, 50}};
    const Solid bracket = extrude(profile, 30.0);
    // Hole through the horizontal leg (axis along Y).
    const Solid holeY = makeCylinder(4.0, 20.0, 24)
                            .rotated({1.0, 0.0, 0.0}, radians(-90.0))
                            .translated({40.0, -5.0, 15.0});
    // Hole through the vertical leg (axis along X).
    const Solid holeX = makeCylinder(4.0, 20.0, 24)
                            .rotated({0.0, 1.0, 0.0}, radians(90.0))
                            .translated({-5.0, 32.0, 15.0});
    return bracket - holeY - holeX;
}

// A V-belt pulley revolved from its half cross-section (radius, z).
Solid makePulley() {
    const std::vector<Vec2> profile = {{5, 0},   {30, 0},  {30, 3},  {24, 7},
                                       {30, 11}, {30, 14}, {5, 14}};
    return revolve(profile, 72);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const std::filesystem::path outDir = argc > 1 ? argv[1] : "out";
        std::filesystem::create_directories(outDir);

        const auto path = [&](const char* file) { return (outDir / file).string(); };

        const Solid classic = makeCsgClassic();
        writeStlBinary(classic.triangulate(), path("csg_classic.stl"));
        report("csg_classic", classic, path("csg_classic.stl"));

        const Solid flange = makeFlange();
        writeStlBinary(flange.triangulate(), path("flange.stl"));
        report("flange", flange, path("flange.stl"));

        const Solid bracket = makeBracket();
        writeObj(bracket.triangulate(), path("bracket.obj"));
        report("bracket", bracket, path("bracket.obj"));

        const Solid pulley = makePulley();
        writeStlAscii(pulley.triangulate(), path("pulley.stl"), "pulley");
        report("pulley", pulley, path("pulley.stl"));

        const Solid column = makeTwistedColumn();
        writeStlBinary(column.triangulate(), path("twisted_column.stl"));
        report("twisted", column, path("twisted_column.stl"));

        const Solid section = makePulleySection();
        writeStlBinary(section.triangulate(), path("pulley_section.stl"));
        report("section", section, path("pulley_section.stl"));

        // Read a part back, cut it in half and report its inertia.
        const Solid half = readStl(path("flange.stl")).cut({1.0, 0.0, 0.0}, 0.0);
        writeStlBinary(half.triangulate(), path("flange_half.stl"));
        report("flange_half", half, path("flange_half.stl"));
        const Inertia inertia = flange.massProperties().inertia;
        std::printf("\nflange inertia about its centroid (unit density): "
                    "Ixx %.1f  Iyy %.1f  Izz %.1f\n",
                    inertia.xx, inertia.yy, inertia.zz);

        // The pulley again as exact geometry: cones, cylinders and planes
        // instead of facets, written as STEP for other CAD systems.
        const brep::Body exactPulley = brep::revolve(
            {{5, 0}, {30, 0}, {30, 3}, {24, 7}, {30, 11}, {30, 14}, {5, 14}});
        const brep::Body plate = brep::extrude(
            {{0, 0}, {60, 0}, {60, 40}, {0, 40}}, 6.0,
            {{{8, 8}, {20, 8}, {20, 20}, {8, 20}}, {{40, 20}, {52, 20}, {52, 32}, {40, 32}}});
        brep::writeStep({exactPulley, plate}, path("parts.step"));
        const brep::Report topology = exactPulley.validate();
        std::printf("\nB-Rep pulley: %zu faces, %zu edges, %zu vertices, genus %d, %s\n",
                    topology.faces, topology.edges, topology.vertices, topology.genus,
                    topology.ok() ? "valid" : "INVALID");
        std::printf("  exact volume %.6f, as 72-sided polygons %.6f  -> %s\n",
                    exactPulley.massProperties().volume, pulley.volume(),
                    path("parts.step").c_str());

        // The flange once more, built from exact solids with booleans: a
        // disc and a hub, bored through, with six bolt holes.
        brep::Body exactFlange =
            brep::makeCylinder(40.0, 8.0) | brep::makeCylinder(18.0, 30.0);
        exactFlange = exactFlange - brep::makeCylinder(12.0, 40.0).translated({0.0, 0.0, -5.0});
        const brep::Body bolt = brep::makeCylinder(4.0, 20.0).translated({30.0, 0.0, -5.0});
        for (int k = 0; k < 6; ++k) {
            exactFlange = exactFlange - bolt.rotated({0.0, 0.0, 1.0}, radians(60.0 * k));
        }
        exactFlange.name = "flange";
        brep::writeStep({exactFlange}, path("flange.step"));
        const brep::Report flangeTopology = exactFlange.validate();
        std::printf("\nB-Rep flange by booleans: %zu faces, %zu edges, %zu vertices, genus %d, %s\n",
                    flangeTopology.faces, flangeTopology.edges, flangeTopology.vertices,
                    flangeTopology.genus, flangeTopology.ok() ? "valid" : "INVALID");
        std::printf("  exact volume %.6f, closed form %.6f  -> %s\n",
                    exactFlange.massProperties().volume,
                    kPi * (1600.0 * 8.0 + 324.0 * 22.0 - 144.0 * 30.0 - 6.0 * 16.0 * 8.0),
                    path("flange.step").c_str());

        // Finishing touches, still exact: a fillet where the hub meets the
        // disc (a torus), chamfers around the rim and the top of the hub
        // (cones), and a mounting block with every edge and corner rounded
        // (cylinders and pieces of spheres).
        // Circles are picked out by their radius and height.
        const auto circles = [](const brep::Body& body, double radius, double z) {
            std::vector<int> found;
            for (const int e : brep::sharpEdges(body)) {
                const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
                if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - radius) < 1e-6 &&
                    std::abs(edge.frame.origin.z - z) < 1e-6) {
                    found.push_back(e);
                }
            }
            return found;
        };
        brep::Body finished = brep::fillet(exactFlange, circles(exactFlange, 18.0, 8.0), 4.0);
        std::vector<int> finishedRims;
        for (const auto& [radius, z] : {std::pair{40.0, 0.0}, {40.0, 8.0}, {18.0, 30.0}}) {
            for (const int e : circles(finished, radius, z)) finishedRims.push_back(e);
        }
        finished = brep::chamfer(finished, finishedRims, 1.0);
        const brep::Body block = brep::makeBox({50.0, 30.0, 20.0}, {90.0, 0.0, 10.0});
        const brep::Body softBlock = brep::fillet(block, brep::sharpEdges(block), 3.0);
        brep::writeStep({finished, softBlock}, path("blended.step"));
        const brep::Report softTopology = softBlock.validate();
        std::printf("\nB-Rep fillets and chamfers: flange %.6f -> %.6f after 1 fillet and %zu "
                    "chamfers\n",
                    exactFlange.massProperties().volume, finished.massProperties().volume,
                    finishedRims.size());
        std::printf("  rounded block: %zu faces, %zu edges, %zu vertices, %s, volume %.6f  -> %s\n",
                    softTopology.faces, softTopology.edges, softTopology.vertices,
                    softTopology.ok() ? "valid" : "INVALID", softBlock.massProperties().volume,
                    path("blended.step").c_str());

        // A moulded tray: a block with rounded upright corners, its walls
        // drafted 4 degrees so that it leaves the mould, hollowed out from
        // the top to a wall of 2. The rounded corners become cones.
        const Vec3 up{0.0, 0.0, 1.0};
        const brep::Body trayBlock = brep::makeBox({60.0, 40.0, 20.0}, {0.0, 0.0, 10.0});
        std::vector<int> uprights;
        for (const int e : brep::sharpEdges(trayBlock)) {
            const brep::Edge& edge = trayBlock.edges[static_cast<std::size_t>(e)];
            const Vec3 d = trayBlock.vertices[static_cast<std::size_t>(edge.end)] -
                           trayBlock.vertices[static_cast<std::size_t>(edge.start)];
            if (std::abs(d.z) > 0.999 * d.length()) uprights.push_back(e);
        }
        const brep::Body trayRounded = brep::fillet(trayBlock, uprights, 6.0);
        const brep::Body trayDrafted = brep::draft(
            trayRounded, brep::facesAlong(trayRounded, up), -up, {0.0, 0.0, 0.0}, radians(4.0));
        const brep::Body tray = brep::shell(trayDrafted, brep::facesFacing(trayDrafted, up), 2.0);
        brep::writeStep({tray}, path("moulded.step"));
        const brep::Report trayTopology = tray.validate();
        std::printf("\nB-Rep draft and shell: tray of %zu faces, %s; solid block %.3f, drafted "
                    "%.3f, shelled %.3f  -> %s\n",
                    trayTopology.faces, trayTopology.ok() ? "valid" : "INVALID",
                    trayRounded.massProperties().volume, trayDrafted.massProperties().volume,
                    tray.massProperties().volume, path("moulded.step").c_str());

        // Sweeps and lofts: a pipe run with bends in two planes, hollowed out
        // through both ends, a bent rail of square section, and a hopper
        // lofted from a rectangle down to a small square.
        const brep::Path run = brep::Path({0.0, 0.0, 0.0}, up)
                                   .line(30.0)
                                   .arc(15.0, radians(90.0), {1.0, 0.0, 0.0})
                                   .line(25.0)
                                   .arc(15.0, radians(90.0), {0.0, 1.0, 0.0})
                                   .line(20.0);
        const brep::Body rod = brep::sweepCircle(5.0, run);
        std::vector<int> pipeEnds = brep::facesNamed(rod, "start");
        for (const int f : brep::facesNamed(rod, "end")) pipeEnds.push_back(f);
        const brep::Body pipe = brep::shell(rod, pipeEnds, 1.0);
        const brep::Body rail =
            brep::sweep({{-3.0, -3.0}, {3.0, -3.0}, {3.0, 3.0}, {-3.0, 3.0}},
                        brep::Path({40.0, 0.0, 0.0}, up, {1.0, 0.0, 0.0})
                            .line(20.0)
                            .arc(12.0, radians(60.0), {1.0, 0.0, 0.0})
                            .arc(12.0, radians(60.0), {-1.0, 0.0, 0.0})
                            .line(20.0));
        const brep::Body hopperBlock = brep::loft(
            {brep::Section::polygon({{-5.0, -5.0}, {5.0, -5.0}, {5.0, 5.0}, {-5.0, 5.0}}, 0.0),
             brep::Section::polygon({{-20.0, -12.0}, {20.0, -12.0}, {20.0, 12.0}, {-20.0, 12.0}},
                                    25.0)});
        const brep::Body hopper =
            brep::shell(hopperBlock, brep::facesNamed(hopperBlock, "end"), 1.5)
                .translated({0.0, -50.0, 0.0});
        brep::writeStep({pipe, rail, hopper}, path("swept.step"));
        std::printf("\nB-Rep sweeps and loft: pipe %s, %zu faces, volume %.3f (wall area %.3f x "
                    "path %.3f = %.3f); rail %s, volume %.3f; hopper %s, %zu faces, volume %.3f  "
                    "-> %s\n",
                    pipe.validate().ok() ? "valid" : "INVALID", pipe.faces.size(),
                    pipe.massProperties().volume, kPi * 9.0, run.length(),
                    kPi * 9.0 * run.length(), rail.validate().ok() ? "valid" : "INVALID",
                    rail.massProperties().volume, hopper.validate().ok() ? "valid" : "INVALID",
                    hopper.faces.size(), hopper.massProperties().volume,
                    path("swept.step").c_str());

        // NURBS: a bottle turned from a spline through a few points. The
        // profile starts and ends on the axis, so the surface closes on
        // itself and its mesh is a solid. Then a saddle roof lofted through
        // three arches of different shapes.
        const nurbs::Curve outline = nurbs::interpolate(
            {{0, 0, 0}, {14, 0, 0}, {18, 0, 12}, {15, 0, 30}, {6, 0, 42}, {6, 0, 54}, {0, 0, 54}}, 3);
        const nurbs::Surface bottle = nurbs::revolve(outline, {0, 0, 0}, up);
        const TriMesh bottleMesh = bottle.tessellate(12, 12);
        writeStlBinary(bottleMesh, path("bottle.stl"));
        const nurbs::Surface roof = nurbs::loft(
            {nurbs::arc({0, 0, 0}, {-20, 0, 0}, {0, 0, 12}, 0.0, kPi),
             nurbs::interpolate({{-20, 25, 0}, {-8, 25, 5}, {0, 25, 6}, {8, 25, 5}, {20, 25, 0}}, 3),
             nurbs::arc({0, 50, 0}, {-20, 0, 0}, {0, 0, 16}, 0.0, kPi)});
        writeObj(roof.tessellate(8, 8), path("roof.obj"));
        const nurbs::SurfacePoint crown = roof.evaluate(0.5, 0.5);
        std::printf("\nNURBS: bottle of %d x %d control points, area %.3f, mesh %s, volume %.3f  -> "
                    "%s\n       roof of degree %d x %d, area %.3f, Gaussian curvature at the crown "
                    "%.6f (a saddle)  -> %s\n",
                    bottle.countU, bottle.countV, bottle.area(),
                    inspect(bottleMesh).isSolid() ? "closed" : "OPEN",
                    massProperties(bottleMesh).volume, path("bottle.stl").c_str(), roof.degreeU,
                    roof.degreeV, roof.area(), crown.gaussianCurvature(), path("roof.obj").c_str());

        // The same shapes as exact geometry in a STEP file, and where a pole
        // leaning through the roof comes out of it.
        nurbs::Geometry freeform;
        freeform.curves = {outline};
        freeform.surfaces = {bottle, roof};
        nurbs::writeStep(freeform, path("freeform.step"));
        const nurbs::Geometry reread = nurbs::readStep(path("freeform.step"));
        const nurbs::Curve pole = nurbs::line({-5.0, 10.0, -2.0}, {6.0, 30.0, 25.0});
        const std::vector<nurbs::CurveSurfaceHit> through = nurbs::intersect(pole, roof);
        std::printf("       STEP: %zu curve and %zu surfaces written and read back  -> %s\n"
                    "       a pole meets the roof %zu time(s)",
                    reread.curves.size(), reread.surfaces.size(), path("freeform.step").c_str(),
                    through.size());
        for (const nurbs::CurveSurfaceHit& h : through) {
            std::printf(", at (%.4f, %.4f, %.4f)", h.point.x, h.point.y, h.point.z);
        }
        std::printf("\n");

        // The same surfaces as the faces of solids. The bottle closes on
        // itself; the roof gets a gable wall under each end arch, and the
        // floor that is still missing is flat, so sewing adds it. Volumes
        // are integrated over the surfaces themselves, not over a mesh.
        const brep::Body flask = brep::sew({bottle});
        const nurbs::Curve front = roof.isoV(roof.firstV());
        const nurbs::Curve rear = roof.isoV(roof.lastV());
        const auto gable = [](const nurbs::Curve& arch) {
            return nurbs::ruled(arch, nurbs::line(arch.at(arch.first()), arch.at(arch.last())));
        };
        brep::Body hall = brep::sew({roof, gable(front), gable(rear)});
        hall.name = "hall";
        const brep::Body knob =
            brep::extrude(nurbs::interpolate({{6, 0, 0}, {3, 4, 0}, {-2, 5, 0}, {-6, 1, 0},
                                              {-4, -4, 0}, {2, -5, 0}, {6, 0, 0}}, 3),
                          {0, 0, 10});
        brep::writeStep({flask, hall, knob}, path("freeform_solids.step"));
        const std::vector<brep::Body> solidsBack = brep::readStep(path("freeform_solids.step"));
        writeStlBinary(hall.tessellate(48).triangulate(), path("hall.stl"));
        const brep::Report hallReport = hall.validate();
        std::printf("\nNURBS solids: flask %s, %zu spline face, volume %.4f (its mesh above: %.3f)\n"
                    "       hall %s, %zu faces (%zu edges, %zu vertices), volume %.4f, area %.4f  -> %s\n"
                    "       knob on a free-form outline %s, volume %.4f\n"
                    "       STEP: %zu solids written, %zu read back, hall volume differs by %.1e  -> %s\n",
                    flask.validate().ok() ? "valid" : "INVALID", flask.faces.size(),
                    flask.massProperties().volume, massProperties(bottleMesh).volume,
                    hallReport.ok() ? "valid" : "INVALID", hallReport.faces, hallReport.edges,
                    hallReport.vertices, hall.massProperties().volume,
                    hall.massProperties().surfaceArea, path("hall.stl").c_str(),
                    knob.validate().ok() ? "valid" : "INVALID", knob.massProperties().volume,
                    std::size_t{3}, solidsBack.size(),
                    solidsBack.size() == 3
                        ? std::abs(solidsBack[1].massProperties().volume - hall.massProperties().volume)
                        : -1.0,
                    path("freeform_solids.step").c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}

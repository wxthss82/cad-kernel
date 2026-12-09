// An original three-part launch vehicle, made up for this example: a first
// stage with nine engines, grid fins and folded landing legs, two strap-on
// boosters, a second stage with one vacuum engine, and a satellite under a
// fairing that comes apart in two halves. About 59 m tall. Not taken from
// any real rocket.
//
// z runs up the rocket from the top of its tail skirt's foot; the axis is
// x = y = 0; mm.
//
//   cad_rocket [directory] [--film]   writes rocket.step, rocket.stl and three pictures
//
// --film also writes rocket_film.mp4 (portrait), the rocket being built step
// by step (through ffmpeg), and rocket_film_captions.tsv (see tools/film_compose.py).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/io.hpp"
#include "cad/nurbs.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using nurbs::Curve;
using nurbs::Surface;

namespace {

using namespace showcase;

const Vec3 kZ{0, 0, 1};
const double kRadius = 1850.0;  // of the core stages

const Vec3 kWhite{0.88, 0.88, 0.86}, kBlack{0.10, 0.10, 0.11}, kMetal{0.36, 0.37, 0.39}, kCopper{0.62, 0.40, 0.24},
    kGold{0.86, 0.66, 0.26}, kPanelBlue{0.10, 0.16, 0.36}, kSilver{0.80, 0.81, 0.83}, kGrey{0.55, 0.56, 0.58};

// A cylinder standing on the plane z0 up to z1, about the line (x, y),
// turned about its own axis so that its seam meets nothing head on.
nurbs::Shell cylinder(double radius, double z0, double z1, double x = 0.0, double y = 0.0, double turn = 0.37) {
    return nurbs::prism(nurbs::circle({x, y, z0}, kZ, radius), kZ * (z1 - z0)).rotated({x, y, 0}, kZ, turn);
}

// A body turned about the upright line (x, y): the profile gives the
// radius against the height, from a point on the axis to another.
nurbs::Shell turned(const std::vector<std::pair<double, double>>& profile, double x = 0.0, double y = 0.0,
                    double turn = 0.37) {
    std::vector<Vec3> points;
    for (const auto& [r, z] : profile) points.push_back({x + r, y, z});
    const nurbs::Shell shell = nurbs::sew({nurbs::trimmed(nurbs::revolve(nurbs::uniform(2, points), {x, y, 0}, kZ))});
    return shell.rotated({x, y, 0}, kZ, turn);
}

// The band between two heights of a cylinder of the given radius: what a
// thick ring round it holds.
nurbs::Shell ringCutter(double radius, double z0, double z1) {
    return nurbs::subtract(cylinder(radius + 150.0, z0, z1, 0, 0, 0.9), cylinder(radius - 150.0, z0 - 100.0, z1 + 100.0, 0, 0, 1.3));
}

// A rocket engine, its axis upright through the origin, its top at z = 0:
// a combustion chamber and a bell nozzle turned as one, the nozzle hollowed
// out from below, and a turbopump on the side. `exit` is the radius of the
// mouth of the nozzle and `length` how far below the top it is.
nurbs::Shell engine(double exit, double length) {
    const double s = exit / 470.0, t = length / 2500.0;
    const std::vector<std::pair<double, double>> outside{
        {0, 0},          {300, 0},          {300, -420 * t},   {170 * s, -640 * t}, {250 * s, -900 * t},
        {380 * s, -1400 * t}, {450 * s, -2000 * t}, {exit, -length}, {0, -length}};
    const std::vector<std::pair<double, double>> inside{
        {0, -470 * t},   {130 * s, -470 * t}, {145 * s, -640 * t}, {225 * s, -900 * t}, {355 * s, -1400 * t},
        {425 * s, -2000 * t}, {exit - 25, -length}, {exit - 25, -length - 100}, {0, -length - 100}};
    nurbs::Shell e = nurbs::subtract(turned(outside, 0, 0, 0.37), turned(inside, 0, 0, 1.1));
    const nurbs::Shell pump = cylinder(120.0, -520.0 * t, 60.0, 420.0, 0.0, 0.8);
    e = nurbs::unite(e, pump);
    return e;
}

// Cells to a span when meshing a part: turned ones need more round about.
int cellsFor(const std::string& name, int cells) {
    for (const char* turnedPart : {"engine", "fairing", "booster", "skirt", "dish", "adapter"}) {
        if (name.find(turnedPart) != std::string::npos && name.find("band") == std::string::npos) return 3 * cells;
    }
    return cells;
}

Mat4 at(double x, double y, double z) { return Mat4::translation({x, y, z}); }
Mat4 roundZ(double degrees) { return Mat4::rotation(kZ, degrees * kPi / 180.0); }

// Where the camera of the last scene turns to: round the rocket to an
// azimuth, up to a height, and how much it takes in across.
void aim(double azimuth, double elevation, double height, double across) {
    if (!film.on || film.scenes.empty()) return;
    Scene& scene = film.scenes.back();
    scene.aimed = true;
    scene.azimuth = azimuth;
    scene.elevation = elevation;
    scene.look = {0.0, 0.0, height};
    scene.across = across;
}

int build(const std::string& directory) {
    nurbs::Assembly rocket;
    rocket.name = "rocket";
    const int cells = 2;
    // Meshes of what is placed, for the film, by instance name.
    const auto scene = [&](const std::string& caption, double secondsLong, int fresh, std::vector<Painted> extra) {
        if (!film.on) return;
        std::vector<Painted> parts;
        const int count = static_cast<int>(rocket.instances.size());
        for (int i = 0; i < count; ++i) {
            const nurbs::Instance& instance = rocket.instances[static_cast<std::size_t>(i)];
            auto found = film.meshes.find(instance.name);
            if (found == film.meshes.end()) {
                const int n = cellsFor(instance.name, cells);
                found = film.meshes.emplace(instance.name, rocket.placed(i).tessellate(n, n)).first;
            }
            parts.push_back({found->second, i >= count - fresh ? kHighlight
                                                               : rocket.parts[static_cast<std::size_t>(instance.part)].colour});
        }
        for (Painted& more : extra) parts.push_back(std::move(more));
        record(caption, secondsLong, std::move(parts));
    };
    const auto place = [&](const std::string& name, const nurbs::Shell& shell, const Vec3& colour, const Mat4& where = Mat4::identity()) {
        rocket.place(rocket.add(name, shell, colour), where, name);
    };
    record("#用自己写的 C++ CAD 内核，造一枚原创设计的运载火箭", 3.0, {});

    // ---- first stage: the tank, its bands, the cable raceway, the tail skirt
    const double top1 = 28000.0;
    nurbs::Shell tank1 = cylinder(kRadius, 0.0, top1);
    const nurbs::Shell tank1Whole = tank1;
    say("first stage tank", tank1);
    scene("1  一级箭体：一个圆柱贮箱", 2.5, 0, {{tank1.tessellate(cells, cells), kHighlight}});
    aim(35, 12, 14000, 36000);
    std::vector<nurbs::Shell> bands1;
    for (const auto& [z0, z1] : {std::pair{11000.0, 11700.0}, std::pair{25000.0, 25500.0}}) {
        bands1.push_back(carve(tank1, ringCutter(kRadius, z0, z1), "first stage band"));
    }
    place("first stage band low", bands1[0], kBlack);
    place("first stage band high", bands1[1], kBlack);
    scene("2  切出两道黑色环带", 2.0, 2, {{tank1.tessellate(cells, cells), kWhite}});
    aim(60, 12, 18000, 30000);
    {
        // (Away from the seams of the tank and of the band cutters.)
        const double a = -22.5 * kPi / 180.0;
        const Vec3 out{std::cos(a), std::sin(a), 0}, side{-std::sin(a), std::cos(a), 0};
        std::vector<Vec3> outline;
        // Begun on the outer face: where the outline begins is the seam of
        // the prism's wall, and it must not run close along the tank.
        for (const auto& [r, w] : {std::pair{1990.0, -160.0}, std::pair{1990.0, 160.0}, std::pair{1700.0, 160.0},
                                   std::pair{1700.0, -160.0}}) {
            outline.push_back(out * r + side * w + Vec3{0, 0, 1000});
        }
        const nurbs::Shell raceway = nurbs::subtract(nurbs::prism(rounded(outline, 60.0), kZ * 26000.0), tank1Whole);
        say("raceway", raceway);
        if (!raceway.closed()) throw std::runtime_error("the raceway did not close");
        place("raceway", raceway, kWhite * 0.9);
    }
    scene("3  电缆整流罩：棱柱减去箭体", 2.0, 1, {{tank1.tessellate(cells, cells), kWhite}});
    aim(-22.5, 10, 14000, 30000);
    place("first stage tank", tank1, kWhite);
    const nurbs::Shell skirt = turned({{0, -1400}, {1960, -1400}, {1960, -1200}, {1850, -100}, {1850, 0}, {0, 0}});
    say("tail skirt", skirt);
    place("tail skirt", skirt, kMetal);

    // ---- nine engines under the skirt: one in the middle, eight round it
    const nurbs::Shell mainEngine = engine(470.0, 2500.0);
    say("engine", mainEngine);
    if (!mainEngine.closed()) throw std::runtime_error("the engine did not close");
    record("4  发动机：旋转体挖空成喷管，并上涡轮泵", 3.0, {{mainEngine.tessellate(8, 8), kHighlight}});
    aim(40, 15, -1250, 4200);
    const int enginePart = rocket.add("engine", mainEngine, kCopper);
    rocket.place(enginePart, at(0, 0, -1400), "engine 1");
    for (int k = 0; k < 8; ++k) {
        const double a = (k + 0.5) * kPi / 4.0;
        rocket.place(enginePart, at(1250 * std::cos(a), 1250 * std::sin(a), -1400) * roundZ(k * 45.0),
                     "engine " + std::to_string(k + 2));
    }
    scene("5  九台发动机装到尾段：一台居中，八台围成一圈", 3.0, 10, {});
    aim(30, -25, -1500, 9000);

    // ---- grid fins: a plate with 20 square holes, on a mount from the tank; four of them
    {
        nurbs::Shell plate = box({2100, -760, 0}, {250, 1520, 1220});
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 4; ++j) {
                plate = nurbs::subtract(plate, box({2050, -700 + 290.0 * i, 60 + 290.0 * j}, {350, 230, 230}));
            }
        }
        say("grid fin", plate);
        if (!plate.closed()) throw std::runtime_error("the grid fin did not close");
        const nurbs::Shell mount = nurbs::subtract(box({1700, -150, 450}, {400, 300, 320}), cylinder(kRadius, -100, 2000));
        say("grid fin mount", mount);
        const int finPart = rocket.add("grid fin", plate, kMetal * 0.8);
        const int mountPart = rocket.add("grid fin mount", mount, kGrey);
        for (int k = 0; k < 4; ++k) {
            rocket.place(finPart, roundZ(90.0 * k) * at(0, 0, 26100), "grid fin " + std::to_string(k + 1));
            rocket.place(mountPart, roundZ(90.0 * k) * at(0, 0, 26100), "grid fin mount " + std::to_string(k + 1));
        }
        scene("6  栅格舵：板上挖出 20 个方孔，装在箭体顶部四周", 3.0, 8, {});
        aim(20, 15, 26700, 7000);
    }

    // ---- four landing legs folded against the stage
    {
        const std::vector<Vec3> side{{1965, -220, -1700}, {2250, -220, -1700}, {2010, -220, 6500}, {1870, -220, 6500}};
        nurbs::Shell leg = nurbs::prism(rounded(side, 40.0), Vec3{0, 440, 0});
        leg = nurbs::unite(leg, box({1950, -350, -1900}, {500, 700, 250}));
        say("landing leg", leg);
        if (!leg.closed()) throw std::runtime_error("the landing leg did not close");
        const int legPart = rocket.add("landing leg", leg, kBlack * 1.6);
        for (int k = 0; k < 4; ++k) rocket.place(legPart, roundZ(45.0 + 90.0 * k), "landing leg " + std::to_string(k + 1));
        scene("7  四条着陆腿，收起贴在一级底部", 2.5, 4, {});
        aim(45, 8, 2000, 14000);
    }

    // ---- interstage with vents, second stage with a band, its vacuum engine
    const double interTop = 32500.0, top2 = 42000.0;
    {
        nurbs::Shell interstage = nurbs::subtract(cylinder(kRadius, top1, interTop, 0, 0, 0.37),
                                                  cylinder(kRadius - 100.0, top1 - 100.0, interTop + 100.0, 0, 0, 1.2));
        for (int k = 0; k < 4; ++k) {
            const nurbs::Shell vent = box({1650, -250, 30600}, {300, 500, 600}).rotated({0, 0, 0}, kZ, (45.0 + 90.0 * k) * kPi / 180.0);
            interstage = nurbs::subtract(interstage, vent);
        }
        say("interstage", interstage);
        if (!interstage.closed()) throw std::runtime_error("the interstage did not close");
        const nurbs::Shell vacuum = engine(1000.0, 2900.0);
        say("vacuum engine", vacuum);
        if (!vacuum.closed()) throw std::runtime_error("the vacuum engine did not close");
        place("vacuum engine", vacuum, kCopper, at(0, 0, interTop));
        scene("8  二级真空发动机：喷管更大，藏在级间段里", 2.5, 1, {});
        aim(70, 10, 31000, 9000);
        place("interstage", interstage, kBlack * 1.5);
        scene("8  级间段：薄壁圆筒，开四个通气口", 2.0, 1, {});
        aim(45, 10, 30500, 9000);
    }
    {
        nurbs::Shell tank2 = cylinder(kRadius, interTop, top2);
        const nurbs::Shell band = carve(tank2, ringCutter(kRadius, 40800.0, 41300.0), "second stage band");
        place("second stage tank", tank2, kWhite);
        place("second stage band", band, kBlack);
        scene("9  二级箭体和它的环带", 2.0, 2, {});
        aim(30, 10, 37000, 16000);
    }

    // ---- the payload: an adapter and a satellite with panels and a dish
    {
        const nurbs::Shell adapter = turned({{0, top2}, {1700, top2}, {1700, top2 + 150}, {900, 43300}, {0, 43300}});
        place("payload adapter", adapter, kGrey);
        place("satellite body", box({-800, -800, 43300}, {1600, 1600, 2200}).rotated({0, 0, 0}, kZ, 0.2), kGold);
        const nurbs::Shell panel = box({820, -700, 43500}, {100, 1400, 1800});
        place("solar panels 1", panel.rotated({0, 0, 0}, kZ, 0.2), kPanelBlue);
        place("solar panels 2", panel.rotated({0, 0, 0}, kZ, 0.2 + kPi), kPanelBlue);
        place("dish", turned({{0, 45550}, {650, 45850}, {650, 45910}, {0, 45620}}), kSilver);
        place("dish feed", cylinder(40.0, 45500.0, 46300.0, 0, 0, 0.5), kGrey);
        scene("10  卫星：适配器、本体、太阳翼收拢、天线", 3.0, 6, {});
        aim(25, 15, 44700, 7500);
    }

    // ---- the fairing: turned, hollowed out, and cut in two halves
    {
        const nurbs::Shell outside = turned({{0, top2},
                                             {1850, top2},
                                             {2300, 43500},
                                             {2300, 49000},
                                             {2100, 51500},
                                             {1500, 53500},
                                             {700, 54600},
                                             {0, 54900}},
                                            0, 0, 0.9);
        const nurbs::Shell inside = turned({{0, 41800},
                                            {1790, 41800},
                                            {1790, 42050},
                                            {2240, 43520},
                                            {2240, 49000},
                                            {2040, 51480},
                                            {1450, 53440},
                                            {660, 54520},
                                            {0, 54800}},
                                           0, 0, 0.5);
        nurbs::Shell fairing = nurbs::subtract(outside, inside);
        say("fairing", fairing);
        if (!fairing.closed()) throw std::runtime_error("the fairing did not close");
        // Cut a little off the middle: a plane through the axis would run
        // through the poles of the turned surfaces.
        const nurbs::Shell half = carve(fairing, box({-3000, 5, 41000}, {6000, 3000, 15000}), "fairing half");
        place("fairing half 1", half, kWhite);
        place("fairing half 2", fairing, kWhite);
        scene("11  整流罩：旋转体挖空，再一分为二，合上", 3.0, 2, {});
        aim(100, 12, 48500, 13000);
    }

    // ---- two strap-on boosters, each with an engine and a band, held on by struts
    {
        nurbs::Shell booster = turned({{0, -200},
                                       {900, -200},
                                       {900, 0},
                                       {900, 20000},
                                       {880, 21300},
                                       {650, 23000},
                                       {300, 24000},
                                       {0, 24300}},
                                      0, 0, 0.6);
        const nurbs::Shell boosterWhole = booster;
        const nurbs::Shell band = carve(booster, ringCutter(900.0, 18000.0, 18500.0), "booster band");
        const int boosterPart = rocket.add("booster", booster, kWhite);
        const int bandPart = rocket.add("booster band", band, kBlack);
        for (const double y : {2900.0, -2900.0}) {
            const std::string side = y > 0.0 ? " left" : " right";
            rocket.place(boosterPart, at(0, y, 0), "booster" + side);
            rocket.place(bandPart, at(0, y, 0), "booster band" + side);
            rocket.place(enginePart, at(0, y, -200), "booster engine" + side);
        }
        scene("12  两个助推器：旋转体加环带，各带一台发动机", 3.0, 6, {});
        aim(10, 10, 11000, 34000);
        int k = 0;
        for (const double z : {3000.0, 19000.0}) {
            for (const double y : {1.0, -1.0}) {
                const nurbs::Shell rod = nurbs::prism(nurbs::circle({0, 1600 * y, z}, {0, y, 0}, 120.0), Vec3{0, 800 * y, 0})
                                             .rotated({0, 0, z}, {0, 1, 0}, 0.0);
                nurbs::Shell strut = nurbs::subtract(rod, tank1Whole);
                strut = nurbs::subtract(strut, boosterWhole.transformed(at(0, 2900 * y, 0)));
                say("strut", strut);
                if (!strut.closed()) throw std::runtime_error("a strut did not close");
                place("strut " + std::to_string(++k), strut, kGrey);
            }
        }
        scene("12  连接杆：圆柱减去芯级和助推器，只留中间一段", 2.5, 4, {});
        aim(0, 8, 11000, 14000);
    }

    // ---- what came out
    const std::pair<Vec3, Vec3> all = rocket.bounds();
    std::printf("\nparts %zu, instances %zu\n", rocket.parts.size(), rocket.instances.size());
    std::printf("height %.0f, across %.0f x %.0f\n", all.second.z - all.first.z, all.second.x - all.first.x,
                all.second.y - all.first.y);
    for (std::size_t k = 0; k < rocket.parts.size(); ++k) {
        const nurbs::Shell& shell = rocket.parts[k].shell;
        std::printf("   %-22s %3zu faces  %9.4f m3\n", rocket.parts[k].name.c_str(), shell.faces.size(), shell.volume() * 1e-9);
    }
    nurbs::writeStep(rocket, directory + "/rocket.step");
    std::vector<Painted> painted;
    TriMesh everything;
    for (int i = 0; i < static_cast<int>(rocket.instances.size()); ++i) {
        const nurbs::Part& part = rocket.parts[static_cast<std::size_t>(rocket.instances[static_cast<std::size_t>(i)].part)];
        const int n = cellsFor(rocket.instances[static_cast<std::size_t>(i)].name, 4);
        painted.push_back({rocket.placed(i).tessellate(n, n), part.colour});
        const TriMesh& mesh = painted.back().mesh;
        const std::uint32_t base = static_cast<std::uint32_t>(everything.vertices.size());
        everything.vertices.insert(everything.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) everything.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    writeStlBinary(everything, directory + "/rocket.stl");
    writePng(picture(painted, 30.0, 8.0, 900, 1600), directory + "/rocket_whole.png");
    const Vec3 tail{0, 0, -800}, nose{0, 0, 47000};
    writePng(picture(painted, 35.0, -22.0, 1600, 1200, &tail, 11000.0), directory + "/rocket_tail.png");
    writePng(picture(painted, 60.0, 15.0, 1200, 1200, &nose, 16000.0), directory + "/rocket_top.png");
    std::printf("[%6.1f s] wrote %s/rocket.step, rocket.stl (%zu triangles) and three pictures\n", seconds(),
                directory.c_str(), everything.triangles.size());
    if (film.on) makeFilm(directory, "rocket", painted, "完成：一枚原创设计的运载火箭，高约 59 米");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string directory = "out";
        for (int k = 1; k < argc; ++k) {
            if (std::string(argv[k]) == "--film") {
                film.on = true;
                film.centre = {0.0, 0.0, 25500.0};
                film.across = 38000.0;
                film.width = 720;
                film.height = 1280;
            } else {
                directory = argv[k];
            }
        }
        return build(directory);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "rocket: %s\n", error.what());
        return 1;
    }
}

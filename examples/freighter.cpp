// An original cargo ship for a science-fiction setting, made up for this
// example: a long hull with a hard chine along its sides, a raised bridge
// with a band of windows wrapping round its front, two cargo pods slung
// low along the sides, stub wings with fins, four engines at the stern and
// four landing legs. 28 m long. Not taken from any film, game or kit.
//
// x runs from the nose to the stern, y to the left (port), z up from the
// ground; mm.
//
//   cad_freighter [directory] [--film]   writes freighter.step, freighter.stl and three pictures
//
// --film also writes freighter_film.mp4, the ship being built step by step
// (through ffmpeg), and freighter_film_captions.tsv (see tools/film_compose.py).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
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

const Vec3 kY{0, 1, 0};
const double kHullLength = 26000.0;

const Vec3 kHull{0.80, 0.79, 0.75}, kPanel{0.42, 0.44, 0.47}, kStripe{0.80, 0.32, 0.12}, kGlass{0.06, 0.08, 0.10},
    kGlow{0.55, 0.82, 1.00}, kEngine{0.58, 0.59, 0.61}, kDark{0.24, 0.25, 0.27};

// The hull seen from above (half its width), from the side (top and
// bottom), and how square its sections are (2 is an ellipse).
const Profile kHalfWidth{{0, 1500, 5000, 12000, 20000, 24500, 26000}, {900, 1900, 2900, 3200, 3100, 2700, 2500}};
const Profile kTop{{0, 2000, 6000, 14000, 22000, 26000}, {4300, 5000, 5600, 5900, 5800, 5300}};
const Profile kBottom{{0, 1500, 5000, 22000, 26000}, {3600, 3000, 2700, 2700, 3100}};
const Profile kSquare{{0, 4000, 26000}, {2.4, 3.4, 3.8}};

// The chine: a hard edge two fifths of the way up the side, below which
// the side falls inwards at once and then less and less.
double chineLine(double x) { return kBottom(x) + 0.40 * (kTop(x) - kBottom(x)); }
const Profile kChine{{0, 3000, 24000, 26000}, {0.3, 1.0, 1.0, 0.6}};
double chineIn(double x, double z) {
    const double depth = 160.0, reach = 0.8 * (chineLine(x) - kBottom(x)), steep = 0.3;
    const double q = (chineLine(x) - z) / reach;
    if (q <= 0.0 || q >= 1.0) return 0.0;
    const auto smooth = [](double t) { return t * t * (3.0 - 2.0 * t); };
    const double t = q / steep;
    return depth * kChine(x) * (q < steep ? t * (2.0 - t) : 1.0 - smooth((q - steep) / (1.0 - steep)));
}

// Half a cross-section of the hull: so many points from the middle of the
// keel up to the chine and so many more on to the middle of the top.
std::vector<Vec3> hullSection(double x, int below, int above) {
    const double zb = kBottom(x), zt = kTop(x), w = kHalfWidth(x), n = kSquare(x);
    const double zc = 0.5 * (zb + zt), h = 0.5 * (zt - zb);
    const auto pointAt = [&](double angle) {
        const double c = std::max(std::cos(angle), 0.0), s = std::sin(angle);
        double y = w * std::pow(c, 2.0 / n);
        const double z = zc + h * (s < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(s), 2.0 / n);
        y -= chineIn(x, z) * std::min(1.0, y / (0.8 * w));
        return Vec3{x, y, z};
    };
    const double up = (chineLine(x) - zc) / h;
    const double turn = std::asin((up < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(up), 0.5 * n));
    const int fine = 2000;
    std::vector<Vec3> lower, upper;
    for (int i = 0; i <= fine; ++i) {
        lower.push_back(pointAt(-0.5 * kPi + (turn + 0.5 * kPi) * i / fine));
        upper.push_back(pointAt(turn + (0.5 * kPi - turn) * i / fine));
    }
    lower.front().y = upper.back().y = 0.0;
    upper.front() = lower.back();
    std::vector<Vec3> out = evenly(lower, below);
    const std::vector<Vec3> rest = evenly(upper, above);
    out.insert(out.end(), rest.begin() + 1, rest.end());
    return out;
}

// The bridge: a smooth dome standing on the front of the hull, its ends
// sunk in it.
const Profile kBridgeHalf{{2200, 3000, 5000, 8000, 9200}, {300, 1100, 1500, 1300, 300}};
const Profile kBridgeTop{{2200, 3000, 4500, 7000, 8500, 9200}, {4900, 5900, 6800, 6900, 6500, 5500}};
std::vector<Vec3> bridgeSection(double x, int count) {
    const double zb = 4300.0, zt = kBridgeTop(x), w = kBridgeHalf(x), n = 2.6;
    const double zc = 0.5 * (zb + zt), h = 0.5 * (zt - zb);
    std::vector<Vec3> dense;
    for (int i = 0; i <= 2000; ++i) {
        const double angle = -0.5 * kPi + kPi * i / 2000;
        const double c = std::max(std::cos(angle), 0.0), s = std::sin(angle);
        dense.push_back({x, w * std::pow(c, 2.0 / n), zc + h * (s < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(s), 2.0 / n)});
    }
    dense.front().y = dense.back().y = 0.0;
    return evenly(dense, count);
}

// A solid from half cross-sections: a skin through them (in patches that
// meet along the given columns, where it may have a crease), flat ends,
// and the mirror image.
nurbs::Shell solidThrough(const std::vector<std::vector<Vec3>>& grid, const std::vector<int>& creases) {
    const std::vector<Surface> skin = nurbs::interpolateCreased(grid, creases, 3, 3);
    std::vector<nurbs::TrimmedSurface> faces;
    for (const Surface& patch : skin) faces.push_back(nurbs::trimmed(patch));
    for (const bool front : {true, false}) {
        std::vector<Vec3> outline;
        for (const Surface& patch : skin) {
            const double u = front ? patch.firstU() : patch.lastU();
            const int n = std::clamp(static_cast<int>(patch.isoU(u).length() / 20.0), 16, 600);
            if (!outline.empty()) outline.pop_back();  // the corner, once
            for (int i = 0; i <= n; ++i) outline.push_back(patch.at(u, patch.firstV() + (patch.lastV() - patch.firstV()) * i / n));
        }
        faces.push_back(nurbs::flat(outline));
    }
    return nurbs::symmetric(nurbs::sew(faces), kY);
}

// A body of revolution about a line along x through (y, z): the profile
// gives the radius along it, from a point on the axis to another.
nurbs::Shell turned(const std::vector<std::pair<double, double>>& profile, double y, double z) {
    std::vector<Vec3> points;
    for (const auto& [x, r] : profile) points.push_back({x, y, z + r});
    const nurbs::Shell shell =
        nurbs::sew({nurbs::trimmed(nurbs::revolve(nurbs::uniform(2, points), {0, y, z}, {1, 0, 0}))});
    // Turned about its own axis so that its seam meets nothing head on.
    return shell.rotated({0, y, z}, {1, 0, 0}, 0.37);
}

// Cells to a span when meshing a part: turned parts need more round about.
int cellsFor(const std::string& name, int cells) {
    const bool turnedPart = (name.rfind("engine", 0) == 0 && name.find("glow") == std::string::npos) ||
                            name.rfind("cargo pod", 0) == 0 || name == "mast light";
    return turnedPart ? 3 * cells : cells;
}

Vec3 low(const TriMesh& mesh) {
    Vec3 l{1e300, 1e300, 1e300};
    for (const Vec3& p : mesh.vertices) l = {std::min(l.x, p.x), std::min(l.y, p.y), std::min(l.z, p.z)};
    return l;
}
Vec3 high(const TriMesh& mesh) {
    Vec3 h{-1e300, -1e300, -1e300};
    for (const Vec3& p : mesh.vertices) h = {std::max(h.x, p.x), std::max(h.y, p.y), std::max(h.z, p.z)};
    return h;
}

int build(const std::string& directory) {
    nurbs::Assembly ship;
    ship.name = "cargo ship";
    const int cells = 2;
    // ---- the hull
    const std::vector<double> stations{0,     300,   900,   1800,  3000,  4500,  6000,  8000,  10000, 12000,
                                       14000, 16000, 18000, 20000, 22000, 23500, 24800, 25600, kHullLength};
    const int below = 18, above = 22;
    std::vector<std::vector<Vec3>> grid;
    for (const double x : stations) grid.push_back(hullSection(x, below, above));
    nurbs::Shell body = solidThrough(grid, {below - 1});
    say("hull", body);
    if (!body.closed()) throw std::runtime_error("the hull did not close");
    if (film.on) {
        record("#用自己写的 C++ CAD 内核，造一艘原创的科幻货运飞船", 3.0, {});
        std::vector<Painted> lines;
        for (const std::vector<Vec3>& half : grid) {
            lines.push_back({ribbon(half, {30, 0, 0}), kLineColour});
            lines.push_back({ribbon(mirroredLine(half), {30, 0, 0}), kLineColour});
        }
        record("1  19 个横断面：方中带圆，两侧各有一道硬折边（舷侧折线）", 4.0, lines, true);
        record("2  沿断面蒙出船体：上下两张曲面在折线上相接，镜像成封闭实体", 3.0, {{body.tessellate(cells, cells), kHull}});
    }

    // ---- the bridge, joined to the hull
    std::vector<std::vector<Vec3>> bridgeGrid;
    for (const double x : {2200.0, 2600.0, 3000.0, 3600.0, 4500.0, 5500.0, 6500.0, 7500.0, 8200.0, 8800.0, 9200.0}) {
        bridgeGrid.push_back(bridgeSection(x, 31));
    }
    const nurbs::Shell bridge = solidThrough(bridgeGrid, {});
    say("bridge", bridge);
    record("3  驾驶舱：一个光滑的穹顶，两端埋进船体", 2.0,
           {{body.tessellate(cells, cells), kHull}, {bridge.tessellate(cells, cells), kHighlight}});
    body = nurbs::unite(body, bridge);
    say("hull with its bridge", body);
    if (!body.closed()) throw std::runtime_error("the bridge left the hull open");
    record("3  并集：驾驶舱和船体合成一个实体", 1.5, {{body.tessellate(cells, cells), kHull}});
    const nurbs::Shell whole = body;  // before anything is cut out of it

    // ---- what is carved out of the hull, flush with it
    const auto shoot = [&](const std::string& caption, double secondsLong, int fresh) {
        if (!film.on) return;
        std::vector<Painted> parts{{body.tessellate(cells, cells), kHull}};
        const int count = static_cast<int>(ship.instances.size());
        Vec3 l{1e300, 1e300, 1e300}, h{-1e300, -1e300, -1e300};
        for (int i = 0; i < count; ++i) {
            const nurbs::Instance& instance = ship.instances[static_cast<std::size_t>(i)];
            auto found = film.meshes.find(instance.name);
            if (found == film.meshes.end()) {
                const int n = cellsFor(instance.name, cells);
                found = film.meshes.emplace(instance.name, ship.placed(i).tessellate(n, n)).first;
            }
            const bool isFresh = i >= count - fresh;
            parts.push_back({found->second, isFresh ? kHighlight : ship.parts[static_cast<std::size_t>(instance.part)].colour});
            if (isFresh) {
                const Vec3 a = low(found->second), b = high(found->second);
                l = {std::min(l.x, a.x), std::min(l.y, a.y), std::min(l.z, a.z)};
                h = {std::max(h.x, b.x), std::max(h.y, b.y), std::max(h.z, b.z)};
            }
        }
        record(caption, secondsLong, std::move(parts));
        if (fresh > 0) aimAt(l, h);
    };
    const auto addPiece = [&](const char* name, const nurbs::Shell& piece, const Vec3& colour, const std::string& caption) {
        ship.place(ship.add(name, piece, colour));
        shoot(caption, 1.6, 1);
    };
    // The band of windows round the front of the bridge: a block pushed
    // back from ahead of it. (Its outline begins on a side, not in the
    // middle, where the halves of the hull meet.)
    const std::vector<Vec3> band{{2500, 1700, 5950}, {2500, 1700, 6550}, {2500, -1700, 6550}, {2500, -1700, 5950}};
    addPiece("bridge windows", carve(body, nurbs::prism(rounded(band, 120.0), Vec3{2600, 0, 0}), "bridge windows"), kGlass,
             "4  从船体上切出零件（橙色）：驾驶舱环形舷窗");
    // A stripe of colour across each side behind the bridge, leaning back.
    const std::vector<Vec3> stripe{{7400, -4000, 3150}, {8500, -4000, 3150}, {9500, -4000, 5250}, {8400, -4000, 5250}};
    addPiece("stripe", carve(body, nurbs::prism(rounded(stripe, 60.0), kY * 8000.0), "stripe"), kStripe,
             "4  从船体上切出零件（橙色）：两侧的色带");
    // A cargo hatch in the port side, across the chine.
    const std::vector<Vec3> hatch{{10300, 1000, 3200}, {12200, 1000, 3200}, {12200, 1000, 4700}, {10300, 1000, 4700}};
    addPiece("cargo hatch", carve(body, nurbs::prism(rounded(hatch, 150.0), kY * 3000.0), "cargo hatch"), kPanel,
             "4  从船体上切出零件（橙色）：左舷货舱门");
    // Two hatches in the top of the hull, one behind the other. (Their
    // cutters stand at different heights: the floor of one must not lie
    // in the plane of the other's.)
    for (const double x : {15500.0, 18500.0}) {
        const double z = x < 16000.0 ? 5000.0 : 4930.0;
        const std::vector<Vec3> lid{{x, 900, z}, {x + 2200, 900, z}, {x + 2200, -900, z}, {x, -900, z}};
        const std::string name = x < 16000.0 ? "top hatch front" : "top hatch rear";
        addPiece(name.c_str(), carve(body, nurbs::prism(rounded(lid, 200.0), Vec3{0, 0, 1500}), name.c_str()), kPanel,
                 "4  从船体上切出零件（橙色）：顶部舱盖");
    }

    // ---- engines: four turned housings at the stern, what lies outside the hull, each with a glowing nozzle
    const std::vector<std::pair<double, double>> engineProfile{{20500, 0},   {20500, 500}, {21400, 900}, {23000, 900},
                                                               {27800, 900}, {28300, 900}, {28300, 600}, {28300, 0}};
    std::vector<std::pair<double, double>> engineAt;  // (y, z)
    for (const double y : {1900.0, -1900.0}) {
        for (const double z : {3500.0, 5450.0}) engineAt.push_back({y, z});
    }
    {
        std::vector<Painted> shown{{body.tessellate(cells, cells), kHull}};
        std::vector<nurbs::Shell> housings;
        for (const auto& [y, z] : engineAt) {
            housings.push_back(nurbs::subtract(turned(engineProfile, y, z), whole));
            say("engine housing", housings.back());
            if (!housings.back().closed()) throw std::runtime_error("an engine housing did not close");
        }
        if (film.on) {
            for (const auto& [y, z] : engineAt) shown.push_back({turned(engineProfile, y, z).tessellate(3 * cells, 3 * cells), kHighlight});
            for (int i = 0; i < static_cast<int>(ship.instances.size()); ++i) {
                shown.push_back({film.meshes.at(ship.instances[static_cast<std::size_t>(i)].name),
                                 ship.parts[static_cast<std::size_t>(ship.instances[static_cast<std::size_t>(i)].part)].colour});
            }
            record("5  四个发动机：旋转体，减去船体只留外面的部分", 2.5, shown);
            aimAt({20500, -2800, 2600}, {28300, 2800, 6350});
        }
        int k = 0;
        for (nurbs::Shell& housing : housings) {
            const auto [y, z] = engineAt[static_cast<std::size_t>(k)];
            const nurbs::Shell nozzle =
                nurbs::prism(nurbs::circle({28150, y, z}, {1, 0, 0}, 650.0), Vec3{450, 0, 0}).rotated({0, y, z}, {1, 0, 0}, 0.9);
            const std::string glowName = "engine glow " + std::to_string(k + 1);
            const nurbs::Shell glow = carve(housing, nozzle, glowName.c_str());
            const std::string name = "engine " + std::to_string(k + 1);
            ship.place(ship.add(name, housing, kEngine));
            ship.place(ship.add(glowName, glow, kGlow));
            ++k;
        }
        shoot("5  发动机尾部切出喷口（发光部分）", 2.0, 8);
    }

    // ---- cargo pods along the sides, what lies outside the hull
    for (const double y : {3100.0, -3100.0}) {
        const std::vector<std::pair<double, double>> podProfile{{8000, 0},   {8000, 450},  {8700, 850},  {10000, 850},
                                                                {17000, 850}, {18200, 850}, {18600, 500}, {18600, 0}};
        const nurbs::Shell pod = nurbs::subtract(turned(podProfile, y, 2900.0), whole);
        say("cargo pod", pod);
        if (!pod.closed()) throw std::runtime_error("a cargo pod did not close");
        ship.place(ship.add(y > 0.0 ? "cargo pod port" : "cargo pod starboard", pod, kPanel));
    }
    shoot("6  两侧的货舱吊舱：旋转体减去船体", 2.5, 2);

    // ---- stub wings with fins at their tips, what lies outside the hull
    {
        const std::vector<Vec3> plan{{12500, -2000, 4150}, {17000, -6400, 4150}, {19200, -6400, 4150}, {19500, -2000, 4150},
                                     {19500, 2000, 4150},  {19200, 6400, 4150},  {17000, 6400, 4150},  {12500, 2000, 4150}};
        nurbs::Shell wings = nurbs::prism(rounded(plan, 150.0), Vec3{0, 0, 280});
        // The fin reaches ahead of and behind the tip of the wing, which
        // ends inside it: their outlines must not meet at a corner.
        const std::vector<Vec3> finOutline{{15800, 6000, 3000}, {19700, 6000, 3000}, {20100, 6000, 6300}, {18000, 6000, 6300}};
        const nurbs::Shell fin = nurbs::prism(rounded(finOutline, 120.0), kY * 450.0);
        wings = nurbs::unite(wings, fin);
        wings = nurbs::unite(wings, fin.mirrored(kY));
        say("wings with fins", wings);
        wings = nurbs::subtract(wings, whole);
        say("wings", wings);
        if (!wings.closed()) throw std::runtime_error("the wings did not close");
        ship.place(ship.add("wings", wings, kHull * 0.92));
        shoot("7  短翼和翼尖垂尾：棱柱求并，再减去船体", 2.5, 1);
    }

    // ---- landing legs: a strut and a foot, what lies outside the hull
    {
        int k = 0;
        for (const double x : {5500.0, 18000.0}) {
            for (const double y : {1400.0, -1400.0}) {
                const nurbs::Shell strut =
                    nurbs::prism(nurbs::circle({x, y, 150}, {0, 0, 1}, 180.0), Vec3{0, 0, 3300}).rotated({x, y, 0}, {0, 0, 1}, 0.4);
                const nurbs::Shell foot = nurbs::prism(nurbs::circle({x, y, 0}, {0, 0, 1}, 520.0), Vec3{0, 0, 240});
                nurbs::Shell leg = nurbs::subtract(nurbs::unite(strut, foot), whole);
                say("landing leg", leg);
                if (!leg.closed()) throw std::runtime_error("a landing leg did not close");
                ship.place(ship.add("landing leg " + std::to_string(++k), leg, kDark));
            }
        }
        shoot("8  四条起落架：支柱和脚垫求并，再减去船体", 2.0, 4);
    }

    // ---- a mast on top of the bridge
    {
        const nurbs::Shell pole =
            nurbs::prism(nurbs::circle({6600, 0, 6300}, {0, 0, 1}, 60.0), Vec3{0, 0, 1700}).rotated({6600, 0, 0}, {0, 0, 1}, 0.4);
        const nurbs::Shell mast = nurbs::subtract(pole, whole);
        say("mast", mast);
        if (!mast.closed()) throw std::runtime_error("the mast did not close");
        ship.place(ship.add("mast", mast, kDark));
        const nurbs::Shell light = nurbs::sew({nurbs::trimmed(nurbs::sphere({6600, 0, 8050}, 140.0))});
        ship.place(ship.add("mast light", light, kStripe));
        shoot("9  驾驶舱顶上的桅杆和信号灯", 2.0, 2);
    }

    const int hullPart = ship.add("hull", body, kHull);
    ship.instances.insert(ship.instances.begin(), nurbs::Instance{"hull", hullPart, Mat4::identity()});
    say("hull, all cut", body);

    // ---- what came out
    const std::pair<Vec3, Vec3> all = ship.bounds();
    std::printf("\nparts %zu, instances %zu\n", ship.parts.size(), ship.instances.size());
    std::printf("length %.0f, width %.0f, height %.0f\n", all.second.x - all.first.x, all.second.y - all.first.y,
                all.second.z - all.first.z);
    for (std::size_t k = 0; k < ship.instances.size(); ++k) {
        const nurbs::Shell& shell = ship.parts[static_cast<std::size_t>(ship.instances[k].part)].shell;
        std::printf("   %-22s %3zu faces  %9.3f m3\n", ship.instances[k].name.c_str(), shell.faces.size(), shell.volume() * 1e-9);
    }
    nurbs::writeStep(ship, directory + "/freighter.step");
    std::vector<Painted> painted;
    TriMesh everything;
    for (int i = 0; i < static_cast<int>(ship.instances.size()); ++i) {
        const nurbs::Part& part = ship.parts[static_cast<std::size_t>(ship.instances[static_cast<std::size_t>(i)].part)];
        const int n = cellsFor(ship.instances[static_cast<std::size_t>(i)].name, 3);
        painted.push_back({ship.placed(i).tessellate(n, n), part.colour});
        const TriMesh& mesh = painted.back().mesh;
        const std::uint32_t base = static_cast<std::uint32_t>(everything.vertices.size());
        everything.vertices.insert(everything.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) everything.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    writeStlBinary(everything, directory + "/freighter.stl");
    writePng(picture(painted, 90.0, 0.0, 1600, 560), directory + "/freighter_side.png");
    writePng(picture(painted, 35.0, 22.0, 1600, 900), directory + "/freighter_front.png");
    writePng(picture(painted, 150.0, 25.0, 1600, 900), directory + "/freighter_rear.png");
    std::printf("[%6.1f s] wrote %s/freighter.step, freighter.stl (%zu triangles) and three pictures\n", seconds(),
                directory.c_str(), everything.triangles.size());
    if (film.on) makeFilm(directory, "freighter", painted, "完成：一艘原创设计的货运飞船，长 28 米");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string directory = "out";
        for (int k = 1; k < argc; ++k) {
            if (std::string(argv[k]) == "--film") {
                film.on = true;
                film.centre = {14000.0, 0.0, 4200.0};
                film.across = 34000.0;
            } else {
                directory = argv[k];
            }
        }
        return build(directory);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "freighter: %s\n", error.what());
        return 1;
    }
}

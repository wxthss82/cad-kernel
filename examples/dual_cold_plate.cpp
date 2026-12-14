// One part with twice the curved faces of the GPU heat sink in about the
// same space, and nothing about it symmetric: an original double-sided
// liquid cold plate core, machined from one block of copper, that cools
// a power module pressed on each face. Coolant runs between the pins on
// both faces at once.
//
//   the outline is an uneven polygon with lobes of different sizes and
//   three concave bites; two barbed coolant ports stand on lobes at
//   opposite corners, two mounting holes in the others;
//   the top face carries pins in wavy rows that bend, close up and
//   spread apart like streamlines, sized by the heat of the module above;
//   the bottom face carries a different pattern: sunflower spirals under
//   six power dies of different sizes, placed unevenly, and random darts
//   over the rest;
//   on both faces the hotter it is, the thinner, denser and taller the
//   pins and the more often they step (two to four times); every pin
//   has a cone at its root and a sphere on its tip (eight, ten or twelve
//   curved faces a pin).
//
// The pins of each face are joined to each other in a balanced tree and
// to the core once.
//
//   cad_dual_cold_plate <out directory> [--pictures]
//
// Writes dual_cold_plate.step, dual_cold_plate.stl, pictures and films.
// With --pictures only the pictures.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "assembly_kit.hpp"
#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using namespace showcase;
using namespace assembly;

namespace {

const Vec3 kCopper{0.86, 0.55, 0.40};
const char* const kName = "dual cold plate copper alloy";

Making making{{
                  {kName, "双面冷板芯", "不对称的多边形板芯,大小不一的凸耳", kCopper},
              },
              {
                  {"outline", "切出三处内凹圆弧"},
                  {"top pins", "在顶面沿弯曲、收拢又散开的流线排布散热针"},
                  {"bottom pins", "在底面按六颗功率芯片做向日葵螺旋,其余随机散布"},
                  {"ports", "做出两个带倒刺的冷却液接口和两个安装孔"},
              },
              {
                  {kName, "top pins"},
              }};

// The core is z = -4 .. 4; the top pins stand on z = 4, the bottom pins
// hang from z = -4. Millimetres; about x 0 .. 400, y 0 .. 300.
const double kHalf = 4.0;
const std::vector<Vec2> kOutline{{0.0, 30.0},   {40.0, 0.0},    {250.0, 0.0},   {270.0, 18.0}, {390.0, 18.0}, {400.0, 40.0}, {400.0, 210.0},
                                 {360.0, 280.0}, {300.0, 280.0}, {285.0, 300.0}, {120.0, 300.0}, {95.0, 276.0}, {30.0, 276.0}, {0.0, 240.0}};
struct Disc {
    Vec2 c;
    double r;
};
const std::vector<Disc> kLobes{{{16.0, 16.0}, 20.0}, {{392.0, 262.0}, 22.0}, {{200.0, 302.0}, 14.0}, {{402.0, 110.0}, 12.0}};
const std::vector<Disc> kBites{{{150.0, -20.0}, 32.0}, {{-14.0, 150.0}, 30.0}, {{330.0, 295.0}, 24.0}};

std::size_t curvedFaces(const brep::Body& b) {
    std::size_t n = 0;
    for (const brep::Face& f : b.faces) n += f.surface.type != brep::SurfaceType::Plane ? 1 : 0;
    return n;
}

brep::Body unionTree(std::vector<brep::Body> v) {
    while (v.size() > 1) {
        std::vector<brep::Body> next;
        for (std::size_t i = 0; i + 1 < v.size(); i += 2) next.push_back(v[i] | v[i + 1]);
        if (v.size() % 2 == 1) next.push_back(v.back());
        v = std::move(next);
    }
    return v.front();
}

double gauss(double x, double y, double cx, double cy, double sx, double sy) {
    const double dx = (x - cx) / sx, dy = (y - cy) / sy;
    return std::exp(-0.5 * (dx * dx + dy * dy));
}

// The heat of the module on top: two large dies and a strip of diodes.
double heatTop(double x, double y) {
    double q = 1.0 * gauss(x, y, 140.0, 150.0, 40.0, 30.0) + 0.85 * gauss(x, y, 288.0, 172.0, 30.0, 26.0);
    q += 0.55 * gauss(x, y, 215.0, 60.0, 70.0, 10.0);
    q += 0.05 * std::sin(x / 17.0 - y / 11.0);
    return std::clamp(q, 0.0, 1.0);
}

struct Die {
    Vec2 c;
    double sigma, weight;
};
const std::vector<Die> kDies{{{95.0, 90.0}, 20.0, 1.0}, {{178.0, 96.0}, 17.0, 0.9}, {{118.0, 205.0}, 22.0, 0.85}, {{245.0, 150.0}, 26.0, 1.0}, {{318.0, 220.0}, 15.0, 0.7}, {{305.0, 78.0}, 13.0, 0.6}};

// The heat of the module underneath: six power dies.
double heatBottom(double x, double y) {
    double q = 0.0;
    for (const Die& d : kDies) q += d.weight * gauss(x, y, d.c.x, d.c.y, d.sigma, d.sigma);
    q += 0.05 * std::sin(x / 13.0 + y / 19.0);
    return std::clamp(q, 0.0, 1.0);
}

double segmentDistance(const Vec2& p, const Vec2& a, const Vec2& b) {
    const double vx = b.x - a.x, vy = b.y - a.y;
    const double t = std::clamp(((p.x - a.x) * vx + (p.y - a.y) * vy) / (vx * vx + vy * vy), 0.0, 1.0);
    return std::hypot(p.x - a.x - t * vx, p.y - a.y - t * vy);
}

bool inPolygon(const Vec2& p, const std::vector<Vec2>& poly) {
    bool in = false;
    for (std::size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
        if ((poly[i].y > p.y) != (poly[j].y > p.y) && p.x < (poly[j].x - poly[i].x) * (p.y - poly[i].y) / (poly[j].y - poly[i].y) + poly[i].x) in = !in;
    }
    return in;
}

// Whether a pin reaching `reach` from its axis fits at p, 3 mm clear of
// every edge and of the ports and holes in the lobes.
bool fits(const Vec2& p, double reach) {
    const double m = 3.0 + reach;
    bool in = false;
    if (inPolygon(p, kOutline)) {
        in = true;
        for (std::size_t i = 0; i < kOutline.size(); ++i) in = in && segmentDistance(p, kOutline[i], kOutline[(i + 1) % kOutline.size()]) >= m;
    }
    for (const Disc& l : kLobes) in = in || std::hypot(p.x - l.c.x, p.y - l.c.y) <= l.r - m;
    if (!in) return false;
    for (const Disc& b : kBites) {
        if (std::hypot(p.x - b.c.x, p.y - b.c.y) < b.r + m) return false;
    }
    for (const Disc& l : kLobes) {
        if (std::hypot(p.x - l.c.x, p.y - l.c.y) < 9.0 + 1.5 + reach) return false;
    }
    return true;
}

struct Pin {
    Vec2 at;
    double rb, h;
    int steps;
};

double reachOf(double rb) { return rb + 0.2; }

struct Spot {
    Vec2 p;
    double maxReach;  // spots laid out on a pattern cap the pin to their spacing
};

// Random darts over the whole face, after the patterned spots.
void addDarts(std::vector<Spot>& spots, unsigned seed) {
    std::mt19937 random(seed);
    std::uniform_real_distribution<double> jitter(-0.3, 0.3);
    std::vector<Spot> darts;
    for (double y = -5.0; y < 310.0; y += 0.6) {
        for (double x = -5.0; x < 410.0; x += 0.6) darts.push_back({{x + jitter(random), y + jitter(random)}, 9.0});
    }
    std::shuffle(darts.begin(), darts.end(), random);
    spots.insert(spots.end(), darts.begin(), darts.end());
}

// Accept each spot whose pin stands clear of every pin already placed:
// the hotter, the thinner the pin and the smaller the gap.
std::vector<Pin> accept(const std::vector<Spot>& spots, double (*heat)(double, double), double tallest) {
    const double cell = 3.0, x0 = -30.0, y0 = -30.0;
    const int nx = 160, ny = 125;
    std::vector<std::vector<int>> hash(static_cast<std::size_t>(nx * ny));
    std::vector<Pin> pins;
    for (const Spot& s : spots) {
        const double q = heat(s.p.x, s.p.y);
        double rb = 0.4 + 0.3 * (1.0 - q);
        const double gap = 0.25 + 0.35 * (1.0 - q);
        rb = std::min(rb, s.maxReach - 0.2);
        if (rb < 0.36) continue;
        const double reach = reachOf(rb);
        if (!fits(s.p, reach)) continue;
        const int cx = static_cast<int>((s.p.x - x0) / cell), cy = static_cast<int>((s.p.y - y0) / cell);
        bool clear = true;
        for (int j = cy - 2; j <= cy + 2 && clear; ++j) {
            for (int i = cx - 2; i <= cx + 2 && clear; ++i) {
                if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
                for (const int k : hash[static_cast<std::size_t>(j * nx + i)]) {
                    const Pin& o = pins[static_cast<std::size_t>(k)];
                    if (std::hypot(o.at.x - s.p.x, o.at.y - s.p.y) < reach + reachOf(o.rb) + gap) {
                        clear = false;
                        break;
                    }
                }
            }
        }
        if (!clear) continue;
        const double h = std::max(3.5, 3.5 + tallest * q + 1.0 * std::sin(s.p.x / 21.0) * std::cos(s.p.y / 27.0));
        hash[static_cast<std::size_t>(cy * nx + cx)].push_back(static_cast<int>(pins.size()));
        pins.push_back({s.p, rb, h, 2 + (q > 0.25 ? 1 : 0) + (q > 0.6 ? 1 : 0)});
    }
    return pins;
}

// The top face: rows that wave, close up and spread, each point along a
// row 1.9 mm from the last, alternate rows shifted half a step.
std::vector<Pin> layOutTop() {
    std::vector<Spot> spots;
    const double step = 1.9;
    for (int j = -20; j < 190; ++j) {
        const double base = 1.72 * j;
        const double shift = 0.5 * step * (j & 1);
        double x = -5.0 + shift;
        while (x < 410.0) {
            const double y = base + 14.0 * std::sin(x / 58.0 + base / 70.0) + 6.0 * std::sin(x / 23.0 - base / 37.0) + 3.0 * std::cos(x / 11.0 + base / 29.0);
            spots.push_back({{x, y}, 9.0});
            // Step along the curve by arc length.
            const double dydx = 14.0 / 58.0 * std::cos(x / 58.0 + base / 70.0) + 6.0 / 23.0 * std::cos(x / 23.0 - base / 37.0) - 3.0 / 11.0 * std::sin(x / 11.0 + base / 29.0);
            x += step / std::sqrt(1.0 + dydx * dydx);
        }
    }
    addDarts(spots, 4242);
    return accept(spots, heatTop, 9.5);
}

// The bottom face: a sunflower spiral under each die (the golden angle
// turns each point from the last, the radius grows with the square root),
// then darts.
std::vector<Pin> layOutBottom() {
    std::vector<Spot> spots;
    const double golden = kPi * (3.0 - std::sqrt(5.0));
    for (const Die& d : kDies) {
        const double spacing = 0.82, d0 = 1.905 * spacing;
        for (int n = 1;; ++n) {
            const double r = spacing * std::sqrt(static_cast<double>(n));
            if (r > 2.4 * d.sigma) break;
            spots.push_back({{d.c.x + r * std::cos(n * golden), d.c.y + r * std::sin(n * golden)}, 0.5 * (d0 - 0.25)});
        }
    }
    addDarts(spots, 777);
    return accept(spots, heatBottom, 8.5);
}

// A pin standing up from z = 0: a cone at its root, a cylinder stepped
// down two to four times by short cones, a cone at the top and a sphere
// on the tip. Hanging down (`down`), the same pin mirrored.
brep::Body pinBody(const Pin& p, bool down) {
    const double rb = p.rb, h = p.h;
    std::vector<Vec2> profile{{0.0, -0.6}, {rb + 0.2, -0.6}, {rb + 0.2, -0.25}, {rb, 0.3}};
    double r = rb;
    for (int k = 1; k <= p.steps; ++k) {
        const double z = h * (0.25 + 0.17 * (k - 1)), next = rb * (k == 1 ? 0.8 : (k == 2 ? 0.66 : (k == 3 ? 0.54 : 0.44)));
        profile.push_back({r, z});
        profile.push_back({next, z + 1.2 * (r - next)});
        r = next;
    }
    profile.push_back({r, h - 0.8 * r});
    profile.push_back({0.7 * r, h});
    profile.push_back({0.0, h});
    if (down) {
        for (Vec2& q : profile) q.y = -q.y;
        std::reverse(profile.begin(), profile.end());
    }
    return brep::revolve(profile) | brep::makeSphere(0.75 * r).translated({0.0, 0.0, down ? -h : h});
}

std::size_t topCount = 0, bottomCount = 0;

brep::Body face(bool down) {
    const std::vector<Pin> pins = down ? layOutBottom() : layOutTop();
    std::size_t byKind[5] = {0, 0, 0, 0, 0};
    for (const Pin& p : pins) ++byKind[p.steps];
    std::printf("[%6.1f s] %s: %zu pins laid out: %zu stepped twice, %zu three times, %zu four times (about %zu curved faces)\n", seconds(), down ? "bottom" : "top",
                pins.size(), byKind[2], byKind[3], byKind[4], 8 * byKind[2] + 10 * byKind[3] + 12 * byKind[4]);
    std::vector<brep::Body> all;
    all.reserve(pins.size());
    for (const Pin& p : pins) all.push_back(pinBody(p, down).translated({p.at.x, p.at.y, down ? -kHalf : kHalf}));
    (down ? bottomCount : topCount) = all.size();
    brep::Body joined = unionTree(all);
    std::printf("[%6.1f s] %zu %s pins joined: %zu faces\n", seconds(), all.size(), down ? "bottom" : "top", joined.faces.size());
    return joined;
}

brep::Body plate() {
    brep::Body core = brep::extrude(kOutline, 2.0 * kHalf).translated({0.0, 0.0, -kHalf});
    for (const Disc& l : kLobes) core = core | brep::makeCylinder(l.r, 2.0 * kHalf).translated({l.c.x, l.c.y, -kHalf});
    core = step(kName, "outline", core, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (const Disc& d : kBites) tools.push_back(brep::makeCylinder(d.r, 2.0 * kHalf + 2.0).translated({d.c.x, d.c.y, -kHalf - 1.0}));
        return b - unionTree(tools);
    });
    core = step(kName, "top pins", core, [](const brep::Body& b) { return b | face(false); });
    core = step(kName, "bottom pins", core, [](const brep::Body& b) { return b | face(true); });
    core = step(kName, "ports", core, [](const brep::Body& b) {
        std::vector<brep::Body> bosses, holes;
        // Barbed hose ports on the two big lobes, a boss below each too.
        for (const Disc& l : {kLobes[0], kLobes[1]}) {
            bosses.push_back(brep::revolve({{0.0, kHalf - 0.5}, {8.0, kHalf - 0.5}, {8.0, 9.0}, {6.5, 10.5}, {6.5, 12.0}, {7.4, 13.5}, {6.5, 14.2}, {6.5, 16.0}, {0.0, 16.0}})
                                 .translated({l.c.x, l.c.y, 0.0}));
            bosses.push_back(brep::revolve({{0.0, -kHalf - 3.0}, {8.4, -kHalf - 3.0}, {9.0, -kHalf - 2.4}, {9.0, -kHalf + 0.5}, {0.0, -kHalf + 0.5}}).translated({l.c.x, l.c.y, 0.0}));
            holes.push_back(brep::revolve({{0.0, -kHalf - 1.5}, {4.2, -kHalf - 1.5}, {4.2, 17.0}, {0.0, 17.0}}).translated({l.c.x, l.c.y, 0.0}));
        }
        // Counterbored mounting holes through the two small lobes.
        for (const Disc& l : {kLobes[2], kLobes[3]}) {
            holes.push_back(brep::revolve({{0.0, -kHalf - 1.0}, {2.6, -kHalf - 1.0}, {2.6, 1.0}, {4.6, 1.0}, {4.6, kHalf - 0.4}, {5.0, kHalf}, {5.0, kHalf + 1.0}, {0.0, kHalf + 1.0}})
                                .translated({l.c.x, l.c.y, 0.0}));
        }
        return (b | unionTree(bosses)) - unionTree(holes);
    });
    return core;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kRows{"dual_cold_plate_rows.png", {215.0, 150.0, 8.0}, 60.0, -70.0, 50.0};
const Look kTop{"dual_cold_plate_top.png", {200.0, 150.0, 0.0}, 450.0, -90.0, 89.0};
const Look kBottom{"dual_cold_plate_bottom.png", {200.0, 150.0, 0.0}, 450.0, -90.0, -89.0};
const Look kSpiral{"dual_cold_plate_spiral.png", {245.0, 150.0, -8.0}, 70.0, -60.0, -50.0};

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <out directory> [--pictures]\n", argv[0]);
        return 2;
    }
    const std::string directory = argv[1];
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    const bool picturesOnly = argc > 2 && std::string(argv[2]) == "--pictures";
    try {
        making.watch();
        add(kName, plate(), kCopper);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu top pins, %zu bottom pins, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), topCount, bottomCount,
                    faces, curved, part.edges.size(), part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/dual_cold_plate.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/dual_cold_plate_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kCopper}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/dual_cold_plate.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.15 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("dual_cold_plate.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kRows, &kTop}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        for (const Look* l : {&kBottom, &kSpiral}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 双面液冷板芯 · 一个零件,%zu + %zu 根散热针,%zu 个面,其中 %zu 个曲面", topCount, bottomCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 顶面:沿弯曲流线排布的散热针", 6.0, painted);
            aim(kRows.centre, kRows.width, kRows.azimuth, kRows.elevation);
            showcase::record("底面:六颗功率芯片下的向日葵螺旋", 5.0, painted);
            aim(kSpiral.centre, kSpiral.width, kSpiral.azimuth, kSpiral.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 根散热针 · %zu 个面 · %zu 个曲面", topCount + bottomCount, faces, curved);
            makeFilm(directory, "dual_cold_plate", painted, text);
            film.on = false;
            makeShowcase(directory, "dual_cold_plate", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

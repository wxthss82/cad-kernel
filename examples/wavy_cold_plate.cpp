// One part with twice the curved faces of the double-sided cold plate in
// about the same space: an original double-sided liquid cold plate core
// of copper whose pins are wavy. Each pin swells and necks eight to ten
// times up its height, the way turbulator pin fins break up the coolant
// flowing past them, so every pin carries nineteen to twenty-three curved
// faces. Nothing about it is symmetric.
//
//   the outline is an uneven polygon with lobes of different sizes and
//   concave bites; two barbed coolant ports stand on lobes at opposite
//   corners, two counterbored mounting holes in the others;
//   the top face carries pins on ripple rings spreading from three hot
//   spots of different strength, the rings of one crossing the rings of
//   the next, and random darts over the rest;
//   the bottom face carries pins in wavy rows running on a slant, and
//   random darts;
//   on both faces the hotter it is, the thinner, denser and taller the
//   pins and the more waves they have; every pin has a cone at its root,
//   cones that swell and neck up its height, a cone at the top and a
//   sphere on its tip.
//
// The ports are made first, while the core is small; then the pins of
// both faces are joined to each other in a balanced tree and to the core
// in one boolean.
//
//   cad_wavy_cold_plate <out directory> [--pictures] [--trial]
//
// Writes wavy_cold_plate.step, wavy_cold_plate.stl, pictures and films.
// With --pictures only the pictures; --trial lays pins in one corner only,
// to check a change quickly. With CAD_RENDER_EXPORT set it also writes
// wavy_cold_plate_render_*.ply for tools/render_film.py, then goes on.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <random>
#include <stdexcept>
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
const char* const kName = "wavy cold plate copper alloy";

Making making{{
                  {kName, "波纹针双面冷板芯", "不对称的多边形板芯,大小不一的凸耳", kCopper},
              },
              {
                  {"outline", "切出内凹圆弧"},
                  {"ports", "做出两个带倒刺的冷却液接口和两个安装孔"},
                  {"pins", "两面立起波纹散热针:顶面是交错的涟漪圆环,底面是斜向波浪行"},
              },
              {
                  {kName, "pins"},
              }};

bool trial = false;

// The core is z = -4 .. 4; the top pins stand on z = 4, the bottom pins
// hang from z = -4. Millimetres; about x 0 .. 410, y 0 .. 300.
const double kHalf = 4.0;
const std::vector<Vec2> kOutline{{0.0, 55.0},    {28.0, 12.0},  {120.0, 0.0},   {300.0, 0.0},   {345.0, 22.0}, {410.0, 22.0},
                                 {410.0, 190.0}, {380.0, 230.0}, {380.0, 300.0}, {160.0, 300.0}, {130.0, 270.0}, {20.0, 270.0}, {0.0, 220.0}};
struct Disc {
    Vec2 c;
    double r;
};
// Lobes 0 and 1 carry the ports, 2 and 3 the mounting holes.
const std::vector<Disc> kLobes{{{24.0, 286.0}, 22.0}, {{392.0, 8.0}, 20.0}, {{388.0, 262.0}, 13.0}, {{12.0, 20.0}, 15.0}};
const std::vector<Disc> kBites{{{210.0, -16.0}, 28.0}, {{426.0, 110.0}, 26.0}, {{270.0, 318.0}, 34.0}, {{-20.0, 140.0}, 24.0}};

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

struct Ripple {
    Vec2 c;
    double sigma, weight, reach;
};
// Three hot spots of the module on top, of different size and strength.
const std::vector<Ripple> kRipples{{{120.0, 170.0}, 38.0, 1.0, 95.0}, {{285.0, 105.0}, 30.0, 0.9, 80.0}, {{300.0, 235.0}, 20.0, 0.6, 50.0}};

double heatTop(double x, double y) {
    double q = 0.0;
    for (const Ripple& r : kRipples) q += r.weight * gauss(x, y, r.c.x, r.c.y, r.sigma, r.sigma);
    q += 0.05 * std::sin(x / 15.0 + y / 23.0);
    return std::clamp(q, 0.0, 1.0);
}

// The module underneath: a long die across the middle and two small ones.
double heatBottom(double x, double y) {
    double q = 1.0 * gauss(x, y, 200.0, 140.0, 85.0, 22.0) + 0.75 * gauss(x, y, 70.0, 70.0, 20.0, 26.0) + 0.65 * gauss(x, y, 345.0, 215.0, 18.0, 18.0);
    q += 0.05 * std::cos(x / 19.0 - y / 13.0);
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
    if (trial && (p.x > 70.0 || p.y > 110.0 || p.y < 40.0)) return false;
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
    int waves;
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
        for (double x = -5.0; x < 420.0; x += 0.6) darts.push_back({{x + jitter(random), y + jitter(random)}, 9.0});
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
        double rb = 0.42 + 0.3 * (1.0 - q);
        const double gap = 0.25 + 0.35 * (1.0 - q);
        rb = std::min(rb, s.maxReach - 0.2);
        if (rb < 0.38) continue;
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
        const double h = std::max(4.5, 4.5 + tallest * q + 1.0 * std::sin(s.p.x / 19.0) * std::cos(s.p.y / 31.0));
        hash[static_cast<std::size_t>(cy * nx + cx)].push_back(static_cast<int>(pins.size()));
        pins.push_back({s.p, rb, h, 8 + (q > 0.25 ? 1 : 0) + (q > 0.6 ? 1 : 0)});
    }
    return pins;
}

// The top face: rings around each hot spot, 1.75 mm apart, each point
// along a ring 1.9 mm from the last and every ring turned a little from
// the one inside it; the strongest spot lays its rings first.
std::vector<Pin> layOutTop() {
    std::vector<Spot> spots;
    const double pitch = 1.75, step = 1.9;
    for (const Ripple& c : kRipples) {
        spots.push_back({c.c, 9.0});
        for (int k = 1; k * pitch <= c.reach; ++k) {
            const double r = k * pitch;
            const int n = std::max(6, static_cast<int>(std::floor(2.0 * kPi * r / step)));
            const double turn = 0.37 * k;
            for (int i = 0; i < n; ++i) {
                const double a = turn + 2.0 * kPi * i / n;
                spots.push_back({{c.c.x + r * std::cos(a), c.c.y + r * std::sin(a)}, 9.0});
            }
        }
    }
    addDarts(spots, 2718);
    return accept(spots, heatTop, 8.5);
}

// The bottom face: wavy rows running on a slant of about 30 degrees,
// alternate rows shifted half a step.
std::vector<Pin> layOutBottom() {
    std::vector<Spot> spots;
    const double step = 1.9, ca = std::cos(0.52), sa = std::sin(0.52);
    for (int j = -140; j < 230; ++j) {
        const double base = 1.72 * j;
        double u = -260.0 + 0.5 * step * (j & 1);
        while (u < 520.0) {
            const double v = base + 9.0 * std::sin(u / 41.0 + base / 53.0) + 4.0 * std::sin(u / 17.0 - base / 31.0);
            const Vec2 p{u * ca - v * sa, u * sa + v * ca};
            if (p.x > -10.0 && p.x < 420.0 && p.y > -10.0 && p.y < 310.0) spots.push_back({p, 9.0});
            const double dvdu = 9.0 / 41.0 * std::cos(u / 41.0 + base / 53.0) + 4.0 / 17.0 * std::cos(u / 17.0 - base / 31.0);
            u += step / std::sqrt(1.0 + dvdu * dvdu);
        }
    }
    addDarts(spots, 3141);
    return accept(spots, heatBottom, 7.5);
}

// A pin standing up from z = 0: a cone at its root, then `waves` times a
// cone necking in and a cone swelling out again, tapering as it rises, a
// cone at the top and a sphere on its tip. Hanging down (`down`), the same
// pin mirrored. Curved faces: 2 * waves + 3.
brep::Body pinBody(const Pin& p, bool down) {
    const double rb = p.rb, h = p.h;
    std::vector<Vec2> profile{{0.0, -0.6}, {rb + 0.2, -0.6}, {rb + 0.2, -0.25}, {rb, 0.3}};
    const double top = 0.62 * rb;  // radius of the last swell
    const double z0 = 0.3, z1 = h - 1.1 * top, pitch = (z1 - z0) / p.waves;
    double r = rb;
    for (int i = 1; i <= p.waves; ++i) {
        const double swell = rb + (top - rb) * i / p.waves;
        profile.push_back({0.74 * 0.5 * (r + swell), z0 + pitch * (i - 0.5)});
        profile.push_back({swell, z0 + pitch * i});
        r = swell;
    }
    profile.push_back({0.6 * r, h});
    profile.push_back({0.0, h});
    if (down) {
        for (Vec2& q : profile) q.y = -q.y;
        std::reverse(profile.begin(), profile.end());
    }
    return brep::revolve(profile) | brep::makeSphere(0.66 * r).translated({0.0, 0.0, down ? -h : h});
}

std::size_t topCount = 0, bottomCount = 0;

std::vector<brep::Body> pinsOf(bool down) {
    const std::vector<Pin> pins = down ? layOutBottom() : layOutTop();
    std::size_t byWaves[11] = {};
    std::size_t expected = 0;
    for (const Pin& p : pins) ++byWaves[p.waves], expected += 2 * p.waves + 3;
    std::printf("[%6.1f s] %s: %zu pins laid out: %zu with 8 waves, %zu with 9, %zu with 10 (about %zu curved faces)\n", seconds(), down ? "bottom" : "top", pins.size(),
                byWaves[8], byWaves[9], byWaves[10], expected);
    std::vector<brep::Body> all;
    all.reserve(pins.size());
    for (const Pin& p : pins) all.push_back(pinBody(p, down).translated({p.at.x, p.at.y, down ? -kHalf : kHalf}));
    (down ? bottomCount : topCount) = all.size();
    return all;
}

brep::Body plate() {
    brep::Body core = brep::extrude(kOutline, 2.0 * kHalf).translated({0.0, 0.0, -kHalf});
    for (const Disc& l : kLobes) core = core | brep::makeCylinder(l.r, 2.0 * kHalf).translated({l.c.x, l.c.y, -kHalf});
    core = step(kName, "outline", core, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (const Disc& d : kBites) tools.push_back(brep::makeCylinder(d.r, 2.0 * kHalf + 2.0).translated({d.c.x, d.c.y, -kHalf - 1.0}));
        return b - unionTree(tools);
    });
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
    core = step(kName, "pins", core, [](const brep::Body& b) {
        std::vector<brep::Body> all = pinsOf(false);
        std::vector<brep::Body> bottom = pinsOf(true);
        all.insert(all.end(), std::make_move_iterator(bottom.begin()), std::make_move_iterator(bottom.end()));
        const brep::Body joined = unionTree(std::move(all));
        std::printf("[%6.1f s] %zu pins joined: %zu faces\n", seconds(), topCount + bottomCount, joined.faces.size());
        return b | joined;
    });
    return core;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kRipple{"wavy_cold_plate_ripples.png", {120.0, 170.0, 8.0}, 55.0, -70.0, 50.0};
const Look kTop{"wavy_cold_plate_top.png", {205.0, 150.0, 0.0}, 460.0, -90.0, 89.0};
const Look kBottom{"wavy_cold_plate_bottom.png", {205.0, 150.0, 0.0}, 460.0, -90.0, -89.0};
const Look kPins{"wavy_cold_plate_pins.png", {200.0, 140.0, -8.0}, 26.0, -60.0, -25.0};

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <out directory> [--pictures] [--trial]\n", argv[0]);
        return 2;
    }
    const std::string directory = argv[1];
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    bool picturesOnly = false;
    for (int i = 2; i < argc; ++i) {
        picturesOnly = picturesOnly || std::string(argv[i]) == "--pictures";
        trial = trial || std::string(argv[i]) == "--trial";
    }
    // Every lobe must overlap the outline, or it would float as a separate piece.
    for (const Disc& l : kLobes) {
        double d = 1e9;
        for (std::size_t i = 0; i < kOutline.size(); ++i) d = std::min(d, segmentDistance(l.c, kOutline[i], kOutline[(i + 1) % kOutline.size()]));
        if (!inPolygon(l.c, kOutline) && d > l.r - 3.0) {
            std::fprintf(stderr, "a lobe at (%.0f, %.0f) does not reach the outline\n", l.c.x, l.c.y);
            return 1;
        }
    }
    try {
        making.watch();
        add(kName, plate(), kCopper);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu top pins, %zu bottom pins, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), topCount, bottomCount,
                    faces, curved, part.edges.size(), part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/wavy_cold_plate.step");
        // The pins are half a millimetre across: 24 steps a turn are plenty
        // and keep the mesh a size Blender can hold.
        std::vector<TriMesh> meshes;
        for (const int n : {24, 30, 36}) {
            try {
                meshes = {part.tessellate(n).triangulate()};
                break;
            } catch (const std::exception& e) {
                std::printf("tessellating at %d steps a turn failed: %s\n", n, e.what());
            }
        }
        if (meshes.empty()) throw std::runtime_error("could not tessellate the part");
        std::printf("[%6.1f s] mesh: %zu triangles\n", seconds(), meshes.front().triangles.size());
        exportForRender(meshes, directory + "/wavy_cold_plate_render");
        const std::vector<Painted> painted{{meshes.front(), kCopper}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/wavy_cold_plate.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.15 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("wavy_cold_plate.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kRipple, &kTop}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        Look pinsLook = kPins;
        if (trial) pinsLook.centre = {40.0, 75.0, -8.0};  // where --trial lays its pins
        for (const Look* l : {&kBottom, static_cast<const Look*>(&pinsLook)}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 波纹针双面冷板芯 · 一个零件,%zu + %zu 根波纹散热针,%zu 个面,其中 %zu 个曲面", topCount, bottomCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 顶面:三个热点的涟漪圆环相互交错", 6.0, painted);
            aim(kRipple.centre, kRipple.width, kRipple.azimuth, kRipple.elevation);
            showcase::record("每根针沿高度八到十次收颈又鼓起", 5.0, painted);
            aim(kPins.centre, kPins.width, kPins.azimuth, kPins.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 根散热针 · %zu 个面 · %zu 个曲面", topCount + bottomCount, faces, curved);
            makeFilm(directory, "wavy_cold_plate", painted, text);
            film.on = false;
            makeShowcase(directory, "wavy_cold_plate", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

// One part with more curved faces still, and nothing about it symmetric:
// an original heat sink for a multi-chip GPU module, machined from one
// block of copper. The chips under it set its shape:
//
//   the outline is an uneven polygon with four rounded mounting lobes of
//   different sizes, two concave bites that clear tall capacitors, a
//   round notch for a cable and a slot for a connector; the pin field is
//   laid out by the heat under it: sunflower spirals over the GPU die,
//   the three memory stacks (the fourth place is empty) and a small hot
//   chip, and random darts thrown over the rest; where it is hot the
//   pins are thin, dense and tall, where it is cool they
//   are thicker, sparser and shorter; every pin has a cone at its root,
//   steps once, twice or three times by the heat, and ends in a sphere
//   (six, eight or ten curved faces a pin); bosses
//   with counterbored holes stand in the lobes; underneath, raised pads
//   of different heights meet each chip.
//
// The pins are joined to each other in a balanced tree and to the base
// once.
//
//   cad_gpu_cooler <out directory> [--pictures]
//
// Writes gpu_cooler.step, gpu_cooler.stl, pictures and films. With
// --pictures only the pictures.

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

const Vec3 kCopper{0.85, 0.52, 0.36};
const char* const kName = "gpu cooler copper alloy";

Making making{{
                  {kName, "散热器", "不对称的多边形底板,四个大小不一的安装凸耳", kCopper},
              },
              {
                  {"outline", "切出两处让开电容的内凹圆弧、走线圆缺口和连接器槽"},
                  {"pads", "在底面做出贴合各芯片、高低不一的导热凸台"},
                  {"pins", "按芯片热分布长出全部散热针:热处细、密、高,台阶多;冷处粗、疏、矮"},
                  {"bosses", "在凸耳上做出安装凸台和沉头孔"},
              },
              {
                  {kName, "pins"},
              }};

// The base is z = -8 .. 0, the pins stand on z = 0. Millimetres; the
// plate spans about x 0 .. 420, y 0 .. 320.
const std::vector<Vec2> kOutline{{20.0, 0.0}, {300.0, 0.0}, {345.0, 30.0}, {420.0, 30.0}, {420.0, 250.0}, {378.0, 320.0}, {60.0, 320.0}, {0.0, 268.0}, {0.0, 40.0}};
struct Disc {
    Vec2 c;
    double r;
};
const std::vector<Disc> kLobes{{{14.0, 14.0}, 20.0}, {{414.0, 36.0}, 16.0}, {{384.0, 310.0}, 17.0}, {{52.0, 312.0}, 14.0}};
const std::vector<Disc> kBites{{{215.0, -22.0}, 40.0}, {{438.0, 165.0}, 32.0}, {{6.0, 164.0}, 22.0}};
const double kSlotX0 = 150.0, kSlotX1 = 230.0, kSlotY0 = 305.0;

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

// The heat under the plate, 0 (cool) to 1 (the hottest).
double heat(double x, double y) {
    double q = 1.0 * gauss(x, y, 170.0, 175.0, 42.0, 34.0);                                                                       // the GPU die
    q += 0.8 * (gauss(x, y, 95.0, 238.0, 16.0, 20.0) + gauss(x, y, 95.0, 118.0, 16.0, 20.0) + gauss(x, y, 258.0, 242.0, 16.0, 20.0));  // memory
    q += 0.6 * gauss(x, y, 352.0, 60.0, 42.0, 11.0);                                                                              // the VRM strip
    q += 0.65 * gauss(x, y, 330.0, 250.0, 11.0, 11.0);                                                                             // a small hot chip
    q += 0.04 * std::sin(x / 13.0 + y / 17.0);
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
// every edge and of the bosses.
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
    if (p.x > kSlotX0 - m && p.x < kSlotX1 + m && p.y > kSlotY0 - m) return false;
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

// The root collar reaches 0.2 beyond the pin's radius.
double reachOf(double rb) { return rb + 0.2; }

std::vector<Pin> layOut() {
    struct Spot {
        Vec2 p;
        double maxReach;  // spiral spots cap the pin to their spacing
    };
    std::vector<Spot> spots;
    // Sunflower spirals over the hot chips: the golden angle turns each
    // point from the last, the radius grows with the square root.
    struct Spiral {
        Vec2 c;
        double spacing, radius;
    };
    const double golden = kPi * (3.0 - std::sqrt(5.0));
    for (const Spiral& s : std::vector<Spiral>{{{170.0, 175.0}, 0.80, 72.0}, {{330.0, 250.0}, 0.84, 30.0}, {{95.0, 238.0}, 0.86, 30.0}, {{95.0, 118.0}, 0.86, 30.0}, {{258.0, 242.0}, 0.86, 30.0}}) {
        const double d = 1.905 * s.spacing;  // the neighbour distance of the spiral
        for (int n = 1;; ++n) {
            const double r = s.spacing * std::sqrt(static_cast<double>(n));
            if (r > s.radius) break;
            spots.push_back({{s.c.x + r * std::cos(n * golden), s.c.y + r * std::sin(n * golden)}, 0.5 * (d - 0.25)});
        }
    }
    // Random darts over the rest.
    std::mt19937 random(20261213);
    std::uniform_real_distribution<double> jitter(-0.3, 0.3);
    std::vector<Spot> darts;
    for (double y = -5.0; y < 330.0; y += 0.6) {
        for (double x = -5.0; x < 430.0; x += 0.6) darts.push_back({{x + jitter(random), y + jitter(random)}, 9.0});
    }
    std::shuffle(darts.begin(), darts.end(), random);
    spots.insert(spots.end(), darts.begin(), darts.end());

    // Accept a spot if its pin stands clear of every pin already placed.
    const double cell = 3.0, x0 = -30.0, y0 = -30.0;
    const int nx = 170, ny = 130;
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
        const double h = std::max(4.0, 4.0 + 14.0 * q + 1.2 * std::sin(s.p.x / 23.0) * std::cos(s.p.y / 31.0));
        hash[static_cast<std::size_t>(cy * nx + cx)].push_back(static_cast<int>(pins.size()));
        pins.push_back({s.p, rb, h, 1 + (q > 0.25 ? 1 : 0) + (q > 0.6 ? 1 : 0)});
    }
    return pins;
}

// A pin: a cone at its root, then a cylinder stepped down once, twice or
// three times by short cones, a cone at the top and a sphere on the tip.
brep::Body pinBody(const Pin& p) {
    const double rb = p.rb, h = p.h;
    std::vector<Vec2> profile{{0.0, -0.6}, {rb + 0.2, -0.6}, {rb + 0.2, -0.25}, {rb, 0.3}};
    double r = rb;
    for (int k = 1; k <= p.steps; ++k) {
        const double z = h * (0.3 + 0.2 * (k - 1)), next = rb * (k == 1 ? 0.8 : (k == 2 ? 0.64 : 0.52));
        profile.push_back({r, z});
        profile.push_back({next, z + 1.2 * (r - next)});
        r = next;
    }
    profile.push_back({r, h - 0.8 * r});
    profile.push_back({0.7 * r, h});
    profile.push_back({0.0, h});
    return brep::revolve(profile) | brep::makeSphere(0.75 * r).translated({0.0, 0.0, h});
}

std::size_t pinCount = 0;

brep::Body cooler() {
    brep::Body base = brep::extrude(kOutline, 8.0).translated({0.0, 0.0, -8.0});
    for (const Disc& l : kLobes) base = base | brep::makeCylinder(l.r, 8.0).translated({l.c.x, l.c.y, -8.0});
    base = step(kName, "outline", base, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (const Disc& d : kBites) tools.push_back(brep::makeCylinder(d.r, 10.0).translated({d.c.x, d.c.y, -9.0}));
        tools.push_back(brep::makeBox({kSlotX1 - kSlotX0, 40.0, 10.0}, {0.5 * (kSlotX0 + kSlotX1), kSlotY0 + 20.0, -4.0}));
        return b - unionTree(tools);
    });
    base = step(kName, "pads", base, [](const brep::Body& b) {
        std::vector<brep::Body> pads;
        pads.push_back(brep::makeBox({70.0, 60.0, 2.5}, {170.0, 175.0, -8.75}));  // the GPU die, 2 mm proud
        for (const Vec2& c : std::vector<Vec2>{{95.0, 238.0}, {95.0, 118.0}, {258.0, 242.0}}) pads.push_back(brep::makeBox({20.0, 28.0, 2.0}, {c.x, c.y, -8.5}));
        pads.push_back(brep::makeBox({100.0, 16.0, 1.5}, {350.0, 60.0, -8.25}));  // the VRMs
        pads.push_back(brep::makeBox({22.0, 22.0, 2.8}, {330.0, 250.0, -8.9}));   // the small chip
        return b | unionTree(pads);
    });
    base = step(kName, "pins", base, [](const brep::Body& b) {
        const std::vector<Pin> pins = layOut();
        std::size_t byKind[4] = {0, 0, 0, 0};
        for (const Pin& p : pins) ++byKind[p.steps];
        std::printf("[%6.1f s] %zu pins laid out: %zu stepped once, %zu twice, %zu three times (about %zu curved faces)\n", seconds(), pins.size(), byKind[1], byKind[2],
                    byKind[3], 6 * byKind[1] + 8 * byKind[2] + 10 * byKind[3]);
        std::vector<brep::Body> all;
        all.reserve(pins.size());
        for (const Pin& p : pins) all.push_back(pinBody(p).translated({p.at.x, p.at.y, 0.0}));
        pinCount = all.size();
        brep::Body joined = unionTree(all);
        std::printf("[%6.1f s] %zu pins joined: %zu faces\n", seconds(), pinCount, joined.faces.size());
        return b | joined;
    });
    base = step(kName, "bosses", base, [](const brep::Body& b) {
        std::vector<brep::Body> bosses, holes;
        for (const Disc& l : kLobes) {
            bosses.push_back(brep::revolve({{0.0, -0.5}, {9.0, -0.5}, {9.0, 3.4}, {8.4, 4.0}, {0.0, 4.0}}).translated({l.c.x, l.c.y, 0.0}));
            holes.push_back(brep::revolve({{0.0, -11.0}, {2.7, -11.0}, {2.7, 0.5}, {4.8, 0.5}, {4.8, 3.6}, {5.2, 4.0}, {5.2, 5.0}, {0.0, 5.0}}).translated({l.c.x, l.c.y, 0.0}));
        }
        return (b | unionTree(bosses)) - unionTree(holes);
    });
    return base;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kGpu{"gpu_cooler_spiral.png", {170.0, 175.0, 10.0}, 70.0, -60.0, 55.0};
const Look kEdge{"gpu_cooler_edge.png", {300.0, 60.0, 6.0}, 90.0, -110.0, 25.0};
const Look kTop{"gpu_cooler_top.png", {210.0, 160.0, 0.0}, 470.0, -90.0, 89.0};
const Look kUnder{"gpu_cooler_under.png", {210.0, 160.0, -8.0}, 470.0, -60.0, -45.0};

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
        add(kName, cooler(), kCopper);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu pins, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), pinCount, faces, curved, part.edges.size(),
                    part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/gpu_cooler.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/gpu_cooler_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kCopper}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/gpu_cooler.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.15 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("gpu_cooler.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kGpu, &kEdge, &kTop}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kUnder.file, kUnder.centre, kUnder.width, kUnder.azimuth, kUnder.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 多芯片模组散热器 · 一个零件,%zu 根散热针,%zu 个面,其中 %zu 个曲面", pinCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ GPU 上方的向日葵螺旋:越热越细、越密、越高,台阶越多,针尖是球面", 6.0, painted);
            aim(kGpu.centre, kGpu.width, kGpu.azimuth, kGpu.elevation);
            showcase::record("俯视:螺旋、随机散布和不对称的外形", 5.0, painted);
            aim(kTop.centre, kTop.width, kTop.azimuth, kTop.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 根散热针 · %zu 个面 · %zu 个曲面", pinCount, faces, curved);
            makeFilm(directory, "gpu_cooler", painted, text);
            film.on = false;
            makeShowcase(directory, "gpu_cooler", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

// One part with more curved faces still: an original wafer pin chuck, the
// vacuum table that holds a 300 mm silicon wafer flat in a lithography
// or inspection tool. The wafer rests on the tops of tens of thousands of
// tiny pins, so little of it touches and a speck of dust cannot lift it.
// Machined from a ceramic block, 330 mm across. A single solid:
//
//   a disc turned with a lower flange, chamfered edges and three raised
//   seal lands that split the vacuum into zones; support pins 1.8 mm
//   apart on a triangular grid, each a cone at its root, a 0.6 mm
//   cylinder and a chamfered top (three curved faces a pin); on every
//   seventh grid point a stepped vacuum hole instead of a pin; three
//   lift-pin holes, a vacuum feed in the middle, drilled mounting holes
//   underneath and counterbored bolt holes in the flange.
//
// The pins are joined to each other in a balanced tree and to the disc
// once; then all the holes, joined the same way, are cut once.
//
//   cad_pin_chuck <out directory> [--pictures]
//
// Writes pin_chuck.step, pin_chuck.stl, pictures and films. With
// --pictures only the pictures.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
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

const Vec3 kCeramic{0.80, 0.78, 0.74};
const char* const kName = "pin chuck";

Making making{{
                  {kName, "晶圆吸盘", "带下法兰和三道密封环的圆盘截面绕轴旋转", kCeramic},
              },
              {
                  {"pins", "做出全部支撑针:根部锥面、细圆柱和顶部倒角"},
                  {"vacuum holes", "钻出全部阶梯真空孔、三个顶针孔和中心真空孔"},
                  {"mounting holes", "从底面钻安装孔,在法兰上钻沉头螺栓孔"},
              },
              {
                  {kName, "pins"},
              }};

// The top face is z = 0; pins and lands rise to z = 1; the underside is
// z = -20, the flange's top z = -8. Seal lands at radii 50, 100 and (the
// outer seal) 147.75.
const double kPitch = 1.8, kRowStep = kPitch * 0.8660254037844386, kField = 145.8;
const double kLands[] = {50.0, 100.0, 147.75};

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

std::vector<Vec2> liftPins() {
    std::vector<Vec2> spots;
    for (int k = 0; k < 3; ++k) spots.push_back({75.0 * std::cos(kPi / 2.0 + 2.0 * kPi * k / 3.0), 75.0 * std::sin(kPi / 2.0 + 2.0 * kPi * k / 3.0)});
    return spots;
}

// Every grid point in the field clear of the lands, the lift pins and the
// middle: a pin, or on every seventh point a vacuum hole.
struct Grid {
    std::vector<Vec2> pins, vacuum;
};

Grid grid() {
    Grid g;
    const std::vector<Vec2> lifts = liftPins();
    const int rows = static_cast<int>(kField / kRowStep) + 1, columns = static_cast<int>(kField / kPitch) + 2;
    for (int j = -rows; j <= rows; ++j) {
        const double y = j * kRowStep;
        for (int i = -columns; i <= columns; ++i) {
            const double x = (i + 0.5 * (j & 1)) * kPitch;
            const double r = std::hypot(x, y);
            // The lift-pin and centre holes widen below the top: stay clear
            // of their counterbores, not just their bores.
            if (r > kField || r < 6.5) continue;
            bool clear = std::abs(r - kLands[0]) > 1.6 && std::abs(r - kLands[1]) > 1.6;
            for (const Vec2& l : lifts) clear = clear && std::hypot(x - l.x, y - l.y) > 5.5;
            // Nor over the mounting holes drilled from below.
            for (int k = 0; k < 8; ++k) {
                const double a = 2.0 * kPi * (k + 0.5) / 8.0;
                clear = clear && std::hypot(x - 120.0 * std::cos(a), y - 120.0 * std::sin(a)) > 4.5;
            }
            if (!clear) continue;
            (((i + 2 * j) % 7 + 7) % 7 == 0 ? g.vacuum : g.pins).push_back({x, y});
        }
    }
    return g;
}

std::size_t pinCount = 0, vacuumCount = 0;

brep::Body blank() {
    std::vector<Vec2> p{{0.0, -20.0}, {163.0, -20.0}, {165.0, -18.0}, {165.0, -9.0}, {164.0, -8.0}, {150.0, -8.0}, {150.0, -0.5}, {149.5, 0.0}};
    // The outer seal, then the two inner lands, walking in towards the axis.
    for (int k = 2; k >= 0; --k) {
        const double r = kLands[k], half = k == 2 ? 0.75 : 0.6;
        for (const Vec2& q : std::vector<Vec2>{{r + half, 0.0}, {r + half, 1.0}, {r - half, 1.0}, {r - half, 0.0}}) p.push_back(q);
    }
    p.push_back({0.0, 0.0});
    return brep::revolve(p);
}

brep::Body pins(const Grid& g) {
    const brep::Body pin = brep::revolve({{0.0, -0.3}, {0.6, -0.3}, {0.6, -0.1}, {0.3, 0.3}, {0.3, 0.92}, {0.22, 1.0}, {0.0, 1.0}});
    std::vector<brep::Body> all;
    for (const Vec2& p : g.pins) all.push_back(pin.translated({p.x, p.y, 0.0}));
    pinCount = all.size();
    brep::Body joined = unionTree(all);
    std::printf("[%6.1f s] %zu pins joined: %zu faces\n", seconds(), pinCount, joined.faces.size());
    return joined;
}

brep::Body holes(const Grid& g) {
    const brep::Body vacuum = brep::revolve({{0.0, -21.0}, {1.0, -21.0}, {1.0, -6.0}, {0.3, -5.3}, {0.3, -0.2}, {0.6, 0.1}, {0.6, 0.5}, {0.0, 0.5}});
    std::vector<brep::Body> all;
    for (const Vec2& p : g.vacuum) all.push_back(vacuum.translated({p.x, p.y, 0.0}));
    vacuumCount = all.size();
    const brep::Body lift = brep::revolve({{0.0, -21.0}, {3.0, -21.0}, {3.0, -12.0}, {1.6, -10.6}, {1.6, -0.3}, {1.9, 0.0}, {1.9, 2.0}, {0.0, 2.0}});
    for (const Vec2& l : liftPins()) all.push_back(lift.translated({l.x, l.y, 0.0}));
    all.push_back(brep::revolve({{0.0, -21.0}, {4.0, -21.0}, {4.0, -10.0}, {2.5, -8.5}, {2.5, -0.4}, {2.9, 0.0}, {2.9, 2.0}, {0.0, 2.0}}));
    brep::Body joined = unionTree(all);
    std::printf("[%6.1f s] %zu vacuum holes joined: %zu faces\n", seconds(), vacuumCount, joined.faces.size());
    return joined;
}

brep::Body pinChuck() {
    const Grid g = grid();
    brep::Body c = blank();
    c = step(kName, "pins", c, [&](const brep::Body& b) { return b | pins(g); });
    c = step(kName, "vacuum holes", c, [&](const brep::Body& b) { return b - holes(g); });
    c = step(kName, "mounting holes", c, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (int k = 0; k < 8; ++k) {
            const double a = 2.0 * kPi * (k + 0.5) / 8.0;
            tools.push_back(brep::revolve({{0.0, -21.0}, {2.5, -21.0}, {2.5, -11.0}, {0.0, -9.6}}).translated({120.0 * std::cos(a), 120.0 * std::sin(a), 0.0}));
        }
        for (int k = 0; k < 12; ++k) {
            const double a = 2.0 * kPi * k / 12.0;
            tools.push_back(brep::revolve({{0.0, -21.0}, {2.2, -21.0}, {2.2, -11.0}, {3.6, -11.0}, {3.6, -7.0}, {0.0, -7.0}}).translated({157.5 * std::cos(a), 157.5 * std::sin(a), 0.0}));
        }
        return b - unionTree(tools);
    });
    return c;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kPins{"pin_chuck_pins.png", {0.0, -75.0, 0.5}, 14.0, -60.0, 35.0};
const Look kLift{"pin_chuck_lift.png", {0.0, 75.0, 0.5}, 22.0, -60.0, 40.0};
const Look kSeal{"pin_chuck_seal.png", {0.0, -147.0, 0.0}, 22.0, -80.0, 30.0};
const Look kUnder{"pin_chuck_under.png", {0.0, 0.0, -20.0}, 450.0, -60.0, -45.0};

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
        add(kName, pinChuck(), kCeramic);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu pins, %zu vacuum holes, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), pinCount, vacuumCount,
                    faces, curved, part.edges.size(), part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/pin_chuck.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/pin_chuck_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kCeramic}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/pin_chuck.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.25 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("pin_chuck.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kPins, &kLift, &kSeal}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kUnder.file, kUnder.centre, kUnder.width, kUnder.azimuth, kUnder.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 晶圆针式吸盘 · 一个零件,%zu 根支撑针,%zu 个真空孔,%zu 个面,其中 %zu 个曲面", pinCount, vacuumCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 支撑针:根部锥面、0.6 mm 圆柱、顶部倒角;每七个格点一个阶梯真空孔", 6.0, painted);
            aim(kPins.centre, kPins.width, kPins.azimuth, kPins.elevation);
            showcase::record("顶针孔和密封环", 5.0, painted);
            aim(kLift.centre, kLift.width, kLift.azimuth, kLift.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 根支撑针 · %zu 个面 · %zu 个曲面", pinCount, faces, curved);
            makeFilm(directory, "pin_chuck", painted, text);
            film.on = false;
            makeShowcase(directory, "pin_chuck", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

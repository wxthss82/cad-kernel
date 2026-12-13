// One part with more curved faces still: an original melt-spinning
// spinneret, the plate a polymer melt is pressed through to become
// thousands of filaments, 400 mm across, stainless steel. A single solid:
//
//   an annular plate turned with its flange, a gasket groove on top and
//   chamfered bores; spinning holes on concentric rings 3.5 mm apart,
//   each from the top down: an entry chamfer, a counterbore, a cone, a
//   second bore, a cone, the 0.3 mm capillary and an exit chamfer; on the
//   exit face every capillary stands on its own nub (a short cylinder with
//   a chamfered rim), so the melt leaves a clean edge. Nine curved faces a
//   hole. Bolt holes round the flange and two dowel holes.
//
// The nubs are joined to each other in a balanced tree and to the plate
// once; then the hole tools, joined the same way, are cut once.
//
//   cad_spinneret <out directory> [--pictures]
//
// Writes spinneret.step, spinneret.stl, pictures and films. With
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

const Vec3 kSteel{0.74, 0.75, 0.77};
const char* const kName = "spinneret";

Making making{{
                  {kName, "喷丝板", "带法兰、密封槽和中心孔的环形截面绕轴旋转", kSteel},
              },
              {
                  {"nubs", "在出丝面上做出每个喷丝孔的凸台:短圆柱加倒角"},
                  {"spinning holes", "钻出全部喷丝孔:入口倒角、沉孔、锥面、第二段孔、锥面、0.3 mm 毛细孔和出口倒角"},
                  {"flange holes", "钻法兰螺栓孔和两个定位销孔"},
              },
              {
                  {kName, "spinning holes"},
              }};

// The exit face is z = 0 (the nubs stand below it, to z = -0.8), the top
// z = 30. Rings of holes from radius 60 to 179, 3.5 mm apart both ways.
const double kTop = 30.0, kSpacing = 3.5, kFirstRing = 60.0;
const int kRings = 35;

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

std::vector<Vec2> holeSpots() {
    std::vector<Vec2> spots;
    for (int k = 0; k < kRings; ++k) {
        const double r = kFirstRing + kSpacing * k;
        const int n = static_cast<int>(2.0 * kPi * r / kSpacing);
        const double turn = 0.5 * (k % 2);  // alternate rings start half a step round
        for (int i = 0; i < n; ++i) {
            const double a = 2.0 * kPi * (i + turn) / n;
            spots.push_back({r * std::cos(a), r * std::sin(a)});
        }
    }
    return spots;
}

std::size_t holeCount = 0;

brep::Body blank() {
    return brep::revolve({{47.0, 0.0}, {188.0, 0.0}, {190.0, 2.0}, {190.0, 20.0}, {198.0, 20.0}, {200.0, 22.0}, {200.0, kTop}, {191.0, kTop}, {191.0, 27.0}, {187.0, 27.0},
                          {187.0, kTop}, {47.0, kTop}, {45.0, 28.0}, {45.0, 2.0}});
}

brep::Body nubs() {
    const brep::Body nub = brep::revolve({{0.0, -0.8}, {0.8, -0.8}, {1.0, -0.6}, {1.0, 0.5}, {0.0, 0.5}});
    std::vector<brep::Body> all;
    for (const Vec2& p : holeSpots()) all.push_back(nub.translated({p.x, p.y, 0.0}));
    brep::Body joined = unionTree(all);
    std::printf("[%6.1f s] %zu nubs joined: %zu faces\n", seconds(), all.size(), joined.faces.size());
    return joined;
}

brep::Body holes() {
    const brep::Body hole = brep::revolve({{0.0, -1.5}, {0.6, -1.5}, {0.15, -0.6}, {0.15, 3.0}, {0.6, 3.6}, {0.6, 12.0}, {1.3, 12.8}, {1.3, 29.0}, {1.7, 30.4}, {1.7, 31.0},
                                           {0.0, 31.0}});
    std::vector<brep::Body> all;
    for (const Vec2& p : holeSpots()) all.push_back(hole.translated({p.x, p.y, 0.0}));
    holeCount = all.size();
    brep::Body joined = unionTree(all);
    std::printf("[%6.1f s] %zu hole tools joined: %zu faces\n", seconds(), holeCount, joined.faces.size());
    return joined;
}

brep::Body spinneret() {
    brep::Body s = blank();
    s = step(kName, "nubs", s, [](const brep::Body& b) { return b | nubs(); });
    s = step(kName, "spinning holes", s, [](const brep::Body& b) { return b - holes(); });
    s = step(kName, "flange holes", s, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (int k = 0; k < 16; ++k) {
            const double a = 2.0 * kPi * (k + 0.5) / 16.0;
            tools.push_back(brep::revolve({{0.0, 19.0}, {2.6, 19.0}, {2.6, 29.4}, {3.2, kTop}, {3.2, 31.0}, {0.0, 31.0}}).translated({195.0 * std::cos(a), 195.0 * std::sin(a), 0.0}));
        }
        for (const double a : {0.0, kPi}) tools.push_back(brep::revolve({{0.0, 22.0}, {2.0, 22.0}, {2.0, 31.0}, {0.0, 31.0}}).translated({195.0 * std::cos(a), 195.0 * std::sin(a), 0.0}));
        return b - unionTree(tools);
    });
    return s;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kTopHoles{"spinneret_holes.png", {0.0, -120.0, kTop}, 30.0, -60.0, 45.0};
const Look kNubs{"spinneret_nubs.png", {0.0, -120.0, -0.8}, 22.0, -60.0, -35.0};
const Look kUnder{"spinneret_exit.png", {0.0, 0.0, 0.0}, 500.0, -60.0, -50.0};
const Look kFlange{"spinneret_flange.png", {0.0, -195.0, 25.0}, 60.0, -80.0, 30.0};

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
        add(kName, spinneret(), kSteel);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu spinning holes, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), holeCount, faces, curved,
                    part.edges.size(), part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/spinneret.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/spinneret_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kSteel}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/spinneret.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.25 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("spinneret.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kTopHoles, &kFlange}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        for (const Look* l : {&kNubs, &kUnder}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 熔融纺丝喷丝板 · 一个零件,%zu 个喷丝孔,%zu 个面,其中 %zu 个曲面", holeCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 喷丝孔:入口倒角、沉孔、锥面、第二段孔、锥面、毛细孔和出口倒角", 6.0, painted);
            aim(kTopHoles.centre, kTopHoles.width, kTopHoles.azimuth, kTopHoles.elevation);
            showcase::record("出丝面:每个毛细孔都在自己的凸台上", 5.0, painted);
            aim(kNubs.centre, kNubs.width, kNubs.azimuth, kNubs.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 个喷丝孔 · %zu 个面 · %zu 个曲面", holeCount, faces, curved);
            makeFilm(directory, "spinneret", painted, text);
            film.on = false;
            makeShowcase(directory, "spinneret", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

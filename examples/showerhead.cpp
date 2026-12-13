// One part with more curved faces still: an original gas showerhead (the
// faceplate that spreads process gas over the wafer in a chemical vapour
// deposition chamber), 524 mm across, machined from aluminium. A single
// solid:
//
//   a faceplate turned with its flange, a plenum step on top, an O-ring
//   groove in the flange and chamfered edges; gas holes on a 5 mm
//   triangular pitch inside a 430 mm circle, each stepped from the top
//   down: a counterbore, a cone, a second bore, a cone, the 0.6 mm
//   orifice and a chamfer where the gas leaves (six curved faces a hole);
//   the holes stand clear of six blind screw holes that hold the plate
//   to the gas box and of a thermocouple well in the middle; counterbored
//   bolt holes round the flange.
//
// The hole tools are joined first in a balanced tree (they do not touch,
// so each union is cheap) and the faceplate is cut once by them all.
//
//   cad_showerhead <out directory> [--pictures]
//
// Writes showerhead.step, showerhead.stl, pictures and films. With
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

const Vec3 kAluminium{0.80, 0.81, 0.83};
const char* const kName = "showerhead aluminium";

Making making{{
                  {kName, "喷淋头", "带法兰、O 形圈槽和集气台阶的截面绕轴旋转", kAluminium},
              },
              {
                  {"gas holes", "钻出全部阶梯气孔:沉孔、锥面、第二段孔、锥面、0.6 mm 喷孔和出口倒角"},
                  {"screw holes", "钻六个固定到气箱上的螺钉盲孔和中心的热电偶孔"},
                  {"flange holes", "钻法兰上的沉头螺栓孔"},
              },
              {
                  {kName, "gas holes"},
              }};

// The face towards the wafer is z = 0, the top of the plate z = 14, the
// flange's top z = 24.
const double kTop = 14.0, kPitch = 5.0, kRowStep = kPitch * 0.8660254037844386, kField = 215.0;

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

brep::Body blank() {
    return brep::revolve({{0.0, 0.0}, {258.0, 0.0}, {262.0, 4.0}, {262.0, 22.0}, {260.0, 24.0}, {237.0, 24.0}, {237.0, 21.0}, {233.0, 21.0}, {233.0, 24.0},
                          {226.0, 24.0}, {226.0, kTop}, {0.0, kTop}});
}

// The screws that hold the plate to the gas box: blind, from the top.
std::vector<Vec2> screwSpots() {
    std::vector<Vec2> spots;
    for (int k = 0; k < 6; ++k) spots.push_back({120.0 * std::cos(kPi / 3.0 * k + kPi / 6.0), 120.0 * std::sin(kPi / 3.0 * k + kPi / 6.0)});
    return spots;
}

std::size_t holeCount = 0;

brep::Body gasHoles() {
    const brep::Body hole = brep::revolve({{0.0, -1.0}, {0.75, -1.0}, {0.3, 0.45}, {0.3, 5.0}, {0.9, 5.6}, {0.9, 9.0}, {1.6, 9.7}, {1.6, kTop + 1.0}, {0.0, kTop + 1.0}});
    const std::vector<Vec2> spots = screwSpots();
    std::vector<brep::Body> tools;
    const int rows = static_cast<int>(kField / kRowStep) + 1;
    for (int j = -rows; j <= rows; ++j) {
        const double y = j * kRowStep;
        const double shift = (j % 2 == 0) ? 0.0 : 0.5 * kPitch;
        for (int i = -50; i <= 50; ++i) {
            const double x = i * kPitch + shift;
            if (std::hypot(x, y) > kField || std::hypot(x, y) < 6.0) continue;
            bool clear = true;
            for (const Vec2& s : spots) clear = clear && std::hypot(x - s.x, y - s.y) > 7.5;
            if (!clear) continue;
            tools.push_back(hole.translated({x, y, 0.0}));
        }
    }
    holeCount = tools.size();
    brep::Body all = unionTree(tools);
    std::printf("[%6.1f s] %zu hole tools joined: %zu faces\n", seconds(), holeCount, all.faces.size());
    return all;
}

brep::Body showerhead() {
    brep::Body s = blank();
    s = step(kName, "gas holes", s, [](const brep::Body& b) { return b - gasHoles(); });
    s = step(kName, "screw holes", s, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (const Vec2& p : screwSpots()) tools.push_back(brep::revolve({{0.0, 4.0}, {2.1, 4.0}, {2.1, 12.4}, {2.9, kTop + 0.1}, {2.9, kTop + 1.0}, {0.0, kTop + 1.0}}).translated({p.x, p.y, 0.0}));
        tools.push_back(brep::revolve({{0.0, 3.0}, {3.0, 3.0}, {3.0, kTop + 1.0}, {0.0, kTop + 1.0}}));  // the thermocouple well
        return b - unionTree(tools);
    });
    s = step(kName, "flange holes", s, [](const brep::Body& b) {
        std::vector<brep::Body> tools;
        for (int k = 0; k < 24; ++k) {
            const double a = 2.0 * kPi * (k + 0.5) / 24.0;
            tools.push_back(brep::revolve({{0.0, -1.0}, {3.4, -1.0}, {3.4, 18.0}, {6.0, 18.0}, {6.0, 25.0}, {0.0, 25.0}}).translated({248.0 * std::cos(a), 248.0 * std::sin(a), 0.0}));
        }
        return b - unionTree(tools);
    });
    return s;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kHoles{"showerhead_holes.png", {60.0, -60.0, 14.0}, 40.0, -50.0, 40.0};
const Look kFace{"showerhead_face.png", {0.0, 0.0, 0.0}, 600.0, -60.0, -50.0};
const Look kEdge{"showerhead_edge.png", {0.0, -240.0, 18.0}, 90.0, -80.0, 30.0};
const Look kScrew{"showerhead_screw.png", {120.0 * 0.8660254037844386, 60.0, 14.0}, 30.0, -60.0, 45.0};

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
        add(kName, showerhead(), kAluminium);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu gas holes, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), holeCount, faces, curved,
                    part.edges.size(), part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/showerhead.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/showerhead_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kAluminium}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/showerhead.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.25 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("showerhead.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kHoles, &kEdge, &kScrew}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kFace.file, kFace.centre, kFace.width, kFace.azimuth, kFace.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 化学气相沉积喷淋头 · 一个零件,%zu 个气孔,%zu 个面,其中 %zu 个曲面", holeCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 阶梯气孔:沉孔、锥面、第二段孔、锥面、0.6 mm 喷孔和出口倒角,每孔六个曲面", 6.0, painted);
            aim(kHoles.centre, kHoles.width, kHoles.azimuth, kHoles.elevation);
            showcase::record("朝向晶圆的一面:每个气孔出口都有倒角", 5.0, painted);
            aim(kFace.centre, kFace.width, kFace.azimuth, kFace.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 个气孔 · %zu 个面 · %zu 个曲面", holeCount, faces, curved);
            makeFilm(directory, "showerhead", painted, text);
            film.on = false;
            makeShowcase(directory, "showerhead", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

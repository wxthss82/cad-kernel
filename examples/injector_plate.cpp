// One part, as many curved faces as it can hold: an original injector
// plate for the combustion chamber of a rocket engine, 500 mm across, in
// a copper alloy. A single solid:
//
//   a disc turned from a profile with its mounting flange, a raised face
//   and a stepped back; coaxial injector elements on concentric rings,
//   each a recess with a chamfered mouth, a post standing in it with a
//   conical tip, and the post's bore through the plate (six curved faces
//   an element); a ring of film-cooling holes round the edge; a central
//   igniter port, stepped and countersunk; counterbored bolt holes and
//   dowel holes in the flange.
//
// Every hole runs along the plate's axis, so all the cuts meet in lines
// and circles and the booleans are exact.
//
//   cad_injector_plate <out directory> [--pictures]
//
// Writes injector_plate.step, injector_plate.stl, pictures and three films.
// With --pictures only the pictures.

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

const Vec3 kCopper{0.80, 0.48, 0.32};

Making making{{
                  {"injector plate copper alloy", "喷注器面板", "带安装法兰的截面绕轴旋转", kCopper},
              },
              {
                  {"igniter port", "加工中心点火器孔"},
                  {"elements", "逐圈加工同轴喷注单元:凹腔、倒角、带锥形尖端的喷嘴柱、中心孔"},
                  {"film cooling", "钻一圈液膜冷却孔"},
                  {"flange holes", "钻法兰沉头螺栓孔和定位销孔"},
              },
              {
                  {"injector plate copper alloy", "elements"},
              }};

// The face towards the chamber is z = 40; the plate is 40 thick, its
// flange from z = -24 to 16 out to r = 250.
const double kPitch = 11.0;

brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }

std::size_t curvedFaces(const brep::Body& b) {
    std::size_t n = 0;
    for (const brep::Face& f : b.faces) n += f.surface.type != brep::SurfaceType::Plane ? 1 : 0;
    return n;
}

std::size_t elementCount = 0;

brep::Body plate() {
    // The turned blank: a raised face, a relief groove at its edge, the
    // flange, a stepped back with a boss for the manifold. Its back steps
    // are square where the bores come through: a bore across a cone off
    // its axis would meet it in a curve the booleans do not make.
    brep::Body p = brep::revolve({{0.0, -30.0}, {124.0, -30.0}, {124.0, -26.0}, {188.0, -26.0}, {188.0, -24.0}, {250.0, -24.0}, {250.0, 12.0}, {246.0, 16.0},
                                  {200.0, 16.0}, {196.0, 20.0}, {192.0, 20.0}, {192.0, 36.0}, {196.0, 40.0}, {0.0, 40.0}});

    p = step("injector plate copper alloy", "igniter port", p, [](const brep::Body& b) {
        return b - brep::revolve({{0.0, -40.0}, {6.0, -40.0}, {6.0, 10.0}, {9.0, 13.0}, {9.0, 30.0}, {14.0, 38.0}, {16.0, 41.0}, {0.0, 41.0}});
    });

    // Elements on rings 2..16, the odd rings turned half a pitch.
    std::vector<Vec3> at;
    for (int ring = 2; ring <= 16; ++ring) {
        const double r = ring * kPitch;
        const int n = static_cast<int>(2.0 * kPi * r / kPitch);
        for (int k = 0; k < n; ++k) {
            const double a = 2.0 * kPi * (k + 0.5 * (ring % 2)) / n;
            at.push_back({r * std::cos(a), r * std::sin(a), 0.0});
        }
    }
    const brep::Body recess = brep::revolve({{0.0, 28.0}, {4.0, 28.0}, {4.0, 39.2}, {4.8, 40.0}, {4.8, 41.0}, {0.0, 41.0}});
    const brep::Body post = brep::revolve({{1.2, 28.0}, {2.6, 28.0}, {2.6, 38.0}, {2.0, 39.0}, {1.2, 39.0}});
    const brep::Body bore = diskZ(1.2, -40.0, 45.0);
    // Each kind of tool joined in a balanced tree (the tools of one kind do
    // not touch), then applied once: recesses cut, posts joined, bores cut.
    const auto joined = [&](const brep::Body& tool) {
        std::vector<brep::Body> v;
        for (const Vec3& q : at) v.push_back(tool.translated(q));
        while (v.size() > 1) {
            std::vector<brep::Body> next;
            for (std::size_t i = 0; i + 1 < v.size(); i += 2) next.push_back(v[i] | v[i + 1]);
            if (v.size() % 2 == 1) next.push_back(v.back());
            v = std::move(next);
        }
        return v.front();
    };
    p = step("injector plate copper alloy", "elements", p, [&](const brep::Body& b) { return ((b - joined(recess)) | joined(post)) - joined(bore); });
    elementCount = at.size();

    p = step("injector plate copper alloy", "film cooling", p, [](const brep::Body& b) {
        brep::Body holes;
        for (int k = 0; k < 120; ++k) {
            const double a = 2.0 * kPi * k / 120.0;
            const brep::Body h = brep::revolve({{0.0, -40.0}, {0.9, -40.0}, {0.9, 39.4}, {1.5, 40.0}, {1.5, 41.0}, {0.0, 41.0}}).translated({184.0 * std::cos(a), 184.0 * std::sin(a), 0.0});
            holes = holes.faces.empty() ? h : holes | h;
        }
        return b - holes;
    });

    p = step("injector plate copper alloy", "flange holes", p, [](const brep::Body& b) {
        brep::Body r = b;
        for (int k = 0; k < 36; ++k) {
            const double a = 2.0 * kPi * (k + 0.5) / 36.0;
            r = r - brep::revolve({{0.0, -30.0}, {5.5, -30.0}, {5.5, 6.0}, {9.5, 6.0}, {9.5, 20.0}, {0.0, 20.0}}).translated({226.0 * std::cos(a), 226.0 * std::sin(a), 0.0});
        }
        for (const double deg : {0.0, 180.0}) r = r - diskZ(4.0, 4.0, 20.0).translated({226.0 * std::cos(radians(deg)), 226.0 * std::sin(radians(deg)), 0.0});
        return r;
    });
    return p;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kElements{"injector_plate_elements.png", {60.0, -60.0, 40.0}, 90.0, -45.0, 40.0};
const Look kEdge{"injector_plate_edge.png", {0.0, -205.0, 20.0}, 120.0, -80.0, 30.0};
const Look kBack{"injector_plate_back.png", {0.0, 0.0, -20.0}, 640.0, -60.0, -40.0};
const Look kIgniter{"injector_plate_igniter.png", {0.0, 0.0, 40.0}, 60.0, -60.0, 55.0};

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
        add("injector plate copper alloy", plate(), kCopper);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        const auto mass = part.massProperties();
        std::printf("[%6.1f s] one part: %zu elements, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), elementCount, faces, curved,
                    part.edges.size(), mass.volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/injector_plate.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{items.front().name, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/injector_plate_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kCopper}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/injector_plate.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.3 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("injector_plate.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kElements, &kEdge, &kIgniter}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kBack.file, kBack.centre, kBack.width, kBack.azimuth, kBack.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 火箭发动机喷注器面板 · 一个零件,%zu 个面,其中 %zu 个曲面", faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 同轴喷注单元:凹腔、倒角、带锥形尖端的喷嘴柱和中心孔,每个单元六个曲面", 6.0, painted);
            aim(kElements.centre, kElements.width, kElements.azimuth, kElements.elevation);
            showcase::record("背面:台阶、法兰上的沉头螺栓孔和定位销孔", 5.0, painted);
            aim(kBack.centre, kBack.width, kBack.azimuth, kBack.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 个喷注单元 · %zu 个面 · %zu 个曲面", elementCount, faces, curved);
            makeFilm(directory, "injector_plate", painted, text);
            film.on = false;
            makeShowcase(directory, "injector_plate", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

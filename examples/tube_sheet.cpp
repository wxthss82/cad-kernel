// One part with more curved faces again: an original tube sheet for a
// two-pass shell-and-tube heat exchanger, 1.6 m across and 120 mm thick,
// in carbon steel. A single solid:
//
//   tube holes on a 25.4 mm triangular pitch inside a 1,480 mm limit
//   circle, each chamfered at both ends with two expansion grooves inside
//   (seven curved faces a hole); a lane across the middle left free for
//   the pass partition, with its groove on the channel side and blind
//   tie-rod holes on the shell side; serrated gasket faces round the rim
//   on both sides, concentric V-grooves turned as cones.
//
// The hole tools are joined first, in a balanced tree (they do not touch,
// so each union is cheap), and the turned blank is cut once by them all:
// every face of the sheet stays whole.
//
//   cad_tube_sheet <out directory> [--pictures]
//
// Writes tube_sheet.step, tube_sheet.stl, pictures and films. With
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

const Vec3 kSteel{0.62, 0.63, 0.65};
const char* const kName = "tube sheet";

Making making{{
                  {kName, "管板", "一块圆板", kSteel},
              },
              {
                  {"serrated rim", "车出两面带同心 V 形密封纹的毛坯"},
                  {"tube holes", "钻出全部管孔:两端倒角,孔内两道胀接槽"},
                  {"pass partition", "铣出分程隔板槽"},
                  {"tie rods", "在壳程一面钻拉杆盲孔"},
              },
              {
                  {kName, "tube holes"},
              }};

// The shell side is z = 0, the channel side z = 120. Rows of holes run
// along x, `kRowStep` apart in y.
const double kThick = 120.0, kPitch = 25.4, kRowStep = kPitch * 0.8660254037844386, kLimit = 740.0, kInner = 760.0, kOuter = 800.0, kLane = 20.0;

brep::Body box(double x0, double x1, double y0, double y1, double z0, double z1) {
    return brep::makeBox({x1 - x0, y1 - y0, z1 - z0}, {0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)});
}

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

// A tube hole for 19.05 mm tubes: 19.5 bore, a chamfer at each end, two
// grooves 0.4 deep and 3.2 wide where the tube is rolled in.
brep::Body hole() {
    return brep::revolve({{0.0, -1.0}, {10.6, -1.0}, {9.75, 1.5}, {9.75, 70.0}, {10.15, 70.0}, {10.15, 73.2}, {9.75, 73.2}, {9.75, 95.0}, {10.15, 95.0}, {10.15, 98.2},
                          {9.75, 98.2}, {9.75, kThick - 1.5}, {10.6, kThick + 1.0}, {0.0, kThick + 1.0}});
}

std::size_t holeCount = 0;

// All the hole tools, joined in a balanced tree: they do not touch, so
// each union is cheap, and the sheet is then cut once.
brep::Body tubeHoles() {
    const brep::Body tool = hole();
    std::vector<brep::Body> tools;
    const int rows = static_cast<int>(kInner / kRowStep) + 1;
    for (int j = -rows; j < rows; ++j) {
        const double y = (j + 0.5) * kRowStep;
        if (std::abs(y) <= kLane) continue;
        const double shift = (j % 2 == 0) ? 0.0 : 0.5 * kPitch;
        for (int i = -40; i <= 40; ++i) {
            const double x = i * kPitch + shift;
            if (std::hypot(x, y) > kLimit) continue;
            tools.push_back(tool.translated({x, y, 0.0}));
        }
    }
    holeCount = tools.size();
    brep::Body all = unionTree(tools);
    std::printf("[%6.1f s] %zu hole tools joined: %zu faces\n", seconds(), holeCount, all.faces.size());
    return all;
}

// The blank turned in one piece: flat faces inside r = 760, and out to 800
// 12 V-grooves on each face.
brep::Body blank() {
    std::vector<Vec2> p{{0.0, 0.0}, {kInner, 0.0}};
    const int grooves = 12;
    const double w = (kOuter - 6.0 - kInner) / grooves;
    for (int k = 0; k < grooves; ++k) p.push_back({kInner + (k + 0.5) * w, 0.8}), p.push_back({kInner + (k + 1) * w, 0.0});
    p.push_back({kOuter - 3.0, 0.0});
    p.push_back({kOuter, 3.0});
    p.push_back({kOuter, kThick - 3.0});
    p.push_back({kOuter - 3.0, kThick});
    for (int k = grooves - 1; k >= 0; --k) p.push_back({kInner + (k + 1) * w, kThick}), p.push_back({kInner + (k + 0.5) * w, kThick - 0.8});
    p.push_back({kInner, kThick});
    p.push_back({0.0, kThick});
    return brep::revolve(p);
}

brep::Body sheet() {
    brep::Body s = brep::makeCylinder(kOuter, kThick);
    s = step(kName, "serrated rim", s, [](const brep::Body&) { return blank(); });
    s = step(kName, "tube holes", s, [](const brep::Body& b) { return b - tubeHoles(); });
    s = step(kName, "pass partition", s, [](const brep::Body& b) { return b - box(-kLimit, kLimit, -5.0, 5.0, kThick - 6.0, kThick + 1.0); });
    s = step(kName, "tie rods", s, [](const brep::Body& b) {
        brep::Body r = b;
        for (const double x : {-620.0, -380.0, -140.0, 140.0, 380.0, 620.0}) {
            r = r - brep::revolve({{0.0, -1.0}, {8.0, -1.0}, {8.0, 36.0}, {0.0, 40.6}}).translated({x, 0.0, 0.0});
        }
        return r;
    });
    return s;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kHoles{"tube_sheet_holes.png", {300.0, -300.0, 120.0}, 220.0, -50.0, 35.0};
const Look kRim{"tube_sheet_rim.png", {0.0, -780.0, 110.0}, 160.0, -80.0, 25.0};
const Look kLaneLook{"tube_sheet_lane.png", {0.0, 0.0, 120.0}, 400.0, -60.0, 45.0};
const Look kShell{"tube_sheet_shell_side.png", {0.0, 0.0, 0.0}, 2000.0, -60.0, -45.0};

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
        add(kName, sheet(), kSteel);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu holes, %zu faces, %zu on curved surfaces, %zu edges, volume %.1f litres, %s\n", seconds(), holeCount, faces, curved, part.edges.size(),
                    part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/tube_sheet.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/tube_sheet_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kSteel}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/tube_sheet.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.25 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("tube_sheet.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kHoles, &kRim, &kLaneLook}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kShell.file, kShell.centre, kShell.width, kShell.azimuth, kShell.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 换热器管板 · 一个零件,%zu 个管孔,%zu 个面,其中 %zu 个曲面", holeCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 管孔:两端倒角,孔内两道胀接槽,每孔七个曲面", 6.0, painted);
            aim(kHoles.centre, kHoles.width, kHoles.azimuth, kHoles.elevation);
            showcase::record("外圈两面的同心 V 形密封纹", 5.0, painted);
            aim(kRim.centre, kRim.width, kRim.azimuth, kRim.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 个管孔 · %zu 个面 · %zu 个曲面", holeCount, faces, curved);
            makeFilm(directory, "tube_sheet", painted, text);
            film.on = false;
            makeShowcase(directory, "tube_sheet", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

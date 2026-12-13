// One part with more curved faces still: an original liquid-cooled pin-fin
// cold plate for a power converter, 564 x 452 mm, machined from aluminium.
// A single solid:
//
//   a pocket of pin fins in staggered columns, their heights rising and
//   falling in a wave across the plate; each pin a conical root, a
//   cylindrical shaft, a conical shoulder and a spherical tip (four curved
//   faces a pin); empty plenums at both ends; a rim round the pocket with
//   an O-ring groove whose corners are quarter rings, counterbored bolt
//   holes; inlet and outlet bosses with hose barbs, bored through into the
//   plenums; on the underside, drilled and countersunk holes for six power
//   modules and two dowels.
//
// Cutting thousands of features into one body one at a time costs time
// that grows with the square of their number. So the pin field is made a
// column at a time, each on its own strip of the floor, and the strips are
// united in a balanced tree.
//
//   cad_cold_plate <out directory> [--pictures]
//
// Writes cold_plate.step, cold_plate.stl, pictures and films. With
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

constexpr Vec3 kX{1.0, 0.0, 0.0};
const Vec3 kAluminium{0.76, 0.77, 0.79};
const char* const kName = "cold plate aluminium";

Making making{{
                  {kName, "液冷板", "一块底板", kAluminium},
              },
              {
                  {"pin field", "逐列做出针状散热柱,再把各列按二叉树合并"},
                  {"rim", "加上四周的边框"},
                  {"o-ring groove", "铣出 O 形圈槽,四角是四分之一圆环"},
                  {"ports", "做出进出水口凸台和宝塔接头,钻通到集流腔"},
                  {"bolt holes", "钻边框上的沉头螺栓孔"},
                  {"module holes", "在背面钻六个功率模块的安装孔和两个定位销孔"},
              },
              {
                  {kName, "pin field"},
              }};

// The floor of the pocket is z = 0, the plate's back z = -14, the rim's
// top z = 22. The pocket runs x 0..496, y 0..384; columns 8 apart, the odd
// ones shifted half a pitch; the first two and last two columns are left
// empty as plenums.
const double kPitch = 8.0, kBack = -14.0, kRimTop = 22.0, kLength = 496.0, kWidth = 384.0, kRim = 34.0;
const int kColumns = 62, kRows = 48;

brep::Body box(double x0, double x1, double y0, double y1, double z0, double z1) {
    return brep::makeBox({x1 - x0, y1 - y0, z1 - z0}, {0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)});
}
brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }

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

// A pin of height h standing on the floor, its foot a millimetre into it.
brep::Body pin(double h) {
    return brep::revolve({{0.0, -1.0}, {2.0, -1.0}, {2.0, 0.0}, {3.0, 0.0}, {2.0, 1.4}, {2.0, h - 1.2}, {1.4, h}, {0.0, h}}) | brep::makeSphere(1.5).translated({0.0, 0.0, h});
}
double heightAt(double x, double y) { return 14.0 + 4.5 * std::sin(x / 46.0) * std::cos((y - 0.5 * kWidth) / 58.0); }

std::size_t pinCount = 0;

brep::Body pinField() {
    std::vector<brep::Body> strips;
    for (int i = 0; i < kColumns; ++i) {
        const double x0 = i * kPitch, x = x0 + 0.5 * kPitch;
        brep::Body strip = box(x0, x0 + kPitch, 0.0, kWidth, kBack, 0.0);
        if (i >= 2 && i < kColumns - 2) {
            const bool odd = i % 2 == 1;
            for (int j = 0; j < kRows - (odd ? 1 : 0); ++j) {
                const double y = (j + (odd ? 1.0 : 0.5)) * kPitch;
                strip = strip | pin(heightAt(x, y)).translated({x, y, 0.0});
                ++pinCount;
            }
        }
        strips.push_back(strip);
        if ((i + 1) % 10 == 0) std::printf("[%6.1f s] %d columns, %zu pins\n", seconds(), i + 1, pinCount);
    }
    brep::Body field = unionTree(strips);
    std::printf("[%6.1f s] pin field joined: %zu faces\n", seconds(), field.faces.size());
    return field;
}

brep::Body rim() {
    return unionTree({box(-kRim, 0.0, -kRim, kWidth + kRim, kBack, kRimTop), box(kLength, kLength + kRim, -kRim, kWidth + kRim, kBack, kRimTop),
                      box(0.0, kLength, -kRim, 0.0, kBack, kRimTop), box(0.0, kLength, kWidth, kWidth + kRim, kBack, kRimTop)});
}

// The groove 10 mm out from the pocket, 4 wide and 3 deep: four straight
// runs and four quarter rings at the corners.
brep::Body groove() {
    const double r0 = 8.0, r1 = 12.0, z0 = kRimTop - 3.0, z1 = kRimTop + 1.0;
    std::vector<brep::Body> pieces{box(0.0, kLength, -r1, -r0, z0, z1), box(0.0, kLength, kWidth + r0, kWidth + r1, z0, z1), box(-r1, -r0, 0.0, kWidth, z0, z1),
                                   box(kLength + r0, kLength + r1, 0.0, kWidth, z0, z1)};
    const double cx[4] = {0.0, kLength, kLength, 0.0}, cy[4] = {0.0, 0.0, kWidth, kWidth};
    const double qx[4] = {-1.0, 1.0, 1.0, -1.0}, qy[4] = {-1.0, -1.0, 1.0, 1.0};
    for (int k = 0; k < 4; ++k) {
        const brep::Body ring = brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, z1 - z0}, {r0, z1 - z0}}).translated({cx[k], cy[k], z0});
        const brep::Body quarter = box(std::min(cx[k], cx[k] + qx[k] * 20.0), std::max(cx[k], cx[k] + qx[k] * 20.0), std::min(cy[k], cy[k] + qy[k] * 20.0),
                                       std::max(cy[k], cy[k] + qy[k] * 20.0), z0 - 1.0, z1 + 1.0);
        pieces.push_back(ring & quarter);
    }
    return unionTree(pieces);
}

// A turned port along x from the end wall at x = wall, outwards along `out`;
// it stays below the rim's top, so the lid seals over it.
brep::Body portBoss(double wall, double out) {
    const brep::Body turned = brep::revolve({{0.0, -6.0}, {10.0, -6.0}, {10.0, 26.0}, {8.0, 30.0}, {8.0, 36.0}, {9.5, 40.0}, {7.0, 46.0}, {9.5, 50.0}, {7.0, 56.0},
                                             {9.5, 60.0}, {7.0, 66.0}, {0.0, 66.0}});
    return turned.transformed(along({wall, 0.5 * kWidth, 11.0}, kX * out, {0.0, 0.0, 1.0}));
}
brep::Body portBore(double wall, double out) { return diskZ(4.5, -1.0, 110.0).transformed(along({wall - out * 40.0, 0.5 * kWidth, 11.0}, kX * out, {0.0, 0.0, 1.0})); }

brep::Body plate() {
    brep::Body p = box(0.0, kLength, 0.0, kWidth, kBack, 0.0);
    p = step(kName, "pin field", p, [](const brep::Body&) { return pinField(); });
    p = step(kName, "rim", p, [](const brep::Body& b) { return b | rim(); });
    p = step(kName, "o-ring groove", p, [](const brep::Body& b) { return b - groove(); });
    p = step(kName, "ports", p, [](const brep::Body& b) {
        brep::Body r = b | portBoss(-kRim, -1.0) | portBoss(kLength + kRim, 1.0);
        return r - portBore(-kRim, -1.0) - portBore(kLength + kRim, 1.0);
    });
    p = step(kName, "bolt holes", p, [](const brep::Body& b) {
        std::vector<Vec2> at;
        for (int k = 0; k <= 10; ++k) at.push_back({kLength * k / 10.0, -24.0}), at.push_back({kLength * k / 10.0, kWidth + 24.0});
        for (int k = 1; k < 8; ++k) at.push_back({-24.0, kWidth * k / 8.0}), at.push_back({kLength + 24.0, kWidth * k / 8.0});
        brep::Body r = b;
        for (const Vec2& q : at) {
            if (std::abs(q.y - 0.5 * kWidth) < 30.0) continue;  // the ports
            r = r - brep::revolve({{0.0, kBack - 1.0}, {3.3, kBack - 1.0}, {3.3, kRimTop - 5.0}, {5.6, kRimTop - 5.0}, {5.6, kRimTop + 1.0}, {0.0, kRimTop + 1.0}})
                        .translated({q.x, q.y, 0.0});
        }
        return r;
    });
    p = step(kName, "module holes", p, [](const brep::Body& b) {
        brep::Body r = b;
        for (int mx = 0; mx < 3; ++mx) {
            for (int my = 0; my < 2; ++my) {
                const double cx = 88.0 + 160.0 * mx, cy = 104.0 + 176.0 * my;
                for (const double sx : {-1.0, 1.0}) {
                    for (const double sy : {-1.0, 1.0}) {
                        r = r - brep::revolve({{0.0, kBack - 1.0}, {3.6, kBack - 1.0}, {2.5, kBack + 0.1}, {2.5, -5.0}, {0.0, -4.0}}).translated({cx + sx * 57.0, cy + sy * 31.0, 0.0});
                    }
                }
            }
        }
        for (const double x : {20.0, kLength - 20.0}) r = r - diskZ(3.0, kBack - 1.0, -7.0).translated({x, 0.5 * kWidth, 0.0});
        return r;
    });
    return p;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kPins{"cold_plate_pins.png", {250.0, 190.0, 12.0}, 110.0, -50.0, 32.0};
const Look kCorner{"cold_plate_corner.png", {-10.0, -10.0, 15.0}, 120.0, -45.0, 40.0};
const Look kPort{"cold_plate_port.png", {-70.0, 192.0, 12.0}, 140.0, 140.0, 25.0};
const Look kUnderside{"cold_plate_back.png", {248.0, 192.0, -14.0}, 720.0, -60.0, -40.0};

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
        add(kName, plate(), kAluminium);
        const brep::Body& part = items.front().body;
        const brep::Report report = part.validate();
        const std::size_t faces = part.faces.size(), curved = curvedFaces(part);
        std::printf("[%6.1f s] one part: %zu pins, %zu faces, %zu on curved surfaces, %zu edges, volume %.3f litres, %s\n", seconds(), pinCount, faces, curved, part.edges.size(),
                    part.massProperties().volume * 1e-6, report.ok() ? "valid" : report.problems.front().c_str());

        if (!picturesOnly) brep::writeStep({part}, directory + "/cold_plate.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh{{kName, &part}};
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/cold_plate_render")) return 0;
        const std::vector<Painted> painted{{meshes.front(), kAluminium}};
        if (!picturesOnly) writeStlBinary(meshes.front(), directory + "/cold_plate.stl");
        const auto bounds = boundsOf(meshes.front());
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.25 * (bounds.second.x - bounds.first.x);
        const Shadow shadow = castShadow(painted, bounds.first.z - 2.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const Shadow* s) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        view("cold_plate.png", middle, across, -60.0, 38.0, &shadow);
        for (const Look* l : {&kPins, &kCorner, &kPort}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, &shadow);
        view(kUnderside.file, kUnderside.centre, kUnderside.width, kUnderside.azimuth, kUnderside.elevation, nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film = Film{};
            film.on = true;
            film.centre = middle;
            film.across = across;
            char text[512];
            std::snprintf(text, sizeof text, "#原创 针翅液冷板 · 一个零件,%zu 根散热柱,%zu 个面,其中 %zu 个曲面", pinCount, faces, curved);
            showcase::record(text, 4.5, {});
            making.record(-60.0, 38.0);
            showcase::record("★ 散热柱:锥形根部、圆柱、锥形肩和球形顶,每根四个曲面,高度沿板面起伏", 6.0, painted);
            aim(kPins.centre, kPins.width, kPins.azimuth, kPins.elevation);
            showcase::record("进出水口:凸台、宝塔接头,钻通到集流腔", 5.0, painted);
            aim(kPort.centre, kPort.width, kPort.azimuth, kPort.elevation);
            std::snprintf(text, sizeof text, "完成:一个零件 · %zu 根散热柱 · %zu 个面 · %zu 个曲面", pinCount, faces, curved);
            makeFilm(directory, "cold_plate", painted, text);
            film.on = false;
            makeShowcase(directory, "cold_plate", painted, bounds.first.z - 2.0, 12.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

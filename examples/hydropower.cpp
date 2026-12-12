// An original hydropower station, every part an exact B-Rep solid, opened
// where it helps to see in (the powerhouse wall, roof and floor towards
// -x +y, a quarter of each generator):
//
//   a concrete gravity dam of nine monoliths with its crest road, railings,
//   lamps and a gantry crane lifting a bulkhead gate; four intakes with
//   trash racks; four steel penstocks on the downstream face with stiffener
//   rings and saddles; a spillway of four bays, each with a radial gate
//   (skin plate, girders, arms, trunnions, two hydraulic hoists), a bridge
//   deck, a stilling basin with chute and baffle blocks and an end sill, and
//   rock armour below it; a powerhouse with four Francis units: spherical
//   inlet valve, spiral case, stay ring and vanes, 24 wicket gates with
//   their levers, links, regulating ring and servomotors, head cover,
//   runner of 13 lofted blades, shaft and coupling, draft tube; above each,
//   an umbrella generator with stator core, 360 bars, 48 poles with damper bars, spider,
//   brackets, coolers and exciter; the hall with its trusses and an
//   overhead crane; on the bank, four transformers with radiators and
//   bushings, isolated phase bus ducts and a lattice transmission tower.
//
//   cad_hydropower <out directory> [--pictures]
//
// Writes hydropower.step, hydropower.stl, pictures and three films: the
// making (hydropower_film.mp4 and its captions), the station put together,
// going round it. With --pictures only the pictures.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <initializer_list>
#include <string>
#include <utility>
#include <vector>

#include "assembly_kit.hpp"
#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/render.hpp"
#include "gearmotor.hpp"
#include "showcase.hpp"

using namespace cad;
using namespace showcase;
using namespace assembly;

namespace {

namespace gm = gearmotor;
using gm::kX;
using gm::kY;
constexpr Vec3 kZ{0.0, 0.0, 1.0};

// ---- colours
const Vec3 kConcrete{0.72, 0.71, 0.68}, kRock{0.47, 0.45, 0.42}, kEarth{0.52, 0.47, 0.38}, kSteel{0.62, 0.64, 0.68},
    kDark{0.20, 0.21, 0.23}, kGalv{0.70, 0.72, 0.74}, kCast{0.38, 0.40, 0.44}, kPenstock{0.28, 0.40, 0.52},
    kGate{0.20, 0.36, 0.58}, kYellow{0.95, 0.74, 0.10}, kRed{0.78, 0.14, 0.10}, kGreen{0.16, 0.44, 0.32},
    kCopper{0.80, 0.42, 0.20}, kLamination{0.38, 0.40, 0.44}, kPole{0.62, 0.22, 0.14}, kWater{0.10, 0.30, 0.40},
    kCabinet{0.82, 0.83, 0.80}, kTransformer{0.46, 0.52, 0.48}, kPorcelain{0.50, 0.28, 0.18}, kRail{0.33, 0.32, 0.30},
    kGlass{0.60, 0.75, 0.82}, kRoof{0.66, 0.70, 0.74}, kRunner{0.80, 0.72, 0.52}, kAsphalt{0.22, 0.22, 0.23}, kOrange{0.92, 0.46, 0.12};

// ---- the making, for the film

Making making{{
                  {"runner blade", "转轮叶片", "三个扭曲截面放样", kRunner},
                  {"head cover", "顶盖", "阶梯回转体", kCast},
                  {"regulating ring", "控制环", "一个圆环", kSteel},
                  {"stator core", "定子铁芯", "360 个槽的冲片轮廓拉伸", kLamination},
                  {"pole coil", "磁极线圈", "一个长方块", kCopper},
                  {"generator floor", "发电机层楼板", "一块混凝土板", kConcrete},
                  {"generator barrel", "机墩", "混凝土圆筒", kConcrete},
                  {"transformer tank", "变压器油箱", "一个长方块", kTransformer},
                  {"downstream wall panel", "厂房下游墙板", "一块墙板", kCabinet},
              },
              {
                  {"stem holes", "钻 24 个导叶轴孔"},
                  {"lugs", "合并 24 个连杆耳座"},
                  {"quarter cut away", "剖去四分之一"},
                  {"window", "掏出线圈窗口"},
                  {"generator wells", "开四个机坑"},
                  {"cut away for the view", "剖开前半边"},
                  {"round the vertical edges", "四条竖棱倒圆 R250"},
                  {"windows", "开两扇窗"},
              },
              {
                  {"runner blade", ""},
                  {"head cover", "stem holes"},
                  {"stator core", "quarter cut away"},
                  {"generator floor", "cut away for the view"},
              }};

// ---- placing. World: z up, the riverbed at z = 0, x along the dam axis,
// y downstream; the upstream face of the dam at y = 0. The units stand in a
// row along x at y = kYc, their distributors at z = kZc; the opened quarter
// of each unit is x < xu, y > kYc.

const double kCrest = 60000.0, kSlopeTop = 50000.0;
const double kUnitX[4] = {-45000.0, -15000.0, 15000.0, 45000.0};
const double kYc = 66000.0, kZc = 6000.0;
const double kSpiral0 = 7800.0;  // radius of the spiral case inlet: the penstock runs at x = xu + kSpiral0
const double kBay[4] = {67000.0, 82000.0, 97000.0, 112000.0};  // spillway bays, 12 m wide
const double kFloor = 13000.0;                                  // generator floor, top

Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }
Vec3 polar3(double r, double degrees, double z) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees)), z}; }
// The quarter of a unit opened for the view: between 90 and 180 degrees.
bool inCut(double degrees) {
    const double a = std::fmod(std::fmod(degrees, 360.0) + 360.0, 360.0);
    return a > 90.0 && a < 180.0;
}
std::vector<Vec2> circlePoly(double r, int n) {
    std::vector<Vec2> p;
    for (int k = 0; k < n; ++k) p.push_back(polar2(r, 360.0 * k / n));
    return p;
}
brep::Body ringZ(double r0, double r1, double z0, double z1) {
    return brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, z1 - z0}, {r0, z1 - z0}}).translated({0.0, 0.0, z0});
}
brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }
brep::Body box(double x0, double x1, double y0, double y1, double z0, double z1) {
    return brep::makeBox({x1 - x0, y1 - y0, z1 - z0}, {0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)});
}
// A box centred at radius r, angle a (degrees), height z, its x radial.
brep::Body radialBox(const Vec3& size, double r, double a, double z) { return brep::makeBox(size, {r, 0.0, z}).rotated(kZ, radians(a)); }
// The opened quarter of a unit, about its own axis.
brep::Body unitQuarter(double z0, double z1) { return box(-20000.0, 0.0, 0.0, 20000.0, z0, z1); }

// A bar from a to b: a box w by h in section (w towards `side`), and a rod.
brep::Body strutBody(const Vec3& a, const Vec3& b, double w, double h) {
    const Vec3 d = b - a;
    const double length = d.length();
    const Vec3 side = std::abs(d.z) < 0.9 * length ? kZ : kX;
    return brep::makeBox({w, h, length}, {0.0, 0.0, 0.5 * length}).transformed(along(a, d, side));
}
brep::Body rodBody(const Vec3& a, const Vec3& b, double r) {
    const Vec3 d = b - a;
    const Vec3 side = std::abs(d.z) < 0.9 * d.length() ? kZ : kX;
    return brep::makeCylinder(r, d.length()).transformed(along(a, d, side));
}
void strut(const std::string& name, const Vec3& a, const Vec3& b, double w, double h, const Vec3& colour) { add(name, strutBody(a, b, w, h), colour); }
void rod(const std::string& name, const Vec3& a, const Vec3& b, double r, const Vec3& colour) { add(name, rodBody(a, b, r), colour); }

// A hydraulic cylinder from its pivot a to the eye of its rod at b.
void hydraulic(const std::string& name, const Vec3& a, const Vec3& b, double r, const Vec3& colour) {
    const Vec3 d = (b - a).normalized();
    const double length = (b - a).length();
    rod(name + " barrel", a + d * (0.06 * length), a + d * (0.58 * length), r, colour);
    rod(name + " end cap", a + d * (0.54 * length), a + d * (0.60 * length), 1.15 * r, colour);
    rod(name + " piston rod", a + d * (0.55 * length), b - d * (0.04 * length), 0.36 * r, kSteel);
    add(name + " pivot eye", brep::makeSphere(0.75 * r).translated(a + d * (0.04 * length)), kDark);
    add(name + " rod eye", brep::makeSphere(0.6 * r).translated(b - d * (0.02 * length)), kDark);
}

// ---- fasteners, made once

// A hex head bolt standing on z: the head on z = -h..0, the shank 0..length.
brep::Body hexBolt(double d, double length) {
    const double across = 1.5 * d, h = 0.65 * d, c = 0.08 * d;
    const brep::Body head = brep::extrude(gm::regular(6, across / std::sqrt(3.0), 30.0), h).translated({0.0, 0.0, -h});
    return head | brep::revolve({{0.0, -0.5 * h}, {0.5 * d, -0.5 * h}, {0.5 * d, length - c}, {0.5 * d - c, length}, {0.0, length}});
}

// A deterministic stream of numbers in [0, 1).
struct Random {
    std::uint64_t s;
    double next() {
        s = s * 6364136223846793005ull + 1442695040888963407ull;
        return static_cast<double>((s >> 11) & ((1ull << 53) - 1)) / static_cast<double>(1ull << 53);
    }
    double in(double a, double b) { return a + (b - a) * next(); }
};

// ---- the gear motors of gearmotor.hpp (built once), scaled by s, the end
// of the output shaft at `end`, the shaft along `shaft`, the terminal box
// towards `towards`.
std::vector<gm::Part> motorParts;
int motors = 0;
void gearMotor(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& towards) {
    if (motorParts.empty()) motorParts = gm::build();
    const Vec3 z = shaft.normalized();
    const Vec3 x = (towards - z * dot(towards, z)).normalized() * -1.0;
    const Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const gm::Part& p : motorParts) {
        if (p.name.find("foot") != std::string::npos) continue;
        add(name + ": " + p.name, p.body.transformed(m), p.colour);
    }
    ++motors;
}

// ================================================================ the site

std::size_t rockCount = 0;

void rockAt(const std::string& name, Random& rnd, const Vec3& at, double size) {
    static const std::vector<std::vector<int>> faces = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4}, {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    const std::vector<Vec3> p = {{size * rnd.in(0.8, 1.2), 0.0, 0.0}, {-size * rnd.in(0.8, 1.2), 0.0, 0.0}, {0.0, size * rnd.in(0.7, 1.1), 0.0},
                                 {0.0, -size * rnd.in(0.7, 1.1), 0.0}, {0.0, 0.0, size * rnd.in(0.5, 0.8)}, {0.0, 0.0, -size * rnd.in(0.5, 0.8)}};
    const double turn = rnd.in(0.0, 360.0), tilt = rnd.in(-25.0, 25.0), grey = rnd.in(0.38, 0.56);
    add(name, brep::makePolyhedron(p, faces).transformed(T(at) * R(kZ, turn) * R(kX, tilt)), Vec3{grey, grey * 0.97, grey * 0.92});
    ++rockCount;
}

void site() {
    // The riverbed round the powerhouse pit, and the banks.
    add("riverbed", box(-100000.0, 140000.0, -40000.0, 52000.0, -12000.0, 0.0), kEarth);
    add("riverbed", box(-100000.0, -62000.0, 52000.0, 130000.0, -12000.0, 0.0), kEarth);
    add("riverbed", box(62000.0, 140000.0, 52000.0, 130000.0, -12000.0, 0.0), kEarth);
    add("riverbed", box(-62000.0, 62000.0, 92000.0, 130000.0, -12000.0, 0.0), kEarth);
    add("left bank rock", box(-100000.0, -80000.0, -40000.0, 47500.0, 0.0, 65000.0), kRock);
    add("right bank rock", box(129000.0, 140000.0, -40000.0, 47500.0, 0.0, 65000.0), kRock);
    add("left bank terrace", box(-100000.0, -62000.0, 47500.0, 130000.0, 0.0, kFloor), kRock);
    add("right bank terrace", box(129000.0, 140000.0, 47500.0, 130000.0, 0.0, 20000.0), kRock);
    add("reservoir water glass", box(-80000.0, 129000.0, -40000.0, -12000.0, 54000.0, 55000.0), kWater);
    // A log boom across the reservoir in front of the intakes: floats and
    // the chain between them.
    for (int k = 0; k < 70; ++k) {
        const double x = -76000.0 + 2900.0 * k;
        const double y = -16000.0 - 3000.0 * std::sin(kPi * k / 69.0);
        add("log boom float", cylinderAlongX(450.0, x - 1100.0, x + 1100.0, y, 55100.0), kOrange);
        if (k < 69) {
            const double y2 = -16000.0 - 3000.0 * std::sin(kPi * (k + 1) / 69.0);
            rod("log boom chain", {x + 1100.0, y, 55100.0}, {x + 1800.0, y2, 55100.0}, 40.0, kDark);
        }
    }
    // Rock armour below the stilling basin.
    Random rnd{20261213};
    for (int k = 0; k < 2600; ++k) {
        const double x = rnd.in(64500.0, 126500.0), y = 76000.0 + 36000.0 * std::pow(rnd.next(), 1.3);
        const double size = rnd.in(500.0, 1100.0);
        const double heap = 1800.0 * std::max(0.0, 1.0 - (y - 76000.0) / 36000.0);
        rockAt("armour rock", rnd, {x, y, rnd.in(0.0, heap) + 0.3 * size}, size);
    }
}

// ================================================================ the dam

void dam() {
    // Nine non-overflow monoliths of 16 m, a small joint between them.
    const std::vector<Vec2> block{{0.0, 0.0}, {47500.0, 0.0}, {10000.0, kSlopeTop}, {10000.0, kCrest}, {0.0, kCrest}};
    int n = 0;
    for (double x = -80000.0; x < 64000.0 - 1.0; x += 16000.0) {
        add("dam concrete monolith " + std::to_string(++n), alongX(block, x + 15.0, x + 16000.0 - 15.0), kConcrete);
    }
    // The crest: road, kerbs, railings both sides, lamps.
    add("crest road asphalt", box(-80000.0, 64000.0, 600.0, 9400.0, kCrest, kCrest + 150.0), kAsphalt);
    add("crest kerb concrete", box(-80000.0, 64000.0, 9400.0, 9900.0, kCrest, kCrest + 350.0), kConcrete);
    add("intake deck slab", box(-64000.0, 64000.0, -6000.0, 0.0, kCrest - 1000.0, kCrest), kConcrete);
    const auto railing = [](double x0, double x1, double y, double z) {
        for (double x = x0; x <= x1 + 1.0; x += 2500.0) rod("railing post", {x, y, z}, {x, y, z + 1100.0}, 30.0, kGalv);
        for (const double h : {550.0, 1100.0}) rod("railing rail", {x0, y, z + h}, {x1, y, z + h}, 25.0, kGalv);
    };
    railing(-79500.0, 63500.0, 9700.0, kCrest + 350.0);
    railing(-63500.0, 63500.0, -5800.0, kCrest);
    railing(64500.0, 126500.0, -2300.0, kCrest + 1300.0);
    railing(64500.0, 126500.0, 3300.0, kCrest + 1300.0);
    for (double x = -72000.0; x < 64000.0; x += 16000.0) {
        const Vec3 foot{x, 9650.0, kCrest + 350.0};
        add("lamp post base concrete", box(x - 200.0, x + 200.0, 9450.0, 9850.0, kCrest + 350.0, kCrest + 700.0), kConcrete);
        rod("lamp post", foot, foot + Vec3{0.0, 0.0, 9000.0}, 90.0, kGalv);
        rod("lamp arm", foot + Vec3{0.0, 0.0, 8800.0}, foot + Vec3{0.0, -1800.0, 9200.0}, 50.0, kGalv);
        add("lamp lantern", box(x - 250.0, x + 250.0, 7650.0, 8150.0, kCrest + 9300.0, kCrest + 9450.0), Vec3{1.0, 0.95, 0.8});
    }
}

// The four intakes: walls in front of the upstream face, a sill, a curtain
// wall and two trash racks of three panels each.
void intakes() {
    for (int u = 0; u < 4; ++u) {
        const double xp = kUnitX[u] + kSpiral0;
        const std::string name = "intake " + std::to_string(u + 1);
        for (const double dx : {-6000.0, 0.0, 6000.0}) add(name + " pier concrete", box(xp + dx - 500.0, xp + dx + 500.0, -6000.0, 0.0, 30000.0, kCrest - 1000.0), kConcrete);
        add(name + " sill concrete", box(xp - 6500.0, xp + 6500.0, -6000.0, 0.0, 30000.0, 32000.0), kConcrete);
        add(name + " curtain wall concrete", box(xp - 6500.0, xp + 6500.0, -6000.0, -4800.0, 48000.0, kCrest - 1000.0), kConcrete);
        add(name + " bellmouth", brep::makeCone(4200.0, 3200.0, 2500.0).rotated(kX, -kPi / 2.0).translated({xp, -300.0, 42000.0}), kPenstock);
        for (const double side : {-3000.0, 3000.0}) {
            const double xc = xp + side;
            for (int panel = 0; panel < 3; ++panel) {
                const double z0 = 32000.0 + panel * 5333.0, z1 = z0 + 5333.0;
                add(name + " rack frame", box(xc - 2500.0, xc + 2500.0, -5700.0, -5500.0, z0, z0 + 200.0), kDark);
                add(name + " rack frame", box(xc - 2500.0, xc + 2500.0, -5700.0, -5500.0, z1 - 200.0, z1), kDark);
                for (int b = 0; b < 31; ++b) {
                    const double x = xc - 2250.0 + 150.0 * b;
                    add(name + " rack bar", box(x - 6.0, x + 6.0, -5900.0, -5780.0, z0 + 200.0, z1 - 200.0), kDark);
                }
                for (int s = 1; s <= 3; ++s) add(name + " rack spacer", cylinderAlongX(18.0, xc - 2400.0, xc + 2400.0, -5800.0, z0 + s * 1333.0), kDark);
            }
        }
    }
}

// The crest gantry crane over the intakes, holding a bulkhead gate.
void crestGantry() {
    const double xg = kUnitX[1] + kSpiral0, top = kCrest + 12000.0;
    const std::string n = "crest gantry";
    for (const double y : {-4500.0, 8500.0}) {
        add(n + " rail", box(-63500.0, 63500.0, y - 60.0, y + 60.0, kCrest, kCrest + 200.0), kRail);
        add(n + " sill beam", box(xg - 4800.0, xg + 4800.0, y - 400.0, y + 400.0, kCrest + 900.0, kCrest + 1700.0), kYellow);
        for (const double dx : {-3800.0, 3800.0}) {
            add(n + " wheel", cylinderAlongY(450.0, y - 120.0, y + 120.0, xg + dx, kCrest + 650.0), kDark);
            add(n + " leg", box(xg + dx * 0.85 - 450.0, xg + dx * 0.85 + 450.0, y - 450.0, y + 450.0, kCrest + 1700.0, top), kYellow);
        }
        gearMotor(n + " travel drive " + std::to_string(y > 0.0 ? 2 : 1), 1.9, {xg + 3800.0, y + 120.0, kCrest + 650.0}, {0.0, -1.0, 0.0}, kZ);
    }
    for (const double dx : {-2000.0, 2000.0}) add(n + " girder", box(xg + dx - 500.0, xg + dx + 500.0, -9500.0, 9500.0, top, top + 1500.0), kYellow);
    for (const double y : {-9000.0, 9000.0}) add(n + " end tie", box(xg - 2600.0, xg + 2600.0, y - 400.0, y + 400.0, top, top + 1500.0), kYellow);
    for (const double y : {-4500.0, 8500.0}) add(n + " top tie", box(xg - 4400.0, xg + 4400.0, y - 450.0, y + 450.0, top - 900.0, top), kYellow);
    // The trolley at the upstream end, its drum and hoist.
    const double yt = -7000.0, zt = top + 1500.0;
    add(n + " trolley frame", box(xg - 2600.0, xg + 2600.0, yt - 1500.0, yt + 1500.0, zt, zt + 500.0), kYellow);
    add(n + " hoist drum", cylinderAlongX(500.0, xg - 1600.0, xg + 900.0, yt, zt + 1100.0), kSteel);
    for (const double x : {xg - 1800.0, xg + 1100.0}) add(n + " drum bearing", box(x - 200.0, x + 200.0, yt - 400.0, yt + 400.0, zt + 500.0, zt + 1300.0), kCast);
    gearMotor(n + " hoist drive", 2.0, {xg + 900.0, yt, zt + 1100.0}, {-1.0, 0.0, 0.0}, kZ);
    // The bulkhead gate on its hook block.
    const double gz0 = kCrest + 2800.0, gz1 = gz0 + 6000.0;
    add(n + " hook block", box(xg - 700.0, xg + 700.0, yt - 350.0, yt + 350.0, gz1 + 1400.0, gz1 + 2600.0), kYellow);
    for (const double dx : {-450.0, 450.0}) {
        rod(n + " hoist rope", {xg + dx, yt, gz1 + 2600.0}, {xg + dx, yt, zt + 600.0}, 30.0, kDark);
        rod(n + " sling", {xg + dx, yt, gz1 + 1400.0}, {xg + dx * 6.0, yt, gz1}, 30.0, kDark);
    }
    add("bulkhead gate skin plate", box(xg - 3500.0, xg + 3500.0, yt - 300.0, yt - 260.0, gz0, gz1), kGate);
    for (int k = 0; k < 6; ++k) {
        const double z = gz0 + 300.0 + k * 1080.0;
        add("bulkhead gate girder", box(xg - 3300.0, xg + 3300.0, yt - 260.0, yt + 300.0, z - 150.0, z + 150.0), kGate);
    }
    for (const double sx : {-1.0, 1.0}) {
        const double xe = xg + sx * 3400.0;
        add("bulkhead gate end post", box(xe - 100.0, xe + 100.0, yt - 260.0, yt + 300.0, gz0, gz1), kGate);
        for (int k = 0; k < 4; ++k) add("bulkhead gate wheel", cylinderAlongX(330.0, xe - 150.0, xe + 150.0, yt + 640.0, gz0 + 700.0 + k * 1500.0), kDark);
    }
}

// ================================================================ penstocks

void penstocks() {
    const double c = 0.6, s = 0.8;  // the downstream face falls 4 in 3
    const Vec3 d{0.0, c, -s}, n{0.0, s, c};
    for (int u = 0; u < 4; ++u) {
        const double xp = kUnitX[u] + kSpiral0;
        const std::string name = "penstock " + std::to_string(u + 1);
        const brep::Path path = brep::Path({xp, 0.0, 42000.0}, {0.0, 1.0, 0.0})
                                    .line(16000.0)
                                    .arc(10000.0, std::atan2(s, c), {0.0, 0.0, -1.0})
                                    .line(35000.0)
                                    .arc(10000.0, std::atan2(s, c), {0.0, 1.0, 0.0})
                                    .line(kYc - 53000.0);
        add(name, brep::sweepCircle(3000.0, path), kPenstock);
        // Stiffener rings and saddles on the slope, the slope starting at
        // (y 24000, z 38000).
        const Vec3 start{xp, 24000.0, 38000.0};
        const brep::Body ring = ringZ(2990.0, 3300.0, -80.0, 80.0);
        for (double t = 1250.0; t < 33000.0; t += 2500.0) add(name + " stiffener ring", ring.transformed(along(start + d * t, d, kX)), kPenstock);
        for (double t = 2500.0; t < 34000.0; t += 5000.0) {
            const Vec3 at = start + d * t - n * 3500.0;
            add(name + " saddle concrete", brep::makeBox({5600.0, 1400.0, 1100.0}, {}).transformed(basis(kX, d, n, at)), kConcrete);
        }
        add(name + " expansion joint", ringZ(2990.0, 3450.0, -400.0, 400.0).transformed(along(start + d * 33800.0, d, kX)), kSteel);
        // The spherical inlet valve in the powerhouse.
        const Vec3 v{xp, 59000.0, kZc};
        add(name + " inlet valve body", brep::makeSphere(3900.0).translated(v), kGate);
        static const brep::Body flangeBolt = hexBolt(64.0, 560.0).rotated(kX, -kPi / 2.0);
        static const brep::Body flangeNut = gm::hexNut(33.0, 96.0, 52.0).rotated(kX, -kPi / 2.0);
        for (const double dy : {-4400.0, 4400.0}) {
            add(name + " valve flange", ringZ(2990.0, 3800.0, -200.0, 200.0).rotated(kX, -kPi / 2.0).translated(v + Vec3{0.0, dy, 0.0}), kGate);
            for (int k = 0; k < 36; ++k) {
                const Vec2 q = polar2(3500.0, 10.0 * k + 5.0);
                add(name + " flange bolt", flangeBolt.translated(v + Vec3{q.x, dy - 230.0, q.y}), kDark);
                add(name + " flange nut", flangeNut.translated(v + Vec3{q.x, dy + 230.0, q.y}), kDark);
            }
        }
        for (const double sx : {-1.0, 1.0}) {
            add(name + " valve trunnion", cylinderAlongX(900.0, sx > 0 ? xp + 3600.0 : xp - 4700.0, sx > 0 ? xp + 4700.0 : xp - 3600.0, v.y, v.z), kGate);
            add(name + " valve pedestal concrete", box(xp + sx * 4150.0 - 700.0, xp + sx * 4150.0 + 700.0, v.y - 1200.0, v.y + 1200.0, -8000.0, v.z - 900.0), kConcrete);
        }
        add(name + " valve lever", box(xp + 4700.0, xp + 5000.0, v.y - 300.0, v.y + 300.0, v.z, v.z + 2600.0), kGate);
        hydraulic(name + " valve servomotor", {xp + 4850.0, v.y - 5200.0, v.z + 1500.0}, {xp + 4850.0, v.y, v.z + 2400.0}, 380.0, kGate);
    }
}

// ================================================================ spillway

void spillway() {
    const std::vector<Vec2> pier{{0.0, 0.0}, {47500.0, 0.0}, {20000.0, 36667.0}, {20000.0, kCrest}, {-2500.0, kCrest}, {-2500.0, 44000.0}, {0.0, 42000.0}};
    const std::vector<Vec2> ogee{{0.0, 0.0},       {49000.0, 0.0},    {45625.0, 2500.0}, {12625.0, 46500.0}, {9000.0, 47300.0},
                                 {6500.0, 47800.0}, {4000.0, 48000.0}, {2000.0, 47700.0}, {500.0, 47000.0},   {0.0, 46000.0}};
    for (int p = 0; p <= 4; ++p) {
        const double x0 = p < 4 ? kBay[p] - 3000.0 : kBay[3] + 12000.0;
        add("spillway pier concrete " + std::to_string(p + 1), alongX(pier, x0 + 10.0, x0 + 3000.0 - 10.0), kConcrete);
    }
    for (int b = 0; b < 4; ++b) add("spillway ogee concrete " + std::to_string(b + 1), alongX(ogee, kBay[b] + 10.0, kBay[b] + 12000.0 - 10.0), kConcrete);
    add("spillway bridge deck slab", box(64000.0, 127000.0, -2500.0, 3500.0, kCrest, kCrest + 1200.0), kConcrete);
    add("spillway bridge asphalt", box(64000.0, 127000.0, -1800.0, 2800.0, kCrest + 1200.0, kCrest + 1300.0), kAsphalt);

    // The radial gates. Trunnion at (y 17000, z 52000), skin radius 13.6 m,
    // from the crest (angle -17.1) to the top (36.0), angles from -y upward.
    const double R = 13600.0;
    const Vec2 tr{17000.0, 52000.0};
    const auto P = [&](double r, double deg) { return Vec2{tr.x - r * std::cos(radians(deg)), tr.y + r * std::sin(radians(deg))}; };
    const auto at = [&](double x, Vec2 p) { return Vec3{x, p.x, p.y}; };
    static const brep::Body hubBolt = hexBolt(36.0, 160.0);
    for (int b = 0; b < 4; ++b) {
        const double x0 = kBay[b], x1 = x0 + 12000.0;
        const std::string name = "radial gate " + std::to_string(b + 1);
        std::vector<Vec2> skin;
        for (int i = 0; i <= 24; ++i) skin.push_back(P(R, -17.1 + 53.1 * i / 24.0));
        for (int i = 24; i >= 0; --i) skin.push_back(P(R - 80.0, -17.1 + 53.1 * i / 24.0));
        add(name + " skin plate", alongX(skin, x0 + 100.0, x1 - 100.0), kGate);
        std::vector<Vec2> rib;
        for (int i = 0; i <= 12; ++i) rib.push_back(P(R - 80.0, -16.5 + 52.0 * i / 12.0));
        for (int i = 12; i >= 0; --i) rib.push_back(P(R - 420.0, -16.5 + 52.0 * i / 12.0));
        for (int r = 1; r <= 9; ++r) {
            const double xr = x0 + 1200.0 * r;
            add(name + " skin rib", alongX(rib, xr - 15.0, xr + 15.0), kGate);
        }
        for (const double a : {-11.0, 1.0, 13.0, 25.0}) {
            add(name + " girder", alongX({P(R - 80.0, a - 0.6), P(R - 80.0, a + 0.6), P(R - 1080.0, a + 0.6), P(R - 1080.0, a - 0.6)}, x0 + 250.0, x1 - 250.0), kGate);
        }
        for (const double ax : {x0 + 1300.0, x1 - 1300.0}) {
            const Vec3 t = at(ax, tr);
            const Vec3 lo = at(ax, P(R - 1080.0, -9.0)), hi = at(ax, P(R - 1080.0, 23.0));
            strut(name + " arm", t, lo, 500.0, 700.0, kGate);
            strut(name + " arm", t, hi, 500.0, 700.0, kGate);
            strut(name + " arm brace", (t + lo) * 0.5, (t + hi) * 0.5, 300.0, 400.0, kGate);
            strut(name + " arm brace", lo, (t + hi) * 0.5, 300.0, 400.0, kGate);
            add(name + " trunnion hub", cylinderAlongX(650.0, ax - 400.0, ax + 400.0, tr.x, tr.y), kCast);
            const bool left = ax < x0 + 6000.0;
            add(name + " trunnion pin", cylinderAlongX(220.0, left ? x0 : ax - 600.0, left ? ax + 600.0 : x1, tr.x, tr.y), kSteel);
            add(name + " trunnion bracket", box(left ? x0 : x1 - 700.0, left ? x0 + 700.0 : x1, tr.x - 1200.0, tr.x + 1200.0, tr.y - 1200.0, tr.y + 1200.0), kCast);
            const double face = left ? ax + 400.0 : ax - 400.0;
            for (int k = 0; k < 10; ++k) {
                const Vec2 q = polar2(480.0, 36.0 * k);
                add(name + " hub bolt", hubBolt.rotated(kY, left ? -kPi / 2.0 : kPi / 2.0).translated({face, tr.x + q.x, tr.y + q.y}), kDark);
            }
        }
        // The hoist: a beam on posts over the bay, two cylinders to the top
        // of the gate.
        for (const double px : {x0 - 1500.0, x1 + 1500.0}) add(name + " hoist post", box(px - 500.0, px + 500.0, 11500.0, 12500.0, kCrest, kCrest + 7000.0), kGalv);
        add(name + " hoist beam", box(x0 - 2000.0, x1 + 2000.0, 11400.0, 12600.0, kCrest + 7000.0, kCrest + 8000.0), kGalv);
        const Vec2 lug = P(R, 33.0);
        for (const double hx : {x0 + 800.0, x1 - 800.0}) {
            add(name + " lifting lug", box(hx - 150.0, hx + 150.0, lug.x - 300.0, lug.x + 300.0, lug.y - 300.0, lug.y + 300.0), kGate);
            hydraulic(name + " hoist", {hx, 12000.0, kCrest + 6800.0}, at(hx, lug), 320.0, kRed);
        }
    }

    // The stilling basin: slab, training walls, chute and baffle blocks,
    // a dentated end sill.
    add("stilling basin slab concrete", box(64000.0, 127000.0, 45000.0, 75000.0, -3000.0, 0.0), kConcrete);
    add("training wall concrete", box(62000.0, 64000.0, 20000.0, 75000.0, 0.0, 15000.0), kConcrete);
    add("training wall concrete", box(127000.0, 129000.0, 20000.0, 75000.0, 0.0, 15000.0), kConcrete);
    for (double x = 65500.0; x < 126000.0; x += 3000.0) {
        add("chute block concrete", alongX({{49200.0, 0.0}, {51000.0, 0.0}, {51000.0, 1200.0}, {49800.0, 1200.0}}, x - 600.0, x + 600.0), kConcrete);
        for (const double y : {56000.0, 60000.0}) {
            const double xx = y > 58000.0 ? x + 1500.0 : x;
            if (xx > 126000.0) continue;
            add("baffle block concrete", alongX({{y, 0.0}, {y + 1600.0, 0.0}, {y + 1600.0, 1800.0}, {y + 600.0, 1800.0}}, xx - 700.0, xx + 700.0), kConcrete);
        }
        add("end sill tooth concrete", alongX({{72000.0, 1500.0}, {74000.0, 1500.0}, {74000.0, 2600.0}, {72600.0, 2600.0}}, x - 700.0, x + 700.0), kConcrete);
    }
    add("end sill concrete", alongX({{70000.0, 0.0}, {75000.0, 0.0}, {75000.0, 1500.0}, {71500.0, 1500.0}}, 64000.0, 127000.0), kConcrete);
}

// ================================================================ the units

std::size_t wicketGates = 0, statorBars = 0, poles = 0, runnerBlades = 0;

// A thin, bent strip from (rOut, aOut) to (rIn, aIn) at height z, about the
// unit's axis at c: six corners.
brep::Section bladeSection(const Vec3& c, double rOut, double aOut, double rIn, double aIn, double z, double thick) {
    const auto point = [&](double t) { return polar2(rOut + (rIn - rOut) * t, aOut + (aIn - aOut) * t); };
    std::vector<Vec3> top, bottom;
    for (int i = 0; i < 3; ++i) {
        const double t = i / 2.0;
        const Vec2 p = point(t), p2 = point(std::min(1.0, t + 0.05)), p1 = point(std::max(0.0, t - 0.05));
        Vec2 n{-(p2.y - p1.y), p2.x - p1.x};
        const double len = std::sqrt(n.x * n.x + n.y * n.y);
        n = {n.x / len * 0.5 * thick, n.y / len * 0.5 * thick};
        top.push_back({c.x + p.x + n.x, c.y + p.y + n.y, z});
        bottom.push_back({c.x + p.x - n.x, c.y + p.y - n.y, z});
    }
    std::vector<Vec3> corners = top;
    for (int i = 2; i >= 0; --i) corners.push_back(bottom[static_cast<std::size_t>(i)]);
    return brep::Section::polygon(corners);
}

std::vector<Vec2> foil(double chord, double thick) {
    const double h = 0.5 * chord;
    return {{-h, 0.0}, {-0.6 * h, 0.45 * thick}, {0.2 * h, 0.5 * thick}, {h, 0.0}, {0.2 * h, -0.35 * thick}, {-0.6 * h, -0.3 * thick}};
}
std::vector<Vec2> placed(const std::vector<Vec2>& p, double turnDegrees, const Vec2& at) {
    std::vector<Vec2> q;
    const double c = std::cos(radians(turnDegrees)), s = std::sin(radians(turnDegrees));
    for (const Vec2& v : p) q.push_back({at.x + c * v.x - s * v.y, at.y + s * v.x + c * v.y});
    return q;
}

void turbine(int u) {
    const double xu = kUnitX[u];
    const Vec3 c{xu, kYc, 0.0};
    const double zc = kZc;
    const std::string n = "unit " + std::to_string(u + 1) + " ";
    const auto put = [&](const brep::Body& b) { return b.translated(c); };

    // Spiral case: 23 bends of a torus, smaller and closer in as they go round.
    for (int k = 0; k < 23; ++k) {
        const double phi = 15.0 * k, rho = 3000.0 * std::sqrt(1.0 - 0.85 * phi / 360.0), r = 4800.0 + rho;
        const Vec3 start{xu + r * std::cos(radians(phi)), kYc + r * std::sin(radians(phi)), zc};
        const brep::Path path = brep::Path(start, {-std::sin(radians(phi)), std::cos(radians(phi)), 0.0}).arc(r, radians(15.0), {-std::cos(radians(phi)), -std::sin(radians(phi)), 0.0});
        add(n + "spiral case segment", brep::sweepCircle(rho, path), kPenstock);
    }
    // Stay ring and vanes.
    add(n + "stay ring upper", put(ringZ(4400.0, 5000.0, zc + 900.0, zc + 1300.0)), kCast);
    add(n + "stay ring lower", put(ringZ(4400.0, 5000.0, zc - 1300.0, zc - 900.0)), kCast);
    for (int k = 0; k < 20; ++k) {
        const double a = 18.0 * k + 9.0;
        add(n + "stay vane", put(brep::extrude(placed(foil(900.0, 170.0), a + 70.0, polar2(4600.0, a)), 1800.0).translated({0.0, 0.0, zc - 900.0})), kCast);
    }
    add(n + "bottom ring", put(ringZ(2700.0, 4300.0, zc - 1300.0, zc - 900.0)), kCast);

    // Head cover: a stepped plate, holes for the wicket gate stems.
    brep::Body cover = brep::revolve({{700.0, 0.0}, {4300.0, 0.0}, {4300.0, 500.0}, {2500.0, 500.0}, {2000.0, 1500.0}, {700.0, 1500.0}}).translated({0.0, 0.0, zc + 900.0});
    cover = step("head cover", "stem holes", cover, [&](const brep::Body& b) {
        brep::Body r = b;
        for (int k = 0; k < 24; ++k) {
            const Vec2 p = polar2(3500.0, 15.0 * k);
            r = r - brep::makeCylinder(110.0, 800.0).translated({p.x, p.y, zc + 800.0});
        }
        return r;
    });
    add(n + "head cover", put(cover), kCast);
    static const brep::Body coverBolt = hexBolt(48.0, 300.0).rotated(kX, kPi);
    for (int k = 0; k < 48; ++k) {
        const Vec2 p = polar2(4050.0, 7.5 * k + 3.75);
        add(n + "head cover bolt", coverBolt.translated({xu + p.x, kYc + p.y, zc + 1400.0}), kDark);
    }

    // Wicket gates, stems, levers, links and pins; the regulating ring.
    const double zl = zc + 3350.0;
    brep::Body ring = ringZ(2850.0, 3350.0, zc + 3000.0, zc + 3250.0);
    std::vector<Vec3> lugs;
    for (int k = 0; k < 24; ++k) {
        const double a = 15.0 * k;
        const Vec2 p = polar2(3500.0, a);
        add(n + "wicket gate", put(brep::extrude(placed(foil(760.0, 130.0), a + 55.0, p), 1800.0).translated({0.0, 0.0, zc - 900.0})), kSteel);
        add(n + "wicket gate stem", put(diskZ(90.0, zc + 900.0, zc + 3600.0).translated({p.x, p.y, 0.0})), kSteel);
        add(n + "stem bushing", put(ringZ(90.0, 170.0, zc + 1400.0, zc + 1650.0).translated({p.x, p.y, 0.0})), kCopper);
        add(n + "stem cap", put(diskZ(130.0, zc + 3600.0, zc + 3700.0).translated({p.x, p.y, 0.0})), kDark);
        const Vec3 P{p.x, p.y, zl}, t{-std::sin(radians(a)), std::cos(radians(a)), 0.0};
        const Vec3 E = P + t * 650.0;
        const double rE = std::hypot(E.x, E.y);
        const Vec3 Q{E.x * 3100.0 / rE, E.y * 3100.0 / rE, zl};
        add(n + "gate lever", put(strutBody(P, E, 160.0, 220.0)), kYellow);
        add(n + "gate link", put(strutBody(E + Vec3{0.0, 0.0, 150.0}, Q + Vec3{0.0, 0.0, 150.0}, 100.0, 140.0)), kYellow);
        add(n + "link pin", put(diskZ(45.0, zl - 100.0, zl + 300.0).translated({E.x, E.y, 0.0})), kDark);
        add(n + "link pin", put(diskZ(45.0, zl - 50.0, zl + 300.0).translated({Q.x, Q.y, 0.0})), kDark);
        add(n + "shear pin", put(diskZ(30.0, zl + 80.0, zl + 260.0).translated({P.x + t.x * 200.0, P.y + t.y * 200.0, 0.0})), kRed);
        lugs.push_back(Q);
        ++wicketGates;
    }
    ring = step("regulating ring", "lugs", ring, [&](const brep::Body& b) {
        brep::Body r = b;
        for (const Vec3& q : lugs) r = r | diskZ(110.0, zc + 3150.0, zc + 3420.0).translated({q.x, q.y, 0.0});
        return r;
    });
    add(n + "regulating ring", put(ring), kSteel);
    for (int k = 0; k < 8; ++k) add(n + "ring support pad", put(radialBox({300.0, 300.0, 1600.0}, 3100.0, 45.0 * k + 22.5, zc + 2200.0)), kCast);
    // Two servomotors pull the ring round.
    for (const double a : {0.0, 180.0}) {
        add(n + "ring arm", put(radialBox({450.0, 300.0, 200.0}, 3550.0, a, zc + 3150.0)), kSteel);
        const Vec3 lug = c + polar3(3700.0, a, zc + 3150.0);
        const Vec3 t{-std::sin(radians(a)), std::cos(radians(a)), 0.0};
        const Vec3 foot = lug - t * 3600.0;
        hydraulic(n + "servomotor", foot, lug, 280.0, kGreen);
        const Vec3 out = Vec3{foot.x - c.x, foot.y - c.y, 0.0}.normalized();
        add(n + "servomotor bracket", strutBody(foot, c + Vec3{0.0, 0.0, foot.z} + out * 5650.0, 500.0, 500.0), kCast);
    }

    // Runner: crown, band, 13 blades, cone.
    add(n + "runner crown", put(brep::revolve({{600.0, zc + 150.0}, {2000.0, zc + 300.0}, {2850.0, zc + 550.0}, {2850.0, zc + 850.0}, {600.0, zc + 850.0}})), kRunner);
    add(n + "runner band", put(brep::revolve({{2780.0, zc - 150.0}, {2900.0, zc - 150.0}, {2620.0, zc - 1150.0}, {2500.0, zc - 1150.0}})), kRunner);
    add(n + "runner cone", brep::makeCone(150.0, 700.0, 1300.0).translated(c + Vec3{0.0, 0.0, zc - 1150.0}), kRunner);
    for (int k = 0; k < 13; ++k) {
        const double a = 360.0 * k / 13.0;
        const brep::Body blade = brep::loft({bladeSection(c, 2800.0, a, 1700.0, a + 30.0, zc + 480.0, 70.0), bladeSection(c, 2810.0, a - 6.0, 1950.0, a + 26.0, zc - 150.0, 70.0),
                                             bladeSection(c, 2560.0, a - 14.0, 2250.0, a + 14.0, zc - 1050.0, 60.0)});
        if (u == 0 && k == 0) step("runner blade", "", blade, [](const brep::Body& b) { return b; });
        add(n + "runner blade", blade, kRunner);
        ++runnerBlades;
    }

    // Shaft, coupling, guide bearing.
    add(n + "shaft", diskZ(600.0, zc + 850.0, 20600.0).translated(c), kSteel);
    add(n + "coupling flange", diskZ(1150.0, 10400.0, 10600.0).translated(c), kSteel);
    add(n + "coupling flange", diskZ(1150.0, 10600.0, 10800.0).translated(c), kSteel);
    static const brep::Body couplingBolt = hexBolt(64.0, 500.0);
    static const brep::Body couplingNut = gm::hexNut(33.0, 96.0, 52.0);
    for (int k = 0; k < 16; ++k) {
        const Vec2 p = polar2(950.0, 22.5 * k + 11.25);
        add(n + "coupling bolt", couplingBolt.translated({xu + p.x, kYc + p.y, 10400.0}), kDark);
        add(n + "coupling nut", couplingNut.translated({xu + p.x, kYc + p.y, 10800.0}), kDark);
    }
    add(n + "turbine guide bearing", put(ringZ(620.0, 1500.0, zc + 2400.0, zc + 3000.0)), kCast);

    // Pit liner, draft tube.
    brep::Body liner = ringZ(5600.0, 5900.0, zc + 1400.0, kFloor - 1000.0);
    liner = step("pit liner", "quarter cut away", liner, [](const brep::Body& b) { return b - unitQuarter(0.0, 20000.0); });
    add(n + "pit liner", put(liner), kSteel);
    add(n + "draft tube cone", put(brep::revolve({{2500.0, zc - 1200.0}, {2560.0, zc - 1200.0}, {3260.0, zc - 5000.0}, {3200.0, zc - 5000.0}})), kSteel);
    add(n + "draft tube elbow", brep::sweepCircle(3200.0, brep::Path(c + Vec3{0.0, 0.0, zc - 5000.0}, {0.0, 0.0, -1.0}).arc(5000.0, kPi / 2.0, {0.0, 1.0, 0.0})), kSteel);
    add(n + "draft tube diffuser", brep::makeCone(3200.0, 4500.0, 16000.0).rotated(kX, -kPi / 2.0).translated(c + Vec3{0.0, 5000.0, zc - 10000.0}), kSteel);
}

void generator(int u) {
    const double xu = kUnitX[u];
    const Vec3 c{xu, kYc, 0.0};
    const std::string n = "unit " + std::to_string(u + 1) + " ";
    const auto put = [&](const brep::Body& b) { return b.translated(c); };

    brep::Body barrel = ringZ(7800.0, 8800.0, kFloor, kFloor + 5300.0);
    barrel = step("generator barrel", "quarter cut away", barrel, [](const brep::Body& b) { return b - unitQuarter(0.0, 30000.0); });
    add(n + "generator barrel concrete", put(barrel), kConcrete);

    brep::Body frame = ringZ(6400.0, 7000.0, 14000.0, 18200.0);
    frame = step("stator frame", "quarter cut away", frame, [](const brep::Body& b) { return b - unitQuarter(0.0, 30000.0); });
    add(n + "stator frame", put(frame), kGreen);
    // Stator core: 240 slots.
    std::vector<Vec2> slotted;
    for (int k = 0; k < 360; ++k) {
        const double a = 1.0 * k, w = 0.26;
        for (const auto& [r, da] : std::vector<std::pair<double, double>>{{5300.0, -w}, {5480.0, -w}, {5480.0, w}, {5300.0, w}}) slotted.push_back(polar2(r / std::cos(radians(da)), a + da));
    }
    brep::Body core = brep::extrude(circlePoly(6400.0, 720), 2800.0, {slotted}).translated({0.0, 0.0, 14600.0});
    if (u == 0) step("stator core", "", core, [](const brep::Body& b) { return b; });
    core = step("stator core", "quarter cut away", core, [](const brep::Body& b) { return b - unitQuarter(0.0, 30000.0); });
    add(n + "stator core", put(core), kLamination);
    for (int k = 0; k < 360; ++k) {
        add(n + "stator bar", put(radialBox({170.0, 46.0, 3800.0}, 5395.0, 1.0 * k, 16000.0)), kCopper);
        ++statorBars;
    }
    for (int k = 0; k < 8; ++k) {
        const double a = 45.0 * k + 22.5;
        if (inCut(a)) continue;
        add(n + "air cooler", put(radialBox({500.0, 2200.0, 3200.0}, 7250.0, a, 16100.0)), kGalv);
        for (int f = 0; f < 10; ++f) add(n + "cooler fin", put(radialBox({60.0, 2100.0, 30.0}, 7530.0, a, 14700.0 + 300.0 * f)), kGalv);
        add(n + "cooler water pipe", put(radialBox({180.0, 180.0, 1800.0}, 7600.0, a + 4.0, 18700.0)), kGreen);
    }

    // Rotor: rim, 48 poles with coils, spider.
    add(n + "rotor rim", put(ringZ(4300.0, 5050.0, 14600.0, 17400.0)), kSteel);
    brep::Body coil = brep::makeBox({80.0, 620.0, 2700.0}, {});
    coil = step("pole coil", "window", coil, [](const brep::Body& b) { return b - brep::makeBox({100.0, 420.0, 2500.0}, {}); });
    for (int k = 0; k < 48; ++k) {
        const double a = 7.5 * k;
        add(n + "pole body", put(radialBox({100.0, 400.0, 2600.0}, 5100.0, a, 16000.0)), kSteel);
        add(n + "pole shoe", put(radialBox({90.0, 560.0, 2600.0}, 5195.0, a, 16000.0)), kSteel);
        add(n + "pole coil", put(coil.translated({5100.0, 0.0, 16000.0}).rotated(kZ, radians(a))), kPole);
        for (int d = -3; d <= 3; ++d) add(n + "damper bar", put(diskZ(16.0, 14650.0, 17350.0).translated({5215.0, 70.0 * d, 0.0}).rotated(kZ, radians(a))), kCopper);
        ++poles;
    }
    add(n + "spider hub", put(diskZ(1300.0, 14500.0, 17500.0)), kSteel);
    for (int k = 0; k < 12; ++k) {
        const Vec2 p = polar2(4680.0, 30.0 * k + 15.0);
        add(n + "brake jack", put(diskZ(130.0, 13700.0, 14350.0).translated({p.x, p.y, 0.0})), kRed);
        add(n + "brake pad", put(radialBox({300.0, 420.0, 80.0}, 4680.0, 30.0 * k + 15.0, 14400.0)), kDark);
    }
    static const brep::Body anchor = hexBolt(56.0, 400.0).rotated(kX, kPi);
    for (int k = 0; k < 12; ++k) {
        const double a = 30.0 * k;
        add(n + "stator soleplate", put(radialBox({900.0, 700.0, 1000.0}, 6700.0, a, kFloor + 500.0)), kCast);
        for (const double da : {-2.0, 2.0}) {
            const Vec2 p = polar2(6700.0, a + da);
            add(n + "soleplate anchor bolt", anchor.translated({xu + p.x, kYc + p.y, kFloor + 1000.0}), kDark);
        }
    }
    for (int k = 0; k < 8; ++k) add(n + "spider arm", put(radialBox({3000.0, 260.0, 2000.0}, 2800.0, 45.0 * k, 16000.0)), kSteel);

    // Brackets, thrust bearing, exciter.
    for (int k = 0; k < 6; ++k) add(n + "upper bracket arm", put(radialBox({5500.0, 400.0, 700.0}, 4250.0, 60.0 * k + 30.0, 18650.0)), kGreen);
    add(n + "thrust bearing housing", put(diskZ(1600.0, 18000.0, 19600.0)), kGreen);
    add(n + "exciter", put(ringZ(650.0, 1400.0, 19600.0, 20600.0)), kGreen);
    add(n + "exciter cover", put(diskZ(1450.0, 20600.0, 20800.0)), kDark);
    for (int k = 0; k < 4; ++k) add(n + "lower bracket arm", put(radialBox({5200.0, 400.0, 600.0}, 3600.0, 90.0 * k + 45.0, 13400.0)), kGreen);

    // The governor and its oil pressure unit on the floor.
    const Vec3 g{xu + 9000.0, kYc - 9000.0, kFloor};
    add(n + "governor cabinet", box(g.x - 900.0, g.x + 900.0, g.y - 500.0, g.y + 500.0, kFloor, kFloor + 2200.0), kCabinet);
    add(n + "oil pressure tank", diskZ(800.0, kFloor + 600.0, kFloor + 3400.0).translated({g.x, g.y + 2200.0, 0.0}), kGreen);
    add(n + "oil pressure tank head", brep::makeSphere(800.0).translated({g.x, g.y + 2200.0, kFloor + 3400.0}), kGreen);
    add(n + "oil sump tank", box(g.x - 1300.0, g.x + 1300.0, g.y + 1300.0, g.y + 3100.0, kFloor, kFloor + 600.0), kGreen);
}

// ================================================================ powerhouse

void substructure() {
    add("base slab concrete", box(-61500.0, 61500.0, 52000.0, 90000.0, -10000.0, -8000.0), kConcrete);
    for (int k = 0; k <= 4; ++k) {
        const double x = -60000.0 + 30000.0 * k;
        add("unit pier concrete", box(x - 1500.0, x + 1500.0, 52000.0, 90000.0, -8000.0, kFloor - 1000.0), kConcrete);
    }
    add("upstream wall concrete", box(-61500.0, 61500.0, 52000.0, 54000.0, -8000.0, kFloor - 1000.0), kConcrete);
    add("downstream wall concrete", box(0.0, 61500.0, 88000.0, 90000.0, -8000.0, kFloor - 1000.0), kConcrete);
    brep::Body floor = box(-61500.0, 61500.0, 52000.0, 90000.0, kFloor - 1000.0, kFloor);
    floor = step("generator floor", "generator wells", floor, [](const brep::Body& b) {
        brep::Body r = b;
        for (const double x : kUnitX) r = r - brep::makeCylinder(6500.0, 3000.0).translated({x, kYc, kFloor - 2000.0});
        return r;
    });
    floor = step("generator floor", "cut away for the view", floor, [](const brep::Body& b) { return b - box(-62000.0, 0.0, kYc, 91000.0, kFloor - 2000.0, kFloor + 1000.0); });
    add("generator floor concrete slab", floor, kConcrete);
    // A railing along the cut edge of the floor, round the wells.
    for (double x = -61000.0; x <= -500.0; x += 1500.0) {
        bool overWell = false;
        for (const double ux : kUnitX) overWell = overWell || std::abs(x - ux) < 6800.0;
        if (overWell) continue;
        rod("floor railing post", {x, kYc - 150.0, kFloor}, {x, kYc - 150.0, kFloor + 1100.0}, 30.0, kYellow);
    }
    for (const auto& [x0, x1] : std::vector<std::pair<double, double>>{{-61000.0, -51800.0}, {-38200.0, -21800.0}, {-8200.0, -500.0}}) {
        for (const double h : {550.0, 1100.0}) rod("floor railing rail", {x0, kYc - 150.0, kFloor + h}, {x1, kYc - 150.0, kFloor + h}, 25.0, kYellow);
    }
    for (double y = kYc; y <= 89500.0; y += 1500.0) rod("floor railing post", {150.0, y, kFloor}, {150.0, y, kFloor + 1100.0}, 30.0, kYellow);
    for (const double h : {550.0, 1100.0}) rod("floor railing rail", {150.0, kYc, kFloor + h}, {150.0, 89500.0, kFloor + h}, 25.0, kYellow);
}

void powerhouse() {
    const double yU = 52750.0, yD = 85250.0, zEave = 34000.0, zRidge = 38000.0;
    // Columns, crane beams and rails.
    for (int k = 0; k <= 12; ++k) {
        const double x = -60000.0 + 10000.0 * k;
        for (const double y : {yU, yD}) {
            add("hall column concrete", box(x - 500.0, x + 500.0, y - 750.0, y + 750.0, kFloor, zEave), kConcrete);
            add("crane corbel concrete", box(x - 500.0, x + 500.0, y < 60000.0 ? y + 750.0 : y - 1550.0, y < 60000.0 ? y + 1550.0 : y - 750.0, 26000.0, 27000.0), kConcrete);
        }
    }
    for (const double y : {53900.0, 84100.0}) {
        add("crane beam concrete", box(-60500.0, 60500.0, y - 400.0, y + 400.0, 27000.0, 28000.0), kConcrete);
        add("crane rail", box(-60500.0, 60500.0, y - 60.0, y + 60.0, 28000.0, 28200.0), kRail);
    }
    // Walls: upstream full, downstream only for x > 20000 with windows, the
    // far gable.
    for (int k = 0; k < 12; ++k) {
        const double x = -60000.0 + 10000.0 * k;
        add("upstream wall panel", box(x + 500.0, x + 9500.0, 52000.0, 52500.0, kFloor, zEave), kCabinet);
        if (x < 20000.0) continue;
        brep::Body panel = box(x + 500.0, x + 9500.0, 85500.0, 86000.0, kFloor, zEave);
        panel = step("downstream wall panel", "windows", panel, [&](const brep::Body& b) {
            return b - box(x + 1500.0, x + 4500.0, 85000.0, 86500.0, 20000.0, 30000.0) - box(x + 5500.0, x + 8500.0, 85000.0, 86500.0, 20000.0, 30000.0);
        });
        add("downstream wall panel", panel, kCabinet);
        for (const double wx : {x + 3000.0, x + 7000.0}) add("hall window glass", box(wx - 1500.0, wx + 1500.0, 85700.0, 85760.0, 20000.0, 30000.0), kGlass);
    }
    add("gable wall panel", box(60500.0, 61000.0, 52000.0, 86000.0, kFloor, zEave), kCabinet);
    // Roof trusses at every column line; purlins; sheets over x > 20000.
    const int panels = 8;
    std::vector<Vec2> top;
    for (int i = 0; i <= panels; ++i) {
        const double y = yU + (yD - yU) * i / panels;
        top.push_back({y, zEave + (zRidge - zEave) * (1.0 - std::abs(y - 69000.0) / (69000.0 - yU))});
    }
    for (int k = 0; k <= 12; ++k) {
        const double x = -60000.0 + 10000.0 * k;
        for (int i = 0; i < panels; ++i) {
            const Vec3 a{x, top[i].x, top[i].y}, b{x, top[i + 1].x, top[i + 1].y};
            const Vec3 a0{x, top[i].x, zEave}, b0{x, top[i + 1].x, zEave};
            strut("roof truss chord", a, b, 300.0, 250.0, kSteel);
            strut("roof truss chord", a0, b0, 300.0, 250.0, kSteel);
            if (i > 0) strut("roof truss post", a0, a, 200.0, 200.0, kSteel);
            if (i < panels / 2) strut("roof truss diagonal", a0, b, 180.0, 180.0, kSteel);
            else strut("roof truss diagonal", a, b0, 180.0, 180.0, kSteel);
        }
    }
    for (int k = 0; k <= 12; ++k) {
        for (const int i : {2, 6}) {
            const Vec3 at{-60000.0 + 10000.0 * k, top[i].x, zEave};
            rod("hall light hanger", at, at - Vec3{0.0, 0.0, 1500.0}, 20.0, kDark);
            add("hall lamp", brep::makeCone(450.0, 120.0, 350.0).translated(at - Vec3{0.0, 0.0, 1850.0}), Vec3{1.0, 0.95, 0.8});
        }
    }
    for (int i = 0; i <= panels; ++i) strut("roof purlin", {-60500.0, top[i].x, top[i].y + 250.0}, {60500.0, top[i].x, top[i].y + 250.0}, 250.0, 150.0, kSteel);
    for (const auto& [a, b] : std::vector<std::pair<Vec2, Vec2>>{{top[0], top[panels / 2]}, {top[panels / 2], top[panels]}}) {
        add("roof sheet", strutBody({40500.0, a.x, a.y + 450.0}, {40500.0, b.x, b.y + 450.0}, 120.0, 40000.0), kRoof);
    }

    // The overhead crane over units 1 and 2.
    const double xc = -30000.0, yt = 70000.0;
    const std::string n = "hall crane";
    for (const double y : {53900.0, 84100.0}) {
        add(n + " end truck", box(xc - 3500.0, xc + 3500.0, y - 400.0, y + 400.0, 28600.0, 29600.0), kYellow);
        for (const double dx : {-2800.0, 2800.0}) add(n + " wheel", cylinderAlongY(400.0, y - 150.0, y + 150.0, xc + dx, 28600.0), kDark);
        const bool near = y < 60000.0;
        gearMotor(n + " travel drive " + std::to_string(near ? 1 : 2), 1.7, {xc + 2800.0, near ? y + 150.0 : y - 150.0, 28600.0}, {0.0, near ? -1.0 : 1.0, 0.0}, kZ);
    }
    for (const double dx : {-1400.0, 1400.0}) add(n + " girder", box(xc + dx - 450.0, xc + dx + 450.0, 53500.0, 84500.0, 29600.0, 31800.0), kYellow);
    for (const double dx : {-1400.0, 1400.0}) add(n + " trolley rail", box(xc + dx - 40.0, xc + dx + 40.0, 53800.0, 84200.0, 31800.0, 31900.0), kRail);
    add(n + " trolley frame", box(xc - 2200.0, xc + 2200.0, yt - 1800.0, yt + 1800.0, 32200.0, 32700.0), kYellow);
    for (const double dx : {-1400.0, 1400.0}) {
        for (const double dy : {-1400.0, 1400.0}) add(n + " trolley wheel", cylinderAlongX(300.0, xc + dx - 120.0, xc + dx + 120.0, yt + dy, 32200.0), kDark);
    }
    gearMotor(n + " trolley drive", 1.4, {xc - 1520.0, yt + 1400.0, 32200.0}, {1.0, 0.0, 0.0}, kZ);
    add(n + " hoist drum", cylinderAlongX(550.0, xc - 1500.0, xc + 1000.0, yt - 600.0, 33300.0), kSteel);
    for (const double x : {xc - 1700.0, xc + 1200.0}) add(n + " drum bearing", box(x - 200.0, x + 200.0, yt - 1000.0, yt - 200.0, 32700.0, 33500.0), kCast);
    gearMotor(n + " hoist drive", 2.2, {xc + 1000.0, yt - 600.0, 33300.0}, {-1.0, 0.0, 0.0}, kZ);
    add(n + " hook block", box(xc - 900.0, xc + 400.0, yt - 1000.0, yt - 200.0, 22000.0, 24000.0), kYellow);
    for (const double dx : {-700.0, 200.0}) rod(n + " rope", {xc + dx, yt - 600.0, 24000.0}, {xc + dx, yt - 600.0, 32750.0}, 30.0, kDark);
    add(n + " hook", brep::sweepCircle(110.0, brep::Path({xc - 250.0, yt - 600.0, 22000.0}, {0.0, 0.0, -1.0}).line(600.0).arc(380.0, 1.3 * kPi, {0.0, 1.0, 0.0})), kDark);
}

// ================================================================ the bank

// The transformers on the tailrace deck downstream of units 3 and 4's half
// of the hall. Each is made in a local frame (its low voltage side towards
// +x, the deck at z = 0) turned so that +x points upstream, at the hall.
const double kYardX[4] = {8000.0, 22000.0, 36000.0, 50000.0};
const double kYardY = 97000.0;
Mat4 yard(int u) { return T({kYardX[u], kYardY, kFloor}) * R(kZ, -90.0); }

void transformers() {
    add("tailrace deck slab concrete", box(0.0, 61500.0, 90000.0, 104000.0, kFloor - 1000.0, kFloor), kConcrete);
    for (double x = 5000.0; x < 60000.0; x += 10000.0) add("tailrace deck pier concrete", box(x - 1000.0, x + 1000.0, 102000.0, 104000.0, -8000.0, kFloor - 1000.0), kConcrete);
    for (int u = 0; u < 4; ++u) {
        const Mat4 m = yard(u);
        const std::string n = "transformer " + std::to_string(u + 1);
        const auto put = [&](const std::string& name, const brep::Body& b, const Vec3& colour) { add(name, b.transformed(m), colour); };
        put(n + " plinth concrete", box(-2500.0, 2500.0, -4200.0, 4200.0, 0.0, 500.0), kConcrete);
        brep::Body tank = box(-1500.0, 1500.0, -3000.0, 3000.0, 500.0, 4500.0);
        tank = step("transformer tank", "round the vertical edges", tank, [](const brep::Body& b) { return brep::fillet(b, gm::linesAlong(b, kZ), 250.0); });
        put(n + " tank", tank, kTransformer);
        put(n + " tank cover", box(-1600.0, 1600.0, -3100.0, 3100.0, 4500.0, 4650.0), kTransformer);
        for (const double sy : {-1.0, 1.0}) {
            const double y0 = sy * 3000.0, y1 = sy * 4400.0;
            for (int k = 0; k < 14; ++k) {
                const double px = -1300.0 + 200.0 * k;
                put(n + " radiator fin", box(px - 20.0, px + 20.0, std::min(y0, y1) + 100.0, std::max(y0, y1), 900.0, 4100.0), kTransformer);
            }
            for (const double hz : {1000.0, 4000.0}) put(n + " radiator header", cylinderAlongX(90.0, -1400.0, 1400.0, sy * 3700.0, hz), kTransformer);
        }
        for (int p = 0; p < 3; ++p) {
            const Vec3 b{-800.0, -1600.0 + 1600.0 * p, 4650.0};
            put(n + " bushing turret", diskZ(260.0, b.z, b.z + 500.0).translated({b.x, b.y, 0.0}), kTransformer);
            put(n + " bushing core", diskZ(110.0, b.z + 500.0, b.z + 3600.0).translated({b.x, b.y, 0.0}), kPorcelain);
            for (int sh = 0; sh < 12; ++sh) put(n + " bushing shed", diskZ(sh % 2 == 0 ? 300.0 : 230.0, b.z + 700.0 + 230.0 * sh, b.z + 760.0 + 230.0 * sh).translated({b.x, b.y, 0.0}), kPorcelain);
            put(n + " bushing terminal", diskZ(60.0, b.z + 3600.0, b.z + 3900.0).translated({b.x, b.y, 0.0}), kCopper);
            put(n + " low voltage bushing", diskZ(150.0, b.z, b.z + 900.0).translated({1000.0, -1000.0 + 1000.0 * p, 0.0}), kPorcelain);
        }
        put(n + " conservator", cylinderAlongY(550.0, -1500.0, 1500.0, 600.0, 6200.0), kTransformer);
        for (const double dy : {-1100.0, 1100.0}) put(n + " conservator post", box(500.0, 700.0, dy - 100.0, dy + 100.0, 4650.0, 5700.0), kTransformer);
        put(n + " control cabinet", box(-2100.0, -1500.0, 1800.0, 2800.0, 500.0, 2300.0), kCabinet);
        // The isolated phase bus duct from the hall wall, 11 m upstream.
        for (int p = 0; p < 3; ++p) {
            const double by = -1000.0 + 1000.0 * p;
            add(n + " bus duct", rodBody({1000.0, by, 5500.0}, {11000.0, by, 5500.0}, 380.0).transformed(m), kGalv);
            add(n + " bus duct drop", rodBody({1000.0, by, 1400.0}, {1000.0, by, 5880.0}, 380.0).transformed(m), kGalv);
        }
        for (const double px : {4500.0, 8500.0}) put(n + " bus duct support", box(px - 150.0, px + 150.0, -1600.0, 1600.0, 0.0, 5100.0), kGalv);
        if (u < 3) put("fire wall concrete", box(-3000.0, 3000.0, 6800.0, 7200.0, 0.0, 8000.0), kConcrete);
    }
}

// A lattice transmission tower standing at `base`: four legs in eleven
// panels, bracing, three cross arms with insulator strings, an earth peak.
std::vector<Vec3> stringEnds;
void transmissionTower(const Vec3& base) {
    const std::string n = "transmission tower";
    const auto half = [](double z) { return z < 36000.0 ? 5000.0 - 3400.0 * z / 36000.0 : 1600.0 - 400.0 * (z - 36000.0) / 10000.0; };
    std::vector<double> levels;
    for (int i = 0; i <= 9; ++i) levels.push_back(4000.0 * i);
    levels.push_back(41000.0);
    levels.push_back(46000.0);
    const double sx[4] = {1.0, -1.0, -1.0, 1.0}, sy[4] = {1.0, 1.0, -1.0, -1.0};
    const auto corner = [&](int k, double z) { return base + Vec3{sx[k] * half(z), sy[k] * half(z), z}; };
    for (std::size_t i = 0; i + 1 < levels.size(); ++i) {
        const double z0 = levels[i], z1 = levels[i + 1];
        for (int k = 0; k < 4; ++k) {
            const int j = (k + 1) % 4;
            strut(n + " leg", corner(k, z0), corner(k, z1), 200.0, 200.0, kGalv);
            strut(n + " horizontal", corner(k, z1), corner(j, z1), 100.0, 100.0, kGalv);
            strut(n + " brace", corner(k, z0), corner(j, z1), 80.0, 80.0, kGalv);
            strut(n + " brace", corner(j, z0), corner(k, z1), 80.0, 80.0, kGalv);
        }
    }
    for (int k = 0; k < 4; ++k) strut(n + " peak", corner(k, 46000.0), base + Vec3{0.0, 0.0, 50000.0}, 100.0, 100.0, kGalv);
    // Cross arms along x at three heights, both sides.
    for (const double za : {28000.0, 34000.0, 40000.0}) {
        for (const double side : {-1.0, 1.0}) {
            const double h = half(za), reach = 7000.0;
            const Vec3 tip = base + Vec3{side * (h + reach), 0.0, za};
            for (const double y : {-1.0, 1.0}) {
                strut(n + " arm chord", base + Vec3{side * h, y * h, za}, tip, 100.0, 100.0, kGalv);
                strut(n + " arm tie", base + Vec3{side * h, y * h, za + 3000.0}, tip, 80.0, 80.0, kGalv);
            }
            strut(n + " arm brace", base + Vec3{side * h, 0.0, za}, base + Vec3{side * (h + 0.5 * reach), 0.0, za + 1500.0}, 60.0, 60.0, kGalv);
            // An insulator string of 14 discs.
            add(n + " string yoke", box(tip.x - 150.0, tip.x + 150.0, tip.y - 150.0, tip.y + 150.0, za - 300.0, za), kGalv);
            for (int d = 0; d < 14; ++d) {
                const double z = za - 400.0 - 170.0 * d;
                add(n + " insulator disc glass", diskZ(140.0, z - 30.0, z).translated({tip.x, tip.y, 0.0}), kGlass);
                add(n + " insulator cap", diskZ(45.0, z - 140.0, z).translated({tip.x, tip.y, 0.0}), kGalv);
            }
            stringEnds.push_back(tip - Vec3{0.0, 0.0, 400.0 + 170.0 * 14 + 200.0});
            add(n + " conductor clamp", box(tip.x - 120.0, tip.x + 120.0, tip.y - 250.0, tip.y + 250.0, stringEnds.back().z - 100.0, stringEnds.back().z + 100.0), kGalv);
        }
    }
    for (int k = 0; k < 4; ++k) add(n + " foundation concrete", box(base.x + sx[k] * 5000.0 - 900.0, base.x + sx[k] * 5000.0 + 900.0, base.y + sy[k] * 5000.0 - 900.0, base.y + sy[k] * 5000.0 + 900.0, base.z, base.z + 600.0), kConcrete);
}

void conductors() {
    // From each transformer's three bushings to the tower's strings: the
    // first two transformers to the -x side of the tower, the others to +x.
    for (int u = 0; u < 4; ++u) {
        for (int p = 0; p < 3; ++p) {
            const Vec3 from = yard(u).transformPoint({-800.0, -1600.0 + 1600.0 * p, 4650.0 + 3900.0});
            const Vec3 to = stringEnds[static_cast<std::size_t>(2 * p + (u < 2 ? 0 : 1))];
            rod("line conductor", from, to, 25.0, kDark);
        }
    }
}

// ================================================================ pictures, film

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};

std::vector<Painted> filtered(const std::vector<Painted>& painted, std::initializer_list<const char*> words, bool keep) {
    std::vector<Painted> kept;
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool in = false;
        for (const char* w : words) in = in || items[i].name.find(w) != std::string::npos;
        if (in == keep) kept.push_back(painted[i]);
    }
    return kept;
}

const Look kHall{"hydropower_powerhouse.png", {-15000.0, 70000.0, 12000.0}, 95000.0, 55.0, 24.0};
const Look kUnit{"hydropower_unit.png", {-45000.0, 66000.0, 9000.0}, 34000.0, 50.0, 30.0};
const Look kWicket{"hydropower_wicket_gates.png", {-45000.0, 66000.0, 9400.0}, 15000.0, 40.0, 38.0};
const Look kGeneratorLook{"hydropower_generator.png", {-45000.0, 66000.0, 16500.0}, 21000.0, 50.0, 26.0};
const Look kGates{"hydropower_spillway_gate.png", {74000.0, 9000.0, 56000.0}, 36000.0, 125.0, 16.0};
const Look kBasin{"hydropower_stilling_basin.png", {95000.0, 62000.0, 4000.0}, 80000.0, 70.0, 32.0};
const Look kIntake{"hydropower_intake.png", {-7200.0, -3000.0, 50000.0}, 34000.0, -60.0, 22.0};
const Look kCrane{"hydropower_hall_crane.png", {-30000.0, 69000.0, 28000.0}, 40000.0, 55.0, 22.0};
const Look kYard{"hydropower_transformers.png", {29000.0, 96000.0, 18000.0}, 62000.0, 35.0, 20.0};
const Look kPenstocks{"hydropower_penstocks.png", {0.0, 32000.0, 28000.0}, 120000.0, 70.0, 14.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创 水电站 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});
    making.record(50.0, 26.0);
    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:河床与两岸、大坝、进水口、门机、压力钢管、溢洪道、厂房下部、四台水轮机和发电机、厂房、主变与出线塔", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);
    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    shot(kHall, "厂房剖开下游墙、半边屋顶和半边发电机层:四台机组、桥式起重机、屋架", 6.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:导水机构:%zu 个活动导叶,每个都有导叶轴、拐臂、连杆、销和剪断销,控制环由两台接力器推动", wicketGates);
    shot(kWicket, text, 7.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:伞式发电机剖去四分之一:360 槽定子铁芯和 %zu 根线棒,%zu 个磁极,每个都有极身、极靴和线圈", statorBars, poles);
    shot(kGeneratorLook, text, 7.0, painted);
    shot(kUnit, "一台机组的水路:压力钢管、球阀、蜗壳、座环、导叶、转轮、尾水管", 6.0, painted);
    shot(kGates, "溢洪道弧形闸门:面板、主梁、支臂、支铰,两台液压启闭机", 6.0, painted);
    shot(kIntake, "进水口拦污栅和坝顶门机,门机吊着一扇检修闸门", 6.0, filtered(painted, {"reservoir"}, false));
    std::snprintf(text, sizeof text, "消力池的趾墩、消力墩和齿坎,下游 %zu 块块石护底", rockCount);
    shot(kBasin, text, 6.0, painted);
    shot(kYard, "尾水平台上四台主变:散热片、套管、储油柜,离相封闭母线;导线通到右岸出线塔", 6.0, painted);
    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "hydropower", painted, text);
    film.on = false;
}

// A section of the build; a failure is said and the rest goes on.
int sectionsFailed = 0;
void section(const char* name, const std::function<void()>& make) {
    const std::size_t before = items.size();
    try {
        make();
    } catch (const std::exception& e) {
        ++sectionsFailed;
        std::printf("  SECTION %s failed after %zu parts: %s\n", name, items.size() - before, e.what());
    }
}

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
        section("site", site);
        ++group;
        section("dam", dam);
        ++group;
        section("intakes", intakes);
        section("crest gantry", crestGantry);
        ++group;
        section("penstocks", penstocks);
        ++group;
        section("spillway", spillway);
        ++group;
        section("substructure", substructure);
        ++group;
        for (int u = 0; u < 4; ++u) section("turbine", [u] { turbine(u); });
        ++group;
        for (int u = 0; u < 4; ++u) section("generator", [u] { generator(u); });
        ++group;
        section("powerhouse", powerhouse);
        ++group;
        section("transformers", transformers);
        section("transmission tower", [] { transmissionTower({134500.0, 112000.0, 20000.0}); });
        section("conductors", conductors);
        std::printf("  %zu rocks, %zu wicket gates, %zu runner blades, %zu stator bars, %zu poles, %d gear motors, %d sections failed\n", rockCount, wicketGates,
                    runnerBlades, statorBars, poles, motors, sectionsFailed);

        std::size_t faces = 0;
        int invalid = 0;
        for (const Item& it : items) {
            faces += it.body.faces.size();
            const brep::Report report = it.body.validate();
            if (!report.ok()) {
                ++invalid;
                std::printf("  INVALID %s: %s\n", it.name.c_str(), report.problems.front().c_str());
            }
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %d invalid\n", seconds(), items.size(), faces, invalid);

        std::vector<brep::Body> bodies;
        for (const Item& it : items) {
            bodies.push_back(it.body);
            bodies.back().name = it.name;
        }
        if (!picturesOnly) brep::writeStep(bodies, directory + "/hydropower.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/hydropower_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/hydropower.stl");
        std::printf("[%6.1f s] wrote hydropower.step and hydropower.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto bounds = boundsOf(all);
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.1 * std::max(bounds.second.x - bounds.first.x, (bounds.second.z - bounds.first.z) * 16.0 / 9.0);
        const Shadow shadow = castShadow(painted, -12000.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("hydropower.png", middle, across, 50.0, 28.0);
        view("hydropower_upstream.png", middle, across, -60.0, 24.0);
        const std::vector<Painted> dry = filtered(painted, {"reservoir"}, false);
        for (const Look* l : {&kHall, &kUnit, &kWicket, &kGeneratorLook, &kGates, &kBasin, &kIntake, &kCrane, &kYard, &kPenstocks}) {
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, l == &kIntake ? &dry : nullptr);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 40000.0});
            makeAssemblyFilm(directory, "hydropower", painted, assemblyOrder(), from, middle, across, 50.0, 70.0, 20.0, 28.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "hydropower", painted, -12000.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

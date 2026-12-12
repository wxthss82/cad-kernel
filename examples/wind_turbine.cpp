// An original 15 MW offshore wind turbine, every part an exact B-Rep solid,
// opened at one quarter (the tower, transition piece and monopile towards
// -x -y; the nacelle cover, gearbox and generator on the -y side) so that
// what is inside can be seen:
//
//   the seabed with its scour protection of rock, the monopile with anodes,
//   the grouted transition piece with its deck, railing, davit crane, boat
//   landing, ladder and J-tubes; a tower of five bolted sections with
//   platforms, a ladder all the way up, a service lift and power cables;
//   the yaw bearing (two rows of balls, 330 teeth), twelve yaw drives (each
//   the planetary gear motor of gearmotor.hpp) and twelve yaw brakes; the
//   cast bedplate, main shaft and two main bearings; a gearbox of two
//   planetary stages and a parallel stage; brake, coupling, the generator
//   with its stator, coils, magnets and fan; converter cabinets, the
//   transformer, the cooler, a service crane, the helicopter hoisting deck
//   and the met mast; the hub with three pitch bearings, pitch drives and
//   blade bolts, the spinner and three blades of 115 m.
//
//   cad_wind_turbine <out directory> [--pictures]
//
// Writes wind_turbine.step, wind_turbine.stl, pictures and three films: the
// making (wind_turbine_film.mp4 and its captions), the turbine put together,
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
const Vec3 kWhite{0.93, 0.94, 0.95}, kTower{0.86, 0.88, 0.90}, kYellow{0.95, 0.74, 0.10}, kPile{0.30, 0.31, 0.33},
    kSteel{0.62, 0.64, 0.68}, kChrome{0.86, 0.87, 0.90}, kDark{0.20, 0.21, 0.23}, kGalv{0.70, 0.72, 0.74},
    kCast{0.38, 0.40, 0.44}, kGear{0.76, 0.64, 0.40}, kBlue{0.20, 0.38, 0.70}, kCopper{0.80, 0.42, 0.20},
    kCabinet{0.82, 0.83, 0.80}, kRed{0.80, 0.12, 0.10}, kGreen{0.15, 0.55, 0.30}, kSand{0.78, 0.72, 0.56},
    kGrout{0.66, 0.66, 0.64}, kOrange{0.92, 0.46, 0.12}, kLamination{0.38, 0.40, 0.44}, kMagnet{0.28, 0.28, 0.34},
    kAnode{0.55, 0.56, 0.52}, kRubber{0.08, 0.08, 0.09};

// ---- the making, for the film

Making making{{
                  {"blade", "叶片", "十四个截面放样:从圆形叶根到翼型叶尖", kWhite},
                  {"hub", "轮毂", "一个六棱柱", kCast},
                  {"stage 1 ring gear", "一级行星内齿圈", "带 99 个内齿的圆环", kGear},
                  {"bedplate", "主机架", "侧面轮廓拉伸成的铸件", kCast},
                  {"main shaft", "主轴", "一个回转体", kSteel},
                  {"gearbox housing", "齿轮箱壳体", "阶梯回转体", kCast},
                  {"stator", "定子铁芯", "96 个槽的冲片轮廓拉伸", kLamination},
                  {"tower section 1", "塔筒第 1 段", "带上下法兰的锥筒", kTower},
                  {"nacelle cover", "机舱罩", "圆角矩形截面拉伸", kWhite},
              },
              {
                  {"hollow root", "叶根镗空,留出螺栓的壁厚"},
                  {"hollow it", "掏空内腔"},
                  {"three blade bores", "开三个变桨轴承孔"},
                  {"shaft flange", "合并主轴法兰"},
                  {"front hatch", "开前后人孔"},
                  {"round the long edges", "六条长棱倒圆 R250"},
                  {"twenty-four bolt holes", "钻 24 个螺栓孔"},
                  {"yaw opening", "开偏航孔"},
                  {"bearing pads", "合并两个主轴承座台"},
                  {"stage 3 box", "合并第三级平行轴箱体"},
                  {"quarter cut away", "剖去四分之一"},
                  {"bore", "镗中心孔"},
                  {"shrink disc seat", "车出胀紧套轴颈"},
                  {"door opening", "开塔门"},
                  {"shaft opening", "开主轴孔"},
                  {"floor opening", "开底板偏航孔"},
                  {"opened for the view", "剖开侧面和半边顶棚"},
              },
              {
                  {"blade", ""},
                  {"hub", "three blade bores"},
                  {"stage 1 ring gear", "twenty-four bolt holes"},
                  {"bedplate", "hollow it"},
                  {"gearbox housing", "quarter cut away"},
                  {"stator", "quarter cut away"},
              }};

// ---- placing. World: z up, sea level at z = 0, the tower on the z axis,
// the rotor upwind towards -x. The opened quarter of the tower is x < 0,
// y < 0. The drivetrain is made in a local frame: x along the shaft from
// the hub centre (x = 0) rearwards, z up, y to the side; kLocal tilts it
// 6 degrees (the hub highest) and puts the hub centre in place. Its opened
// quarter is y < 0, z > 0.

const double kSeabed = -30000.0;
const double kTowerBase = 24000.0, kTowerTop = 144000.0;
const Vec3 kHub{-11500.0, 0.0, 150500.0};
const Mat4 kLocal = T(kHub) * R(kAxisY, 6.0);

brep::Body L(const brep::Body& b) { return b.transformed(kLocal); }
Vec3 Lp(const Vec3& p) { return kLocal.transformPoint(p); }
Vec3 Lv(const Vec3& v) { return kLocal.transformPoint(v) - kLocal.transformPoint({}); }
brep::Body toX(const brep::Body& b) { return b.rotated(kY, kPi / 2.0); }
Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }
Vec3 polar3(double r, double degrees, double z) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees)), z}; }
bool inCut(double degrees) {
    const double a = std::fmod(std::fmod(degrees, 360.0) + 360.0, 360.0);
    return a > 180.0 && a < 270.0;
}
std::vector<Vec2> circlePoly(double r, int n) {
    std::vector<Vec2> p;
    for (int k = 0; k < n; ++k) p.push_back(polar2(r, 360.0 * k / n));
    return p;
}
// A box centred at radius r, angle a (degrees), height z, its x radial.
brep::Body radialBox(const Vec3& size, double r, double a, double z) { return brep::makeBox(size, {r, 0.0, z}).rotated(kZ, radians(a)); }

// A ring on z (radii r0..r1, z0..z1), and one about the local x axis.
brep::Body ringZ(double r0, double r1, double z0, double z1) {
    return brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, z1 - z0}, {r0, z1 - z0}}).translated({0.0, 0.0, z0});
}
brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }
brep::Body ringX(double r0, double r1, double x0, double x1) {
    return toX(r0 > 0.0 ? ringZ(r0, r1, 0.0, x1 - x0) : diskZ(r1, 0.0, x1 - x0)).translated({x0, 0.0, 0.0});
}
// A profile of (x, r) points revolved about the local x axis.
brep::Body revolveX(const std::vector<Vec2>& xr) {
    double x0 = 1e300;
    for (const Vec2& p : xr) x0 = std::min(x0, p.x);
    std::vector<Vec2> p;
    for (const Vec2& q : xr) p.push_back({q.y, q.x - x0});
    return toX(brep::revolve(p)).translated({x0, 0.0, 0.0});
}
// The opened quarter: of the tower (x < 0, y < 0) between z0 and z1, and of
// a local body about the shaft (y < 0, z > z0 in the local frame).
brep::Body towerQuarter(double z0, double z1) { return brep::makeBox({30000.0, 30000.0, z1 - z0}, {-15000.0, -15000.0, 0.5 * (z0 + z1)}); }
brep::Body shaftQuarter(double x0, double x1, double z0 = 0.0) {
    return brep::makeBox({x1 - x0, 10000.0, 10000.0}, {0.5 * (x0 + x1), -5000.0, z0 + 5000.0});
}

// A gear about z: external teeth with a bore, or a ring with internal teeth.
brep::Body gearExt(int teeth, double m, double width, double bore) {
    return brep::extrude(gm::gearOutline(teeth, m, false), width, {circlePoly(bore, 96)});
}
brep::Body gearInt(int teeth, double m, double width, double outside) {
    return brep::extrude(circlePoly(outside, std::max(360, 4 * teeth)), width, {gm::gearOutline(teeth, m, true)});
}
// Straight edges along x.
std::vector<int> linesAlongX(const brep::Body& body) { return gm::linesAlong(body, kX); }

// ---- fasteners, made once

// A hex head bolt standing on z: the head on z = -h..0, the shank 0..length.
brep::Body hexBolt(double d, double length) {
    const double across = 1.5 * d, h = 0.65 * d, c = 0.08 * d;
    const brep::Body head = brep::extrude(gm::regular(6, across / std::sqrt(3.0), 30.0), h).translated({0.0, 0.0, -h});
    return head | brep::revolve({{0.0, -0.5 * h}, {0.5 * d, -0.5 * h}, {0.5 * d, length - c}, {0.5 * d - c, length}, {0.0, length}});
}

struct BoltSet {
    brep::Body bolt, nut, washer;
    double d, nutH, washerT;
};
BoltSet boltSet(double d, double length) {
    BoltSet s;
    s.d = d;
    s.nutH = 0.8 * d;
    s.washerT = 0.15 * d;
    s.bolt = hexBolt(d, length);
    s.nut = gm::hexNut(0.5 * d + 0.5, 1.5 * d, s.nutH);
    s.washer = gm::washer(0.5 * d + 1.0, 0.95 * d, s.washerT);
    return s;
}

std::size_t countHaving(const char* word) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name.find(word) != std::string::npos ? 1 : 0;
    return n;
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
// towards `box`.
std::vector<gm::Part> motorParts;
int motors = 0;
void gearMotor(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& box) {
    if (motorParts.empty()) motorParts = gm::build();
    const Vec3 z = shaft.normalized();
    const Vec3 x = (box - z * dot(box, z)).normalized() * -1.0;
    const Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const gm::Part& p : motorParts) {
        if (p.name.find("foot") != std::string::npos) continue;
        add(name + ": " + p.name, p.body.transformed(m), p.colour);
    }
    ++motors;
}

// ================================================================ the foundation

std::size_t rockCount = 0;

void seabed() {
    add("seabed", brep::makeCylinder(36000.0, 1500.0).translated({0.0, 0.0, kSeabed - 1500.0}), kSand);
    // Scour protection: rocks round the pile, the heap thickest near it.
    Random rnd{20261212};
    const std::vector<std::vector<int>> faces = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4}, {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    for (int k = 0; k < 2600; ++k) {
        const double r = 4700.0 + 13000.0 * std::pow(rnd.next(), 1.6), a = rnd.in(0.0, 360.0);
        const double size = rnd.in(260.0, 620.0);
        const double heap = 1400.0 * std::max(0.0, 1.0 - (r - 4700.0) / 13000.0);
        const Vec3 at = polar3(r, a, kSeabed + rnd.in(0.0, heap) + 0.35 * size);
        const std::vector<Vec3> p = {{size * rnd.in(0.8, 1.2), 0.0, 0.0}, {-size * rnd.in(0.8, 1.2), 0.0, 0.0}, {0.0, size * rnd.in(0.7, 1.1), 0.0},
                                     {0.0, -size * rnd.in(0.7, 1.1), 0.0}, {0.0, 0.0, size * rnd.in(0.5, 0.8)}, {0.0, 0.0, -size * rnd.in(0.5, 0.8)}};
        const double turn = rnd.in(0.0, 360.0), tilt = rnd.in(-25.0, 25.0), grey = rnd.in(0.36, 0.55);
        try {
            const brep::Body rock = brep::makePolyhedron(p, faces).rotated(kZ, radians(turn)).rotated(kX, radians(tilt));
            add("scour rock", rock.translated(at), {grey, grey * 0.97, grey * 0.92});
            ++rockCount;
        } catch (const std::exception& e) {
            if (rockCount == 0) std::printf("  rock refused: %s\n", e.what());
        }
    }
}

void monopile() {
    brep::Body pile = ringZ(4410.0, 4500.0, kSeabed - 1500.0, 14000.0);
    pile = step("monopile", "quarter cut away", pile, [&](const brep::Body& x) { return x - towerQuarter(kSeabed - 2000.0, 15000.0); });
    add("monopile", pile, kPile);
    // Anodes on stand-offs, three rings of twelve.
    for (const double z : {-26000.0, -18000.0, -10000.0}) {
        for (int k = 0; k < 12; ++k) {
            const double a = 15.0 + 30.0 * k;
            if (inCut(a)) continue;
            const Mat4 m = T({0.0, 0.0, z}) * R(kZ, a);
            add("anode", brep::makeBox({300.0, 300.0, 2000.0}, {4900.0, 0.0, 0.0}).transformed(m), kAnode);
            for (const double dz : {-800.0, 800.0}) add("anode stand-off", cylinderAlongX(40.0, 4490.0, 4760.0, 0.0, dz).transformed(m), kSteel);
        }
    }
}

void transitionPiece() {
    // The piece over the pile, the grout between them, its top flange.
    brep::Body tp = brep::revolve({{4720.0, 0.0}, {4800.0, 0.0}, {4800.0, 16000.0}, {3800.0, 16000.0}, {3800.0, 15780.0}, {4720.0, 15780.0}}).translated({0.0, 0.0, 8000.0});
    tp = step("transition piece", "quarter cut away", tp, [&](const brep::Body& x) { return x - towerQuarter(7000.0, 25000.0); });
    add("transition piece", tp, kYellow);
    add("grout", ringZ(4500.0, 4720.0, 8000.0, 14000.0) - towerQuarter(7000.0, 15000.0), kGrout);

    // Inside: a platform with the switchgear.
    add("switchgear platform", diskZ(4690.0, 20900.0, 20940.0) - brep::makeBox({900.0, 900.0, 200.0}, polar3(3300.0, 45.0, 20920.0)) - towerQuarter(20000.0, 22000.0), kGalv);
    for (int k = 0; k < 3; ++k) {
        const double a = 70.0 + 28.0 * k;
        const Mat4 m = T({0.0, 0.0, 20940.0}) * R(kZ, a);
        add("switchgear cabinet", brep::makeBox({800.0, 1100.0, 2100.0}, {3800.0, 0.0, 1050.0}).transformed(m), kCabinet);
        add("switchgear door handle", brep::makeBox({40.0, 40.0, 300.0}, {3380.0, 350.0, 1200.0}).transformed(m), kDark);
        add("switchgear lamp", cylinderAlongX(30.0, 3370.0, 3400.0, -300.0, 1800.0).transformed(m), kGreen);
    }

    // The deck outside, on brackets, with a railing.
    const double deck = 23800.0;
    add("TP deck", ringZ(4800.0, 8500.0, deck - 100.0, deck), kGalv);
    for (int k = 0; k < 12; ++k) {
        const double a = 15.0 + 30.0 * k;
        if (inCut(a)) continue;
        add("deck bracket", alongY({{4800.0, deck - 100.0}, {8000.0, deck - 100.0}, {4800.0, deck - 2600.0}}, -20.0, 20.0).rotated(kZ, radians(a)), kYellow);
    }
    for (int k = 0; k < 48; ++k) add("railing post", brep::makeCylinder(25.0, 1100.0).translated(polar3(8420.0, 7.5 * k + 3.75, deck)), kYellow);
    for (const double h : {550.0, 1100.0}) add("railing", brep::makeTorus(8420.0, 25.0).translated({0.0, 0.0, deck + h}), kYellow);
    add("kick plate", ringZ(8395.0, 8445.0, deck, deck + 150.0), kYellow);

    // A davit crane.
    const double da = 330.0;
    const Vec3 dv = polar3(7600.0, da, deck), out = polar3(1.0, da, 0.0), side{-out.y, out.x, 0.0};
    add("davit post", brep::makeCylinder(160.0, 3200.0).translated(dv), kYellow);
    add("davit slewing ring", brep::makeCylinder(260.0, 120.0).translated(dv + Vec3{0.0, 0.0, 600.0}), kSteel);
    const Vec3 boom = (out + Vec3{0.0, 0.0, 0.35}).normalized();
    add("davit boom", brep::makeCylinder(110.0, 3000.0).transformed(along(dv + Vec3{0.0, 0.0, 3100.0}, boom, kZ)), kYellow);
    const Vec3 tip = dv + Vec3{0.0, 0.0, 3100.0} + boom * 3000.0;
    add("davit winch", brep::makeCylinder(180.0, 400.0).transformed(along(dv + Vec3{0.0, 0.0, 2300.0} - out * 200.0 - side * 200.0, side, kZ)), kDark);
    add("davit wire", brep::makeCylinder(8.0, 1800.0).translated(tip - Vec3{0.0, 0.0, 1800.0}), kDark);
    add("davit hook", brep::sweepCircle(25.0, brep::Path(tip - Vec3{0.0, 0.0, 1800.0}, {0.0, 0.0, -1.0}).line(120.0).arc(90.0, 1.4 * kPi, out)), kOrange);

    // The boat landing at -60 degrees, outside the deck, its ladder from
    // the sea to the deck. Made towards -y, then turned.
    const Mat4 bl = R(kZ, 30.0);
    for (const double x : {-800.0, 800.0}) {
        add("boat landing tube", brep::makeCylinder(180.0, deck + 3500.0).translated({x, -9100.0, -3500.0}).transformed(bl), kYellow);
        for (const double z : {-2000.0, 4000.0, 11000.0, 18000.0, deck - 600.0}) {
            const double r = z < 8000.0 ? 4490.0 : 4790.0;
            add("boat landing strut", cylinderAlongY(110.0, -8950.0, -r + 20.0, x, z).transformed(bl), kYellow);
        }
        add("fender", brep::makeCylinder(260.0, 1800.0).translated({x, -9100.0, -1500.0}).transformed(bl), kRubber);
    }
    for (const double x : {-250.0, 250.0}) add("landing ladder rail", brep::makeBox({60.0, 60.0, deck + 2000.0}, {x, -8650.0, 0.5 * (deck - 2000.0)}).transformed(bl), kYellow);
    for (double z = -1800.0; z < deck - 200.0; z += 300.0) add("landing ladder rung", cylinderAlongX(16.0, -250.0, 250.0, -8650.0, z).transformed(bl), kYellow);

    // Two J-tubes from the deck to the seabed, bending out at the bottom.
    for (const double a : {30.0, 150.0}) {
        const Vec3 o = polar3(1.0, a, 0.0);
        brep::Path path(o * 5300.0 + Vec3{0.0, 0.0, deck - 150.0}, {0.0, 0.0, -1.0}, o);
        path.line(deck - 150.0 - kSeabed - 3200.0).arc(3000.0, 0.5 * kPi, o).line(4000.0);
        add("J-tube", brep::sweepCircle(280.0, path), kYellow);
        for (double z = -24000.0; z < 20000.0; z += 6000.0) {
            const double r = z < 8000.0 ? 4500.0 : 4800.0;
            add("J-tube clamp", radialBox({5300.0 - r, 160.0, 220.0}, 0.5 * (5300.0 + r), a, z), kSteel);
        }
    }
}

// ================================================================ the tower

double towerOuter(double z) { return 4500.0 - 1250.0 * (z - kTowerBase) / (kTowerTop - kTowerBase); }
double towerWall(double z) { return 70.0 - 38.0 * (z - kTowerBase) / (kTowerTop - kTowerBase); }
double towerInner(double z) { return towerOuter(z) - towerWall(z); }
const double kFlange = 220.0, kFlangeWidth = 560.0;

std::size_t towerBolts = 0, rungs = 0;

void flangeJoint(const BoltSet& s, double z) {
    const double rb = towerInner(z) - 0.5 * kFlangeWidth + 40.0;
    const int n = static_cast<int>(2.0 * kPi * rb / 150.0);
    for (int k = 0; k < n; ++k) {
        const double a = 360.0 * (k + 0.5) / n;
        if (inCut(a)) continue;
        const Vec2 p = polar2(rb, a);
        add("tower bolt", s.bolt.translated({p.x, p.y, z - kFlange - s.washerT}), kDark);
        add("tower washer", s.washer.translated({p.x, p.y, z - kFlange - s.washerT}), kSteel);
        add("tower washer", s.washer.translated({p.x, p.y, z + kFlange}), kSteel);
        add("tower nut", s.nut.translated({p.x, p.y, z + kFlange + s.washerT}), kDark);
        ++towerBolts;
    }
}

void tower() {
    const BoltSet bolts = boltSet(64.0, 2.0 * kFlange + 2.0 * 0.15 * 64.0 + 0.8 * 64.0 + 40.0);
    const int sections = 5;
    const double each = (kTowerTop - kTowerBase) / sections;
    flangeJoint(bolts, kTowerBase);
    for (int s = 0; s < sections; ++s) {
        const double z0 = kTowerBase + s * each, z1 = z0 + each;
        const std::string name = "tower section " + std::to_string(s + 1);
        // The wall with an L-flange inwards at each end; the first section
        // stays a cylinder for its first 3 m, for the door.
        const double ro0 = towerOuter(z0), ro1 = towerOuter(z1), w0 = towerWall(z0);
        std::vector<Vec2> p = {{towerInner(z0) - kFlangeWidth, 0.0}, {ro0, 0.0}};
        if (s == 0) p.push_back({ro0, 3000.0});
        p.push_back({ro1, each});
        p.push_back({towerInner(z1) - kFlangeWidth, each});
        p.push_back({towerInner(z1) - kFlangeWidth, each - kFlange});
        p.push_back({towerInner(z1 - kFlange), each - kFlange});
        if (s == 0) p.push_back({ro0 - w0, 3000.0});
        p.push_back({ro0 - w0, kFlange});
        p.push_back({towerInner(z0) - kFlangeWidth, kFlange});
        brep::Body b = brep::revolve(p).translated({0.0, 0.0, z0});
        if (s == 0) {
            // The door faces -40 degrees, in the part that is a cylinder.
            const Mat4 d = R(kZ, -40.0);
            b = step(name.c_str(), "door opening", b, [&](const brep::Body& x) {
                return x - brep::makeBox({800.0, 1000.0, 2200.0}, {ro0, 0.0, z0 + 1500.0}).transformed(d);
            });
            const brep::Body window = brep::makeBox({ro0, 1400.0, 2600.0}, {ro0, 0.0, z0 + 1500.0});
            add("door frame", ((ringZ(ro0 - w0 - 60.0, ro0 + 90.0, z0 + 250.0, z0 + 2750.0) & window) - brep::makeBox({800.0, 1000.0, 2200.0}, {ro0, 0.0, z0 + 1500.0})).transformed(d),
                kTower);
            add("door leaf", (ringZ(ro0 + 90.0, ro0 + 150.0, z0 + 420.0, z0 + 2580.0) & brep::makeBox({ro0, 960.0, 2160.0}, {ro0, 0.0, z0 + 1500.0})).transformed(d), kTower);
            add("door handle", brep::makeBox({60.0, 40.0, 220.0}, {ro0 + 190.0, 330.0, z0 + 1450.0}).transformed(d), kDark);
            add("door steps", brep::makeBox({900.0, 1300.0, 100.0}, {ro0 + 500.0, 0.0, kTowerBase - 150.0}).transformed(d), kGalv);
        }
        b = step(name.c_str(), "quarter cut away", b, [&](const brep::Body& x) { return x - towerQuarter(z0 - 10.0, z1 + 10.0); });
        add(name, b, kTower);
        if (s + 1 < sections) flangeJoint(bolts, z1);  // the top flange carries the yaw bearing

        // A platform under the top flange, with a hatch at the ladder.
        const double zp = z1 - 1400.0, rp = towerInner(zp) - 20.0;
        add("tower platform", diskZ(rp, zp - 40.0, zp) - radialBox({900.0, 900.0, 200.0}, rp - 700.0, 45.0, zp - 20.0) - towerQuarter(zp - 100.0, zp + 100.0), kGalv);
        for (int k = 0; k < 6; ++k) {
            const double a = 60.0 * k + 15.0;
            if (inCut(a)) continue;
            add("platform beam", radialBox({rp - 400.0, 100.0, 160.0}, 0.5 * rp + 200.0, a, zp - 120.0), kGalv);
        }

        // The ladder at 45 degrees, rails straight up at the narrowest radius.
        const double rl = towerInner(z1) - 420.0;
        const Vec3 radial = polar3(1.0, 45.0, 0.0), tangent{-radial.y, radial.x, 0.0};
        const double l0 = z0 + kFlange + 100.0, l1 = z1 - kFlange - 100.0;
        for (const double side : {-1.0, 1.0}) {
            add("ladder rail", brep::makeBox({70.0, 20.0, l1 - l0}, {0.0, 0.0, 0.5 * (l0 + l1)}).transformed(T(radial * rl + tangent * (225.0 * side)) * R(kZ, 45.0)), kGalv);
        }
        add("fall arrest rail", brep::makeBox({30.0, 40.0, l1 - l0}, {0.0, 0.0, 0.5 * (l0 + l1)}).transformed(T(radial * (rl + 60.0)) * R(kZ, 45.0)), kSteel);
        for (double z = l0 + 150.0; z < l1; z += 280.0) {
            add("ladder rung", brep::makeCylinder(15.0, 450.0).transformed(along(radial * rl - tangent * 225.0 + Vec3{0.0, 0.0, z}, tangent, kZ)), kGalv);
            ++rungs;
        }
        for (double z = l0 + 700.0; z < l1; z += 2400.0) {
            const double reach = towerInner(z) - rl;
            for (const double side : {-1.0, 1.0}) {
                add("ladder bracket", brep::makeBox({reach, 50.0, 80.0}, {rl + 0.5 * reach, 0.0, 0.0}).transformed(T(tangent * (225.0 * side) + Vec3{0.0, 0.0, z}) * R(kZ, 45.0)), kGalv);
            }
        }
        // The lift's guide wires at 75 degrees, three power cables at 20.
        for (const double d : {-6.0, 6.0}) add("lift guide wire", brep::makeCylinder(9.0, each).translated(polar3(towerInner(z1) - 900.0, 75.0 + d, z0)), kDark);
        for (int c = 0; c < 3; ++c) {
            add("power cable", brep::makeCylinder(65.0, each - 2.0 * kFlange).translated(polar3(towerInner(z1) - 220.0, 16.0 + 4.0 * c, z0 + kFlange)), kDark);
        }
        for (double z = z0 + 1500.0; z < z1 - 500.0; z += 3000.0) {
            const double ri = towerInner(z), r1 = towerInner(z1);
            add("cable clamp", radialBox({ri - r1 + 300.0, 700.0, 120.0}, 0.5 * (ri + r1) - 150.0, 20.0, z), kSteel);
            add("tower lamp", radialBox({90.0, 400.0, 90.0}, ri - 50.0, 100.0, z), kWhite);
        }
    }
    // The service lift, part way up.
    const double zl = 84000.0, rl = towerInner(zl + 2500.0) - 900.0;
    const Mat4 lm = T(polar3(rl, 75.0, zl)) * R(kZ, 75.0);
    add("service lift car", (brep::makeBox({1000.0, 1000.0, 2300.0}, {0.0, 0.0, 1150.0}) - brep::makeBox({940.0, 940.0, 2240.0}, {-60.0, 0.0, 1150.0})).transformed(lm), kOrange);
    add("service lift winch", brep::makeBox({600.0, 700.0, 400.0}, {0.0, 0.0, 2520.0}).transformed(lm), kDark);
    add("service lift wire", brep::makeCylinder(8.0, 20000.0).translated(polar3(rl, 75.0, zl + 2720.0)), kDark);
}

// ================================================================ the yaw system

std::size_t yawBalls = 0;

void yawSystem() {
    const double z0 = kTowerTop;
    // Outer ring, fixed to the tower, with 330 teeth outside; inner ring
    // turning with the bedplate; two rows of balls between them.
    add("yaw ring gear", brep::extrude(gm::gearOutline(330, 20.0, false), 200.0, {circlePoly(2750.0, 360)}).translated({0.0, 0.0, z0}), kSteel);
    add("yaw inner ring", ringZ(2400.0, 2652.0, z0, z0 + 220.0), kSteel);
    const int balls = static_cast<int>(2.0 * kPi * 2700.0 / 106.0);
    const brep::Body ball = brep::makeSphere(48.0);
    for (const double z : {z0 + 60.0, z0 + 140.0}) {
        for (int k = 0; k < balls; ++k) {
            add("yaw bearing ball", ball.translated(polar3(2700.0, 360.0 * (k + (z > z0 + 100.0 ? 0.5 : 0.0)) / balls, z)), kChrome);
            ++yawBalls;
        }
    }
    // The tower's top flange carries the brake disc outwards; the deck on
    // the inner ring carries the drives and the brakes.
    add("yaw brake disc", ringZ(3250.0, 4150.0, z0 - 300.0, z0 - 220.0), kSteel);
    add("yaw deck", ringZ(2400.0, 3950.0, z0 + 230.0, z0 + 420.0), kCast);
    for (int k = 0; k < 12; ++k) {
        const double a = 30.0 * k;
        const brep::Body caliper = brep::makeBox({600.0, 360.0, 640.0}, {3900.0, 0.0, z0 - 90.0}) - brep::makeBox({520.0, 400.0, 110.0}, {3820.0, 0.0, z0 - 260.0});
        add("yaw brake caliper", caliper.rotated(kZ, radians(a)), kRed);
        for (const double dz : {-560.0, 70.0}) add("yaw brake piston", brep::makeCylinder(90.0, 60.0).translated({3900.0, 0.0, z0 + dz}).rotated(kZ, radians(a)), kSteel);
    }
    // Twelve yaw drives between the brakes, pinions in the ring's teeth.
    const brep::Body pinion = gearExt(15, 20.0, 200.0, 60.0);
    for (int k = 0; k < 12; ++k) {
        const double a = 30.0 * k + 15.0, c = 0.5 * 20.0 * (330 + 15);
        const double f = std::fmod(a * 330.0 / 360.0, 1.0);
        const bool tooth = f < 0.25 || f > 0.75;  // the ring has a tooth (not a space) at a
        add("yaw pinion", pinion.rotated(kZ, radians(toothAt(a + 180.0, 15, tooth))).translated(polar3(c, a, z0)), kGear);
        gearMotor("yaw drive " + std::to_string(k + 1), 3.2, polar3(c, a, z0), {0.0, 0.0, -1.0}, polar3(1.0, a, 0.0));
    }
}

// ================================================================ the nacelle

void bedplate() {
    // Side profile (x, z), extruded across y; hollow, open below.
    const std::vector<Vec2> outside = {{-2800.0, 144420.0}, {2800.0, 144420.0}, {3000.0, 146200.0}, {-3000.0, 147850.0},
                                       {-8100.0, 147950.0}, {-8100.0, 147100.0}, {-4000.0, 145200.0}};
    const std::vector<Vec2> inside = {{-2550.0, 144000.0}, {2550.0, 144000.0}, {2760.0, 146000.0}, {-3050.0, 147620.0},
                                      {-8400.0, 147720.0}, {-8400.0, 147330.0}, {-4100.0, 145460.0}};
    brep::Body b = alongY(outside, -2600.0, 2600.0);
    b = step("bedplate", "hollow it", b, [&](const brep::Body& x) { return x - alongY(inside, -2400.0, 2400.0); });
    b = step("bedplate", "yaw opening", b, [&](const brep::Body& x) { return x - diskZ(2000.0, 144000.0, 146000.0); });
    b = step("bedplate", "bearing pads", b, [&](const brep::Body& x) {
        return x | brep::makeBox({1500.0, 3600.0, 200.0}, {-7230.0, 0.0, 148050.0}) | brep::makeBox({1300.0, 3200.0, 300.0}, {-4140.0, 0.0, 147950.0});
    });
    add("bedplate", b, kCast);
}

const double kFrontBearing = 4300.0, kRearBearing = 7400.0;

void mainShaft() {
    brep::Body b = revolveX({{2600.0, 0.0}, {2600.0, 1800.0}, {2900.0, 1800.0}, {3000.0, 1250.0}, {3300.0, 1100.0}, {8800.0, 1100.0}, {8800.0, 0.0}});
    b = step("main shaft", "bore", b, [&](const brep::Body& x) { return x - ringX(0.0, 420.0, 2500.0, 9000.0); });
    b = step("main shaft", "shrink disc seat", b, [&](const brep::Body& x) { return x - ringX(1050.0, 1200.0, 7850.0, 8400.0); });
    b = step("main shaft", "twenty-four bolt holes", b, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 24; ++k) {
            const Vec2 p = polar2(1550.0, 360.0 * (k + 0.5) / 24.0);
            y = y - cylinderAlongX(45.0, 2550.0, 2890.0, p.x, p.y);  // short of the neck, a cone
        }
        return y;
    });
    add("main shaft", L(b), kSteel);
    add("shrink disc", L(ringX(1050.0, 1450.0, 7900.0, 8350.0) - ringX(1300.0, 1460.0, 8080.0, 8170.0)), kSteel);
    const brep::Body bolt = toX(hexBolt(80.0, 700.0));
    for (int k = 0; k < 24; ++k) {
        const Vec2 p = polar2(1550.0, 360.0 * (k + 0.5) / 24.0);
        add("shaft flange bolt", L(bolt.translated({2600.0, p.x, p.y})), kDark);
    }
}

std::size_t rollers = 0;

// A cylindrical roller bearing about the local x axis, centred at x, and
// its pillow block down to the bedplate.
void mainBearing(const std::string& name, double x, double bore, double outside, double width) {
    const double pitch = 0.5 * (bore + outside), rr = 0.17 * (outside - bore), rl = 0.38 * width;
    add(name + " inner ring", L(ringX(bore, pitch - rr, x - 0.5 * width, x + 0.5 * width)), kSteel);
    add(name + " outer ring", L(ringX(pitch + rr, outside, x - 0.5 * width, x + 0.5 * width) - shaftQuarter(x - width, x + width)), kSteel);
    const int n = static_cast<int>(2.0 * kPi * pitch / (2.0 * rr + 40.0));
    const brep::Body roller = ringX(0.0, rr, -0.5 * rl, 0.5 * rl);
    for (const double dx : {-0.25 * width, 0.25 * width}) {
        for (int k = 0; k < n; ++k) {
            const Vec2 p = polar2(pitch, 360.0 * (k + (dx > 0 ? 0.5 : 0.0)) / n);
            add(name + " roller", L(roller.translated({x + dx, p.x, p.y})), kChrome);
            ++rollers;
        }
    }
    brep::Body block = ringX(outside, outside + 280.0, x - 0.5 * width - 100.0, x + 0.5 * width + 100.0) |
                       brep::makeBox({width + 200.0, 2.0 * outside + 900.0, 600.0}, {x, 0.0, -outside - 200.0});
    block = block - ringX(0.0, outside + 1.0, x - width, x + width);
    add(name + " housing", L(block - shaftQuarter(x - width, x + width, -300.0)), kCast);
}

std::size_t gearTeeth = 0;

// One planetary stage about the local x axis, its gears from x on: ring,
// sun, planets on pins with roller bearings, the carrier's two plates.
void planetaryStage(const std::string& stage, double x, int ring, int sun, int planets, double m, double width, double outside, double sunBore) {
    const int planet = (ring - sun) / 2;
    const double c = 0.5 * m * (sun + planet);
    brep::Body r = gearInt(ring, m, width, outside);
    if (stage == "stage 1") {
        r = step("stage 1 ring gear", "twenty-four bolt holes", r, [&](const brep::Body& b) {
            brep::Body y = b;
            for (int k = 0; k < 24; ++k) {
                const Vec2 p = polar2(outside - 90.0, 360.0 * (k + 0.5) / 24.0);
                y = y - brep::makeCylinder(32.0, width + 20.0).translated({p.x, p.y, -10.0});
            }
            return y;
        });
    }
    // Gears are made about z; `place` turns z to the local x axis.
    const Mat4 place = kLocal * T({x, 0.0, 0.0}) * R(kY, 90.0);
    const brep::Body opened = shaftQuarter(-1e4, 1e4).transformed(R(kY, -90.0));
    add(stage + " ring gear", (r - opened).transformed(place), kGear);
    add(stage + " sun gear", gearExt(sun, m, width, sunBore).transformed(place), kGear);
    gearTeeth += static_cast<std::size_t>(ring + sun + planets * planet);
    for (int k = 0; k < planets; ++k) {
        const double a = 2.0 * kPi * k / planets;
        const Vec3 at{c * std::cos(a), c * std::sin(a), 0.0};
        const double bore = 0.32 * m * planet;
        add(stage + " planet gear", gearExt(planet, m, width, bore).rotated(kZ, gm::planetTurn(a, sun, planet)).translated(at).transformed(place), kGear);
        add(stage + " planet pin", diskZ(0.55 * bore, -0.3 * width, 1.3 * width).translated(at).transformed(place), kSteel);
        const double rp = 0.5 * (bore + 0.55 * bore), rr = 0.18 * (bore - 0.55 * bore) + 6.0;
        const int n = static_cast<int>(2.0 * kPi * rp / (2.0 * rr + 12.0));
        for (const double z : {0.05 * width, 0.55 * width}) {
            for (int j = 0; j < n; ++j) {
                const Vec2 q = polar2(rp, 360.0 * j / n);
                add(stage + " planet roller", diskZ(rr, z, z + 0.4 * width).translated(at + Vec3{q.x, q.y, 0.0}).transformed(place), kChrome);
                ++rollers;
            }
        }
    }
    const double plate = 0.5 * m * (sun + 2 * planet) + 30.0;
    for (const double z : {-0.3 * width, 1.1 * width}) {
        const brep::Body p = diskZ(plate, z, z + 0.2 * width) - diskZ(0.5 * m * sun + 40.0, z - 1.0, z + 0.2 * width + 1.0);
        add(stage + " carrier plate", (p - opened).transformed(place), kSteel);
    }
}

void gearbox() {
    // Stage 1: 99 / 21 / 39, four planets; stage 2: 93 / 27 / 33, three.
    planetaryStage("stage 1", 9100.0, 99, 21, 4, 30.0, 600.0, 1750.0, 260.0);
    planetaryStage("stage 2", 10300.0, 93, 27, 3, 18.0, 420.0, 1050.0, 160.0);
    // Stage 3: a parallel pair lifting the output 720 mm.
    const Mat4 place = kLocal * T({11500.0, 0.0, 0.0}) * R(kY, 90.0);
    add("stage 3 wheel", gearExt(97, 12.0, 350.0, 200.0).rotated(kZ, radians(toothAt(180.0, 97, true))).transformed(place), kGear);
    add("stage 3 pinion", gearExt(23, 12.0, 350.0, 90.0).translated({-720.0, 0.0, 0.0}).transformed(place), kGear);
    gearTeeth += 120;
    add("stage 1 sun shaft", L(ringX(0.0, 240.0, 8850.0, 10200.0)), kSteel);
    add("intermediate shaft", L(ringX(0.0, 150.0, 10150.0, 12000.0)), kSteel);
    add("high speed shaft", L(ringX(0.0, 90.0, 11300.0, 13950.0).translated({0.0, 0.0, 720.0})), kSteel);

    // The housing: stepped, hollow, the stage 3 box on top, opened.
    brep::Body h = revolveX({{8500.0, 1100.0}, {8500.0, 1950.0}, {10000.0, 1950.0}, {10000.0, 1250.0}, {11100.0, 1250.0}, {11100.0, 300.0},
                             {11000.0, 300.0}, {11000.0, 1150.0}, {9900.0, 1150.0}, {9900.0, 1850.0}, {8600.0, 1850.0}, {8600.0, 1100.0}});
    h = step("gearbox housing", "stage 3 box", h, [&](const brep::Body& x) {
        return x | (brep::makeBox({900.0, 1900.0, 2300.0}, {11550.0, 0.0, 350.0}) - brep::makeBox({700.0, 1700.0, 2100.0}, {11550.0, 0.0, 350.0}));
    });
    h = step("gearbox housing", "quarter cut away", h, [&](const brep::Body& x) { return x - shaftQuarter(8400.0, 12100.0); });
    add("gearbox housing", L(h), kCast);
    for (const double y : {-2300.0, 2300.0}) {
        add("torque arm", L(brep::makeBox({500.0, 900.0, 700.0}, {9300.0, y, -1300.0})), kCast);
        add("torque arm bush", L(brep::makeCylinder(220.0, 500.0).translated({9300.0, y, -2150.0})), kRubber);
    }
    add("oil cooler", L(brep::makeBox({900.0, 500.0, 700.0}, {11000.0, 1900.0, -1000.0})), kDark);
    add("oil pump", L(cylinderAlongX(160.0, 11700.0, 12200.0, 1500.0, -1400.0)), kBlue);
}

void highSpeedSide() {
    const Vec3 up{0.0, 0.0, 720.0};  // the output axis, above the shaft's
    add("brake disc", L(ringX(90.0, 650.0, 12350.0, 12390.0).translated(up)), kSteel);
    for (const double a : {-35.0, 215.0}) {
        const Vec2 p = polar2(600.0, a);
        add("brake caliper", L(brep::makeBox({200.0, 260.0, 220.0}, {12370.0, p.x, 720.0 + p.y})), kRed);
    }
    add("coupling tube", L(ringX(180.0, 240.0, 14000.0, 15000.0).translated(up)), kGreen);
    for (const double x : {13900.0, 15000.0}) {
        for (int k = 0; k < 6; ++k) add("coupling disc", L(ringX(90.0, 420.0, x + 12.0 * k, x + 12.0 * k + 6.0).translated(up)), kSteel);
        add("coupling hub", L(ringX(90.0, 430.0, x - 60.0, x).translated(up)), kSteel);
        for (int k = 0; k < 8; ++k) {
            const Vec2 p = polar2(340.0, 45.0 * k + 22.5);
            add("coupling bolt", L(cylinderAlongX(16.0, x - 90.0, x + 100.0, p.x, 720.0 + p.y)), kDark);
        }
    }
    add("coupling shaft", L(ringX(0.0, 90.0, 13950.0, 15200.0).translated(up)), kSteel);

    // Generator: housing, stator with 96 slots and coils, rotor and magnets.
    const double g0 = 15300.0, g1 = 18700.0;
    brep::Body housing = revolveX({{g0, 300.0}, {g0, 1560.0}, {g1, 1560.0}, {g1, 300.0}, {g1 - 60.0, 300.0}, {g1 - 60.0, 1500.0}, {g0 + 60.0, 1500.0}, {g0 + 60.0, 300.0}});
    housing = step("generator housing", "quarter cut away", housing, [&](const brep::Body& x) { return x - shaftQuarter(g0 - 10.0, g1 + 10.0); });
    add("generator housing", L(housing.translated(up)), kBlue);
    std::vector<Vec2> slots;
    const int n = 96;
    for (int k = 0; k < n; ++k) {
        const double a = 2.0 * kPi * k / n, h = 0.4 * 2.0 * kPi / n;
        for (const auto& [r, t] : std::vector<std::pair<double, double>>{{1100.0, -h}, {1100.0, -0.42 * h}, {1230.0, -0.42 * h}, {1230.0, 0.42 * h}, {1100.0, 0.42 * h}, {1100.0, h}}) {
            slots.push_back({r * std::cos(a + t), r * std::sin(a + t)});
        }
    }
    // Made about z then laid along x: a point (u, v) of the profile goes to y = v, z = -u.
    brep::Body stator = toX(brep::extrude(circlePoly(1460.0, 384), 2600.0, {slots})).translated({g0 + 400.0, 0.0, 0.0});
    stator = step("stator", "quarter cut away", stator, [&](const brep::Body& x) { return x - shaftQuarter(g0, g1); });
    add("stator", L(stator.translated(up)), kLamination);
    for (int k = 0; k < n; ++k) {
        const double a = 360.0 * k / n;
        const Vec2 p = polar2(1165.0, a);  // (y, z)
        if (p.x < 0.0 && p.y > 0.0) continue;  // in the opened quarter
        add("stator coil", L(brep::makeBox({2900.0, 60.0, 100.0}, {0.5 * (g0 + g1), 0.0, 0.0}).rotated(kX, radians(a - 90.0)).translated({0.0, p.x, 720.0 + p.y})), kCopper);
    }
    for (const double x : {g0 + 300.0, g1 - 300.0}) {
        // Cut with a box only a little larger than the ring: the boolean's
        // tolerance grows with the size of both bodies.
        brep::Body end = toX(brep::makeTorus(1170.0, 90.0)).translated({x, 0.0, 0.0});
        end = step("end winding", "quarter cut away", end, [&](const brep::Body& b) {
            return b - brep::makeBox({400.0, 1400.0, 1400.0}, {x, -700.0, 700.0});
        });
        add("end winding", L(end.translated(up)), kCopper);
    }
    add("rotor", L(ringX(220.0, 1040.0, g0 + 500.0, g1 - 500.0).translated(up)), kSteel);
    for (int k = 0; k < 48; ++k) {
        const double a = 360.0 * k / 48;
        const Vec2 p = polar2(1060.0, a);
        add("magnet", L(brep::makeBox({2300.0, 36.0, 120.0}, {0.5 * (g0 + g1), 0.0, 0.0}).rotated(kX, radians(a - 90.0)).translated({0.0, p.x, 720.0 + p.y})), kMagnet);
    }
    add("generator shaft", L(ringX(0.0, 220.0, g0 - 200.0, g1 + 900.0).translated(up)), kSteel);
    add("generator fan hub", L(ringX(220.0, 420.0, g1 + 300.0, g1 + 500.0).translated(up)), kDark);
    for (int k = 0; k < 10; ++k) {
        add("generator fan blade", L(brep::makeBox({160.0, 30.0, 900.0}).rotated(kZ, radians(20.0)).translated({g1 + 400.0, 0.0, 870.0}).rotated(kX, radians(36.0 * k)).translated(up)), kDark);
    }
    add("slip ring housing", L(ringX(0.0, 380.0, g1 + 950.0, g1 + 1400.0).translated(up)), kDark);
}

void nacelleRoom() {
    // Rear frame: two beams and cross beams, a floor over them.
    for (const double y : {-2400.0, 2400.0}) add("rear frame beam", L(brep::makeBox({9400.0, 300.0, 300.0}, {17300.0, y, -2900.0})), kYellow);
    for (double x = 13500.0; x < 22000.0; x += 2000.0) add("rear frame cross beam", L(brep::makeBox({250.0, 4500.0, 250.0}, {x, 0.0, -2925.0})), kYellow);
    add("nacelle floor", L(brep::makeBox({9400.0, 7200.0, 40.0}, {17300.0, 0.0, -2730.0}) - brep::makeBox({1000.0, 1000.0, 100.0}, {21500.0, 2800.0, -2730.0})), kGalv);
    // Converter cabinets on the +y side, the transformer at the back.
    for (int k = 0; k < 5; ++k) {
        const double x = 12900.0 + 1150.0 * k;
        brep::Body cab = brep::makeBox({1100.0, 1100.0, 2300.0}, {x, 2950.0, -1560.0});
        for (int v = 0; v < 6; ++v) cab = cab - brep::makeBox({700.0, 60.0, 30.0}, {x, 2395.0, -2500.0 + 80.0 * v});
        add("converter cabinet", L(cab), kCabinet);
        add("cabinet handle", L(brep::makeBox({40.0, 50.0, 300.0}, {x + 400.0, 2375.0, -1300.0})), kDark);
        add("cabinet lamp", L(cylinderAlongY(25.0, 2370.0, 2400.0, x - 350.0, -600.0)), k % 2 ? kGreen : kOrange);
    }
    const double tx = 20600.0, ty = -1200.0, tz = -2700.0;
    for (int k = 0; k < 3; ++k) {
        const double x = tx - 750.0 + 750.0 * k;
        add("transformer limb", L(brep::makeBox({260.0, 260.0, 1900.0}, {x, ty, tz + 1200.0})), kLamination);
        add("transformer coil", L(ringZ(220.0, 340.0, tz + 400.0, tz + 2000.0).translated({x, ty, 0.0})), kCopper);
    }
    for (const double z : {tz + 150.0, tz + 2250.0}) add("transformer yoke", L(brep::makeBox({1800.0, 260.0, 300.0}, {tx, ty, z})), kLamination);
    add("transformer frame", L(brep::makeBox({2100.0, 900.0, 100.0}, {tx, ty, tz - 50.0})), kDark);

    // The service crane under the roof.
    add("crane rail", L(alongX({{-150.0, -15.0}, {150.0, -15.0}, {150.0, 15.0}, {12.0, 15.0}, {12.0, 285.0}, {150.0, 285.0}, {150.0, 315.0}, {-150.0, 315.0},
                                {-150.0, 285.0}, {-12.0, 285.0}, {-12.0, 15.0}, {-150.0, 15.0}},
                               4000.0, 21500.0)
                            .translated({0.0, 0.0, 2600.0})),
        kYellow);
    add("crane trolley", L(brep::makeBox({800.0, 500.0, 300.0}, {10600.0, 0.0, 2450.0})), kOrange);
    add("crane hoist", L(cylinderAlongX(200.0, 10300.0, 10900.0, 0.0, 2100.0)), kDark);
    add("crane chain", L(brep::makeCylinder(15.0, 1400.0).translated({10600.0, 0.0, 500.0})), kDark);
    add("crane hook", L(brep::sweepCircle(35.0, brep::Path({10600.0, 0.0, 500.0}, {0.0, 0.0, -1.0}).line(80.0).arc(110.0, 1.4 * kPi, {1.0, 0.0, 0.0}))), kOrange);
}

// A rounded rectangle across (y, z): half width w, z0..z1, corners r.
std::vector<Vec2> rounded(double w, double z0, double z1, double r) {
    std::vector<Vec2> p;
    const Vec2 c[4] = {{w - r, z1 - r}, {-w + r, z1 - r}, {-w + r, z0 + r}, {w - r, z0 + r}};
    for (int q = 0; q < 4; ++q) {
        for (int i = 0; i <= 6; ++i) {
            const double a = radians(90.0 * q + 15.0 * i);
            p.push_back({c[q].x + r * std::cos(a), c[q].y + r * std::sin(a)});
        }
    }
    return p;
}

void nacelleCover() {
    const double x0 = 3500.0, x1 = 22600.0;
    // The opened side: y < 900 above z = -2300, all but the end walls.
    const brep::Body opening = brep::makeBox({x1 - x0 - 1200.0, 6000.0, 6200.0}, {0.5 * (x0 + x1), -2100.0, 800.0});
    brep::Body b = alongX(rounded(3900.0, -4200.0, 3400.0, 1300.0), x0, x1);
    b = step("nacelle cover", "hollow it", b, [&](const brep::Body& x) { return x - alongX(rounded(3820.0, -4120.0, 3320.0, 1220.0), x0 + 80.0, x1 - 80.0); });
    b = step("nacelle cover", "shaft opening", b, [&](const brep::Body& x) { return x - ringX(0.0, 2050.0, x0 - 10.0, x0 + 100.0); });
    b = step("nacelle cover", "floor opening", b, [&](const brep::Body& x) { return x - brep::makeBox({7600.0, 6800.0, 400.0}, {11500.0, 0.0, -4160.0}); });
    b = step("nacelle cover", "opened for the view", b, [&](const brep::Body& x) { return x - opening; });
    add("nacelle cover", L(b), kWhite);
    for (const double x : {7000.0, 11000.0, 15000.0, 19000.0}) {
        const brep::Body rib = alongX(rounded(3820.0, -4120.0, 3320.0, 1220.0), x, x + 60.0) - alongX(rounded(3700.0, -4000.0, 3200.0, 1100.0), x - 1.0, x + 61.0);
        add("cover rib", L(rib - opening), kWhite);
    }

    // On the roof: the cooler, the helicopter hoisting deck, the met mast.
    add("cooler frame", L(brep::makeBox({2800.0, 4600.0, 120.0}, {12300.0, 0.0, 3460.0})), kGalv);
    for (int k = 0; k < 40; ++k) add("cooler fin", L(brep::makeBox({2600.0, 18.0, 1500.0}, {12300.0, -2200.0 + 112.0 * k, 4270.0})), kSteel);
    for (const double y : {-1150.0, 1150.0}) {
        add("cooler fan ring", L(ringZ(900.0, 960.0, 5020.0, 5300.0).translated({12300.0, y, 0.0})), kDark);
        for (int k = 0; k < 6; ++k) {
            add("cooler fan blade", L(brep::makeBox({800.0, 160.0, 20.0}, {460.0, 0.0, 0.0}).rotated(kX, radians(18.0)).rotated(kZ, radians(60.0 * k)).translated({12300.0, y, 5160.0})), kDark);
        }
    }
    const double hx0 = 16200.0, hx1 = 22400.0, hz = 3460.0;
    add("helideck", L(brep::makeBox({hx1 - hx0, 5000.0, 120.0}, {0.5 * (hx0 + hx1), 0.0, hz})), kGalv);
    add("helideck marking", L(brep::makeBox({2000.0, 2000.0, 8.0}, {0.5 * (hx0 + hx1), 0.0, hz + 64.0}) - brep::makeBox({1700.0, 1700.0, 20.0}, {0.5 * (hx0 + hx1), 0.0, hz + 64.0})), kYellow);
    for (double x = hx0 + 100.0; x < hx1; x += 1000.0) {
        for (const double y : {-2440.0, 2440.0}) add("helideck railing post", L(brep::makeCylinder(25.0, 1100.0).translated({x, y, hz + 60.0})), kYellow);
    }
    for (const double y : {-2440.0, 2440.0}) {
        for (const double h : {600.0, 1150.0}) add("helideck railing", L(brep::makeBox({hx1 - hx0, 40.0, 40.0}, {0.5 * (hx0 + hx1), y, hz + h})), kYellow);
    }
    for (const double h : {600.0, 1150.0}) add("helideck railing", L(brep::makeBox({40.0, 4920.0, 40.0}, {hx1 - 50.0, 0.0, hz + h})), kYellow);
    const Vec3 mast{21400.0, 0.0, hz + 60.0};
    add("met mast", L(brep::makeCylinder(60.0, 3600.0).translated(mast)), kGalv);
    add("met mast arm", L(brep::makeBox({100.0, 2200.0, 80.0}, mast + Vec3{0.0, 0.0, 3400.0})), kGalv);
    for (const double y : {-1000.0, 1000.0}) {
        const Vec3 top = mast + Vec3{0.0, y, 3440.0};
        add("anemometer post", L(brep::makeCylinder(20.0, 400.0).translated(top)), kGalv);
        for (int k = 0; k < 3; ++k) {
            const Vec2 p = polar2(160.0, 120.0 * k);
            add("anemometer arm", L(brep::makeBox({160.0, 10.0, 10.0}, {80.0, 0.0, 0.0}).rotated(kZ, radians(120.0 * k)).translated(top + Vec3{0.0, 0.0, 400.0})), kGalv);
            add("anemometer cup", L(brep::makeSphere(45.0).translated(top + Vec3{p.x, p.y, 400.0})), kDark);
        }
    }
    add("wind vane", L(brep::makeBox({500.0, 8.0, 160.0}, mast + Vec3{-200.0, 0.0, 3750.0})), kGalv);
    for (const double y : {-800.0, 800.0}) add("aviation light", L(brep::makeSphere(90.0).translated(mast + Vec3{0.0, y, 3550.0})), kRed);
}

// ================================================================ the rotor

// The frame of blade k (local): z along the blade, x along the shaft.
Vec3 bladeAxis(int k) {
    const double a = radians(180.0 + 120.0 * k);  // one blade straight down
    return {0.0, std::sin(a), std::cos(a)};
}
Mat4 bladeFrame(int k) {
    const Vec3 d = bladeAxis(k);
    return basis(kX, cross(d, kX), d);
}

std::size_t pitchBalls = 0, bladeBolts = 0;

void hub() {
    // A hexagonal prism along the shaft: three long faces, 2800 from the
    // axis, for the pitch bearings, three short ones between them.
    std::vector<Vec2> hex;  // (y, z)
    for (int k = 0; k < 3; ++k) {
        const Vec3 d = bladeAxis(k);
        const Vec2 n{d.y, d.z}, t{n.y, -n.x};
        for (const double side : {-1.0, 1.0}) hex.push_back({2800.0 * n.x + 3000.0 * side * t.x, 2800.0 * n.y + 3000.0 * side * t.y});
    }
    std::sort(hex.begin(), hex.end(), [](const Vec2& p, const Vec2& q) { return std::atan2(p.y, p.x) < std::atan2(q.y, q.x); });
    std::vector<Vec2> inner;
    for (const Vec2& p : hex) inner.push_back({p.x * 0.89, p.y * 0.89});
    brep::Body h = alongX(hex, -2900.0, 2900.0);
    h = step("hub", "hollow it", h, [&](const brep::Body& x) { return x - alongX(inner, -2650.0, 2650.0); });
    h = step("hub", "round the long edges", h, [&](const brep::Body& x) { return brep::fillet(x, linesAlongX(x), 250.0); });
    h = step("hub", "three blade bores", h, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 3; ++k) y = y - diskZ(2480.0, 2200.0, 3000.0).transformed(bladeFrame(k));
        return y;
    });
    h = step("hub", "shaft flange", h, [&](const brep::Body& x) { return x | ringX(0.0, 1900.0, 2850.0, 3300.0); });
    h = step("hub", "front hatch", h, [&](const brep::Body& x) { return x - ringX(0.0, 1700.0, -3000.0, -2500.0) - ringX(0.0, 700.0, 2500.0, 3400.0); });
    add("hub", L(h), kCast);
}

void pitchSystem(int k) {
    const Mat4 f = kLocal * bladeFrame(k);
    const std::string n = "blade " + std::to_string(k + 1);
    // Outer ring on the hub, inner ring (180 internal teeth) on the blade,
    // two rows of balls between them.
    add(n + " pitch bearing outer ring", ringZ(2640.0, 2950.0, 2700.0, 3000.0).transformed(f), kSteel);
    add(n + " pitch bearing inner ring", gearInt(180, 24.0, 300.0, 2560.0).translated({0.0, 0.0, 2700.0}).transformed(f), kSteel);
    const int balls = static_cast<int>(2.0 * kPi * 2600.0 / 106.0);
    const brep::Body ball = brep::makeSphere(38.0);
    for (const double z : {2775.0, 2925.0}) {
        for (int j = 0; j < balls; ++j) {
            add("pitch bearing ball", ball.translated(polar3(2600.0, 360.0 * (j + (z > 2800.0 ? 0.5 : 0.0)) / balls, z)).transformed(f), kChrome);
            ++pitchBalls;
        }
    }
    // The pitch drive inside the hub, its pinion in the ring's teeth.
    const double c = 0.5 * 24.0 * (180 - 17);
    add(n + " pitch pinion", gearExt(17, 24.0, 220.0, 70.0).rotated(kZ, radians(toothAt(0.0, 17, false))).translated({-c, 0.0, 2740.0}).transformed(f), kGear);
    const Vec3 d = bladeAxis(k);
    gearMotor(n + " pitch drive", 1.6, Lp(Vec3{-c, 0.0, 0.0} + d * 2740.0), Lv(d), Lv(kX * -1.0));
    // 128 studs through the inner ring into the root, nut and washer below.
    static const BoltSet s = boltSet(48.0, 1100.0);
    for (int j = 0; j < 128; ++j) {
        const Vec2 p = polar2(2400.0, 360.0 * (j + 0.5) / 128.0);
        add("blade bolt", diskZ(24.0, 2600.0, 3700.0).translated({p.x, p.y, 0.0}).transformed(f), kDark);
        add("blade bolt washer", s.washer.translated({p.x, p.y, 2700.0 - s.washerT}).transformed(f), kSteel);
        add("blade bolt nut", s.nut.translated({p.x, p.y, 2700.0 - s.washerT - s.nutH}).transformed(f), kDark);
        ++bladeBolts;
    }
}

// An airfoil in the plane z = r: chord c, the pitch axis at `axis` of the
// chord, the chord turned `stagger` degrees from x, thickness t; 25 corners
// from the trailing edge round the upper side and back.
std::vector<Vec3> airfoil(double r, double c, double stagger, double camber, double t, double axis) {
    const int n = 12;
    const double cs = std::cos(radians(stagger)), sn = std::sin(radians(stagger));
    const auto half = [&](double s) { return 0.5 * t * 2.6 * std::sqrt(s) * (1.0 - s) + 0.02 * t * s; };
    const auto at = [&](double s, double side) {
        const double u = (s - axis) * c, v = 4.0 * camber * c * s * (1.0 - s) + side * half(s);
        return Vec3{u * cs - v * sn, u * sn + v * cs, r};
    };
    std::vector<Vec3> p;
    for (int i = n; i >= 0; --i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), 1.0));
    for (int i = 1; i < n; ++i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), -1.0));
    p.push_back(at(1.0, -1.0));
    return p;
}

// A circle of 25 corners in the plane z, in the same order as an airfoil
// of stagger 90 (the trailing edge towards -y... first).
std::vector<Vec3> roundRoot(double r, double z, const std::vector<Vec3>& like) {
    std::vector<Vec3> p;
    for (const Vec3& q : like) {
        const double a = std::atan2(q.y, q.x);
        p.push_back({r * std::cos(a), r * std::sin(a), z});
    }
    return p;
}

void blade(int k) {
    struct Span {
        double r, chord, thick, twist, axis;
    };
    const Span spans[] = {{6200.0, 5600.0, 4700.0, 14.0, 0.48}, {10000.0, 6300.0, 3900.0, 14.0, 0.42}, {17000.0, 7000.0, 3000.0, 13.0, 0.36},
                          {25000.0, 6900.0, 2200.0, 11.0, 0.33}, {35000.0, 6300.0, 1650.0, 8.5, 0.32}, {47000.0, 5400.0, 1250.0, 6.0, 0.31},
                          {61000.0, 4400.0, 950.0, 4.0, 0.30}, {75000.0, 3500.0, 740.0, 2.5, 0.30}, {89000.0, 2700.0, 560.0, 1.2, 0.30},
                          {103000.0, 1900.0, 400.0, 0.4, 0.30}, {113000.0, 1200.0, 250.0, 0.0, 0.30}, {117800.0, 450.0, 90.0, 0.0, 0.30}};
    // The round root takes the angles of the first airfoil's corners, so
    // that each corner joins the one most nearly above it.
    const std::vector<Vec3> first = airfoil(spans[0].r, spans[0].chord, 90.0 - spans[0].twist, 0.035, spans[0].thick, spans[0].axis);
    std::vector<brep::Section> sections = {brep::Section::polygon(roundRoot(2600.0, 3000.0, first)), brep::Section::polygon(roundRoot(2600.0, 5000.0, first))};
    for (const Span& s : spans) sections.push_back(brep::Section::polygon(airfoil(s.r, s.chord, 90.0 - s.twist, 0.035, s.thick, s.axis)));
    brep::Body b;
    try {
        b = brep::loft(sections);
    } catch (const std::exception& e) {
        std::printf("  blade loft failed: %s\n", e.what());
        return;
    }
    if (k == 0) std::printf("  %-18s %-34s %4zu faces\n", "blade", "loft 14 sections", b.faces.size());
    b = step("blade", "hollow root", b, [&](const brep::Body& x) { return x - diskZ(2280.0, 2900.0, 4800.0); });
    add("blade " + std::to_string(k + 1), b.transformed(kLocal * bladeFrame(k)), kWhite);
}

void spinner() {
    // The nose in front of the hub, a shell 60 thick, opened at the quarter.
    std::vector<Vec2> outer;  // (x, r), from the back to the tip
    for (int i = 0; i <= 10; ++i) {
        const double t = i / 10.0;
        outer.push_back({-2950.0 - 3600.0 * std::pow(t, 1.4), i == 10 ? 0.0 : 3500.0 * std::sqrt(1.0 - t * t)});
    }
    std::vector<Vec2> loop = outer;
    loop.push_back({outer[10].x + 60.0, 0.0});
    for (int i = 9; i >= 0; --i) loop.push_back({outer[static_cast<std::size_t>(i)].x, outer[static_cast<std::size_t>(i)].y - 70.0});
    try {
        brep::Body s = revolveX(loop);
        s = step("spinner", "quarter cut away", s, [&](const brep::Body& x) { return x - shaftQuarter(-8000.0, -2000.0); });
        add("spinner", L(s), kWhite);
    } catch (const std::exception& e) {
        std::printf("  spinner failed: %s\n", e.what());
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

const Look kNacelle{"wind_turbine_nacelle.png", Lp({11000.0, 0.0, 0.0}), 30000.0, -60.0, 24.0};
const Look kDrivetrain{"wind_turbine_drivetrain.png", Lp({10500.0, 0.0, 300.0}), 15000.0, -75.0, 22.0};
const Look kGearbox{"wind_turbine_gearbox.png", Lp({10200.0, 0.0, 300.0}), 6500.0, -80.0, 28.0};
const Look kHubLook{"wind_turbine_hub.png", Lp({0.0, 0.0, 0.0}), 11000.0, -20.0, 18.0};
const Look kYaw{"wind_turbine_yaw.png", {0.0, 0.0, kTowerTop + 300.0}, 10000.0, -55.0, 28.0};
const Look kTowerInside{"wind_turbine_tower.png", {0.0, 0.0, 120000.0}, 13000.0, -45.0, 8.0};
const Look kFoundation{"wind_turbine_foundation.png", {0.0, 0.0, -24000.0}, 40000.0, -55.0, 22.0};
const Look kBoatLanding{"wind_turbine_landing.png", {4500.0, -7800.0, 9000.0}, 30000.0, -90.0, 12.0};

const std::initializer_list<const char*> kRoofParts{"nacelle cover", "cover rib", "cooler", "helideck", "met mast", "anemometer", "wind vane", "aviation light", "bedplate"};
const std::initializer_list<const char*> kBlades{"blade 1", "blade 2", "blade 3"};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创 15 MW 海上风电机组 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});
    making.record();
    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:海床与抛石、单桩、过渡段、五段塔筒、偏航系统、主机架、传动链、发电机、机舱、轮毂、叶片", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);
    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    const std::vector<Painted> bladesOff = filtered(painted, kBlades, false);
    shot(kNacelle, "机舱剖开侧面和半边顶棚:主轴、齿轮箱、发电机、变流柜、变压器、冷却器、维修吊车、直升机吊装平台", 6.0, bladesOff);
    std::snprintf(text, sizeof text, "★ 高光:齿轮箱两级行星加一级平行轴,共 %zu 个齿;行星轮里有 %zu 根滚子", gearTeeth, countHaving("planet roller"));
    shot(kGearbox, text, 7.0, bladesOff);
    std::snprintf(text, sizeof text, "★ 高光:轮毂里的三套变桨系统:180 齿内齿圈、两排共 %zu 个钢球、行星减速变桨电机,每片叶片 128 根螺栓", pitchBalls);
    shot(kHubLook, text, 7.0, filtered(painted, {"spinner"}, false));
    std::snprintf(text, sizeof text, "★ 高光:偏航系统:330 齿外齿圈、两排 %zu 个钢球、12 台偏航电机(每台都是完整的行星减速电机)、12 个刹车钳", yawBalls);
    shot(kYaw, text, 7.0, filtered(painted, kRoofParts, false));
    std::snprintf(text, sizeof text, "塔筒内部:每段一层平台,爬梯 %zu 根踏棍直通 120 米高处,升降机、电缆和照明;法兰上共 %zu 套 M64 螺栓", rungs, towerBolts);
    shot(kTowerInside, text, 6.0, painted);
    std::snprintf(text, sizeof text, "基础:单桩插入海床,周围 %zu 块抛石防冲刷;过渡段上的平台、靠船件、爬梯和两根 J 型管", rockCount);
    shot(kFoundation, text, 6.0, painted);
    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "wind_turbine", painted, text);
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
        section("seabed", seabed);
        section("monopile", monopile);
        ++group;
        section("transition piece", transitionPiece);
        ++group;
        section("tower", tower);
        ++group;
        section("yaw system", yawSystem);
        ++group;
        section("bedplate", bedplate);
        ++group;
        section("main shaft", mainShaft);
        section("front main bearing", [] { mainBearing("front main bearing", kFrontBearing, 1100.0, 1700.0, 700.0); });
        section("rear main bearing", [] { mainBearing("rear main bearing", kRearBearing, 1100.0, 1600.0, 600.0); });
        ++group;
        section("gearbox", gearbox);
        ++group;
        section("high speed side", highSpeedSide);
        ++group;
        section("nacelle room", nacelleRoom);
        ++group;
        section("nacelle cover", nacelleCover);
        ++group;
        section("hub", hub);
        for (int k = 0; k < 3; ++k) section("pitch system", [k] { pitchSystem(k); });
        section("spinner", spinner);
        ++group;
        for (int k = 0; k < 3; ++k) section("blade", [k] { blade(k); });
        std::printf("  %zu rocks, %zu tower bolts, %zu rungs, %zu yaw balls, %zu pitch balls, %zu rollers, %zu blade bolts, %d gear motors, %zu teeth in the gearbox\n",
                    rockCount, towerBolts, rungs, yawBalls, pitchBalls, rollers, bladeBolts, motors, gearTeeth);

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/wind_turbine.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/wind_turbine_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/wind_turbine.stl");
        std::printf("[%6.1f s] wrote wind_turbine.step and wind_turbine.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.1 * std::max(box.second.y - box.first.y, (box.second.z - box.first.z) * 16.0 / 9.0);
        const Shadow shadow = castShadow(painted, kSeabed - 1500.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("wind_turbine.png", middle, across, -45.0, 10.0);
        view("wind_turbine_side.png", middle, across, -100.0, 6.0);
        const std::vector<Painted> bladesOff = filtered(painted, kBlades, false);
        const std::vector<Painted> noSpinner = filtered(painted, {"spinner"}, false);
        const std::vector<Painted> noRoof = filtered(painted, kRoofParts, false);
        for (const Look* l : {&kNacelle, &kDrivetrain, &kGearbox, &kHubLook, &kYaw, &kTowerInside, &kFoundation, &kBoatLanding}) {
            const std::vector<Painted>* parts = (l == &kNacelle || l == &kDrivetrain || l == &kGearbox) ? &bladesOff : l == &kHubLook ? &noSpinner : l == &kYaw ? &noRoof : nullptr;
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, parts);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 30000.0});
            makeAssemblyFilm(directory, "wind_turbine", painted, assemblyOrder(), from, middle, across, 60.0, -80.0, -10.0, 10.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "wind_turbine", painted, kSeabed - 1500.0, 10.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

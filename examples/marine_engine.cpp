// An original twelve-cylinder two-stroke crosshead marine diesel engine, every
// part an exact B-Rep solid, its frame opened at one front corner so that the
// first cylinder shows in section: a bedplate with main bearings; a
// crankshaft of twelve throws, each with its connecting rod, crosshead, guide
// shoes, piston rod and piston at its own crank angle; the frame box with
// crankcase doors and tie rods; the cylinder frame with its scavenge air
// space; liners with scavenge ports, cooling jackets, cylinder covers,
// exhaust valves and their actuators; a camshaft with fuel and exhaust valve
// pumps and their pipes, driven from the crankshaft by a double roller chain;
// the turning wheel and turning gear; the scavenge air and exhaust receivers;
// three turbochargers opened at a quarter (impeller, diffuser, nozzle ring,
// turbine blades in a slotted disk), air coolers with their fin packs,
// auxiliary blowers; platforms with gratings, railings and ladders.
//
//   cad_marine <out directory> [--pictures]
//
// Writes marine.step, marine.stl, pictures and three films: the making
// (marine_film.mp4 and its captions), the engine put together, going round
// it. With --pictures only the pictures.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <initializer_list>
#include <string>
#include <tuple>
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

// ---- colours
const Vec3 kEngine{0.34, 0.47, 0.44}, kEngineDark{0.26, 0.36, 0.34}, kSteel{0.62, 0.64, 0.68}, kChrome{0.86, 0.87, 0.90},
    kBlack{0.13, 0.135, 0.15}, kForged{0.55, 0.57, 0.60}, kBronze{0.78, 0.60, 0.32}, kRed{0.78, 0.14, 0.10},
    kYellow{0.95, 0.74, 0.10}, kGrating{0.50, 0.52, 0.55}, kHot{0.62, 0.45, 0.32}, kLagging{0.82, 0.83, 0.85},
    kBlue{0.22, 0.40, 0.66}, kCopper{0.80, 0.48, 0.26}, kTurbo{0.42, 0.50, 0.58}, kNickel{0.80, 0.66, 0.42},
    kTitanium{0.72, 0.74, 0.78}, kFloor{0.40, 0.41, 0.43}, kOil{0.70, 0.55, 0.15};

// ---- the making, for the film

Making making{{
                  {"bedplate", "机座", "两根纵梁", kEngine},
                  {"crankshaft", "曲轴", "前端主轴颈", kForged},
                  {"connecting rod", "连杆", "大端方块", kForged},
                  {"piston crown", "活塞头", "一条截面绕轴旋转", kChrome},
                  {"frame box", "机架", "一个大方块", kEngine},
                  {"cylinder frame", "气缸体", "一个长方块", kEngine},
                  {"cylinder liner", "气缸套", "一条截面绕轴旋转", kSteel},
                  {"cylinder cover", "气缸盖", "一个圆柱", kEngineDark},
                  {"exhaust valve housing", "排气阀壳", "一个方块", kEngineDark},
                  {"turning wheel", "盘车齿轮", "160 个渐开线齿拉伸", kSteel},
                  {"turbocharger turbine disk", "增压器涡轮盘", "一个回转体", kNickel},
              },
              {
                  {"bottom plate", "合并底板"},
                  {"side flanges", "合并两侧地脚法兰"},
                  {"cross girders", "合并 13 道横梁"},
                  {"bearing seats", "切出 13 个主轴承座"},
                  {"tie rod holes", "钻贯穿螺栓孔"},
                  {"quarter cut away", "剖去前端一角"},
                  {"crank throws", "逐个合并 12 个曲拐"},
                  {"thrust collar", "合并推力环"},
                  {"turning wheel flange", "合并盘车齿轮法兰"},
                  {"shank", "合并杆身"},
                  {"top end", "合并小端"},
                  {"bores", "镗大端孔和小端孔"},
                  {"split off the cap", "剖分出大端轴承盖"},
                  {"four ring grooves", "车 4 道活塞环槽"},
                  {"crown bolt holes", "钻活塞杆连接螺栓孔"},
                  {"hollow it out", "掏空"},
                  {"transverse walls", "合并 13 道横隔板"},
                  {"wall windows", "横隔板开窗"},
                  {"door openings", "开 24 个曲柄箱门孔"},
                  {"cylinder bores", "镗 12 个气缸孔"},
                  {"scavenge air space", "掏出扫气空间"},
                  {"air ports", "开 12 个扫气口"},
                  {"scavenge ports", "铣 16 个切向扫气口"},
                  {"chamfer the top", "顶面倒角"},
                  {"exhaust valve bore", "镗排气阀孔"},
                  {"three fuel valve bores", "钻 3 个喷油器孔"},
                  {"starting valve bore", "钻起动阀孔"},
                  {"indicator cock bore", "钻示功阀孔"},
                  {"eight stud holes", "钻 8 个缸盖螺栓孔"},
                  {"round the corners R50", "四条竖棱倒圆 R50"},
                  {"outlet stub", "合并排气出口"},
                  {"spindle bore", "镗阀杆孔"},
                  {"gas channel", "掏出排气通道"},
                  {"bore", "镗孔"},
                  {"lightening holes", "开 8 个减重孔"},
                  {"dovetail slots", "拉出燕尾榫槽"},
              },
              {
                  {"bedplate", "bearing seats"},
                  {"crankshaft", "crank throws"},
                  {"connecting rod", "split off the cap"},
                  {"frame box", "door openings"},
                  {"cylinder frame", "scavenge air space"},
                  {"cylinder liner", "scavenge ports"},
                  {"cylinder cover", "eight stud holes"},
                  {"turning wheel", ""},
                  {"turbocharger turbine disk", "dovetail slots"},
              }};

// ---- the engine: the crankshaft runs along x at y = 0, z = kZc, cylinder 1
// at the front (x = 0), the exhaust side towards +y, the camshaft side
// towards -y, the floor just below z = 0.

const double kZc = 1100.0;      // crankshaft axis
const double kR = 600.0;        // crank radius (stroke 1200)
const double kL = 2400.0;       // connecting rod, centre to centre
const double kRodLen = 1300.0;  // piston rod, foot to piston
const double kPitch = 900.0;    // cylinder spacing
const int kCylinders = 12;
const double kShift = kPitch * (kCylinders - 8);  // how much longer than an eight-cylinder engine

double cylX(int i) { return kPitch * i; }
double girderX(int j) { return kPitch * j - 450.0; }
// Each throw at its own angle, the twelve spread 30 degrees apart (cylinder
// i at 150 i degrees), the engine stopped 30 degrees after cylinder 1's top
// dead centre. Angles from the top towards +y.
double crankAngle(int i) { return 30.0 + 150.0 * i; }

struct Kin {
    double py, pz;  // the crank pin
    double zx;      // the crosshead pin's height
    double tilt;    // the connecting rod's lean, degrees
};
Kin kin(int i) {
    const double phi = radians(crankAngle(i));
    Kin k;
    k.py = kR * std::sin(phi);
    k.pz = kZc + kR * std::cos(phi);
    k.zx = k.pz + std::sqrt(kL * kL - k.py * k.py);
    k.tilt = std::asin(k.py / kL) * 180.0 / kPi;
    return k;
}

brep::Body turnX(const brep::Body& b, double degrees) { return b.rotated(kX, radians(degrees)); }
brep::Body toX(const brep::Body& b) { return b.rotated(kY, kPi / 2.0); }
brep::Body toMinusX(const brep::Body& b) { return b.rotated(kY, -kPi / 2.0); }
brep::Body headMinusY(const brep::Body& b) { return b.rotated(kX, kPi / 2.0); }
brep::Body headPlusY(const brep::Body& b) { return b.rotated(kX, -kPi / 2.0); }
Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }

// The corner opened for the view: in front of cylinder 1's axis (x < 0) on
// the camshaft side (y < 0).
brep::Body cutQ(const brep::Body& b) { return b - brep::makeBox({4000.0, 6000.0, 12000.0}, {-2000.0, -3000.0, 5000.0}); }
bool inQ(double x, double y) { return x < 0.0 && y < 0.0; }

// Rings: about the x axis (at the origin) and upright (about z, at the origin).
brep::Body tubeX(double r0, double r1, double x0, double x1) {
    return toX(brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, x1 - x0}, {r0, x1 - x0}})).translated({x0, 0.0, 0.0});
}
brep::Body tubeZ(double r0, double r1, double z0, double z1) { return brep::revolve({{r0, z0}, {r1, z0}, {r1, z1}, {r0, z1}}); }
// A profile of (x, r) points revolved about the x axis.
brep::Body revolveX(const std::vector<Vec2>& xr) {
    double x0 = 1e300;
    for (const Vec2& p : xr) x0 = std::min(x0, p.x);
    std::vector<Vec2> p;
    for (const Vec2& q : xr) p.push_back({q.y, q.x - x0});
    return toX(brep::revolve(p)).translated({x0, 0.0, 0.0});
}
// A sheet of thickness t along a path of (x, r) points, thickened to its
// right (inwards for a path running aft), revolved about the x axis.
brep::Body sheet(const std::vector<Vec2>& path, double t) {
    std::vector<Vec2> inner;
    for (std::size_t i = 0; i < path.size(); ++i) {
        const Vec2 a = path[i == 0 ? 0 : i - 1], b = path[std::min(i + 1, path.size() - 1)];
        Vec2 d{b.x - a.x, b.y - a.y};
        const double l = std::hypot(d.x, d.y);
        d = {d.x / l, d.y / l};
        inner.push_back({path[i].x + t * d.y, path[i].y - t * d.x});
    }
    std::vector<Vec2> all = path;
    all.insert(all.end(), inner.rbegin(), inner.rend());
    return revolveX(all);
}

// A socket head cap screw of diameter d, its head on z = 0..d, shank down;
// a hexagon nut for it on z = 0..0.8 d.
brep::Body screw(double d, double length) { return gm::capScrew(0.5 * d, length, 0.8 * d, d, 0.75 * d); }
brep::Body nut(double d) { return gm::hexNut(0.52 * d, 1.6 * d, 0.8 * d); }

// Bolts through a pair of flanges round an axis along x through (y0, z0),
// from the face at x, on a circle of radius r: their heads towards -x or +x,
// a nut on the far side of a joint `grip` long; those for which `skip` says
// so are left out.
void ringBolts(const std::string& name, double x, double y0, double z0, double r, int count, bool headForward, double d, double grip,
               const std::function<bool(double, double)>& skip = {}) {
    const double nh = 0.8 * d;
    const brep::Body s = screw(d, grip + nh + 0.4 * d);
    const brep::Body bolt = headForward ? toMinusX(s) : toX(s);
    const brep::Body n = toX(nut(d));
    for (int k = 0; k < count; ++k) {
        const Vec2 p = polar2(r, 360.0 * (k + 0.5) / count);
        if (skip && skip(y0 + p.x, z0 + p.y)) continue;
        add(name, bolt.translated({x, y0 + p.x, z0 + p.y}), kBlack);
        add(name + " nut", n.translated({headForward ? x + grip : x - grip - nh, y0 + p.x, z0 + p.y}), kSteel);
    }
}

// The planetary gear motor of gearmotor.hpp (built once), scaled by s, the
// end of its output shaft at `end`, the shaft pointing along `shaft`, its
// terminal box towards `box`.
std::vector<gm::Part> motorParts;
void gearMotor(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& box) {
    if (motorParts.empty()) motorParts = gm::build();
    const Vec3 z = shaft.normalized();
    const Vec3 x = (box - z * dot(box, z)).normalized() * -1.0;
    const Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const gm::Part& p : motorParts) {
        if (p.name.find("foot") != std::string::npos) continue;
        add(name + ": " + p.name, p.body.transformed(m), p.colour);
    }
}

// ---- blades (the turbochargers)

// An airfoil in the plane z = r: chord c along a line turned `stagger`
// degrees from the axis, camber as a fraction of the chord, maximum
// thickness t; 15 corners, the leading edge at the front; moved du along
// the axis and dv across it.
std::vector<Vec3> airfoil(double r, double c, double stagger, double camber, double t, double du = 0.0, double dv = 0.0) {
    const int n = 7;
    const double cs = std::cos(radians(stagger)), sn = std::sin(radians(stagger));
    const auto half = [&](double s) { return 0.5 * t * 2.6 * std::sqrt(s) * (1.0 - s) + 0.02 * t * s; };
    const auto at = [&](double s, double side) {
        const double u = (s - 0.5) * c, v = 4.0 * camber * c * s * (1.0 - s) + side * half(s);
        return Vec3{u * cs - v * sn + du, u * sn + v * cs + dv, r};
    };
    std::vector<Vec3> p;
    for (int i = 0; i <= n; ++i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), 1.0));
    for (int i = n; i >= 1; --i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), -1.0));
    return p;
}

// A blade lofted through sections from a to b, every quantity going
// linearly from its value at a to that at b.
struct Span {
    double r, c, stagger, camber, t, du, dv;
};
brep::Body lofted(const Span& a, const Span& b, int spans) {
    std::vector<brep::Section> sections;
    for (int k = 0; k <= spans; ++k) {
        const double f = static_cast<double>(k) / spans;
        const auto mix = [&](double p, double q) { return p + (q - p) * f; };
        sections.push_back(brep::Section::polygon(airfoil(mix(a.r, b.r), mix(a.c, b.c), mix(a.stagger, b.stagger), mix(a.camber, b.camber),
                                                          mix(a.t, b.t), mix(a.du, b.du), mix(a.dv, b.dv))));
    }
    return brep::loft(sections);
}

// A dovetail root in the (y, z) plane: a neck from `top` down to rim - 4,
// widest a third of the depth below, grown by g all round (for the slot).
double dovetailDepth(double pitch) { return std::clamp(0.5 * pitch, 10.0, 40.0); }
std::vector<Vec2> dovetail(double pitch, double rim, double top, double g) {
    const double wn = 0.16 * pitch + g, wd = 0.29 * pitch + g, d = dovetailDepth(pitch) + g;
    const double zn = rim - 4.0, zw = zn - 0.35 * d, zb = zn - d;
    return {{-wn, top}, {-wn, zn}, {-wd, zw}, {-wd, zb}, {wd, zb}, {wd, zw}, {wn, zn}, {wn, top}};
}

std::size_t looseRoots = 0;

// ---- the floor and the bedplate

void bedplate() {
    std::printf("bedplate and main bearings\n");
    add("engine room floor", brep::makeBox({9600.0 + kShift, 7400.0, 50.0}, {3450.0 + 0.5 * kShift, 300.0, -37.0}), kFloor);
    const char* n = "bedplate";
    const double x0 = -520.0, x1 = (7450.0 + kShift), xm = 0.5 * (x0 + x1), lx = x1 - x0;
    brep::Body b = brep::makeBox({lx, 120.0, 1250.0}, {xm, -1110.0, 625.0}) | brep::makeBox({lx, 120.0, 1250.0}, {xm, 1110.0, 625.0});
    b = step(n, "bottom plate", b, [&](const brep::Body& x) { return x | brep::makeBox({lx, 2340.0, 60.0}, {xm, 0.0, 30.0}); });
    b = step(n, "side flanges", b, [&](const brep::Body& x) {
        return x | brep::makeBox({lx, 230.0, 80.0}, {xm, -1265.0, 40.0}) | brep::makeBox({lx, 230.0, 80.0}, {xm, 1265.0, 40.0});
    });
    b = step(n, "cross girders", b, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) y = y | brep::makeBox({120.0, 2120.0, 1200.0}, {girderX(j), 0.0, 650.0});
        return y;
    });
    b = step(n, "bearing seats", b, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) {
            const double g = girderX(j);
            y = y - cylinderAlongX(330.0, g - 70.0, g + 70.0, 0.0, kZc);
            y = y - brep::makeBox({140.0, 860.0, 170.0}, {g, 0.0, kZc + 85.0});
        }
        return y;
    });
    b = step(n, "tie rod holes", b, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) {
            for (const double s : {-1.0, 1.0}) y = y - brep::makeCylinder(50.0, 1250.0).translated({girderX(j), s * 760.0, 60.0});
        }
        return y;
    });
    b = step(n, "quarter cut away", b, [](const brep::Body& x) { return cutQ(x); });
    add("bedplate", b, kEngine);

    // Main bearings: a shell in each seat, a cap and four studs on it.
    const brep::Body stud = brep::makeCylinder(32.0, 420.0);
    const brep::Body capNut = nut(64.0);
    for (int j = 0; j <= kCylinders; ++j) {
        const double g = girderX(j);
        const auto keep = [&](const brep::Body& p) { return j == 0 ? cutQ(p) : p; };
        add("main bearing shell", keep(tubeX(300.0, 330.0, g - 95.0, g + 95.0).translated({0.0, 0.0, kZc})), kBronze);
        brep::Body cap = brep::makeBox({140.0, 860.0, 170.0}, {g, 0.0, kZc + 85.0}) - cylinderAlongX(330.0, g - 80.0, g + 80.0, 0.0, kZc);
        for (const double y : {-370.0, 370.0}) cap = cap - brep::makeCylinder(34.0, 200.0).translated({g, y, kZc - 10.0});
        add("main bearing cap", keep(cap), kEngineDark);
        for (const double y : {-370.0, 370.0}) {
            if (inQ(g, y)) continue;
            add("main bearing stud", stud.translated({g, y, kZc - 200.0}), kSteel);
            add("main bearing nut", capNut.translated({g, y, kZc + 170.0}), kBlack);
        }
    }
    // Holding-down bolts through the side flanges.
    const brep::Body hd = brep::makeCylinder(28.0, 240.0);
    const brep::Body hdNut = nut(56.0);
    for (double x = -400.0; x < (7420.0 + kShift); x += 300.0) {
        for (const double y : {-1290.0, 1290.0}) {
            if (inQ(x, y)) continue;
            add("holding-down bolt", hd.translated({x, y, -12.0}), kSteel);
            add("holding-down nut", hdNut.translated({x, y, 80.0}), kBlack);
        }
    }
    // The thrust bearing housing round the thrust collar, its pads.
    brep::Body thrust = brep::makeBox({280.0, 1800.0, 1000.0}, {(6980.0 + kShift), 0.0, 760.0});
    thrust = thrust - cylinderAlongX(690.0, (6880.0 + kShift), (7080.0 + kShift), 0.0, kZc) - cylinderAlongX(320.0, (6830.0 + kShift), (7130.0 + kShift), 0.0, kZc);
    add("thrust bearing housing", thrust, kEngineDark);
    for (int k = 0; k < 8; ++k) {
        const double a = 22.5 + 45.0 * k;
        if (std::sin(radians(a)) > 0.3) continue;  // the upper ones carry no load
        for (const double x : {(6900.0 + kShift), (7060.0 + kShift)}) {
            add("thrust pad", turnX(brep::makeBox({30.0, 220.0, 260.0}, {x, 0.0, 500.0}), a - 90.0).translated({0.0, 0.0, kZc}), kBronze);
        }
    }
}

// ---- the crankshaft, connecting rods, crossheads, pistons

void crankshaft() {
    std::printf("crankshaft\n");
    const char* n = "crankshaft";
    const std::vector<Vec2> web = hull({{{0.0, 0.0}, 430.0}, {{0.0, kR}, 340.0}, {{0.0, -220.0}, 460.0}});
    brep::Body c = cylinderAlongX(300.0, -620.0, -300.0, 0.0, kZc);
    c = step(n, "crank throws", c, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < kCylinders; ++i) {
            const double xc = cylX(i);
            const Kin k = kin(i);
            for (const double s : {-1.0, 1.0}) {
                const double a = xc + s * 150.0, b = xc + s * 330.0;
                y = y | turnX(alongX(web, std::min(a, b), std::max(a, b)), -crankAngle(i)).translated({0.0, 0.0, kZc});
            }
            y = y | cylinderAlongX(255.0, xc - 180.0, xc + 180.0, k.py, k.pz);
            const double next = i + 1 < kCylinders ? cylX(i + 1) - 300.0 : (7700.0 + kShift);
            y = y | cylinderAlongX(300.0, xc + 300.0, next, 0.0, kZc);
        }
        return y;
    });
    c = step(n, "thrust collar", c, [](const brep::Body& x) { return x | cylinderAlongX(650.0, (6920.0 + kShift), (7040.0 + kShift), 0.0, kZc); });
    c = step(n, "turning wheel flange", c, [](const brep::Body& x) { return x | cylinderAlongX(450.0, (7440.0 + kShift), (7480.0 + kShift), 0.0, kZc); });
    add("crankshaft", c, kForged);
}

// The connecting rod, made along z from the crank pin (at the origin) to the
// crosshead pin (at z = kL), its width across x.
struct Rod {
    brep::Body rod, cap;
};
Rod connectingRod() {
    const char* n = "connecting rod";
    brep::Body r = brep::makeBox({280.0, 680.0, 660.0}, {0.0, 0.0, -30.0});
    r = step(n, "shank", r, [](const brep::Body& x) {
        return x | alongX({{-170.0, 250.0}, {170.0, 250.0}, {115.0, kL - 300.0}, {-115.0, kL - 300.0}}, -110.0, 110.0);
    });
    r = step(n, "top end", r, [](const brep::Body& x) { return x | brep::makeBox({260.0, 660.0, 560.0}, {0.0, 0.0, kL - 30.0}); });
    r = step(n, "bores", r, [](const brep::Body& x) {
        return x - cylinderAlongX(260.0, -200.0, 200.0, 0.0, 0.0) - cylinderAlongX(232.0, -200.0, 200.0, 0.0, kL);
    });
    const brep::Body below = brep::makeBox({400.0, 800.0, 400.0}, {0.0, 0.0, -200.0});
    Rod out;
    out.cap = r & below;
    out.rod = step(n, "split off the cap", r, [&](const brep::Body& x) { return x - below; });
    return out;
}

// The piston, made standing on z = 0 (the bottom of its skirt), 450 high.
brep::Body pistonCrown() {
    const char* n = "piston crown";
    brep::Body p = brep::revolve({{0.0, 200.0}, {130.0, 200.0}, {130.0, 0.0}, {246.0, 0.0}, {246.0, 450.0}, {200.0, 450.0}, {120.0, 420.0}, {0.0, 400.0}});
    p = step(n, "four ring grooves", p, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double z : {300.0, 335.0, 370.0, 405.0}) y = y - tubeZ(230.0, 250.0, z, z + 12.0);
        return y;
    });
    p = step(n, "crown bolt holes", p, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 4; ++k) {
            const Vec2 q = polar2(95.0, 45.0 + 90.0 * k);
            y = y - brep::makeCylinder(16.0, 110.0).translated({q.x, q.y, 190.0});
        }
        return y;
    });
    return p;
}

void runningGear() {
    std::printf("connecting rods, crossheads, pistons\n");
    const Rod rod = connectingRod();
    const brep::Body crown = pistonCrown();
    const brep::Body ring = tubeZ(232.0, 248.0, 0.0, 11.0);
    const brep::Body rodStud = brep::makeCylinder(21.0, 660.0);
    const brep::Body rodNut = nut(42.0);
    const brep::Body footBolt = screw(30.0, 80.0);
    for (int i = 0; i < kCylinders; ++i) {
        const double x = cylX(i);
        const Kin k = kin(i);
        const auto onRod = [&](const brep::Body& b) { return turnX(b, k.tilt).translated({x, k.py, k.pz}); };
        add("connecting rod", onRod(rod.rod), kForged);
        add("big end cap", onRod(rod.cap), kForged);
        for (const double s : {-1.0, 1.0}) {
            add("big end stud", onRod(rodStud.translated({0.0, s * 300.0, -400.0})), kSteel);
            add("big end nut", onRod(rodNut.translated({0.0, s * 300.0, -398.0})), kBlack);
        }
        add("big end bearing", onRod(tubeX(255.0, 260.0, -140.0, 140.0)), kBronze);
        // The crosshead: its pin, the guide shoes at its ends, the bearing.
        add("crosshead pin", cylinderAlongX(230.0, x - 330.0, x + 330.0, 0.0, k.zx), kChrome);
        add("crosshead bearing", onRod(tubeX(230.0, 232.0, -130.0, 130.0).translated({0.0, 0.0, kL})), kBronze);
        for (const double s : {-1.0, 1.0}) add("guide shoe", brep::makeBox({40.0, 600.0, 480.0}, {x + s * 350.0, 0.0, k.zx}), kBronze);
        // The piston rod on its foot, the piston and its rings.
        const double foot = k.zx + 230.0, bottom = foot + 80.0 + kRodLen;
        add("piston rod foot", brep::makeBox({320.0, 320.0, 80.0}, {x, 0.0, foot + 40.0}), kForged);
        for (int b = 0; b < 4; ++b) {
            const Vec2 q = polar2(120.0, 45.0 + 90.0 * b);
            add("piston rod bolt", footBolt.translated({x + q.x, q.y, foot + 80.0}), kBlack);
        }
        add("piston rod", brep::makeCylinder(110.0, kRodLen + 200.0).translated({x, 0.0, foot + 80.0}), kChrome);
        add("piston crown", crown.translated({x, 0.0, bottom}), kChrome);
        for (const double z : {300.5, 335.5, 370.5, 405.5}) add("piston ring", ring.translated({x, 0.0, bottom + z}), kBlack);
        // The telescopic pipe that brings cooling oil to the crosshead: the
        // moving part hangs from a bracket on the pin into the fixed one.
        add("telescope bracket", brep::makeBox({60.0, 750.0, 60.0}, {x + 250.0, -525.0, k.zx}), kSteel);
        add("telescopic pipe, moving", brep::makeCylinder(35.0, 1300.0).translated({x + 250.0, -900.0, k.zx - 1300.0}), kChrome);
        add("telescopic pipe, fixed", brep::makeCylinder(55.0, 1450.0).translated({x + 250.0, -900.0, 1450.0}), kSteel);
    }
}

// ---- the frame box, crosshead guides, crankcase doors, tie rods

void frameBox() {
    std::printf("frame box\n");
    const char* n = "frame box";
    const double x0 = -520.0, x1 = (6820.0 + kShift), xm = 0.5 * (x0 + x1), lx = x1 - x0;
    const auto wallX = [&](int j) { return j == 0 ? -460.0 : j == kCylinders ? (6760.0 + kShift) : girderX(j); };
    brep::Body f = brep::makeBox({lx, 2340.0, 3150.0}, {xm, 0.0, 2825.0});
    f = step(n, "hollow it out", f, [&](const brep::Body& x) { return x - brep::makeBox({lx - 60.0, 2280.0, 3250.0}, {xm, 0.0, 2825.0}); });
    f = step(n, "transverse walls", f, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) y = y | brep::makeBox({80.0, 2300.0, 3130.0}, {wallX(j), 0.0, 2825.0});
        return y;
    });
    f = step(n, "wall windows", f, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) {
            for (const double s : {-1.0, 1.0}) y = y - brep::makeBox({100.0, 520.0, 2600.0}, {wallX(j), s * 640.0, 2800.0});
        }
        return y;
    });
    f = step(n, "door openings", f, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < kCylinders; ++i) {
            for (const double s : {-1.0, 1.0}) y = y - brep::makeBox({460.0, 100.0, 800.0}, {cylX(i), s * 1150.0, 2200.0});
        }
        return y;
    });
    f = step(n, "tie rod holes", f, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) {
            for (const double s : {-1.0, 1.0}) y = y - brep::makeCylinder(50.0, 3300.0).translated({girderX(j), s * 760.0, 1200.0});
        }
        return y;
    });
    f = step(n, "quarter cut away", f, [](const brep::Body& x) { return cutQ(x); });
    add("frame box", f, kEngine);

    // Crosshead guides either side of each cylinder.
    for (int i = 0; i < kCylinders; ++i) {
        for (const double s : {-1.0, 1.0}) {
            const brep::Body guide = brep::makeBox({40.0, 640.0, 1740.0}, {cylX(i) + s * 390.0, 0.0, 3520.0});
            add("crosshead guide", i == 0 && s < 0.0 ? cutQ(guide) : guide, kSteel);
        }
    }
    // Crankcase doors, each with twelve bolts, two handles and, on the
    // camshaft side, a relief valve.
    const brep::Body doorBolt = screw(20.0, 50.0);
    std::vector<Vec2> holes;
    for (const double dx : {-80.0, 80.0}) {
        holes.push_back({dx, -420.0});
        holes.push_back({dx, 420.0});
    }
    for (const double dz : {-420.0, -210.0, 0.0, 210.0, 420.0}) {
        holes.push_back({-240.0, dz});
        holes.push_back({240.0, dz});
    }
    for (int i = 0; i < kCylinders; ++i) {
        const double x = cylX(i);
        for (const double s : {-1.0, 1.0}) {
            if (inQ(x - 1.0, s)) continue;
            add("crankcase door", brep::makeBox({540.0, 30.0, 900.0}, {x, s * 1185.0, 2200.0}), kEngineDark);
            for (const double z : {1900.0, 2500.0}) add("door handle", brep::makeBox({160.0, 40.0, 30.0}, {x, s * 1220.0, z}), kChrome);
            const brep::Body b = s < 0.0 ? headMinusY(doorBolt) : headPlusY(doorBolt);
            for (const Vec2& p : holes) add("door bolt", b.translated({x + p.x, s * 1200.0, 2200.0 + p.y}), kBlack);
            if (s < 0.0) {
                add("crankcase relief valve", cylinderAlongY(130.0, -1320.0, -1200.0, x, 2200.0), kRed);
                add("relief valve cover", cylinderAlongY(90.0, -1360.0, -1320.0, x, 2200.0), kBlack);
            }
        }
    }
    // Tie rods from the bedplate to the top of the cylinder frame.
    const brep::Body rod = brep::makeCylinder(45.0, 5700.0);
    const brep::Body top = nut(90.0);
    for (int j = 0; j <= kCylinders; ++j) {
        for (const double s : {-1.0, 1.0}) {
            const double g = girderX(j), y = s * 760.0;
            if (inQ(g, y)) continue;
            add("tie rod", rod.translated({g, y, 100.0}), kSteel);
            add("tie rod nut", top.translated({g, y, 5600.0}), kBlack);
        }
    }
}

// ---- the cylinder frame, liners, jackets, covers, exhaust valves

void cylinders() {
    std::printf("cylinder frame and cylinders\n");
    const char* n = "cylinder frame";
    const double x0 = -520.0, x1 = (6820.0 + kShift), xm = 0.5 * (x0 + x1), lx = x1 - x0;
    brep::Body cf = brep::makeBox({lx, 1640.0, 1200.0}, {xm, 0.0, 5000.0});
    cf = step(n, "cylinder bores", cf, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < kCylinders; ++i) y = y - brep::makeCylinder(310.0, 1300.0).translated({cylX(i), 0.0, 4350.0});
        return y;
    });
    cf = step(n, "scavenge air space", cf, [&](const brep::Body& x) { return x - brep::makeBox({lx - 160.0, 1400.0, 400.0}, {xm, 0.0, 5100.0}); });
    cf = step(n, "air ports", cf, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < kCylinders; ++i) y = y - brep::makeBox({600.0, 200.0, 300.0}, {cylX(i), 760.0, 5100.0});
        return y;
    });
    cf = step(n, "tie rod holes", cf, [](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= kCylinders; ++j) {
            for (const double s : {-1.0, 1.0}) y = y - brep::makeCylinder(50.0, 1300.0).translated({girderX(j), s * 760.0, 4350.0});
        }
        return y;
    });
    cf = step(n, "quarter cut away", cf, [](const brep::Body& x) { return cutQ(x); });
    add("cylinder frame", cf, kEngine);

    // The liner, made in place for cylinder 1.
    brep::Body liner = brep::revolve({{250.0, 4500.0}, {290.0, 4500.0}, {290.0, 5600.0}, {300.0, 5600.0}, {300.0, 6050.0}, {380.0, 6050.0}, {380.0, 6200.0}, {250.0, 6200.0}});
    liner = step("cylinder liner", "scavenge ports", liner, [](const brep::Body& x) {
        brep::Body y = x;
        const brep::Body port = brep::makeBox({110.0, 50.0, 150.0}).rotated(kUp, radians(20.0)).translated({270.0, 0.0, 5075.0});
        for (int k = 0; k < 16; ++k) y = y - port.rotated(kUp, radians(22.5 * k));
        return y;
    });
    // The cover, made in place for cylinder 1.
    const char* c = "cylinder cover";
    brep::Body cover = brep::makeCylinder(490.0, 330.0).translated({0.0, 0.0, 6200.0});
    cover = step(c, "chamfer the top", cover, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 490.0, 6530.0), 20.0); });
    cover = step(c, "exhaust valve bore", cover, [](const brep::Body& x) { return x - brep::makeCylinder(150.0, 400.0).translated({0.0, 0.0, 6150.0}); });
    cover = step(c, "three fuel valve bores", cover, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double a : {0.0, 120.0, 240.0}) {
            const Vec2 q = polar2(340.0, a);
            y = y - brep::makeCylinder(32.0, 400.0).translated({q.x, q.y, 6150.0});
        }
        return y;
    });
    cover = step(c, "starting valve bore", cover, [](const brep::Body& x) {
        const Vec2 q = polar2(330.0, 300.0);
        return x - brep::makeCylinder(46.0, 400.0).translated({q.x, q.y, 6150.0});
    });
    cover = step(c, "indicator cock bore", cover, [](const brep::Body& x) {
        const Vec2 q = polar2(380.0, 60.0);
        return x - brep::makeCylinder(20.0, 400.0).translated({q.x, q.y, 6150.0});
    });
    cover = step(c, "eight stud holes", cover, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) {
            const Vec2 q = polar2(430.0, 22.5 + 45.0 * k);
            y = y - brep::makeCylinder(34.0, 400.0).translated({q.x, q.y, 6150.0});
        }
        return y;
    });
    // The exhaust valve housing, made in place for cylinder 1.
    const char* h = "exhaust valve housing";
    brep::Body housing = brep::makeBox({440.0, 440.0, 570.0}, {0.0, 0.0, 6815.0});
    housing = step(h, "round the corners R50", housing, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 50.0); });
    housing = step(h, "outlet stub", housing, [](const brep::Body& x) { return x | cylinderAlongY(160.0, 0.0, 470.0, 0.0, 6900.0); });
    housing = step(h, "spindle bore", housing, [](const brep::Body& x) { return x - brep::makeCylinder(70.0, 700.0).translated({0.0, 0.0, 6500.0}); });
    housing = step(h, "gas channel", housing, [](const brep::Body& x) { return x - cylinderAlongY(120.0, 80.0, 480.0, 0.0, 6900.0); });

    const brep::Body linerCut = step("cylinder liner", "quarter cut away", liner, [](const brep::Body& x) { return cutQ(x); });
    const brep::Body coverCut = step(c, "quarter cut away", cover, [](const brep::Body& x) { return cutQ(x); });
    const brep::Body housingCut = step(h, "quarter cut away", housing, [](const brep::Body& x) { return cutQ(x); });

    const brep::Body jacket = tubeZ(300.0, 395.0, 5600.0, 6050.0);
    const brep::Body stuffing = tubeZ(112.0, 300.0, 4415.0, 4495.0);
    const brep::Body stud = brep::makeCylinder(30.0, 1050.0).translated({0.0, 0.0, 5550.0});
    const brep::Body studNut = nut(60.0);
    const brep::Body valve = brep::revolve({{0.0, 6480.0}, {140.0, 6480.0}, {140.0, 6500.0}, {40.0, 6540.0}, {40.0, 7350.0}, {0.0, 7350.0}});
    const brep::Body actuator = brep::makeCylinder(190.0, 300.0).translated({0.0, 0.0, 7100.0});
    const brep::Body airSpring = brep::makeCylinder(120.0, 80.0).translated({0.0, 0.0, 7400.0});
    const brep::Body fuelValve = brep::makeCylinder(32.0, 200.0).translated({0.0, 0.0, 6500.0});
    const brep::Body fuelValveTop = brep::makeCylinder(45.0, 40.0).translated({0.0, 0.0, 6700.0});
    const brep::Body startValve = brep::makeCylinder(46.0, 180.0).translated({0.0, 0.0, 6500.0});
    const brep::Body indicator = brep::makeCylinder(20.0, 150.0).translated({0.0, 0.0, 6500.0});
    const brep::Body quill = cylinderAlongX(12.0, 395.0, 470.0, 0.0, 5850.0);
    for (int i = 0; i < kCylinders; ++i) {
        const double x = cylX(i);
        const bool first = i == 0;
        const auto at = [&](const brep::Body& b) { return b.translated({x, 0.0, 0.0}); };
        const auto opened = [&](const brep::Body& b) { return first ? cutQ(at(b)) : at(b); };
        add("cylinder liner", at(first ? linerCut : liner), kSteel);
        add("cooling jacket", opened(jacket), kEngineDark);
        add("stuffing box", opened(stuffing), kBronze);
        add("cylinder cover", at(first ? coverCut : cover), kEngineDark);
        for (int k = 0; k < 8; ++k) {
            const Vec2 q = polar2(430.0, 22.5 + 45.0 * k);
            if (inQ(x + q.x, q.y)) continue;
            add("cover stud", stud.translated({x + q.x, q.y, 0.0}), kSteel);
            add("cover nut", studNut.translated({x + q.x, q.y, 6530.0}), kBlack);
        }
        add("exhaust valve housing", at(first ? housingCut : housing), kEngineDark);
        add("exhaust valve spindle", at(valve), kNickel);
        add("exhaust valve actuator", opened(actuator), kSteel);
        add("air spring cover", opened(airSpring), kBlack);
        for (const double a : {0.0, 120.0, 240.0}) {
            const Vec2 q = polar2(340.0, a);
            if (inQ(x + q.x, q.y)) continue;
            add("fuel valve", fuelValve.translated({x + q.x, q.y, 0.0}), kChrome);
            add("fuel valve top", fuelValveTop.translated({x + q.x, q.y, 0.0}), kBlack);
        }
        const Vec2 sv = polar2(330.0, 300.0), ic = polar2(380.0, 60.0);
        add("starting valve", startValve.translated({x + sv.x, sv.y, 0.0}), kRed);
        add("indicator cock", indicator.translated({x + ic.x, ic.y, 0.0}), kChrome);
        for (int k = 0; k < 6; ++k) {
            const double a = 30.0 + 60.0 * k;
            if (inQ(x + std::cos(radians(a)), std::sin(radians(a)))) continue;
            add("lubricator quill", quill.rotated(kUp, radians(a)).translated({x, 0.0, 0.0}), kCopper);
        }
        add("cooling water outlet", cylinderAlongY(30.0, 380.0, 650.0, x, 5950.0), kBlue);
        add("cylinder lubricator", brep::makeBox({150.0, 120.0, 200.0}, {x + 450.0, 550.0, 5700.0}), kOil);
        // Exhaust pipe to the receiver, with a bellows.
        add("exhaust pipe", cylinderAlongY(165.0, 470.0, 1000.0, x, 6900.0), kHot);
        for (int b = 0; b < 5; ++b) {
            const double y = 600.0 + 22.0 * b;
            add("exhaust bellows ring", cylinderAlongY(195.0, y, y + 12.0, x, 6900.0), kSteel);
        }
    }
}

// ---- the camshaft, fuel and exhaust valve pumps, their pipes

const double kCamY = -1350.0, kCamZ = 3300.0;

void camshaft() {
    std::printf("camshaft and pumps\n");
    add("camshaft", cylinderAlongX(110.0, 20.0, (7350.0 + kShift), kCamY, kCamZ), kForged);
    const brep::Body pedestal = brep::makeBox({80.0, 380.0, 260.0}, {0.0, -1360.0, kCamZ}) - cylinderAlongX(112.0, -50.0, 50.0, kCamY, kCamZ);
    for (int i = 0; i <= kCylinders; ++i) {
        const double x = i == 0 ? 60.0 : cylX(i) - 150.0;
        add("camshaft bearing", pedestal.translated({x, 0.0, 0.0}), kEngineDark);
        add("camshaft bearing shell", tubeX(110.0, 112.0, x - 40.0, x + 40.0).translated({0.0, kCamY, kCamZ}), kBronze);
    }
    const brep::Body pumpBolt = screw(16.0, 40.0);
    for (int i = 0; i < kCylinders; ++i) {
        const double x = cylX(i);
        const double lift = radians(crankAngle(i) + 90.0);
        for (const auto& [dx, kind, w] : {std::tuple{150.0, "fuel", 220.0}, std::tuple{500.0, "exhaust valve", 180.0}}) {
            const std::string pump = std::string(kind) + " pump";
            const double xp = x + dx;
            add(std::string(kind) + " cam", cylinderAlongX(200.0, xp - 45.0, xp + 45.0, kCamY + 40.0 * std::sin(lift), kCamZ + 40.0 * std::cos(lift)), kChrome);
            add(std::string(kind) + " cam roller", cylinderAlongX(60.0, xp - 35.0, xp + 35.0, kCamY, kCamZ + 300.0), kSteel);
            add(std::string(kind) + " roller guide", brep::makeBox({160.0, 160.0, 260.0}, {xp, kCamY, kCamZ + 490.0}), kEngineDark);
            add(pump, brep::makeBox({w, w, 400.0}, {xp, kCamY, kCamZ + 820.0}), kEngineDark);
            add(pump + " top", brep::makeCylinder(0.36 * w, 80.0).translated({xp, kCamY, kCamZ + 1020.0}), kBlack);
            for (const double s : {-1.0, 1.0}) {
                for (const double t : {-1.0, 1.0}) {
                    add(pump + " bolt", pumpBolt.translated({xp + s * (0.5 * w - 18.0), kCamY + t * (0.5 * w - 18.0), kCamZ + 1020.0}), kBlack);
                }
            }
        }
        // The high pressure fuel pipe up to the cover; the hydraulic pipe up
        // to the exhaust valve's actuator.
        const double top = kCamZ + 1100.0;
        const brep::Path fuel = brep::Path({x + 150.0, kCamY, top}, kUp).line(6400.0 - top - 150.0).arc(150.0, kPi / 2.0, kY).line(744.0);
        add("high pressure fuel pipe", brep::sweepCircle(14.0, fuel), kRed);
        const brep::Path oil = brep::Path({x + 500.0, kCamY, top}, kUp)
                                   .line(7250.0 - top - 150.0)
                                   .arc(150.0, kPi / 2.0, kY)
                                   .line(1050.0)
                                   .arc(150.0, kPi / 2.0, {-1.0, 0.0, 0.0})
                                   .line(160.0);
        add("exhaust valve oil pipe", brep::sweepCircle(16.0, oil), kOil);
        // Starting air: a branch from the manifold down to the valve.
        const Vec2 sv = polar2(330.0, 300.0);
        const brep::Path air = brep::Path({x + sv.x, -710.0, 6750.0}, kY).line((sv.y - 60.0) + 710.0).arc(60.0, kPi / 2.0, {0.0, 0.0, -1.0}).line(5.0);
        add("starting air branch", brep::sweepCircle(22.0, air), kBlue);
        add("manifold post", brep::makeCylinder(30.0, 6660.0 - 5600.0).translated({x + 250.0, -800.0, 5600.0}), kSteel);
    }
    add("cooling water main", cylinderAlongX(60.0, -400.0, cylX(kCylinders - 1) + 400.0, 700.0, 5950.0), kBlue);
    add("starting air manifold", cylinderAlongX(90.0, 0.0, (6700.0 + kShift), -800.0, 6750.0), kBlue);
}

// ---- the chain drive and the turning gear at the aft end

void chainDrive() {
    std::printf("chain drive and turning gear\n");
    const Vec2 a{0.0, kZc}, b{kCamY, kCamZ};
    const double r = 500.0;
    const Vec2 ab{b.x - a.x, b.y - a.y};
    const double dist = std::hypot(ab.x, ab.y);
    const Vec2 d{ab.x / dist, ab.y / dist}, nrm{-d.y, d.x};
    const double length = 2.0 * dist + 2.0 * kPi * r;
    // Where the chain's pitch line is, s along it: up one side, round the
    // camshaft sprocket, down the other side, round the crankshaft sprocket.
    const auto chainAt = [&](double s) -> Vec2 {
        s = std::fmod(std::fmod(s, length) + length, length);
        if (s < dist) return {a.x + nrm.x * r + d.x * s, a.y + nrm.y * r + d.y * s};
        s -= dist;
        if (s < kPi * r) {
            const double t = s / r;
            return {b.x + r * (nrm.x * std::cos(t) + d.x * std::sin(t)), b.y + r * (nrm.y * std::cos(t) + d.y * std::sin(t))};
        }
        s -= kPi * r;
        if (s < dist) return {b.x - nrm.x * r - d.x * s, b.y - nrm.y * r - d.y * s};
        s -= dist;
        const double t = s / r;
        return {a.x - r * (nrm.x * std::cos(t) + d.x * std::sin(t)), a.y - r * (nrm.y * std::cos(t) + d.y * std::sin(t))};
    };
    const int links = static_cast<int>(std::lround(length / 90.0));
    const double pitch = length / links;
    const int teeth = static_cast<int>(std::lround(2.0 * kPi * r / pitch));
    for (const double xs : {(7165.0 + kShift), (7255.0 + kShift)}) {
        // The sprockets: roller seats cut round a ring.
        for (const auto& [c, bore, name] : {std::tuple{a, 300.0, "crankshaft sprocket"}, std::tuple{b, 110.0, "camshaft sprocket"}}) {
            brep::Body s = tubeX(bore, 540.0, xs - 25.0, xs + 25.0);
            s = step(name, "roller seats", s, [&](const brep::Body& x) {
                brep::Body y = x;
                for (int k = 0; k < teeth; ++k) {
                    const Vec2 q = polar2(r, 360.0 * k / teeth);
                    y = y - cylinderAlongX(27.0, xs - 30.0, xs + 30.0, q.x, q.y);
                }
                return y;
            });
            add(name, s.translated({0.0, c.x, c.y}), kSteel);
        }
        // The chain: plates, pins and rollers.
        for (int k = 0; k < links; ++k) {
            const Vec2 p = chainAt(k * pitch), q = chainAt((k + 1) * pitch);
            const double angle = std::atan2(q.y - p.y, q.x - p.x), chord = std::hypot(q.x - p.x, q.y - p.y);
            const double off = k % 2 == 0 ? 30.0 : 42.0;
            const brep::Body plate = alongX(hull({{{-0.5 * chord, 0.0}, 35.0}, {{0.5 * chord, 0.0}, 35.0}}, 24), -4.0, 4.0).rotated(kX, angle);
            for (const double s : {-1.0, 1.0}) {
                add(k % 2 == 0 ? "chain inner plate" : "chain outer plate", plate.translated({xs + s * off, 0.5 * (p.x + q.x), 0.5 * (p.y + q.y)}), kBlack);
            }
            add("chain pin", cylinderAlongX(14.0, xs - 50.0, xs + 50.0, p.x, p.y), kChrome);
            add("chain roller", cylinderAlongX(25.0, xs - 25.0, xs + 25.0, p.x, p.y), kSteel);
        }
    }
    // Guide rails along the straight runs, the chain case's back plate.
    for (const double side : {1.0, -1.0}) {
        const double off = r + 60.0, run = dist - 800.0;
        const Vec2 mid{a.x + side * nrm.x * off + d.x * (400.0 + 0.5 * run), a.y + side * nrm.y * off + d.y * (400.0 + 0.5 * run)};
        add("chain guide rail", brep::makeBox({160.0, run, 40.0}).rotated(kX, std::atan2(d.y, d.x)).translated({(7210.0 + kShift), mid.x, mid.y}), kBronze);
    }
    add("chain case back plate", alongX(hull({{a, 620.0}, {b, 620.0}}), (7320.0 + kShift), (7340.0 + kShift)), kEngine);

    // The turning wheel on the crankshaft's flange; the turning gear's
    // pinion and motor below it.
    const char* n = "turning wheel";
    brep::Body w = brep::extrude(gm::gearOutline(160, 12.5, false), 160.0);
    w = step(n, "bore", w, [](const brep::Body& x) { return x - brep::makeCylinder(300.0, 200.0).translated({0.0, 0.0, -20.0}); });
    w = step(n, "lightening holes", w, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) {
            const Vec2 q = polar2(640.0, 22.5 + 45.0 * k);
            y = y - brep::makeCylinder(170.0, 200.0).translated({q.x, q.y, -20.0});
        }
        return y;
    });
    add("turning wheel", toX(w).translated({(7480.0 + kShift), 0.0, kZc}), kSteel);
    const brep::Body wb = toX(screw(30.0, 70.0));
    for (int k = 0; k < 12; ++k) {
        const Vec2 q = polar2(380.0, 15.0 + 30.0 * k);
        add("turning wheel bolt", wb.translated({(7640.0 + kShift), q.x, kZc + q.y}), kBlack);
    }
    const double centre = 0.5 * 12.5 * (160 + 17);
    const Vec2 pin{-centre * std::cos(radians(20.0)), kZc - centre * std::sin(radians(20.0))};
    add("turning gear pinion", toX(gm::spurGear("turning gear pinion", 17, 12.5, 160.0, 40.0)).translated({(7480.0 + kShift), pin.x, pin.y}), kSteel);
    gearMotor("turning gear", 1.0, {(7520.0 + kShift), pin.x, pin.y}, {-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0});
}

// ---- receivers, turbochargers, air coolers, auxiliary blowers

const double kScavY = 1400.0, kScavZ = 5000.0, kExhY = 1450.0, kExhZ = 6900.0, kTurboY = 2900.0, kTurboZ = 6900.0;
const double kTurboX[3] = {1300.0, 4900.0, 8500.0};

void receivers() {
    std::printf("scavenge air and exhaust receivers\n");
    add("scavenge air receiver", tubeX(480.0, 500.0, -520.0, (6820.0 + kShift)).translated({0.0, kScavY, kScavZ}), kEngine);
    for (const double x : {-540.0, (6820.0 + kShift)}) add("scavenge receiver end cover", cylinderAlongX(500.0, x, x + 20.0, kScavY, kScavZ), kEngine);
    const brep::Body coverBolt = headPlusY(screw(16.0, 40.0));
    for (int i = 0; i < kCylinders; ++i) {
        const double x = cylX(i);
        add("scavenge air box", brep::makeBox({600.0, 160.0, 400.0}, {x, 880.0, 5100.0}), kEngine);
        bool byDuct = false;  // the air coolers' outlets come in here
        for (const double t : kTurboX) byDuct = byDuct || std::abs(x - (t - 200.0)) < 450.0;
        if (byDuct) continue;
        add("receiver inspection cover", cylinderAlongY(170.0, 1880.0, 1930.0, x, kScavZ), kEngineDark);
        for (int k = 0; k < 8; ++k) {
            const Vec2 q = polar2(140.0, 22.5 + 45.0 * k);
            add("inspection cover bolt", coverBolt.translated({x + q.x, 1930.0, kScavZ + q.y}), kBlack);
        }
    }
    // The exhaust receiver in one section per cylinder, bolted together, on
    // brackets.
    for (int j = 0; j < kCylinders; ++j) {
        const double a = j == 0 ? -520.0 : girderX(j) + 20.0, b = j + 1 == kCylinders ? (6820.0 + kShift) : girderX(j + 1) - 20.0;
        add("exhaust receiver section", tubeX(540.0, 560.0, a, b).translated({0.0, kExhY, kExhZ}), kLagging);
        if (j > 0) add("exhaust receiver flange", tubeX(555.0, 640.0, a - 20.0, a).translated({0.0, kExhY, kExhZ}), kSteel);
        if (j + 1 < kCylinders) {
            add("exhaust receiver flange", tubeX(555.0, 640.0, b, b + 20.0).translated({0.0, kExhY, kExhZ}), kSteel);
            ringBolts("exhaust receiver bolt", b, kExhY, kExhZ, 600.0, 28, true, 20.0, 40.0);
        }
        add("exhaust receiver bracket", brep::makeBox({120.0, 600.0, 860.0}, {cylX(j) + 300.0, 1450.0, 5920.0}), kEngineDark);
    }
    for (const double x : {-540.0, (6820.0 + kShift)}) add("exhaust receiver end cover", cylinderAlongX(560.0, x, x + 20.0, kExhY, kExhZ), kLagging);
}

std::size_t turboBlades = 0;

// A turbocharger with its axis along x at (xc, kTurboY, kTurboZ), the
// compressor forwards, opened at the quarter away from the engine and up.
void turbocharger(int number, double xc) {
    std::printf("turbocharger %d\n", number);
    const std::string t = "turbocharger " + std::to_string(number) + " ";
    const auto put = [&](const brep::Body& b) { return b.translated({xc, kTurboY, kTurboZ}); };
    const brep::Body quarter = brep::makeBox({4000.0, 2000.0, 2000.0}, {-400.0, 1000.0, 1000.0});
    const auto open = [&](const brep::Body& b) { return put(b - quarter); };
    const auto skipOpen = [&](double y, double z) { return y > kTurboY && z > kTurboZ; };

    // Intake silencer.
    add(t + "silencer drum", open(tubeX(600.0, 640.0, -1450.0, -1050.0)), kTurbo);
    add(t + "silencer front plate", open(cylinderAlongX(640.0, -1480.0, -1450.0, 0.0, 0.0)), kTurbo);
    for (int k = 0; k < 6; ++k) {
        const double x = -1420.0 + 60.0 * k;
        add(t + "silencer baffle", open(tubeX(360.0, 600.0, x, x + 12.0)), kSteel);
    }
    // Compressor: casing, scroll, impeller with main and splitter blades,
    // vaned diffuser.
    add(t + "compressor casing", open(sheet({{-1050.0, 360.0}, {-900.0, 345.0}, {-780.0, 340.0}, {-700.0, 430.0}, {-645.0, 545.0}}, 15.0)), kTurbo);
    add(t + "compressor scroll", open(toX(brep::makeTorus(640.0, 160.0)).translated({-690.0, 0.0, 0.0})), kTurbo);
    add(t + "diffuser front wall", open(tubeX(320.0, 500.0, -660.0, -645.0)), kTurbo);
    add(t + "diffuser back wall", open(tubeX(320.0, 500.0, -610.0, -595.0)), kTurbo);
    add(t + "compressor impeller",
        put(revolveX({{-900.0, 0.0}, {-900.0, 70.0}, {-820.0, 90.0}, {-720.0, 170.0}, {-660.0, 280.0}, {-640.0, 300.0}, {-625.0, 300.0}, {-625.0, 0.0}})),
        kTitanium);
    const brep::Body mainBlade = lofted({80.0, 260.0, 25.0, 0.06, 8.0, -770.0, 0.0}, {290.0, 60.0, 60.0, 0.06, 4.0, -655.0, 0.0}, 4);
    const brep::Body splitter = lofted({150.0, 130.0, 35.0, 0.06, 6.0, -710.0, 0.0}, {290.0, 55.0, 60.0, 0.06, 4.0, -655.0, 0.0}, 3);
    for (int k = 0; k < 13; ++k) {
        add(t + "impeller blade", put(turnX(mainBlade, 360.0 * k / 13.0)), kTitanium);
        add(t + "splitter blade", put(turnX(splitter, 360.0 * (k + 0.5) / 13.0)), kTitanium);
        turboBlades += 2;
    }
    const brep::Body diffuserVane = lofted({322.0, 30.0, 0.0, 0.0, 8.0, -627.0, 0.0}, {470.0, 30.0, 0.0, 0.0, 10.0, -627.0, 100.0}, 3);
    for (int k = 0; k < 19; ++k) {
        add(t + "diffuser vane", put(turnX(diffuserVane, 360.0 * k / 19.0)), kTurbo);
        ++turboBlades;
    }
    // Bearing housing, shaft, oil pipes, pedestal.
    add(t + "bearing housing", open(tubeX(150.0, 300.0, -595.0, -130.0)), kTurbo);
    add(t + "bearing housing flange", open(tubeX(150.0, 380.0, -160.0, -130.0)), kTurbo);
    add(t + "rotor shaft", put(cylinderAlongX(70.0, -920.0, 130.0, 0.0, 0.0)), kChrome);
    add(t + "oil inlet pipe", put(brep::makeCylinder(25.0, 420.0).translated({-400.0, -120.0, 280.0})), kOil);
    add(t + "oil drain pipe", put(brep::makeCylinder(35.0, 520.0).translated({-570.0, -120.0, -800.0})), kOil);
    add(t + "pedestal", put(brep::makeBox({300.0, 500.0, 560.0}, {-370.0, 0.0, -570.0})), kEngineDark);
    // Turbine: nozzle ring, blades in a slotted disk, inlet and outlet casings.
    const brep::Body nozzle = lofted({322.0, 52.0, -45.0, -0.12, 12.0, -30.0, 0.0}, {453.0, 52.0, -40.0, -0.12, 9.0, -30.0, 0.0}, 3);
    for (int k = 0; k < 27; ++k) {
        add(t + "nozzle ring vane", put(turnX(nozzle, 360.0 * k / 27.0)), kNickel);
        ++turboBlades;
    }
    add(t + "nozzle ring inner band", put(tubeX(300.0, 330.0, -60.0, 0.0)), kNickel);
    add(t + "nozzle ring outer band", open(tubeX(445.0, 465.0, -60.0, 0.0)), kNickel);

    const int n = 37;
    const double rp = 340.0, rout = 445.0, pitch = 2.0 * rp * std::sin(kPi / n), rim = rp - 12.5;
    const double c0 = 0.9 * 45.0 / std::cos(radians(30.0)), c1 = 0.9 * 45.0 / std::cos(radians(45.0));
    const brep::Body foil = lofted({rp - 6.0, c0, 30.0, 0.12, 10.0, 0.0, 0.0}, {rout, c1, 45.0, 0.12, 5.0, 0.0, 0.0}, 4);
    double lo = 1e300, hi = -1e300;
    for (const Vec3& p : airfoil(rp, c0, 30.0, 0.12, 10.0)) {
        lo = std::min(lo, p.x);
        hi = std::max(hi, p.x);
    }
    const double x0 = lo - 6.0, x1 = hi + 6.0, lp = x1 - x0;
    const brep::Body root = alongX(dovetail(pitch, rim, rp - 8.0, 0.0), x0, x1) | brep::makeBox({lp, 0.94 * pitch, 12.0}, {0.5 * (x0 + x1), 0.0, rp - 6.0});
    const brep::Body blade = step("turbocharger turbine blade", "dovetail root", foil, [&](const brep::Body& x) { return x | root; });
    const bool joined = blade.faces.size() != foil.faces.size();
    if (!joined) ++looseRoots;
    const double xr = 60.0;
    for (int k = 0; k < n; ++k) {
        add(t + "turbine blade", put(turnX(blade, 360.0 * k / n).translated({xr, 0.0, 0.0})), kNickel);
        if (!joined) add(t + "turbine blade root", put(turnX(root, 360.0 * k / n).translated({xr, 0.0, 0.0})), kNickel);
        ++turboBlades;
    }
    static brep::Body disk;
    if (disk.faces.empty()) {
        const double rb = rim - dovetailDepth(pitch) - 14.0, hw = 0.8 * lp, wt = 0.35 * lp, bore = 70.0;
        disk = toX(brep::revolve({{bore, -0.5 * hw}, {bore + 30.0, -0.5 * hw}, {bore + 30.0, -0.5 * wt}, {rb, -0.5 * wt}, {rb, -0.5 * lp}, {rim, -0.5 * lp},
                                  {rim, 0.5 * lp}, {rb, 0.5 * lp}, {rb, 0.5 * wt}, {bore + 30.0, 0.5 * wt}, {bore + 30.0, 0.5 * hw}, {bore, 0.5 * hw}}))
                   .translated({0.5 * (x0 + x1), 0.0, 0.0});
        const brep::Body slot = alongX(dovetail(pitch, rim, rp + 10.0, 0.4), x0 - 10.0, x1 + 10.0);
        disk = step("turbocharger turbine disk", "dovetail slots", disk, [&](const brep::Body& x) {
            brep::Body y = x;
            for (int k = 0; k < n; ++k) y = y - turnX(slot, 360.0 * k / n);
            return y;
        });
    }
    add(t + "turbine disk", put(disk.translated({xr, 0.0, 0.0})), kNickel);
    add(t + "turbine inlet casing", open(revolveX({{-130.0, 470.0}, {-130.0, 720.0}, {-10.0, 720.0}, {-10.0, 700.0}, {-110.0, 700.0}, {-110.0, 470.0}})), kHot);
    add(t + "turbine casing flange", open(tubeX(700.0, 780.0, -10.0, 5.0)), kHot);
    add(t + "gas outlet flange", open(tubeX(705.0, 780.0, 5.0, 20.0)), kHot);
    add(t + "gas outlet casing", open(sheet({{20.0, 720.0}, {250.0, 770.0}, {600.0, 770.0}}, 15.0)), kHot);
    add(t + "gas outlet end wall", open(cylinderAlongX(770.0, 600.0, 620.0, 0.0, 0.0)), kHot);
    add(t + "exhaust uptake", open(brep::makeCylinder(380.0, 900.0).translated({330.0, 0.0, 700.0})), kLagging);
    add(t + "uptake flange", open(tubeZ(380.0, 460.0, 1580.0, 1600.0).translated({330.0, 0.0, 0.0})), kSteel);
    ringBolts(t + "silencer bolt", xc - 1050.0, kTurboY, kTurboZ, 620.0, 32, true, 16.0, 30.0, skipOpen);
    ringBolts(t + "casing bolt", xc - 130.0, kTurboY, kTurboZ, 680.0, 36, true, 16.0, 30.0, skipOpen);
    ringBolts(t + "outlet bolt", xc + 20.0, kTurboY, kTurboZ, 745.0, 36, false, 16.0, 30.0, skipOpen);
    // The gas inlet from the exhaust receiver.
    add(t + "gas inlet duct", cylinderAlongY(280.0, 1950.0, kTurboY - 460.0, xc - 55.0, kTurboZ), kLagging);
}

std::size_t finCount = 0;

void airCooler(int number, double xc) {
    std::printf("air cooler %d\n", number);
    const std::string t = "air cooler " + std::to_string(number) + " ";
    const double x0 = xc - 200.0, y0 = kTurboY - 400.0, y1 = kTurboY + 400.0, z0 = 4500.0, z1 = 6050.0;
    // The casing, open towards +y to show the fin pack.
    const brep::Body casing = brep::makeBox({1200.0, y1 - y0, z1 - z0}, {x0, 0.5 * (y0 + y1), 0.5 * (z0 + z1)}) -
                              brep::makeBox({1140.0, y1 - y0, z1 - z0 - 60.0}, {x0, 0.5 * (y0 + y1) + 30.0, 0.5 * (z0 + z1)});
    add(t + "casing", casing, kBlue);
    std::vector<std::vector<Vec2>> holes;
    std::vector<Vec2> centres;
    for (int iy = 0; iy < 8; ++iy) {
        for (int iz = 0; iz < 12; ++iz) {
            const Vec2 c{y0 + 85.0 + 90.0 * iy, 4620.0 + 120.0 * iz};
            centres.push_back(c);
            std::vector<Vec2> h = gm::regular(12, 12.5);
            for (Vec2& p : h) p = {p.x + c.x, p.y + c.y};
            holes.push_back(h);
        }
    }
    const brep::Body fin = alongX(rectangle(y0 + 40.0, 4560.0, y1 - 20.0, 6010.0), 0.0, 2.0, holes);
    for (int k = 0; k < 88; ++k) {
        add(t + "fin", fin.translated({x0 - 545.0 + 12.5 * k, 0.0, 0.0}), kCopper);
        ++finCount;
    }
    const brep::Body tube = alongX(gm::regular(12, 12.5), x0 - 600.0, x0 + 600.0);
    for (const Vec2& c : centres) add(t + "tube", tube.translated({0.0, c.x, c.y}), kCopper);
    for (const double s : {-1.0, 1.0}) {
        const double xh = x0 + s * 660.0;
        add(t + "water header", brep::makeBox({120.0, 700.0, 1450.0}, {xh, kTurboY, 5280.0}), kBlue);
        add(t + "water pipe", cylinderAlongY(80.0, y1 - 50.0, y1 + 250.0, xh, s < 0.0 ? 4700.0 : 5850.0), kBlue);
    }
    add(t + "outlet duct", cylinderAlongY(250.0, 1880.0, y0, x0, kScavZ), kEngine);
    add(t + "compressor outlet duct", brep::makeCylinder(150.0, 230.0).translated({xc - 690.0, kTurboY, 6040.0}), kTurbo);
    add(t + "water mist catcher", brep::makeBox({1200.0, 800.0, 200.0}, {x0, kTurboY, 4380.0}), kEngineDark);
}

void blowers() {
    std::printf("auxiliary blowers\n");
    add("auxiliary blower housing", cylinderAlongX(420.0, -820.0, -540.0, kScavY, kScavZ), kEngineDark);
    add("auxiliary blower housing", cylinderAlongX(420.0, (6840.0 + kShift), (7120.0 + kShift), kScavY, kScavZ), kEngineDark);
    gearMotor("front auxiliary blower", 1.5, {-830.0, kScavY, kScavZ}, {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
    gearMotor("aft auxiliary blower", 1.5, {(7130.0 + kShift), kScavY, kScavZ}, {-1.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
}

// ---- platforms, railings, ladders

std::size_t gratingCount = 0;

// A grating panel x0..x1 by y0..y1, its top at z: bearing bars 5 x 30 on
// edge every 40 along x, cross bars 5 x 5 across them every 100, a frame
// of flat bar round it. Each bar is a part, as the welded bars are.
void grating(double x0, double x1, double y0, double y1, double z) {
    const double ly = y1 - y0, lx = x1 - x0;
    for (const double x : {x0 + 2.5, x1 - 2.5}) add("grating frame bar", brep::makeBox({5.0, ly, 30.0}, {x, 0.5 * (y0 + y1), z - 15.0}), kGrating);
    for (const double y : {y0 + 2.5, y1 - 2.5}) add("grating frame bar", brep::makeBox({lx - 10.0, 5.0, 30.0}, {0.5 * (x0 + x1), y, z - 15.0}), kGrating);
    const brep::Body bearing = brep::makeBox({5.0, ly - 10.0, 30.0});
    for (double x = x0 + 40.0; x < x1 - 20.0; x += 40.0) add("grating bearing bar", bearing.translated({x, 0.5 * (y0 + y1), z - 15.0}), kGrating);
    const brep::Body cross = brep::makeBox({lx - 10.0, 5.0, 5.0});
    for (double y = y0 + 100.0; y < y1 - 50.0; y += 100.0) add("grating cross bar", cross.translated({0.5 * (x0 + x1), y, z - 2.5}), kGrating);
    ++gratingCount;
}

void railing(double x0, double x1, double y, double z) {
    for (double x = x0; x <= x1 + 1.0; x += 900.0) add("railing stanchion", brep::makeCylinder(20.0, 1060.0).translated({x, y, z}), kYellow);
    add("hand rail", cylinderAlongX(24.0, x0 - 30.0, x1 + 30.0, y, z + 1060.0), kYellow);
    add("knee rail", cylinderAlongX(16.0, x0, x1, y, z + 550.0), kYellow);
    add("toe board", brep::makeBox({x1 - x0, 8.0, 100.0}, {0.5 * (x0 + x1), y, z + 50.0}), kYellow);
}

void ladder(double x, double y, double z0, double z1) {
    for (const double s : {-1.0, 1.0}) add("ladder stringer", brep::makeBox({15.0, 70.0, z1 - z0 + 900.0}, {x + s * 230.0, y, 0.5 * (z0 + z1 + 900.0)}), kYellow);
    for (double z = z0 + 300.0; z < z1 + 1.0; z += 300.0) add("ladder rung", cylinderAlongX(13.0, x - 225.0, x + 225.0, y, z), kSteel);
}

void platforms() {
    std::printf("platforms\n");
    for (const double z : {3200.0, 4900.0, 6450.0}) {
        for (int k = 0; k < kCylinders - 1; ++k) grating(900.0 * k, 900.0 * (k + 1), -2700.0, -1700.0, z);
        const double inner = z > 4400.0 ? -820.0 : -1170.0;
        for (int k = 0; k < kCylinders; ++k) {
            const double x = std::clamp(900.0 * k, 30.0, (6270.0 + kShift));
            add("platform bracket", brep::makeBox({60.0, 2700.0 + inner, 90.0}, {x, 0.5 * (inner - 2700.0), z - 75.0}), kEngineDark);
        }
        railing(0.0, (6300.0 + kShift), -2680.0, z);
    }
    for (int k = 0; k < kCylinders; ++k) grating(girderX(k), girderX(k + 1), 1200.0, 2350.0, 3900.0);
    for (int j = 0; j <= kCylinders; ++j) {
        add("platform bracket", brep::makeBox({60.0, 1180.0, 90.0}, {std::clamp(girderX(j), -420.0, (6720.0 + kShift)), 1760.0, 3825.0}), kEngineDark);
    }
    railing(-450.0, (6750.0 + kShift), 2330.0, 3900.0);
    ladder((6550.0 + kShift), -2450.0, 0.0, 3200.0);
    ladder((6550.0 + kShift), -1950.0, 3200.0, 4900.0);
    ladder((6550.0 + kShift), -2450.0, 4900.0, 6450.0);
    ladder(-800.0, 1800.0, 0.0, 3900.0);
}

// ---- showing it

std::vector<Painted> without(const std::vector<Painted>& painted, std::initializer_list<const char*> words) {
    std::vector<Painted> kept;
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool out = false;
        for (const char* w : words) out = out || items[i].name.find(w) != std::string::npos;
        if (!out) kept.push_back(painted[i]);
    }
    return kept;
}
std::size_t countOf(const char* name) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name == name ? 1 : 0;
    return n;
}

const std::initializer_list<const char*> kOverChain{"chain case back plate", "turning wheel", "turning gear"};
const std::initializer_list<const char*> kPlatforms{"grating", "railing", "hand rail", "knee rail", "toe board", "platform bracket", "ladder"};

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kSection{"marine_section.png", {0.0, -400.0, 5500.0}, 4600.0, -38.0, 14.0};
const Look kCrank{"marine_crank.png", {0.0, -400.0, 1600.0}, 5000.0, -40.0, 20.0};
const Look kTop{"marine_top.png", {4950.0, -300.0, 6700.0}, 7000.0, -65.0, 38.0};
const Look kPumps{"marine_pumps.png", {2600.0, -1400.0, 4300.0}, 6500.0, -70.0, 18.0};
const Look kChain{"marine_chain.png", {(7300.0 + kShift), -600.0, 2200.0}, 4300.0, -150.0, 12.0};
const Look kWheel{"marine_turning_gear.png", {11160.0, -500.0, 1300.0}, 3600.0, -150.0, 12.0};
const Look kTurboView{"marine_turbo.png", {1200.0, 2900.0, 6900.0}, 4600.0, 140.0, 32.0};
const Look kCooler{"marine_cooler.png", {4700.0, 3200.0, 5400.0}, 3400.0, 100.0, 12.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创十二缸二冲程船用柴油机 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text,
                  "把 %zu 个零件按装配顺序装上去:机座与主轴承、曲轴、连杆十字头活塞、机架、气缸、凸轮轴与油泵、链传动与盘车、扫气与排气总管、增压器、空冷器与鼓风机、平台",
                  items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    shot(kSection, "★ 高光:前端剖开一角,第 1 缸整列可见:活塞、活塞杆、十字头、连杆、曲拐,每缸停在各自的曲柄角上", 7.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:12 个曲拐每隔 30° 一个,连杆大端剖分出轴承盖;%zu 道主轴承,每道一个轴瓦、一个轴承盖", countOf("main bearing cap"));
    shot(kCrank, text, 6.0, painted);
    std::snprintf(text, sizeof text, "缸盖顶面(平台暂时移去):%zu 个排气阀,%zu 个喷油器,%zu 根缸盖螺栓,起动空气总管和支管", countOf("exhaust valve housing"),
                  countOf("fuel valve"), countOf("cover stud"));
    shot(kTop, text, 6.0, without(painted, kPlatforms));
    std::snprintf(text, sizeof text, "凸轮轴侧(平台暂时移去):%zu 个喷油泵和 %zu 个排气阀液压泵,高压油管一路弯上缸盖", countOf("fuel pump"),
                  countOf("exhaust valve pump"));
    shot(kPumps, text, 6.0, without(painted, kPlatforms));
    std::snprintf(text, sizeof text, "★ 高光:双排滚子链带动凸轮轴(链箱后板和盘车齿轮暂时隐去),共 %zu 片链板、%zu 根销轴",
                  countOf("chain inner plate") + countOf("chain outer plate"), countOf("chain pin"));
    shot(kChain, text, 7.0, without(painted, kOverChain));
    shot(kWheel, "盘车齿轮:160 个渐开线齿,由盘车电机经 17 齿小齿轮带动", 5.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:增压器剖开四分之一:压气机叶轮、扩压器、喷嘴环和插在榫槽里的涡轮叶片,三台共 %zu 片叶片", turboBlades);
    shot(kTurboView, text, 7.0, painted);
    std::snprintf(text, sizeof text, "空冷器打开一面:%zu 片翅片,每片穿 96 根冷却管", finCount);
    shot(kCooler, text, 5.5, painted);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "marine", painted, text);
    film.on = false;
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
        bedplate();
        ++group;
        crankshaft();
        ++group;
        runningGear();
        ++group;
        frameBox();
        ++group;
        cylinders();
        ++group;
        camshaft();
        ++group;
        chainDrive();
        ++group;
        receivers();
        ++group;
        for (int k = 0; k < 3; ++k) turbocharger(k + 1, kTurboX[k]);
        ++group;
        for (int k = 0; k < 3; ++k) airCooler(k + 1, kTurboX[k]);
        blowers();
        ++group;
        platforms();
        std::printf("  %zu turbocharger blades, %zu roots left loose, %zu cooler fins, %zu gratings\n", turboBlades, looseRoots, finCount, gratingCount);

        std::size_t faces = 0;
        double volume = 0.0;
        int invalid = 0;
        for (const Item& it : items) {
            faces += it.body.faces.size();
            const brep::Report report = it.body.validate();
            if (!report.ok()) {
                ++invalid;
                std::printf("  INVALID %s: %s\n", it.name.c_str(), report.problems.front().c_str());
            }
            volume += it.body.massProperties().volume;
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %d invalid, volume %.0f mm3\n", seconds(), items.size(), faces, invalid, volume);

        std::vector<brep::Body> bodies;
        for (const Item& it : items) {
            bodies.push_back(it.body);
            bodies.back().name = it.name;
        }
        if (!picturesOnly) brep::writeStep(bodies, directory + "/marine.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/marine_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/marine.stl");
        std::printf("[%6.1f s] wrote marine.step and marine.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.1 * std::max(box.second.x - box.first.x, 2.0 * (box.second.z - box.first.z));
        const Shadow shadow = castShadow(painted, -10.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("marine.png", middle, across, -40.0, 22.0);
        view("marine_high.png", middle, 1.1 * across, -60.0, 45.0);
        view("marine_exhaust_side.png", middle, across, 130.0, 20.0);
        const std::vector<Painted> uncovered = without(painted, kPlatforms);
        const std::vector<Painted> unchained = without(painted, kOverChain);
        for (const Look* l : {&kSection, &kCrank, &kTop, &kPumps, &kChain, &kWheel, &kTurboView, &kCooler}) {
            const std::vector<Painted>* parts = (l == &kTop || l == &kPumps) ? &uncovered : l == &kChain ? &unchained : nullptr;
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, parts);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 4000.0});
            makeAssemblyFilm(directory, "marine", painted, assemblyOrder(), from, middle, across, 60.0, -80.0, -40.0, 24.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "marine", painted, -10.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

// An original geared turbofan, every part an exact B-Rep solid, its cases,
// cowls and nacelle opened at one quarter while the blades stay whole: a
// spinner and twenty wide-chord fan blades in a slotted disk; a star gearbox
// (sun, five planets on roller bearings, a ring gear) driving the fan; inlet
// guide vanes and a three-stage booster; an intermediate case; an eight-stage
// high pressure compressor with four rows of variable vanes, their levers and
// unison rings; an annular combustor with twenty fuel nozzles; a two-stage
// high pressure turbine; a mid-turbine frame; a four-stage low pressure
// turbine; the turbine exhaust case, plug and nozzle; shafts and five main
// bearings; the fan case, outlet guide vanes and bypass duct; an accessory
// gearbox with its starter-generator and pumps; the nacelle with its inlet,
// fan cowl and a cascade thrust reverser; the pylon and a display stand.
//
//   cad_turbofan <out directory> [--pictures]
//
// Writes turbofan.step, turbofan.stl, pictures and three films: the making
// (turbofan_film.mp4 and its captions), the engine put together, going round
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
const Vec3 kTitanium{0.72, 0.74, 0.78}, kFanBlade{0.60, 0.64, 0.70}, kSteel{0.62, 0.64, 0.68}, kChrome{0.86, 0.87, 0.90},
    kNickel{0.80, 0.66, 0.42}, kHot{0.62, 0.40, 0.26}, kCase{0.46, 0.52, 0.60}, kCaseDark{0.34, 0.38, 0.44},
    kNacelle{0.92, 0.93, 0.95}, kCowl{0.78, 0.82, 0.87}, kSpinner{0.18, 0.20, 0.24}, kBlack{0.13, 0.135, 0.15},
    kStand{0.95, 0.70, 0.10}, kRubber{0.08, 0.08, 0.09}, kCopper{0.80, 0.42, 0.20}, kBlue{0.20, 0.38, 0.70},
    kGreen{0.15, 0.55, 0.30}, kRed{0.80, 0.12, 0.10}, kGear{0.76, 0.64, 0.40}, kPylon{0.70, 0.72, 0.74},
    kComposite{0.24, 0.26, 0.30};

// ---- the making, for the film

Making making{{
                  {"fan blade", "风扇叶片", "十一个翼型截面放样成的扭曲叶身", kFanBlade},
                  {"fan disk", "风扇盘", "一个回转体", kTitanium},
                  {"sun gear", "太阳轮", "渐开线齿形拉伸成的直齿轮", kGear},
                  {"fan drive ring gear", "风扇齿轮箱内齿圈", "一个圆环", kGear},
                  {"HPC stage 5 disk", "高压压气机第 5 级盘", "一个回转体", kTitanium},
                  {"combustor liner", "燃烧室火焰筒", "外环壁", kHot},
                  {"turbine exhaust case", "涡轮后机匣", "一段外环", kCase},
                  {"fan case", "风扇机匣", "一段钢筒", kCase},
                  {"inlet lip", "进气道唇口", "一条空心唇口截面绕轴旋转", kNacelle},
                  {"accessory gearbox housing", "附件齿轮箱壳体", "一个方块", kCaseDark},
              },
              {
                  {"dovetail root", "合并燕尾榫根"},
                  {"twenty dovetail slots", "拉出 20 个燕尾榫槽"},
                  {"balance holes", "钻 24 个减重孔"},
                  {"chamfer every tooth edge", "每条齿棱倒角"},
                  {"bore", "镗孔"},
                  {"chamfer the bore", "孔口倒角"},
                  {"cut the tooth spaces", "逐个切出 98 个齿槽"},
                  {"chamfer the outside", "外圆倒角"},
                  {"quarter cut away", "剖去四分之一"},
                  {"dovetail slots", "拉出 60 个燕尾榫槽"},
                  {"inner wall", "合并内环壁"},
                  {"dome", "合并头部端壁"},
                  {"twenty swirler holes", "开 20 个旋流器孔"},
                  {"dilution slots", "开两排掺混孔"},
                  {"twelve struts", "合并 12 根支板"},
                  {"hub", "合并内毂"},
                  {"flange", "合并安装边"},
                  {"containment ribs", "合并 5 道包容加强筋"},
                  {"flanges", "合并前后安装边"},
                  {"round the corners R25", "四条竖棱倒圆 R25"},
                  {"hollow it out", "抽壳,壁厚 8,向机匣一侧开口"},
                  {"pad holes", "开 5 个附件安装孔"},
              },
              {
                  {"fan blade", ""},
                  {"fan disk", "twenty dovetail slots"},
                  {"fan drive ring gear", "cut the tooth spaces"},
                  {"HPC stage 5 disk", "dovetail slots"},
                  {"combustor liner", "twenty swirler holes"},
                  {"turbine exhaust case", "twelve struts"},
                  {"fan case", "containment ribs"},
                  {"accessory gearbox housing", "hollow it out"},
              }};

// ---- placing: the engine's axis runs along x at y = 0, z = kZc, the fan at
// the front (-x). Parts round it are made on the x axis (z = 0) and raised
// with up(). Angles about the axis are in degrees from +y towards +z; a part
// made at the top (along +z) is turned to an angle a by roll(a - 90).

const double kZc = 1900.0;
brep::Body up(const brep::Body& b) { return b.translated({0.0, 0.0, kZc}); }
brep::Body toX(const brep::Body& b) { return b.rotated(kY, kPi / 2.0); }
brep::Body toMinusX(const brep::Body& b) { return b.rotated(kY, -kPi / 2.0); }
brep::Body roll(const brep::Body& b, double degrees) { return b.rotated(kX, radians(degrees)); }
Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }
bool inQuarter(double degrees) {
    const double a = std::fmod(std::fmod(degrees, 360.0) + 360.0, 360.0);
    return a > 90.0 && a < 180.0;
}

// A ring about the x axis.
brep::Body tube(double r0, double r1, double x0, double x1) {
    return toX(brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, x1 - x0}, {r0, x1 - x0}})).translated({x0, 0.0, 0.0});
}
// A conical ring: radii r0..r1 at x0, s0..s1 at x1.
brep::Body cone(double x0, double r0, double r1, double x1, double s0, double s1) {
    return toX(brep::revolve({{r0, 0.0}, {r1, 0.0}, {s1, x1 - x0}, {s0, x1 - x0}})).translated({x0, 0.0, 0.0});
}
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
// The quarter opened for the view: towards -y, above the axis.
brep::Body quarter(double x0, double x1) { return brep::makeBox({x1 - x0, 3000.0, 3000.0}, {0.5 * (x0 + x1), -1500.0, 1500.0}); }
brep::Body opened(const brep::Body& b, double x0, double x1) { return b - quarter(x0, x1); }

// A socket head cap screw of diameter d, its head on z = 0..d, shank down.
brep::Body screw(double d, double length) { return gm::capScrew(0.5 * d, length, 0.8 * d, d, 0.75 * d); }

// Bolts through a pair of flanges whose joint is `grip` long, from the face
// at x, on a circle of radius r: their heads towards -x (front) or +x, a nut
// on the far side; none in the opened quarter.
void flangeBolts(const std::string& name, double x, double r, int count, bool headForward, double d = 8.0, double grip = 28.0) {
    static brep::Body nut8 = gm::hexNut(4.2, 13.0, 6.5);
    const double nh = 0.8 * d, s = d / 8.0;
    const brep::Body bolt = headForward ? toMinusX(screw(d, grip + nh + 4.0)) : toX(screw(d, grip + nh + 4.0));
    const brep::Body nut = toX(nut8.transformed(S(s)));
    for (int k = 0; k < count; ++k) {
        const double a = 360.0 * (k + 0.5) / count;
        if (inQuarter(a)) continue;
        const Vec2 p = polar2(r, a);
        add(name, up(bolt.translated({x, p.x, p.y})), kBlack);
        add(name + " nut", up(nut.translated({headForward ? x + grip : x - grip - nh, p.x, p.y})), kSteel);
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

// ---- blades

// An airfoil in the plane z = r: chord c along a line turned `stagger`
// degrees from the axis, camber as a fraction of the chord, maximum
// thickness t; 15 corners, the leading edge at the front.
std::vector<Vec3> airfoil(double r, double c, double stagger, double camber, double t) {
    const int n = 7;
    const double cs = std::cos(radians(stagger)), sn = std::sin(radians(stagger));
    const auto half = [&](double s) { return 0.5 * t * 2.6 * std::sqrt(s) * (1.0 - s) + 0.02 * t * s; };
    const auto at = [&](double s, double side) {
        const double u = (s - 0.5) * c, v = 4.0 * camber * c * s * (1.0 - s) + side * half(s);
        return Vec3{u * cs - v * sn, u * sn + v * cs, r};
    };
    std::vector<Vec3> p;
    for (int i = 0; i <= n; ++i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), 1.0));
    for (int i = n; i >= 1; --i) p.push_back(at(0.5 * (1.0 - std::cos(kPi * i / n)), -1.0));
    return p;
}

// One row of blades or vanes, made at the top (along +z) about x = 0.
struct Row {
    std::string name;  // the row
    std::string part;  // each blade's name
    double x;          // axial centre
    double w;          // axial width
    int n;             // how many
    double rin, rout;  // the gas path
    bool rotor;
    double st0, st1;  // stagger at hub and tip, degrees
    double camber;
    double t0, t1;  // thickness at hub and tip
    Vec3 colour;
    double bore = 0.0;  // rotors: the disk's bore
    bool variable = false;
    bool band = false;  // stators: an outer band too (turbines)
};

double chordAt(const Row& row, double stagger) { return 0.9 * row.w / std::cos(radians(stagger)); }

// The twisted airfoil from r0 to r1 through five sections (the fan's
// through eleven).
brep::Body airfoilBody(const Row& row, double r0, double r1, double c0, double c1) {
    std::vector<brep::Section> sections;
    const int spans = row.name == "fan" ? 10 : 4;
    for (int k = 0; k <= spans; ++k) {
        const double f = static_cast<double>(k) / spans;
        sections.push_back(brep::Section::polygon(airfoil(r0 + (r1 - r0) * f, c0 + (c1 - c0) * f, row.st0 + (row.st1 - row.st0) * f,
                                                          row.camber, row.t0 + (row.t1 - row.t0) * f)));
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

struct Made {
    brep::Body blade;
    brep::Body loose;  // the root, when it would not join the airfoil
    bool joined = true;
    double x0 = 0.0, x1 = 0.0;  // the root's axial extent
};

std::size_t looseRoots = 0;

// A rotor blade: the airfoil on a platform (none for the fan) over a
// dovetail root.
Made rotorBlade(const Row& row, bool platform) {
    const bool fan = row.name == "fan";
    const double rp = row.rin, pitch = 2.0 * rp * std::sin(kPi / row.n), rim = rp - 12.5;
    const double c0 = fan ? 300.0 : chordAt(row, row.st0), c1 = fan ? 450.0 : chordAt(row, row.st1);
    const brep::Body foil = airfoilBody(row, rp - 6.0, row.rout, c0, c1);
    double lo = 1e300, hi = -1e300;
    for (const Vec3& p : airfoil(rp, c0, row.st0, row.camber, row.t0)) {
        lo = std::min(lo, p.x);
        hi = std::max(hi, p.x);
    }
    Made m;
    m.x0 = lo - 6.0;
    m.x1 = hi + 6.0;
    brep::Body root = alongX(dovetail(pitch, rim, platform ? rp - 8.0 : rp - 2.0, 0.0), m.x0, m.x1);
    if (platform) root = root | brep::makeBox({m.x1 - m.x0, 0.94 * pitch, 12.0}, {0.5 * (m.x0 + m.x1), 0.0, rp - 6.0});
    m.blade = step(fan ? "fan blade" : row.name.c_str(), "dovetail root", foil, [&](const brep::Body& x) { return x | root; });
    if (m.blade.faces.size() == foil.faces.size()) {
        m.joined = false;
        m.loose = root;
        ++looseRoots;
    }
    return m;
}

// The disk of a rotor row: bore, web and rim, a dovetail slot for each blade.
struct Disk {
    brep::Body body;
    double web0, web1, rb;  // the web's inner and outer radius
    double wt;              // and thickness
};
Disk rotorDisk(const Row& row, const Made& m, const std::string& name, const char* slots) {
    const double rp = row.rin, pitch = 2.0 * rp * std::sin(kPi / row.n), rim = rp - 12.5;
    const double lp = m.x1 - m.x0, rb = rim - dovetailDepth(pitch) - 14.0, hw = 0.8 * lp, wt = 0.35 * lp, b = row.bore;
    const brep::Body disk = toX(brep::revolve({{b, -0.5 * hw},
                                               {b + 30.0, -0.5 * hw},
                                               {b + 30.0, -0.5 * wt},
                                               {rb, -0.5 * wt},
                                               {rb, -0.5 * lp},
                                               {rim, -0.5 * lp},
                                               {rim, 0.5 * lp},
                                               {rb, 0.5 * lp},
                                               {rb, 0.5 * wt},
                                               {b + 30.0, 0.5 * wt},
                                               {b + 30.0, 0.5 * hw},
                                               {b, 0.5 * hw}}))
                                .translated({0.5 * (m.x0 + m.x1), 0.0, 0.0});
    const brep::Body slot = alongX(dovetail(pitch, rim, rp + 10.0, 0.4), m.x0 - 10.0, m.x1 + 10.0);
    Disk d;
    d.body = step(name.c_str(), slots, disk, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < row.n; ++k) y = y - roll(slot, 360.0 * k / row.n);
        return y;
    });
    d.web0 = b + 30.0;
    d.web1 = rb;
    d.rb = rb;
    d.wt = wt;
    return d;
}

std::size_t bladeCount = 0, vaneCount = 0;

std::string stem(const std::string& part, const char* word) { return part.substr(0, part.find(word)); }

void row(const Row& r) {
    if (r.rotor) {
        const Made m = rotorBlade(r, true);
        for (int k = 0; k < r.n; ++k) {
            const double turn = 360.0 * k / r.n;
            add(r.part, up(roll(m.blade, turn).translated({r.x, 0.0, 0.0})), r.colour);
            if (!m.joined) add(r.part + " root", up(roll(m.loose, turn).translated({r.x, 0.0, 0.0})), r.colour);
            ++bladeCount;
        }
        const Disk d = rotorDisk(r, m, r.name + " disk", "dovetail slots");
        add(stem(r.part, " blade") + " disk", up(d.body.translated({r.x, 0.0, 0.0})), r.colour);
        // Bolts through the web, joining the disk to its neighbours.
        const brep::Body bolt = toMinusX(screw(6.0, d.wt + 12.0));
        const double rbolt = 0.5 * (d.web0 + d.web1), xc = r.x + 0.5 * (m.x0 + m.x1) - 0.5 * d.wt;
        for (int k = 0; k < 24; ++k) {
            const Vec2 p = polar2(rbolt, 7.5 + 15.0 * k);
            add(stem(r.part, " blade") + " disk bolt", up(bolt.translated({xc, p.x, p.y})), kBlack);
        }
        return;
    }
    const brep::Body vane = airfoilBody(r, r.rin - 8.0, r.rout + 8.0, chordAt(r, r.st0), chordAt(r, r.st1));
    for (int k = 0; k < r.n; ++k) {
        add(r.part, up(roll(vane, 360.0 * k / r.n).translated({r.x, 0.0, 0.0})), r.colour);
        ++vaneCount;
    }
    const double h = 0.5 * r.w + 4.0;
    add(stem(r.part, " vane") + " inner band", up(tube(r.rin - 16.0, r.rin - 4.0, r.x - h, r.x + h)), r.colour);
    if (r.band) {
        add(stem(r.part, " vane") + " outer band", up(opened(tube(r.rout + 4.0, r.rout + 16.0, r.x - h, r.x + h), r.x - h - 1.0, r.x + h + 1.0)),
            r.colour);
    }
}

// ---- the display stand

void stand() {
    std::printf("stand\n");
    for (const double y : {-650.0, 650.0}) add("stand side beam", brep::makeBox({3700.0, 140.0, 160.0}, {1500.0, y, 200.0}), kStand);
    for (const double x : {-250.0, 1150.0, 2300.0, 3250.0}) add("stand cross beam", brep::makeBox({160.0, 1160.0, 160.0}, {x, 0.0, 200.0}), kStand);
    // Saddles shaped to the nacelle: under the fan cowl and the sleeve.
    for (const auto& [x, r] : {std::pair{1150.0, 1251.0}, std::pair{2300.0, 1120.0}}) {
        const double top = kZc - r + 160.0;
        const brep::Body block = brep::makeBox({260.0, 1000.0, top - 280.0}, {x, 0.0, 0.5 * (top + 280.0)});
        add("stand saddle", block - cylinderAlongX(r + 15.0, x - 200.0, x + 200.0, 0.0, kZc), kStand);
        add("saddle pad",
            (brep::makeBox({240.0, 900.0, 200.0}, {x, 0.0, top - 60.0}) & cylinderAlongX(r + 15.0, x - 200.0, x + 200.0, 0.0, kZc)) -
                cylinderAlongX(r + 3.0, x - 200.0, x + 200.0, 0.0, kZc),
            kRubber);
    }
    // Castors at the corners, a tow bar at the front.
    for (const double x : {-200.0, 3200.0}) {
        for (const double y : {-650.0, 650.0}) {
            add("castor wheel", cylinderAlongY(80.0, y - 30.0, y + 30.0, x, 80.0), kRubber);
            add("castor hub", cylinderAlongY(35.0, y - 38.0, y + 38.0, x, 80.0), kChrome);
            for (const double s : {-1.0, 1.0}) add("castor fork", brep::makeBox({90.0, 10.0, 120.0}, {x, y + s * 44.0, 110.0}), kBlack);
            add("castor plate", brep::makeBox({160.0, 160.0, 10.0}, {x, y, 115.0}), kBlack);
        }
    }
    add("tow bar", brep::makeBox({700.0, 80.0, 60.0}, {-680.0, 0.0, 200.0}), kStand);
    add("tow eye", brep::makeTorus(60.0, 15.0).translated({-1090.0, 0.0, 200.0}), kBlack);
    for (const double x : {-250.0, 3250.0}) {
        for (const double y : {-560.0, 560.0}) {
            add("tie-down ring", cylinderAlongY(30.0, y - 15.0, y + 15.0, x, 320.0) - cylinderAlongY(15.0, y - 20.0, y + 20.0, x, 320.0), kBlack);
        }
    }
}

// ---- shafts and bearings

void bearing(const std::string& name, double x, double ri, double ro, double w, int n, bool balls) {
    const double t = 0.22 * (ro - ri), pitch = 0.5 * (ri + ro), e = 0.5 * (ro - ri) - t - 1.0;
    add(name + " inner race", up(tube(ri, ri + t, x, x + w)), kChrome);
    add(name + " outer race", up(opened(tube(ro - t, ro, x, x + w), x - 1.0, x + w + 1.0)), kChrome);
    for (int k = 0; k < n; ++k) {
        const Vec2 p = polar2(pitch, 360.0 * k / n);
        if (balls) {
            add(name + " ball", up(brep::makeSphere(e).translated({x + 0.5 * w, p.x, p.y})), kSteel);
        } else {
            add(name + " roller", up(cylinderAlongX(e, x + 0.15 * w, x + 0.85 * w, p.x, p.y)), kSteel);
        }
    }
}

void shafts() {
    std::printf("shafts and bearings\n");
    add("LP shaft", up(tube(48.0, 60.0, 380.0, 2960.0)), kSteel);
    add("LP shaft nut", up(tube(60.0, 80.0, 2960.0, 2990.0)), kSteel);
    add("booster drive cone", up(cone(520.0, 60.0, 72.0, 575.0, 298.0, 310.0)), kSteel);
    add("booster drum", up(tube(300.0, 310.0, 575.0, 830.0)), kTitanium);
    add("HP spool drum", up(tube(190.0, 200.0, 1045.0, 1660.0)), kTitanium);
    add("HP shaft", up(tube(150.0, 162.0, 1640.0, 2335.0)), kSteel);
    add("HP shaft cone", up(cone(1640.0, 190.0, 200.0, 1700.0, 150.0, 162.0)), kSteel);
    add("LPT drive cone", up(cone(2850.0, 290.0, 304.0, 2945.0, 60.0, 74.0)), kSteel);
    bearing("No. 1 bearing", 300.0, 235.0, 280.0, 36.0, 24, true);
    bearing("No. 2 bearing", 900.0, 60.0, 110.0, 30.0, 18, false);
    bearing("No. 3 bearing", 990.0, 165.0, 215.0, 30.0, 26, true);
    bearing("No. 4 bearing", 2120.0, 165.0, 205.0, 26.0, 26, false);
    bearing("No. 5 bearing", 2925.0, 60.0, 110.0, 30.0, 18, false);
}

// ---- the fan drive gearbox: a star gearbox at x 380..500. Made with its
// axis along z (z = 0 at the front), then laid along x.

void gearbox() {
    std::printf("fan drive gearbox\n");
    const double x0 = 380.0, w = 120.0, m = 5.0, rc = 0.5 * m * (32 + 33);  // planets on r 162.5
    const auto place = [&](const brep::Body& b) { return up(toX(b).translated({x0, 0.0, 0.0})); };
    // The opened quarter in the gear frame: x < 0, y < 0.
    const brep::Body q = brep::makeBox({800.0, 800.0, w + 100.0}, {-400.0, -400.0, 0.5 * w});
    add("sun gear", place(gm::spurGear("sun gear", 32, m, w, 61.0)), kGear);
    const brep::Body planet = gm::spurGear("planet gear", 33, m, w, 50.0);
    brep::Body ring = gm::ringGear("fan drive ring gear", 98, m, w, 285.0);
    ring = step("fan drive ring gear", "quarter cut away", ring, [&](const brep::Body& x) { return x - q; });
    add("fan drive ring gear", place(ring), kGear);
    const brep::Body pin = brep::makeCylinder(30.0, w + 40.0).translated({0.0, 0.0, -20.0});
    const brep::Body roller = brep::makeCylinder(9.0, w - 16.0).translated({0.0, 0.0, 8.0});
    brep::Body plate = brep::revolve({{70.0, 0.0}, {232.0, 0.0}, {232.0, 15.0}, {70.0, 15.0}});
    for (int k = 0; k < 5; ++k) {
        const double a = 2.0 * kPi * k / 5.0;
        const Vec3 c{rc * std::cos(a), rc * std::sin(a), 0.0};
        add("planet gear", place(planet.rotated(kUp, gm::planetTurn(a, 32, 33)).translated(c)), kGear);
        add("planet pin", place(pin.translated(c)), kChrome);
        for (int j = 0; j < 14; ++j) {
            const double b = 2.0 * kPi * j / 14.0;
            add("planet roller", place(roller.translated(c + Vec3{40.0 * std::cos(b), 40.0 * std::sin(b), 0.0})), kSteel);
        }
        plate = plate - brep::makeCylinder(30.5, 40.0).translated(c + Vec3{0.0, 0.0, -10.0});
    }
    add("carrier front plate", place(plate.translated({0.0, 0.0, -18.0}) - q), kSteel);
    add("carrier rear plate", place(plate.translated({0.0, 0.0, w + 3.0}) - q), kSteel);
    // The ring drives the fan shaft; the carrier is held by a flexible mount.
    add("fan shaft", up(opened(revolveX({{200.0, 170.0}, {200.0, 190.0}, {290.0, 300.0}, {520.0, 300.0}, {520.0, 285.0}, {300.0, 285.0}, {215.0, 170.0}}),
                               190.0, 530.0)),
        kSteel);
    brep::Body mount = tube(232.0, 352.0, 530.0, 542.0);
    for (int k = 0; k < 24; ++k) {
        const Vec2 p = polar2(300.0, 7.5 + 15.0 * k);
        mount = mount - cylinderAlongX(14.0, 520.0, 550.0, p.x, p.y);
    }
    add("gearbox flexible mount", up(opened(mount, 520.0, 550.0)), kSteel);
}

// ---- the fan

std::size_t fanBlades = 0;

void fan() {
    std::printf("fan\n");
    Row f{"fan", "fan blade", 180.0, 300.0, 20, 330.0, 995.0, true, 25.0, 62.0, 0.06, 26.0, 8.0, kFanBlade, 150.0};
    const Made m = rotorBlade(f, false);
    for (int k = 0; k < f.n; ++k) {
        const double turn = 360.0 * k / f.n;
        add("fan blade", up(roll(m.blade, turn).translated({f.x, 0.0, 0.0})), kFanBlade);
        if (!m.joined) add("fan blade root", up(roll(m.loose, turn).translated({f.x, 0.0, 0.0})), kFanBlade);
        ++bladeCount;
        ++fanBlades;
    }
    Disk d = rotorDisk(f, m, "fan disk", "twenty dovetail slots");
    const double cx = 0.5 * (m.x0 + m.x1);
    d.body = step("fan disk", "balance holes", d.body, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 24; ++k) {
            const Vec2 p = polar2(222.0, 7.5 + 15.0 * k);
            y = y - cylinderAlongX(11.0, cx - 80.0, cx + 80.0, p.x, p.y);
        }
        return y;
    });
    add("fan disk", up(d.body.translated({f.x, 0.0, 0.0})), kTitanium);
    // Annulus fillers between the blades, a retainer ring and its bolts.
    const double pitch = 2.0 * 330.0 * std::sin(kPi / 20.0);
    const brep::Body filler = brep::makeBox({m.x1 - m.x0, 0.55 * pitch, 14.0}, {f.x + cx, 0.0, 323.0});
    for (int k = 0; k < 20; ++k) add("annulus filler", up(roll(filler, 9.0 + 18.0 * k)), kComposite);
    add("fan blade retainer", up(tube(250.0, 318.0, f.x + m.x0 - 12.0, f.x + m.x0)), kTitanium);
    const brep::Body rb = toMinusX(screw(8.0, 30.0));
    for (int k = 0; k < 20; ++k) {
        const Vec2 p = polar2(285.0, 9.0 + 18.0 * k);
        add("retainer bolt", up(rb.translated({f.x + m.x0 - 12.0, p.x, p.y})), kBlack);
    }
    add("spinner", up(revolveX({{-480.0, 0.0}, {-360.0, 110.0}, {-220.0, 210.0}, {-80.0, 290.0}, {20.0, 332.0}, {40.0, 332.0}, {40.0, 0.0}})),
        kSpinner);
}

// ---- the fan case, outlet guide vanes, splitter, core cowl

void fanCase() {
    std::printf("fan case\n");
    const char* n = "fan case";
    brep::Body c = tube(1010.0, 1030.0, -150.0, 900.0);
    c = step(n, "containment ribs", c, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double r : {20.0, 110.0, 200.0, 290.0, 380.0}) y = y | tube(1025.0, 1060.0, r, r + 20.0);
        return y;
    });
    c = step(n, "flanges", c, [](const brep::Body& x) { return x | tube(1020.0, 1095.0, -150.0, -136.0) | tube(1020.0, 1095.0, 886.0, 900.0); });
    c = step(n, "quarter cut away", c, [](const brep::Body& x) { return x - quarter(-160.0, 910.0); });
    add("fan case", up(c), kCase);
    add("abradable liner", up(opened(tube(1000.0, 1010.0, 0.0, 380.0), -10.0, 390.0)), kCowl);
    flangeBolts("fan case front bolt", -150.0, 1062.0, 96, true, 10.0);
    flangeBolts("fan case rear bolt", 900.0, 1062.0, 96, false, 10.0);
    add("bypass duct", up(opened(tube(1008.0, 1018.0, 900.0, 1300.0), 890.0, 1310.0)), kCase);

    Row ogv{"outlet guide vanes", "outlet guide vane", 720.0, 140.0, 40, 615.0, 1005.0, false, 5.0, 12.0, -0.04, 12.0, 9.0, kCase};
    row(ogv);
    const brep::Body ob = screw(8.0, 30.0);
    for (int k = 0; k < 40; ++k) {
        const double turn = 9.0 * k;
        if (inQuarter(90.0 + turn)) continue;
        for (const double x : {680.0, 760.0}) add("guide vane bolt", up(roll(ob.translated({x, 0.0, 1030.0}), turn)), kBlack);
    }
    add("splitter", up(opened(revolveX({{440.0, 550.0}, {520.0, 600.0}, {770.0, 615.0}, {770.0, 508.0}, {450.0, 546.0}}), 430.0, 780.0)), kTitanium);
    add("core cowl", up(opened(sheet({{770.0, 615.0}, {1000.0, 640.0}, {1600.0, 655.0}, {2300.0, 690.0}, {2880.0, 690.0}}, 12.0), 760.0, 2890.0)), kCowl);
}

// ---- the core: booster, intermediate case, high pressure compressor

std::vector<Row> lpcRows() {
    std::vector<Row> rows;
    rows.push_back({"booster inlet guide vanes", "booster inlet guide vane", 520.0, 50.0, 48, 360.0, 545.0, false, 0.0, 5.0, 0.02, 8.0, 6.0, kTitanium});
    for (int k = 0; k < 3; ++k) {
        const std::string s = std::to_string(k + 1);
        rows.push_back({"booster stage " + s, "booster blade", 590.0 + 110.0 * k, 45.0, 56 + 4 * k, 370.0 + 10.0 * k, 525.0 - 18.0 * k, true,
                        35.0, 55.0, 0.05, 7.0, 4.0, kTitanium, 120.0});
        rows.push_back({"booster stage " + s + " stator", "booster vane", 645.0 + 110.0 * k, 40.0, 70 + 4 * k, 375.0 + 10.0 * k,
                        518.0 - 18.0 * k, false, -10.0, -5.0, -0.05, 6.0, 5.0, kTitanium});
    }
    return rows;
}
// The high pressure compressor case: its bore from r 392 at x 1000 to 330 at 1700.
double hpcBore(double x) { return 392.0 + (330.0 - 392.0) * (x - 1000.0) / 700.0; }
std::vector<Row> hpcRows() {
    std::vector<Row> rows;
    Row igv{"HPC inlet guide vanes", "HPC inlet guide vane", 1020.0, 30.0, 44, 252.0, 386.0, false, 0.0, 5.0, 0.02, 5.0, 4.0, kTitanium};
    igv.variable = true;
    rows.push_back(igv);
    for (int k = 0; k < 8; ++k) {
        const std::string s = std::to_string(k + 1);
        rows.push_back({"HPC stage " + s, "HPC blade", 1060.0 + 80.0 * k, 34.0, 36 + 6 * k, 255.0 + 5.0 * k, 380.0 - 7.5 * k, true, 40.0, 58.0,
                        0.05, 4.5, 2.5, k < 5 ? kTitanium : kNickel, 110.0});
        Row st{"HPC stage " + s + " stator", "HPC vane", 1100.0 + 80.0 * k, 30.0, 48 + 6 * k, 258.0 + 5.0 * k, 377.0 - 7.5 * k, false, -12.0,
               -8.0, -0.05, 4.0, 3.0, k < 5 ? kTitanium : kNickel};
        st.variable = k < 3;
        rows.push_back(st);
    }
    return rows;
}

std::size_t variableVanes = 0;

void compressors() {
    std::printf("booster\n");
    for (const Row& r : lpcRows()) row(r);
    add("booster case", up(opened(cone(770.0, 508.0, 520.0, 900.0, 494.0, 506.0), 760.0, 910.0)), kCase);
    add("intermediate case outer duct", up(opened(cone(900.0, 484.0, 496.0, 1000.0, 388.0, 400.0), 890.0, 1010.0)), kCase);
    add("intermediate case inner duct", up(opened(cone(900.0, 383.0, 395.0, 1000.0, 240.0, 252.0), 890.0, 1010.0)), kCase);
    for (int k = 0; k < 8; ++k) add("intermediate case strut", up(roll(brep::makeBox({70.0, 26.0, 330.0}, {950.0, 0.0, 465.0}), 22.5 + 45.0 * k)), kCase);
    const brep::Body tower = brep::makeCylinder(16.0, 470.0).translated({650.0, 0.0, 630.0});
    add("tower shaft", up(roll(tower, 180.0)), kSteel);

    ++group;
    std::printf("high pressure compressor\n");
    for (const Row& r : hpcRows()) {
        row(r);
        if (!r.variable) continue;
        // Variable vanes: a stem through the case, a lever, a pin into the
        // unison ring that turns the whole row.
        const double top = hpcBore(r.x) + 14.0 + 26.0;
        const brep::Body stem = brep::makeCylinder(3.5, top - r.rout - 6.0).translated({0.0, 0.0, r.rout + 6.0});
        const brep::Body lever = brep::makeBox({30.0, 9.0, 6.0}, {12.0, 0.0, top + 3.0});
        const brep::Body leverPin = brep::makeCylinder(3.0, 14.0).translated({24.0, 0.0, top});
        const brep::Body nut = brep::extrude(gm::regular(6, 5.0), 5.0).translated({0.0, 0.0, top + 6.0});
        for (int k = 0; k < r.n; ++k) {
            const double turn = 360.0 * k / r.n;
            add("variable vane stem", up(roll(stem, turn).translated({r.x, 0.0, 0.0})), kSteel);
            add("variable vane lever", up(roll(lever, turn).translated({r.x, 0.0, 0.0})), kChrome);
            add("variable vane lever pin", up(roll(leverPin, turn).translated({r.x, 0.0, 0.0})), kSteel);
            add("variable vane nut", up(roll(nut, turn).translated({r.x, 0.0, 0.0})), kBlack);
            ++variableVanes;
        }
        add("unison ring", up(opened(tube(top + 4.0, top + 14.0, r.x + 18.0, r.x + 30.0), r.x + 10.0, r.x + 40.0)), kChrome);
    }
    add("HPC case", up(opened(revolveX({{1000.0, 392.0}, {1000.0, 440.0}, {1012.0, 440.0}, {1012.0, 406.0}, {1688.0, 344.0}, {1688.0, 380.0},
                                         {1700.0, 380.0}, {1700.0, 330.0}}),
                              990.0, 1710.0)),
        kCase);
    flangeBolts("HPC case front bolt", 1000.0, 424.0, 60, true);
    flangeBolts("HPC case rear bolt", 1700.0, 366.0, 48, false);
    // The actuators that move the unison rings.
    for (const double a : {200.0, 340.0}) {
        const Vec2 p = polar2(470.0, a);
        add("variable vane actuator", up(cylinderAlongX(26.0, 1040.0, 1260.0, p.x, p.y)), kChrome);
        add("variable vane actuator rod", up(cylinderAlongX(10.0, 980.0, 1040.0, p.x, p.y)), kSteel);
        add("bell crank shaft", up(cylinderAlongX(12.0, 1015.0, 1280.0, p.x * 0.93, p.y * 0.93)), kSteel);
    }
}

// ---- combustor

void combustor() {
    std::printf("combustor\n");
    add("combustor case", up(opened(revolveX({{1695.0, 340.0}, {1695.0, 356.0}, {1773.0, 484.0}, {2123.0, 484.0}, {2123.0, 512.0}, {2137.0, 512.0},
                                               {2137.0, 470.0}, {1779.0, 470.0}, {1701.0, 340.0}}),
                                     1685.0, 2145.0)),
        kCase);
    add("combustor inner case", up(opened(tube(225.0, 235.0, 1720.0, 2130.0), 1710.0, 2140.0)), kCase);
    const char* n = "combustor liner";
    brep::Body l = tube(400.0, 406.0, 1800.0, 2120.0);
    l = step(n, "inner wall", l, [](const brep::Body& x) { return x | tube(280.0, 286.0, 1800.0, 2120.0); });
    l = step(n, "dome", l, [](const brep::Body& x) { return x | tube(280.0, 406.0, 1800.0, 1812.0); });
    l = step(n, "twenty swirler holes", l, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 20; ++k) {
            const Vec2 p = polar2(343.0, 9.0 + 18.0 * k);
            y = y - cylinderAlongX(24.0, 1790.0, 1820.0, p.x, p.y);
        }
        return y;
    });
    l = step(n, "dilution slots", l, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 24; ++k) {
            for (const auto& [xs, off] : {std::pair{1900.0, 0.0}, std::pair{1990.0, 7.5}}) {
                y = y - roll(brep::makeBox({20.0, 30.0, 30.0}, {xs, 0.0, 403.0}), 15.0 * k + off);
                y = y - roll(brep::makeBox({20.0, 24.0, 30.0}, {xs, 0.0, 283.0}), 15.0 * k + off);
            }
        }
        return y;
    });
    l = step(n, "quarter cut away", l, [](const brep::Body& x) { return x - quarter(1790.0, 2130.0); });
    add("combustor liner", up(l), kHot);
    // Twenty fuel nozzles, each with its swirler, flange, bolts and fitting,
    // fed from a manifold round the case.
    const brep::Body stemBody = brep::makeCylinder(10.0, 150.0).translated({1765.0, 0.0, 355.0});
    const brep::Body tip = cylinderAlongX(11.0, 1765.0, 1798.0, 0.0, 343.0);
    const brep::Body flange = brep::makeBox({60.0, 44.0, 10.0}, {1765.0, 0.0, 510.0});
    const brep::Body fitting = brep::makeCylinder(8.0, 30.0).translated({1765.0, 0.0, 515.0});
    const brep::Body swirler = toX(brep::revolve({{14.0, 0.0}, {23.5, 0.0}, {23.5, 14.0}, {14.0, 14.0}})).translated({1797.0, 0.0, 343.0});
    const brep::Body nb = screw(6.0, 20.0);
    for (int k = 0; k < 20; ++k) {
        const double turn = 9.0 + 18.0 * k - 90.0;
        const auto put = [&](const brep::Body& b) { return up(roll(b, turn)); };
        add("fuel nozzle stem", put(stemBody), kChrome);
        add("fuel nozzle tip", put(tip), kChrome);
        add("fuel nozzle flange", put(flange), kSteel);
        add("fuel nozzle fitting", put(fitting), kCopper);
        add("swirler", put(swirler), kNickel);
        for (const double x : {1745.0, 1785.0}) add("fuel nozzle bolt", put(nb.translated({x, 0.0, 515.0})), kBlack);
    }
    add("fuel manifold", up(opened(toX(brep::makeTorus(560.0, 9.0)).translated({1745.0, 0.0, 0.0}), 1700.0, 1800.0)), kCopper);
    for (const double a : {20.0, 340.0}) {
        add("igniter", up(roll(brep::makeCylinder(8.0, 150.0).translated({1880.0, 0.0, 395.0}), a - 90.0)), kChrome);
        add("igniter lead", up(roll(brep::makeCylinder(12.0, 40.0).translated({1880.0, 0.0, 545.0}), a - 90.0)), kBlack);
    }
}

// ---- turbines

std::vector<Row> hptRows() {
    Row n1{"HPT stage 1 nozzle", "HPT nozzle vane", 2150.0, 45.0, 32, 300.0, 400.0, false, -45.0, -40.0, -0.12, 14.0, 10.0, kHot};
    Row n2{"HPT stage 2 nozzle", "HPT nozzle vane", 2262.0, 42.0, 40, 306.0, 414.0, false, -40.0, -35.0, -0.12, 12.0, 9.0, kHot};
    n1.band = n2.band = true;
    return {n1,
            {"HPT stage 1", "HPT blade", 2205.0, 42.0, 70, 302.0, 404.0, true, 30.0, 40.0, 0.12, 12.0, 6.0, kNickel, 165.0},
            n2,
            {"HPT stage 2", "HPT blade", 2318.0, 40.0, 76, 308.0, 420.0, true, 30.0, 42.0, 0.12, 11.0, 5.0, kNickel, 165.0}};
}
std::vector<Row> lptRows() {
    std::vector<Row> rows;
    for (int k = 0; k < 4; ++k) {
        const std::string s = std::to_string(k + 1);
        Row v{"LPT stage " + s + " nozzle", "LPT vane", 2480.0 + 105.0 * k, 40.0, 84 + 12 * k, 330.0 + 6.0 * k, 490.0 + 36.0 * k, false, -40.0,
              -30.0, -0.1, 7.0, 4.0, kHot};
        v.band = true;
        rows.push_back(v);
        rows.push_back({"LPT stage " + s, "LPT blade", 2532.0 + 105.0 * k, 42.0, 100 + 10 * k, 333.0 + 6.0 * k, 500.0 + 36.0 * k, true, 35.0, 50.0,
                        0.1, 6.0, 2.5, kNickel, 140.0});
    }
    return rows;
}

void turbines() {
    std::printf("high pressure turbine\n");
    for (const Row& r : hptRows()) row(r);
    add("HPT case", up(opened(revolveX({{2137.0, 426.0}, {2137.0, 512.0}, {2151.0, 512.0}, {2151.0, 440.0}, {2336.0, 440.0}, {2336.0, 470.0},
                                         {2350.0, 470.0}, {2350.0, 426.0}}),
                              2127.0, 2360.0)),
        kCase);
    flangeBolts("combustor case bolt", 2123.0, 494.0, 60, true);
    add("mid-turbine frame outer duct", up(opened(cone(2350.0, 440.0, 452.0, 2450.0, 500.0, 512.0), 2340.0, 2460.0)), kCase);
    add("mid-turbine frame inner duct", up(opened(cone(2350.0, 296.0, 306.0, 2450.0, 316.0, 326.0), 2340.0, 2460.0)), kCase);
    row({"mid-turbine frame", "mid-turbine frame strut", 2400.0, 70.0, 9, 315.0, 495.0, false, 0.0, 0.0, 0.0, 30.0, 30.0, kCase});

    ++group;
    std::printf("low pressure turbine\n");
    for (const Row& r : lptRows()) row(r);
    add("LPT case", up(opened(revolveX({{2450.0, 502.0}, {2450.0, 540.0}, {2464.0, 540.0}, {2464.0, 516.0}, {2866.0, 644.0}, {2866.0, 670.0},
                                         {2880.0, 670.0}, {2880.0, 630.0}}),
                              2440.0, 2890.0)),
        kCase);
    flangeBolts("HPT case rear bolt", 2350.0, 456.0, 56, false);
    flangeBolts("LPT case front bolt", 2450.0, 524.0, 64, true);
    flangeBolts("LPT case rear bolt", 2866.0, 657.0, 84, true);

    const char* n = "turbine exhaust case";
    brep::Body t = tube(632.0, 646.0, 2880.0, 3060.0);
    t = step(n, "twelve struts", t, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y | roll(brep::makeBox({150.0, 24.0, 300.0}, {2970.0, 0.0, 492.0}), 15.0 + 30.0 * k);
        return y;
    });
    t = step(n, "hub", t, [](const brep::Body& x) { return x | tube(340.0, 352.0, 2880.0, 3060.0); });
    t = step(n, "flange", t, [](const brep::Body& x) { return x | tube(640.0, 680.0, 2880.0, 2894.0); });
    t = step(n, "quarter cut away", t, [](const brep::Body& x) { return x - quarter(2870.0, 3070.0); });
    add("turbine exhaust case", up(t), kCase);
    add("exhaust plug", up(revolveX({{2880.0, 0.0}, {2880.0, 338.0}, {3080.0, 338.0}, {3330.0, 250.0}, {3530.0, 120.0}, {3600.0, 0.0}})), kHot);
    add("core nozzle", up(opened(sheet({{2880.0, 690.0}, {3100.0, 662.0}, {3350.0, 600.0}}, 10.0), 2870.0, 3360.0)), kCowl);
}

// ---- the nacelle and thrust reverser

void nacelle() {
    std::printf("nacelle\n");
    brep::Body lip = sheet({{-150.0, 1010.0},
                            {-400.0, 1028.0},
                            {-650.0, 1042.0},
                            {-800.0, 1058.0},
                            {-860.0, 1078.0},
                            {-895.0, 1105.0},
                            {-905.0, 1140.0},
                            {-898.0, 1175.0},
                            {-875.0, 1205.0},
                            {-830.0, 1230.0},
                            {-700.0, 1252.0},
                            {-450.0, 1264.0},
                            {-150.0, 1268.0}},
                           14.0);
    lip = step("inlet lip", "quarter cut away", lip, [](const brep::Body& x) { return x - quarter(-920.0, -140.0); });
    add("inlet lip", up(lip), kNacelle);
    add("inlet bulkhead", up(opened(tube(1070.0, 1225.0, -830.0, -820.0), -840.0, -810.0)), kCowl);
    add("fan cowl", up(opened(sheet({{-150.0, 1268.0}, {400.0, 1266.0}, {1000.0, 1255.0}, {1300.0, 1246.0}}, 12.0), -160.0, 1310.0)), kNacelle);
    for (const double x : {0.0, 500.0, 1000.0}) add("fan cowl hinge", up(brep::makeBox({60.0, 80.0, 40.0}, {x, 0.0, 1282.0})), kSteel);
    for (const double x : {100.0, 600.0, 1100.0}) add("fan cowl latch", up(brep::makeBox({80.0, 50.0, 25.0}, {x, 0.0, -1272.0})), kBlack);
    add("translating sleeve", up(opened(sheet({{1300.0, 1246.0}, {1800.0, 1215.0}, {2300.0, 1120.0}, {2750.0, 1012.0}}, 12.0), 1290.0, 2760.0)), kNacelle);
    add("sleeve inner skin", up(opened(sheet({{1760.0, 1042.0}, {2300.0, 987.0}, {2740.0, 942.0}}, 12.0), 1750.0, 2750.0)), kCowl);
    add("sleeve trailing edge", up(opened(revolveX({{2730.0, 930.0}, {2730.0, 1000.0}, {2755.0, 1008.0}, {2755.0, 936.0}}), 2720.0, 2760.0)), kNacelle);
    // Cascades: sixteen boxes of turning vanes round the bypass duct.
    const double half = 1100.0 * std::tan(radians(11.25));
    const brep::Body rail = brep::makeBox({440.0, 10.0, 120.0}, {1530.0, 0.0, 1100.0});
    const brep::Body vane = brep::makeBox({6.0, 2.0 * half - 14.0, 110.0}).rotated(kY, radians(40.0));
    for (int i = 0; i < 16; ++i) {
        const double turn = 22.5 * (i + 0.5) - 90.0;
        if (inQuarter(turn + 90.0)) continue;
        for (const double s : {-1.0, 1.0}) add("cascade rail", up(roll(rail.translated({0.0, s * (half - 7.0), 0.0}), turn)), kCaseDark);
        for (int j = 0; j < 12; ++j) add("cascade vane", up(roll(vane.translated({1335.0 + 35.0 * j, 0.0, 1100.0}), turn)), kComposite);
    }
    // Blocker doors on drag links, and the sleeve's actuators.
    const brep::Body door = brep::makeBox({440.0, 2.0 * 1016.0 * std::sin(radians(11.25)) * 0.96, 10.0}, {1530.0, 0.0, 1013.0});
    const Vec3 a{1700.0, 0.0, 1008.0}, b{2150.0, 0.0, 668.0};
    const brep::Body link = brep::makeCylinder(7.0, (b - a).length()).transformed(along(a, b - a, {0.0, 1.0, 0.0}));
    for (int i = 0; i < 16; ++i) {
        const double turn = 22.5 * i;
        if (inQuarter(turn + 90.0) || inQuarter(turn + 101.0) || inQuarter(turn + 79.0)) continue;
        add("blocker door", up(roll(door, turn)), kCaseDark);
        add("drag link", up(roll(link, turn)), kSteel);
    }
    for (int i = 0; i < 6; ++i) {
        if (inQuarter(30.0 + 60.0 * i)) continue;
        const Vec2 p = polar2(1190.0, 30.0 + 60.0 * i);
        add("reverser actuator", up(cylinderAlongX(30.0, 1310.0, 1800.0, p.x, p.y)), kChrome);
        add("reverser actuator rod", up(cylinderAlongX(12.0, 1800.0, 2050.0, p.x, p.y)), kSteel);
    }
}

// ---- accessory gearbox, oil tank and controller on the fan case

// An accessory on a pad of the gearbox (made at the top, then turned to the
// bottom): its body along x from the face at xf, forwards (dir -1) or aft.
void accessory(const std::string& name, double xf, double dir, double y, double r, double length, const Vec3& colour) {
    const double z = 1165.0;
    const auto put = [&](const brep::Body& b) { return up(roll(b, 180.0)); };
    const auto span = [&](double from, double to, double radius) {
        return cylinderAlongX(radius, std::min(xf + dir * from, xf + dir * to), std::max(xf + dir * from, xf + dir * to), y, z);
    };
    add(name + " flange", put(span(0.0, 12.0, r + 14.0)), colour);
    add(name, put(span(12.0, length, r)), colour);
    add(name + " end cover", put(span(length, length + 18.0, 0.7 * r)), kBlack);
    const brep::Body bolt = dir < 0.0 ? toMinusX(screw(6.0, 18.0)) : toX(screw(6.0, 18.0));
    for (int k = 0; k < 6; ++k) {
        const double a = radians(30.0 + 60.0 * k);
        add(name + " bolt", put(bolt.translated({xf + dir * 12.0, y + (r + 8.0) * std::cos(a), z + (r + 8.0) * std::sin(a)})), kBlack);
    }
}

void accessories() {
    std::printf("accessory gearbox\n");
    const char* n = "accessory gearbox housing";
    brep::Body h = brep::makeBox({600.0, 320.0, 130.0}, {450.0, 0.0, 1165.0});
    h = step(n, "round the corners R25", h, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 25.0); });
    h = step(n, "hollow it out", h, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, {0.0, 0.0, -1.0}), 8.0); });
    h = step(n, "pad holes", h, [](const brep::Body& x) {
        brep::Body y = x;
        for (const auto& [yy, r] : {std::pair{-90.0, 40.0}, std::pair{90.0, 32.0}}) y = y - cylinderAlongX(r, 140.0, 170.0, yy, 1165.0);
        for (const auto& [yy, r] : {std::pair{-100.0, 30.0}, std::pair{0.0, 30.0}, std::pair{100.0, 24.0}}) y = y - cylinderAlongX(r, 730.0, 760.0, yy, 1165.0);
        return y;
    });
    add("accessory gearbox housing", up(roll(h, 180.0)), kCaseDark);
    for (const double x : {250.0, 650.0}) {
        for (const double y : {-120.0, 120.0}) add("gearbox mount link", up(roll(brep::makeBox({40.0, 40.0, 50.0}, {x, y, 1080.0}), 180.0)), kSteel);
    }
    // The starter-generator on the front pad: the gear motor of
    // gearmotor.hpp, scaled down; the pumps on the other pads.
    gearMotor("starter-generator", 0.55, {160.0, 90.0, kZc - 1165.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
    accessory("fuel pump", 150.0, -1.0, 90.0, 28.0, 180.0, kBlue);
    accessory("oil pump", 750.0, 1.0, -100.0, 26.0, 170.0, kGreen);
    accessory("hydraulic pump", 750.0, 1.0, 0.0, 26.0, 220.0, kRed);
    accessory("permanent magnet alternator", 750.0, 1.0, 100.0, 20.0, 120.0, kCopper);

    // Oil tank at 210 degrees, controller at 330.
    const auto at = [](const brep::Body& b, double degrees) { return up(roll(b, degrees - 90.0)); };
    add("oil tank", at(cylinderAlongX(70.0, 200.0, 700.0, 0.0, 1170.0), 210.0), kChrome);
    for (const double x : {300.0, 600.0}) add("oil tank strap", at(brep::makeBox({30.0, 160.0, 20.0}, {x, 0.0, 1100.0}), 210.0), kBlack);
    add("oil filler cap", at(brep::makeCylinder(22.0, 30.0).translated({250.0, 0.0, 1235.0}), 210.0), kRed);
    add("engine controller", at(brep::makeBox({420.0, 260.0, 100.0}, {450.0, 0.0, 1150.0}), 330.0), kCaseDark);
    for (int k = 0; k < 9; ++k) {
        add("controller fin", at(brep::makeBox({400.0, 6.0, 24.0}, {450.0, -112.0 + 28.0 * k, 1212.0}), 330.0), kCaseDark);
    }
    for (const double x : {300.0, 380.0, 600.0}) add("controller connector", at(cylinderAlongY(20.0, -150.0, -130.0, x, 1150.0), 330.0), kBlack);
}

// ---- pylon and mounts

void pylon() {
    std::printf("pylon\n");
    add("pylon", up(alongY({{300.0, 1268.0}, {300.0, 1430.0}, {1200.0, 1660.0}, {3600.0, 1710.0}, {3900.0, 1560.0}, {3700.0, 1350.0}, {3450.0, 698.0},
                             {2850.0, 700.0}, {2760.0, 1013.0}, {2200.0, 1121.0}, {1300.0, 1257.0}},
                            -110.0, 110.0)),
        kPylon);
    add("front mount beam", up(brep::makeBox({200.0, 260.0, 40.0}, {850.0, 0.0, 1250.0})), kSteel);
    for (const double y : {-80.0, 80.0}) add("front mount link", up(brep::makeCylinder(16.0, 160.0).translated({850.0, y, 1090.0})), kSteel);
    add("upper bifurcation", up(brep::makeBox({500.0, 120.0, 300.0}, {2450.0, 0.0, 840.0})), kCowl);
    for (const double y : {-50.0, 50.0}) add("rear mount link", up(brep::makeCylinder(16.0, 160.0).translated({2470.0, y, 535.0})), kSteel);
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
std::vector<Painted> only(const std::vector<Painted>& painted, std::initializer_list<const char*> words) {
    std::vector<Painted> kept;
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool in = false;
        for (const char* w : words) in = in || items[i].name.find(w) != std::string::npos;
        if (in) kept.push_back(painted[i]);
    }
    return kept;
}
std::size_t countOf(const char* name) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name == name ? 1 : 0;
    return n;
}
std::size_t countStarting(const char* prefix) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name.rfind(prefix, 0) == 0 ? 1 : 0;
    return n;
}

const std::initializer_list<const char*> kGearboxParts{"gear", "planet", "carrier rear", "LP shaft", "No. 2", "fan shaft", "flexible mount", "booster drive"};
const std::initializer_list<const char*> kReverserParts{"cascade", "drag link", "reverser", "bypass duct"};
const std::initializer_list<const char*> kOverGearbox{"fan cowl", "inlet", "hinge", "latch"};

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kFront{"turbofan_fan.png", {-300.0, -100.0, kZc}, 3900.0, -28.0, 8.0};
const Look kGearbox{"turbofan_gearbox.png", {420.0, -80.0, kZc + 120.0}, 1150.0, -62.0, 30.0};
const Look kCore{"turbofan_core.png", {1650.0, -150.0, kZc + 280.0}, 1900.0, -100.0, 32.0};
const Look kCombustor{"turbofan_combustor.png", {1950.0, -120.0, kZc + 330.0}, 900.0, -110.0, 30.0};
const Look kTurbine{"turbofan_turbine.png", {2650.0, -200.0, kZc + 380.0}, 1300.0, -80.0, 30.0};
const Look kReverser{"turbofan_reverser.png", {1650.0, 0.0, kZc}, 4300.0, -105.0, 22.0};
const Look kAccessories{"turbofan_accessories.png", {450.0, -200.0, kZc - 1150.0}, 1500.0, -70.0, 6.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创齿轮传动涡扇发动机 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text,
                  "把 %zu 个零件按装配顺序装上去:展示架、轴与轴承、齿轮箱、风扇、风扇机匣、增压级、高压压气机、燃烧室、高压涡轮、低压涡轮、短舱与反推、附件、吊挂",
                  items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:%zu 片宽弦风扇叶片,每片由十一个扭转的翼型截面放样而成,插在风扇盘的燕尾榫槽里", fanBlades);
    shot(kFront, text, 7.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:风扇齿轮箱:太阳轮带动 5 个行星轮(各 %zu 根滚子),98 齿内齿圈剖开四分之一,驱动风扇轴",
                  countOf("planet roller") / 5);
    shot(kGearbox, text, 7.0, only(painted, kGearboxParts));
    std::snprintf(text, sizeof text, "★ 高光:高压压气机 8 级,%zu 片动叶、%zu 片静叶;前四排是可调静叶,每片都有摇臂、销子和联动环",
                  countOf("HPC blade"), countOf("HPC vane") + countOf("HPC inlet guide vane"));
    shot(kCore, text, 7.0, painted);
    shot(kCombustor, "燃烧室:环形火焰筒开 20 个旋流器孔和两排掺混孔,20 个燃油喷嘴从机匣外伸进来", 5.5, painted);
    std::snprintf(text, sizeof text, "★ 高光:高压涡轮 2 级、低压涡轮 4 级,共 %zu 片涡轮叶片和 %zu 片导向叶片", countOf("HPT blade") + countOf("LPT blade"),
                  countOf("HPT nozzle vane") + countOf("LPT vane"));
    shot(kTurbine, text, 7.0, painted);
    std::snprintf(text, sizeof text, "反推装置(其余零件暂时隐去,剖开处已移去):%zu 组叶栅共 %zu 片导流叶片,%zu 根阻流门拉杆,%zu 个作动筒", countOf("cascade vane") / 12,
                  countOf("cascade vane"), countOf("drag link"), countOf("reverser actuator"));
    shot(kReverser, text, 6.0, only(painted, kReverserParts));
    shot(kAccessories, "附件齿轮箱(风扇整流罩暂时移开):起动发电机、燃油泵、滑油泵、液压泵、永磁发电机,旁边是滑油箱", 6.0, without(painted, kOverGearbox));

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "turbofan", painted, text);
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
        stand();
        ++group;
        shafts();
        gearbox();
        ++group;
        fan();
        ++group;
        fanCase();
        ++group;
        compressors();
        ++group;
        combustor();
        ++group;
        turbines();
        ++group;
        nacelle();
        ++group;
        accessories();
        ++group;
        pylon();
        std::printf("  %zu blades, %zu vanes, %zu variable vanes, %zu roots left loose\n", bladeCount, vaneCount, variableVanes, looseRoots);
        std::printf("  reverser: %zu cascade vanes, %zu blocker doors, %zu actuators\n", countOf("cascade vane"), countOf("blocker door"),
                    countOf("reverser actuator"));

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/turbofan.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/turbofan_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/turbofan.stl");
        std::printf("[%6.1f s] wrote turbofan.step and turbofan.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.2 * std::max(box.second.x - box.first.x, box.second.y - box.first.y);
        const Shadow shadow = castShadow(painted, -10.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("turbofan.png", middle, across, -58.0, 22.0);
        view("turbofan_high.png", middle, 1.3 * across, -40.0, 45.0);
        view("turbofan_side.png", middle, across, 120.0, 20.0);
        const std::vector<Painted> gearboxOnly = only(painted, kGearboxParts);
        const std::vector<Painted> uncowled = without(painted, kOverGearbox);
        const std::vector<Painted> reverserOnly = only(painted, kReverserParts);
        for (const Look* l : {&kFront, &kGearbox, &kCore, &kCombustor, &kTurbine, &kReverser, &kAccessories}) {
            const std::vector<Painted>* parts = l == &kGearbox ? &gearboxOnly : l == &kAccessories ? &uncowled : l == &kReverser ? &reverserOnly : nullptr;
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, parts);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 3000.0});
            makeAssemblyFilm(directory, "turbofan", painted, assemblyOrder(), from, middle, across, 60.0, -80.0, -40.0, 24.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "turbofan", painted, -10.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

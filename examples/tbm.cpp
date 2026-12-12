// An original earth pressure balance tunnel boring machine, every part an
// exact B-Rep solid, its shield and lining opened at one quarter: a
// cutterhead of disc cutters and scrapers round six muck openings; a front
// shield with its pressure bulkhead and man lock; a three-row roller main
// bearing, an internal ring gear and eight pinions with their gearboxes and
// motors; a middle shield with twelve articulation and sixteen thrust
// cylinders; a ring erector placing a segment; a tail shield with three rows
// of brush seals; seven rings of bolted concrete segments; a screw conveyor
// with its flights in sight through the opened casing; and the backup gantry
// on rails: belt conveyor, hydraulic power pack, grout tanks, operator cabin,
// transformer, cabinets, water tank, cable reel and the ventilation duct.
//
//   cad_tbm <out directory>
//
// Writes tbm.step, tbm.stl, pictures and three films: the making (tbm_film.mp4
// and its captions), the machine put together, going round it.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <initializer_list>
#include <string>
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
const Vec3 kHead{0.92, 0.70, 0.12}, kShield{0.22, 0.40, 0.58}, kSteel{0.62, 0.64, 0.68}, kChrome{0.86, 0.87, 0.90},
    kBlack{0.13, 0.135, 0.15}, kRubber{0.08, 0.08, 0.09}, kConcrete{0.70, 0.69, 0.66}, kGantry{0.93, 0.50, 0.10},
    kRail{0.36, 0.31, 0.28}, kMotor{0.15, 0.45, 0.35}, kCabin{0.86, 0.87, 0.85}, kTransformer{0.42, 0.50, 0.42},
    kHydraulic{0.20, 0.30, 0.58}, kCarbide{0.30, 0.30, 0.34}, kCopper{0.80, 0.42, 0.20}, kRed{0.85, 0.10, 0.10},
    kAmber{0.98, 0.65, 0.05}, kGreen{0.15, 0.70, 0.25}, kScreen{0.10, 0.20, 0.30}, kBrush{0.30, 0.32, 0.36},
    kTank{0.80, 0.80, 0.76}, kDuct{0.88, 0.82, 0.30};

// ---- the making, for the film

Making making{{
                  {"cutterhead", "刀盘", "一张实心圆盘", kHead},
                  {"main drive ring gear", "主驱动内齿圈", "一个圆环", kSteel},
                  {"main bearing outer ring", "主轴承外圈", "一个圆环", kSteel},
                  {"front shield", "前盾", "一段钢筒", kShield},
                  {"middle shield", "中盾", "一段钢筒", kShield},
                  {"lining segment", "管片", "一整环", kConcrete},
                  {"screw conveyor casing", "螺旋输送机外壳", "一根长钢管", kGantry},
                  {"hydraulic tank", "液压油箱", "一个方块", kHydraulic},
                  {"operator cabin", "司机室", "一个方块", kCabin},
                  {"transformer tank", "变压器油箱", "一个方块", kTransformer},
              },
              {
                  {"chamfer the gauge edge", "外缘倒斜角"},
                  {"centre hub", "合并中心轮毂"},
                  {"six muck openings", "开六个出渣口"},
                  {"cutter housings", "铣出滚刀刀座"},
                  {"cut the tooth spaces", "逐个切出 120 个齿槽"},
                  {"chamfer the outside", "外圆倒角"},
                  {"roller raceways", "车出三排滚子滚道"},
                  {"bolt holes", "钻 36 个螺栓孔"},
                  {"quarter cut away", "剖去四分之一"},
                  {"pressure bulkhead", "合并承压隔板"},
                  {"drive opening", "镗出主驱动孔"},
                  {"screw conveyor port", "开螺旋输送机进料口"},
                  {"man lock door", "开人闸门洞"},
                  {"pressure sensor ports", "钻 5 个土压传感器孔"},
                  {"stiffening ring", "合并加强环"},
                  {"thrust ring", "合并推进油缸支撑环"},
                  {"gasket grooves", "车出两端止水槽"},
                  {"cut to one sixth", "切成六分之一"},
                  {"bolt pockets", "铣出 8 个螺栓手孔"},
                  {"flanges", "合并三道法兰"},
                  {"discharge opening", "开出料口"},
                  {"cut open along the side", "沿侧面剖开"},
                  {"round the corners R40", "四条竖棱倒圆 R40"},
                  {"hollow it out", "抽壳,壁厚 6"},
                  {"hollow out the room", "抽壳成壁厚 30 的房间"},
                  {"windows", "开前窗和侧窗"},
                  {"door", "开门"},
                  {"round the corners R30", "四条竖棱倒圆 R30"},
                  {"thirty cooling fins", "合并 30 片散热片"},
              },
              {
                  {"cutterhead", "six muck openings"},
                  {"cutterhead", "cutter housings"},
                  {"main drive ring gear", "cut the tooth spaces"},
                  {"main bearing outer ring", "roller raceways"},
                  {"front shield", "pressure bulkhead"},
                  {"lining segment", "cut to one sixth"},
                  {"screw conveyor casing", "cut open along the side"},
                  {"transformer tank", "thirty cooling fins"},
              }};

// ---- placing: the machine's axis runs along x at y = 0, z = kZc; parts
// round it are made on the x axis (z = 0) and raised with up(). Angles about
// the axis are in degrees from +y towards +z.

const double kZc = 2250.0;
brep::Body up(const brep::Body& b) { return b.translated({0.0, 0.0, kZc}); }
// Made on z, turned to lie along x (z goes to +x), or along -x.
brep::Body toX(const brep::Body& b) { return b.rotated(kY, kPi / 2.0); }
brep::Body toMinusX(const brep::Body& b) { return b.rotated(kY, -kPi / 2.0); }
// Turned about the x axis: +y towards +z.
brep::Body roll(const brep::Body& b, double degrees) { return b.rotated(kX, radians(degrees)); }
Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }

// A tube about the x axis.
brep::Body tube(double r0, double r1, double x0, double x1) {
    return toX(brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, x1 - x0}, {r0, x1 - x0}})).translated({x0, 0.0, 0.0});
}
// The quarter opened for the view: towards -y, above the axis.
brep::Body quarter(double x0, double x1) { return brep::makeBox({x1 - x0, 3000.0, 3000.0}, {0.5 * (x0 + x1), -1500.0, 1500.0}); }
bool inQuarter(double degrees) {
    const double a = std::fmod(std::fmod(degrees, 360.0) + 360.0, 360.0);
    return a > 90.0 && a < 180.0;
}

// A socket head cap screw of diameter d, its head on z = 0..d, shank down.
brep::Body screw(double d, double length) { return gm::capScrew(0.5 * d, length, 0.8 * d, d, 0.75 * d); }

// A body of revolution on z with fins: radius r, fins out to `fin`.
brep::Body finned(double r, double fin, double length, int fins) {
    std::vector<Vec2> p{{0.0, 0.0}, {r, 0.0}};
    for (int k = 0; k < fins; ++k) {
        const double z = length * (k + 0.5) / fins - 6.0;
        for (const Vec2& q : {Vec2{r, z}, Vec2{fin, z}, Vec2{fin, z + 12.0}, Vec2{r, z + 12.0}}) p.push_back(q);
    }
    p.push_back({r, length});
    p.push_back({0.0, length});
    return brep::revolve(p);
}

// A gear made on z, turned so that it lies along x from x0 with a tooth
// along the angle w (degrees, about x from +y towards +z).
brep::Body gearOnX(const brep::Body& g, double w, double x0, double y, double z) {
    return g.rotated(kUp, radians(w + 90.0)).rotated(kY, kPi / 2.0).translated({x0, y, z});
}
// How far to turn a gear of n2 teeth at angle `towards` (degrees) from a
// gear of n1 turned by r1, so that their teeth mesh (external gears).
double mate(double r1, int n1, double towards, int n2) { return towards + 180.0 + (towards - r1) * n1 / n2 + 180.0 / n2; }

// The planetary gear motor of gearmotor.hpp (built once), scaled by s, the
// end of its output shaft at `end`, the shaft pointing along `shaft`, its
// terminal box towards `box`.
std::vector<gm::Part> motorParts;
std::size_t gearMotors = 0;
void gearMotor(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& box) {
    if (motorParts.empty()) motorParts = gm::build();
    const Vec3 z = shaft.normalized();
    const Vec3 x = (box - z * dot(box, z)).normalized() * -1.0;
    const Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const gm::Part& p : motorParts) {
        if (p.name.find("foot") != std::string::npos) continue;
        add(name + ": " + p.name, p.body.transformed(m), p.colour);
    }
    ++gearMotors;
}
std::size_t motorPartCount() {
    std::size_t n = 0;
    for (const gm::Part& p : motorParts) n += p.name.find("foot") == std::string::npos ? 1 : 0;
    return n;
}

std::vector<Vec2> circle(double r, int n) {
    std::vector<Vec2> c;
    for (int k = 0; k < n; ++k) c.push_back(polar2(r, 360.0 * k / n));
    return c;
}

// ---- the cutterhead: its face at x = -500, a hub out to x = -640

struct Seat {
    double r, angle, face;
};

// Where the disc cutters sit: four in the hub, then a track every 90 mm out
// to the gauge, each on the first spoke (at 60 k degrees; inside the
// openings, at 30 + 60 k too) with room for it, a second cutter on the
// outer tracks and a third near the gauge. Two seats clash when their
// pockets (320 radial by 460 across) would overlap.
std::vector<Seat> cutterSeats() {
    std::vector<Seat> seats{{180.0, 0.0, -640.0}, {180.0, 180.0, -640.0}, {420.0, 90.0, -640.0}, {420.0, 270.0, -640.0}};
    const auto corners = [](double r, double a) {
        std::vector<Vec2> c;
        for (const auto& [u, v] : {std::pair{-170.0, -240.0}, {170.0, -240.0}, {170.0, 240.0}, {-170.0, 240.0}}) {
            const Vec2 radial = polar2(1.0, a), across{-radial.y, radial.x};
            c.push_back({radial.x * (r + u) + across.x * v, radial.y * (r + u) + across.y * v});
        }
        return c;
    };
    // Separating axes of two rectangles.
    const auto overlap = [](const std::vector<Vec2>& a, const std::vector<Vec2>& b) {
        for (const std::vector<Vec2>* poly : {&a, &b}) {
            for (std::size_t i = 0; i < 4; ++i) {
                const Vec2 e{(*poly)[(i + 1) % 4].x - (*poly)[i].x, (*poly)[(i + 1) % 4].y - (*poly)[i].y};
                const Vec2 n{-e.y, e.x};
                double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
                for (const Vec2& p : a) a0 = std::min(a0, n.x * p.x + n.y * p.y), a1 = std::max(a1, n.x * p.x + n.y * p.y);
                for (const Vec2& p : b) b0 = std::min(b0, n.x * p.x + n.y * p.y), b1 = std::max(b1, n.x * p.x + n.y * p.y);
                if (a1 < b0 || b1 < a0) return false;
            }
        }
        return true;
    };
    const auto fits = [&](double r, double a) {
        const std::vector<Vec2> mine = corners(r, a);
        for (const Seat& s : seats) {
            if (overlap(mine, corners(s.r, s.angle))) return false;
        }
        return true;
    };
    std::vector<double> tracks;
    for (int k = 0; k < 15; ++k) tracks.push_back(640.0 + 90.0 * k);
    for (int k = 6; k < 15; ++k) tracks.push_back(640.0 + 90.0 * k);
    for (int k = 11; k < 15; ++k) tracks.push_back(640.0 + 90.0 * k);
    const auto used = [&](double a) {
        int n = 0;
        for (const Seat& s : seats) n += std::abs(s.angle - a) < 1e-9 ? 1 : 0;
        return n;
    };
    for (const double r : tracks) {
        std::vector<double> angles;
        for (int t = 0; t < 6; ++t) angles.push_back(60.0 * t);
        if (r + 160.0 < 1000.0) {
            for (int t = 0; t < 6; ++t) angles.push_back(30.0 + 60.0 * t);
        }
        std::stable_sort(angles.begin(), angles.end(), [&](double a, double b) { return used(a) < used(b); });
        for (const double a : angles) {
            if (fits(r, a)) {
                seats.push_back({r, a, -500.0});
                break;
            }
        }
    }
    return seats;
}

// A muck opening centred on `c` degrees, 30 degrees wide, r 1000..1850.
std::vector<Vec2> opening(double c) {
    std::vector<Vec2> p;
    for (int k = 0; k <= 6; ++k) p.push_back(polar2(1850.0, c - 15.0 + 5.0 * k));
    for (int k = 0; k <= 3; ++k) p.push_back(polar2(1000.0, c + 15.0 - 10.0 * k));
    return p;
}

std::size_t discCutters = 0, scrapers = 0;

void cutterhead() {
    std::printf("cutterhead\n");
    const char* n = "cutterhead";
    const std::vector<Seat> seats = cutterSeats();
    discCutters = seats.size();
    std::printf("  %zu disc cutters\n", seats.size());
    brep::Body h = cylinderAlongX(2190.0, -500.0, -100.0, 0.0, 0.0);
    h = step(n, "chamfer the gauge edge", h, [](const brep::Body& x) { return brep::chamfer(x, circlesAtX(x, 2190.0, -500.0), 60.0); });
    h = step(n, "centre hub", h, [](const brep::Body& x) { return x | cylinderAlongX(520.0, -640.0, -480.0, 0.0, 0.0); });
    h = step(n, "six muck openings", h, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 6; ++k) y = y - alongX(opening(30.0 + 60.0 * k), -520.0, -80.0);
        return y;
    });
    h = step(n, "cutter housings", h, [&](const brep::Body& x) {
        brep::Body y = x;
        for (const Seat& s : seats) {
            const double x0 = s.face - 10.0, x1 = s.face < -600.0 ? -280.0 : -140.0;
            y = y - roll(brep::makeBox({x1 - x0, 320.0, 460.0}, {0.5 * (x0 + x1), s.r, 0.0}), s.angle);
        }
        return y;
    });
    add("cutterhead", up(h), kHead);

    // The disc cutters: a 17-inch ring on a hub and shaft, held at both
    // ends by saddle blocks and wedge screws. Made with the shaft along +y.
    const brep::Body ring = brep::revolve({{150.0, -40.0}, {190.0, -40.0}, {216.0, -10.0}, {216.0, 10.0}, {190.0, 40.0}, {150.0, 40.0}})
                                .rotated(kX, -kPi / 2.0);
    const brep::Body hub = brep::revolve({{60.0, -55.0}, {150.0, -55.0}, {150.0, 55.0}, {60.0, 55.0}}).rotated(kX, -kPi / 2.0);
    const brep::Body shaft = brep::revolve({{0.0, -165.0}, {60.0, -165.0}, {60.0, 165.0}, {0.0, 165.0}}).rotated(kX, -kPi / 2.0);
    const brep::Body block = brep::makeBox({140.0, 50.0, 150.0}, {60.0, 0.0, 0.0});
    const brep::Body wedge = toMinusX(screw(20.0, 110.0));
    for (const Seat& s : seats) {
        const double xc = s.face - 90.0 + 216.0;
        const auto put = [&](const brep::Body& b, const Vec3& at) { return up(roll(b.translated(at), s.angle)); };
        add("disc cutter ring", put(ring, {xc, s.r, 0.0}), kCarbide);
        add("disc cutter hub", put(hub, {xc, s.r, 0.0}), kSteel);
        add("disc cutter shaft", put(shaft, {xc, s.r, 0.0}), kChrome);
        for (const double e : {-140.0, 140.0}) {
            add("cutter saddle block", put(block, {xc, s.r + e, 0.0}), kSteel);
            add("wedge screw", put(wedge, {xc - 10.0, s.r + e, 0.0}), kBlack);
        }
    }

    // Scrapers along both edges of every opening, three tungsten carbide
    // teeth and two screws each.
    const brep::Body scraper = brep::makeBox({100.0, 220.0, 50.0});
    const brep::Body tooth = brep::makeBox({30.0, 50.0, 22.0});
    const brep::Body scraperScrew = toMinusX(screw(16.0, 60.0));
    for (int k = 0; k < 6; ++k) {
        const double c = 30.0 + 60.0 * k;
        for (const double side : {-1.0, 1.0}) {
            const double edge = c + 15.0 * side, s = -side;  // the opening lies at -side of the edge
            for (const double r : {1150.0, 1450.0, 1750.0}) {
                const auto put = [&](const brep::Body& b, const Vec3& at) { return up(roll(b.translated(at), edge)); };
                add("scraper", put(scraper, {-520.0, r, s * 25.0}), kSteel);
                ++scrapers;
                for (const double d : {-70.0, 0.0, 70.0}) add("scraper tooth", put(tooth, {-585.0, r + d, s * 38.0}), kCarbide);
                for (const double d : {-60.0, 60.0}) add("scraper screw", put(scraperScrew, {-570.0, r + d, s * 25.0}), kBlack);
            }
        }
    }
    // Behind it: mixing arms, the drum to the main bearing, the rotary joint.
    for (int k = 0; k < 4; ++k) add("mixing arm", up(roll(brep::makeBox({350.0, 150.0, 150.0}, {75.0, 1300.0, 0.0}), 15.0 + 90.0 * k)), kHead);
    add("cutterhead drum", up(tube(860.0, 900.0, -110.0, 580.0) - quarter(-120.0, 590.0)), kHead);
    add("rotary joint", up(cylinderAlongX(180.0, -110.0, 360.0, 0.0, 0.0)), kSteel);
    add("rotary joint housing", up(tube(180.0, 240.0, 200.0, 360.0)), kBlack);
}

// ---- the front shield, main bearing and main drive

void frontShield() {
    std::printf("front shield\n");
    const char* n = "front shield";
    const Vec2 lock{1100.0, 1200.0};
    brep::Body s = tube(2150.0, 2200.0, 0.0, 2400.0);
    s = step(n, "pressure bulkhead", s, [](const brep::Body& x) { return x | tube(0.0, 2170.0, 500.0, 580.0); });
    s = step(n, "drive opening", s, [](const brep::Body& x) { return x - cylinderAlongX(905.0, 450.0, 650.0, 0.0, 0.0); });
    s = step(n, "screw conveyor port", s, [](const brep::Body& x) { return x - cylinderAlongX(315.0, 450.0, 650.0, 0.0, -1565.0); });
    s = step(n, "man lock door", s, [&](const brep::Body& x) { return x - cylinderAlongX(330.0, 450.0, 650.0, lock.x, lock.y); });
    s = step(n, "pressure sensor ports", s, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double a : {30.0, 90.0, 150.0, 210.0, 330.0}) {
            const Vec2 p = polar2(1400.0, a);
            y = y - cylinderAlongX(25.0, 450.0, 650.0, p.x, p.y);
        }
        return y;
    });
    s = step(n, "stiffening ring", s, [](const brep::Body& x) { return x | tube(1950.0, 2170.0, 1950.0, 2030.0); });
    s = step(n, "quarter cut away", s, [](const brep::Body& x) { return x - quarter(-10.0, 2410.0); });
    add("front shield", up(s), kShield);

    for (const double a : {30.0, 90.0, 150.0, 210.0, 330.0}) {
        const Vec2 p = polar2(1400.0, a);
        add("earth pressure sensor", up(cylinderAlongX(25.0, 500.0, 600.0, p.x, p.y)), kBlack);
        add("sensor flange", up(cylinderAlongX(45.0, 580.0, 600.0, p.x, p.y)), kSteel);
    }
    // The man lock: a chamber behind the bulkhead, its door at the far end.
    add("man lock chamber", up(tube(360.0, 380.0, 580.0, 1880.0).translated({0.0, lock.x, lock.y})), kShield);
    add("man lock end plate", up(cylinderAlongX(380.0, 1880.0, 1900.0, lock.x, lock.y) - cylinderAlongX(280.0, 1870.0, 1910.0, lock.x, lock.y)),
        kShield);
    add("man lock door", up(cylinderAlongX(300.0, 1900.0, 1930.0, lock.x, lock.y)), kSteel);
    add("man lock window", up(cylinderAlongX(60.0, 1930.0, 1940.0, lock.x, lock.y + 120.0)), kScreen);
    add("man lock handle", up(brep::makeBox({30.0, 160.0, 30.0}, {1945.0, lock.x, lock.y - 120.0})), kBlack);
    for (const double dz : {-180.0, 180.0}) add("man lock hinge", up(brep::makeBox({60.0, 50.0, 90.0}, {1915.0, lock.x - 315.0, lock.y + dz})), kBlack);
}

void mainDrive() {
    std::printf("main bearing and drive\n");
    // The bearing: an outer ring on the bulkhead, an inner ring turning with
    // the cutterhead, three rows of rollers between them, x 580..840.
    const auto grooves = [] {
        return tube(1013.0, 1097.0, 28.0, 72.0) | tube(1013.0, 1097.0, 188.0, 232.0) | tube(1035.0, 1075.0, 100.0, 160.0);
    };
    const auto holes = [](double r) {
        return [r](const brep::Body& x) {
            brep::Body y = x;
            for (int k = 0; k < 36; ++k) {
                const Vec2 p = polar2(r, 5.0 + 10.0 * k);
                y = y - cylinderAlongX(11.0, -10.0, 270.0, p.x, p.y);
            }
            return y;
        };
    };
    const auto cut = [](const brep::Body& x) { return x - quarter(-10.0, 270.0); };
    const char* n = "main bearing outer ring";
    brep::Body outer = tube(1057.0, 1160.0, 0.0, 260.0);
    outer = step(n, "roller raceways", outer, [&](const brep::Body& x) { return x - grooves(); });
    outer = step(n, "bolt holes", outer, holes(1110.0));
    outer = step(n, "quarter cut away", outer, cut);
    add("main bearing outer ring", up(outer.translated({580.0, 0.0, 0.0})), kSteel);
    n = "main bearing inner ring";
    brep::Body inner = tube(900.0, 1053.0, 0.0, 260.0);
    inner = step(n, "roller raceways", inner, [&](const brep::Body& x) { return x - grooves(); });
    inner = step(n, "bolt holes", inner, holes(950.0));
    inner = step(n, "quarter cut away", inner, cut);
    add("main bearing inner ring", up(inner.translated({580.0, 0.0, 0.0})), kSteel);
    const brep::Body axial = cylinderAlongY(21.0, 1015.0, 1095.0, 0.0, 0.0);
    const brep::Body radial = cylinderAlongX(19.0, -28.0, 28.0, 1055.0, 0.0);
    for (int k = 0; k < 136; ++k) {
        for (const double x : {630.0, 790.0}) add("axial roller", up(roll(axial.translated({x, 0.0, 0.0}), 360.0 * k / 136)), kChrome);
    }
    for (int k = 0; k < 150; ++k) add("radial roller", up(roll(radial.translated({710.0, 0.0, 0.0}), 360.0 * k / 150)), kChrome);
    // Bolts: the outer ring from the chamber side through the bulkhead.
    const brep::Body ringBolt = toMinusX(screw(20.0, 330.0));
    for (int k = 0; k < 36; ++k) {
        const double a = 5.0 + 10.0 * k;
        if (inQuarter(a)) continue;
        const Vec2 p = polar2(1110.0, a);
        add("main bearing bolt", up(ringBolt.translated({500.0, p.x, p.y})), kBlack);
    }

    // The ring gear on the inner ring, eight pinions inside it.
    ++group;
    const brep::Body ringGear = gm::ringGear("main drive ring gear", 120, 12.0, 120.0, 1000.0);
    add("main drive ring gear", up(gearOnX(ringGear, 0.0, 840.0, 0.0, 0.0)), kSteel);
    const brep::Body gearBolt = toX(screw(20.0, 140.0));
    for (int k = 0; k < 36; ++k) {
        const Vec2 p = polar2(950.0, 5.0 + 10.0 * k);
        add("ring gear bolt", up(gearBolt.translated({960.0, p.x, p.y})), kBlack);
    }
    add("drive housing", up(tube(1100.0, 1150.0, 840.0, 1040.0) - quarter(830.0, 1050.0)), kShield);
    brep::Body plate = tube(450.0, 1150.0, 1040.0, 1080.0);
    plate = step("motor plate", "eight gearbox holes", plate, [](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j < 8; ++j) {
            const Vec2 p = polar2(630.0, 45.0 * j);
            y = y - cylinderAlongX(160.0, 1030.0, 1090.0, p.x, p.y);
        }
        return y - quarter(1030.0, 1090.0);
    });
    add("motor plate", up(plate), kShield);

    // Each pinion is driven by a planetary gear motor: the one of
    // gearmotor.hpp, 1.6 times its size, its output shaft in the pinion and
    // its terminal box outwards.
    const brep::Body pinion = gm::spurGear("drive pinion", 15, 12.0, 120.0, 40.0);
    for (int j = 0; j < 8; ++j) {
        const double a = 45.0 * j;
        const Vec2 p = polar2(630.0, a);
        add("drive pinion", up(gearOnX(pinion, a, 840.0, p.x, p.y)), kChrome);
        gearMotor("main drive motor", 1.6, {900.0, p.x, kZc + p.y}, {-1.0, 0.0, 0.0}, {0.0, p.x, p.y});
    }
}

// ---- the middle shield: articulation, thrust cylinders, the erector

const double kSegmentFrom = 112.5;  // the segment being placed spans 60 degrees from here

void middleShield() {
    std::printf("middle shield\n");
    const char* n = "middle shield";
    brep::Body s = tube(2150.0, 2200.0, 2400.0, 4600.0);
    s = step(n, "thrust ring", s, [](const brep::Body& x) { return x | tube(1780.0, 2170.0, 2600.0, 2660.0); });
    s = step(n, "quarter cut away", s, [](const brep::Body& x) { return x - quarter(2390.0, 4610.0); });
    add("middle shield", up(s), kShield);

    // Twelve articulation cylinders across the joint to the front shield.
    for (int k = 0; k < 12; ++k) {
        const double a = 30.0 * k;
        const auto put = [&](const brep::Body& b) { return up(roll(b, a)); };
        add("articulation cylinder", put(cylinderAlongX(55.0, 2080.0, 2380.0, 1990.0, 0.0)), kHydraulic);
        add("articulation rod", put(cylinderAlongX(32.0, 2380.0, 2590.0, 1990.0, 0.0)), kChrome);
        add("articulation lug", put(brep::makeBox({40.0, 120.0, 120.0}, {2060.0, 1990.0, 0.0})), kSteel);
        add("articulation lug", put(brep::makeBox({20.0, 120.0, 120.0}, {2590.0, 1990.0, 0.0})), kSteel);
    }

    // Sixteen thrust cylinders on the thrust ring, pushing on the last ring
    // at x = 5200; the three where the segment goes in are drawn back.
    const brep::Body barrel = toX(brep::revolve({{0.0, 0.0}, {105.0, 0.0}, {105.0, 40.0}, {95.0, 40.0}, {95.0, 1200.0}, {105.0, 1200.0},
                                                 {105.0, 1240.0}, {0.0, 1240.0}}));
    for (int k = 0; k < 16; ++k) {
        const double a = 11.25 + 22.5 * k;
        const bool back = a > kSegmentFrom && a < kSegmentFrom + 60.0;
        const double end = back ? 3920.0 : 5060.0;
        const auto put = [&](const brep::Body& b) { return up(roll(b, a)); };
        add("thrust cylinder", put(barrel.translated({2660.0, 1990.0, 0.0})), kHydraulic);
        add("thrust rod", put(cylinderAlongX(65.0, 3900.0, end, 1990.0, 0.0)), kChrome);
        add("thrust rod ball", put(brep::makeSphere(75.0).translated({end + 20.0, 1990.0, 0.0})), kChrome);
        add("thrust shoe", put(brep::makeBox({60.0, 220.0, 320.0}, {end + 110.0, 1990.0, 0.0})), kSteel);
        for (const double x : {2750.0, 3820.0}) {
            add("hose fitting", put(brep::makeBox({40.0, 40.0, 40.0}, {x, 1875.0, 0.0})), kBrush);
            const brep::Path hose =
                brep::Path({x, 1855.0, 0.0}, {0.0, -1.0, 0.0}).line(15.0).arc(60.0, kPi / 2.0, {-1.0, 0.0, 0.0}).line(x - 60.0 - 2660.0);
            add("hydraulic hose", put(brep::sweepCircle(12.0, hose)), kRubber);
        }
    }
}

void erector() {
    std::printf("erector\n");
    ++group;
    add("erector ring", up(tube(1400.0, 1650.0, 3500.0, 3620.0)), kGantry);
    // A gear rim of 196 teeth, module 16, turned by two pinions at the top.
    const brep::Body rim = brep::extrude(gm::gearOutline(196, 16.0, false), 50.0, {circle(1450.0, 96)});
    add("erector gear rim", up(gearOnX(rim, 0.0, 3620.0, 0.0, 0.0)), kSteel);
    const brep::Body pinion = gm::spurGear("erector pinion", 16, 16.0, 50.0, 30.0);
    for (const double a : {75.0, 105.0}) {
        const Vec2 c = polar2(1696.0, a);
        add("erector pinion", up(gearOnX(pinion, mate(0.0, 196, a, 16), 3620.0, c.x, c.y)), kChrome);
        gearMotor("erector drive", 0.9, {3645.0, c.x, kZc + c.y}, {-1.0, 0.0, 0.0}, {0.0, -c.x, -c.y});
    }
    // Eight rollers carry the ring, each on an axle between two brackets.
    for (int k = 0; k < 8; ++k) {
        const double a = 22.5 + 45.0 * k;
        const auto put = [&](const brep::Body& b) { return up(roll(b, a)); };
        add("erector roller", put(cylinderAlongX(60.0, 3505.0, 3615.0, 1710.0, 0.0)), kSteel);
        add("roller axle", put(cylinderAlongX(20.0, 3470.0, 3650.0, 1710.0, 0.0)), kChrome);
        for (const double x : {3485.0, 3635.0}) add("roller bracket", put(brep::makeBox({30.0, 450.0, 100.0}, {x, 1925.0, 0.0})), kShield);
    }
    // The arm: a bracket on the ring, two beams to the gripper under the
    // segment being placed.
    const double arm = 135.0;
    const auto put = [&](const brep::Body& b) { return up(roll(b, arm)); };
    add("erector arm bracket", put(brep::makeBox({120.0, 260.0, 300.0}, {3560.0, 1780.0, 0.0})), kGantry);
    for (const double t : {-100.0, 100.0}) add("erector arm beam", put(brep::makeBox({1300.0, 140.0, 80.0}, {4270.0, 1780.0, t})), kGantry);
    add("erector gripper", put(brep::makeBox({600.0, 40.0, 400.0}, {4600.0, 1880.0, 0.0})), kSteel);
    for (const double t : {-140.0, 140.0}) add("erector gripper cylinder", put(cylinderAlongX(35.0, 4300.0, 4580.0, 1830.0, t)), kHydraulic);
}

// ---- the tail and the lining

void tailShield() {
    std::printf("tail shield\n");
    ++group;
    add("tail shield", up(tube(2150.0, 2190.0, 4600.0, 7200.0) - quarter(4590.0, 7210.0)), kShield);
    // Three rows of brush seals against the rings.
    const brep::Body brush = brep::makeBox({100.0, 45.0, 105.0}, {0.0, 2125.0, 0.0});
    for (const double x : {6550.0, 6730.0, 6910.0}) {
        for (int k = 0; k < 120; ++k) add("tail brush seal", up(roll(brush.translated({x, 0.0, 0.0}), 3.0 * k + 1.5)), kBrush);
    }
    // Grout lines along the tail, ending before the brushes.
    for (const double a : {45.0, 225.0, 315.0}) {
        const Vec2 p = polar2(2125.0, a);
        add("grout line", up(cylinderAlongX(20.0, 4600.0, 6450.0, p.x, p.y)), kSteel);
    }
}

// A wedge about the x axis between 0 and 60 degrees, out beyond r 2100.
std::vector<Vec2> wedge60() { return {{0.0, 0.0}, polar2(2500.0, 0.0), polar2(2500.0 / std::cos(radians(30.0)), 30.0), polar2(2500.0, 60.0)}; }

brep::Body liningSegment() {
    const char* n = "lining segment";
    brep::Body s = tube(1900.0, 2100.0, 0.0, 1200.0);
    s = step(n, "gasket grooves", s, [](const brep::Body& x) { return x - tube(2030.0, 2050.0, -1.0, 8.0) - tube(2030.0, 2050.0, 1192.0, 1201.0); });
    s = step(n, "cut to one sixth", s, [](const brep::Body& x) { return x & alongX(wedge60(), -10.0, 1210.0); });
    s = step(n, "bolt pockets", s, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double a : {15.0, 45.0}) {
            for (const double xc : {130.0, 1070.0}) y = y - roll(brep::makeBox({140.0, 120.0, 150.0}, {xc, 1950.0, 0.0}), a);
        }
        for (const double a : {6.0, 54.0}) {
            for (const double xc : {350.0, 850.0}) y = y - roll(brep::makeBox({150.0, 120.0, 120.0}, {xc, 1950.0, 0.0}), a);
        }
        return y;
    });
    return s;
}

void lining() {
    std::printf("lining\n");
    ++group;
    const brep::Body segment = liningSegment();
    const brep::Body longBolt = toX(screw(24.0, 300.0));
    const brep::Body crossBolt = screw(24.0, 380.0);
    for (int i = 0; i < 7; ++i) {
        const double x0 = 5200.0 + 1200.0 * i, start = 22.5 + 30.0 * (i % 2);
        for (int j = 0; j < 6; ++j) {
            const double a = start + 60.0 * j;
            int in = 0;
            for (int t = 1; t < 60; ++t) in += inQuarter(a + t) ? 1 : 0;
            if (in == 59) continue;  // wholly in the opened quarter
            brep::Body s = up(roll(segment, a).translated({x0, 0.0, 0.0}));
            if (in > 0) s = s - up(quarter(x0 - 10.0, x0 + 1210.0));
            add("lining segment", s, kConcrete);
            for (const double off : {15.0, 45.0}) {
                if (!inQuarter(a + off)) add("segment bolt", up(roll(longBolt.translated({x0 + 130.0, 1950.0, 0.0}), a + off)), kBlack);
            }
            if (!inQuarter(a)) {
                for (const double xc : {350.0, 850.0}) add("joint bolt", up(roll(crossBolt.translated({x0 + xc, 1950.0, 190.0}), a)), kBlack);
            }
        }
    }
    // The segment the erector is placing.
    add("lining segment being placed", up(roll(segment, kSegmentFrom).translated({4000.0, 0.0, 0.0})), kConcrete);
}

// ---- the screw conveyor: from the bulkhead up at ten degrees to the gantry

const double kScrewLength = 7800.0;
const Vec3 kScrewStart{300.0, 0.0, 650.0};
Vec3 screwDirection() { return {std::cos(radians(10.0)), 0.0, std::sin(radians(10.0))}; }

void screwConveyor() {
    std::printf("screw conveyor\n");
    ++group;
    // Made on z, with x towards -y (the opened side) and y downwards.
    const Mat4 frame = along(kScrewStart, screwDirection(), {0.0, -1.0, 0.0});
    const double L = kScrewLength;
    const char* n = "screw conveyor casing";
    brep::Body c = brep::revolve({{290.0, 0.0}, {305.0, 0.0}, {305.0, L}, {290.0, L}});
    c = step(n, "flanges", c, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double z : {1950.0, 3900.0, 5850.0}) y = y | brep::revolve({{300.0, z}, {360.0, z}, {360.0, z + 40.0}, {300.0, z + 40.0}});
        return y;
    });
    c = step(n, "discharge opening", c, [&](const brep::Body& x) { return x - brep::makeBox({360.0, 200.0, 300.0}, {0.0, 300.0, L - 200.0}); });
    c = step(n, "cut open along the side", c, [](const brep::Body& x) { return x - brep::makeBox({400.0, 800.0, 5600.0}, {200.0, 0.0, 3800.0}); });
    add("screw conveyor casing", c.transformed(frame), kGantry);
    add("screw end plate", brep::revolve({{95.0, L}, {360.0, L}, {360.0, L + 30.0}, {95.0, L + 30.0}}).transformed(frame), kGantry);
    add("screw shaft", brep::revolve({{0.0, -60.0}, {95.0, -60.0}, {95.0, L + 60.0}, {0.0, L + 60.0}}).transformed(frame), kSteel);
    // The flight: plates of 17 degrees, 24 thick, each turned 15 degrees and
    // 20 on from the one before: a pitch of 480.
    std::vector<Vec2> plate;
    for (int k = 0; k <= 4; ++k) plate.push_back(polar2(280.0, 4.25 * k));
    for (int k = 2; k >= 0; --k) plate.push_back(polar2(95.0, 8.5 * k));
    const brep::Body flight = brep::extrude(plate, 24.0);
    for (int k = 0; 80.0 + 20.0 * k + 24.0 <= L - 400.0; ++k) {
        add("screw flight", flight.rotated(kUp, radians(15.0 * k)).translated({0.0, 0.0, 80.0 + 20.0 * k}).transformed(frame), kSteel);
    }
    // Flange bolts, but on the opened side.
    const brep::Body bolt = screw(16.0, 60.0);
    for (const double z : {1950.0, 3900.0, 5850.0}) {
        for (int m = 0; m < 12; ++m) {
            const double a = 15.0 + 30.0 * m;
            if (std::cos(radians(a)) > 0.0) continue;
            const Vec2 p = polar2(335.0, a);
            add("screw flange bolt", bolt.translated({p.x, p.y, z + 40.0}).transformed(frame), kBlack);
        }
    }
    // The drive at the top end, the support hanging from the gantry.
    gearMotor("screw conveyor drive", 2.0, kScrewStart + screwDirection() * (L - 40.0), screwDirection() * -1.0, kUp);
    const double hang = (7500.0 - kScrewStart.x) / screwDirection().x;
    add("screw support collar",
        brep::revolve({{305.0, hang - 30.0}, {340.0, hang - 30.0}, {340.0, hang + 30.0}, {305.0, hang + 30.0}}).transformed(frame), kSteel);
    const double top = kScrewStart.z + hang * screwDirection().z + 330.0;
    for (const double y : {-150.0, 150.0}) add("screw hanger rod", brep::makeCylinder(20.0, 3300.0 - top).translated({7500.0, y, top}), kSteel);
    add("discharge chute", brep::makeBox({300.0, 380.0, 50.0}, {7785.0, 0.0, 1635.0}), kGantry);
    add("discharge gate cylinder", cylinderAlongY(40.0, 220.0, 520.0, 7785.0, 1720.0), kHydraulic);
}

// ---- display cradles, sleepers and rails

void cradlesAndTrack() {
    std::printf("cradles and track\n");
    for (const auto& [x, r] : std::vector<std::pair<double, double>>{{1200.0, 2200.0}, {3500.0, 2200.0}, {6000.0, 2190.0}, {9000.0, 2100.0}, {12000.0, 2100.0}}) {
        add("display cradle", brep::makeBox({500.0, 2600.0, 700.0}, {x, 0.0, 350.0}) - up(cylinderAlongX(r, x - 300.0, x + 300.0, 0.0, 0.0)), kBlack);
    }
    for (int k = 0; k <= 10; ++k) {
        const double x = 7100.0 + 600.0 * k;
        add("sleeper", brep::makeBox({250.0, 1500.0, 220.0}, {x, 0.0, 450.0}) & up(cylinderAlongX(1900.0, x - 200.0, x + 200.0, 0.0, 0.0)), kConcrete);
    }
    for (const double y : {-600.0, 600.0}) {
        const std::vector<Vec2> rail{{y - 60.0, 560.0}, {y + 60.0, 560.0}, {y + 60.0, 575.0}, {y + 8.0, 590.0}, {y + 8.0, 650.0}, {y + 30.0, 655.0},
                                     {y + 30.0, 680.0}, {y - 30.0, 680.0}, {y - 30.0, 655.0}, {y - 8.0, 650.0}, {y - 8.0, 590.0}, {y - 60.0, 575.0}};
        add("rail", alongX(rail, 7000.0, 13500.0), kRail);
    }
}

// ---- the backup gantry, x 7400..13400, its deck at z 1320

const double kPosts[5] = {7500.0, 9000.0, 10500.0, 12000.0, 13300.0};

void gantry() {
    std::printf("gantry\n");
    ++group;
    // Bogies: two wheels, axles, axle boxes and a frame each side.
    const brep::Body wheel = brep::revolve({{0.0, 0.0}, {170.0, 0.0}, {170.0, 15.0}, {150.0, 25.0}, {150.0, 80.0}, {0.0, 80.0}}).rotated(kX, -kPi / 2.0);
    for (const double bx : {7900.0, 12900.0}) {
        for (const double dx : {-250.0, 250.0}) {
            add("wheel", wheel.translated({bx + dx, -640.0, 830.0}), kSteel);
            add("wheel", wheel.rotated(kUp, kPi).translated({bx + dx, 640.0, 830.0}), kSteel);
            add("axle", cylinderAlongY(40.0, -720.0, 720.0, bx + dx, 830.0), kChrome);
            for (const double y : {-690.0, 690.0}) add("axle box", brep::makeBox({160.0, 80.0, 160.0}, {bx + dx, y, 830.0}), kBlack);
        }
        for (const double y : {-690.0, 690.0}) add("bogie frame", brep::makeBox({800.0, 100.0, 240.0}, {bx, y, 1030.0}), kGantry);
    }
    // The frame: chords, posts, cross beams, the deck and its brackets.
    for (const double y : {-700.0, 700.0}) add("bottom chord", brep::makeBox({6000.0, 100.0, 150.0}, {10400.0, y, 1225.0}), kGantry);
    for (const double y : {-1150.0, 1150.0}) add("top chord", brep::makeBox({6000.0, 200.0, 150.0}, {10400.0, y, 3375.0}), kGantry);
    for (const double x : kPosts) {
        for (const double y : {-1150.0, 1150.0}) {
            add("post", brep::makeBox({180.0, 180.0, 1980.0}, {x, y, 2310.0}), kGantry);
            add("deck bracket", brep::makeBox({100.0, 500.0, 100.0}, {x, y > 0.0 ? 1000.0 : -1000.0, 1250.0}), kGantry);
        }
        add("bottom cross beam", brep::makeBox({200.0, 1480.0, 130.0}, {x, 0.0, 1225.0}), kGantry);
        add("top cross beam", brep::makeBox({200.0, 2480.0, 130.0}, {x, 0.0, 3375.0}), kGantry);
    }
    for (const double y : {-825.0, 825.0}) add("deck plate", brep::makeBox({6000.0, 650.0, 20.0}, {10400.0, y, 1310.0}), kBlack);
    // Diagonal braces on the far side.
    for (int b = 0; b < 4; ++b) {
        const double x0 = kPosts[b] + 100.0, x1 = kPosts[b + 1] - 100.0, dz = 3300.0 - 1320.0;
        const double length = std::hypot(x1 - x0, dz), tilt = std::atan2(dz, x1 - x0);
        add("brace", brep::makeBox({length, 80.0, 80.0}).rotated(kY, -tilt).translated({0.5 * (x0 + x1), 1150.0, 2310.0}), kGantry);
    }
    // A ladder at the back.
    for (const double y : {-1000.0, -600.0}) add("ladder stile", brep::makeBox({40.0, 40.0, 760.0}, {13480.0, y, 940.0}), kAmber);
    for (int k = 0; k < 6; ++k) add("ladder rung", cylinderAlongY(14.0, -1000.0, -600.0, 13480.0, 680.0 + 110.0 * k), kAmber);
}

void beltConveyor() {
    std::printf("belt conveyor\n");
    ++group;
    for (const double y : {-420.0, 420.0}) add("conveyor stringer", brep::makeBox({5750.0, 80.0, 150.0}, {10575.0, y, 1375.0}), kGantry);
    const brep::Body wing = cylinderAlongY(60.0, -150.0, 150.0, 0.0, 0.0);
    for (int k = 0; k < 9; ++k) {
        const double x = 8100.0 + 600.0 * k;
        add("carrying idler", cylinderAlongY(60.0, -190.0, 190.0, x, 1540.0), kSteel);
        add("carrying idler", wing.rotated(kX, radians(30.0)).translated({x, 330.0, 1615.0}), kSteel);
        add("carrying idler", wing.rotated(kX, radians(-30.0)).translated({x, -330.0, 1615.0}), kSteel);
        add("idler frame", brep::makeBox({80.0, 900.0, 40.0}, {x, 0.0, 1460.0}), kGantry);
    }
    for (int k = 0; k < 5; ++k) add("return idler", cylinderAlongY(45.0, -380.0, 380.0, 8400.0 + 1200.0 * k, 1385.0), kSteel);
    add("conveyor belt",
        alongX({{-450.0, 1750.0}, {-190.0, 1600.0}, {190.0, 1600.0}, {450.0, 1750.0}, {450.0, 1762.0}, {190.0, 1612.0}, {-190.0, 1612.0}, {-450.0, 1762.0}},
               7700.0, 13450.0),
        kRubber);
    add("return belt", brep::makeBox({5750.0, 800.0, 10.0}, {10575.0, 0.0, 1335.0}), kRubber);
    add("tail pulley", cylinderAlongY(150.0, -400.0, 400.0, 7700.0, 1460.0), kSteel);
    add("head pulley", cylinderAlongY(150.0, -400.0, 400.0, 13450.0, 1460.0), kSteel);
    gearMotor("belt conveyor drive", 1.0, {13450.0, 380.0, 1460.0}, {0.0, -1.0, 0.0}, kUp);
    for (const double y : {-260.0, 260.0}) add("skirt board", brep::makeBox({700.0, 20.0, 180.0}, {8150.0, y, 1700.0}), kGantry);
}

void equipment() {
    std::printf("equipment\n");
    ++group;
    // The hydraulic power pack, at the front on the left.
    const char* n = "hydraulic tank";
    brep::Body tank = brep::makeBox({1400.0, 500.0, 650.0}, {8400.0, -800.0, 1645.0});
    tank = step(n, "round the corners R40", tank, [](const brep::Body& x) { return brep::fillet(x, gm::linesAlong(x, kUp), 40.0); });
    tank = step(n, "hollow it out", tank, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 6.0); });
    add("hydraulic tank", tank, kHydraulic);
    add("tank lid", brep::makeBox({1400.0, 500.0, 20.0}, {8400.0, -800.0, 1980.0}), kHydraulic);
    for (const double x : {7880.0, 8400.0, 8920.0}) {
        add("pump motor", toX(finned(120.0, 135.0, 380.0, 6)).rotated(kUp, kPi / 2.0).translated({x, -1020.0, 2120.0}), kMotor);
        add("pump bell housing", cylinderAlongY(90.0, -640.0, -560.0, x, 2120.0), kSteel);
        add("hydraulic pump", brep::makeBox({200.0, 120.0, 200.0}, {x, -500.0, 2120.0}), kHydraulic);
        add("motor foot", brep::makeBox({260.0, 300.0, 30.0}, {x, -820.0, 2005.0}), kSteel);
    }
    for (const double x : {7800.0, 9000.0}) add("return filter", brep::makeCylinder(60.0, 260.0).translated({x, -620.0, 1990.0}), kRed);
    for (const double x : {8150.0, 8650.0}) {
        add("pressure gauge", cylinderAlongY(45.0, -560.0, -540.0, x, 1820.0), kChrome);
        add("gauge dial", cylinderAlongY(38.0, -540.0, -535.0, x, 1820.0), kScreen);
    }
    add("oil cooler", brep::makeBox({80.0, 450.0, 420.0}, {7660.0, -800.0, 1560.0}), kBlack);
    for (int k = 0; k < 12; ++k) add("cooler fin", brep::makeBox({60.0, 6.0, 420.0}, {7610.0, -1010.0 + 38.0 * k, 1560.0}), kBlack);

    // Two grout tanks with agitators.
    for (const double x : {9650.0, 10350.0}) {
        add("grout tank", brep::revolve({{0.0, 0.0}, {80.0, 0.0}, {330.0, 140.0}, {330.0, 1140.0}, {0.0, 1140.0}}).translated({x, -800.0, 1440.0}), kTank);
        add("grout tank lid", brep::makeCylinder(340.0, 20.0).translated({x, -800.0, 2580.0}), kTank);
        add("agitator gearbox", brep::makeCylinder(110.0, 140.0).translated({x, -800.0, 2600.0}), kMotor);
        add("agitator motor", finned(90.0, 100.0, 220.0, 4).translated({x, -800.0, 2740.0}), kMotor);
        for (int k = 0; k < 4; ++k) {
            const Vec2 p = polar2(290.0, 45.0 + 90.0 * k);
            add("tank leg", brep::makeBox({60.0, 60.0, 260.0}, {x + p.x, -800.0 + p.y, 1450.0}), kSteel);
        }
        add("grout valve", brep::makeBox({120.0, 120.0, 100.0}, {x, -800.0, 1390.0}), kRed);
        add("valve handwheel", brep::makeTorus(60.0, 8.0).rotated(kX, kPi / 2.0).translated({x, -720.0, 1390.0}), kRed);
    }

    // Four electrical cabinets, doors towards the belt.
    for (int k = 0; k < 4; ++k) {
        const double x = 11150.0 + 500.0 * k;
        add("electrical cabinet", brep::makeBox({480.0, 480.0, 1880.0}, {x, -800.0, 2280.0}), kCabin);
        add("cabinet plinth", brep::makeBox({480.0, 480.0, 20.0}, {x, -800.0, 1330.0}), kBlack);
        add("cabinet door", brep::makeBox({440.0, 12.0, 1800.0}, {x, -554.0, 2280.0}), kCabin);
        add("cabinet handle", brep::makeBox({20.0, 30.0, 140.0}, {x + 180.0, -533.0, 2300.0}), kBlack);
        add("indicator lamp", cylinderAlongY(18.0, -548.0, -528.0, x - 100.0, 2950.0), kGreen);
        add("indicator lamp", cylinderAlongY(18.0, -548.0, -528.0, x, 2950.0), kAmber);
        add("vent grille", brep::makeBox({300.0, 10.0, 160.0}, {x, -544.0, 1600.0}), kBlack);
    }

    // The operator cabin, at the front on the right.
    n = "operator cabin";
    brep::Body cabin = brep::makeBox({1500.0, 500.0, 1680.0}, {8450.0, 800.0, 2160.0});
    cabin = step(n, "hollow out the room", cabin, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, {0.0, 0.0, -1.0}), 30.0); });
    cabin = step(n, "windows", cabin, [](const brep::Body& x) {
        return x - brep::makeBox({100.0, 380.0, 650.0}, {7700.0, 800.0, 2480.0}) - brep::makeBox({1100.0, 100.0, 650.0}, {8450.0, 550.0, 2480.0});
    });
    cabin = step(n, "door", cabin, [](const brep::Body& x) { return x - brep::makeBox({100.0, 360.0, 1450.0}, {9200.0, 800.0, 2060.0}); });
    add("operator cabin", cabin, kCabin);
    add("cabin floor", brep::makeBox({1500.0, 500.0, 20.0}, {8450.0, 800.0, 1330.0}), kBlack);
    add("cabin roof unit", brep::makeBox({600.0, 400.0, 200.0}, {8450.0, 800.0, 3100.0}), kCabin);
    add("control desk", brep::makeBox({300.0, 380.0, 800.0}, {7900.0, 800.0, 1740.0}), kBlack);
    for (const double y : {700.0, 900.0}) add("monitor", brep::makeBox({30.0, 180.0, 130.0}, {7880.0, y, 2230.0}), kScreen);
    add("operator seat", brep::makeBox({420.0, 420.0, 80.0}, {8350.0, 800.0, 1800.0}), kRed);
    add("seat back", brep::makeBox({80.0, 420.0, 500.0}, {8580.0, 800.0, 2090.0}), kRed);
    add("seat post", brep::makeCylinder(40.0, 440.0).translated({8350.0, 800.0, 1320.0}), kSteel);
    for (const double y : {640.0, 960.0}) add("joystick", brep::makeCylinder(15.0, 150.0).translated({7980.0, y, 2140.0}), kBlack);

    // The transformer: tank, fins, bushings, conservator.
    n = "transformer tank";
    brep::Body tr = brep::makeBox({1300.0, 380.0, 1300.0}, {10150.0, 760.0, 1970.0});
    tr = step(n, "round the corners R30", tr, [](const brep::Body& x) { return brep::fillet(x, gm::linesAlong(x, kUp), 30.0); });
    tr = step(n, "thirty cooling fins", tr, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 30; ++k) y = y | brep::makeBox({12.0, 110.0, 1000.0}, {9580.0 + 40.0 * k, 995.0, 1970.0});
        return y;
    });
    add("transformer tank", tr, kTransformer);
    std::vector<Vec2> bushing{{0.0, 0.0}, {60.0, 0.0}, {60.0, 40.0}, {40.0, 40.0}};
    for (int k = 0; k < 5; ++k) {
        const double z = 60.0 + 55.0 * k;
        for (const Vec2& p : {Vec2{40.0, z}, Vec2{75.0, z + 15.0}, Vec2{75.0, z + 25.0}, Vec2{40.0, z + 35.0}}) bushing.push_back(p);
    }
    bushing.push_back({40.0, 360.0});
    bushing.push_back({0.0, 360.0});
    const brep::Body insulator = brep::revolve(bushing);
    for (const double x : {9800.0, 10150.0, 10500.0}) {
        add("bushing", insulator.translated({x, 650.0, 2620.0}), kCabin);
        add("bushing terminal", brep::makeCylinder(20.0, 60.0).translated({x, 650.0, 2980.0}), kCopper);
    }
    add("conservator", cylinderAlongX(140.0, 9650.0, 10650.0, 900.0, 2840.0), kTransformer);
    for (const double x : {9750.0, 10550.0}) add("conservator support", brep::makeBox({60.0, 80.0, 90.0}, {x, 900.0, 2665.0}), kTransformer);

    // The water tank and the cable reel.
    add("water tank", cylinderAlongX(290.0, 11150.0, 12650.0, 760.0, 1730.0), kTank);
    for (const double x : {11400.0, 12400.0}) add("tank saddle", brep::makeBox({100.0, 500.0, 160.0}, {x, 760.0, 1400.0}), kSteel);
    add("tank manhole", brep::makeCylinder(120.0, 60.0).translated({11900.0, 760.0, 2010.0}), kTank);
    add("cable reel drum", cylinderAlongY(450.0, -400.0, 400.0, 12750.0, 2550.0), kSteel);
    for (const double y : {-430.0, 400.0}) add("cable reel flange", cylinderAlongY(700.0, y, y + 30.0, 12750.0, 2550.0), kGantry);
    add("cable reel axle", cylinderAlongY(60.0, -520.0, 520.0, 12750.0, 2550.0), kChrome);
    for (const double y : {-505.0, 505.0}) add("reel hanger", brep::makeBox({150.0, 30.0, 750.0}, {12750.0, y, 2925.0}), kGantry);
    add("reel beam", brep::makeBox({200.0, 1300.0, 150.0}, {12750.0, 0.0, 3375.0}), kGantry);
    for (const double major : {472.0, 516.0}) {
        for (int k = 0; k < 8; ++k) {
            const double y = -330.0 + 88.0 * k + (major > 500.0 ? 44.0 : 0.0);
            add("high voltage cable", brep::makeTorus(major, 22.0).rotated(kX, -kPi / 2.0).translated({12750.0, y, 2550.0}), kCopper);
        }
    }
}

void ductsAndPipes() {
    std::printf("ducts and pipes\n");
    ++group;
    // The ventilation duct on the top cross beams.
    for (int k = 0; k < 4; ++k) {
        const double x0 = 7200.0 + 1600.0 * k;
        add("ventilation duct", tube(290.0, 300.0, x0, x0 + 1600.0).translated({0.0, 0.0, 3800.0}), kDuct);
        add("duct flange", tube(300.0, 340.0, x0 + 1580.0, x0 + 1600.0).translated({0.0, 0.0, 3800.0}), kDuct);
    }
    for (const double x : kPosts) add("duct saddle", brep::makeBox({150.0, 400.0, 50.0}, {x, 0.0, 3475.0}), kGantry);
    // Water, grout and air lines along the right side, clamped to the posts.
    const char* lines[3] = {"water line", "grout supply line", "compressed air line"};
    const Vec3 colours[3] = {kHydraulic, kTank, kGreen};
    for (int p = 0; p < 3; ++p) add(lines[p], cylinderAlongX(28.0, 7000.0, 13600.0, 980.0, 3060.0 + 70.0 * p), colours[p]);
    for (const double x : kPosts) add("pipe clamp", brep::makeBox({60.0, 120.0, 260.0}, {x, 1010.0, 3130.0}), kSteel);
    // Lamps under the top cross beams.
    for (const double x : kPosts) add("lamp", brep::makeBox({600.0, 80.0, 60.0}, {x, -500.0, 3270.0}), kAmber);
}

// ---- showing it

// The parts but those whose names contain any of `words`.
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
const std::initializer_list<const char*> kOverScrew{"erector", "roller", "articulation", "thrust", "hose", "lining segment", "segment bolt", "joint bolt", "grout line"};

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
};
const Look kFront{"tbm_cutterhead.png", {-500.0, 0.0, kZc}, 6200.0, -22.0, 10.0};
const Look kDrive{"tbm_drive.png", {820.0, -500.0, kZc + 400.0}, 3600.0, -105.0, 30.0};
const Look kErector{"tbm_erector.png", {4200.0, -800.0, kZc + 600.0}, 4600.0, -100.0, 28.0};
const Look kTail{"tbm_tail.png", {6700.0, -1400.0, kZc + 1300.0}, 2600.0, -80.0, 32.0};
const Look kScrew{"tbm_screw.png", {4000.0, 0.0, 1400.0}, 4800.0, -95.0, 48.0};
const Look kBackup{"tbm_gantry.png", {10500.0, 0.0, 2300.0}, 7800.0, -70.0, 30.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创土压平衡盾构机 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text,
                  "把 %zu 个零件按装配顺序装上去:托架与轨道、刀盘、前盾与主驱动、中盾与油缸、拼装机、盾尾、管片、螺旋输送机、后配套台车、皮带机、设备、风管与管路",
                  items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:刀盘:%zu 把 17 寸滚刀、%zu 把刮刀(每把三颗合金齿)、六个出渣口、中心轮毂", discCutters, scrapers);
    shot(kFront, text, 7.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:剖开的主驱动:三排滚子主轴承(%zu 个滚子)、120 齿内齿圈、8 个驱动小齿轮,各由一台 %zu 个零件的行星减速电机带动",
                  countOf("axial roller") + countOf("radial roller"), motorPartCount());
    shot(kDrive, text, 7.0, painted);
    shot(kErector, "★ 高光:管片拼装机抓着一块管片;它下方的三根推进油缸缩回让位,其余 13 根顶在最后一环上", 7.0, painted);
    std::snprintf(text, sizeof text, "盾尾:三排共 %zu 块钢丝刷密封,管片环错缝拼装,螺栓穿过手孔连接", countOf("tail brush seal"));
    shot(kTail, text, 5.5, painted);
    std::snprintf(text, sizeof text, "★ 高光:螺旋输送机剖开的一侧露出 %zu 片叶片拼成的螺旋(拼装机、油缸和管片暂时移开)", countOf("screw flight"));
    shot(kScrew, text, 7.0, without(painted, kOverScrew));
    shot(kBackup, "后配套台车:皮带机、液压泵站、注浆罐、司机室、变压器、电控柜、水箱、高压电缆卷筒、通风管", 6.0, painted);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "tbm", painted, text);
    film.on = false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <out directory>\n", argv[0]);
        return 2;
    }
    const std::string directory = argv[1];
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    const bool picturesOnly = argc > 2 && std::string(argv[2]) == "--pictures";
    try {
        making.watch();
        cradlesAndTrack();
        ++group;
        cutterhead();
        ++group;
        frontShield();
        mainDrive();
        ++group;
        middleShield();
        erector();
        tailShield();
        lining();
        screwConveyor();
        gantry();
        beltConveyor();
        equipment();
        ductsAndPipes();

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/tbm.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/tbm_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/tbm.stl");
        std::printf("[%6.1f s] wrote tbm.step and tbm.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.05 * std::max(box.second.x - box.first.x, box.second.y - box.first.y);
        const Shadow shadow = castShadow(painted, -10.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("tbm.png", middle, across, -58.0, 22.0);
        view("tbm_high.png", middle, 1.3 * across, -40.0, 45.0);
        view("tbm_side.png", middle, across, 120.0, 20.0);
        const std::vector<Painted> overScrew = without(painted, kOverScrew);
        for (const Look* l : {&kFront, &kDrive, &kErector, &kTail, &kScrew, &kBackup}) {
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, l == &kScrew ? &overScrew : nullptr);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 3000.0});
            makeAssemblyFilm(directory, "tbm", painted, assemblyOrder(), from, middle, across, 60.0, -80.0, -40.0, 24.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "tbm", painted, -10.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

// An original bucket wheel excavator, every part an exact B-Rep solid: three
// crawler units of two tracks each (every shoe, link, pin and shoe bolt a
// part; sprockets, idlers and rollers; a gear motor at each sprocket); the
// undercarriage on three legs; a slewing bearing opened at one quarter (two
// rows of balls, races, a ring gear of 240 involute teeth, four slewing
// drives); the turntable with machinery house, operator's cab and mast; the
// bucket wheel boom, a bolted lattice of tubes with gusset plates, carrying
// the wheel of fourteen buckets with their teeth and the boom conveyor; the
// counterweight boom with its counterweight; the discharge boom with its
// conveyor; pendant ropes from the mast; walkways of gratings and railings.
//
//   cad_excavator <out directory> [--pictures]
//
// Writes excavator.step, excavator.stl, pictures and three films: the making
// (excavator_film.mp4 and its captions), the machine put together, going
// round it. With --pictures only the pictures.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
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
const Vec3 kPaint{0.90, 0.55, 0.10}, kPaintDark{0.70, 0.42, 0.08}, kSteel{0.62, 0.64, 0.68}, kBlack{0.13, 0.135, 0.15},
    kWear{0.30, 0.31, 0.33}, kYellow{0.95, 0.80, 0.12}, kGrating{0.50, 0.52, 0.55}, kWhite{0.86, 0.87, 0.85}, kGlass{0.30, 0.45, 0.55},
    kRope{0.22, 0.23, 0.25}, kRubber{0.10, 0.10, 0.11}, kTeeth{0.40, 0.42, 0.45}, kConcrete{0.66, 0.66, 0.64};

// ---- the making, for the film

Making making{{
                  {"track shoe", "履带板", "一块钢板拉伸", kWear},
                  {"track link", "履带链节", "两圆外包轮廓拉伸", kWear},
                  {"drive sprocket", "驱动链轮", "12 个渐开线齿拉伸", kSteel},
                  {"undercarriage", "底架", "一圈槽形环梁", kPaint},
                  {"slewing ring gear", "回转齿圈", "240 个渐开线齿拉伸", kSteel},
                  {"turntable deck", "回转平台", "一块八边形钢板", kPaint},
                  {"bucket wheel", "斗轮", "一个轮毂", kPaint},
                  {"bucket", "铲斗", "侧面轮廓拉伸", kPaint},
                  {"operator cab", "司机室", "一个方块", kWhite},
                  {"machinery house", "机房", "一个方块", kWhite},
              },
              {
                  {"grouser", "合并履齿"},
                  {"bolt holes", "钻 4 个螺栓孔"},
                  {"pin bores", "镗两个销孔"},
                  {"lightening window", "开减重窗"},
                  {"bore", "镗轴孔"},
                  {"lightening holes", "开 6 个减重孔"},
                  {"quarter cut away", "剖去一角"},
                  {"three legs", "合并三条支腿"},
                  {"pivot bosses", "合并三个铰座"},
                  {"slewing drive openings", "开 4 个回转驱动孔"},
                  {"boom pedestals", "合并斗轮臂铰座"},
                  {"mast feet", "合并门架脚座"},
                  {"counterweight boom pedestal", "合并配重臂支座"},
                  {"discharge boom pedestal", "合并卸料臂支座"},
                  {"two rims", "合并两侧轮缘"},
                  {"sixteen spokes", "合并 16 根轮辐"},
                  {"shaft bore", "镗轴孔"},
                  {"hollow it out", "掏空"},
                  {"cutting lip", "合并切削唇板"},
                  {"bucket bolt holes", "钻 8 个螺栓孔"},
                  {"raked front", "切出前倾风挡口"},
                  {"windows", "开窗"},
                  {"door", "开门"},
              },
              {
                  {"track link", "pin bores"},
                  {"undercarriage", "three legs"},
                  {"slewing ring gear", ""},
                  {"turntable deck", "boom pedestals"},
                  {"bucket wheel", "sixteen spokes"},
                  {"bucket", "hollow it out"},
              }};

// ---- placing: x forward towards the bucket wheel, y to the left, z up, the
// ground at z = 0, the slewing axis on z.

brep::Body headPlusY(const brep::Body& b) { return b.rotated(kX, -kPi / 2.0); }
Vec3 squareTo(const Vec3& d) { return std::abs(d.normalized().z) < 0.9 ? cross(d, kUp) : cross(d, kX); }
Mat4 pointing(const Vec3& origin, const Vec3& direction) { return along(origin, direction, squareTo(direction)); }
brep::Body rod(double r, const Vec3& a, const Vec3& b) { return brep::makeCylinder(r, (b - a).length()).transformed(pointing(a, b - a)); }
// A ring about the y axis (through the origin): (r, y) profile revolved.
brep::Body revolveY(const std::vector<Vec2>& ry) { return headPlusY(brep::revolve(ry)); }

// A local frame: a point at (a, b, c) is at o + a u + b v + c w.
struct Frame {
    Vec3 o, u, v, w;
    Vec3 at(double a, double b, double c) const { return o + u * a + v * b + w * c; }
    Mat4 m() const { return basis(u, v, w, o); }
    brep::Body put(const brep::Body& b) const { return b.transformed(m()); }
};
// Along a heading (degrees from +x towards +y) and climbing at an elevation.
Frame boomFrame(const Vec3& o, double heading, double elevation) {
    const double h = radians(heading), e = radians(elevation);
    const Vec3 u{std::cos(e) * std::cos(h), std::cos(e) * std::sin(h), std::sin(e)};
    const Vec3 v{-std::sin(h), std::cos(h), 0.0};
    return {o, u, v, cross(u, v)};
}

// ---- fasteners: a socket head cap screw of diameter d, its head on a face
// at `head`, sticking out along `out`, through a joint `grip` thick, and a
// hexagon nut on the far side. Each size built once.
struct Fastener {
    brep::Body screw, nut;
    double nh, grip;
};
Fastener fastener(double d, double grip) {
    return {gm::capScrew(0.5 * d, grip + 1.2 * d, 0.8 * d, d, 0.75 * d), gm::hexNut(0.52 * d, 1.6 * d, 0.8 * d), 0.8 * d, grip};
}
void bolt(const std::string& name, const Fastener& f, const Vec3& head, const Vec3& out, bool withNut = true, const Mat4& m = Mat4::identity()) {
    add(name, f.screw.transformed(m * pointing(head, out)), kBlack);
    if (withNut) add(name + " nut", f.nut.transformed(m * pointing(head - out.normalized() * (f.grip + f.nh), out)), kSteel);
}

// The planetary gear motor of gearmotor.hpp (built once), scaled by s, the
// end of its output shaft at `end`, the shaft pointing along `shaft`, its
// terminal box towards `box`.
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

std::size_t countOf(const std::string& word) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name.find(word) != std::string::npos ? 1 : 0;
    return n;
}

// ---- the crawlers: each track a loop of 44 shoes at a 350 mm pitch round a
// sprocket (rear) and an idler (front), their axes kTrackZ up and 2 kHalfL
// apart; the pins on a line kRad from the axes.

const int kShoes = 44;
const double kPitchT = 350.0;
const double kHalfL = 2800.0;
const double kRad = (kShoes * kPitchT - 4.0 * kHalfL) / (2.0 * kPi);
const double kTrackZ = 200.0 + kRad;

// The pin line at s along the loop, as (x, z): forwards along the bottom from
// below the sprocket, up round the idler, back along the top, down round the
// sprocket.
Vec2 loopPoint(double s) {
    const double L = 2.0 * kHalfL, arc = kPi * kRad;
    s = std::fmod(s, 2.0 * L + 2.0 * arc);
    if (s < L) return {-kHalfL + s, kTrackZ - kRad};
    s -= L;
    if (s < arc) return {kHalfL + kRad * std::sin(s / kRad), kTrackZ - kRad * std::cos(s / kRad)};
    s -= arc;
    if (s < L) return {kHalfL - s, kTrackZ + kRad};
    s -= L;
    return {-kHalfL - kRad * std::sin(s / kRad), kTrackZ + kRad * std::cos(s / kRad)};
}

struct TrackKit {
    brep::Body shoe, link, pin, roller, idler, sprocket;
    Fastener shoeBolt;
};
TrackKit kit;

// A shoe and a link are made with x along the track, z towards the inside
// of the loop, the pin line at z = 0, the shoe midway between its pins.
void makeTrackKit() {
    brep::Body s = alongY({{-170.0, -130.0}, {170.0, -130.0}, {170.0, -95.0}, {155.0, -80.0}, {-155.0, -80.0}, {-170.0, -95.0}}, -700.0, 700.0);
    s = step("track shoe", "grouser", s, [](const brep::Body& x) {
        return x | alongY({{-25.0, -200.0}, {25.0, -200.0}, {45.0, -110.0}, {-45.0, -110.0}}, -680.0, 680.0);
    });
    s = step("track shoe", "bolt holes", s, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double hx : {-100.0, 100.0}) {
            for (const double hy : {-420.0, 420.0}) y = y - brep::makeCylinder(14.0, 120.0).translated({hx, hy, -160.0});
        }
        return y;
    });
    kit.shoe = s;

    brep::Body l = alongY(hull({{{-175.0, 0.0}, 80.0}, {{175.0, 0.0}, 80.0}}, 60), -35.0, 35.0);
    l = step("track link", "pin bores", l, [](const brep::Body& x) {
        return x - cylinderAlongY(46.0, -40.0, 40.0, -175.0, 0.0) - cylinderAlongY(46.0, -40.0, 40.0, 175.0, 0.0);
    });
    l = step("track link", "lightening window", l, [](const brep::Body& x) { return x - brep::makeBox({150.0, 80.0, 60.0}); });
    kit.link = l;
    kit.pin = cylinderAlongY(45.0, -390.0, 390.0, 0.0, 0.0);
    kit.shoeBolt = fastener(24.0, 50.0);

    kit.roller = revolveY({{0.0, -500.0}, {60.0, -500.0}, {60.0, -420.0}, {215.0, -420.0}, {215.0, -380.0}, {180.0, -380.0}, {180.0, -220.0},
                           {120.0, -220.0}, {120.0, 220.0}, {180.0, 220.0}, {180.0, 380.0}, {215.0, 380.0}, {215.0, 420.0}, {60.0, 420.0},
                           {60.0, 500.0}, {0.0, 500.0}});
    const double tread = kRad - 80.0;
    kit.idler = revolveY({{0.0, -400.0}, {tread - 28.0, -400.0}, {tread - 28.0, -380.0}, {tread, -380.0}, {tread, -220.0}, {tread + 22.0, -220.0},
                          {tread + 22.0, 220.0}, {tread, 220.0}, {tread, 380.0}, {tread - 28.0, 380.0}, {tread - 28.0, 400.0}, {0.0, 400.0}});

    // Twelve teeth on the pitch circle of the pins, turned so that the
    // pins (every 30 degrees round the sprocket) sit in the spaces.
    brep::Body sp = brep::extrude(gm::gearOutline(12, kRad / 6.0, false), 300.0).translated({0.0, 0.0, -150.0}).rotated(kUp, radians(15.0));
    sp = step("drive sprocket", "bore", sp, [](const brep::Body& x) { return x - brep::makeCylinder(130.0, 400.0).translated({0.0, 0.0, -200.0}); });
    sp = step("drive sprocket", "lightening holes", sp, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 6; ++k) {
            const double a = radians(60.0 * k);
            y = y - brep::makeCylinder(100.0, 400.0).translated({380.0 * std::cos(a), 380.0 * std::sin(a), -200.0});
        }
        return y;
    });
    kit.sprocket = headPlusY(sp);
}

// One track along x centred on (x0, y0), its drive on the `outward` side.
void track(const std::string& name, double x0, double y0, double outward) {
    const Fastener& fb = kit.shoeBolt;
    for (int k = 0; k < kShoes; ++k) {
        const Vec2 a = loopPoint(k * kPitchT), b = loopPoint((k + 1) * kPitchT);
        const double beta = std::atan2(b.y - a.y, b.x - a.x);
        const Mat4 m = T({x0 + 0.5 * (a.x + b.x), y0, 0.5 * (a.y + b.y)}) * Mat4::rotation(kY, -beta);
        add(name + " shoe", kit.shoe.transformed(m), kWear);
        for (const double s : {-1.0, 1.0}) add(name + " link", kit.link.translated({0.0, s * (k % 2 ? 340.0 : 260.0), 0.0}).transformed(m), kWear);
        add(name + " pin", kit.pin.translated({x0 + a.x, y0, a.y}), kSteel);
        for (const double hx : {-100.0, 100.0}) {
            for (const double hy : {-420.0, 420.0}) {
                add(name + " shoe bolt", fb.screw.translated({hx, hy, -80.0}).transformed(m), kBlack);
                add(name + " shoe nut", fb.nut.translated({hx, hy, -130.0 - fb.nh}).transformed(m), kSteel);
            }
        }
    }
    add(name + " frame", brep::makeBox({3900.0, 1300.0, 360.0}, {x0, y0, 870.0}), kPaint);
    for (int i = 0; i < 7; ++i) {
        const double x = x0 - 1800.0 + 600.0 * i;
        add(name + " bottom roller", kit.roller.translated({x, y0, 460.0}), kSteel);
        for (const double s : {-1.0, 1.0}) add(name + " roller bracket", brep::makeBox({200.0, 60.0, 290.0}, {x, y0 + s * 470.0, 545.0}), kPaintDark);
    }
    const double topRoller = kTrackZ + kRad - 80.0 - 180.0;
    for (const double dx : {-1200.0, 1200.0}) {
        add(name + " top roller", kit.roller.translated({x0 + dx, y0, topRoller}), kSteel);
        for (const double s : {-1.0, 1.0}) {
            add(name + " roller bracket", brep::makeBox({200.0, 60.0, topRoller - 1000.0}, {x0 + dx, y0 + s * 470.0, 0.5 * (topRoller + 1000.0)}),
                kPaintDark);
        }
    }
    for (const double end : {-1.0, 1.0}) {
        for (const double s : {-1.0, 1.0}) add(name + " end bracket", brep::makeBox({1000.0, 80.0, 180.0}, {x0 + end * 2450.0, y0 + s * 470.0, kTrackZ}), kPaintDark);
    }
    add(name + " sprocket", kit.sprocket.translated({x0 - kHalfL, y0, kTrackZ}), kSteel);
    add(name + " sprocket shaft", cylinderAlongY(125.0, y0 - 560.0, y0 + 560.0, x0 - kHalfL, kTrackZ), kSteel);
    add(name + " idler", kit.idler.translated({x0 + kHalfL, y0, kTrackZ}), kSteel);
    add(name + " idler axle", cylinderAlongY(100.0, y0 - 520.0, y0 + 520.0, x0 + kHalfL, kTrackZ), kSteel);
    gearMotor(name + " drive", 1.8, {x0 - kHalfL, y0 + outward * 540.0, kTrackZ}, {0.0, -outward, 0.0}, {0.0, 0.0, 1.0});
}

// The three crawler units: one in front, two behind; each two tracks under
// a bogie, the bogie under a leg of the undercarriage.
const Vec2 kUnits[3] = {{6000.0, 0.0}, {-4000.0, 6500.0}, {-4000.0, -6500.0}};

void crawlerUnit(const std::string& name, const Vec2& c) {
    std::printf("%s\n", name.c_str());
    track(name + " left track", c.x, c.y + 1100.0, 1.0);
    track(name + " right track", c.x, c.y - 1100.0, -1.0);
    add(name + " bogie", brep::makeBox({1800.0, 1000.0, 330.0}, {c.x, c.y, 870.0}) | brep::makeBox({1200.0, 700.0, 500.0}, {c.x, c.y, 1250.0}), kPaint);
}

// ---- the undercarriage and the slewing bearing; the quarter x > 0, y < 0
// of the rings is cut away to show the balls.

brep::Body cutQ(const brep::Body& b) {
    try {
        return b - brep::makeBox({9000.0, 9000.0, 4000.0}, {4500.0, -4500.0, 3000.0});
    } catch (const std::exception& e) {
        std::printf("  quarter cut left out: %s\n", e.what());
        return b;
    }
}
bool inQ(double x, double y) { return x > 0.0 && y < 0.0; }

void undercarriage() {
    std::printf("undercarriage\n");
    const char* n = "undercarriage";
    // A ring girder of channel section, open inwards.
    brep::Body b = brep::revolve({{2800.0, 2000.0}, {3700.0, 2000.0}, {3700.0, 3200.0}, {2800.0, 3200.0}, {2800.0, 3140.0}, {3640.0, 3140.0},
                                  {3640.0, 2060.0}, {2800.0, 2060.0}});
    b = step(n, "quarter cut away", b, [](const brep::Body& x) { return cutQ(x); });
    b = step(n, "three legs", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const Vec2& c : kUnits) {
            const double far = std::hypot(c.x, c.y) + 400.0, near = 3450.0, angle = std::atan2(c.y, c.x);
            y = y | brep::makeBox({far - near, 1400.0, 1200.0}, {0.5 * (far + near), 0.0, 2600.0}).rotated(kUp, angle);
        }
        return y;
    });
    b = step(n, "pivot bosses", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const Vec2& c : kUnits) y = y | brep::makeCylinder(380.0, 520.0).translated({c.x, c.y, 1490.0});
        return y;
    });
    add(n, b, kPaint);
}

void slewingBearing() {
    std::printf("slewing bearing\n");
    const auto grooves = [](const brep::Body& race) {
        brep::Body b = race;
        for (const double r : {3100.0, 3300.0}) {
            try {
                b = b - brep::makeTorus(r, 62.0).translated({0.0, 0.0, 3420.0});
            } catch (const std::exception& e) {
                std::printf("  slewing race groove at %.0f left out: %s\n", r, e.what());
            }
        }
        return b;
    };
    brep::Body lower = brep::revolve({{2850.0, 3200.0}, {3380.0, 3200.0}, {3380.0, 3420.0}, {3000.0, 3420.0}, {3000.0, 3300.0}, {2850.0, 3300.0}});
    add("slewing bearing lower race", grooves(cutQ(lower)), kSteel);
    brep::Body upper = brep::revolve({{3000.0, 3420.0}, {3380.0, 3420.0}, {3380.0, 3540.0}, {3520.0, 3540.0}, {3520.0, 3640.0}, {3000.0, 3640.0}});
    add("slewing bearing upper race", grooves(cutQ(upper)), kSteel);
    const brep::Body ball = brep::makeSphere(60.0);
    for (const double r : {3100.0, 3300.0}) {
        const int count = static_cast<int>(2.0 * kPi * r / 128.0);
        for (int k = 0; k < count; ++k) {
            const double a = 2.0 * kPi * k / count;
            add("slewing bearing ball", ball.translated({r * std::cos(a), r * std::sin(a), 3420.0}), kSteel);
        }
    }
    brep::Body g = brep::extrude(gm::gearOutline(240, 30.0, false), 200.0).translated({0.0, 0.0, 3200.0});
    g = step("slewing ring gear", "bore", g, [](const brep::Body& x) { return x - brep::makeCylinder(3390.0, 300.0).translated({0.0, 0.0, 3150.0}); });
    g = step("slewing ring gear", "quarter cut away", g, [](const brep::Body& x) { return cutQ(x); });
    add("slewing ring gear", g, kSteel);

    const Fastener lowerBolt = fastener(30.0, 160.0), upperBolt = fastener(30.0, 100.0);
    for (int k = 0; k < 96; ++k) {
        const double a = radians(3.75 * (k + 0.5));
        const Vec3 p{2925.0 * std::cos(a), 2925.0 * std::sin(a), 3300.0};
        if (!inQ(p.x, p.y)) bolt("slewing bearing bolt", lowerBolt, p, kUp);
        const Vec3 q{3450.0 * std::cos(a), 3450.0 * std::sin(a), 3540.0};
        if (!inQ(q.x, q.y)) bolt("turntable bolt", upperBolt, q, {0.0, 0.0, -1.0}, false);
    }
}

// ---- the turntable: deck, slewing drives, machinery house, cab, mast

const double kDeck = 3940.0;  // the top of the deck
const Frame kWheelBoom = boomFrame({3500.0, 0.0, 6500.0}, 0.0, -7.3);
const Frame kCwBoom = boomFrame({-3200.0, 0.0, 7600.0}, 180.0, 6.0);
const Frame kDischarge = boomFrame({500.0, 0.0, 4500.0}, 145.0, 5.0);

void turntable() {
    std::printf("turntable\n");
    const char* n = "turntable deck";
    brep::Body d = brep::extrude({{-5000.0, -3300.0}, {-3800.0, -4500.0}, {3800.0, -4500.0}, {5000.0, -3300.0}, {5000.0, 3300.0}, {3800.0, 4500.0},
                                  {-3800.0, 4500.0}, {-5000.0, 3300.0}},
                                 300.0)
                       .translated({0.0, 0.0, 3640.0});
    d = step(n, "slewing drive openings", d, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 4; ++k) {
            const double a = radians(45.0 + 90.0 * k);
            y = y - brep::makeCylinder(300.0, 500.0).translated({3855.0 * std::cos(a), 3855.0 * std::sin(a), 3500.0});
        }
        return y;
    });
    d = step(n, "boom pedestals", d, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y | brep::makeBox({900.0, 300.0, 2800.0}, {3500.0, s * 1550.0, 3900.0 + 1400.0});
        return y;
    });
    d = step(n, "mast feet", d, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y | brep::makeBox({900.0, 900.0, 440.0}, {200.0, s * 3000.0, 3900.0 + 220.0});
        return y;
    });
    d = step(n, "counterweight boom pedestal", d, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y | brep::makeBox({600.0, 500.0, 7600.0 - 3900.0 - 110.0}, {-3200.0, s * 1000.0, 0.5 * (3900.0 + 7490.0)});
        return y;
    });
    d = step(n, "discharge boom pedestal", d, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) {
            const Vec3 p = kDischarge.at(0.0, s * 900.0, 0.0);
            y = y | brep::makeBox({500.0, 500.0, p.z - 110.0 - 3900.0}, {p.x, p.y, 0.5 * (3900.0 + p.z - 110.0)});
        }
        return y;
    });
    add(n, d, kPaint);

    // The slewing drives: a pinion meshing with the ring gear, a gear motor
    // standing on the deck above it.
    for (int k = 0; k < 4; ++k) {
        const double a = 45.0 + 90.0 * k;
        const Vec3 c{3855.0 * std::cos(radians(a)), 3855.0 * std::sin(radians(a)), 3200.0};
        const brep::Body pinion = gm::spurGear("slewing pinion", 17, 30.0, 200.0, 60.0);
        add("slewing pinion", pinion.rotated(kUp, radians(toothAt(a + 180.0, 17, true))).translated(c), kSteel);
        gearMotor("slewing drive " + std::to_string(k + 1), 2.0, {c.x, c.y, 3330.0}, {0.0, 0.0, -1.0}, {std::cos(radians(a)), std::sin(radians(a)), 0.0});
    }

    // The machinery house, open at the bottom onto the deck.
    const char* h = "machinery house";
    brep::Body b = brep::makeBox({1800.0, 3000.0, 3000.0}, {-4000.0, -2800.0, kDeck + 1500.0});
    b = step(h, "hollow it out", b, [](const brep::Body& x) { return x - brep::makeBox({1700.0, 2900.0, 3000.0}, {-4000.0, -2800.0, kDeck + 1400.0}); });
    b = step(h, "door", b, [](const brep::Body& x) { return x - brep::makeBox({200.0, 1000.0, 2100.0}, {-3100.0, -2200.0, kDeck + 1050.0}); });
    b = step(h, "windows", b, [](const brep::Body& x) {
        return x - brep::makeBox({500.0, 200.0, 700.0}, {-4450.0, -1300.0, kDeck + 2000.0}) - brep::makeBox({500.0, 200.0, 700.0}, {-3600.0, -1300.0, kDeck + 2000.0});
    });
    add(h, b, kWhite);
    for (int k = 0; k < 6; ++k) add("machinery house louvre", brep::makeBox({1100.0, 60.0, 90.0}, {-4000.0, -4330.0, kDeck + 1200.0 + 220.0 * k}), kPaintDark);
    add("machinery house roof", brep::makeBox({2000.0, 3200.0, 100.0}, {-4000.0, -2800.0, kDeck + 3050.0}), kPaintDark);
    add("machinery house door", brep::makeBox({30.0, 980.0, 2080.0}, {-3080.0, -2200.0, kDeck + 1045.0}), kPaintDark);
    for (const double x : {-4450.0, -3600.0}) add("machinery house window", brep::makeBox({480.0, 12.0, 680.0}, {x, -1320.0, kDeck + 2000.0}), kGlass);

    // The operator's cab at the front left corner, its front raked.
    const char* c = "operator cab";
    const Vec3 cab{4300.0, -3300.0, 5650.0};
    brep::Body k = brep::makeBox({2000.0, 1800.0, 2300.0}, cab);
    k = step(c, "hollow it out", k, [&](const brep::Body& x) { return x - brep::makeBox({1880.0, 1680.0, 2300.0}, cab - Vec3{0.0, 0.0, 60.0}); });
    const Mat4 rake = T({cab.x + 1000.0, cab.y, cab.z + 1150.0}) * Mat4::rotation(kY, radians(15.0));
    k = step(c, "raked front", k, [&](const brep::Body& x) { return x - brep::makeBox({2000.0, 2400.0, 6000.0}, {1000.0, 0.0, 0.0}).transformed(rake); });
    k = step(c, "windows", k, [&](const brep::Body& x) { return x - brep::makeBox({1100.0, 2000.0, 900.0}, cab + Vec3{-150.0, 0.0, 450.0}); });
    add(c, k, kWhite);
    add("cab windscreen", brep::makeBox({20.0, 1700.0, 2300.0}, {-40.0, 0.0, -1190.0}).transformed(rake), kGlass);
    for (const double s : {-1.0, 1.0}) add("cab side window", brep::makeBox({1080.0, 12.0, 880.0}, cab + Vec3{-150.0, s * 870.0, 450.0}), kGlass);
    add("cab roof", brep::makeBox({2200.0, 2000.0, 100.0}, cab + Vec3{0.0, 0.0, 1200.0}), kPaintDark);
    add("cab floor", brep::makeBox({2000.0, 1800.0, 60.0}, cab - Vec3{0.0, 0.0, 1120.0}), kPaintDark);
    for (const double dx : {-800.0, 800.0}) {
        for (const double dy : {-700.0, 700.0}) {
            add("cab post", brep::makeBox({160.0, 160.0, cab.z - 1150.0 - kDeck}, {cab.x + dx, cab.y + dy, 0.5 * (kDeck + cab.z - 1150.0)}), kPaintDark);
        }
    }

    // The boom hoist winch at the front right of the house.
    add("winch drum", revolveY({{150.0, -600.0}, {560.0, -600.0}, {560.0, -540.0}, {400.0, -540.0}, {400.0, 540.0}, {560.0, 540.0}, {560.0, 600.0},
                                {150.0, 600.0}})
                          .translated({1500.0, -3600.0, kDeck + 700.0}),
        kSteel);
    add("winch shaft", cylinderAlongY(110.0, -4400.0, -2900.0, 1500.0, kDeck + 700.0), kSteel);
    for (const double y : {-4300.0, -2950.0}) add("winch frame", brep::makeBox({900.0, 100.0, 900.0}, {1500.0, y, kDeck + 450.0}), kPaintDark);
    gearMotor("winch drive", 1.6, {1500.0, -2900.0, kDeck + 700.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0});
}

// The A-frame mast and its head with four rope sheaves.
const Vec3 kMastHead{200.0, 0.0, 15700.0};

void mast() {
    std::printf("mast\n");
    const auto leg = [](double s, double z) {
        const double f = (z - 4340.0) / (15300.0 - 4340.0);
        return Vec3{200.0, s * (3000.0 + (450.0 - 3000.0) * f), z};
    };
    for (const double s : {-1.0, 1.0}) add("mast leg", rod(280.0, leg(s, 4340.0), leg(s, 15400.0)), kPaint);
    const double levels[] = {7000.0, 10000.0, 13000.0};
    for (int i = 0; i < 3; ++i) {
        add("mast cross member", rod(160.0, leg(-1.0, levels[i]), leg(1.0, levels[i])), kPaint);
        if (i < 2) {
            add("mast brace", rod(120.0, leg(-1.0, levels[i]), leg(1.0, levels[i + 1])), kPaint);
            add("mast brace", rod(120.0, leg(1.0, levels[i]), leg(-1.0, levels[i + 1])), kPaint);
        }
    }
    add("mast head", brep::makeBox({2000.0, 1500.0, 900.0}, kMastHead), kPaintDark);
    const brep::Body sheave = revolveY({{80.0, -60.0}, {450.0, -60.0}, {450.0, -30.0}, {400.0, 0.0}, {450.0, 30.0}, {450.0, 60.0}, {80.0, 60.0}});
    for (const double x : {-700.0, 700.0}) {
        for (const double y : {-830.0, 830.0}) add("mast sheave", sheave.translated({kMastHead.x + x, y, kMastHead.z}), kSteel);
        add("mast sheave axle", cylinderAlongY(80.0, -920.0, 920.0, kMastHead.x + x, kMastHead.z), kSteel);
    }
}

// ---- lattice booms: four chords of tube in pieces bolted at flanges,
// posts, cross members and diagonals, a gusset plate at every chord node
// with six bolts.

struct TrussSpec {
    int bays;
    double bay, hv, hw, rc, rm, rd;
    int splice;
};

void truss(const std::string& name, const Frame& f, const TrussSpec& s) {
    const Fastener flangeBolt = fastener(24.0, 60.0), gussetBolt = fastener(24.0, 30.0);
    for (const double v : {-s.hv, s.hv}) {
        for (const double w : {0.0, s.hw}) {
            for (int a = 0; a < s.bays; a += s.splice) {
                const int b = std::min(a + s.splice, s.bays);
                add(name + " chord", rod(s.rc, f.at(a * s.bay + (a > 0 ? 30.0 : 0.0), v, w), f.at(b * s.bay - (b < s.bays ? 30.0 : 0.0), v, w)), kPaint);
            }
            for (int a = s.splice; a < s.bays; a += s.splice) {
                const double u = a * s.bay;
                add(name + " chord flange", rod(s.rc + 90.0, f.at(u - 30.0, v, w), f.at(u, v, w)), kPaintDark);
                add(name + " chord flange", rod(s.rc + 90.0, f.at(u, v, w), f.at(u + 30.0, v, w)), kPaintDark);
                for (int k = 0; k < 8; ++k) {
                    const double t = 2.0 * kPi * (k + 0.5) / 8.0, r = s.rc + 50.0;
                    bolt(name + " flange bolt", flangeBolt, f.at(u - 30.0, v + r * std::cos(t), w + r * std::sin(t)), f.u * -1.0);
                }
            }
        }
    }
    for (int i = 0; i <= s.bays; ++i) {
        const double u = i * s.bay;
        for (const double v : {-s.hv, s.hv}) add(name + " post", rod(s.rm, f.at(u, v, 0.0), f.at(u, v, s.hw)), kPaint);
        for (const double w : {0.0, s.hw}) add(name + " cross member", rod(s.rm, f.at(u, -s.hv, w), f.at(u, s.hv, w)), kPaint);
        // Gusset plates outside the side chords.
        for (const double v : {-s.hv, s.hv}) {
            const double side = v > 0.0 ? 1.0 : -1.0, face = v + side * (s.rc + 30.0);
            for (const double w : {0.0, s.hw}) {
                const double in = w > 0.0 ? -1.0 : 1.0;
                add(name + " gusset", f.put(brep::makeBox({600.0, 30.0, 420.0}, {u, v + side * (s.rc + 15.0), w + in * 130.0})), kPaintDark);
                for (const double du : {-200.0, 0.0, 200.0}) {
                    for (const double dw : {200.0, 310.0}) bolt(name + " gusset bolt", gussetBolt, f.at(u + du, face, w + in * dw), f.v * side);
                }
            }
        }
    }
    for (int i = 0; i < s.bays; ++i) {
        const double u0 = i * s.bay, u1 = u0 + s.bay;
        const bool flip = i % 2 == 1;
        for (const double v : {-s.hv, s.hv}) add(name + " diagonal", rod(s.rd, f.at(u0, v, flip ? s.hw : 0.0), f.at(u1, v, flip ? 0.0 : s.hw)), kPaint);
        for (const double w : {0.0, s.hw}) add(name + " diagonal", rod(s.rd, f.at(u0, flip ? s.hv : -s.hv, w), f.at(u1, flip ? -s.hv : s.hv, w)), kPaint);
    }
}

// ---- walkways: gratings of welded bars, brackets, railings

std::size_t gratingCount = 0;

// A grating panel x0..x1 by y0..y1 in a frame, its top at z: bearing bars
// 5 x 30 on edge every 40, cross bars 5 x 5 every 100, a frame of flat bar.
void grating(const Frame& f, double x0, double x1, double y0, double y1, double z) {
    const double ly = y1 - y0, lx = x1 - x0;
    for (const double x : {x0 + 2.5, x1 - 2.5}) add("grating frame bar", f.put(brep::makeBox({5.0, ly, 30.0}, {x, 0.5 * (y0 + y1), z - 15.0})), kGrating);
    for (const double y : {y0 + 2.5, y1 - 2.5}) add("grating frame bar", f.put(brep::makeBox({lx - 10.0, 5.0, 30.0}, {0.5 * (x0 + x1), y, z - 15.0})), kGrating);
    const brep::Body bearing = brep::makeBox({5.0, ly - 10.0, 30.0});
    for (double x = x0 + 40.0; x < x1 - 20.0; x += 40.0) add("grating bearing bar", f.put(bearing.translated({x, 0.5 * (y0 + y1), z - 15.0})), kGrating);
    const brep::Body crossBar = brep::makeBox({lx - 10.0, 5.0, 5.0});
    for (double y = y0 + 100.0; y < y1 - 50.0; y += 100.0) add("grating cross bar", f.put(crossBar.translated({0.5 * (x0 + x1), y, z - 2.5})), kGrating);
    ++gratingCount;
}

// A walkway along a boom from u0 to u1 in panels, between v0 and v1 (the
// railing on v1), its top at w.
void walkway(const std::string& name, const Frame& f, double u0, double u1, double panel, double v0, double v1, double w) {
    const double lo = std::min(v0, v1), hi = std::max(v0, v1);
    for (double u = u0; u < u1 - 1.0; u += panel) grating(f, u, u + panel, lo, hi, w);
    const double rail = v1 - (v1 > v0 ? 30.0 : -30.0);
    for (double u = u0; u < u1 + 1.0; u += panel) {
        add(name + " bracket", f.put(brep::makeBox({90.0, hi - lo + 250.0, 100.0}, {u, 0.5 * (lo + hi) - (v1 > v0 ? 125.0 : -125.0), w - 80.0})), kPaintDark);
        add(name + " railing stanchion", rod(20.0, f.at(u, rail, w), f.at(u, rail, w + 1060.0)), kYellow);
    }
    add(name + " hand rail", rod(24.0, f.at(u0 - 30.0, rail, w + 1060.0), f.at(u1 + 30.0, rail, w + 1060.0)), kYellow);
    add(name + " knee rail", rod(16.0, f.at(u0, rail, w + 550.0), f.at(u1, rail, w + 550.0)), kYellow);
    add(name + " toe board", f.put(brep::makeBox({u1 - u0, 8.0, 100.0}, {0.5 * (u0 + u1), rail, w + 50.0})), kYellow);
}

// ---- belt conveyors: stringers, troughing idler sets, return idlers, the
// troughed belt, a pulley at each end, a gear motor at the head.

void conveyor(const std::string& name, const Frame& f, double u0, double u1, bool headAtStart) {
    const double mid = 0.5 * (u0 + u1), len = u1 - u0;
    for (const double s : {-1.0, 1.0}) add(name + " stringer", f.put(brep::makeBox({len + 600.0, 150.0, 200.0}, {mid, s * 650.0, 300.0})), kPaintDark);
    const auto roller = [](double length) {
        return brep::revolve({{0.0, -25.0}, {18.0, -25.0}, {18.0, 0.0}, {70.0, 0.0}, {70.0, length}, {18.0, length}, {18.0, length + 25.0}, {0.0, length + 25.0}});
    };
    const brep::Body centre = roller(450.0), wing = roller(440.0), back = roller(900.0);
    const double c35 = std::cos(radians(35.0)), s35 = std::sin(radians(35.0));
    for (double u = u0 + 600.0; u < u1 - 500.0; u += 1500.0) {
        add(name + " idler frame", f.put(brep::makeBox({150.0, 1400.0, 60.0}, {u, 0.0, 410.0})), kPaintDark);
        add(name + " idler roller", centre.transformed(f.m() * pointing({u, -225.0, 560.0}, {0.0, 1.0, 0.0})), kSteel);
        for (const double s : {-1.0, 1.0}) {
            add(name + " idler roller", wing.transformed(f.m() * pointing({u, s * 250.0, 570.0}, {0.0, s * c35, s35})), kSteel);
            add(name + " idler post", f.put(brep::makeBox({100.0, 40.0, 150.0}, {u, s * 250.0, 500.0})), kPaintDark);
            add(name + " idler post", f.put(brep::makeBox({100.0, 40.0, 420.0}, {u, s * 660.0, 620.0})), kPaintDark);
        }
    }
    for (double u = 900.0; u < u1 - 300.0; u += 1800.0) {
        if (u < u0 + 300.0) continue;
        add(name + " return roller", back.transformed(f.m() * pointing({u, -450.0, 150.0}, {0.0, 1.0, 0.0})), kSteel);
        for (const double s : {-1.0, 1.0}) add(name + " return hanger", f.put(brep::makeBox({80.0, 40.0, 200.0}, {u, s * 560.0, 160.0})), kPaintDark);
    }
    add(name + " belt", f.put(brep::makeBox({len, 460.0, 16.0}, {mid, 0.0, 638.0})), kRubber);
    for (const double s : {-1.0, 1.0}) {
        add(name + " belt", f.put(brep::makeBox({len, 450.0, 16.0}).rotated(kX, radians(s * 35.0)).translated({mid, s * 389.0, 763.0})), kRubber);
    }
    add(name + " return belt", f.put(brep::makeBox({len, 900.0, 16.0}, {mid, 0.0, 228.0})), kRubber);
    const brep::Body drum = revolveY({{0.0, -500.0}, {195.0, -500.0}, {195.0, 500.0}, {0.0, 500.0}});
    const brep::Body lagging = revolveY({{195.0, -480.0}, {212.0, -480.0}, {212.0, 480.0}, {195.0, 480.0}});
    for (const double u : {u0, u1}) {
        add(name + " pulley", f.put(drum.translated({u, 0.0, 433.0})), kSteel);
        add(name + " pulley lagging", f.put(lagging.translated({u, 0.0, 433.0})), kRubber);
        add(name + " pulley shaft", f.put(cylinderAlongY(60.0, -780.0, 780.0, u, 433.0)), kSteel);
        for (const double s : {-1.0, 1.0}) add(name + " pillow block", f.put(brep::makeBox({260.0, 120.0, 180.0}, {u, s * 650.0, 433.0})), kPaintDark);
    }
    const double head = headAtStart ? u0 : u1;
    gearMotor(name + " drive", 1.4, f.at(head, 780.0, 433.0), f.v * -1.0, f.w);
}

// ---- the bucket wheel boom and the bucket wheel

const TrussSpec kWheelTruss{12, 1800.0, 1200.0, 2400.0, 140.0, 90.0, 75.0, 3};
const double kWheelU = 22800.0, kWheelV = -2300.0, kWheelW = 1400.0;
std::size_t teethCount = 0;

void wheelBoom() {
    std::printf("bucket wheel boom\n");
    const Frame& f = kWheelBoom;
    truss("wheel boom", f, kWheelTruss);
    add("wheel boom pivot pin", cylinderAlongY(160.0, -1850.0, 1850.0, f.o.x, f.o.z), kSteel);
    for (const double s : {-1.0, 1.0}) {
        add("wheel boom pivot lug", f.put(brep::makeBox({700.0, 80.0, 500.0}, {150.0, s * 1300.0, 100.0})), kPaintDark);
        add("wheel boom head plate", f.put(brep::makeBox({2800.0, 60.0, 2800.0}, {22300.0, s * 1370.0, 1200.0})), kPaintDark);
        add("wheel shaft bearing", f.put(revolveY({{290.0, 0.0}, {600.0, 0.0}, {600.0, 160.0}, {290.0, 160.0}}).translated({kWheelU, s > 0 ? 1400.0 : -1560.0, kWheelW})),
            kSteel);
    }
    add("wheel shaft", f.put(cylinderAlongY(280.0, -3250.0, 1500.0, kWheelU, kWheelW)), kSteel);
    add("wheel gearbox", f.put(brep::makeBox({1400.0, 900.0, 1600.0}, {kWheelU, 1850.0, kWheelW})), kPaintDark);
    gearMotor("bucket wheel drive", 3.0, f.at(kWheelU - 700.0, 1850.0, kWheelW), f.u, f.w);
    const brep::Body chute = brep::makeBox({1000.0, 1350.0, 800.0}, {22200.0, -975.0, 1300.0}) - brep::makeBox({900.0, 1250.0, 800.0}, {22200.0, -975.0, 1400.0});
    add("wheel discharge chute", f.put(chute), kPaintDark);
    conveyor("wheel boom conveyor", f, 900.0, 21400.0, true);
    walkway("wheel boom walkway", f, 1800.0, 21600.0, 1800.0, 1400.0, 2300.0, 0.0);
}

void bucketWheel() {
    std::printf("bucket wheel\n");
    const Mat4 wheel = kWheelBoom.m() * T({kWheelU, kWheelV, kWheelW});
    const char* n = "bucket wheel";
    brep::Body b = revolveY({{0.0, -900.0}, {800.0, -900.0}, {800.0, -700.0}, {550.0, -700.0}, {550.0, 700.0}, {800.0, 700.0}, {800.0, 900.0}, {0.0, 900.0}});
    b = step(n, "two rims", b, [](const brep::Body& x) {
        return x | revolveY({{2700.0, 660.0}, {3500.0, 660.0}, {3500.0, 720.0}, {2700.0, 720.0}}) |
               revolveY({{2700.0, -720.0}, {3500.0, -720.0}, {3500.0, -660.0}, {2700.0, -660.0}});
    });
    b = step(n, "sixteen spokes", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) {
            for (int k = 0; k < 8; ++k) y = y | brep::makeBox({260.0, 80.0, 2150.0}, {0.0, s * 690.0, 1725.0}).rotated(kY, radians(22.5 + 45.0 * k));
        }
        return y;
    });
    b = step(n, "shaft bore", b, [](const brep::Body& x) { return x - cylinderAlongY(290.0, -1000.0, 1000.0, 0.0, 0.0); });
    add(n, b.transformed(wheel), kPaint);

    // A bucket, made on top of the wheel (r up, its mouth leading towards
    // +x): sides, back and bottom of plate, open at the mouth, a cutting lip
    // with five teeth in adapters.
    const char* bn = "bucket";
    brep::Body k = alongY({{-700.0, 3350.0}, {700.0, 3350.0}, {900.0, 4000.0}, {600.0, 4500.0}, {-520.0, 4500.0}}, -650.0, 650.0);
    k = step(bn, "hollow it out", k, [](const brep::Body& x) {
        return x - alongY({{-640.0, 3410.0}, {640.0, 3410.0}, {835.0, 4000.0}, {460.0, 4600.0}, {-454.0, 4600.0}}, -600.0, 600.0);
    });
    k = step(bn, "cutting lip", k, [](const brep::Body& x) {
        return x | alongY({{560.0, 4440.0}, {700.0, 4470.0}, {690.0, 4560.0}, {560.0, 4530.0}}, -640.0, 640.0);
    });
    k = step(bn, "bucket bolt holes", k, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double t : {-400.0, -130.0, 130.0, 400.0}) y = y - cylinderAlongY(17.0, -700.0, 700.0, t, 3440.0);
        return y;
    });
    const Vec2 base{660.0, 4510.0}, e{0.6, 0.8}, nrm{-0.8, 0.6};
    const auto map = [&](std::vector<Vec2> sq) {
        for (Vec2& p : sq) p = {base.x + p.x * e.x + p.y * nrm.x, base.y + p.x * e.y + p.y * nrm.y};
        return sq;
    };
    const std::vector<Vec2> wedge = map({{-20.0, -55.0}, {150.0, -50.0}, {300.0, -12.0}, {300.0, 12.0}, {150.0, 50.0}, {-20.0, 55.0}});
    const std::vector<Vec2> socket = map({{-140.0, -70.0}, {10.0, -70.0}, {10.0, 70.0}, {-140.0, 70.0}});
    const Vec2 pinAt{base.x - 70.0 * e.x, base.y - 70.0 * e.y};
    const Fastener bucketBolt = fastener(30.0, 120.0);
    for (int j = 0; j < 14; ++j) {
        const Mat4 m = wheel * Mat4::rotation(kY, radians(360.0 * j / 14.0));
        add("bucket", k.transformed(m), kPaint);
        for (const double y : {-500.0, -250.0, 0.0, 250.0, 500.0}) {
            add("bucket tooth adapter", alongY(socket, y - 60.0, y + 60.0).transformed(m), kTeeth);
            add("bucket tooth", alongY(wedge, y - 50.0, y + 50.0).transformed(m), kTeeth);
            add("bucket tooth pin", cylinderAlongY(22.0, y - 75.0, y + 75.0, pinAt.x, pinAt.y).transformed(m), kSteel);
            ++teethCount;
        }
        for (const double t : {-400.0, -130.0, 130.0, 400.0}) {
            for (const double s : {-1.0, 1.0}) bolt("bucket bolt", bucketBolt, {t, s * 720.0, 3440.0}, {0.0, s, 0.0}, true, m);
        }
    }
}

// ---- the counterweight boom and its counterweight

void counterweightBoom() {
    std::printf("counterweight boom\n");
    const Frame& f = kCwBoom;
    truss("counterweight boom", f, {6, 1800.0, 1000.0, 1800.0, 120.0, 80.0, 70.0, 3});
    for (const double s : {-1.0, 1.0}) add("counterweight boom pivot pin", f.put(cylinderAlongY(120.0, s > 0 ? 700.0 : -1300.0, s > 0 ? 1300.0 : -700.0, 0.0, 0.0)), kSteel);
    // A box hung below the end, the counterweight slabs stacked in it.
    const double u0 = 8400.0, u1 = 10800.0, um = 0.5 * (u0 + u1);
    add("counterweight box floor", f.put(brep::makeBox({u1 - u0, 3200.0, 100.0}, {um, 0.0, -2550.0})), kPaintDark);
    for (const double s : {-1.0, 1.0}) {
        // The long wall towards -y is left off, to show the slabs.
        if (s < 0.0) add("counterweight box wall", f.put(brep::makeBox({u1 - u0, 80.0, 2400.0}, {um, s * 1560.0, -1300.0})), kPaintDark);
        add("counterweight box wall", f.put(brep::makeBox({80.0, 3040.0, 2400.0}, {s > 0 ? u1 - 40.0 : u0 + 40.0, 0.0, -1300.0})), kPaintDark);
        for (const double u : {u0 + 300.0, u1 - 300.0}) add("counterweight hanger", f.put(brep::makeBox({200.0, 60.0, 500.0}, {u, s * 1000.0, -250.0})), kPaintDark);
    }
    for (int k = 0; k < 9; ++k) {
        add("counterweight slab", f.put(brep::makeBox({u1 - u0 - 200.0, 3000.0, 210.0}, {um, 0.0, -2500.0 + 110.0 + 220.0 * k})), kConcrete);
    }
    walkway("counterweight boom walkway", f, 0.0, 7200.0, 1800.0, -1200.0, -2100.0, 0.0);
}

// ---- the discharge boom, its conveyor fed by a chute from the wheel boom

void dischargeBoom() {
    std::printf("discharge boom\n");
    const Frame& f = kDischarge;
    truss("discharge boom", f, {10, 1800.0, 900.0, 1600.0, 110.0, 75.0, 65.0, 5});
    conveyor("discharge conveyor", f, 600.0, 17600.0, false);
    walkway("discharge boom walkway", f, 1800.0, 18000.0, 1800.0, -1130.0, -2030.0, 0.0);
    const brep::Body spout = brep::makeBox({900.0, 1200.0, 1200.0}, {18300.0, 0.0, -100.0}) - brep::makeBox({800.0, 1100.0, 1300.0}, {18300.0, 0.0, -100.0});
    add("discharge spout", f.put(spout), kPaintDark);

    // A trough from below the wheel boom's head pulley down to the tail of
    // the discharge conveyor.
    const Vec3 a = kWheelBoom.at(900.0, 0.0, -300.0), b = f.at(700.0, 0.0, 800.0);
    const Vec3 u = (b - a).normalized(), v = cross(kUp, u).normalized();
    const Frame t{a, u, v, cross(u, v)};
    const double len = (b - a).length();
    add("transfer chute", t.put(brep::makeBox({len, 1000.0, 30.0}, {0.5 * len, 0.0, 0.0})), kPaintDark);
    for (const double s : {-1.0, 1.0}) add("transfer chute", t.put(brep::makeBox({len, 30.0, 500.0}, {0.5 * len, s * 500.0, 250.0})), kPaintDark);
    for (const double at : {0.3, 0.75}) {
        const Vec3 p = t.at(at * len, 0.0, -15.0);
        add("transfer chute support", rod(90.0, {p.x, p.y, kDeck}, p), kPaintDark);
    }
}

// ---- ropes from the mast head to the three booms

void ropes() {
    std::printf("ropes\n");
    const auto rope = [](const Vec3& a, const Vec3& b) {
        add("pendant rope", rod(35.0, a, b), kRope);
        const Vec3 d = (b - a).normalized();
        add("rope socket", rod(70.0, a, a + d * 350.0), kSteel);
        add("rope socket", rod(70.0, b - d * 350.0, b), kSteel);
    };
    const Vec3 front = kMastHead + Vec3{700.0, 0.0, -450.0}, rear = kMastHead + Vec3{-700.0, 0.0, -450.0};
    for (const double s : {-1.0, 1.0}) {
        for (const double d : {-80.0, 80.0}) {
            rope(front + Vec3{0.0, s * 830.0 + d, 0.0}, kWheelBoom.at(14400.0, s * kWheelTruss.hv + d, kWheelTruss.hw));
            rope(rear + Vec3{0.0, s * 830.0 + d, 0.0}, kCwBoom.at(10800.0, -s * 1000.0 + d, 1800.0));
        }
        // The discharge boom from the rear sheaves, its pair splayed.
        const Vec3 end = kDischarge.at(10800.0, -s * 900.0, 1600.0);
        rope(rear + Vec3{0.0, s * 400.0, -300.0}, end);
    }
    // The hoist rope from the winch drum up to the front sheave.
    add("hoist rope", rod(30.0, {1500.0, -3600.0, kDeck + 1100.0}, front + Vec3{0.0, -830.0, 0.0}), kRope);
}

// ---- the deck's railing and a ladder up to it

void deckRailing() {
    const std::vector<Vec2> edge{{-5000.0, -3300.0}, {-3800.0, -4500.0}, {3800.0, -4500.0}, {5000.0, -3300.0}, {5000.0, 3300.0},
                                 {3800.0, 4500.0},   {-3800.0, 4500.0}, {-5000.0, 3300.0}};
    for (std::size_t i = 0; i < edge.size(); ++i) {
        const Vec2 p = edge[i], q = edge[(i + 1) % edge.size()];
        const double len = std::hypot(q.x - p.x, q.y - p.y);
        const int bays = std::max(1, static_cast<int>(std::ceil(len / 1500.0)));
        for (int k = 0; k < bays; ++k) {
            const double f = static_cast<double>(k) / bays;
            const Vec3 at{p.x + (q.x - p.x) * f, p.y + (q.y - p.y) * f, kDeck};
            add("deck railing stanchion", rod(20.0, at, at + Vec3{0.0, 0.0, 1060.0}), kYellow);
        }
        add("deck hand rail", rod(24.0, {p.x, p.y, kDeck + 1060.0}, {q.x, q.y, kDeck + 1060.0}), kYellow);
        add("deck knee rail", rod(16.0, {p.x, p.y, kDeck + 550.0}, {q.x, q.y, kDeck + 550.0}), kYellow);
    }
    const double x = -5150.0;
    for (const double s : {-1.0, 1.0}) add("ladder stringer", brep::makeBox({70.0, 15.0, kDeck + 900.0}, {x, s * 230.0, 0.5 * (kDeck + 900.0)}), kYellow);
    for (double z = 300.0; z < kDeck + 1.0; z += 300.0) add("ladder rung", cylinderAlongY(13.0, -225.0, 225.0, x, z), kSteel);
}

// ---- showing it

std::vector<Painted> without(const std::vector<Painted>& painted, const std::vector<std::string>& words) {
    std::vector<Painted> kept;
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool out = false;
        for (const std::string& w : words) out = out || items[i].name.find(w) != std::string::npos;
        if (!out) kept.push_back(painted[i]);
    }
    return kept;
}

struct Look {
    const char* file;
    Vec3 centre;
    double width, azimuth, elevation;
    std::vector<std::string> hide;  // parts left out of the view
};
const Look kWheelView{"excavator_wheel.png", {26300.0, -2300.0, 5000.0}, 13000.0, -130.0, 14.0};
const Look kCrawlerView{"excavator_crawler.png", {6000.0, -1100.0, 900.0}, 8000.0, -125.0, 14.0};
const Look kSprocketView{"excavator_sprocket.png", {-6800.0, -7600.0, 900.0}, 3600.0, -40.0, 12.0};
const Look kSlewView{"excavator_slewing.png", {2600.0, -1300.0, 3350.0}, 3600.0, -112.0, 22.0,
                     {"crawler", "cab", "winch", "deck ", "hoist rope", "turntable deck", "slewing drive", "machinery house", "ladder"}};
const Look kNodeView{"excavator_boom_node.png", {12400.0, -1200.0, 6500.0}, 4200.0, -110.0, 25.0};
const Look kTurntableView{"excavator_turntable.png", {0.0, -1000.0, 6000.0}, 14000.0, -120.0, 22.0};
const Look kCounterweightView{"excavator_counterweight.png", {-11000.0, 0.0, 7500.0}, 9000.0, -40.0, 15.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创斗轮挖掘机 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:履带、底架、回转支承、回转平台、门架、斗轮臂、斗轮、输送机、配重臂、卸料臂、拉索、走道",
                  items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, l.hide.empty() ? parts : without(parts, l.hide));
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:斗轮 14 个铲斗,%zu 个斗齿,每个斗齿插在齿座里、穿一根销子;斗轮由 16 根轮辐撑起两侧轮缘", teethCount);
    shot(kWheelView, text, 7.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:6 条履带,共 %zu 块履带板、%zu 片链节、%zu 根销轴、%zu 套履带板螺栓", countOf("track shoe") - countOf("shoe bolt") - countOf("shoe nut"),
                  countOf("track link"), countOf("track pin"), countOf("shoe bolt"));
    shot(kCrawlerView, text, 7.0, painted);
    shot(kSprocketView, "驱动链轮:12 个渐开线齿,销轴正好落在齿槽里;每条履带一台减速电机", 5.0, painted);
    std::snprintf(text, sizeof text, "★ 高光:回转支承剖开一角(回转平台和上面的设备暂时隐去):%zu 颗滚珠分两排,上下座圈各车两道滚道,240 齿齿圈与 4 个回转小齿轮啮合",
                  countOf("slewing bearing ball"));
    shot(kSlewView, text, 7.0, painted);
    std::snprintf(text, sizeof text, "桁架节点:每个节点 4 块节点板,每块 6 套螺栓;全机 %zu 套节点板螺栓", countOf("gusset bolt") - countOf("gusset bolt nut"));
    shot(kNodeView, text, 6.0, painted);
    shot(kTurntableView, "回转平台:司机室、机房、提升绞车、A 形门架和四个绳轮", 6.0, painted);
    std::snprintf(text, sizeof text, "配重臂末端的配重箱(一侧墙板不装,露出里面):%zu 块配重板叠放在箱里", countOf("counterweight slab"));
    shot(kCounterweightView, text, 5.5, painted);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "excavator", painted, text);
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
        makeTrackKit();
        crawlerUnit("front crawler", kUnits[0]);
        crawlerUnit("left rear crawler", kUnits[1]);
        crawlerUnit("right rear crawler", kUnits[2]);
        ++group;
        undercarriage();
        ++group;
        slewingBearing();
        ++group;
        turntable();
        deckRailing();
        ++group;
        mast();
        ++group;
        wheelBoom();
        ++group;
        bucketWheel();
        ++group;
        counterweightBoom();
        ++group;
        dischargeBoom();
        ++group;
        ropes();
        std::printf("  %zu teeth, %zu gratings, %d gear motors\n", teethCount, gratingCount, motors);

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/excavator.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/excavator_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/excavator.stl");
        std::printf("[%6.1f s] wrote excavator.step and excavator.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.05 * std::max(box.second.x - box.first.x, 1.9 * (box.second.z - box.first.z));
        const Shadow shadow = castShadow(painted, -1.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<std::string>& hide = {}) {
            writePng(picture(hide.empty() ? painted : without(painted, hide), azimuth, elevation, 2400, 1350, &centre, width, &shadow),
                     directory + "/" + file);
        };
        view("excavator.png", middle, across, -135.0, 20.0);
        view("excavator_high.png", middle - Vec3{0.0, 0.0, 3000.0}, 1.15 * across, -60.0, 40.0);
        view("excavator_rear.png", middle, across, 50.0, 18.0);
        for (const Look* l : {&kWheelView, &kCrawlerView, &kSprocketView, &kSlewView, &kNodeView, &kTurntableView, &kCounterweightView}) {
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, l->hide);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 6000.0});
            makeAssemblyFilm(directory, "excavator", painted, assemblyOrder(), from, middle, across, 60.0, -170.0, -130.0, 22.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "excavator", painted, -1.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

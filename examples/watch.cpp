// An original automatic wristwatch with a flying tourbillon, 42 mm across,
// every part an exact solid: the free-form ones (case, lugs, crystals,
// straps, hands, bridges, springs, rotor) on NURBS surfaces, the rest on
// planes, cylinders, cones, spheres and tori.
//
//   the case middle, a curved profile turned about the axis, four lugs
//   skinned through curved sections, a domed sapphire crystal, the screwed
//   case back with its own crystal, a fluted crown on its stem; two leather
//   straps bending round the wrist with their stitching, spring bars, a pin
//   buckle; the dial: a chapter ring with applied indices and minute marks,
//   leaf hands; the movement, built upside down so that the train is seen
//   from the dial side: a skeletonised main plate, the barrel with its
//   mainspring, ratchet wheel, click and crown wheel, centre, third and
//   fourth wheels with curved spokes and their pinions, two free-form
//   bridges with jewels and blued screws; the flying tourbillon: a cage of
//   two rings, three lyre pillars and a three-armed top, the fixed wheel,
//   escape wheel and pinion, pallet fork with its two ruby pallets, balance
//   wheel with timing screws and the hairspring; behind, the rotor with its
//   heavy rim, ball bearing and reversing wheels.
//
//   cad_watch <out directory> [--pictures]
//
// Writes watch.step, watch.stl, pictures and three films: the making
// (watch_film.mp4 and its captions), the watch put together, going round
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
#include "cad/nurbs.hpp"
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
const Vec3 kSteel{0.80, 0.81, 0.83}, kRhodium{0.70, 0.72, 0.75}, kGold{0.86, 0.68, 0.38}, kBlued{0.12, 0.22, 0.62},
    kRuby{0.80, 0.06, 0.12}, kSapphire{0.85, 0.90, 0.95}, kLeather{0.30, 0.17, 0.09}, kThread{0.90, 0.86, 0.76},
    kDial{0.12, 0.13, 0.16}, kLume{0.92, 0.94, 0.90}, kDark{0.18, 0.18, 0.20}, kTungsten{0.45, 0.46, 0.50};

// ---- the making, for the film

Making making{{
                  {"case middle", "表壳中层", "一条曲线截面绕轴旋转一周", kSteel},
                  {"lug", "表耳", "六个弯曲截面蒙皮", kSteel},
                  {"strap", "表带", "十四个截面沿手腕弯曲蒙皮", kLeather},
                  {"hairspring", "游丝", "两条阿基米德螺线和上下两张直纹面缝合", kSteel},
                  {"main plate", "主夹板", "带十二个镂空窗口的圆板", kRhodium},
                  {"centre wheel", "中心轮", "64 齿的齿轮轮廓,五根弯辐条", kGold},
                  {"escape wheel", "擒纵轮", "20 个钩形齿", kSteel},
                  {"crown", "表冠", "一个圆柱", kSteel},
                  {"screw", "蓝钢螺钉", "一个圆柱头", kBlued},
              },
              {
                  {"flutes", "铣出 24 道防滑槽"},
                  {"slot", "铣出一字槽"},
              },
              {
                  {"hairspring", ""},
                  {"strap", ""},
                  {"centre wheel", ""},
              }};

// ---- placing. Millimetres; the dial faces +z; 12 o'clock is +y, 3 o'clock
// +x. The main plate lies on z = 0..1, the train and the tourbillon above
// it, the rotor below it, the case back below that.

Vec2 operator+(const Vec2& a, const Vec2& b) { return {a.x + b.x, a.y + b.y}; }
Vec2 operator-(const Vec2& a, const Vec2& b) { return {a.x - b.x, a.y - b.y}; }
double degrees(double r) { return r * 180.0 / kPi; }

const double kPlateTop = 1.0;
const Vec2 kBarrel{0.0, 5.7}, kCentre{0.0, 0.0}, kThird{-3.2, -3.08}, kFourth{-1.532, -6.270}, kCage{0.0, -9.2};

Vec2 polar2(double r, double degrees) { return {r * std::cos(radians(degrees)), r * std::sin(radians(degrees))}; }
std::vector<Vec2> circlePoly(double r, int n, const Vec2& c = {}) {
    std::vector<Vec2> p;
    for (int k = 0; k < n; ++k) p.push_back(c + polar2(r, 360.0 * k / n));
    return p;
}
std::vector<Vec2> shifted(std::vector<Vec2> p, const Vec2& by) {
    for (Vec2& q : p) q = q + by;
    return p;
}
brep::Body ringZ(double r0, double r1, double z0, double z1) {
    return brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, z1 - z0}, {r0, z1 - z0}}).translated({0.0, 0.0, z0});
}
brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }
brep::Body at(const brep::Body& b, const Vec2& p) { return b.translated({p.x, p.y, 0.0}); }
brep::Body rodBody(const Vec3& a, const Vec3& b, double r) {
    const Vec3 d = b - a;
    const Vec3 side = std::abs(d.z) < 0.9 * d.length() ? kZ : kX;
    return brep::makeCylinder(r, d.length()).transformed(along(a, d, side));
}

// ---- free-form helpers

// A smooth closed curve through points in the plane z (the first point
// repeated at the end).
nurbs::Curve closedCurve(std::vector<Vec2> p, double z = 0.0) {
    std::vector<Vec3> q;
    for (const Vec2& v : p) q.push_back({v.x, v.y, z});
    q.push_back(q.front());
    return nurbs::interpolate(q, 3);
}
// A solid on a smooth outline, from z0 to z1.
brep::Body plateOf(const std::vector<Vec2>& outline, double z0, double z1) {
    return brep::extrude(closedCurve(outline, z0), {0.0, 0.0, z1 - z0});
}
// A closed rounded rectangle w by h about c in the plane spanned by x, y.
nurbs::Curve roundRect(const Vec3& c, const Vec3& x, const Vec3& y, double w, double h, double r) {
    std::vector<Vec3> p;
    const double cx = 0.5 * w - r, cy = 0.5 * h - r;
    const double cs[4][2] = {{cx, cy}, {-cx, cy}, {-cx, -cy}, {cx, -cy}};
    for (int q = 0; q < 4; ++q) {
        for (int i = 0; i < 4; ++i) {
            const double a = radians(90.0 * q + 30.0 * i);
            p.push_back(c + x * (cs[q][0] + r * std::cos(a)) + y * (cs[q][1] + r * std::sin(a)));
        }
    }
    p.push_back(p.front());
    return nurbs::interpolate(p, 3);
}
// A flat spiral spring: an Archimedean strip from radius r0 to r1 over
// `turns`, `thick` across and `high` tall, about c at height z: its two
// faces are swept straight up, its top and bottom ruled between them, its
// ends capped.
brep::Body spiralSpring(const Vec2& c, double r0, double r1, double turns, double thick, double z, double high, double start) {
    std::vector<Vec3> in, out;
    const int n = static_cast<int>(turns * 32.0);
    for (int i = 0; i <= n; ++i) {
        const double t = static_cast<double>(i) / n, a = radians(start) + 2.0 * kPi * turns * t, r = r0 + (r1 - r0) * t;
        in.push_back({c.x + (r - 0.5 * thick) * std::cos(a), c.y + (r - 0.5 * thick) * std::sin(a), z});
        out.push_back({c.x + (r + 0.5 * thick) * std::cos(a), c.y + (r + 0.5 * thick) * std::sin(a), z});
    }
    const int count = std::max(12, static_cast<int>(turns * 9.0));
    const nurbs::Curve ci = nurbs::approximate(in, 3, count), co = nurbs::approximate(out, 3, count);
    const Vec3 up{0.0, 0.0, high};
    const Mat4 lift = Mat4::translation(up);
    return brep::sew({nurbs::extrude(ci, up), nurbs::extrude(co, up), nurbs::ruled(ci, co), nurbs::ruled(ci.transformed(lift), co.transformed(lift))}, true);
}

// ---- gears

// A wheel: teeth of module m, `spokes` curved spokes between a rim and a
// hub (none for a solid wheel), a bore.
brep::Body wheel(int teeth, double m, double z0, double z1, int spokes, double bore, double curl = 25.0) {
    const double root = 0.5 * m * teeth - 1.25 * m;
    std::vector<std::vector<Vec2>> holes{circlePoly(bore, 48)};
    if (spokes > 0) {
        const double rim = root - std::max(0.35, 0.09 * root), hub = std::max(bore + 0.45, 0.22 * root);
        const double width = std::max(0.16, 0.045 * root);
        for (int k = 0; k < spokes; ++k) {
            const double a0 = 360.0 * k / spokes, a1 = 360.0 * (k + 1) / spokes;
            std::vector<Vec2> w;
            const int n = 10;
            const auto bend = [&](double r) { return curl * (r - hub) / (rim - hub); };
            for (int i = 0; i <= n; ++i) {
                const double r = hub + (rim - hub) * i / n;
                w.push_back(polar2(r, a0 + bend(r) + degrees(width / r)));
            }
            for (int i = 1; i < n; ++i) {
                const double a = a0 + bend(rim) + degrees(width / rim) + (a1 - a0 - 2.0 * degrees(width / rim)) * i / n;
                w.push_back(polar2(rim, a));
            }
            for (int i = n; i >= 0; --i) {
                const double r = hub + (rim - hub) * i / n;
                w.push_back(polar2(r, a1 + bend(r) - degrees(width / r)));
            }
            for (int i = n - 1; i > 0; --i) {
                const double a = a0 + degrees(width / hub) + (a1 - a0 - 2.0 * degrees(width / hub)) * i / n;
                w.push_back(polar2(hub, a));
            }
            holes.push_back(w);
        }
    }
    return brep::extrude(gm::gearOutline(teeth, m, false), z1 - z0, holes).translated({0.0, 0.0, z0});
}
brep::Body pinion(int leaves, double m, double z0, double z1) { return brep::extrude(gm::gearOutline(leaves, m, false), z1 - z0).translated({0.0, 0.0, z0}); }

std::size_t teethCount = 0;
void addWheel(const std::string& name, const brep::Body& b, const Vec3& colour, int teeth) {
    add(name, b, colour);
    teethCount += static_cast<std::size_t>(teeth);
}

// ---- jewels and screws

brep::Body jewelBody() { return ringZ(0.16, 0.55, 0.0, 0.28) | ringZ(0.16, 0.38, 0.28, 0.36); }
void jewel(const Vec2& p, double z) { add("ruby jewel", at(jewelBody(), p).translated({0.0, 0.0, z}), kRuby); }

brep::Body screwBody() {
    static brep::Body screw;
    if (screw.faces.empty()) {
        screw = brep::revolve({{0.0, 0.0}, {0.6, 0.0}, {0.6, 0.24}, {0.5, 0.24}, {0.5, 0.36}, {0.0, 0.36}});
        screw = step("screw", "slot", screw, [](const brep::Body& b) { return b - brep::makeBox({1.4, 0.16, 0.24}, {0.0, 0.0, 0.36}); });
        screw = screw | diskZ(0.3, -0.9, 0.0);
    }
    return screw;
}
void screw(const Vec2& p, double z, double turn) { add("blued screw", at(screwBody().rotated(kZ, radians(turn)), p).translated({0.0, 0.0, z}), kBlued); }

// ================================================================ the case

void caseParts() {
    // Case middle: a curved profile turned once round.
    const nurbs::Curve profile = nurbs::interpolate({{18.2, 0.0, -0.6}, {19.6, 0.0, -0.5}, {20.8, 0.0, 0.6}, {21.2, 0.0, 2.6}, {21.0, 0.0, 5.0},
                                                      {20.3, 0.0, 6.9}, {19.0, 0.0, 7.5}, {18.3, 0.0, 7.2}, {18.0, 0.0, 6.0}, {18.0, 0.0, 0.5},
                                                      {18.2, 0.0, -0.6}},
                                                     3);
    add("case middle", brep::revolve(profile, {0.0, 0.0, 0.0}, kZ), kSteel);
    // Four lugs, skinned through rounded sections that drop and turn down.
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) {
            std::vector<nurbs::Curve> sections;
            for (int k = 0; k < 6; ++k) {
                const double t = k / 5.0;
                const double y = sy * (15.8 + 7.4 * t), z = 4.6 - 3.0 * t * t - 0.4 * t;
                const double tilt = radians(35.0 * t * t);
                const Vec3 c{sx * (12.3 - 0.3 * t), y, z};
                const Vec3 up{0.0, -sy * std::sin(tilt), std::cos(tilt)};
                sections.push_back(roundRect(c, kX, up, 2.6 - 0.2 * t, 4.2 - 1.4 * t, 0.7));
            }
            add("lug", brep::skin(sections, 3), kSteel);
        }
    }
    // The domed sapphire crystal and its gasket.
    const nurbs::Curve dome = nurbs::interpolate({{0.0, 0.0, 7.3}, {6.0, 0.0, 7.75}, {12.0, 0.0, 8.0}, {16.5, 0.0, 7.95}, {18.1, 0.0, 7.6}, {18.1, 0.0, 6.9},
                                                   {16.5, 0.0, 7.15}, {12.0, 0.0, 7.2}, {6.0, 0.0, 7.0}, {0.0, 0.0, 6.6}},
                                                  3);
    add("sapphire crystal", brep::revolve(dome, {0.0, 0.0, 0.0}, kZ), kSapphire);
    add("crystal gasket", ringZ(17.9, 18.25, 6.6, 7.0), kDark);
    // Case back: a ring with a curved flank, its sapphire, six screws.
    const nurbs::Curve back = nurbs::interpolate({{12.0, 0.0, -2.6}, {16.0, 0.0, -2.75}, {18.9, 0.0, -2.2}, {19.7, 0.0, -1.0}, {19.6, 0.0, -0.6},
                                                   {17.6, 0.0, -0.6}, {17.6, 0.0, -1.9}, {12.0, 0.0, -1.9}, {12.0, 0.0, -2.6}},
                                                  3);
    add("case back", brep::revolve(back, {0.0, 0.0, 0.0}, kZ), kSteel);
    add("case back sapphire", diskZ(12.4, -2.5, -2.0), kSapphire);
    for (int k = 0; k < 6; ++k) {
        const Vec2 p = polar2(15.6, 60.0 * k + 30.0);
        add("case back screw", at(screwBody().rotated(kX, kPi).rotated(kZ, radians(20.0 * k)), p).translated({0.0, 0.0, -2.5}), kSteel);
    }
    // The crown at 3 o'clock: fluted, with its tube and the stem.
    brep::Body crown = brep::makeCylinder(3.0, 3.6);
    crown = step("crown", "flutes", crown, [](const brep::Body& b) {
        brep::Body r = b;
        for (int k = 0; k < 24; ++k) {
            const Vec2 p = polar2(3.12, 15.0 * k);
            r = r - brep::makeCylinder(0.32, 3.0).translated({p.x, p.y, 0.3});
        }
        return r;
    });
    add("crown", crown.rotated(kY, kPi / 2.0).translated({21.4, 0.0, 3.0}), kSteel);
    add("crown cap", brep::revolve({{0.0, 0.0}, {2.6, 0.0}, {2.4, 0.4}, {1.6, 0.7}, {0.0, 0.8}}).rotated(kY, kPi / 2.0).translated({25.0, 0.0, 3.0}), kSteel);
    add("crown tube", ringZ(0.6, 1.3, 0.0, 1.6).rotated(kY, kPi / 2.0).translated({20.2, 0.0, 3.0}), kSteel);
    add("winding stem", rodBody({11.5, 0.0, 3.0}, {22.0, 0.0, 3.0}, 0.45), kSteel);
    add("winding pinion", pinion(14, 0.12, 0.0, 1.0).rotated(kY, kPi / 2.0).translated({12.0, 0.0, 3.0}), kSteel);
}

// The straps: leather skinned through sections bending round a wrist of
// 28 mm radius, with stitches along both edges; spring bars; a pin buckle
// on the 6 o'clock strap.
void straps() {
    std::size_t stitches = 0;
    for (const double sy : {1.0, -1.0}) {
        const int count = sy > 0 ? 14 : 12;
        const double pitch = 7.0;
        const auto frame = [&](double deg, double inset, Vec3& c, Vec3& tangent, Vec3& up) {
            const double a = radians(deg), R = 28.0 - inset;
            c = {0.0, sy * (22.6 + R * std::sin(a)), 1.2 - R * (1.0 - std::cos(a))};
            tangent = {0.0, sy * std::cos(a), -std::sin(a)};
            up = {0.0, sy * std::sin(a), std::cos(a)};
        };
        std::vector<nurbs::Curve> sections;
        for (int k = 0; k < count; ++k) {
            const double deg = pitch * k;
            Vec3 c, t, up;
            frame(deg, 0.0, c, t, up);
            const double w = 22.0 - 4.0 * k / (count - 1.0), h = k == 0 ? 3.6 : 3.2 - 0.8 * k / (count - 1.0);
            sections.push_back(roundRect(c, kX, up, w, h, 1.1));
        }
        brep::Body strap = brep::skin(sections, 3);
        step("strap", "", strap, [](const brep::Body& b) { return b; });
        add(sy > 0 ? "strap leather 12" : "strap leather 6", strap, kLeather);
        for (double deg = 3.0; deg < pitch * (count - 1) - 2.0; deg += 2.6) {
            Vec3 c, t, up;
            frame(deg, 0.0, c, t, up);
            const double k = deg / pitch, w = 22.0 - 4.0 * k / (count - 1.0), h = 3.2 - 0.8 * k / (count - 1.0);
            for (const double sx : {-1.0, 1.0}) {
                const Vec3 p = c + Vec3{sx * (0.5 * w - 1.3), 0.0, 0.0} + up * (0.5 * h);
                add("stitch thread", rodBody(p - t * 0.5, p + t * 0.5, 0.16), kThread);
                ++stitches;
            }
        }
        add("spring bar", rodBody({-11.0, sy * 22.6, 1.2}, {11.0, sy * 22.6, 1.2}, 0.55), kSteel);
        if (sy > 0) {
            // Keepers near the end of the 12 o'clock strap.
            for (const double deg : {66.0, 76.0}) {
                Vec3 c, t, up;
                frame(deg, 0.0, c, t, up);
                std::vector<nurbs::Curve> loop;
                for (int k = 0; k < 4; ++k) loop.push_back(roundRect(c + t * (-1.2 + 0.8 * k), kX, up, 20.6, 4.6, 1.6));
                const brep::Body outer = brep::skin(loop, 3);
                (void)outer;
                add("strap keeper leather", outer, Vec3{0.24, 0.13, 0.07});
            }
        } else {
            Vec3 c, t, up;
            frame(pitch * (count - 1) + 4.0, 0.0, c, t, up);
            const Mat4 m = basis(Vec3{-1.0, 0.0, 0.0}, t, up, c);  // right-handed on this side
            const brep::Body frameBody = brep::makeBox({22.0, 6.0, 1.6}, {}) - brep::makeBox({18.4, 3.4, 2.0}, {0.0, -0.4, 0.0});
            add("buckle frame", frameBody.transformed(m), kSteel);
            add("buckle tongue", rodBody(m.transformPoint({0.0, -1.6, 0.0}), m.transformPoint({0.0, 2.8, 1.1}), 0.45), kSteel);
            add("buckle pin", rodBody(m.transformPoint({-10.5, -2.1, 0.0}), m.transformPoint({10.5, -2.1, 0.0}), 0.5), kSteel);
        }
    }
    std::printf("  %zu stitches\n", stitches);
}

// ================================================================ the dial

void dial() {
    add("chapter ring", ringZ(15.4, 17.9, 4.8, 5.15), kDial);
    for (int k = 0; k < 60; ++k) {
        if (k % 5 == 0) continue;
        const Vec2 p = polar2(17.2, 90.0 - 6.0 * k);
        add("minute mark", at(brep::makeBox({0.9, 0.18, 0.08}, {}).rotated(kZ, radians(90.0 - 6.0 * k)), p).translated({0.0, 0.0, 5.19}), kLume);
    }
    for (int k = 0; k < 12; ++k) {
        const double a = 90.0 - 30.0 * k;
        const double length = k % 3 == 0 ? 2.6 : 1.9;
        // Faceted applied indices: a long wedge, polished.
        const std::vector<Vec2> wedge{{-0.5 * length, -0.42}, {0.5 * length, -0.3}, {0.5 * length + 0.25, 0.0}, {0.5 * length, 0.3}, {-0.5 * length, 0.42}};
        add("applied index rhodium", brep::extrude(wedge, 0.35).rotated(kZ, radians(a)).translated({16.35 * std::cos(radians(a)), 16.35 * std::sin(radians(a)), 5.15}), kRhodium);
        if (k % 3 == 0) add("index lume", brep::extrude({{-0.4 * length, -0.18}, {0.4 * length, -0.12}, {0.4 * length, 0.12}, {-0.4 * length, 0.18}}, 0.05)
                                               .rotated(kZ, radians(a))
                                               .translated({16.35 * std::cos(radians(a)), 16.35 * std::sin(radians(a)), 5.5}),
                                           kLume);
    }
    // Hands: free-form leaves at 10:09, on their pipes.
    const auto leaf = [](double length, double width, double tail) {
        return std::vector<Vec2>{{-tail, 0.0}, {-0.6 * tail, -0.5 * width}, {0.0, -0.75 * width}, {0.35 * length, -0.55 * width}, {0.75 * length, -0.28 * width},
                                 {length, 0.0}, {0.75 * length, 0.28 * width}, {0.35 * length, 0.55 * width}, {0.0, 0.75 * width}, {-0.6 * tail, 0.5 * width}};
    };
    const auto turned = [](std::vector<Vec2> p, double deg) {
        for (Vec2& q : p) q = polar2(std::hypot(q.x, q.y), deg + degrees(std::atan2(q.y, q.x)));
        return p;
    };
    add("hour hand", plateOf(turned(leaf(11.0, 1.6, 2.2), 90.0 - 305.0), 5.5, 5.66), kRhodium);
    add("minute hand", plateOf(turned(leaf(15.6, 1.1, 2.8), 90.0 - 54.0), 5.85, 5.99), kRhodium);
    add("hour hand pipe", ringZ(0.45, 0.9, 5.3, 5.66), kRhodium);
    add("minute hand pipe", ringZ(0.3, 0.7, 5.66, 5.99), kRhodium);
    add("hand cap", diskZ(0.55, 5.99, 6.15), kRhodium);
    add("cannon pinion", ringZ(0.3, 0.6, 3.1, 5.7), kSteel);
}

// ================================================================ the movement

void plate() {
    // Skeletonised: the opening for the cage and eleven curved windows.
    std::vector<std::vector<Vec2>> holes{circlePoly(5.9, 120, kCage)};
    const auto window = [](double r0, double r1, double a0, double a1) {
        std::vector<Vec2> w;
        for (int i = 0; i <= 12; ++i) w.push_back(polar2(r1, a0 + (a1 - a0) * i / 12.0));
        for (int i = 12; i >= 0; --i) w.push_back(polar2(r0, a0 + (a1 - a0) * i / 12.0 + 6.0 * std::sin(kPi * i / 12.0)));
        return w;
    };
    for (int k = 0; k < 5; ++k) holes.push_back(window(10.6, 14.8, -35.0 + 26.0 * k + 3.0, -35.0 + 26.0 * (k + 1) - 3.0));
    for (int k = 0; k < 4; ++k) holes.push_back(window(10.6, 14.8, 136.0 + 22.0 * k + 3.0, 136.0 + 22.0 * (k + 1) - 3.0));
    holes.push_back(circlePoly(0.6, 24, kCentre));
    holes.push_back(circlePoly(0.4, 24, kThird));
    holes.push_back(circlePoly(0.4, 24, kFourth));
    brep::Body p = brep::extrude(circlePoly(16.0, 360), kPlateTop, holes);
    step("main plate", "", p, [](const brep::Body& b) { return b; });
    add("main plate rhodium", p, kRhodium);
    for (const Vec2& q : {kCentre, kThird, kFourth}) jewel(q, -0.3);
}

void barrel() {
    const brep::Body drum = wheel(96, 0.115, 1.15, 2.75, 0, 4.7);
    addWheel("barrel drum gold", at(drum, kBarrel), kGold, 96);
    add("barrel floor gold", at(diskZ(4.75, 1.15, 1.35) - diskZ(0.9, 1.0, 1.5), kBarrel), kGold);
    add("barrel arbor", at(diskZ(0.85, 1.2, 4.3), kBarrel), kSteel);
    add("mainspring", spiralSpring(kBarrel, 1.25, 4.45, 7.0, 0.11, 1.4, 1.2, 90.0), Vec3{0.55, 0.56, 0.60});
    // Ratchet and crown wheels on the barrel bridge; the click and its spring.
    std::vector<Vec2> saw;
    for (int k = 0; k < 60; ++k) {
        const double a = 6.0 * k;
        saw.push_back(polar2(2.55, a));
        saw.push_back(polar2(2.85, a + 4.8));
    }
    add("ratchet wheel", at(brep::extrude(saw, 0.4, {circlePoly(0.5, 24)}), kBarrel).translated({0.0, 0.0, 4.25}), kSteel);
    teethCount += 60;
    add("ratchet screw", at(screwBody().rotated(kZ, 0.3), kBarrel).translated({0.0, 0.0, 4.65}), kBlued);
    const Vec2 crownWheelAt = kBarrel + Vec2{3.95, 2.3};
    addWheel("crown wheel", at(wheel(30, 0.1, 4.25, 4.6, 0, 0.35), crownWheelAt), kSteel, 30);
    screw(crownWheelAt, 4.6, 40.0);
    const Vec2 clickAt = kBarrel + Vec2{-3.3, 1.9};
    add("click", at(brep::extrude({{-0.4, -0.3}, {0.3, -0.35}, {0.9, -0.05}, {0.95, 0.15}, {0.2, 0.35}, {-0.4, 0.3}}, 0.3).rotated(kZ, radians(-35.0)), clickAt).translated({0.0, 0.0, 4.25}),
        kSteel);
    std::vector<Vec2> spring;
    for (int i = 0; i <= 10; ++i) spring.push_back(clickAt + Vec2{-0.6 - 2.4 * i / 10.0, -0.2 + 0.9 * std::sin(kPi * i / 10.0)});
    for (int i = 10; i >= 0; --i) spring.push_back(clickAt + Vec2{-0.6 - 2.4 * i / 10.0, -0.38 + 0.9 * std::sin(kPi * i / 10.0)});
    add("click spring", plateOf(spring, 4.25, 4.5), kSteel);
}

void train() {
    // Centre wheel (64) on its pinion (10); third (50 on 10); fourth (45 on 10).
    const brep::Body centre = wheel(64, 0.12, 2.9, 3.08, 5, 0.25, 28.0);
    step("centre wheel", "", centre, [](const brep::Body& b) { return b; });
    addWheel("centre wheel gold", at(centre, kCentre), kGold, 64);
    addWheel("centre pinion", at(pinion(10, 0.12, 1.1, 2.9), kCentre), kSteel, 10);
    add("centre arbor", at(diskZ(0.25, -0.2, 5.4), kCentre), kSteel);
    addWheel("third wheel gold", at(wheel(50, 0.12, 1.4, 1.56, 4, 0.2, -30.0), kThird), kGold, 50);
    addWheel("third pinion", at(pinion(10, 0.12, 2.6, 3.3), kThird), kSteel, 10);
    add("third arbor", at(diskZ(0.2, -0.2, 4.2), kThird), kSteel);
    addWheel("fourth wheel gold", at(wheel(45, 0.12, 2.1, 2.26, 4, 0.2, 30.0), kFourth), kGold, 45);
    addWheel("fourth pinion", at(pinion(10, 0.12, 1.2, 1.8), kFourth), kSteel, 10);
    add("fourth arbor", at(diskZ(0.2, -0.2, 4.2), kFourth), kSteel);
}

void bridges() {
    // The barrel bridge: a free-form plate over the barrel, on three pillars.
    const std::vector<Vec2> barrelBridge{{-7.2, 3.2}, {-5.0, 1.6}, {-1.4, 2.2}, {2.6, 1.4}, {6.2, 3.0}, {7.6, 6.2}, {6.4, 9.6},
                                         {3.0, 11.6}, {-1.6, 11.4}, {-5.2, 10.0}, {-7.4, 7.2}};
    add("barrel bridge rhodium", plateOf(barrelBridge, 3.45, 4.25), kRhodium);
    for (const Vec2& p : {Vec2{-6.2, 4.2}, Vec2{5.8, 4.0}, Vec2{-1.0, 10.6}}) {
        add("bridge pillar", at(diskZ(0.55, kPlateTop, 3.45), p), kSteel);
        screw(p, 4.25, p.x * 20.0);
    }
    jewel(kBarrel, 4.25);
    // The train bridge: a curved arm over centre, third and fourth pivots.
    std::vector<Vec2> arm;
    const std::vector<Vec2> spine{{2.6, 1.0}, kCentre, kThird + Vec2{0.6, 0.3}, kFourth + Vec2{-0.9, 0.4}, {-5.6, -8.0}};
    for (std::size_t i = 0; i < spine.size(); ++i) {
        const Vec2 d = i + 1 < spine.size() ? spine[i + 1] - spine[i] : spine[i] - spine[i - 1];
        const double len = std::hypot(d.x, d.y), w = 1.35 - 0.12 * static_cast<double>(i);
        arm.push_back(spine[i] + Vec2{-d.y / len * w, d.x / len * w});
    }
    for (std::size_t i = spine.size(); i-- > 0;) {
        const Vec2 d = i + 1 < spine.size() ? spine[i + 1] - spine[i] : spine[i] - spine[i - 1];
        const double len = std::hypot(d.x, d.y), w = 1.35 - 0.12 * static_cast<double>(i);
        arm.push_back(spine[i] - Vec2{-d.y / len * w, d.x / len * w});
    }
    add("train bridge rhodium", plateOf(arm, 3.45, 4.15), kRhodium);
    for (const Vec2& p : {Vec2{2.6, 1.0}, Vec2{-5.6, -8.0}}) {
        add("bridge pillar", at(diskZ(0.5, kPlateTop, 3.45), p), kSteel);
        screw(p, 4.15, p.y * 15.0);
    }
    for (const Vec2& p : {kCentre, kThird, kFourth}) jewel(p, 4.15);
}

// ================================================================ the tourbillon

void tourbillon() {
    const Vec2 c = kCage;
    const auto put = [&](const brep::Body& b) { return at(b, c); };
    // The fixed wheel (stationary, 36) on its post under the cage.
    addWheel("fixed wheel", put(wheel(36, 0.1, 1.0, 1.2, 3, 0.45, 20.0)), kSteel, 36);
    add("fixed wheel post", put(ringZ(0.45, 1.1, -0.4, 1.0)), kSteel);
    // The cage: two rings, three lyre pillars, a three-armed top, the cage
    // pinion driven by the fourth wheel.
    add("cage lower ring", put(ringZ(4.4, 4.9, 1.3, 1.55)), kSteel);
    add("cage upper ring", put(ringZ(4.4, 4.9, 4.35, 4.55)), kSteel);
    addWheel("cage pinion", put(pinion(12, 0.12, 1.55, 2.45)), kSteel, 12);
    add("cage arbor", put(diskZ(0.22, 0.6, 5.2)), kSteel);
    for (int k = 0; k < 3; ++k) {
        const double a = 120.0 * k + 30.0;
        std::vector<nurbs::Curve> s;
        for (int i = 0; i < 7; ++i) {
            const double t = i / 6.0, z = 1.5 + 2.9 * t;
            const double r = 4.65 - 0.35 * std::sin(kPi * t), sway = 9.0 * std::sin(2.0 * kPi * t);
            const Vec2 p = c + polar2(r, a + sway);
            s.push_back(nurbs::circle({p.x, p.y, z}, kZ, 0.24 + 0.08 * std::cos(2.0 * kPi * t)));
        }
        add("cage pillar", brep::skin(s, 3), kSteel);
    }
    std::vector<Vec2> top;
    for (int k = 0; k < 3; ++k) {
        const double a = 120.0 * k + 30.0;
        const auto edge = [&](double r, double side) {
            const double bend = 28.0 * (r - 0.9) / 3.8, w = 0.32 + 0.18 * std::pow((r - 0.9) / 3.8, 2.0);
            return polar2(r, a + bend + side * degrees(w / r));
        };
        for (int i = 0; i <= 8; ++i) top.push_back(edge(0.9 + 3.8 * i / 8.0, -1.0));
        top.push_back(polar2(4.85, a + 28.0));
        for (int i = 8; i >= 0; --i) top.push_back(edge(0.9 + 3.8 * i / 8.0, 1.0));
        top.push_back(polar2(1.05, a + 60.0));
    }
    add("cage top bridge", plateOf(shifted(top, c), 4.55, 4.75), kSteel);
    add("cage seconds hand", plateOf(shifted({{-0.4, -0.12}, {2.6, -0.1}, {3.6, 0.0}, {2.6, 0.1}, {-0.4, 0.12}, {-0.6, 0.0}}, c), 4.8, 4.88), kBlued);
    jewel(c, 4.75);

    // Escape wheel (20 club teeth) and its pinion, meshing with the fixed wheel.
    const Vec2 e = c + Vec2{2.55, 0.0};
    std::vector<Vec2> teeth;
    for (int k = 0; k < 20; ++k) {
        const double a = 18.0 * k;
        teeth.push_back(polar2(1.22, a));
        teeth.push_back(polar2(1.62, a + 5.0));
        teeth.push_back(polar2(1.66, a + 8.5));
        teeth.push_back(polar2(1.42, a + 9.5));
    }
    std::vector<std::vector<Vec2>> windows{circlePoly(0.12, 24)};
    for (int k = 0; k < 4; ++k) {
        std::vector<Vec2> w;
        for (int i = 0; i <= 8; ++i) w.push_back(polar2(1.02, 90.0 * k + 14.0 + 62.0 * i / 8.0));
        for (int i = 8; i >= 0; --i) w.push_back(polar2(0.42, 90.0 * k + 22.0 + 46.0 * i / 8.0));
        windows.push_back(w);
    }
    const brep::Body escape = brep::extrude(teeth, 0.16, windows).translated({0.0, 0.0, 2.0});
    step("escape wheel", "", escape, [](const brep::Body& b) { return b; });
    addWheel("escape wheel", at(escape, e), kSteel, 20);
    addWheel("escape pinion", at(pinion(7, 0.1, 1.0, 1.9), e), kSteel, 7);
    add("escape arbor", at(diskZ(0.12, 0.9, 4.4), e), kSteel);
    // The pallet fork: an anchor with two ruby pallets, its fork towards the
    // balance staff.
    const Vec2 pivot = c + Vec2{1.15, 1.05};
    add("pallet fork", at(brep::extrude({{-0.25, -0.2}, {1.3, -1.05}, {1.85, -0.75}, {1.6, -0.45}, {0.35, 0.15}, {0.25, 0.55}, {-1.05, -0.3}, {-1.25, -0.12}, {-0.95, 0.05}}, 0.15),
                          pivot)
                           .translated({0.0, 0.0, 2.25}),
        kSteel);
    for (const Vec2& p : {Vec2{1.72, -0.85}, Vec2{-1.12, -0.18}}) add("ruby pallet", at(brep::makeBox({0.14, 0.42, 0.15}, {0.0, 0.0, 2.32}).rotated(kZ, radians(30.0)), pivot + p), kRuby);
    add("pallet arbor", at(diskZ(0.1, 1.6, 4.4), pivot), kSteel);
    // The balance: rim, three curved arms, eight timing screws; its staff,
    // roller with the impulse jewel, and the hairspring with its stud.
    std::vector<std::vector<Vec2>> arms{circlePoly(0.15, 24)};
    for (int k = 0; k < 3; ++k) {
        std::vector<Vec2> w;
        const double a0 = 120.0 * k;
        for (int i = 0; i <= 10; ++i) w.push_back(polar2(0.7 + 2.15 * i / 10.0, a0 + 12.0 + 18.0 * i / 10.0));
        for (int i = 1; i < 10; ++i) w.push_back(polar2(2.85, a0 + 30.0 + 70.0 * i / 10.0));
        for (int i = 10; i >= 0; --i) w.push_back(polar2(0.7 + 2.15 * i / 10.0, a0 + 108.0 + 18.0 * i / 10.0));
        for (int i = 9; i > 0; --i) w.push_back(polar2(0.7, a0 + 12.0 + 96.0 * i / 10.0));
        arms.push_back(w);
    }
    add("balance wheel gold", put(brep::extrude(circlePoly(3.2, 180), 0.32, arms).translated({0.0, 0.0, 2.7})), kGold);
    for (int k = 0; k < 8; ++k) {
        const double a = 45.0 * k + 22.5;
        const Vec2 p0 = c + polar2(3.15, a), p1 = c + polar2(3.55, a);
        add("timing screw gold", rodBody({p0.x, p0.y, 2.86}, {p1.x, p1.y, 2.86}, 0.12), kGold);
    }
    add("balance staff", put(diskZ(0.1, 1.6, 4.4)), kSteel);
    add("roller", put(diskZ(0.45, 2.3, 2.45)), kSteel);
    add("impulse ruby", put(diskZ(0.06, 2.2, 2.45).translated({0.0, 0.38, 0.0})), kRuby);
    const brep::Body hairspring = spiralSpring(c, 0.45, 2.45, 11.0, 0.045, 3.25, 0.22, 0.0);
    step("hairspring", "", hairspring, [](const brep::Body& b) { return b; });
    add("hairspring", hairspring, Vec3{0.30, 0.32, 0.38});
    add("hairspring collet", put(ringZ(0.1, 0.42, 3.25, 3.47)), kSteel);
    add("hairspring stud", at(brep::makeBox({0.4, 0.4, 0.9}, {0.0, 0.0, 3.6}), c + polar2(2.45, 0.0)), kSteel);
}

// ================================================================ the rotor side

void rotor() {
    add("rotor bearing", ringZ(0.9, 1.7, -1.9, -0.25), kSteel);
    for (int k = 0; k < 14; ++k) {
        const Vec2 p = polar2(1.3, 360.0 * k / 14.0);
        add("rotor bearing ball", brep::makeSphere(0.17).translated({p.x, p.y, -1.0}), kDark);
    }
    // The rotor: a free-form plate from the bearing to a curved rim, the
    // heavy tungsten segment on its edge.
    std::vector<Vec2> plate;
    for (int i = 0; i <= 16; ++i) plate.push_back(polar2(14.6, 200.0 + 140.0 * i / 16.0));
    plate.push_back(polar2(12.0, 344.0));
    plate.push_back({4.0, -3.2});
    plate.push_back({1.9, -0.4});
    plate.push_back({0.0, 2.0});
    plate.push_back({-1.9, -0.4});
    plate.push_back({-4.0, -3.2});
    plate.push_back(polar2(12.0, 196.0));
    add("rotor gold", plateOf(plate, -1.4, -1.05), kGold);
    std::vector<Vec2> weight;
    for (int i = 0; i <= 16; ++i) weight.push_back(polar2(15.3, 205.0 + 130.0 * i / 16.0));
    for (int i = 16; i >= 0; --i) weight.push_back(polar2(12.6, 205.0 + 130.0 * i / 16.0));
    add("rotor tungsten weight", plateOf(weight, -1.75, -0.6), kTungsten);
    add("rotor screw", screwBody().rotated(kX, kPi).translated({0.0, 0.0, -1.95}), kBlued);
    for (const Vec2& p : {Vec2{4.2, 5.2}, Vec2{-4.4, 5.0}}) addWheel("reversing wheel", at(wheel(40, 0.1, -0.55, -0.35, 4, 0.2, 18.0), p), kSteel, 40);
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

const Look kDialLook{"watch_dial.png", {0.0, 0.0, 4.0}, 52.0, -90.0, 62.0};
const Look kTourbillon{"watch_tourbillon.png", {0.0, -9.2, 3.0}, 15.0, -60.0, 40.0};
const Look kTrain{"watch_train.png", {-1.0, 0.0, 3.0}, 26.0, -120.0, 45.0};
const Look kBack{"watch_back.png", {0.0, 0.0, -1.0}, 52.0, 100.0, -60.0};
const Look kCrown{"watch_crown.png", {20.0, 0.0, 3.0}, 18.0, 160.0, 22.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创 陀飞轮自动机械表 · 制作过程  %zu 个零件,%zu 个面,自由曲面和精确解析曲面", items.size(), faces);
    showcase::record(text, 4.5, {});
    making.record(-60.0, 35.0);
    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:主夹板、发条盒、轮系、夹板、陀飞轮、摆陀、表盘与指针、表壳、表带", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 24.0, inOrder, true);
    const std::vector<Painted> open = filtered(painted, {"sapphire crystal"}, false);
    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    shot(kTourbillon, "★ 高光:飞行陀飞轮:三根琴形立柱、三臂弯曲顶板、擒纵轮、擒纵叉和两颗红宝石叉瓦、摆轮与十一圈游丝", 8.0, open);
    shot(kTrain, "镂空主夹板上的轮系:中心轮、三轮、四轮都是弯曲辐条,两块自由曲面夹板、红宝石轴承和蓝钢螺钉", 7.0, open);
    shot(kBack, "背面:金摆陀和钨金重块、陶瓷球轴承、换向轮", 6.0, painted);
    shot(kCrown, "表冠:24 道防滑槽,表耳由弯曲截面蒙皮而成", 5.0, painted);
    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %zu 个齿 · %d 个无效实体", items.size(), faces, teethCount, invalid);
    makeFilm(directory, "watch", painted, text);
    film.on = false;
}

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
        section("plate", plate);
        ++group;
        section("barrel", barrel);
        ++group;
        section("train", train);
        ++group;
        section("bridges", bridges);
        ++group;
        section("tourbillon", tourbillon);
        ++group;
        section("rotor", rotor);
        ++group;
        section("dial", dial);
        ++group;
        section("case", caseParts);
        ++group;
        section("straps", straps);
        std::size_t splineParts = 0;
        for (const Item& it : items) splineParts += brep::hasSplines(it.body) ? 1 : 0;
        std::printf("  %zu teeth, %zu free-form parts, %d sections failed\n", teethCount, splineParts, sectionsFailed);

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/watch.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/watch_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/watch.stl");
        std::printf("[%6.1f s] wrote watch.step and watch.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto bounds = boundsOf(all);
        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.15 * std::max(bounds.second.x - bounds.first.x, (bounds.second.z - bounds.first.z) * 16.0 / 9.0);
        const Shadow shadow = castShadow(painted, bounds.first.z - 0.5);
        const std::vector<Painted> open = filtered(painted, {"sapphire crystal"}, false);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const std::vector<Painted>& parts, const Shadow* s) {
            writePng(picture(parts, azimuth, elevation, 2400, 1350, &centre, width, s), directory + "/" + file);
        };
        const Vec3 head{0.0, 0.0, 2.0};
        view("watch.png", head, 95.0, -60.0, 34.0, open, &shadow);
        for (const Look* l : {&kDialLook, &kTourbillon, &kTrain, &kCrown}) view(l->file, l->centre, l->width, l->azimuth, l->elevation, open, &shadow);
        view(kBack.file, kBack.centre, kBack.width, kBack.azimuth, kBack.elevation, filtered(painted, {"case back sapphire"}, false), nullptr);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 30.0});
            makeAssemblyFilm(directory, "watch", painted, assemblyOrder(), from, middle, across, 30.0, -80.0, -30.0, 32.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "watch", painted, bounds.first.z - 0.5, 14.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

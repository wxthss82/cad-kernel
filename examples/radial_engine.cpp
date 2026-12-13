// An original nine-cylinder radial aero engine with its propeller, about
// 2.6 m across the blades and 1.7 m across the cowling: small, but nearly
// every face curved.
//
//   the crankcase, nose case and accessory case turned about the axis;
//   nine cylinders, each a barrel of tapered cooling fins and a head of
//   fins that grow towards its middle, a domed top, two rocker boxes with
//   their cover bolts, two pushrod tubes with packing nuts, two spark
//   plugs with leads swept round to the front and rear ignition rings, an
//   intake pipe swept out of the diffuser case, an exhaust pipe swept into
//   the collector ring; through-bolts, base nuts; the accessories at the
//   back (magnetos, starter, generator, oil pump, carburettor); the engine
//   mount ring with its struts; a three-bladed propeller whose blades are
//   skinned through twisted airfoil sections, with yellow tips; a free-form
//   spinner; a NACA cowling opened for the view.
//
//   cad_radial_engine <out directory> [--pictures]
//
// Writes radial_engine.step, radial_engine.stl, pictures and three films.
// With --pictures only the pictures.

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
#include "showcase.hpp"

using namespace cad;
using namespace showcase;
using namespace assembly;

namespace {

constexpr Vec3 kX{1.0, 0.0, 0.0}, kY{0.0, 1.0, 0.0}, kZ{0.0, 0.0, 1.0};
constexpr int kCylinders = 9;

// ---- colours
const Vec3 kAluminium{0.74, 0.75, 0.77}, kBarrel{0.30, 0.30, 0.31}, kCase{0.58, 0.59, 0.61}, kSteel{0.80, 0.81, 0.83},
    kBlack{0.06, 0.06, 0.07}, kYellow{0.95, 0.74, 0.08}, kExhaust{0.46, 0.33, 0.24}, kBrass{0.78, 0.60, 0.30},
    kLead{0.62, 0.16, 0.10}, kCeramic{0.93, 0.92, 0.88}, kCowl{0.72, 0.08, 0.07}, kRubber{0.10, 0.10, 0.10}, kPolished{0.82, 0.83, 0.84};

Making making{{
                  {"cylinder barrel", "气缸筒", "十六片锥形散热片的截面绕轴旋转", kBarrel},
                  {"cylinder head", "气缸头", "中间更大的散热片和圆顶", kAluminium},
                  {"propeller blade", "桨叶", "十个扭转翼型截面蒙皮", kBlack},
                  {"spinner", "整流罩", "一条自由曲线绕轴旋转", kPolished},
                  {"crankcase", "曲轴箱", "一条折线截面绕轴旋转", kCase},
              },
              {
                  {"bore", "镗出缸孔"},
              },
              {
                  {"cylinder barrel", ""},
                  {"propeller blade", ""},
              }};

// ---- helpers

brep::Body ringZ(double r0, double r1, double z0, double z1) {
    return brep::revolve({{r0, 0.0}, {r1, 0.0}, {r1, z1 - z0}, {r0, z1 - z0}}).translated({0.0, 0.0, z0});
}
brep::Body diskZ(double r, double z0, double z1) { return brep::makeCylinder(r, z1 - z0).translated({0.0, 0.0, z0}); }
Vec3 sideOf(const Vec3& d) { return std::abs(d.z) < 0.9 * d.length() ? kZ : kX; }
// A body made along z from z = 0, laid from a along the direction d.
brep::Body laid(const brep::Body& b, const Vec3& a, const Vec3& d) { return b.transformed(along(a, d, sideOf(d))); }
brep::Body rodBody(const Vec3& a, const Vec3& b, double r) {
    const Vec3 d = b - a;
    return laid(brep::makeCylinder(r, d.length()), a, d.normalized());
}

// A profile up the outside of a finned cylinder, from z0 to z1 about a core
// of radius rc: fins at the given heights, each `base` thick at the core and
// `tip` thick at its radius. Slanted flanks become cones, tips cylinders.
struct Fin {
    double z, radius, base, tip;
};
std::vector<Vec2> finned(double rc, double z0, double z1, const std::vector<Fin>& fins) {
    std::vector<Vec2> p{{rc, z0}};
    for (const Fin& f : fins) {
        p.push_back({rc, f.z - 0.5 * f.base});
        p.push_back({f.radius, f.z - 0.5 * f.tip});
        p.push_back({f.radius, f.z + 0.5 * f.tip});
        p.push_back({rc, f.z + 0.5 * f.base});
    }
    p.push_back({rc, z1});
    return p;
}

std::size_t curvedFaces(const brep::Body& b) {
    std::size_t n = 0;
    for (const brep::Face& f : b.faces) n += f.surface.type != brep::SurfaceType::Plane ? 1 : 0;
    return n;
}

// ---- the cylinders. Each is made in its own frame: z out along the
// cylinder from the engine axis, x forward along the axis, y round it.

brep::Body barrelBody() {
    std::vector<Fin> fins;
    for (int k = 0; k < 16; ++k) fins.push_back({330.0 + 13.0 * k, 112.0 - 0.6 * k, 6.0, 2.4});
    std::vector<Vec2> p = finned(84.0, 300.0, 545.0, fins);
    p.insert(p.begin(), Vec2{60.0, 300.0});
    p.push_back({60.0, 545.0});
    const brep::Body solid = brep::revolve(p);
    return step("cylinder barrel", "bore", solid, [](const brep::Body& b) { return b - diskZ(77.5, 290.0, 560.0); });
}

brep::Body headBody() {
    std::vector<Fin> fins;
    for (int k = 0; k < 12; ++k) {
        const double t = k / 11.0;
        fins.push_back({552.0 + 13.0 * k, 112.0 + 26.0 * std::sin(kPi * t), 6.5, 2.6});
    }
    std::vector<Vec2> p{{0.0, 545.0}};
    const std::vector<Vec2> outside = finned(92.0, 545.0, 705.0, fins);
    p.insert(p.end(), outside.begin(), outside.end());
    p.push_back({84.0, 718.0});
    p.push_back({62.0, 730.0});
    p.push_back({30.0, 736.0});
    p.push_back({0.0, 737.0});
    brep::Body head = brep::revolve(p);
    step("cylinder head", "", head, [](const brep::Body& b) { return b; });
    return head;
}

brep::Body rockerBox() {
    // Along its own z, centred; laid along x on the head.
    return brep::revolve({{0.0, 0.0}, {22.0, 0.0}, {30.0, 10.0}, {30.0, 200.0}, {26.0, 214.0}, {12.0, 220.0}, {0.0, 220.0}});
}

brep::Body sparkPlug() {
    return brep::revolve({{0.0, 0.0}, {7.0, 0.0}, {7.0, 18.0}, {12.0, 18.0}, {12.0, 30.0}, {8.0, 32.0}, {7.0, 58.0}, {4.0, 62.0}, {3.0, 74.0}, {0.0, 74.0}});
}

void cylinder(int i, const brep::Body& barrel, const brep::Body& head) {
    const double theta = radians(180.0 + 40.0 * i);
    const Vec3 radial{std::cos(theta), std::sin(theta), 0.0};
    const Mat4 frame = basis(kZ, cross(radial, kZ), radial);
    const std::string n = "cylinder " + std::to_string(i + 1) + " ";
    const auto put = [&](const std::string& name, const brep::Body& b, const Vec3& colour) { add(n + name, b.transformed(frame), colour); };

    put("barrel", barrel, kBarrel);
    put("base flange", ringZ(78.0, 104.0, 300.0, 316.0), kBarrel);
    for (int k = 0; k < 8; ++k) {
        const double a = radians(22.5 + 45.0 * k);
        put("base nut", brep::revolve({{0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {7.0, 14.0}, {0.0, 14.0}}).translated({118.0 * std::cos(a), 118.0 * std::sin(a), 316.0}), kSteel);
    }
    put("head", head, kAluminium);

    // Rocker boxes along x on the head, their cover bolts; pushrod tubes up
    // from the nose case to their front ends, with packing nuts.
    for (const double y : {-46.0, 46.0}) {
        put("rocker box", rockerBox().transformed(along({-80.0, y, 706.0}, kX, kZ)), kAluminium);
        for (const double x : {-20.0, 60.0}) put("rocker cover bolt", brep::revolve({{0.0, 0.0}, {7.0, 0.0}, {7.0, 8.0}, {4.0, 11.0}, {0.0, 11.0}}).translated({x, y, 734.0}), kSteel);
        const Vec3 low{150.0, y, 250.0}, high{150.0, y, 690.0};
        put("pushrod tube", rodBody(low, high, 11.0), kAluminium);
        put("pushrod packing nut", ringZ(10.0, 16.0, 0.0, 14.0).translated(low + Vec3{0.0, 0.0, 6.0}), kBrass);
        put("pushrod packing nut", ringZ(10.0, 16.0, 0.0, 14.0).translated(high + Vec3{0.0, 0.0, -24.0}), kBrass);
        put("pushrod elbow", brep::makeSphere(17.0).translated(high), kAluminium);
    }

    // Spark plugs, front and rear, with leads swept to the ignition rings.
    for (const double sx : {1.0, -1.0}) {
        const double y = 40.0 * sx;
        const Vec3 seat{sx * 128.0, y, 640.0}, out{sx, 0.0, 0.0};
        put("spark plug ceramic", laid(sparkPlug(), seat, out), kCeramic);
        put("spark plug shell", laid(ringZ(12.5, 14.5, 16.0, 30.0), seat, out), kSteel);
        const brep::Path lead = brep::Path(seat + out * 74.0, out).line(14.0).arc(34.0, kPi / 2.0, {0.0, 0.0, -1.0}).line(212.0);
        put("ignition lead", brep::sweepCircle(4.5, lead), kLead);
    }

    // Intake from the diffuser case; exhaust into the collector ring.
    const brep::Path intake = brep::Path({-262.0, 0.0, 230.0}, kZ).line(310.0).arc(62.0, kPi / 2.0, kX).line(76.0);
    put("intake pipe", brep::sweepCircle(26.0, intake), kCase);
    put("intake flange", laid(ringZ(24.0, 40.0, 0.0, 10.0), {-134.0, 0.0, 602.0}, kX), kCase);
    const brep::Path exhaust = brep::Path({122.0, 0.0, 600.0}, kX).line(42.0).arc(72.0, kPi / 2.0, {0.0, 0.0, -1.0}).line(66.0);
    put("exhaust pipe", brep::sweepCircle(30.0, exhaust), kExhaust);
    put("exhaust flange", laid(ringZ(28.0, 46.0, 0.0, 10.0), {122.0, 0.0, 600.0}, kX), kExhaust);
}

void cylinders() {
    const brep::Body barrel = barrelBody(), head = headBody();
    for (int i = 0; i < kCylinders; ++i) cylinder(i, barrel, head);
}

// ---- the case, rings and accessories (engine frame: z forward)

void crankcase() {
    const brep::Body body = brep::revolve({{0.0, -340.0}, {170.0, -340.0}, {196.0, -326.0}, {236.0, -310.0}, {262.0, -290.0}, {262.0, -170.0}, {286.0, -150.0},
                                           {300.0, -128.0}, {312.0, -112.0}, {312.0, 112.0}, {300.0, 128.0}, {280.0, 148.0}, {240.0, 200.0}, {200.0, 268.0},
                                           {176.0, 300.0}, {176.0, 336.0}, {140.0, 350.0}, {0.0, 350.0}});
    step("crankcase", "", body, [](const brep::Body& b) { return b; });
    add("crankcase", body, kCase);
    add("diffuser band", ringZ(262.0, 272.0, -280.0, -180.0), kCase);
    // Through-bolts between the cylinders, their nuts.
    for (int k = 0; k < kCylinders; ++k) {
        const double a = radians(200.0 + 40.0 * k);
        const Vec3 p{292.0 * std::cos(a), 292.0 * std::sin(a), 0.0};
        add("through bolt", rodBody(p + Vec3{0.0, 0.0, -124.0}, p + Vec3{0.0, 0.0, 124.0}, 7.0), kSteel);
        for (const double z : {-126.0, 114.0}) add("through bolt nut", brep::revolve({{0.0, 0.0}, {12.0, 0.0}, {12.0, 9.0}, {9.0, 12.0}, {0.0, 12.0}}).translated(p + Vec3{0.0, 0.0, z}), kSteel);
    }
    // The propeller shaft and its thrust nut.
    add("propeller shaft", diskZ(62.0, 340.0, 560.0), kSteel);
    add("thrust nut", brep::revolve({{40.0, 0.0}, {80.0, 0.0}, {80.0, 22.0}, {70.0, 30.0}, {40.0, 30.0}}).translated({0.0, 0.0, 352.0}), kSteel);
    // Ignition rings and the exhaust collector.
    add("front ignition ring", brep::makeTorus(360.0, 12.0).translated({0.0, 0.0, 232.0}), kBrass);
    add("rear ignition ring", brep::makeTorus(360.0, 12.0).translated({0.0, 0.0, -232.0}), kBrass);
    add("exhaust collector ring", brep::makeTorus(470.0, 38.0).translated({0.0, 0.0, 236.0}), kExhaust);
    const brep::Path tail = brep::Path({0.0, -470.0, 236.0}, {0.0, -1.0, 0.0}).arc(140.0, kPi / 2.0, {0.0, 0.0, -1.0}).line(420.0);
    add("exhaust tail pipe", brep::sweepCircle(44.0, tail), kExhaust);
}

void accessories() {
    // On the rear face of the accessory case, all along the axis.
    const auto mount = [](const std::string& name, const Vec2& at, double r, double length, const Vec3& colour) {
        add(name, brep::revolve({{0.0, 0.0}, {r + 8.0, 0.0}, {r + 8.0, 10.0}, {r, 14.0}, {r, length - 12.0}, {r - 10.0, length}, {0.0, length}})
                      .rotated(kX, kPi)
                      .translated({at.x, at.y, -340.0}),
            colour);
        for (int k = 0; k < 4; ++k) {
            const double a = radians(45.0 + 90.0 * k);
            add(name + " stud", diskZ(5.0, 0.0, 16.0).rotated(kX, kPi).translated({at.x + (r + 4.0) * std::cos(a), at.y + (r + 4.0) * std::sin(a), -350.0}), kSteel);
        }
    };
    mount("starter", {0.0, 0.0}, 72.0, 190.0, kBlack);
    mount("left magneto", {-118.0, 104.0}, 46.0, 150.0, kBlack);
    mount("right magneto", {118.0, 104.0}, 46.0, 150.0, kBlack);
    mount("generator", {-126.0, -86.0}, 52.0, 210.0, kCase);
    mount("oil pump", {126.0, -86.0}, 38.0, 110.0, kCase);
    for (const double sx : {-1.0, 1.0}) {
        add("magneto cap", brep::makeSphere(40.0).translated({sx * 118.0, 104.0, -490.0}), kBlack);
        add("magneto lead", brep::sweepCircle(6.0, brep::Path({sx * 118.0, 144.0, -440.0}, kY).arc(90.0, kPi / 2.0, kZ).line(110.0)), kLead);
    }
    // The carburettor under the diffuser case, its throat and air scoop.
    add("carburettor body", brep::makeBox({150.0, 130.0, 150.0}, {0.0, -330.0, -250.0}), kCase);
    add("carburettor throat", diskZ(52.0, 0.0, 120.0).rotated(kX, kPi / 2.0).translated({0.0, -390.0, -250.0}), kCase);
    add("carburettor stud", brep::revolve({{0.0, 0.0}, {12.0, 0.0}, {12.0, 18.0}, {0.0, 18.0}}).rotated(kX, kPi / 2.0).translated({0.0, -265.0, -250.0}), kSteel);
    add("air scoop", brep::sweepCircle(58.0, brep::Path({0.0, -510.0, -250.0}, {0.0, -1.0, 0.0}).arc(110.0, kPi / 2.0, kZ).line(160.0)), kCase);
}

void mount() {
    const double z = -470.0;
    add("engine mount ring", brep::makeTorus(430.0, 16.0).translated({0.0, 0.0, z}), kBlack);
    for (int k = 0; k < kCylinders; ++k) {
        const double a = radians(200.0 + 40.0 * k);
        const Vec3 boss{238.0 * std::cos(a), 238.0 * std::sin(a), -300.0}, onRing{430.0 * std::cos(a), 430.0 * std::sin(a), z};
        add("mount bushing rubber", laid(ringZ(8.0, 22.0, 0.0, 24.0), boss, (onRing - boss).normalized()), kRubber);
        add("mount strut", rodBody(boss + (onRing - boss).normalized() * 24.0, onRing, 10.0), kBlack);
    }
    for (const double a : {45.0, 135.0, 225.0, 315.0}) {
        const Vec3 onRing{430.0 * std::cos(radians(a)), 430.0 * std::sin(radians(a)), z}, pickup{560.0 * std::cos(radians(a)), 560.0 * std::sin(radians(a)), -900.0};
        add("mount longeron", rodBody(onRing, pickup, 18.0), kBlack);
        add("firewall pickup", brep::makeSphere(30.0).translated(pickup), kSteel);
    }
}

// ---- the propeller (free-form)

// A closed airfoil section, centred on c, in the plane spanned by the
// chordwise direction t and the axial direction a, chord and thickness,
// turned by `pitch` degrees.
nurbs::Curve airfoil(const Vec3& c, const Vec3& t, const Vec3& a, double chord, double thick, double camber, double pitch) {
    std::vector<Vec3> p;
    const int n = 20;
    const double cp = std::cos(radians(pitch)), sp = std::sin(radians(pitch));
    const double round = std::clamp((thick / chord - 0.3) / 0.7, 0.0, 1.0);  // 1 at a round shank
    for (int i = 0; i < n; ++i) {
        const double ang = 2.0 * kPi * i / n;
        const double u = 0.5 * (1.0 + std::cos(ang));
        const double yt = 5.0 * (0.2969 * std::sqrt(u) - 0.126 * u - 0.3516 * u * u + 0.2843 * u * u * u - 0.1015 * u * u * u * u);
        const double side = std::sin(ang) >= 0.0 ? 1.0 : -1.0;
        double x = (u - 0.35) * chord, y = side * yt * thick + camber * chord * 4.0 * u * (1.0 - u);
        // Towards the root the section becomes a circle.
        x = (1.0 - round) * x + round * 0.5 * chord * std::cos(ang);
        y = (1.0 - round) * y + round * 0.5 * thick * std::sin(ang);
        p.push_back(c + t * (x * cp - y * sp) + a * (x * sp + y * cp));
    }
    p.push_back(p.front());
    return nurbs::interpolate(p, 3);
}

void propeller() {
    const double hubZ = 470.0;
    add("propeller hub", brep::revolve({{62.0, -70.0}, {120.0, -70.0}, {132.0, -40.0}, {132.0, 40.0}, {120.0, 70.0}, {62.0, 70.0}}).translated({0.0, 0.0, hubZ}), kSteel);
    for (int k = 0; k < 3; ++k) {
        const double phi = radians(90.0 + 120.0 * k);
        const Vec3 b{std::cos(phi), std::sin(phi), 0.0}, t = cross(kZ, b);
        add("blade clamp", laid(ringZ(48.0, 62.0, 0.0, 60.0), b * 120.0 + Vec3{0.0, 0.0, hubZ}, b), kSteel);
        struct Station {
            double r, chord, thick, pitch;
        };
        const std::vector<Station> stations{{130.0, 96.0, 96.0, 70.0},   {250.0, 100.0, 92.0, 64.0},  {380.0, 190.0, 50.0, 52.0},
                                            {520.0, 236.0, 34.0, 42.0},  {680.0, 244.0, 26.0, 34.0},  {840.0, 232.0, 21.0, 28.0},
                                            {1000.0, 210.0, 17.0, 24.0}, {1140.0, 178.0, 14.0, 21.0}, {1240.0, 140.0, 11.0, 19.0},
                                            {1300.0, 88.0, 8.0, 18.0}};
        std::vector<nurbs::Curve> body, tip;
        for (std::size_t s = 0; s < stations.size(); ++s) {
            const Station& st = stations[s];
            const nurbs::Curve c = airfoil(b * st.r + Vec3{0.0, 0.0, hubZ}, t, kZ, st.chord, st.thick, 0.03, st.pitch);
            if (s <= 7) body.push_back(c);
            if (s >= 7) tip.push_back(c);
        }
        const brep::Body blade = brep::skin(body, 3);
        if (k == 0) step("propeller blade", "", blade, [](const brep::Body& x) { return x; });
        add("propeller blade", blade, kBlack);
        add("propeller blade tip", brep::skin(tip, 2), kYellow);
    }
    // The spinner: a free-form curve from the tip to the back plate, turned.
    const nurbs::Curve outline = nurbs::interpolate({{0.0, 0.0, 790.0}, {70.0, 0.0, 760.0}, {140.0, 0.0, 690.0}, {196.0, 0.0, 590.0}, {226.0, 0.0, 480.0}, {232.0, 0.0, 400.0}}, 3);
    add("spinner polished", brep::revolve(outline, {0.0, 0.0, 0.0}, kZ), kPolished);
    add("spinner back plate", ringZ(62.0, 236.0, 388.0, 400.0), kPolished);
}

void cowling() {
    // A NACA ring: an airfoil-like section turned 250 degrees, opened where
    // the camera looks in.
    const nurbs::Curve section = nurbs::interpolate({{800.0, 0.0, 300.0}, {834.0, 0.0, 282.0}, {852.0, 0.0, 200.0}, {858.0, 0.0, 40.0}, {848.0, 0.0, -120.0},
                                                     {826.0, 0.0, -230.0}, {808.0, 0.0, -236.0}, {792.0, 0.0, -160.0}, {786.0, 0.0, 0.0}, {788.0, 0.0, 160.0},
                                                     {792.0, 0.0, 260.0}, {800.0, 0.0, 300.0}},
                                                    3);
    const nurbs::Surface ring = nurbs::revolve(section, {0.0, 0.0, 0.0}, kZ, radians(250.0));
    add("cowling", brep::sew({ring}, true).rotated(kZ, radians(-20.0)), kCowl);
}

// ---- pictures, film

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

// After the engine is laid with its axis along x (propeller towards +x,
// cylinder 1 on top), z up.
const Look kFront{"radial_engine_front.png", {300.0, 0.0, 0.0}, 3000.0, -170.0, 12.0};
const Look kCylinder{"radial_engine_cylinder.png", {40.0, 0.0, 600.0}, 700.0, -60.0, 28.0};
const Look kRear{"radial_engine_rear.png", {-420.0, 0.0, 0.0}, 1300.0, 25.0, 25.0};
const Look kPipes{"radial_engine_pipes.png", {120.0, -420.0, -300.0}, 900.0, -110.0, 10.0};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, std::size_t curved, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创 九缸星形航空发动机 · 制作过程  %zu 个零件,%zu 个面,其中 %zu 个是曲面", items.size(), faces, curved);
    showcase::record(text, 4.5, {});
    making.record(-60.0, 25.0);
    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:九个气缸、曲轴箱、附件、发动机架、螺旋桨、整流罩和整流环", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 24.0, inOrder, true);
    const auto shot = [&](const Look& l, const std::string& caption, double seconds, const std::vector<Painted>& parts) {
        showcase::record(caption, seconds, parts);
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    const std::vector<Painted> open = filtered(painted, {"cowling", "blade", "spinner"}, false);
    shot(kCylinder, "★ 气缸:十六片锥形散热片、十二片中间更大的缸头散热片、摇臂箱、推杆管、火花塞和弯曲的高压线", 7.0, open);
    shot(kPipes, "进气管从扩压机匣弯出,排气管弯进集气环,都是沿路径扫掠的圆管", 6.0, open);
    shot(kRear, "背面:起动机、两个磁电机、发电机、油泵、汽化器和进气口、发动机架", 6.0, painted);
    shot(kFront, "螺旋桨:三片桨叶各由十个扭转翼型截面蒙皮,黄色桨尖", 6.0, painted);
    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %zu 个曲面 · %d 个无效实体", items.size(), faces, curved, invalid);
    makeFilm(directory, "radial_engine", painted, text);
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
        section("crankcase", crankcase);
        ++group;
        section("cylinders", cylinders);
        ++group;
        section("accessories", accessories);
        ++group;
        section("mount", mount);
        ++group;
        section("propeller", propeller);
        ++group;
        section("cowling", cowling);

        // Lay the engine with its axis along x, cylinder 1 on top.
        for (Item& it : items) it.body = it.body.rotated(kY, kPi / 2.0);

        std::size_t faces = 0, curved = 0, splineParts = 0;
        int invalid = 0;
        for (const Item& it : items) {
            faces += it.body.faces.size();
            curved += curvedFaces(it.body);
            splineParts += brep::hasSplines(it.body) ? 1 : 0;
            const brep::Report report = it.body.validate();
            if (!report.ok()) {
                ++invalid;
                std::printf("  INVALID %s: %s\n", it.name.c_str(), report.problems.front().c_str());
            }
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %zu on curved surfaces, %zu free-form parts, %d invalid, %d sections failed\n", seconds(), items.size(), faces, curved, splineParts, invalid,
                    sectionsFailed);

        std::vector<brep::Body> bodies;
        for (const Item& it : items) {
            bodies.push_back(it.body);
            bodies.back().name = it.name;
        }
        if (!picturesOnly) brep::writeStep(bodies, directory + "/radial_engine.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/radial_engine_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/radial_engine.stl");
        const auto bounds = boundsOf(all);
        const Vec3 size = bounds.second - bounds.first;
        std::printf("[%6.1f s] %.2f x %.2f x %.2f m, %.1f cubic metres of box; %zu triangles\n", seconds(), size.x / 1000.0, size.y / 1000.0, size.z / 1000.0,
                    size.x * size.y * size.z * 1e-9, all.triangles.size());

        const Vec3 middle = (bounds.first + bounds.second) * 0.5;
        const double across = 1.15 * std::max(size.y, size.z * 16.0 / 9.0);
        const Shadow shadow = castShadow(painted, bounds.first.z - 20.0);
        const std::vector<Painted> open = filtered(painted, {"cowling", "blade", "spinner"}, false);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation, const std::vector<Painted>& parts) {
            writePng(picture(parts, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        view("radial_engine.png", middle, 1.1 * across, -140.0, 22.0, painted);
        view(kFront.file, kFront.centre, kFront.width, kFront.azimuth, kFront.elevation, painted);
        view(kCylinder.file, kCylinder.centre, kCylinder.width, kCylinder.azimuth, kCylinder.elevation, open);
        view(kRear.file, kRear.centre, kRear.width, kRear.azimuth, kRear.elevation, painted);
        view(kPipes.file, kPipes.centre, kPipes.width, kPipes.azimuth, kPipes.elevation, open);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, curved, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 1500.0});
            makeAssemblyFilm(directory, "radial_engine", painted, assemblyOrder(), from, middle, across, 30.0, -150.0, -100.0, 22.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "radial_engine", painted, bounds.first.z - 20.0, 14.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

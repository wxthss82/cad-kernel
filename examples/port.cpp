// An original container terminal berth, every part an exact B-Rep solid: a
// laden container ship alongside the quay, three ship-to-shore gantry cranes
// working her, two rubber-tyred gantry cranes over the yard stacks, terminal
// tractors with their chassis, the quay with its rails, fenders, bollards and
// light masts. Every container is built of its parts: eight corner castings
// with their apertures, corner posts, rails, corrugated walls, roof, floor and
// the doors with their locking bars, handles, hinges and keepers. On board the
// stacks stand on twistlocks and are lashed with rods and turnbuckles from
// the lashing bridges. The cranes run on bogies of flanged wheels, each bogie
// driven by a gear motor; their trolleys carry the cab, the head block and a
// telescopic spreader. The ship has her deckhouse and funnel, the propeller and
// rudder, the windlasses with the anchor chain link by link.
//
//   cad_port <out directory> [--pictures]
//
// Writes port.step, port.stl, pictures and three films: the making
// (port_film.mp4 and its captions), the berth put together, going round it.
// With --pictures only the pictures.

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
const Vec3 kQuay{0.66, 0.65, 0.62}, kNavy{0.13, 0.19, 0.32}, kBottom{0.62, 0.17, 0.14}, kWhite{0.88, 0.89, 0.87}, kSteel{0.62, 0.64, 0.68},
    kBlack{0.13, 0.135, 0.15}, kRed{0.78, 0.13, 0.11}, kYellow{0.95, 0.78, 0.12}, kOrange{0.96, 0.45, 0.08}, kGlass{0.30, 0.45, 0.55},
    kGrating{0.50, 0.52, 0.55}, kRope{0.22, 0.23, 0.25}, kGrey{0.45, 0.47, 0.50}, kRubber{0.11, 0.11, 0.12}, kCrane{0.18, 0.42, 0.68},
    kHatch{0.33, 0.40, 0.36}, kMark{0.96, 0.96, 0.94}, kLamp{0.98, 0.93, 0.62};
const Vec3 kPaints[9] = {{0.70, 0.16, 0.12}, {0.13, 0.30, 0.55}, {0.16, 0.46, 0.30}, {0.88, 0.46, 0.10}, {0.56, 0.58, 0.59},
                         {0.86, 0.86, 0.83}, {0.46, 0.26, 0.16}, {0.20, 0.55, 0.62}, {0.80, 0.66, 0.20}};

// ---- the making, for the film

Making making{{
                  {"corner casting", "角件", "一个方块", kGrey},
                  {"container side wall", "集装箱侧墙板", "一块钢板", kPaints[0]},
                  {"hull", "船体", "甲板轮廓拉伸", kNavy},
                  {"deckhouse", "上层建筑", "一个方块", kWhite},
                  {"funnel", "烟囱", "圆角矩形轮廓拉伸", kOrange},
                  {"crane leg", "岸桥门腿", "一个方块", kCrane},
                  {"crane wheel", "大车车轮", "带双轮缘的回转体", kSteel},
                  {"spreader beam", "吊具主梁", "一个方块", kYellow},
                  {"bollard", "系缆桩", "一个回转体", kBlack},
              },
              {
                  {"top aperture", "开顶孔"},
                  {"side aperture", "开侧孔"},
                  {"end aperture", "开端孔"},
                  {"corrugate", "压出波纹"},
                  {"bilge chamfers", "切出舭部"},
                  {"bow rake", "切出艏柱斜面"},
                  {"stern run", "切出艉部上翘的船底"},
                  {"hollow it out", "掏空"},
                  {"doors", "开两扇门"},
                  {"exhaust openings", "开三个排气口"},
                  {"access door", "开检修门"},
                  {"axle bore", "镗轴孔"},
                  {"keyway", "开键槽"},
                  {"lightening holes", "开 5 个减重孔"},
                  {"telescope sockets", "开两端伸缩梁孔"},
                  {"anchor bolt holes", "钻 6 个地脚螺栓孔"},
              },
              {
                  {"corner casting", ""},
                  {"container side wall", "corrugate"},
                  {"hull", "bow rake"},
                  {"crane wheel", "keyway"},
                  {"spreader beam", "lightening holes"},
              }};

// ---- placing: x along the quay, y out to sea, z up; the quay top at z = 0.

brep::Body headPlusY(const brep::Body& b) { return b.rotated(kX, -kPi / 2.0); }
Vec3 squareTo(const Vec3& d) { return std::abs(d.normalized().z) < 0.9 ? cross(d, kUp) : cross(d, kX); }
Mat4 pointing(const Vec3& origin, const Vec3& direction) { return along(origin, direction, squareTo(direction)); }
brep::Body rod(double r, const Vec3& a, const Vec3& b) { return brep::makeCylinder(r, (b - a).length()).transformed(pointing(a, b - a)); }
brep::Body revolveY(const std::vector<Vec2>& ry) { return headPlusY(brep::revolve(ry)); }
// A (r, x) profile revolved about the x axis.
brep::Body revolveX(const std::vector<Vec2>& rx) { return brep::revolve(rx).rotated(kY, kPi / 2.0); }

struct Frame {
    Vec3 o, u, v, w;
    Vec3 at(double a, double b, double c) const { return o + u * a + v * b + w * c; }
    Mat4 m() const { return basis(u, v, w, o); }
    brep::Body put(const brep::Body& b) const { return b.transformed(m()); }
};
const Frame kWorld{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

std::uint32_t seed = 20261211u;
double rnd() {
    seed = seed * 1664525u + 1013904223u;
    return static_cast<double>(seed >> 8) / 16777216.0;
}

// ---- fasteners
struct Fastener {
    brep::Body screw, nut;
    double nh, grip;
};
Fastener fastener(double d, double grip) {
    return {gm::capScrew(0.5 * d, grip + 1.2 * d, 0.8 * d, d, 0.75 * d), gm::hexNut(0.52 * d, 1.6 * d, 0.8 * d), 0.8 * d, grip};
}
void bolt(const std::string& name, const Fastener& f, const Vec3& head, const Vec3& out, bool withNut = true) {
    add(name, f.screw.transformed(pointing(head, out)), kBlack);
    if (withNut) add(name + " nut", f.nut.transformed(pointing(head - out.normalized() * (f.grip + f.nh), out)), kSteel);
}

// The planetary gear motor of gearmotor.hpp (built once), scaled by s, the
// end of its output shaft at `end`, the shaft along `shaft`, its terminal
// box towards `box`.
std::vector<gm::Part> motorParts;
int motors = 0;
void gearMotor(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& box) {
    if (motorParts.empty()) motorParts = gm::build();
    const Vec3 z = shaft.normalized();
    const Vec3 x = (box - z * dot(box, z)).normalized() * -1.0;
    // The motor frame's faces do not mesh at some angles: turn the motor a
    // few degrees about its shaft until they do.
    Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const double twist : {0.0, 4.0, -4.0, 9.0, -9.0, 15.0, -15.0}) {
        m = basis(x, cross(z, x), z, end) * R(kUp, twist) * S(s) * T({0.0, 0.0, -520.0});
        bool ok = true;
        for (const gm::Part& p : motorParts) {
            if (p.name.find("motor frame") == std::string::npos) continue;
            try {
                p.body.transformed(m).tessellate(60).triangulate();
            } catch (const std::exception&) {
                ok = false;
            }
        }
        if (ok) break;
        std::printf("  %s turned past %.0f degrees to mesh\n", name.c_str(), twist);
    }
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

// ---- gratings, railings, stairs

std::size_t gratingCount = 0;

// A grating panel x0..x1 by y0..y1 in a frame, its top at z: bearing bars
// 5 x 30 on edge every 40, cross bars 5 x 5 every 100, a frame of flat bar.
void grating(const std::string& name, const Frame& f, double x0, double x1, double y0, double y1, double z) {
    const double ly = y1 - y0, lx = x1 - x0;
    for (const double x : {x0 + 2.5, x1 - 2.5}) add(name + " grating frame bar", f.put(brep::makeBox({5.0, ly, 30.0}, {x, 0.5 * (y0 + y1), z - 15.0})), kGrating);
    for (const double y : {y0 + 2.5, y1 - 2.5}) add(name + " grating frame bar", f.put(brep::makeBox({lx - 10.0, 5.0, 30.0}, {0.5 * (x0 + x1), y, z - 15.0})), kGrating);
    const brep::Body bearing = brep::makeBox({5.0, ly - 10.0, 30.0});
    for (double x = x0 + 40.0; x < x1 - 20.0; x += 40.0) add(name + " grating bearing bar", f.put(bearing.translated({x, 0.5 * (y0 + y1), z - 15.0})), kGrating);
    const brep::Body crossBar = brep::makeBox({lx - 10.0, 5.0, 5.0});
    for (double y = y0 + 100.0; y < y1 - 50.0; y += 100.0) add(name + " grating cross bar", f.put(crossBar.translated({0.5 * (x0 + x1), y, z - 2.5})), kGrating);
    ++gratingCount;
}

// A railing along a straight run from a to b (both at the walking level).
void railing(const std::string& name, const Vec3& a, const Vec3& b, double spacing = 1500.0, const Vec3& paint = kYellow) {
    const double len = (b - a).length();
    const int bays = std::max(1, static_cast<int>(std::ceil(len / spacing)));
    for (int k = 0; k <= bays; ++k) {
        const Vec3 at = a + (b - a) * (static_cast<double>(k) / bays);
        add(name + " stanchion", rod(20.0, at, at + Vec3{0.0, 0.0, 1060.0}), paint);
    }
    add(name + " hand rail", rod(24.0, a + Vec3{0.0, 0.0, 1060.0}, b + Vec3{0.0, 0.0, 1060.0}), paint);
    add(name + " knee rail", rod(16.0, a + Vec3{0.0, 0.0, 550.0}, b + Vec3{0.0, 0.0, 550.0}), paint);
}

// A straight flight of stairs from a to c (running along x or y), its
// treads `width` wide.
void stair(const std::string& name, const Vec3& a, const Vec3& c, double width, const Vec3& paint) {
    const Vec3 flat{c.x - a.x, c.y - a.y, 0.0};
    const Vec3 side = cross(kUp, flat.normalized());
    const Vec3 u = (c - a).normalized();
    const Frame st{a, u, side, cross(u, side)};
    const double len = (c - a).length();
    for (const double s : {-1.0, 1.0}) add(name + " stringer", st.put(brep::makeBox({len, 20.0, 260.0}, {0.5 * len, s * 0.5 * width, 0.0})), paint);
    const int treads = std::max(3, static_cast<int>(std::abs(c.z - a.z) / 220.0));
    const double run = std::max(std::abs(flat.x), std::abs(flat.y)) / treads;
    const bool alongX = std::abs(flat.x) > std::abs(flat.y);
    for (int k = 1; k < treads; ++k) {
        const Vec3 p = a + (c - a) * (static_cast<double>(k) / treads);
        add(name + " tread", brep::makeBox(alongX ? Vec3{run, width - 40.0, 30.0} : Vec3{width - 40.0, run, 30.0}, p), kGrating);
    }
    for (const double s : {-1.0, 1.0}) {
        add(name + " rail", rod(20.0, a + side * (s * 0.5 * width) + Vec3{0.0, 0.0, 1000.0}, c + side * (s * 0.5 * width) + Vec3{0.0, 0.0, 1000.0}), paint);
    }
}

// ---- containers: ISO frames, 2438 wide; a kit of parts, built once for
// each size, placed by a matrix whose origin is the middle of the bottom.

const double kW = 2438.0;
struct KitPart {
    std::string name;
    brep::Body body;
    int role;  // 0 paint, 1 frame, 2 steel, 3 black
};

// A corrugated sheet in plan: its outer face at y = offset for |x| < half,
// troughs `depth` inwards, pitch 278 (outer flat 72, flanks 69, inner flat 68).
brep::Body corrugated(double half, double offset, double z0, double z1, double depth = 36.0, double t = 4.0) {
    const int n = static_cast<int>((2.0 * half - 72.0) / 278.0);
    const double margin = 0.5 * (2.0 * half - n * 278.0);
    std::vector<Vec2> wave{{-half, 0.0}};
    double cur = -half + margin;
    wave.push_back({cur, 0.0});
    for (int k = 0; k < n; ++k) {
        wave.push_back({cur + 69.0, depth});
        wave.push_back({cur + 137.0, depth});
        wave.push_back({cur + 206.0, 0.0});
        cur += 278.0;
        if (k < n - 1) wave.push_back({cur, 0.0});
    }
    wave.push_back({half, 0.0});
    std::vector<Vec2> poly;
    for (const Vec2& p : wave) poly.push_back({p.x, offset - p.y - t});
    for (auto it = wave.rbegin(); it != wave.rend(); ++it) poly.push_back({it->x, offset - it->y});
    return brep::extrude(poly, z1 - z0).translated({0.0, 0.0, z0});
}

// A corner casting at the corner (sx, sy, sz) of a box, its apertures on the
// three outer faces. The one at (+, +, top) is the film's hero.
brep::Body casting(double sx, double sy, double sz) {
    const bool hero = sx > 0.0 && sy > 0.0 && sz > 0.0;
    const auto cut = [&](const char* what, const brep::Body& b, const brep::Body& tool) {
        return hero ? step("corner casting", what, b, [&](const brep::Body& x) { return x - tool; }) : b - tool;
    };
    brep::Body b = brep::makeBox({178.0, 162.0, 118.0});
    b = cut("top aperture", b, brep::makeBox({110.0, 63.0, 60.0}, {0.0, 0.0, sz * 59.0}));
    b = cut("side aperture", b, brep::makeBox({78.0, 60.0, 63.0}, {0.0, sy * 81.0, 0.0}));
    b = cut("end aperture", b, brep::makeBox({60.0, 62.0, 63.0}, {sx * 89.0, 0.0, 0.0}));
    return b;
}

std::vector<KitPart> containerKit(double L, double H) {
    std::vector<KitPart> kit;
    const double hx = 0.5 * L, hy = 0.5 * kW;
    for (const double sx : {1.0, -1.0}) {
        for (const double sy : {1.0, -1.0}) {
            for (const double sz : {1.0, -1.0}) {
                kit.push_back({"corner casting", casting(sx, sy, sz).translated({sx * (hx - 89.0), sy * (hy - 81.0), sz > 0.0 ? H - 59.0 : 59.0}), 1});
            }
            // A corner post of angle 150 x 113 x 12, its heel in the corner.
            const std::vector<Vec2> angle{{0.0, 0.0}, {-150.0, 0.0}, {-150.0, -12.0}, {-12.0, -12.0}, {-12.0, -113.0}, {0.0, -113.0}};
            const double turn = sx > 0.0 ? (sy > 0.0 ? 0.0 : 270.0) : (sy > 0.0 ? 90.0 : 180.0);
            kit.push_back({"corner post", brep::extrude(angle, H - 236.0).transformed(T({sx * hx, sy * hy, 118.0}) * R(kUp, turn)), 1});
        }
    }
    for (const double s : {-1.0, 1.0}) {
        kit.push_back({"bottom side rail", brep::makeBox({L - 356.0, 60.0, 160.0}, {0.0, s * (hy - 30.0), 80.0}), 1});
        kit.push_back({"top side rail", brep::makeBox({L - 356.0, 60.0, 100.0}, {0.0, s * (hy - 30.0), H - 50.0}), 1});
        kit.push_back({"bottom end rail", brep::makeBox({60.0, kW - 324.0, 160.0}, {s * (hx - 30.0), 0.0, 80.0}), 1});
        kit.push_back({"top end rail", brep::makeBox({60.0, kW - 324.0, 100.0}, {s * (hx - 30.0), 0.0, H - 50.0}), 1});
    }
    kit.push_back({"floor", brep::makeBox({L - 356.0, kW - 120.0, 28.0}, {0.0, 0.0, 150.0}), 3});
    kit.push_back({"roof", brep::makeBox({L - 356.0, kW - 120.0, 6.0}, {0.0, 0.0, H - 30.0}), 0});
    const brep::Body sheet = brep::makeBox({2.0 * (hx - 180.0), 4.0, H - 260.0}, {0.0, hy - 7.0, 0.5 * H + 30.0});
    const brep::Body wall = step("container side wall", "corrugate", sheet, [&](const brep::Body&) { return corrugated(hx - 180.0, hy - 5.0, 160.0, H - 100.0); });
    kit.push_back({"side wall", wall, 0});
    kit.push_back({"side wall", wall.rotated(kUp, kPi), 0});
    kit.push_back({"front wall", corrugated(hy - 150.0, hx - 5.0, 160.0, H - 100.0).rotated(kUp, kPi / 2.0), 0});
    // The doors at +x: two leaves, each with two locking bars, a handle on
    // each bar, keepers at both ends of every bar, four hinges.
    for (const double s : {-1.0, 1.0}) {
        kit.push_back({"door", corrugated(520.0, hx - 20.0, 170.0, H - 110.0, 30.0).rotated(kUp, -kPi / 2.0).translated({0.0, s * 530.0, 0.0}), 0});
        for (const double b : {270.0, 790.0}) {
            const double y = s * b;
            kit.push_back({"locking bar", brep::makeCylinder(17.0, H - 360.0).translated({hx + 5.0, y, 180.0}), 2});
            kit.push_back({"door handle", brep::makeBox({30.0, 360.0, 40.0}, {hx + 30.0, y - s * 160.0, 1300.0}), 2});
            for (const double z : {210.0, H - 210.0}) kit.push_back({"bar keeper", brep::makeBox({50.0, 70.0, 60.0}, {hx - 2.0, y, z}), 2});
        }
        for (const double z : {420.0, 1020.0, H - 1020.0, H - 420.0}) {
            kit.push_back({"hinge", brep::makeCylinder(28.0, 160.0).translated({hx - 8.0, s * 1088.0, z - 80.0}), 2});
        }
    }
    return kit;
}

std::vector<KitPart> kit20, kit40, kit40hc;
const double kH = 2591.0, kHc = 2896.0;
std::size_t containerCount = 0, twistlockCount = 0;

Vec3 paintOf(int k) { return kPaints[k % 9]; }

void container(const std::string& where, const std::vector<KitPart>& kit, const Mat4& m, const Vec3& paint) {
    for (const KitPart& p : kit) {
        const Vec3 c = p.role == 0 ? paint : p.role == 1 ? paint * 0.72 : p.role == 2 ? kSteel : kBlack;
        add(where + " container " + p.name, p.body.transformed(m), c);
    }
    ++containerCount;
}
double heightOf(const std::vector<KitPart>& k) { return &k == &kit40hc ? kHc : kH; }

// Twistlocks under the four corners of a container placed by m.
void twistlocks(const std::string& where, const Mat4& m, double L) {
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) {
            add(where + " twistlock", brep::makeBox({120.0, 80.0, 30.0}, {sx * (0.5 * L - 89.0), sy * (0.5 * kW - 81.0), -15.0}).transformed(m), kBlack);
            ++twistlockCount;
        }
    }
}

// ---- the ship: 180 m long, 32 m in the beam, her centre line 19 m off the
// quay face, the deck at z = 3 m, the keel at -12 m.

const double kShipY = 19000.0, kDeck = 3000.0, kKeel = -12000.0, kCover = 5300.0;
const int kShipBays = 8, kRows = 11;
double bayX(int b) { return -46000.0 + 13800.0 * b; }
double rowY(int r) { return kShipY + 2540.0 * (r - 5); }
int tiers[kShipBays][kRows];
double tierTop[kShipBays][kRows][6];  // the top of each tier
double stackTop[kShipBays][kRows];

const int kBayA = 1, kRowA = 3;  // the stack crane A is loading

void hull() {
    std::printf("hull\n");
    const std::vector<Vec2> outline{{-90000.0, -12500.0}, {-82000.0, -16000.0}, {40000.0, -16000.0}, {55000.0, -15200.0}, {68000.0, -12500.0},
                                    {78000.0, -8500.0},   {85000.0, -4500.0},   {89000.0, -1500.0},  {90000.0, 0.0},      {89000.0, 1500.0},
                                    {85000.0, 4500.0},    {78000.0, 8500.0},    {68000.0, 12500.0},  {55000.0, 15200.0},  {40000.0, 16000.0},
                                    {-82000.0, 16000.0},  {-90000.0, 12500.0}};
    brep::Body b = brep::extrude(outline, kDeck - kKeel).translated({0.0, 0.0, kKeel});
    b = step("hull", "bilge chamfers", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y - brep::makeBox({300000.0, 6000.0, 6000.0}).rotated(kX, kPi / 4.0).translated({0.0, s * 16000.0, kKeel});
        return y;
    });
    b = step("hull", "bow rake", b, [](const brep::Body& x) {
        return x - brep::makeBox({40000.0, 100000.0, 60000.0}, {20000.0, 0.0, 0.0}).rotated(kY, std::atan(10000.0 / 15000.0)).translated({80000.0, 0.0, kKeel});
    });
    b = step("hull", "stern run", b, [](const brep::Body& x) {
        return x - brep::makeBox({60000.0, 100000.0, 40000.0}, {-30000.0, 0.0, -20000.0}).rotated(kY, std::atan(8000.0 / 30000.0)).translated({-60000.0, 0.0, kKeel});
    });
    const brep::Body below = brep::makeBox({300000.0, 100000.0, 20000.0}, {0.0, 0.0, -15000.0});
    add("hull bottom", (b & below).translated({0.0, kShipY, 0.0}), kBottom);
    add("hull topsides", (b - below).translated({0.0, kShipY, 0.0}), kNavy);
    add("bulbous bow",
        revolveX({{0.0, 76000.0}, {1800.0, 77000.0}, {2500.0, 80000.0}, {2600.0, 84000.0}, {2300.0, 88000.0}, {1500.0, 90500.0}, {0.0, 91500.0}})
            .translated({0.0, kShipY, -8600.0}),
        kBottom);

    // The rudder: a foil 4 m long and 6.9 m deep on its stock.
    const auto thick = [](double t) { return 520.0 * (1.4845 * std::sqrt(t) - 0.63 * t - 1.758 * t * t + 1.4215 * t * t * t - 0.5075 * t * t * t * t); };
    std::vector<Vec2> foil;
    for (int k = 0; k <= 10; ++k) foil.push_back({-86500.0 - 400.0 * k, kShipY - std::max(thick(k / 10.0), 4.0)});
    for (int k = 9; k >= 1; --k) foil.push_back({-86500.0 - 400.0 * k, kShipY + thick(k / 10.0)});
    std::reverse(foil.begin(), foil.end());
    add("rudder", brep::extrude(foil, 6900.0).translated({0.0, 0.0, -11500.0}), kBottom);
    add("rudder stock", brep::makeCylinder(260.0, 1200.0).translated({-87500.0, kShipY, -4700.0}), kSteel);

    // The propeller: a hub and five blades, each a pitched plate.
    const Vec3 hub{-84000.0, kShipY, -9000.0};
    add("propeller hub", revolveX({{0.0, -1200.0}, {900.0, -1000.0}, {900.0, 800.0}, {500.0, 1300.0}, {0.0, 1400.0}}).translated(hub), kOrange * 0.9);
    const std::vector<Vec2> blade{{-500.0, 700.0}, {-850.0, 1500.0}, {-750.0, 2300.0}, {-250.0, 2800.0}, {250.0, 2800.0}, {700.0, 2300.0}, {800.0, 1500.0}, {450.0, 700.0}};
    std::vector<Vec2> ccw = blade;
    std::reverse(ccw.begin(), ccw.end());
    const brep::Body plate = brep::extrude(ccw, 110.0).translated({0.0, 0.0, -55.0});
    for (int k = 0; k < 5; ++k) {
        const double phi = 2.0 * kPi * k / 5.0, beta = radians(28.0);
        const Vec3 r{0.0, std::cos(phi), std::sin(phi)}, t{0.0, -std::sin(phi), std::cos(phi)};
        const Vec3 c = t * std::cos(beta) + kX * std::sin(beta);
        add("propeller blade", plate.transformed(basis(c, r, cross(c, r), hub)), kOrange * 0.9);
    }
    add("stern tube boss", revolveX({{0.0, 0.0}, {700.0, 0.0}, {700.0, 1800.0}, {0.0, 1800.0}}).translated(hub + Vec3{1200.0, 0.0, 0.0}), kBottom);
}

void hatches() {
    std::printf("hatches\n");
    for (int b = 0; b < kShipBays; ++b) {
        const double x = bayX(b);
        add("hatch coaming", brep::makeBox({12600.0, 28400.0, 1500.0}, {x, kShipY, kDeck + 750.0}), kNavy * 1.15);
        for (int k = -1; k <= 1; ++k) {
            const double y = kShipY + 9400.0 * k;
            add("hatch cover", brep::makeBox({12500.0, 9300.0, 800.0}, {x, y, kDeck + 1900.0}), kHatch);
            for (const double s : {-1.0, 1.0}) {
                for (const double dy : {-3000.0, 0.0, 3000.0}) add("hatch cover cleat", brep::makeBox({220.0, 300.0, 260.0}, {x + s * 6360.0, y + dy, kDeck + 1600.0}), kBlack);
            }
        }
    }
}

// The deck stacks: rows of 40 ft boxes, two to four high, a few high cubes,
// twistlocks under every corner; the doors aft.
void shipStacks() {
    std::printf("deck stacks\n");
    for (int b = 0; b < kShipBays; ++b) {
        for (int r = 0; r < kRows; ++r) {
            int n = r == 0 || r == kRows - 1 ? 2 + static_cast<int>(rnd() * 2.0) : 3 + static_cast<int>(rnd() * 2.0);
            if (b == kBayA && r == kRowA) n = 2;
            tiers[b][r] = n;
            double z = kCover + 30.0;
            const std::string where = "ship bay " + std::to_string(b) + " ";
            for (int t = 0; t < n; ++t) {
                const std::vector<KitPart>& kit = rnd() < 0.2 ? kit40hc : kit40;
                const Mat4 m = T({bayX(b), rowY(r), z}) * R(kUp, 180.0);
                twistlocks(where, m, 12192.0);
                container(where, kit, m, paintOf(static_cast<int>(rnd() * 9.0)));
                z += heightOf(kit);
                tierTop[b][r][t] = z;
                z += 30.0;
            }
            stackTop[b][r] = z - 30.0;
        }
    }
}

// Lashing bridges between the bays, rods with turnbuckles from both walkways
// to the corner castings at the tops of the first and second tiers.
void lashing() {
    std::printf("lashing bridges\n");
    const double half = 0.5 * 2540.0 * kRows;
    for (int k = 0; k <= kShipBays; ++k) {
        const double x = bayX(0) - 6900.0 + 13800.0 * k;
        const std::string n = "lashing bridge " + std::to_string(k);
        for (int r = 0; r <= kRows; ++r) add(n + " post", brep::makeBox({400.0, 220.0, 8200.0}, {x, kShipY - half + 2540.0 * r, kDeck + 4100.0}), kNavy * 1.3);
        for (const double z : {kCover + 300.0, kCover + 2900.0}) {
            add(n + " walkway", brep::makeBox({1000.0, 2.0 * half + 220.0, 40.0}, {x, kShipY, z}), kGrating);
            for (const double s : {-1.0, 1.0}) {
                add(n + " hand rail", rod(24.0, {x + s * 480.0, kShipY - half, z + 1060.0}, {x + s * 480.0, kShipY + half, z + 1060.0}), kYellow);
            }
        }
        add(n + " top beam", brep::makeBox({500.0, 2.0 * half + 220.0, 400.0}, {x, kShipY, kDeck + 8000.0}), kNavy * 1.3);
        // Rods to the bay on each side.
        for (const int side : {-1, 1}) {
            const int b = side < 0 ? k - 1 : k;
            if (b < 0 || b >= kShipBays) continue;
            const double end = bayX(b) - side * (6096.0 - 89.0);
            for (int r = 0; r < kRows; ++r) {
                for (int level = 0; level < 2; ++level) {
                    if (tiers[b][r] < level + 2) continue;
                    const double zw = (level == 0 ? kCover + 320.0 : kCover + 2920.0), zc = tierTop[b][r][level] - 59.0;
                    for (const double s : {-1.0, 1.0}) {
                        const Vec3 a{x + side * 380.0, rowY(r) - s * 500.0, zw};
                        const Vec3 c{end, rowY(r) + s * (0.5 * kW - 81.0), zc};
                        add(n + " lashing rod", rod(14.0, a, c), kSteel);
                        const Vec3 d = c - a;
                        add(n + " turnbuckle", rod(40.0, a + d * 0.08, a + d * 0.25), kOrange);
                    }
                }
            }
        }
    }
}

std::size_t windowCount = 0;

std::vector<Vec2> rounded(double a, double b, double r, double grow) {
    std::vector<Vec2> p;
    const double cx[4] = {a - r, -a + r, -a + r, a - r}, cy[4] = {b - r, b - r, -b + r, -b + r};
    for (int q = 0; q < 4; ++q) {
        for (int k = 0; k <= 8; ++k) {
            const double t = 0.5 * kPi * (q + k / 8.0);
            p.push_back({cx[q] + (r + grow) * std::cos(t), cy[q] + (r + grow) * std::sin(t)});
        }
    }
    return p;
}

void deckhouse() {
    std::printf("deckhouse\n");
    const double x0 = -66000.0, x1 = -56000.0, xc = 0.5 * (x0 + x1), half = 13000.0, storey = 2800.0, H = 6.0 * storey;
    brep::Body b = brep::makeBox({x1 - x0, 2.0 * half, H}, {xc, kShipY, kDeck + 0.5 * H});
    b = step("deckhouse", "hollow it out", b, [&](const brep::Body& x) { return x - brep::makeBox({x1 - x0 - 400.0, 2.0 * half - 400.0, H}, {xc, kShipY, kDeck + 0.5 * H - 200.0}); });
    b = step("deckhouse", "doors", b, [&](const brep::Body& x) {
        return x - brep::makeBox({600.0, 1000.0, 2100.0}, {x1, kShipY - 8000.0, kDeck + 1050.0}) - brep::makeBox({600.0, 1000.0, 2100.0}, {x1, kShipY + 8000.0, kDeck + 1050.0});
    });
    add("deckhouse", b, kWhite);
    for (const double s : {-1.0, 1.0}) add("deckhouse door", brep::makeBox({40.0, 980.0, 2080.0}, {x1 - 40.0, kShipY + s * 8000.0, kDeck + 1040.0}), kGrey);
    // The wheelhouse with its wings across the full beam.
    const double zw = kDeck + H;
    add("wheelhouse", brep::makeBox({6000.0, 31000.0, storey}, {xc + 1500.0, kShipY, zw + 0.5 * storey}), kWhite);
    add("wheelhouse roof", brep::makeBox({6600.0, 31400.0, 200.0}, {xc + 1500.0, kShipY, zw + storey + 100.0}), kWhite * 0.9);
    for (const double s : {-1.0, 1.0}) add("bridge wing support", brep::makeBox({1200.0, 2500.0, 700.0}, {xc + 1500.0, kShipY + s * 14000.0, zw - 350.0}), kWhite * 0.9);

    const brep::Body frame = brep::makeBox({1200.0, 80.0, 900.0}) - brep::makeBox({1080.0, 200.0, 780.0});
    const brep::Body pane = brep::makeBox({1080.0, 12.0, 780.0});
    const auto window = [&](const Vec3& at, bool facingY, double scale = 1.0) {
        const Mat4 m = T(at) * (facingY ? Mat4::identity() : R(kUp, 90.0)) * S(scale);
        add("deckhouse window frame", frame.transformed(m), kGrey);
        add("deckhouse window", pane.transformed(m), kGlass);
        ++windowCount;
    };
    for (int f = 1; f < 6; ++f) {
        const double z = kDeck + storey * f + 1500.0;
        for (int i = 0; i < 11; ++i) {
            const double y = kShipY - 10000.0 + 2000.0 * i;
            window({x1 + 40.0, y, z}, false);
            window({x0 - 40.0, y, z}, false);
        }
        for (int i = 0; i < 4; ++i) {
            for (const double s : {-1.0, 1.0}) window({x0 + 1500.0 + 2300.0 * i, kShipY + s * (half + 40.0), z}, true);
        }
        add("deckhouse deck band", brep::makeBox({x1 - x0 + 200.0, 2.0 * half + 200.0, 150.0}, {xc, kShipY, kDeck + storey * f}), kGrey);
    }
    for (int i = 0; i < 15; ++i) window({xc + 4540.0, kShipY - 14000.0 + 2000.0 * i, zw + 1500.0}, false, 1.3);
    // The mast on the wheelhouse roof: radar scanners, a yard, antennas.
    const Vec3 mast{xc + 1000.0, kShipY, zw + storey + 200.0};
    add("radar mast", rod(220.0, mast, mast + Vec3{0.0, 0.0, 6000.0}), kWhite);
    add("mast yard", rod(90.0, mast + Vec3{0.0, -3500.0, 4500.0}, mast + Vec3{0.0, 3500.0, 4500.0}), kWhite);
    for (const double s : {-1.0, 1.0}) {
        add("radar pedestal", brep::makeBox({500.0, 500.0, 600.0}, mast + Vec3{-2000.0, s * 3500.0, 300.0}), kGrey);
        add("radar scanner", brep::makeBox({250.0, 3600.0, 300.0}).rotated(kUp, s * 0.6).translated(mast + Vec3{-2000.0, s * 3500.0, 750.0}), kWhite);
        add("mast lantern", brep::revolve({{0.0, 0.0}, {120.0, 0.0}, {120.0, 260.0}, {0.0, 260.0}}).translated(mast + Vec3{0.0, s * 3500.0, 4590.0}), kLamp);
    }
    for (int k = 0; k < 4; ++k) add("antenna", rod(25.0, mast + Vec3{-500.0, -1500.0 + 1000.0 * k, 0.0}, mast + Vec3{-500.0, -1500.0 + 1000.0 * k, 3500.0}), kGrey);
    add("ship's whistle", brep::makeCone(260.0, 80.0, 700.0).rotated(kY, kPi / 2.0).translated(mast + Vec3{300.0, 0.0, 5500.0}), kOrange);

    // The funnel: a rounded oblong, a black top band and a white stripe, three uptakes.
    const Vec3 fc{-72500.0, kShipY, kDeck};
    brep::Body f = brep::extrude(rounded(3500.0, 2500.0, 1500.0, 0.0), 25000.0).translated(fc);
    f = step("funnel", "exhaust openings", f, [&](const brep::Body& x) {
        brep::Body y = x;
        for (const double dx : {-1800.0, 0.0, 1800.0}) y = y - brep::makeCylinder(450.0, 2000.0).translated(fc + Vec3{dx, 0.0, 23500.0});
        return y;
    });
    add("funnel", f, kOrange);
    add("funnel top band", brep::extrude(rounded(3500.0, 2500.0, 1500.0, 30.0), 2000.0).translated(fc + Vec3{0.0, 0.0, 23050.0}), kBlack);
    add("funnel stripe", brep::extrude(rounded(3500.0, 2500.0, 1500.0, 30.0), 1200.0).translated(fc + Vec3{0.0, 0.0, 18500.0}), kWhite);
    for (const double dx : {-1800.0, 0.0, 1800.0}) add("exhaust uptake", brep::makeCylinder(380.0, 4000.0).translated(fc + Vec3{dx, 0.0, 23200.0}), kBlack);

    // The free-fall lifeboat on its ramp over the stern.
    const brep::Body boat = revolveX({{0.0, 0.0}, {700.0, 350.0}, {1250.0, 1450.0}, {1500.0, 3050.0}, {1500.0, 5450.0}, {1250.0, 7050.0}, {700.0, 8150.0}, {0.0, 8500.0}});
    const Mat4 bm = T({-78000.0, kShipY, 10000.0}) * R(kY, -35.0) * R(kUp, 180.0);
    add("free-fall lifeboat", boat.transformed(bm), kOrange);
    add("lifeboat canopy", brep::makeBox({4500.0, 1800.0, 900.0}, {3800.0, 0.0, 1300.0}).transformed(bm), kOrange * 0.9);
    for (const double s : {-1.0, 1.0}) {
        add("lifeboat ramp rail", rod(160.0, {-76500.0, kShipY + s * 1000.0, 9200.0}, {-86000.0, kShipY + s * 1000.0, 3100.0}), kWhite);
        add("lifeboat ramp post", rod(140.0, {-84500.0, kShipY + s * 1000.0, kDeck}, {-84500.0, kShipY + s * 1000.0, 4400.0}), kWhite);
        add("lifeboat ramp post", rod(140.0, {-77500.0, kShipY + s * 1000.0, kDeck}, {-77500.0, kShipY + s * 1000.0, 9100.0}), kWhite);
    }
    const brep::Body canister = revolveX({{0.0, 0.0}, {300.0, 0.0}, {350.0, 60.0}, {350.0, 1240.0}, {300.0, 1300.0}, {0.0, 1300.0}});
    for (const double s : {-1.0, 1.0}) {
        for (int k = 0; k < 3; ++k) {
            const double x = x0 + 1500.0 + 2600.0 * k;
            add("life raft", canister.translated({x, kShipY + s * 14200.0, zw - 1050.0}), kWhite);
            add("life raft cradle", brep::makeBox({1100.0, 600.0, 200.0}, {x + 650.0, kShipY + s * 14200.0, zw - 1500.0}), kGrey);
        }
    }
}

// The forecastle: the breakwater, two windlasses with their chains to the
// hawse pipes, the anchors, mooring winches fore and aft.
void foreAndAft() {
    std::printf("windlasses and anchors\n");
    const std::vector<Vec2> vee{{60300.0, kShipY - 14000.0}, {64300.0, kShipY}, {60300.0, kShipY + 14000.0},
                                {60000.0, kShipY + 14000.0}, {64000.0, kShipY}, {60000.0, kShipY - 14000.0}};
    add("breakwater", brep::extrude(vee, 3200.0).translated({0.0, 0.0, kDeck}), kNavy * 1.2);
    for (int k = 0; k < 6; ++k) {
        const double t = (k + 0.5) / 6.0;
        const double y = kShipY - 14000.0 + 28000.0 * t, x = 64150.0 - 4000.0 * std::abs(y - kShipY) / 14000.0;
        add("breakwater stay", rod(60.0, {x - 1200.0, y, kDeck}, {x - 200.0, y, kDeck + 2800.0}), kNavy * 1.2);
    }
    const brep::Body gypsy = revolveY({{150.0, -450.0}, {700.0, -450.0}, {700.0, -380.0}, {520.0, -300.0}, {520.0, 300.0}, {700.0, 380.0}, {700.0, 450.0}, {150.0, 450.0}});
    for (const double s : {-1.0, 1.0}) {
        const std::string n = s < 0 ? "starboard windlass" : "port windlass";
        const Vec3 g{74000.0, kShipY + s * 4500.0, kDeck + 1300.0};
        add(n + " bed", brep::makeBox({2600.0, 2400.0, 500.0}, {g.x, g.y, kDeck + 250.0}), kNavy * 1.3);
        add(n + " gypsy", gypsy.translated(g), kSteel);
        for (const double d : {-700.0, 700.0}) add(n + " bearing stand", brep::makeBox({900.0, 200.0, 1100.0}, {g.x, g.y + d, kDeck + 1050.0}), kNavy * 1.3);
        add(n + " brake band", revolveY({{720.0, -120.0}, {760.0, -120.0}, {760.0, 120.0}, {720.0, 120.0}}).translated(g + Vec3{0.0, -s * 950.0, 0.0}), kRed);
        add(n + " brake drum", revolveY({{150.0, -110.0}, {720.0, -110.0}, {720.0, 110.0}, {150.0, 110.0}}).translated(g + Vec3{0.0, -s * 950.0, 0.0}), kSteel);
        gearMotor(n + " drive", 1.1, g + Vec3{0.0, s * 820.0, 0.0}, {0.0, -s, 0.0}, kUp);
        // The chain from the top of the gypsy to the hawse pipe, links
        // turned alternately a quarter turn about the run.
        const Vec3 a = g + Vec3{0.0, 0.0, 560.0}, c{85200.0, kShipY + s * 3200.0, kDeck + 150.0};
        const Vec3 d = (c - a).normalized();
        const int links = static_cast<int>((c - a).length() / 170.0);
        const brep::Body link = brep::makeTorus(105.0, 30.0);
        for (int k = 0; k <= links; ++k) {
            const Vec3 at = a + d * (170.0 * k);
            const Vec3 side = k % 2 == 0 ? squareTo(d).normalized() : cross(d, squareTo(d)).normalized();
            add(n + " chain link", link.transformed(basis(d, side, cross(d, side), at)), kBlack);
        }
        add(n + " hawse pipe", brep::makeCylinder(320.0, 400.0).translated(c + Vec3{0.0, 0.0, -300.0}), kNavy * 1.3);
        add(n + " chain stopper", brep::makeBox({700.0, 500.0, 500.0}, a + (c - a) * 0.55 + Vec3{0.0, 0.0, -350.0}), kNavy * 1.3);
        // The anchor stowed in its pocket on the flare.
        const double hy = kShipY + s * 5600.0;
        add(n + " anchor shank", rod(160.0, {83500.0, hy, -400.0}, {83500.0, hy, -3200.0}), kBlack);
        add(n + " anchor crown", cylinderAlongX(300.0, 82700.0, 84300.0, hy, -3300.0), kBlack);
        for (const double f : {-1.0, 1.0}) {
            add(n + " anchor fluke", brep::makeBox({500.0, 180.0, 1500.0}).rotated(kY, f * 0.5).translated({83500.0 + f * 900.0, hy, -2700.0}), kBlack);
        }
    }
    add("fore mast", rod(160.0, {86000.0, kShipY, kDeck}, {86000.0, kShipY, kDeck + 9000.0}), kWhite);
    add("fore mast lantern", brep::revolve({{0.0, 0.0}, {150.0, 0.0}, {150.0, 320.0}, {0.0, 320.0}}).translated({86000.0, kShipY, kDeck + 9000.0}), kLamp);

    const brep::Body drum = revolveY({{120.0, -700.0}, {650.0, -700.0}, {650.0, -630.0}, {420.0, -630.0}, {420.0, 630.0}, {650.0, 630.0}, {650.0, 700.0}, {120.0, 700.0}});
    int k = 0;
    for (const Vec2 at : {Vec2{69000.0, kShipY - 7500.0}, Vec2{69000.0, kShipY + 7500.0}, Vec2{-80000.0, kShipY - 9000.0}, Vec2{-80000.0, kShipY + 9000.0}}) {
        const std::string n = "mooring winch " + std::to_string(++k);
        const Vec3 g{at.x, at.y, kDeck + 1000.0};
        add(n + " bed", brep::makeBox({1800.0, 2200.0, 300.0}, {g.x, g.y, kDeck + 150.0}), kNavy * 1.3);
        add(n + " drum", drum.translated(g), kSteel);
        for (const double d : {-800.0, 800.0}) add(n + " stand", brep::makeBox({800.0, 160.0, 900.0}, {g.x, g.y + d, kDeck + 750.0}), kNavy * 1.3);
        const double s = at.y < kShipY ? 1.0 : -1.0;
        gearMotor(n + " drive", 0.9, g + Vec3{0.0, s * 900.0, 0.0}, {0.0, -s, 0.0}, kUp);
    }
    // Railings round the forecastle and the poop.
    const std::vector<Vec2> bow{{55000.0, -15200.0}, {68000.0, -12500.0}, {78000.0, -8500.0}, {85000.0, -4500.0}, {89000.0, -1500.0},
                                {89000.0, 1500.0},   {85000.0, 4500.0},   {78000.0, 8500.0},   {68000.0, 12500.0}, {55000.0, 15200.0}};
    for (std::size_t i = 0; i + 1 < bow.size(); ++i) {
        const Vec3 a{bow[i].x - 200.0, kShipY + bow[i].y * 0.97, kDeck}, b{bow[i + 1].x - 200.0, kShipY + bow[i + 1].y * 0.97, kDeck};
        railing("forecastle railing", a, b, 1500.0, kWhite);
    }
    railing("poop railing", {-89500.0, kShipY - 12000.0, kDeck}, {-89500.0, kShipY + 12000.0, kDeck}, 1500.0, kWhite);
}

// ---- the quay

const double kSeaRail = -3000.0, kLandRail = -33480.0;
const double kQuayX0 = -110000.0, kQuayX1 = 110000.0, kQuayY0 = -95000.0;

void quay() {
    std::printf("quay\n");
    add("quay apron", brep::makeBox({kQuayX1 - kQuayX0, -kQuayY0, 14000.0}, {0.5 * (kQuayX0 + kQuayX1), 0.5 * kQuayY0, -7000.0}), kQuay);
    add("quay coping", brep::makeBox({kQuayX1 - kQuayX0, 600.0, 250.0}, {0.5 * (kQuayX0 + kQuayX1), -300.0, 125.0}), kYellow);
    for (double x = -88000.0; x < 88001.0; x += 16000.0) {
        add("fender cone", cylinderAlongY(800.0, 0.0, 1300.0, x, -2400.0), kRubber);
        add("fender panel", brep::makeBox({2600.0, 220.0, 3600.0}, {x, 1410.0, -2400.0}), kYellow);
        for (const double s : {-1.0, 1.0}) add("fender chain", rod(40.0, {x + s * 1100.0, 1300.0, -700.0}, {x + s * 1100.0, -200.0, 0.0}), kSteel);
    }
    // Bollards along the edge, six anchor bolts each.
    brep::Body bollard = brep::revolve({{0.0, 0.0}, {450.0, 0.0}, {450.0, 120.0}, {220.0, 120.0}, {220.0, 620.0}, {330.0, 700.0}, {330.0, 820.0}, {0.0, 820.0}});
    bollard = step("bollard", "anchor bolt holes", bollard, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 6; ++k) y = y - brep::makeCylinder(25.0, 300.0).translated({360.0 * std::cos(kPi * k / 3.0), 360.0 * std::sin(kPi * k / 3.0), -100.0});
        return y;
    });
    const Fastener anchor = fastener(40.0, 120.0);
    for (double x = -96000.0; x < 96001.0; x += 16000.0) {
        const Vec3 at{x, -1500.0, 0.0};
        add("quay bollard", bollard.translated(at), kBlack);
        for (int k = 0; k < 6; ++k) bolt("bollard anchor bolt", anchor, at + Vec3{360.0 * std::cos(kPi * k / 3.0), 360.0 * std::sin(kPi * k / 3.0), 120.0}, kUp, false);
    }
    // The crane rails: 12 m lengths joined by fishplates with four bolts,
    // clipped down every 2 m.
    const std::vector<Vec2> rail{{-75.0, 0.0}, {75.0, 0.0},    {75.0, 30.0},   {20.0, 40.0},    {20.0, 120.0},  {50.0, 125.0},
                                 {50.0, 180.0}, {-50.0, 180.0}, {-50.0, 125.0}, {-20.0, 120.0}, {-20.0, 40.0}, {-75.0, 30.0}};
    const Fastener fish = fastener(24.0, 80.0);
    for (const double y : {kSeaRail, kLandRail}) {
        for (double x = -108000.0; x < 108000.0 - 1.0; x += 12000.0) {
            add("crane rail", alongX(rail, x + 5.0, x + 11995.0).translated({0.0, y, 0.0}), kSteel);
            if (x > -108000.0 + 1.0) {
                for (const double s : {-1.0, 1.0}) add("rail fishplate", brep::makeBox({800.0, 20.0, 70.0}, {x, y + s * 30.0, 80.0}), kGrey);
                for (const double dx : {-300.0, -120.0, 120.0, 300.0}) bolt("fishplate bolt", fish, {x + dx, y + 40.0, 80.0}, {0.0, 1.0, 0.0});
            }
        }
        for (double x = -107000.0; x < 107001.0; x += 2000.0) {
            for (const double s : {-1.0, 1.0}) add("rail clip", brep::makeBox({150.0, 100.0, 40.0}, {x, y + s * 125.0, 20.0}), kBlack);
        }
        for (const double x : {-108300.0, 108300.0}) add("rail end stop", brep::makeBox({600.0, 900.0, 1200.0}, {x, y, 600.0}), kYellow);
    }
    for (double x = -107000.0; x < 107001.0; x += 2000.0) add("cable trench cover", brep::makeBox({1990.0, 800.0, 20.0}, {x, kLandRail - 1300.0, 10.0}), kGrey);
    // Lane markings under the cranes and along the yard.
    for (const double y : {-8000.0, -14000.0, -20000.0, -26000.0, -54000.0}) {
        for (double x = -105000.0; x < 105001.0; x += 6000.0) add("lane marking", brep::makeBox({3000.0, 150.0, 10.0}, {x, y, 5.0}), kMark);
    }
    add("quay edge line", brep::makeBox({kQuayX1 - kQuayX0 - 4000.0, 200.0, 10.0}, {0.0, -1000.0, 5.0}), kYellow);

    // Light masts behind the yard, each a tapered pole with a ring of floodlights.
    const brep::Body pole = brep::revolve({{0.0, 0.0}, {900.0, 0.0}, {900.0, 300.0}, {450.0, 300.0}, {260.0, 30000.0}, {0.0, 30000.0}});
    const Fastener base = fastener(36.0, 300.0);
    for (const double x : {-95000.0, -2000.0, 95000.0}) {
        const Vec3 at{x, -90000.0, 0.0};
        add("light mast", pole.translated(at), kGrey);
        add("light mast head ring", (brep::makeBox({3400.0, 3400.0, 300.0}) - brep::makeBox({3000.0, 3000.0, 600.0})).translated(at + Vec3{0.0, 0.0, 30000.0}), kGrey);
        for (int k = 0; k < 8; ++k) bolt("light mast base bolt", base, at + Vec3{700.0 * std::cos(kPi * k / 4.0), 700.0 * std::sin(kPi * k / 4.0), 300.0}, kUp, false);
        for (int k = 0; k < 12; ++k) {
            const double a = 2.0 * kPi * k / 12.0;
            const Vec3 p = at + Vec3{1900.0 * std::cos(a), 1900.0 * std::sin(a), 30400.0};
            add("floodlight", brep::makeBox({500.0, 600.0, 400.0}).rotated(kUp, a).translated(p), kLamp);
        }
    }
}

// Mooring lines from the ship's bollards to the quay; a gangway.
void mooring() {
    std::printf("mooring\n");
    const brep::Body post = brep::revolve({{0.0, 0.0}, {200.0, 0.0}, {200.0, 600.0}, {280.0, 680.0}, {280.0, 760.0}, {0.0, 760.0}});
    const std::pair<Vec2, std::vector<double>> lines[4] = {{{-84000.0, 3875.0}, {-96000.0, -80000.0}},
                                                          {{-74000.0, 3000.0}, {-64000.0}},
                                                          {{66000.0, kShipY - 12915.0}, {48000.0}},
                                                          {{76000.0, kShipY - 9300.0}, {96000.0, 80000.0}}};
    for (const auto& [at, to] : lines) {
        const Vec3 p{at.x, at.y + 700.0, kDeck};
        add("ship bollard base", brep::makeBox({1400.0, 700.0, 120.0}, p + Vec3{0.0, 0.0, 60.0}), kBlack);
        for (const double d : {-400.0, 400.0}) add("ship bollard", post.translated(p + Vec3{d, 0.0, 120.0}), kBlack);
        for (const double qx : to) add("mooring line", rod(45.0, p + Vec3{0.0, 0.0, 650.0}, {qx, -1500.0, 650.0}), kOrange * 0.9);
    }
    stair("gangway", {-50000.0, 3600.0, kDeck}, {-50000.0, -1600.0, 0.0}, 900.0, kWhite);
}

// ---- the spreader under a head block: a telescopic frame of a main beam,
// arms and end beams, twistlock pins in the corner castings, flippers.

brep::Body spreaderKit;

void spreader(const std::string& n, const Vec3& c, double L) {
    // c: the middle of the spreader's underside.
    if (spreaderKit.faces.empty()) {
        brep::Body b = brep::makeBox({6000.0, 1200.0, 700.0});
        b = step("spreader beam", "lightening holes", b, [](const brep::Body& x) {
            brep::Body y = x;
            for (int k = -2; k <= 2; ++k) y = y - cylinderAlongY(200.0, -800.0, 800.0, 1000.0 * k, 0.0);
            return y;
        });
        b = step("spreader beam", "telescope sockets", b, [](const brep::Body& x) {
            return x - brep::makeBox({800.0, 900.0, 450.0}, {-3000.0, 0.0, 0.0}) - brep::makeBox({800.0, 900.0, 450.0}, {3000.0, 0.0, 0.0});
        });
        spreaderKit = b;
    }
    const double z = c.z + 350.0;
    add(n + " spreader beam", spreaderKit.translated({c.x, c.y, z}), kYellow);
    for (const double s : {-1.0, 1.0}) {
        const double a0 = 2650.0, a1 = 0.5 * L - 500.0;
        add(n + " spreader arm", brep::makeBox({a1 - a0, 850.0, 400.0}, {c.x + s * 0.5 * (a0 + a1), c.y, z}), kYellow * 0.85);
        add(n + " spreader end beam", brep::makeBox({500.0, kW, 500.0}, {c.x + s * (0.5 * L - 250.0), c.y, c.z + 250.0}), kYellow);
        for (const double t : {-1.0, 1.0}) {
            const Vec3 corner{c.x + s * (0.5 * L - 89.0), c.y + t * (0.5 * kW - 81.0), c.z};
            add(n + " twistlock housing", brep::makeBox({300.0, 300.0, 200.0}, corner + Vec3{0.0, 0.0, 600.0}), kYellow * 0.7);
            add(n + " twistlock pin", brep::makeCylinder(40.0, 160.0).translated(corner + Vec3{0.0, 0.0, -110.0}), kSteel);
            add(n + " flipper", brep::makeBox({20.0, 500.0, 700.0}, {corner.x + s * 120.0, corner.y + t * 100.0, c.z - 100.0}), kYellow * 0.8);
            add(n + " flipper actuator", rod(60.0, corner + Vec3{s * 100.0, 0.0, 500.0}, corner + Vec3{s * 150.0, 0.0, 900.0}), kSteel);
        }
    }
    add(n + " spreader power pack", brep::makeBox({1800.0, 900.0, 700.0}, {c.x, c.y, z + 700.0}), kYellow * 0.9);
    add(n + " spreader cable basket", brep::revolve({{500.0, 0.0}, {800.0, 0.0}, {800.0, 500.0}, {500.0, 500.0}}).translated({c.x + 1500.0, c.y, z + 350.0}), kBlack);
}

void headBlock(const std::string& n, const Vec3& c, double ropeTop, const brep::Body& sheave) {
    // c: the middle of the head block.
    add(n + " head block", brep::makeBox({3200.0, 2000.0, 700.0}, c), kYellow * 0.9);
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) {
            const Vec3 s{c.x + sx * 1100.0, c.y + sy * 600.0, c.z + 500.0};
            add(n + " head block sheave", sheave.translated(s), kSteel);
            for (const double d : {-1.0, 1.0}) add(n + " hoist rope", rod(18.0, s + Vec3{0.0, d * 400.0, 0.0}, {s.x, s.y + d * 400.0, ropeTop}), kRope);
        }
    }
    add(n + " head block link", rod(120.0, c + Vec3{0.0, 0.0, -350.0}, c + Vec3{0.0, 0.0, -650.0}), kSteel);
}

// ---- the ship-to-shore cranes: 30.48 m rail gauge, 18 m between the legs
// along the quay, the girder 36 m up, the boom 48 m out over the water.

brep::Body legKit, wheelKit, sheave;

void makeCraneKits() {
    brep::Body b = brep::makeBox({1600.0, 1600.0, 31000.0}, {0.0, 0.0, 15500.0});
    b = step("crane leg", "hollow it out", b, [](const brep::Body& x) { return x - brep::makeBox({1400.0, 1400.0, 31400.0}, {0.0, 0.0, 15500.0}); });
    b = step("crane leg", "access door", b, [](const brep::Body& x) { return x - brep::makeBox({700.0, 400.0, 1800.0}, {0.0, -800.0, 2500.0}); });
    legKit = b;
    brep::Body w = revolveY({{0.0, -110.0}, {560.0, -110.0}, {560.0, -80.0}, {500.0, -80.0}, {500.0, 80.0}, {560.0, 80.0}, {560.0, 110.0}, {0.0, 110.0}});
    w = step("crane wheel", "axle bore", w, [](const brep::Body& x) { return x - cylinderAlongY(90.0, -200.0, 200.0, 0.0, 0.0); });
    w = step("crane wheel", "keyway", w, [](const brep::Body& x) { return x - brep::makeBox({50.0, 400.0, 60.0}, {0.0, 0.0, 110.0}); });
    wheelKit = w;
    sheave = revolveX({{100.0, -120.0}, {520.0, -120.0}, {520.0, -60.0}, {470.0, 0.0}, {520.0, 60.0}, {520.0, 120.0}, {100.0, 120.0}});
}

struct StsSpec {
    const char* name;
    double x, trolleyY, spreaderZ;  // the spreader's underside
    bool laden;
};

void stsCrane(const StsSpec& c) {
    const std::string n = c.name;
    std::printf("%s\n", n.c_str());
    const double xc = c.x;
    const Fastener footBolt = fastener(36.0, 300.0);
    for (const double ys : {kSeaRail, kLandRail}) {
        for (const double sx : {-1.0, 1.0}) {
            const double cx = xc + sx * 9000.0;
            add(n + " leg", legKit.transformed(T({cx, ys, 2600.0}) * R(kUp, ys > kLandRail + 1.0 ? 180.0 : 0.0)), kCrane);
            add(n + " leg foot plate", brep::makeBox({2000.0, 2000.0, 300.0}, {cx, ys, 2450.0}), kCrane * 0.8);
            for (const double dx : {-850.0, 850.0}) {
                for (const double dy : {-850.0, 850.0}) bolt(n + " foot bolt", footBolt, {cx + dx, ys + dy, 2600.0}, kUp);
            }
            // The corner: an equalizer beam on two bogies of two wheels.
            add(n + " equalizer beam", brep::makeBox({8000.0, 700.0, 900.0}, {cx, ys, 1840.0}), kCrane * 0.85);
            add(n + " rail clamp", brep::makeBox({500.0, 500.0, 900.0}, {cx, ys, 900.0}), kYellow);
            for (const double bx : {-2250.0, 2250.0}) {
                const double gx = cx + bx;
                for (const double s : {-1.0, 1.0}) add(n + " bogie side plate", brep::makeBox({3600.0, 40.0, 900.0}, {gx, ys + s * 200.0, 900.0}), kCrane * 0.85);
                add(n + " bogie top plate", brep::makeBox({3600.0, 440.0, 40.0}, {gx, ys, 1370.0}), kCrane * 0.85);
                add(n + " bogie pin", cylinderAlongY(110.0, ys - 360.0, ys + 360.0, gx, 1600.0), kSteel);
                for (const double wx : {-1100.0, 1100.0}) {
                    add(n + " travel wheel", wheelKit.translated({gx + wx, ys, 680.0}), kSteel);
                    add(n + " wheel axle", cylinderAlongY(88.0, ys - 260.0, ys + 260.0, gx + wx, 680.0), kSteel);
                }
                gearMotor(n + " travel drive", 0.9, {gx + 1100.0, ys + 300.0, 680.0}, {0.0, -1.0, 0.0}, kUp);
            }
            for (const double s : {-1.0, 1.0}) {
                add(n + " buffer", cylinderAlongX(250.0, cx + s * 4000.0 + (s < 0 ? -700.0 : 0.0), cx + s * 4000.0 + (s < 0 ? 0.0 : 700.0), ys, 1840.0), kBlack);
            }
        }
        add(n + " portal beam", brep::makeBox({16400.0, 1400.0, 2200.0}, {xc, ys, 17000.0}), kCrane);
        add(n + " top cross beam", brep::makeBox({21000.0, 1600.0, 1900.0}, {xc, ys, 34550.0}), kCrane);
    }
    const double mid = 0.5 * (kSeaRail + kLandRail);
    for (const double sx : {-1.0, 1.0}) {
        const double cx = xc + sx * 9000.0;
        add(n + " sill beam", brep::makeBox({1400.0, kSeaRail - kLandRail - 1600.0, 1800.0}, {cx, mid, 14000.0}), kCrane);
        for (const double ys : {kSeaRail, kLandRail}) add(n + " leg brace", rod(300.0, {cx, mid, 14900.0}, {cx, ys + (ys > mid ? -800.0 : 800.0), 33500.0}), kCrane);
    }
    // The girder over the land and the boom over the water, a pair of box
    // beams each, tied underneath, the trolley rails on top.
    for (const double sx : {-1.0, 1.0}) {
        const double gx = xc + sx * 4000.0;
        add(n + " girder", brep::makeBox({1400.0, 53500.0, 2500.0}, {gx, -29250.0, 36750.0}), kCrane);
        add(n + " boom", brep::makeBox({1400.0, 50300.0, 2500.0}, {gx, 22850.0, 36750.0}), kCrane);
        add(n + " trolley rail", brep::makeBox({120.0, 103400.0, 150.0}, {gx, -4100.0, 38075.0}), kSteel);
    }
    add(n + " boom hinge pin", cylinderAlongX(300.0, xc - 4900.0, xc + 4900.0, -2400.0, 36750.0), kSteel);
    add(n + " boom tip beam", brep::makeBox({9400.0, 1200.0, 2500.0}, {xc, 47400.0, 36750.0}), kCrane);
    add(n + " girder end beam", brep::makeBox({9400.0, 1200.0, 2500.0}, {xc, -55400.0, 36750.0}), kCrane);
    for (double y = -54000.0; y < 46001.0; y += 6000.0) add(n + " girder tie", brep::makeBox({6600.0, 400.0, 500.0}, {xc, y, 35750.0}), kCrane * 0.85);
    for (double y = 6000.0; y < 45000.0; y += 12000.0) {
        for (const double sx : {-1.0, 1.0}) add(n + " boom floodlight", brep::makeBox({500.0, 400.0, 350.0}, {xc + sx * 4000.0, y, 35300.0}), kLamp);
    }
    // The apex frame and its stays.
    const double ya = -8000.0, za = 58500.0;
    for (const double sx : {-1.0, 1.0}) {
        const double gx = xc + sx * 4000.0;
        add(n + " apex leg", rod(450.0, {gx, kSeaRail, 38000.0}, {gx, ya, za}), kCrane);
        add(n + " apex leg", rod(450.0, {gx, -14000.0, 38000.0}, {gx, ya, za}), kCrane);
        for (const double yb : {18000.0, 46000.0}) add(n + " forestay", rod(90.0, {gx, ya, za + 300.0}, {gx, yb, 38000.0}), kCrane * 0.8);
        add(n + " backstay", rod(110.0, {gx, ya, za + 300.0}, {gx, kLandRail, 38000.0}), kCrane * 0.8);
    }
    add(n + " apex beam", brep::makeBox({9800.0, 1400.0, 1400.0}, {xc, ya, za}), kCrane);
    for (const double yy : {-5500.0, -11000.0}) add(n + " apex tie", brep::makeBox({8000.0, 800.0, 800.0}, {xc, yy, 48000.0}), kCrane);
    for (const double sx : {-1.0, 1.0}) {
        const Vec3 s{xc + sx * 2000.0, ya, za + 1100.0};
        add(n + " apex sheave", sheave.translated(s), kSteel);
        add(n + " boom hoist rope", rod(30.0, s + Vec3{0.0, 500.0, 0.0}, {s.x, 47400.0, 38000.0}), kRope);
    }
    // The machinery house at the back of the girder, the hoist drums on its roof.
    const double yh = -50000.0;
    add(n + " machinery house", brep::makeBox({11000.0, 11000.0, 5000.0}, {xc, yh, 40500.0}), kWhite);
    for (int k = 0; k < 4; ++k) {
        for (const double sx : {-1.0, 1.0}) add(n + " house louvre", brep::makeBox({40.0, 1400.0, 100.0}, {xc + sx * 5520.0, yh - 3000.0, 39400.0 + 250.0 * k}), kWhite * 0.8);
    }
    for (int k = 0; k < 3; ++k) add(n + " house window", brep::makeBox({30.0, 1200.0, 900.0}, {xc + 5520.0, yh + 1000.0 + 1600.0 * k, 41000.0}), kGlass);
    const brep::Body drum = revolveX({{150.0, -1300.0}, {900.0, -1300.0}, {900.0, -1200.0}, {700.0, -1200.0}, {700.0, 1200.0}, {900.0, 1200.0}, {900.0, 1300.0}, {150.0, 1300.0}});
    for (const double sx : {-1.0, 1.0}) {
        const Vec3 d{xc + sx * 2000.0, yh + 2000.0, 44200.0};
        add(n + " main hoist drum", drum.translated(d), kSteel);
        for (const double e : {-1350.0, 1350.0}) add(n + " drum stand", brep::makeBox({160.0, 900.0, 1200.0}, {d.x + e, d.y, 43600.0}), kWhite * 0.85);
        gearMotor(n + " main hoist drive", 1.4, {d.x + sx * 1450.0, d.y, d.z}, {-sx, 0.0, 0.0}, kUp);
        add(n + " hoist line", rod(26.0, d + Vec3{0.0, 0.0, 700.0}, {xc + sx * 1100.0, c.trolleyY, 40600.0}), kRope);
    }
    const Vec3 bd{xc, yh - 2500.0, 44200.0};
    add(n + " boom hoist drum", drum.translated(bd), kSteel);
    gearMotor(n + " boom hoist drive", 1.2, bd + Vec3{1450.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, kUp);
    stair(n + " house stair", {xc - 5800.0, yh + 5600.0, 36000.0}, {xc - 5800.0, yh + 1600.0, 38000.0}, 800.0, kYellow);

    // A catwalk along the outside of the girder, gratings on brackets, a railing.
    const double cx0 = xc - 5600.0, cx1 = xc - 4800.0, cz = 36000.0;
    for (double y = -44000.0; y < -4000.0 - 1.0; y += 2000.0) {
        grating(n + " catwalk", kWorld, cx0, cx1, y, y + 2000.0, cz);
        add(n + " catwalk bracket", brep::makeBox({900.0, 120.0, 200.0}, {xc - 5150.0, y, cz - 130.0}), kCrane * 0.85);
    }
    railing(n + " catwalk railing", {cx0 + 30.0, -44000.0, cz}, {cx0 + 30.0, -4000.0, cz}, 2000.0);
    // Stairs up the landside leg to the sill beam.
    for (int f = 0; f < 4; ++f) {
        const double x = xc + 9000.0 + 1500.0, z0 = 3500.0 * f;
        const double y0 = kLandRail + 1500.0 + (f % 2 ? 5000.0 : 0.0), y1 = kLandRail + 1500.0 + (f % 2 ? 0.0 : 5000.0);
        stair(n + " leg stair", {x, y0, z0}, {x, y1, z0 + 3500.0}, 900.0, kYellow);
        const double out = y1 > y0 ? 1.0 : -1.0;
        add(n + " stair landing", brep::makeBox({1100.0, 1400.0, 60.0}, {x, y1 + out * 700.0, z0 + 3500.0}), kGrating);
        add(n + " landing post", rod(60.0, {x + 500.0, y1 + out * 1300.0, 0.0}, {x + 500.0, y1 + out * 1300.0, z0 + 3500.0}), kYellow);
    }

    // The trolley: a frame on four wheels on the rails, two driven; the
    // sheaves on top, the cab hung off one side.
    const double yt = c.trolleyY;
    add(n + " trolley frame", brep::makeBox({9800.0, 5000.0, 700.0}, {xc, yt, 39250.0}), kWhite);
    const brep::Body small = wheelKit.transformed(R(kUp, 90.0) * S(0.7));
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) add(n + " trolley wheel", small.translated({xc + sx * 4000.0, yt + sy * 1800.0, 38500.0}), kSteel);
        gearMotor(n + " trolley drive", 0.8, {xc + sx * 4260.0, yt + 1800.0, 38500.0}, {-sx, 0.0, 0.0}, kUp);
        for (const double sy : {-1.0, 1.0}) add(n + " trolley sheave", sheave.translated({xc + sx * 1100.0, yt + sy * 600.0, 40100.0}), kSteel);
    }
    add(n + " cab hanger", brep::makeBox({1800.0, 500.0, 400.0}, {xc + 5600.0, yt - 1500.0, 39250.0}), kWhite);
    for (const double dx : {5000.0, 6300.0}) add(n + " cab hanger rod", rod(70.0, {xc + dx, yt - 1500.0, 39050.0}, {xc + dx, yt - 1500.0, 36900.0}), kSteel);
    const Vec3 cab{xc + 5900.0, yt - 1500.0, 35500.0};
    add(n + " cab", brep::makeBox({2400.0, 2800.0, 2800.0}, cab), kWhite);
    add(n + " cab front window", brep::makeBox({2000.0, 30.0, 1400.0}, cab + Vec3{0.0, 1410.0, 300.0}), kGlass);
    add(n + " cab floor window", brep::makeBox({1600.0, 1800.0, 30.0}, cab + Vec3{0.0, 200.0, -1410.0}), kGlass);
    add(n + " cab side window", brep::makeBox({30.0, 2000.0, 1200.0}, cab + Vec3{1210.0, 0.0, 300.0}), kGlass);

    // The head block, the spreader and maybe a box.
    spreader(n, {xc, yt, c.spreaderZ}, 12192.0);
    headBlock(n, {xc, yt, c.spreaderZ + 1650.0}, 39600.0, sheave);
    if (c.laden) container(n + " load", kit40, T({xc, yt, c.spreaderZ - kH}), paintOf(4));
}

// ---- the yard: two blocks of five 40 ft bays by six rows, one to four
// high, now and then a pair of 20 ft boxes; an RTG over each.

const double kYardRow0 = -65500.0, kRowPitch = 2700.0, kRtgLane = -59000.0, kRtgFar = -82500.0;
const double kBlockA[5] = {-66000.0, -53000.0, -40000.0, -27000.0, -14000.0};
const double kBlockB[5] = {10000.0, 23000.0, 36000.0, 49000.0, 62000.0};

void yard() {
    std::printf("yard\n");
    for (int blk = 0; blk < 2; ++blk) {
        for (int i = 0; i < 5; ++i) {
            const double x = blk == 0 ? kBlockA[i] : kBlockB[i];
            for (int r = 0; r < 6; ++r) {
                const double y = kYardRow0 - kRowPitch * r;
                int n = 1 + static_cast<int>(rnd() * 4.0);
                if (i == 2 && r == 1) n = 2;  // the stack under the RTG's load
                const std::string where = std::string("yard ") + (blk == 0 ? "A" : "B") + " bay " + std::to_string(i) + " ";
                double z = 0.0;
                for (int t = 0; t < n; ++t) {
                    if (rnd() < 0.18) {
                        const Vec3 paint = paintOf(static_cast<int>(rnd() * 9.0));
                        for (const double dx : {-3048.0, 3048.0}) container(where, kit20, T({x + dx, y, z}) * R(kUp, dx < 0 ? 180.0 : 0.0), paint);
                        z += kH + 10.0;
                    } else {
                        const std::vector<KitPart>& kit = rnd() < 0.25 ? kit40hc : kit40;
                        container(where, kit, T({x, y, z}) * R(kUp, rnd() < 0.5 ? 0.0 : 180.0), paintOf(static_cast<int>(rnd() * 9.0)));
                        z += heightOf(kit) + 10.0;
                    }
                }
            }
        }
    }
}

void rtg(const std::string& n, double xr, double yt, double spreaderZ, bool laden) {
    std::printf("%s\n", n.c_str());
    const brep::Body tyre = revolveY({{450.0, -260.0}, {700.0, -260.0}, {760.0, -230.0}, {800.0, -160.0}, {800.0, 160.0}, {760.0, 230.0}, {700.0, 260.0}, {450.0, 260.0}});
    const brep::Body rim = revolveY({{90.0, -200.0}, {450.0, -200.0}, {450.0, 200.0}, {90.0, 200.0}});
    for (const double ys : {kRtgLane, kRtgFar}) {
        const double out = ys > kRtgFar + 1.0 ? 1.0 : -1.0;
        add(n + " sill beam", brep::makeBox({10400.0, 1000.0, 1000.0}, {xr, ys, 2400.0}), kYellow);
        for (const double sx : {-1.0, 1.0}) {
            add(n + " leg", brep::makeBox({900.0, 900.0, 16200.0}, {xr + sx * 3500.0, ys, 2900.0 + 8100.0}), kYellow);
            for (const double wx : {2700.0, 4300.0}) {
                const Vec3 w{xr + sx * wx, ys, 800.0};
                add(n + " tyre", tyre.translated(w), kRubber);
                add(n + " rim", rim.translated(w), kSteel);
            }
            for (const double s : {-1.0, 1.0}) add(n + " wheel fork", brep::makeBox({2600.0, 60.0, 700.0}, {xr + sx * 3500.0, ys + s * 330.0, 1550.0}), kYellow * 0.85);
            gearMotor(n + " travel drive", 0.75, {xr + sx * 4300.0, ys + out * 360.0, 800.0}, {0.0, -out, 0.0}, kUp);
        }
        add(n + " end tie", brep::makeBox({6100.0, 900.0, 1200.0}, {xr, ys, 19700.0}), kYellow);
        add(n + " end brace", rod(220.0, {xr - 3500.0, ys, 2900.0}, {xr + 3500.0, ys, 12000.0}), kYellow * 0.9);
        add(n + " end brace", rod(220.0, {xr + 3500.0, ys, 2900.0}, {xr - 3500.0, ys, 12000.0}), kYellow * 0.9);
    }
    const double ym = 0.5 * (kRtgLane + kRtgFar), span = kRtgLane - kRtgFar + 1000.0;
    for (const double sx : {-1.0, 1.0}) {
        add(n + " girder", brep::makeBox({900.0, span, 1600.0}, {xr + sx * 3500.0, ym, 19900.0}), kYellow);
        add(n + " trolley rail", brep::makeBox({100.0, span - 400.0, 120.0}, {xr + sx * 3500.0, ym, 20760.0}), kSteel);
    }
    // The E-house and the genset on the far sill.
    add(n + " e-house", brep::makeBox({6000.0, 2400.0, 2600.0}, {xr, kRtgFar - 1800.0, 4200.0}), kWhite);
    add(n + " e-house shelf", brep::makeBox({6400.0, 2800.0, 200.0}, {xr, kRtgFar - 1800.0, 2800.0}), kYellow * 0.85);
    for (int k = 0; k < 5; ++k) add(n + " e-house louvre", brep::makeBox({1200.0, 40.0, 90.0}, {xr - 1500.0, kRtgFar - 3020.0, 3600.0 + 220.0 * k}), kWhite * 0.8);
    add(n + " genset exhaust", rod(120.0, {xr + 2200.0, kRtgFar - 1800.0, 5500.0}, {xr + 2200.0, kRtgFar - 1800.0, 7500.0}), kBlack);
    // A ladder up the near leg.
    const double lx = xr + 3500.0 + 600.0;
    for (const double dy : {-250.0, 250.0}) add(n + " ladder rail", rod(30.0, {lx, kRtgLane + dy, 2900.0}, {lx, kRtgLane + dy, 19100.0}), kYellow);
    for (double z = 3200.0; z < 19000.0; z += 300.0) add(n + " ladder rung", rod(15.0, {lx, kRtgLane - 250.0, z}, {lx, kRtgLane + 250.0, z}), kYellow);
    // The trolley.
    add(n + " trolley frame", brep::makeBox({8000.0, 3600.0, 600.0}, {xr, yt, 21600.0}), kYellow * 0.9);
    const brep::Body small = wheelKit.transformed(R(kUp, 90.0) * S(0.45));
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) add(n + " trolley wheel", small.translated({xr + sx * 3500.0, yt + sy * 1300.0, 21045.0}), kSteel);
        gearMotor(n + " trolley drive", 0.6, {xr + sx * 3680.0, yt + 1300.0, 21045.0}, {-sx, 0.0, 0.0}, kUp);
    }
    const brep::Body drum = revolveX({{120.0, -1900.0}, {700.0, -1900.0}, {700.0, -1800.0}, {550.0, -1800.0}, {550.0, 1800.0}, {700.0, 1800.0}, {700.0, 1900.0}, {120.0, 1900.0}});
    add(n + " hoist drum", drum.translated({xr, yt, 22650.0}), kSteel);
    for (const double e : {-1950.0, 1950.0}) add(n + " drum stand", brep::makeBox({120.0, 900.0, 900.0}, {xr + e, yt, 22350.0}), kYellow * 0.85);
    gearMotor(n + " hoist drive", 0.9, {xr + 2050.0, yt, 22650.0}, {-1.0, 0.0, 0.0}, kUp);
    add(n + " cab hanger", brep::makeBox({1500.0, 400.0, 300.0}, {xr - 4400.0, yt, 21600.0}), kYellow * 0.9);
    add(n + " cab", brep::makeBox({2000.0, 2200.0, 2400.0}, {xr - 4700.0, yt, 20100.0}), kWhite);
    add(n + " cab window", brep::makeBox({30.0, 1800.0, 1200.0}, {xr - 5710.0, yt, 20400.0}), kGlass);
    add(n + " cab floor window", brep::makeBox({1400.0, 1600.0, 30.0}, {xr - 4700.0, yt, 18890.0}), kGlass);
    spreader(n, {xr, yt, spreaderZ}, 12192.0);
    headBlock(n, {xr, yt, spreaderZ + 1650.0}, 21300.0, sheave.transformed(S(0.7)));
    if (laden) container(n + " load", kit40, T({xr, yt, spreaderZ - kH}), paintOf(1));
}

// ---- terminal tractors with their chassis, along x, the cab forward.

void truck(const std::string& n, const Vec3& at, double heading, const std::vector<KitPart>* load, const Vec3& paint) {
    std::printf("%s\n", n.c_str());
    static const brep::Body tyre = revolveY({{330.0, -150.0}, {470.0, -150.0}, {500.0, -120.0}, {510.0, -80.0}, {510.0, 80.0}, {500.0, 120.0}, {470.0, 150.0}, {330.0, 150.0}});
    static const brep::Body rim = revolveY({{60.0, -120.0}, {330.0, -120.0}, {330.0, 120.0}, {60.0, 120.0}});
    const Mat4 m = T(at) * R(kUp, heading);
    const auto put = [&](const std::string& what, const brep::Body& b, const Vec3& colour) { add(n + " " + what, b.transformed(m), colour); };
    const auto wheel = [&](double x, double y) {
        put("tyre", tyre.translated({x, y, 510.0}), kRubber);
        put("rim", rim.translated({x, y, 510.0}), kSteel);
    };
    // The tractor.
    for (const double s : {-1.0, 1.0}) put("frame rail", brep::makeBox({5800.0, 100.0, 280.0}, {-400.0, s * 450.0, 900.0}), kBlack);
    put("cab", brep::makeBox({1800.0, 2400.0, 2000.0}, {1700.0, 0.0, 2150.0}), paint);
    put("windscreen", brep::makeBox({20.0, 2100.0, 900.0}, {2610.0, 0.0, 2600.0}), kGlass);
    for (const double s : {-1.0, 1.0}) put("side window", brep::makeBox({900.0, 20.0, 700.0}, {1900.0, s * 1210.0, 2600.0}), kGlass);
    put("bumper", brep::makeBox({200.0, 2400.0, 300.0}, {2700.0, 0.0, 800.0}), kBlack);
    put("exhaust stack", rod(70.0, {650.0, 1000.0, 1200.0}, {650.0, 1000.0, 3600.0}), kSteel);
    put("fuel tank", cylinderAlongX(300.0, 200.0, 1300.0, -1000.0, 900.0), kSteel);
    put("fifth wheel", brep::makeCylinder(450.0, 100.0).translated({-1500.0, 0.0, 1050.0}), kBlack);
    put("cab step", brep::makeBox({500.0, 300.0, 40.0}, {1600.0, 1350.0, 700.0}), kGrating);
    for (const double s : {-1.0, 1.0}) {
        put("mirror arm", rod(20.0, {2400.0, s * 1200.0, 2800.0}, {2400.0, s * 1500.0, 2800.0}), kBlack);
        put("mirror", brep::makeBox({60.0, 220.0, 380.0}, {2400.0, s * 1550.0, 2700.0}), kBlack);
        wheel(1700.0, s * 1000.0);
        for (const double y : {750.0, 1070.0}) wheel(-1600.0, s * y);
        put("rear fender", brep::makeBox({1400.0, 700.0, 40.0}, {-1600.0, s * 900.0, 1150.0}), kBlack);
    }
    // The chassis: two main beams, cross members, four twistlock cones,
    // landing legs, two axles of twin tyres.
    const double x0 = -2200.0, x1 = x0 - 12400.0, xm = 0.5 * (x0 + x1);
    for (const double s : {-1.0, 1.0}) put("chassis beam", brep::makeBox({12400.0, 120.0, 400.0}, {xm, s * 500.0, 1250.0}), kGrey);
    for (int k = 0; k < 7; ++k) put("chassis cross member", brep::makeBox({120.0, 2400.0, 150.0}, {x0 - 100.0 - 2033.0 * k, 0.0, 1375.0}), kGrey);
    for (const double ex : {0.5 * 12192.0 - 89.0, -(0.5 * 12192.0 - 89.0)}) {
        for (const double s : {-1.0, 1.0}) {
            put("twistlock cone", brep::revolve({{0.0, 0.0}, {60.0, 0.0}, {60.0, 40.0}, {30.0, 110.0}, {0.0, 110.0}}).translated({xm + ex, s * (0.5 * kW - 81.0), 1450.0}), kBlack);
        }
    }
    for (const double s : {-1.0, 1.0}) {
        put("landing leg", rod(60.0, {x0 - 1800.0, s * 900.0, 1050.0}, {x0 - 1800.0, s * 900.0, 250.0}), kGrey);
        put("landing foot", brep::makeBox({300.0, 300.0, 60.0}, {x0 - 1800.0, s * 900.0, 220.0}), kGrey);
        for (const double ax : {x1 + 2100.0, x1 + 900.0}) {
            for (const double y : {750.0, 1070.0}) wheel(ax, s * y);
        }
        put("mudflap", brep::makeBox({20.0, 600.0, 600.0}, {x1 + 300.0, s * 900.0, 700.0}), kBlack);
    }
    for (const double ax : {x1 + 2100.0, x1 + 900.0}) put("axle", cylinderAlongY(70.0, -1150.0, 1150.0, ax, 510.0), kBlack);
    put("light bar", brep::makeBox({100.0, 2400.0, 180.0}, {x1 + 50.0, 0.0, 1100.0}), kRed);
    if (load != nullptr) container(n + " load", *load, m * T({xm, 0.0, 1450.0}), paintOf(static_cast<int>(rnd() * 9.0)));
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
    std::vector<std::string> hide;
};
const Look kLashView{"port_lashing.png", {-11500.0, 19000.0, 8000.0}, 26000.0, 10.0, 30.0, {"ship bay 2 ", "crane A"}};
const Look kTrolleyView{"port_trolley.png", {-32200.0, 13920.0, 38600.0}, 16000.0, 150.0, 28.0};
const Look kBogieView{"port_bogie.png", {18200.0, -3000.0, 1400.0}, 9500.0, -60.0, 10.0, {"tractor"}};
const Look kTruckView{"port_truck.png", {9200.0, -12000.0, 4000.0}, 22000.0, -130.0, 16.0};
const Look kRtgView{"port_rtg.png", {36000.0, -71000.0, 10000.0}, 42000.0, -35.0, 22.0};
const Look kBowView{"port_bow.png", {76000.0, 19000.0, 4500.0}, 19000.0, 160.0, 40.0};
const Look kSternView{"port_stern.png", {-84000.0, 19000.0, -6000.0}, 16000.0, 100.0, 4.0};
const Look kDeckhouseView{"port_deckhouse.png", {-68000.0, 19000.0, 14000.0}, 36000.0, 140.0, 18.0, {"crane A"}};
const Look kQuayView{"port_quay.png", {-91000.0, 0.0, -1000.0}, 15000.0, 30.0, 20.0};
const Look kContainerView{"port_container.png", {-14000.0 + 6096.0, -65500.0 - 2700.0 * 5, 2500.0}, 9000.0, -150.0, 14.0};
const Look kCatwalkView{"port_catwalk.png", {50600.0 - 5200.0, -24000.0, 36500.0}, 12000.0, -20.0, 26.0};
const Look* const kLooks[] = {&kLashView, &kTrolleyView, &kBogieView, &kTruckView, &kRtgView, &kBowView,
                              &kSternView, &kDeckhouseView, &kQuayView, &kContainerView, &kCatwalkView};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创集装箱码头泊位 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:码头、船体、舱盖和甲板箱、绑扎桥、上层建筑和锚机、三台岸桥、堆场、两台轮胎吊、集卡", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds) {
        showcase::record(caption, seconds, l.hide.empty() ? painted : without(painted, l.hide));
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:全场 %zu 个集装箱,每个由 8 个角件、角柱、上下梁、波纹墙板、箱门、锁杆、把手、铰链和锁杆座组成", containerCount);
    shot(kContainerView, text, 7.0);
    std::snprintf(text, sizeof text, "★ 高光:甲板箱叠在 %zu 个扭锁上,绑扎桥上 %zu 根绑扎杆,每根一个花篮螺丝", twistlockCount, countOf("lashing rod"));
    shot(kLashView, text, 7.0);
    std::snprintf(text, sizeof text, "岸桥大车:每个角一根平衡梁、两台台车、四个双轮缘车轮,每台台车一台减速电机;三台岸桥共 %zu 个车轮", countOf("travel wheel"));
    shot(kBogieView, text, 6.0);
    shot(kTrolleyView, "★ 高光:小车、司机室、吊具上架和伸缩吊具,8 根起升钢丝绳,吊具的旋锁插进角件顶孔", 7.0);
    shot(kTruckView, "岸桥把箱子放到集卡的拖架上,拖架四角各一个锁锥", 5.5);
    std::snprintf(text, sizeof text, "岸桥大梁外侧的走道:全场 %zu 块格栅,每块由扁钢一根根搭成", gratingCount);
    shot(kCatwalkView, text, 5.0);
    shot(kRtgView, "堆场:两台轮胎吊各跨六排箱子,八个轮胎、四台行走电机,小车上一台起升电机", 6.0);
    std::snprintf(text, sizeof text, "锚机和锚链:%zu 个链环一环扣一环,链轮由减速电机带动", countOf("chain link"));
    shot(kBowView, text, 6.0);
    shot(kSternView, "五叶螺旋桨和舵,水线以下的船底漆成红色(海面不画)", 5.0);
    std::snprintf(text, sizeof text, "上层建筑 %zu 扇窗,驾驶台两翼伸到舷外,烟囱三根排气管,艉部一艘自由降落救生艇", windowCount);
    shot(kDeckhouseView, text, 6.0);
    shot(kQuayView, "码头前沿:橡胶护舷、系缆桩(每个 6 根地脚螺栓)和缆绳,轨道每 12 米一节,用鱼尾板和螺栓连接", 5.5);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体 · %d 台减速电机", items.size(), faces, invalid, motors);
    makeFilm(directory, "port", painted, text);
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
        kit40 = containerKit(12192.0, kH);
        kit40hc = containerKit(12192.0, kHc);
        kit20 = containerKit(6058.0, kH);
        makeCraneKits();
        quay();
        ++group;
        hull();
        ++group;
        hatches();
        shipStacks();
        ++group;
        lashing();
        ++group;
        deckhouse();
        foreAndAft();
        mooring();
        ++group;
        // Crane A lowers a box onto the short stack, crane B onto a chassis,
        // crane C's spreader is empty over the forward bay.
        const StsSpec cranes[3] = {{"crane A", bayX(kBayA), rowY(kRowA), stackTop[kBayA][kRowA] + 3200.0 + kH, true},
                                   {"crane B", 9200.0, -12000.0, 1450.0 + kH + 2500.0, true},
                                   {"crane C", bayX(7), rowY(8), 21000.0, false}};
        for (const StsSpec& c : cranes) stsCrane(c);
        ++group;
        yard();
        ++group;
        rtg("RTG 1", kBlockA[2], kYardRow0 - kRowPitch, 2.0 * kHc + 20.0 + 2600.0 + kH, true);
        rtg("RTG 2", kBlockB[2], -72000.0, 16000.0, false);
        ++group;
        truck("tractor 1", {9200.0 + 8400.0, -12000.0, 0.0}, 0.0, nullptr, kPaints[3]);
        truck("tractor 2", {-32200.0 + 8400.0, -20000.0, 0.0}, 0.0, &kit40, kPaints[1]);
        truck("tractor 3", {30000.0, -26000.0, 0.0}, 180.0, &kit40hc, kPaints[2]);
        truck("tractor 4", {kBlockB[2] + 8400.0, -61500.0, 0.0}, 0.0, &kit40, kPaints[0]);
        truck("tractor 5", {kBlockA[2] + 8400.0, -61500.0, 0.0}, 0.0, nullptr, kPaints[8]);
        std::printf("  %zu containers, %zu twistlocks, %zu lashing rods, %zu chain links, %zu windows, %zu gratings, %d gear motors\n", containerCount,
                    twistlockCount, countOf("lashing rod"), countOf("chain link"), windowCount, gratingCount, motors);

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/port.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/port_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/port.stl");
        std::printf("[%6.1f s] wrote port.step and port.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.05 * std::max(box.second.x - box.first.x, 1.9 * (box.second.z - box.first.z));
        const Shadow shadow = castShadow(painted, -14000.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<std::string>& hide = {}) {
            writePng(picture(hide.empty() ? painted : without(painted, hide), azimuth, elevation, 2400, 1350, &centre, width, &shadow),
                     directory + "/" + file);
        };
        view("port.png", middle, across, 125.0, 22.0);
        view("port_high.png", middle, across, -55.0, 38.0);
        view("port_rear.png", middle, across, 55.0, 15.0);
        for (const Look* l : kLooks) view(l->file, l->centre, l->width, l->azimuth, l->elevation, l->hide);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 30000.0});
            makeAssemblyFilm(directory, "port", painted, assemblyOrder(), from, middle, across, 60.0, -170.0, -130.0, 20.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "port", painted, -14000.0, 22.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

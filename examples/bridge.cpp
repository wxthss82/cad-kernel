// An original road and rail cable-stayed bridge, every part an exact B-Rep
// solid: a double-deck steel truss girder 576 m long on two H-shaped
// concrete towers, 84 stay cables, six lanes of road on the upper deck and
// two railway tracks on the lower one. The trusses are built of their
// members, and every joint of them of its gusset plates and high-strength
// bolts, each bolt with its nut. Under the decks the orthotropic plates run
// on U-ribs through notches in the cross beams. The tracks are laid sleeper
// by sleeper, with baseplates, shoulders and clips; the overhead line hangs
// from the cross beams. An eight-car train is crossing, its motor bogies
// driven by gear motors; cars and trucks on the road. Two inspection
// gantries run under the girder, a rack-and-pinion hoist climbs each tower,
// two robots crawl along the cables. The cables end in pin anchorages; the
// girder sits on pot bearings with viscous dampers at the towers; the
// towers and piers stand on pile caps and bored piles.
//
//   cad_bridge <out directory> [--pictures]
//
// Writes bridge.step, bridge.stl, pictures and three films: the making
// (bridge_film.mp4 and its captions), the bridge put together, going round
// it. With --pictures only the pictures.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <initializer_list>
#include <map>
#include <string>
#include <thread>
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
const Vec3 kTruss{0.70, 0.18, 0.13}, kConcrete{0.70, 0.69, 0.66}, kCable{0.93, 0.66, 0.16}, kAsphalt{0.21, 0.22, 0.24},
    kMark{0.95, 0.95, 0.92}, kStone{0.47, 0.45, 0.42}, kSleeper{0.76, 0.75, 0.72}, kSteel{0.62, 0.64, 0.68}, kBolt{0.30, 0.31, 0.33},
    kBlack{0.13, 0.135, 0.15}, kGrating{0.50, 0.52, 0.55}, kYellow{0.95, 0.78, 0.12}, kGlass{0.20, 0.30, 0.38}, kTrain{0.93, 0.94, 0.95},
    kStripe{0.12, 0.33, 0.64}, kRubber{0.11, 0.11, 0.12}, kGrey{0.45, 0.47, 0.50}, kRed{0.80, 0.12, 0.10}, kLamp{0.98, 0.93, 0.62},
    kOrange{0.96, 0.45, 0.08}, kWire{0.55, 0.40, 0.25}, kPorcelain{0.45, 0.25, 0.15};
const Vec3 kPaints[9] = {{0.70, 0.16, 0.12}, {0.13, 0.30, 0.55}, {0.16, 0.46, 0.30}, {0.88, 0.46, 0.10}, {0.56, 0.58, 0.59},
                         {0.86, 0.86, 0.83}, {0.46, 0.26, 0.16}, {0.20, 0.55, 0.62}, {0.80, 0.66, 0.20}};

// ---- the making, for the film

Making making{{
                  {"chord", "弦杆", "一个方块", kTruss},
                  {"gusset plate", "节点板", "一块钢板", kTruss},
                  {"cross beam web", "横梁腹板", "一块钢板", kTruss},
                  {"tower lift", "塔柱节段", "八边形轮廓拉伸", kConcrete},
                  {"rail", "钢轨", "一根方钢", kSteel},
                  {"sleeper", "轨枕", "一个方块", kSleeper},
                  {"anchor socket", "拉索锚具", "一个回转体", kSteel},
                  {"rack", "电梯齿条", "一根方钢", kSteel},
                  {"train wheel", "车轮", "带轮缘的回转体", kSteel},
                  {"pot bearing", "盆式支座", "一个回转体", kSteel},
              },
              {
                  {"hollow it out", "掏空"},
                  {"hand holes", "底板开两个手孔"},
                  {"cut to shape", "切出轮廓"},
                  {"rib notches", "切出 47 个 U 肋槽口"},
                  {"rolled profile", "切出轨头、轨腰和轨底"},
                  {"taper", "切出斜面"},
                  {"rail seats", "铣出两处轨座"},
                  {"strand holes", "钻 19 个钢绞线孔"},
                  {"cut teeth", "铣出 60 个齿"},
                  {"axle bore", "镗轴孔"},
                  {"disc bolt holes", "钻 6 个螺栓孔"},
                  {"anchor bolt holes", "钻 4 个锚栓孔"},
              },
              {
                  {"chord", "hollow it out"},
                  {"cross beam web", "rib notches"},
                  {"tower lift", "hollow it out"},
                  {"anchor socket", "strand holes"},
                  {"rack", "cut teeth"},
              }};

// ---- placing: x along the bridge, y across it (north is +y), z up; the
// water at z = 0 (not drawn).

Vec3 squareTo(const Vec3& d) { return std::abs(d.normalized().z) < 0.9 ? cross(d, kUp) : cross(d, kX); }
Mat4 pointing(const Vec3& origin, const Vec3& direction) { return along(origin, direction, squareTo(direction)); }
brep::Body rod(double r, const Vec3& a, const Vec3& b) { return brep::makeCylinder(r, (b - a).length()).transformed(pointing(a, b - a)); }
// A (r, y) profile revolved about the y axis.
brep::Body revolveY(const std::vector<Vec2>& ry) { return brep::revolve(ry).rotated(kX, -kPi / 2.0); }

struct Frame {
    Vec3 o, u, v, w;
    Mat4 m() const { return basis(u, v, w, o); }
    brep::Body put(const brep::Body& b) const { return b.transformed(m()); }
};
const Frame kWorld{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

std::uint32_t seed = 20261212u;
double rnd() {
    seed = seed * 1664525u + 1013904223u;
    return static_cast<double>(seed >> 8) / 16777216.0;
}

std::size_t countOf(const std::string& word) {
    std::size_t n = 0;
    for (const Item& it : items) n += it.name.find(word) != std::string::npos ? 1 : 0;
    return n;
}

// ---- the layout

const double kPanel = 12000.0, kX0 = -288000.0;
const int kPanels = 48;
double nodeX(int k) { return kX0 + kPanel * k; }
const double kTrussY = 15000.0, kZb = 40000.0, kZt = 53500.0, kHalfW = 600.0, kHalfH = 700.0, kWeb = 40.0, kGussetT = 24.0;
const double kInner = kTrussY - kHalfW - kGussetT;  // 14376, the inner face of the inner gusset plates
const double kTopDeck = kZt + kHalfH;               // underside of the road deck plate
const double kRoad = kTopDeck + 16.0 + 60.0;        // the road surface
const double kLowDeck = kZb + kHalfH;               // underside of the rail deck plate
const double kBallast = kLowDeck + 16.0 + 350.0;    // top of the ballast bed
const double kRailTop = kBallast + 220.0 + 14.0 + 172.0;
const double kTrackY[2] = {-2500.0, 2500.0};
const int kTowerK[2] = {11, 37};
double towerX(int t) { return nodeX(kTowerK[t]); }
const char* side(double y) { return y > 0.0 ? "N" : "S"; }

// ---- fasteners: a hexagon head bolt with a chamfered head and its nut,
// made once for each grip, the head standing on z = 0, the shank down -z.

struct BoltKit {
    brep::Body bolt, nut;
};
BoltKit boltKit(double grip) {
    brep::Body head = brep::extrude(gm::regular(6, 41.0 / std::sqrt(3.0), 30.0), 15.0);
    head = brep::chamfer(head, linesAt(head, 15.0), 3.0);
    const brep::Body shank = brep::makeCylinder(12.0, grip + 39.0).translated({0.0, 0.0, -(grip + 34.0)});
    return {head | shank, gm::hexNut(12.0, 41.0, 24.0).translated({0.0, 0.0, -(grip + 24.0)})};
}
std::size_t boltCount = 0;
void boltAt(const std::string& name, const BoltKit& k, const Vec3& head, const Vec3& out) {
    const Mat4 m = pointing(head, out);
    add(name, k.bolt.transformed(m), kBolt);
    add(name + " nut", k.nut.transformed(m), kBolt);
    ++boltCount;
}
BoltKit kNodeBolt, kAngleBolt, kWebBolt;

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

// ---- gratings and railings

std::size_t gratingCount = 0;

// A grating panel x0..x1 by y0..y1 in a frame, its top at z: bearing bars
// 5 x 30 on edge every 40 (running along y), cross bars 5 x 5 every 100, a
// frame of flat bar.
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

// ---- the truss: box members 1200 wide, chords 1400 deep, plates 40; the
// members end between two gusset plates at every node.

brep::Body chordT, verticalT, diagonalT, ribT;
const double kVertical = kZt - kZb - 2.0 * kHalfH;
const double kDiagonal = std::hypot(kPanel, kZt - kZb) - 3000.0;

std::vector<Vec2> straightened(const std::vector<Vec2>& p) {
    std::vector<Vec2> q;
    const std::size_t n = p.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Vec2 a = p[(i + n - 1) % n], b = p[i], c = p[(i + 1) % n];
        const double turn = (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x);
        if (std::abs(turn) > 1e-6) q.push_back(b);
    }
    return q;
}

// The outline of a gusset plate in (x along the bridge, distance into the
// truss from the node), its edge outside the chord at `outer`.
std::vector<Vec2> gussetOutline(bool diag, int end, double outer) {
    const double reach = diag ? 3000.0 : 2000.0;
    const double xl = end < 0 ? -900.0 : -reach, xr = end > 0 ? 900.0 : reach;
    if (diag) {
        return straightened({{xl, outer}, {xr, outer}, {xr, 1000.0}, {std::min(xr, 2300.0), 2700.0}, {std::max(xl, -2300.0), 2700.0}, {xl, 1000.0}});
    }
    return straightened({{xl, outer}, {xr, outer}, {xr, 1400.0}, {std::min(xr, 900.0), 2000.0}, {std::max(xl, -900.0), 2000.0}, {xl, 1400.0}});
}

std::map<int, brep::Body> gussets;
const brep::Body& gusset(bool diag, int end, bool top) {
    const int key = (diag ? 1 : 0) + 2 * (end + 1) + 6 * (top ? 1 : 0);
    auto it = gussets.find(key);
    if (it != gussets.end()) return it->second;
    std::vector<Vec2> p = gussetOutline(diag, end, top ? -kHalfH : -(kHalfH + 150.0));
    if (top) {
        for (Vec2& q : p) q.y = -q.y;
    }
    double x0 = 1e9, x1 = -1e9, z0 = 1e9, z1 = -1e9;
    for (const Vec2& q : p) {
        x0 = std::min(x0, q.x), x1 = std::max(x1, q.x), z0 = std::min(z0, q.y), z1 = std::max(z1, q.y);
    }
    // A plate cut to its outline.
    const brep::Body plate = brep::makeBox({x1 - x0 + 200.0, kGussetT, z1 - z0 + 200.0}, {0.5 * (x0 + x1), 0.0, 0.5 * (z0 + z1)});
    const brep::Body cut = step("gusset plate", "cut to shape", plate, [&](const brep::Body& b) { return b & alongY(p, -20.0, 20.0); });
    return gussets.emplace(key, cut).first->second;
}

void makeTrussKits() {
    kNodeBolt = boltKit(kGussetT + kWeb);
    kAngleBolt = boltKit(15.0 + kGussetT + kWeb);
    kWebBolt = boltKit(50.0);
    brep::Body c = brep::makeBox({kPanel, 2.0 * kHalfW, 2.0 * kHalfH}, {0.5 * kPanel, 0.0, 0.0});
    c = step("chord", "hollow it out", c, [](const brep::Body& x) {
        return x - brep::makeBox({kPanel + 2.0, 2.0 * (kHalfW - kWeb), 2.0 * (kHalfH - kWeb)}, {0.5 * kPanel, 0.0, 0.0});
    });
    c = step("chord", "hand holes", c, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double hx : {3000.0, 9000.0}) y = y - brep::makeCylinder(220.0, 200.0).translated({hx, 0.0, -kHalfH - 50.0});
        return y;
    });
    chordT = c;
    verticalT = brep::makeBox({800.0, 2.0 * kHalfW, kVertical}, {0.0, 0.0, 0.5 * kVertical}) -
                brep::makeBox({800.0 - 64.0, 2.0 * (kHalfW - kWeb), kVertical + 2.0}, {0.0, 0.0, 0.5 * kVertical});
    diagonalT = brep::makeBox({kDiagonal, 2.0 * kHalfW, 900.0}, {0.5 * kDiagonal, 0.0, 0.0}) -
                brep::makeBox({kDiagonal + 2.0, 2.0 * (kHalfW - kWeb), 900.0 - 64.0}, {0.5 * kDiagonal, 0.0, 0.0});
    // A U-rib, 300 wide at the plate, 280 deep, 8 thick.
    ribT = alongX({{-150.0, 0.0}, {-90.0, -280.0}, {90.0, -280.0}, {150.0, 0.0}, {142.0, 0.0}, {84.0, -272.0}, {-84.0, -272.0}, {-142.0, 0.0}}, 0.0, kPanel);
}

// A node of one truss: two gusset plates, the bolts through them into the
// chords on both sides, the vertical and the diagonals.
void node(const std::string& n, double yc, int k, bool top) {
    const double x0 = nodeX(k), z0 = top ? kZt : kZb, in = top ? -1.0 : 1.0;
    const bool diag = top ? (k % 2 == 1) : (k % 2 == 0);
    const int end = k == 0 ? -1 : (k == kPanels ? 1 : 0);
    const brep::Body& plate = gusset(diag, end, top);
    std::vector<Vec3> diags;
    if (diag) {
        const double zOther = top ? kZb : kZt;
        if (k > 0) diags.push_back((Vec3{nodeX(k - 1) - x0, 0.0, zOther - z0}).normalized());
        if (k < kPanels) diags.push_back((Vec3{nodeX(k + 1) - x0, 0.0, zOther - z0}).normalized());
    }
    for (const double f : {-1.0, 1.0}) {
        add(n + " gusset plate", plate.translated({x0, yc + f * (kHalfW + 0.5 * kGussetT), z0}), kTruss);
        const double ySurface = yc + f * (kHalfW + kGussetT);
        const Vec3 out{0.0, f, 0.0};
        const auto at = [&](double dx, double dz) { boltAt(n + " node bolt", kNodeBolt, {x0 + dx, ySurface, z0 + dz}, out); };
        for (const double s : {-1.0, 1.0}) {
            if ((s < 0.0 && k == 0) || (s > 0.0 && k == kPanels)) continue;
            for (int c = 0; c < 5; ++c) {
                for (const double dz : {-450.0, -150.0, 150.0, 450.0}) at(s * (400.0 + 150.0 * c), dz);
            }
        }
        for (const double dx : {-270.0, -90.0, 90.0, 270.0}) {
            for (int r = 0; r < 3; ++r) at(dx, in * (1150.0 + 200.0 * r));
        }
        for (const Vec3& d : diags) {
            const Vec3 p{-d.z, 0.0, d.x};
            for (const double t : {1700.0, 1900.0, 2100.0}) {
                for (const double c : {-300.0, -100.0, 100.0, 300.0}) at(d.x * t + p.x * c, d.z * t + p.z * c);
            }
        }
    }
}

void truss(double yc) {
    const std::string n = std::string(side(yc)) + " truss";
    std::printf("%s\n", n.c_str());
    for (int k = 0; k < kPanels; ++k) {
        for (const double z : {kZb, kZt}) add(n + " chord", chordT.translated({nodeX(k), yc, z}), kTruss);
        const bool up = k % 2 == 0;
        const Vec3 p{nodeX(k), yc, up ? kZb : kZt}, q{nodeX(k + 1), yc, up ? kZt : kZb};
        const Vec3 d = (q - p).normalized();
        add(n + " diagonal", diagonalT.transformed(basis(d, kY, cross(d, kY), p + d * 1500.0)), kTruss);
    }
    for (int k = 0; k <= kPanels; ++k) {
        add(n + " vertical", verticalT.translated({nodeX(k), yc, kZb + kHalfH}), kTruss);
        node(n, yc, k, false);
        node(n, yc, k, true);
    }
}

// ---- cross beams and decks: a cross beam at every node of each deck, its
// web notched for the U-ribs, its ends held by angles bolted through the
// inner gusset plates.

const int kRibs = 47;
double ribY(int j) { return -13800.0 + 600.0 * j; }

brep::Body crossWeb(double depth, bool hero) {
    std::vector<Vec2> p{{-kInner, -depth}, {kInner, -depth}, {kInner, 0.0}};
    for (int j = kRibs - 1; j >= 0; --j) {
        const double y = ribY(j);
        for (const Vec2& q : std::initializer_list<Vec2>{{y + 160.0, 0.0}, {y + 100.0, -300.0}, {y - 100.0, -300.0}, {y - 160.0, 0.0}}) p.push_back(q);
    }
    p.push_back({-kInner, 0.0});
    const brep::Body plate = brep::makeBox({20.0, 2.0 * kInner + 200.0, depth + 200.0}, {0.0, 0.0, -0.5 * depth});
    const auto notch = [&](const brep::Body& x) { return x & alongX(p, -15.0, 15.0); };
    return hero ? step("cross beam web", "rib notches", plate, notch) : notch(plate);
}
brep::Body topWebT, lowWebT;

void crossBeam(const std::string& n, int k, double zTop, double depth, const brep::Body& web) {
    const double x = nodeX(k);
    add(n + " web", web.translated({x, 0.0, zTop}), kTruss);
    add(n + " flange", brep::makeBox({600.0, 2.0 * kInner, 30.0}, {x, 0.0, zTop - depth - 15.0}), kTruss);
    for (double y = -12000.0; y < 12001.0; y += 4000.0) {
        for (const double s : {-1.0, 1.0}) add(n + " stiffener", brep::makeBox({140.0, 16.0, depth - 400.0}, {x + s * 80.0, y + 300.0, zTop - 0.5 * depth - 150.0}), kTruss);
    }
    for (const double sy : {-1.0, 1.0}) {
        const std::string t = std::string(side(sy)) + " truss";
        for (const double sx : {-1.0, 1.0}) {
            const std::vector<Vec2> angle{{sx * 10.0, 0.0}, {sx * 160.0, 0.0}, {sx * 160.0, -sy * 15.0}, {sx * 25.0, -sy * 15.0}, {sx * 25.0, -sy * 150.0}, {sx * 10.0, -sy * 150.0}};
            add(t + " cross beam angle", brep::extrude(angle, depth - 100.0).translated({x, sy * kInner, zTop - depth + 50.0}), kTruss);
        }
        for (double z = zTop - depth + 150.0; z < zTop - 90.0; z += 160.0) {
            for (const double sx : {-1.0, 1.0}) boltAt(t + " angle bolt", kAngleBolt, {x + sx * 92.0, sy * (kInner - 15.0), z}, {0.0, -sy, 0.0});
            boltAt(t + " angle bolt", kWebBolt, {x - 25.0, sy * (kInner - 90.0), z}, {-1.0, 0.0, 0.0});
        }
    }
}

void decks() {
    std::printf("decks\n");
    for (int k = 0; k <= kPanels; ++k) {
        crossBeam("road deck cross beam", k, kTopDeck, 1800.0, topWebT);
        crossBeam("rail deck cross beam", k, kLowDeck, 1600.0, lowWebT);
    }
    const std::vector<Vec2> runway{{-100.0, -300.0}, {100.0, -300.0}, {100.0, -280.0}, {6.0, -280.0}, {6.0, -20.0}, {100.0, -20.0},
                                   {100.0, 0.0}, {-100.0, 0.0}, {-100.0, -20.0}, {-6.0, -20.0}, {-6.0, -280.0}, {-100.0, -280.0}};
    for (int k = 0; k < kPanels; ++k) {
        const double x0 = nodeX(k), xm = x0 + 0.5 * kPanel;
        for (int j = 0; j < kRibs; ++j) {
            add("road deck U-rib", ribT.translated({x0, ribY(j), kTopDeck}), kTruss);
            add("rail deck U-rib", ribT.translated({x0, ribY(j), kLowDeck}), kTruss);
        }
        add("road deck plate", brep::makeBox({kPanel, 2.0 * kInner, 16.0}, {xm, 0.0, kTopDeck + 8.0}), kTruss);
        add("road surfacing", brep::makeBox({kPanel, 2.0 * kInner, 60.0}, {xm, 0.0, kTopDeck + 46.0}), kAsphalt);
        add("rail deck plate", brep::makeBox({kPanel, 2.0 * kInner, 16.0}, {xm, 0.0, kLowDeck + 8.0}), kTruss);
        // Runways for the inspection gantries under the rail deck cross beams.
        for (const double y : {-12000.0, 12000.0}) add("gantry runway", alongX(runway, x0, x0 + kPanel).translated({0.0, y, kLowDeck - 1600.0 - 30.0}), kGrey);
    }
}

// ---- the towers and piers

const int kLifts = 20;
const double kLift = 6000.0, kLegZ0 = 8000.0, kLegY = 19500.0;
double legHx(int j) { return 3500.0 - 900.0 * j / (kLifts - 1); }
double legHy(int j) { return 2250.0 - 250.0 * j / (kLifts - 1); }
int liftAt(double z) { return std::clamp(static_cast<int>((z - kLegZ0) / kLift), 0, kLifts - 1); }

std::vector<Vec2> octagon(double hx, double hy, double c) {
    return {{hx - c, -hy}, {hx, -hy + c}, {hx, hy - c}, {hx - c, hy}, {-hx + c, hy}, {-hx, hy - c}, {-hx, -hy + c}, {-hx + c, -hy}};
}

void piles(const std::string& n, double x, const std::vector<double>& xs, const std::vector<double>& ys, double r, double z0, double z1) {
    const brep::Body pile = brep::makeCylinder(r, z1 - z0);
    for (const double px : xs) {
        for (const double py : ys) add(n + " bored pile", pile.translated({x + px, py, z0}), kConcrete * 0.92);
    }
}

void tower(int t) {
    const std::string n = t == 0 ? "west tower" : "east tower";
    std::printf("%s\n", n.c_str());
    const double xt = towerX(t);
    add(n + " pile cap", brep::makeBox({30000.0, 56000.0, 6000.0}, {xt, 0.0, 0.0}), kConcrete);
    piles(n, xt, {-12000.0, -6000.0, 0.0, 6000.0, 12000.0}, {-24000.0, -18000.0, -12000.0, -6000.0, 0.0, 6000.0, 12000.0, 18000.0, 24000.0}, 1250.0, -30000.0, -3000.0);
    for (const double sy : {-1.0, 1.0}) {
        const std::string leg = n + " " + side(sy) + " leg";
        add(leg + " plinth", brep::makeBox({10000.0, 7000.0, 5000.0}, {xt, sy * kLegY, 5500.0}), kConcrete);
        for (int j = 0; j < kLifts; ++j) {
            const std::vector<Vec2> outer = octagon(legHx(j), legHy(j), 500.0), inner = octagon(legHx(j) - 800.0, legHy(j) - 800.0, 250.0);
            brep::Body lift;
            if (t == 0 && sy < 0.0 && j == 0) {
                lift = step("tower lift", "hollow it out", brep::extrude(outer, kLift), [&](const brep::Body& x) {
                    return x - brep::extrude(inner, kLift + 2.0).translated({0.0, 0.0, -1.0});
                });
            } else {
                lift = brep::extrude(outer, kLift, {inner});
            }
            add(leg + " lift", lift.translated({xt, sy * kLegY, kLegZ0 + kLift * j}), kConcrete * (j % 2 == 0 ? 1.0 : 0.97));
        }
        const double top = kLegZ0 + kLift * kLifts;
        add(leg + " cap", brep::extrude(octagon(legHx(kLifts - 1) + 100.0, legHy(kLifts - 1) + 100.0, 550.0), 600.0).translated({xt, sy * kLegY, top}), kConcrete * 0.9);
        add(leg + " aviation light", brep::revolve({{0.0, 0.0}, {220.0, 0.0}, {220.0, 250.0}, {150.0, 450.0}, {0.0, 450.0}}).translated({xt, sy * kLegY, top + 600.0}), kRed);
        for (const double s : {-1.0, 1.0}) add(leg + " lightning rod", rod(35.0, {xt + s * 1500.0, sy * kLegY, top + 600.0}, {xt + s * 1500.0, sy * kLegY, top + 4600.0}), kSteel);
        // The door at the foot, on the inner face.
        add(leg + " door", brep::makeBox({1200.0, 60.0, 2200.0}, {xt, sy * (kLegY - legHy(0) - 30.0), kLegZ0 + 1100.0}), kGrey);
    }
    // Cross beams: under the girder, at mid height, at the top.
    const struct {
        const char* name;
        double z0, z1, width;
    } beams[3] = {{"lower cross beam", 34500.0, 38000.0, 6000.0}, {"middle cross beam", 76000.0, 80000.0, 4600.0}, {"upper cross beam", 122000.0, 126000.0, 4000.0}};
    for (const auto& b : beams) {
        const double inner = kLegY - legHy(liftAt(b.z0));
        add(n + " " + b.name, brep::makeBox({b.width, 2.0 * inner, b.z1 - b.z0}, {xt, 0.0, 0.5 * (b.z0 + b.z1)}), kConcrete * 0.95);
    }
    for (const double sy : {-1.0, 1.0}) add(n + " bearing pedestal", brep::makeBox({1800.0, 1800.0, 870.0}, {xt, sy * kTrussY, 38435.0}), kConcrete * 0.9);
}

void pier(const std::string& n, double x) {
    std::printf("%s\n", n.c_str());
    add(n + " pile cap", brep::makeBox({14000.0, 42000.0, 5000.0}, {x, 0.0, 500.0}), kConcrete);
    piles(n, x, {-4500.0, 0.0, 4500.0}, {-17500.0, -10500.0, -3500.0, 3500.0, 10500.0, 17500.0}, 1000.0, -28000.0, -2000.0);
    for (const double sy : {-1.0, 1.0}) {
        for (int j = 0; j < 4; ++j) add(n + " column lift", brep::extrude(octagon(1750.0, 1500.0, 400.0), 8000.0).translated({x, sy * kTrussY, 3000.0 + 8000.0 * j}), kConcrete * (j % 2 == 0 ? 1.0 : 0.97));
        add(n + " bearing pedestal", brep::makeBox({1800.0, 1800.0, 870.0}, {x, sy * kTrussY, 38435.0}), kConcrete * 0.9);
    }
    add(n + " cap beam", brep::makeBox({5000.0, 38000.0, 3000.0}, {x, 0.0, 36500.0}), kConcrete * 0.95);
}

// ---- bearings and dampers

brep::Body bearingT;
void bearings() {
    std::printf("bearings\n");
    bearingT = brep::revolve({{0.0, 0.0}, {850.0, 0.0}, {850.0, 60.0}, {600.0, 60.0}, {600.0, 250.0}, {500.0, 250.0}, {500.0, 370.0}, {0.0, 370.0}});
    bearingT = step("pot bearing", "anchor bolt holes", bearingT, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 4; ++k) y = y - brep::makeCylinder(32.0, 80.0).translated({780.0 * std::cos(kPi * (0.25 + 0.5 * k)), 780.0 * std::sin(kPi * (0.25 + 0.5 * k)), -10.0});
        return y;
    });
    const brep::Body stud = brep::makeCylinder(28.0, 520.0).translated({0.0, 0.0, -400.0});
    const brep::Body nut = gm::hexNut(28.0, 70.0, 40.0);
    for (const int k : {0, 4, kTowerK[0], kTowerK[1], 44, kPanels}) {
        const double x = nodeX(k), z = 38870.0;
        for (const double sy : {-1.0, 1.0}) {
            const std::string n = std::string(side(sy)) + " pot bearing";
            add(n, bearingT.translated({x, sy * kTrussY, z}), kSteel);
            add(n + " sole plate", brep::makeBox({1600.0, 1100.0, 60.0}, {x, sy * kTrussY, z + 400.0}), kSteel * 0.9);
            for (int a = 0; a < 4; ++a) {
                const Vec3 p{x + 780.0 * std::cos(kPi * (0.25 + 0.5 * a)), sy * kTrussY + 780.0 * std::sin(kPi * (0.25 + 0.5 * a)), z};
                add(n + " anchor stud", stud.translated(p), kBolt);
                add(n + " anchor nut", nut.translated(p + Vec3{0.0, 0.0, 60.0}), kBolt);
            }
        }
    }
    // Viscous dampers between the girder and the towers' lower cross beams.
    const brep::Body pin = brep::makeCylinder(45.0, 260.0).translated({0.0, 0.0, -130.0}).rotated(kX, kPi / 2.0);
    for (int t = 0; t < 2; ++t) {
        const double xt = towerX(t);
        for (const double sx : {-1.0, 1.0}) {
            for (const double sy : {-1.0, 1.0}) {
                const std::string n = std::string(side(sy)) + " damper";
                const double y = sy * 11000.0, z = 38300.0;
                add(n + " tower bracket", brep::makeBox({600.0, 600.0, 600.0}, {xt + sx * 2500.0, y, 38300.0}), kSteel * 0.85);
                add(n + " girder bracket", brep::makeBox({500.0, 600.0, 2400.0}, {xt + sx * 7050.0, y, 39200.0}), kTruss);
                add(n + " cylinder", rod(160.0, {xt + sx * 2950.0, y, z}, {xt + sx * 5600.0, y, z}), kYellow);
                add(n + " piston rod", rod(60.0, {xt + sx * 5600.0, y, z}, {xt + sx * 6650.0, y, z}), kSteel);
                for (const double cx : {2950.0, 6650.0}) {
                    add(n + " clevis", brep::makeBox({300.0, 260.0, 260.0}, {xt + sx * cx, y, z}), kSteel * 0.85);
                    add(n + " pin", pin.translated({xt + sx * cx, y, z}), kBolt);
                }
            }
        }
    }
}

// ---- the stay cables: pin anchorages on the top chords, the sheath, a
// damper at the deck end and a guide pipe where it goes into the tower.

brep::Body earT, socketT, collarT, guideT;
struct OnCable {
    Vec3 at, along, normal;
};
OnCable robotAt[2];
int cableCount = 0;

void cableKits() {
    earT = alongY({{-700.0, 0.0}, {700.0, 0.0}, {300.0, 900.0}, {-300.0, 900.0}}, -40.0, 40.0) - cylinderAlongY(125.0, -50.0, 50.0, 0.0, 650.0);
    const brep::Body s = brep::revolve({{0.0, 0.0}, {200.0, 0.0}, {200.0, 900.0}, {160.0, 1000.0}, {160.0, 1400.0}, {0.0, 1400.0}});
    socketT = step("anchor socket", "strand holes", s, [](const brep::Body& x) {
        brep::Body y = x - brep::makeCylinder(12.0, 260.0).translated({0.0, 0.0, 1150.0});
        for (int k = 0; k < 6; ++k) y = y - brep::makeCylinder(12.0, 260.0).translated({60.0 * std::cos(kPi * k / 3.0), 60.0 * std::sin(kPi * k / 3.0), 1150.0});
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(12.0, 260.0).translated({115.0 * std::cos(kPi * k / 6.0), 115.0 * std::sin(kPi * k / 6.0), 1150.0});
        return y;
    });
    collarT = brep::revolve({{90.0, 0.0}, {170.0, 0.0}, {170.0, 600.0}, {90.0, 600.0}});
    guideT = brep::revolve({{90.0, 0.0}, {165.0, 0.0}, {165.0, 1800.0}, {90.0, 1800.0}});
}

void cable(int t, int k, double sy, double zTower, bool mainSpan, int robot) {
    const double xt = towerX(t), toward = (mainSpan ? 1.0 : -1.0) * (t == 0 ? 1.0 : -1.0);
    const std::string n = std::string(side(sy)) + " cable " + std::to_string(++cableCount);
    const Vec3 base{nodeX(k), sy * kTrussY, kTopDeck};
    const double hx = legHx(liftAt(zTower));
    const Vec3 inside{xt + toward * (hx - 1000.0), sy * kLegY, zTower};
    const Vec3 pin = base + Vec3{0.0, 0.0, 650.0};
    const Vec3 c = (inside - pin).normalized();
    const double xFace = xt + toward * hx;
    const Vec3 face = pin + (inside - pin) * ((xFace - pin.x) / (inside.x - pin.x));
    const Vec3 u = Vec3{c.x, c.y, 0.0}.normalized();
    const Vec3 nrm = cross(kUp, u);
    const Mat4 ear = basis(u, nrm, kUp, base);
    add(n + " ear plate", earT.transformed(ear), kTruss);
    add(n + " pin", cylinderAlongY(110.0, -120.0, 120.0, 0.0, 650.0).transformed(ear), kSteel);
    const Vec3 e = cross(c, nrm);
    for (const double s : {-1.0, 1.0}) add(n + " fork plate", brep::makeBox({560.0, 40.0, 320.0}).transformed(basis(c, nrm, e, pin + c * 250.0 + nrm * (s * 65.0))), kSteel);
    add(n + " anchor socket", socketT.transformed(pointing(pin + c * 500.0, c)), kSteel);
    add(n + " sheath", rod(90.0, pin + c * 1900.0, face), kCable);
    add(n + " damper", collarT.transformed(pointing(pin + c * 3500.0, c)), kBlack);
    add(n + " guide pipe", guideT.transformed(pointing(face - c * 1800.0, c)), kSteel);
    if (robot >= 0) robotAt[robot] = {pin + (face - pin) * (robot == 0 ? 0.35 : 0.45), c, nrm};
}

void cables() {
    std::printf("cables\n");
    cableKits();
    for (int t = 0; t < 2; ++t) {
        const int dir = t == 0 ? 1 : -1;
        for (const double sy : {-1.0, 1.0}) {
            for (int i = 0; i <= 10; ++i) cable(t, kTowerK[t] + dir * (2 + i), sy, 87000.0 + 3000.0 * i, true, (t == 0 && sy > 0.0 && i == 10) ? 0 : -1);
            for (int i = 0; i <= 9; ++i) cable(t, kTowerK[t] - dir * (2 + i), sy, 87000.0 + 3000.0 * i, false, (t == 1 && sy < 0.0 && i == 9) ? 1 : -1);
        }
    }
}

// A robot crawling up a cable: two half shells round it, four wheels
// pressing on it, the upper two driven by gear motors.
void cableRobot(int r) {
    const OnCable& on = robotAt[r];
    const Vec3 c = on.along, nrm = on.normal, w = cross(c, nrm), o = on.at;
    const std::string n = "cable robot " + std::to_string(r + 1);
    const Frame f{o, c, nrm, w};
    for (const double s : {-1.0, 1.0}) {
        add(n + " shell", f.put(brep::makeBox({1200.0, 560.0, 120.0}, {0.0, 0.0, s * 330.0})), kOrange);
        const brep::Body plate = brep::makeBox({1300.0, 20.0, 780.0}) - brep::makeBox({1000.0, 40.0, 520.0});
        add(n + " side plate", f.put(plate.translated({0.0, s * 290.0, 0.0})), kOrange * 0.85);
    }
    const brep::Body wheel = brep::revolve({{25.0, -40.0}, {80.0, -40.0}, {80.0, 40.0}, {25.0, 40.0}}).rotated(kX, kPi / 2.0);
    const brep::Body axle = brep::makeCylinder(25.0, 560.0).translated({0.0, 0.0, -280.0}).rotated(kX, kPi / 2.0);
    for (const double su : {-1.0, 1.0}) {
        for (const double sw : {-1.0, 1.0}) {
            add(n + " wheel", f.put(wheel.translated({su * 400.0, 0.0, sw * 170.0})), kRubber);
            add(n + " axle", f.put(axle.translated({su * 400.0, 0.0, sw * 170.0})), kSteel);
        }
        gearMotor(n + " drive", 0.6, o + c * (su * 400.0) + w * 170.0 + nrm * 300.0, nrm * -1.0, w);
    }
}

// ---- the track: ballast beds with curbs, sleepers every 600, rails with
// baseplates, shoulders and clips.

brep::Body railT, sleeperT, clipT[2];
const std::vector<Vec2> kRailProfile{{-75.0, 0.0}, {75.0, 0.0}, {75.0, 11.0}, {10.0, 30.0}, {8.0, 120.0}, {36.0, 128.0},
                                     {36.0, 172.0}, {-36.0, 172.0}, {-36.0, 128.0}, {-8.0, 120.0}, {-10.0, 30.0}, {-75.0, 11.0}};

void trackKits() {
    railT = step("rail", "rolled profile", brep::makeBox({kPanel, 170.0, 190.0}, {0.5 * kPanel, 0.0, 86.0}),
                 [](const brep::Body& x) { return x & alongX(kRailProfile, -1.0, kPanel + 1.0); });
    brep::Body s = brep::makeBox({280.0, 2600.0, 220.0}, {0.0, 0.0, 110.0});
    s = step("sleeper", "taper", s, [](const brep::Body& x) { return x & alongY({{-150.0, -10.0}, {150.0, -10.0}, {110.0, 230.0}, {-110.0, 230.0}}, -1310.0, 1310.0); });
    s = step("sleeper", "rail seats", s, [](const brep::Body& x) {
        return x - brep::makeBox({400.0, 360.0, 20.0}, {0.0, -753.5, 220.0}) - brep::makeBox({400.0, 360.0, 20.0}, {0.0, 753.5, 220.0});
    });
    sleeperT = s;
    // A clip, sprung from its shoulder onto the rail foot.
    std::vector<Vec2> clip{{62.0, 16.0}, {80.0, 16.0}, {98.0, 44.0}, {126.0, 56.0}, {126.0, 70.0}, {92.0, 70.0}, {74.0, 30.0}, {62.0, 30.0}};
    clipT[1] = alongX(clip, -30.0, 30.0);
    for (Vec2& p : clip) p.x = -p.x;
    clipT[0] = alongX(clip, -30.0, 30.0);
}

void track() {
    std::printf("track\n");
    trackKits();
    for (const double yt : kTrackY) {
        const std::string n = std::string(side(yt)) + " track";
        for (int k = 0; k < kPanels; ++k) {
            const double x0 = nodeX(k);
            add(n + " ballast bed", alongX({{-1900.0, 0.0}, {1900.0, 0.0}, {1500.0, 350.0}, {-1500.0, 350.0}}, x0, x0 + kPanel).translated({0.0, yt, kLowDeck + 16.0}), kStone);
            for (const double s : {-1.0, 1.0}) {
                add(n + " ballast curb", brep::makeBox({kPanel, 20.0, 450.0}, {x0 + 0.5 * kPanel, yt + s * 1920.0, kLowDeck + 16.0 + 225.0}), kGrey);
                add(n + " rail", railT.translated({x0, yt + s * 753.5, kRailTop - 172.0}), kSteel);
            }
        }
        for (int i = 0; i < 960; ++i) {
            const double x = kX0 + 300.0 + 600.0 * i;
            add(n + " sleeper", sleeperT.translated({x, yt, kBallast}), kSleeper);
            for (const double s : {-1.0, 1.0}) {
                const double yr = yt + s * 753.5, zf = kRailTop - 172.0;
                add(n + " baseplate", brep::makeBox({200.0, 360.0, 24.0}, {x, yr, zf - 12.0}), kBlack);
                for (const double o : {-1.0, 1.0}) {
                    add(n + " shoulder", brep::makeBox({120.0, 30.0, 60.0}, {x, yr + o * 140.0, zf + 30.0}), kGrey);
                    add(n + " clip", clipT[o > 0.0 ? 1 : 0].translated({x, yr, zf}), kYellow * 0.8);
                }
            }
        }
    }
}

// ---- the overhead line: drop posts from the road deck cross beams every
// 24 m, cantilevers with insulators, messenger and contact wires, droppers.

void catenary() {
    std::printf("overhead line\n");
    const double zContact = kRailTop + 5300.0, zMessenger = zContact + 1400.0, zFlange = kTopDeck - 1800.0 - 30.0;
    const brep::Body insulator = brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {45.0, 20.0}, {90.0, 30.0}, {90.0, 40.0}, {45.0, 55.0}, {45.0, 75.0}, {90.0, 85.0},
                                                {90.0, 95.0}, {45.0, 110.0}, {45.0, 130.0}, {90.0, 140.0}, {90.0, 150.0}, {45.0, 165.0}, {45.0, 185.0}, {0.0, 185.0}});
    for (const double yt : kTrackY) {
        const std::string n = std::string(side(yt)) + " overhead line";
        const double out = yt > 0.0 ? 1.0 : -1.0, yp = yt + out * 2300.0;
        std::vector<Vec3> contact, messenger;
        for (int k = 1; k < kPanels; k += 2) {
            const double x = nodeX(k), zig = ((k / 2) % 2 == 0 ? 200.0 : -200.0);
            add(n + " post base", brep::makeBox({400.0, 400.0, 30.0}, {x, yp, zFlange - 15.0}), kSteel);
            add(n + " drop post", rod(90.0, {x, yp, zFlange - 30.0}, {x, yp, zMessenger - 900.0}), kSteel);
            const Vec3 top{x, yt + zig, zMessenger + 130.0}, low{x, yt + zig - out * 500.0, zContact + 230.0};
            add(n + " cantilever", rod(30.0, {x, yp, top.z}, top), kSteel);
            add(n + " registration tube", rod(25.0, {x, yp, low.z}, low), kSteel);
            for (const double z : {top.z, low.z}) add(n + " insulator", insulator.transformed(pointing({x, yp - out * 120.0, z}, {0.0, -out, 0.0})), kPorcelain);
            add(n + " messenger support", rod(12.0, top, {x, yt + zig, zMessenger}), kSteel);
            add(n + " steady arm", rod(12.0, low, {x + 700.0, yt + zig, zContact}), kSteel);
            contact.push_back({x, yt + zig, zContact});
            messenger.push_back({x, yt + zig, zMessenger});
        }
        for (std::size_t i = 0; i + 1 < contact.size(); ++i) {
            add(n + " contact wire", rod(7.0, contact[i], contact[i + 1]), kWire);
            add(n + " messenger wire", rod(10.0, messenger[i], messenger[i + 1]), kWire);
            for (const double f : {0.25, 0.5, 0.75}) {
                const Vec3 a = contact[i] + (contact[i + 1] - contact[i]) * f;
                add(n + " dropper", rod(4.0, a, a + Vec3{0.0, 0.0, zMessenger - zContact}), kWire);
            }
        }
    }
}

// ---- the road: median and edge barriers, markings, lamps.

void road() {
    std::printf("road\n");
    const std::vector<Vec2> jersey{{-300.0, 0.0}, {300.0, 0.0}, {290.0, 75.0}, {100.0, 330.0}, {75.0, 810.0}, {-75.0, 810.0}, {-100.0, 330.0}, {-290.0, 75.0}};
    const std::vector<Vec2> wbeam{{0.0, 0.0}, {85.0, 80.0}, {0.0, 155.0}, {85.0, 230.0}, {0.0, 310.0}, {-3.0, 310.0}, {82.0, 230.0}, {-3.0, 155.0}, {82.0, 80.0}, {-3.0, 0.0}};
    for (int k = 0; k < kPanels; ++k) {
        const double x0 = nodeX(k), xm = x0 + 0.5 * kPanel;
        add("median barrier", alongX(jersey, x0 + 10.0, x0 + kPanel - 10.0).translated({0.0, 0.0, kRoad}), kConcrete);
        for (const double sy : {-1.0, 1.0}) {
            const std::string n = std::string(side(sy)) + " edge barrier";
            for (int p = 0; p < 6; ++p) {
                const double x = x0 + 1000.0 + 2000.0 * p;
                add(n + " post", brep::makeBox({150.0, 100.0, 750.0}, {x, sy * 14100.0, kRoad + 375.0}), kSteel);
                add(n + " spacer", brep::makeBox({150.0, 150.0, 300.0}, {x, sy * 13975.0, kRoad + 550.0}), kSteel);
            }
            std::vector<Vec2> w = wbeam;
            if (sy > 0.0) {
                for (Vec2& p : w) p.x = -p.x;
            }
            add(n + " W-beam", alongX(w, x0 + 5.0, x0 + kPanel - 5.0).translated({0.0, sy * 13900.0, kRoad + 400.0}), kSteel * 1.08);
            for (const double y : {900.0, 11400.0}) add("edge line", brep::makeBox({kPanel - 20.0, 150.0, 5.0}, {xm, sy * y, kRoad + 2.5}), kMark);
            for (const double y : {4400.0, 7900.0}) add("lane line", brep::makeBox({6000.0, 150.0, 5.0}, {xm, sy * y, kRoad + 2.5}), kMark);
        }
    }
    for (int i = 0; i < 12; ++i) {
        const double x = nodeX(2 + 4 * i);
        for (const double sy : {-1.0, 1.0}) {
            const std::string n = std::string(side(sy)) + " lamp";
            const double y = sy * 14250.0, top = kRoad + 10000.0;
            add(n + " base plate", brep::makeBox({350.0, 350.0, 20.0}, {x, y, kRoad + 10.0}), kSteel);
            add(n + " pole", brep::makeCone(120.0, 70.0, 10000.0).translated({x, y, kRoad + 20.0}), kSteel);
            add(n + " arm", rod(50.0, {x, y, top}, {x, y - sy * 2500.0, top + 300.0}), kSteel);
            add(n + " lantern", brep::makeBox({700.0, 320.0, 150.0}, {x, y - sy * 2650.0, top + 240.0}), kLamp);
        }
    }
}

// ---- walkways each side of the tracks

void walkways() {
    std::printf("walkways\n");
    for (const double sy : {-1.0, 1.0}) {
        const std::string n = std::string(side(sy)) + " inner walkway";
        const double y0 = sy > 0.0 ? 6000.0 : -7200.0, top = kLowDeck + 16.0 + 300.0;
        for (double x = kX0; x < -kX0 - 1.0; x += 3000.0) {
            grating(n, kWorld, x + 5.0, x + 2995.0, y0, y0 + 1200.0, top);
            add(n + " bracket", brep::makeBox({100.0, 1200.0, 270.0}, {x + 1500.0, y0 + 600.0, top - 165.0}), kGrey);
        }
        railing(n, {kX0 + 200.0, sy * 6050.0, top}, {-kX0 - 200.0, sy * 6050.0, top}, 3000.0);
    }
}

// ---- the train: eight cars on the south track, going east.

double carX(int c) { return 140000.0 - 12500.0 - 25000.0 * c; }
brep::Body wheelT, discT, noseT, bodyT, springT;

void trainKits() {
    brep::Body w = brep::revolve({{0.0, -40.0}, {230.0, -40.0}, {230.0, 0.0}, {380.0, 0.0}, {380.0, -60.0}, {490.0, -60.0}, {490.0, -35.0},
                                  {460.0, -20.0}, {455.0, 75.0}, {380.0, 75.0}, {380.0, 40.0}, {230.0, 40.0}, {230.0, 110.0}, {0.0, 110.0}});
    w = step("train wheel", "axle bore", w, [](const brep::Body& x) { return x - brep::makeCylinder(85.0, 300.0).translated({0.0, 0.0, -100.0}); });
    w = step("train wheel", "disc bolt holes", w, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 6; ++k) y = y - brep::makeCylinder(18.0, 70.0).translated({300.0 * std::cos(kPi * k / 3.0), 300.0 * std::sin(kPi * k / 3.0), -15.0});
        return y;
    });
    wheelT = w.rotated(kX, -kPi / 2.0);  // its axis along y, the flange towards -y
    discT = revolveY({{160.0, 0.0}, {330.0, 0.0}, {330.0, 45.0}, {160.0, 45.0}});
    springT = brep::revolve({{0.0, 0.0}, {380.0, 0.0}, {380.0, 40.0}, {450.0, 90.0}, {460.0, 160.0}, {420.0, 230.0}, {360.0, 260.0}, {0.0, 260.0}});
    const std::vector<Vec2> section{{-1500.0, 1300.0}, {1500.0, 1300.0}, {1650.0, 1500.0}, {1700.0, 2900.0}, {1600.0, 3500.0}, {1300.0, 3850.0},
                                    {700.0, 4000.0}, {-700.0, 4000.0}, {-1300.0, 3850.0}, {-1600.0, 3500.0}, {-1700.0, 2900.0}, {-1650.0, 1500.0}};
    bodyT = alongX(section, -12250.0, 12250.0);
    noseT = bodyT & alongY({{-12300.0, 1250.0}, {12050.0, 1250.0}, {12250.0, 1600.0}, {11750.0, 2000.0}, {7750.0, 3500.0}, {5250.0, 4050.0}, {-12300.0, 4050.0}}, -1800.0, 1800.0);
}

void bogie(const std::string& n, double bx, double yt, bool motor) {
    const double zA = kRailTop + 460.0, rel = kRailTop;
    for (const double s : {-1.0, 1.0}) {
        add(n + " side frame", brep::makeBox({3200.0, 200.0, 300.0}, {bx, yt + s * 1000.0, rel + 950.0}), kGrey * 0.7);
        add(n + " transom", brep::makeBox({220.0, 1800.0, 260.0}, {bx + s * 350.0, yt, rel + 950.0}), kGrey * 0.7);
        add(n + " air spring", springT.translated({bx, yt + s * 1000.0, rel + 1100.0}), kRubber);
        add(n + " vertical damper", rod(45.0, {bx + s * 600.0, yt + s * 1180.0, rel + 650.0}, {bx + s * 600.0, yt + s * 1180.0, rel + 1250.0}), kBlack);
    }
    for (const double sa : {-1.0, 1.0}) {
        const double ax = bx + sa * 1250.0;
        add(n + " axle", cylinderAlongY(85.0, yt - 890.0, yt + 890.0, ax, zA), kSteel);
        for (const double s : {-1.0, 1.0}) {
            add(n + " wheel", (s > 0.0 ? wheelT : wheelT.rotated(kUp, kPi)).translated({ax, yt + s * 733.5, zA}), kSteel);
            add(n + " brake disc", (s > 0.0 ? discT : discT.rotated(kUp, kPi)).translated({ax, yt + s * 300.0, zA}), kSteel * 0.8);
            add(n + " axle box", cylinderAlongY(130.0, s > 0.0 ? yt + 890.0 : yt - 1110.0, s > 0.0 ? yt + 1110.0 : yt - 890.0, ax, zA), kGrey * 0.6);
            add(n + " primary spring", brep::makeCylinder(100.0, 210.0).translated({ax, yt + s * 1000.0, zA + 130.0}), kBlack);
        }
        if (motor) {
            add(n + " gearbox", brep::makeBox({800.0, 120.0, 300.0}, {ax - sa * 400.0, yt + 460.0, zA}), kGrey * 0.6);
            gearMotor(n + " traction drive", 0.8, {ax - sa * 800.0, yt + 400.0, zA}, kY, kUp);
        }
    }
}

void train() {
    std::printf("train\n");
    trainKits();
    const double yt = kTrackY[0], rel = kRailTop;
    for (int c = 0; c < 8; ++c) {
        const std::string n = "train car " + std::to_string(c + 1);
        const double cx = carX(c);
        const bool head = c == 0, tail = c == 7, motor = c == 1 || c == 2 || c == 5 || c == 6;
        const brep::Body b = head ? noseT : (tail ? noseT.rotated(kUp, kPi) : bodyT);
        add(n + " body", b.translated({cx, yt, rel}), kTrain);
        const double front = head ? 5000.0 : 12100.0, back = tail ? -5000.0 : -12100.0;
        for (const double s : {-1.0, 1.0}) {
            add(n + " stripe", brep::makeBox({front - back, 30.0, 200.0}, {cx + 0.5 * (front + back), yt + s * 1695.0, rel + 2000.0}), kStripe);
            for (double x = -8100.0; x < 8101.0; x += 1800.0) {
                if (x > front - 800.0 || x < back + 800.0) continue;
                add(n + " window", brep::makeBox({1300.0, 30.0, 650.0}, {cx + x, yt + s * 1700.0, rel + 2700.0}), kGlass);
            }
            for (const double x : {head ? 4000.0 : 10500.0, tail ? -4000.0 : -10500.0}) add(n + " door", brep::makeBox({1000.0, 30.0, 1900.0}, {cx + x, yt + s * 1700.0, rel + 2300.0}), kGrey * 1.3);
        }
        for (const double x : {-4000.0, 0.0, 4000.0}) add(n + " underfloor box", brep::makeBox({3000.0, 2400.0, 550.0}, {cx + x, yt, rel + 1025.0}), kGrey * 0.55);
        for (const double x : {-5500.0, 2500.0}) {
            if ((head && x > 0.0) || (tail && x < 0.0)) continue;
            add(n + " roof box", brep::makeBox({2600.0, 1500.0, 350.0}, {cx + x, yt, rel + 4170.0}), kGrey * 1.2);
        }
        for (const double s : {-1.0, 1.0}) bogie(n + (s > 0.0 ? " front bogie" : " rear bogie"), cx + s * 8750.0, yt, motor);
        if (c == 2 || c == 5) {
            // The pantograph up against the contact wire.
            const double px = cx - 4000.0;
            add(n + " pantograph base", brep::makeBox({1600.0, 1200.0, 150.0}, {px, yt, rel + 4075.0}), kGrey);
            const Vec3 pivot{px - 800.0, yt, rel + 4150.0}, knee{px + 700.0, yt, rel + 4750.0};
            add(n + " pantograph lower arm", rod(45.0, pivot, knee), kGrey * 1.2);
            for (const double s : {-1.0, 1.0}) add(n + " pantograph upper arm", rod(30.0, knee, {px, yt + s * 250.0, rel + 5230.0}), kGrey * 1.2);
            add(n + " pantograph head", brep::makeBox({120.0, 1900.0, 40.0}, {px, yt, rel + 5240.0}), kGrey);
            for (const double s : {-1.0, 1.0}) add(n + " contact strip", brep::makeBox({50.0, 1300.0, 30.0}, {px + s * 40.0, yt, rel + 5275.0}), kBlack);
        }
        if (c < 7) add(n + " gangway", brep::makeBox({500.0, 2800.0, 2500.0}, {cx - 12500.0, yt, rel + 2600.0}), kBlack);
    }
}

// ---- road traffic

void vehicle(const std::string& n, int kind, const Vec3& at, double heading, const Vec3& paint) {
    const Mat4 m = T(at) * R(kUp, heading);
    const auto put = [&](const std::string& part, const brep::Body& b, const Vec3& c) { add(n + " " + part, b.transformed(m), c); };
    const brep::Body tyre = revolveY({{200.0, -100.0}, {330.0, -100.0}, {330.0, 100.0}, {200.0, 100.0}});
    const brep::Body hub = revolveY({{0.0, -90.0}, {200.0, -90.0}, {200.0, 90.0}, {0.0, 90.0}});
    const auto wheel = [&](double x, double y, double r) {
        put("tyre", tyre.scaled(r / 330.0).translated({x, y, r}), kRubber);
        put("wheel hub", hub.scaled(r / 330.0).translated({x, y, r}), kSteel);
    };
    if (kind == 0) {
        put("body", alongY({{-2350.0, 300.0}, {2350.0, 300.0}, {2350.0, 750.0}, {1300.0, 900.0}, {700.0, 1420.0}, {-900.0, 1440.0}, {-2050.0, 950.0}, {-2350.0, 900.0}}, -925.0, 925.0), paint);
        put("windows", alongY({{-1850.0, 980.0}, {1150.0, 930.0}, {650.0, 1360.0}, {-850.0, 1380.0}}, -935.0, 935.0), kGlass);
        for (const double x : {-1400.0, 1400.0}) {
            for (const double y : {-820.0, 820.0}) wheel(x, y, 330.0);
        }
        for (const double y : {-650.0, 650.0}) {
            put("head lamp", brep::makeBox({30.0, 300.0, 120.0}, {2360.0, y, 650.0}), kLamp);
            put("tail lamp", brep::makeBox({30.0, 300.0, 120.0}, {-2360.0, y, 800.0}), kRed);
        }
    } else if (kind == 1) {
        put("cab", brep::makeBox({2300.0, 2450.0, 2700.0}, {4500.0, 0.0, 2050.0}), paint);
        put("windscreen", brep::makeBox({30.0, 2200.0, 900.0}, {5660.0, 0.0, 2700.0}), kGlass);
        put("cargo box", brep::makeBox({9000.0, 2550.0, 2900.0}, {-1400.0, 0.0, 2550.0}), kPaints[5]);
        put("chassis", brep::makeBox({11500.0, 1000.0, 300.0}, {0.0, 0.0, 850.0}), kBlack);
        for (const double x : {4500.0, -3200.0, -4600.0}) {
            for (const double y : {-1050.0, 1050.0}) wheel(x, y, 520.0);
        }
    } else {
        put("body", brep::makeBox({12000.0, 2550.0, 2900.0}, {0.0, 0.0, 1850.0}), paint);
        put("window band", brep::makeBox({11200.0, 2570.0, 1000.0}, {200.0, 0.0, 2400.0}), kGlass);
        put("windscreen", brep::makeBox({30.0, 2300.0, 1500.0}, {6010.0, 0.0, 2200.0}), kGlass);
        for (const double x : {3800.0, -3600.0}) {
            for (const double y : {-1050.0, 1050.0}) wheel(x, y, 500.0);
        }
    }
}

void traffic() {
    std::printf("traffic\n");
    int count = 0;
    for (const double y : {-9650.0, -6150.0, -2650.0, 2650.0, 6150.0, 9650.0}) {
        const double heading = y < 0.0 ? 0.0 : 180.0;
        for (int i = 0; i < 5; ++i) {
            const double r = rnd();
            const int kind = r < 0.6 ? 0 : (r < 0.85 ? 1 : 2);
            const double x = -250000.0 + 110000.0 * i + rnd() * 50000.0;
            vehicle(std::string(kind == 0 ? "car " : (kind == 1 ? "truck " : "bus ")) + std::to_string(++count), kind, {x, y, kRoad}, heading,
                    kPaints[static_cast<int>(rnd() * 9.0) % 9]);
        }
    }
}

// ---- inspection gantries under the girder

void gantry(const std::string& n, double xg) {
    std::printf("%s\n", n.c_str());
    const double zRunway = kLowDeck - 1600.0 - 30.0 - 300.0;  // the runway's underside
    const double zw = zRunway + 20.0 + 100.0;
    const brep::Body wheel = revolveY({{30.0, -25.0}, {100.0, -25.0}, {100.0, 25.0}, {30.0, 25.0}});
    for (const double sy : {-1.0, 1.0}) {
        const double yr = sy * 12000.0;
        for (const double s : {-1.0, 1.0}) add(n + " trolley plate", brep::makeBox({1600.0, 20.0, 450.0}, {xg, yr + s * 120.0, zw - 60.0}), kYellow);
        add(n + " trolley bar", brep::makeBox({1600.0, 260.0, 80.0}, {xg, yr, zRunway - 200.0}), kYellow);
        for (const double sx : {-1.0, 1.0}) {
            for (const double s : {-1.0, 1.0}) add(n + " wheel", wheel.translated({xg + sx * 500.0, yr + s * 55.0, zw}), kSteel);
            add(n + " axle", cylinderAlongY(25.0, yr - 130.0, yr + 130.0, xg + sx * 500.0, zw), kSteel);
            gearMotor(n + " travel drive", 0.5, {xg + sx * 500.0, yr + sy * 135.0, zw}, {0.0, -sy, 0.0}, kUp);
            add(n + " hanger", rod(60.0, {xg + sx * 700.0, yr, zRunway - 240.0}, {xg + sx * 700.0, yr, 37900.0}), kYellow);
        }
    }
    for (const double sx : {-1.0, 1.0}) {
        add(n + " top chord", brep::makeBox({300.0, 28000.0, 300.0}, {xg + sx * 900.0, 0.0, 37750.0}), kYellow);
        add(n + " bottom chord", brep::makeBox({300.0, 28000.0, 300.0}, {xg + sx * 900.0, 0.0, 36450.0}), kYellow);
        for (double y = -14000.0; y < 14001.0; y += 2000.0) {
            add(n + " post", rod(50.0, {xg + sx * 900.0, y, 36600.0}, {xg + sx * 900.0, y, 37600.0}), kYellow);
            if (y < 13999.0) add(n + " brace", rod(35.0, {xg + sx * 900.0, y, 36600.0}, {xg + sx * 900.0, y + 2000.0, 37600.0}), kYellow);
        }
        railing(n, {xg + sx * 800.0, -13900.0, 36650.0}, {xg + sx * 800.0, 13900.0, 36650.0}, 2000.0);
    }
    const Frame f{{xg, 0.0, 0.0}, {0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}};
    for (double y = -14000.0; y < 13999.0; y += 2000.0) grating(n + " walkway", f, y + 5.0, y + 1995.0, -750.0, 750.0, 36650.0);
}

// ---- rack-and-pinion hoists up the north legs

brep::Body rackT, pinionT;
void hoist(int t, double zCage) {
    const std::string n = std::string(t == 0 ? "west" : "east") + " tower hoist";
    std::printf("%s\n", n.c_str());
    if (rackT.faces.empty()) {
        const double p = 1508.0 / 60.0;
        std::vector<Vec2> teeth{{-60.0, -1.0}, {0.0, -1.0}};
        for (int i = 0; i < 60; ++i) {
            const double z0 = p * i;
            for (const Vec2& q : std::initializer_list<Vec2>{{0.0, z0 + 0.15 * p}, {18.0, z0 + 0.35 * p}, {18.0, z0 + 0.65 * p}, {0.0, z0 + 0.85 * p}}) teeth.push_back(q);
        }
        teeth.push_back({0.0, 1509.0});
        teeth.push_back({-60.0, 1509.0});
        rackT = step("rack", "cut teeth", brep::makeBox({50.0, 100.0, 1508.0}, {0.0, -20.0, 754.0}), [&](const brep::Body& x) { return x & alongX(teeth, -30.0, 30.0); });
        pinionT = gm::spurGear("hoist pinion", 15, 8.0, 60.0, 20.0).translated({0.0, 0.0, -30.0}).rotated(kY, kPi / 2.0);
    }
    const double xm = towerX(t), ym = kLegY + 2250.0 + 900.0;
    for (int j = 0; j < 78; ++j) {
        const double z0 = kLegZ0 + 1508.0 * j;
        for (const double sx : {-1.0, 1.0}) {
            for (const double sy : {-1.0, 1.0}) add(n + " mast chord", rod(38.0, {xm + sx * 300.0, ym + sy * 300.0, z0}, {xm + sx * 300.0, ym + sy * 300.0, z0 + 1508.0}), kOrange);
        }
        const Vec3 c[4] = {{xm - 300.0, ym - 300.0, 0.0}, {xm + 300.0, ym - 300.0, 0.0}, {xm + 300.0, ym + 300.0, 0.0}, {xm - 300.0, ym + 300.0, 0.0}};
        for (int i = 0; i < 4; ++i) {
            const Vec3 a = c[i], b = c[(i + 1) % 4];
            add(n + " mast frame", rod(20.0, a + Vec3{0.0, 0.0, z0 + 60.0} + (b - a) * 0.07, b + Vec3{0.0, 0.0, z0 + 60.0} - (b - a) * 0.07), kOrange);
            add(n + " mast lacing", rod(15.0, a + Vec3{0.0, 0.0, z0 + 100.0} + (b - a) * 0.08, b + Vec3{0.0, 0.0, z0 + 1408.0} - (b - a) * 0.08), kOrange);
        }
        add(n + " rack", rackT.translated({xm, ym + 400.0, z0}), kSteel);
        if (j % 6 == 3) {
            const double face = kLegY + legHy(liftAt(z0 + 700.0));
            add(n + " wall bracket", brep::makeBox({900.0, 200.0, 300.0}, {xm, face + 100.0, z0 + 700.0}), kOrange * 0.85);
            for (const double sx : {-1.0, 1.0}) add(n + " mast tie", rod(35.0, {xm + sx * 300.0, ym - 338.0, z0 + 700.0}, {xm + sx * 380.0, face + 200.0, z0 + 700.0}), kOrange * 0.85);
        }
    }
    // The cage, its drive frame and the two drives.
    const double y0 = ym + 600.0, y1 = ym + 2100.0;
    add(n + " cage floor", brep::makeBox({3200.0, 1500.0, 100.0}, {xm, 0.5 * (y0 + y1), zCage + 50.0}), kGrey);
    add(n + " cage roof", brep::makeBox({3200.0, 1500.0, 60.0}, {xm, 0.5 * (y0 + y1), zCage + 2570.0}), kGrey);
    for (const double sx : {-1.0, 1.0}) {
        for (const double y : {y0 + 40.0, y1 - 40.0}) add(n + " cage post", brep::makeBox({80.0, 80.0, 2440.0}, {xm + sx * 1560.0, y, zCage + 1320.0}), kOrange);
        add(n + " cage side", brep::makeBox({20.0, 1420.0, 2200.0}, {xm + sx * 1590.0, 0.5 * (y0 + y1), zCage + 1250.0}), kGrey * 1.3);
    }
    add(n + " cage back", brep::makeBox({3120.0, 20.0, 2200.0}, {xm, y1 - 10.0, zCage + 1250.0}), kGrey * 1.3);
    add(n + " cage door", brep::makeBox({1400.0, 30.0, 2100.0}, {xm, y0 + 15.0, zCage + 1200.0}), kGrey * 1.1);
    add(n + " drive plate", brep::makeBox({1200.0, 40.0, 1000.0}, {xm, ym + 660.0, zCage + 3100.0}), kOrange);
    for (const double dz : {2850.0, 3350.0}) {
        add(n + " pinion", pinionT.translated({xm, ym + 470.0, zCage + dz}), kSteel);
        gearMotor(n + " drive", 1.2, {xm + 40.0, ym + 470.0, zCage + dz}, {-1.0, 0.0, 0.0}, kUp);
    }
}

// ---- meshing: bolts with fewer steps round a circle

std::vector<TriMesh> meshAll() {
    std::vector<TriMesh> meshes(items.size());
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> workers;
    const unsigned threads = std::clamp<unsigned>(std::thread::hardware_concurrency(), 1, 8);
    for (unsigned t = 0; t < threads; ++t) {
        workers.emplace_back([&] {
            for (std::size_t i = next++; i < items.size(); i = next++) {
                const std::string& name = items[i].name;
                const bool small = name.find(" bolt") != std::string::npos || name.find("anchor stud") != std::string::npos;
                const std::vector<int> tries = small ? std::vector<int>{24, 30, 36} : std::vector<int>{60, 48, 90};
                for (const int n : tries) {
                    try {
                        meshes[i] = items[i].body.tessellate(n).triangulate();
                        break;
                    } catch (const std::exception& e) {
                        std::printf("  cannot mesh %s at %d: %s\n", name.c_str(), n, e.what());
                    }
                }
            }
        });
    }
    for (std::thread& w : workers) w.join();
    return meshes;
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
    std::string file;
    Vec3 centre;
    double width, azimuth, elevation;
    std::vector<std::string> hide;
};
const double kCage[2] = {60000.0, 95000.0};
const double kGantryX[2] = {78000.0, -210000.0};

std::vector<Look> looks() {
    const std::vector<std::string> inside{"S truss", "S cable", "S inner walkway"};
    return {
        {"bridge_node.png", {nodeX(26), 15650.0, kZb + 900.0}, 8500.0, 70.0, 10.0, {}},
        {"bridge_anchor.png", {nodeX(15), kTrussY, kZt + 1800.0}, 7500.0, 55.0, 22.0, {}},
        {"bridge_deck.png", {nodeX(18), 0.0, kRoad + 2000.0}, 80000.0, -30.0, 18.0, {}},
        {"bridge_rail.png", {30000.0, -2500.0, kRailTop + 3000.0}, 70000.0, -70.0, 10.0, inside},
        {"bridge_bogie.png", {carX(1) - 8750.0, -2500.0, kRailTop + 700.0}, 6500.0, -65.0, 6.0, inside},
        {"bridge_track.png", {-120000.0, -2500.0, kRailTop}, 3600.0, -55.0, 32.0, inside},
        {"bridge_catenary.png", {nodeX(7), -2500.0, 47500.0}, 12000.0, -75.0, 8.0, inside},
        {"bridge_tower.png", {towerX(0), kLegY, 103000.0}, 42000.0, 20.0, 6.0, {}},
        {"bridge_hoist.png", {towerX(0) + 400.0, kLegY + 3400.0, kCage[0] + 2600.0}, 6500.0, 165.0, 10.0, {}},
        {"bridge_bearing.png", {towerX(0) + 3500.0, -13000.0, 38800.0}, 13000.0, -120.0, 8.0, {"S truss", "S inner walkway"}},
        {"bridge_pier.png", {towerX(0), 0.0, -10000.0}, 90000.0, -50.0, 8.0, {}},
        {"bridge_gantry.png", {kGantryX[0], 0.0, 37500.0}, 34000.0, -40.0, -8.0, {}},
        {"bridge_robot.png", robotAt[0].at, 4500.0, 30.0, 15.0, {}},
    };
}

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创公铁两用斜拉桥 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:桩基和承台、桥塔和桥墩、支座、两片主桁、横梁和桥面板、斜拉索、轨道、接触网、公路设施、列车和汽车、检修车、施工电梯", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const std::vector<Look> all = looks();
    const auto shot = [&](int i, const std::string& caption, double seconds) {
        const Look& l = all[i];
        showcase::record(caption, seconds, l.hide.empty() ? painted : without(painted, l.hide));
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:主桁每个节点两块节点板,全桥 %zu 套高强螺栓,每套一个螺栓和一个螺母", boltCount);
    shot(0, text, 7.0);
    std::snprintf(text, sizeof text, "★ 高光:%d 根斜拉索,上弦顶上的耳板、销轴、叉耳和锚具,锚具端面 19 个钢绞线孔", cableCount);
    shot(1, text, 6.5);
    shot(2, "上层公路六车道:正交异性钢桥面、中央混凝土护栏、波形梁护栏、路灯和车辆", 5.5);
    shot(3, "★ 高光:隐去南侧主桁,看下层铁路:双线有砟轨道、接触网和一列八辆编组的动车组", 7.0);
    std::snprintf(text, sizeof text, "动车转向架:构架、轮对、制动盘、轴箱、一系弹簧、空气弹簧,每根动轴一台减速电机;全列 %zu 个车轮", countOf("bogie wheel"));
    shot(4, text, 6.0);
    std::snprintf(text, sizeof text, "轨道:%zu 根轨枕,每根两块垫板、四个挡肩、四个弹条", countOf("track sleeper"));
    shot(5, text, 5.5);
    shot(6, "接触网:每 24 米一根吊柱,腕臂、定位管、绝缘子、承力索、接触线和吊弦", 5.0);
    shot(7, "★ 高光:H 形塔柱,每根 20 个浇筑节段,斜拉索从两侧锚进塔柱", 6.0);
    shot(8, "塔柱外的齿轮齿条施工电梯:78 节标准节,每节一根 60 齿的齿条,吊笼上两台减速电机带动小齿轮", 6.0);
    shot(9, "盆式支座和纵向黏滞阻尼器:主桁落在桥塔下横梁上", 5.0);
    shot(10, "桩基:每座桥塔 45 根直径 2.5 米的钻孔桩,承台上立塔柱(水面不画)", 5.0);
    shot(11, "桥下的检修车:沿着挂在横梁下的轨道行走,每台四台减速电机", 5.0);
    shot(12, "拉索检测机器人:两片半壳抱住拉索,四个轮子压紧,两台减速电机带着它往上爬", 5.0);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体 · %d 台减速电机", items.size(), faces, invalid, motors);
    makeFilm(directory, "bridge", painted, text);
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
        makeTrussKits();
        topWebT = crossWeb(1800.0, true);
        lowWebT = crossWeb(1600.0, false);
        tower(0);
        tower(1);
        pier("west transition pier", nodeX(0));
        pier("west auxiliary pier", nodeX(4));
        pier("east auxiliary pier", nodeX(44));
        pier("east transition pier", nodeX(kPanels));
        ++group;
        bearings();
        ++group;
        truss(-kTrussY);
        ++group;
        truss(kTrussY);
        ++group;
        decks();
        ++group;
        cables();
        ++group;
        track();
        ++group;
        catenary();
        walkways();
        ++group;
        road();
        ++group;
        train();
        ++group;
        traffic();
        ++group;
        gantry("gantry 1", kGantryX[0]);
        gantry("gantry 2", kGantryX[1]);
        ++group;
        hoist(0, kCage[0]);
        hoist(1, kCage[1]);
        ++group;
        cableRobot(0);
        cableRobot(1);
        std::printf("  %zu bolts, %d cables, %zu sleepers, %zu clips, %zu U-ribs, %zu gratings, %d gear motors\n", boltCount, cableCount, countOf("track sleeper"),
                    countOf("track clip"), countOf("U-rib"), gratingCount, motors);

        std::size_t faces = 0;
        int invalid = 0;
        for (const Item& it : items) {
            faces += it.body.faces.size();
            const brep::Report report = it.body.validate();
            if (!report.ok()) {
                ++invalid;
                if (invalid < 30) std::printf("  INVALID %s: %s\n", it.name.c_str(), report.problems.front().c_str());
            }
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %d invalid\n", seconds(), items.size(), faces, invalid);

        if (!picturesOnly) {
            std::vector<brep::Body> bodies;
            for (const Item& it : items) {
                bodies.push_back(it.body);
                bodies.back().name = it.name;
            }
            brep::writeStep(bodies, directory + "/bridge.step");
        }
        const std::vector<TriMesh> meshes = meshAll();
        if (exportForRender(meshes, directory + "/bridge_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/bridge.stl");
        std::printf("[%6.1f s] wrote bridge.step and bridge.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        all = TriMesh{};
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.05 * std::max(box.second.x - box.first.x, 1.9 * (box.second.z - box.first.z));
        const double ground = box.first.z;
        const Shadow shadow = castShadow(painted, ground);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<std::string>& hide = {}) {
            writePng(picture(hide.empty() ? painted : without(painted, hide), azimuth, elevation, 2400, 1350, &centre, width, &shadow),
                     directory + "/" + file);
        };
        view("bridge.png", middle, across, 120.0, 16.0);
        view("bridge_high.png", middle, across, -55.0, 35.0);
        view("bridge_side.png", middle, across, 90.0, 3.0);
        for (const Look& l : looks()) view(l.file, l.centre, l.width, l.azimuth, l.elevation, l.hide);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 40000.0});
            makeAssemblyFilm(directory, "bridge", painted, assemblyOrder(), from, middle, across, 60.0, -170.0, -130.0, 20.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "bridge", painted, ground, 22.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

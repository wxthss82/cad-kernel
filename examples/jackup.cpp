// An original jack-up drilling rig standing on the seabed, every part an
// exact B-Rep solid: three triangular lattice legs whose chords carry rack
// plates (every rack segment a part with its teeth), braces and spudcans;
// the hull with its leg wells; at each chord six jacking units (pinion,
// gearbox, motor and their bolts) in a jackcase; the cantilever with the
// drill floor, a derrick of bolted tubes and gusset plates, crown block,
// travelling block, top drive, drawworks and stands of drill pipe racked
// in the fingerboard; the blowout preventer stack with its studded flanges
// and valves on the conductor down to the seabed; three pedestal cranes with
// lattice booms; the living quarters with the helideck of extruded planks
// and the lifeboats; three triplex mud pumps and mud tanks; the pipe deck;
// a flare boom; railings and gratings.
//
//   cad_jackup <out directory> [--pictures]
//
// Writes jackup.step, jackup.stl, pictures and three films: the making
// (jackup_film.mp4 and its captions), the rig put together, going round it.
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
const Vec3 kHull{0.72, 0.20, 0.15}, kHullDark{0.52, 0.14, 0.11}, kLeg{0.93, 0.72, 0.12}, kLegDark{0.74, 0.56, 0.08}, kWhite{0.88, 0.89, 0.87},
    kSteel{0.62, 0.64, 0.68}, kBlack{0.13, 0.135, 0.15}, kRed{0.78, 0.13, 0.11}, kYellow{0.95, 0.80, 0.12}, kOrange{0.96, 0.45, 0.08},
    kGreen{0.22, 0.42, 0.30}, kGlass{0.30, 0.45, 0.55}, kGrating{0.50, 0.52, 0.55}, kRope{0.22, 0.23, 0.25}, kBlue{0.20, 0.36, 0.62},
    kGrey{0.45, 0.47, 0.50}, kPipe{0.34, 0.30, 0.27}, kCasing{0.58, 0.38, 0.22}, kMark{0.96, 0.96, 0.94}, kLight{0.30, 0.80, 0.35};

// ---- the making, for the film

Making making{{
                  {"leg chord", "桩腿弦管", "一块齿条板拉伸,两边各 12 个齿", kLeg},
                  {"spudcan", "桩靴", "一个回转体", kLeg},
                  {"jacking gearbox", "升降齿轮箱", "一个方块", kBlue},
                  {"hull", "船体", "六边形轮廓拉伸", kHull},
                  {"drill floor", "钻台", "一块钢板", kWhite},
                  {"ram preventer", "闸板防喷器", "一个方块", kRed},
                  {"mud pump frame", "泥浆泵机架", "一个方块", kBlue},
                  {"crane slewing ring", "吊机回转齿圈", "150 个渐开线齿拉伸", kSteel},
                  {"living quarters", "生活楼", "一个方块", kWhite},
              },
              {
                  {"chord tube", "合并弦管"},
                  {"chord sockets", "合并三个弦管座"},
                  {"jetting ports", "钻 12 个冲桩水孔"},
                  {"output boss", "合并输出轴座"},
                  {"motor flange", "合并电机法兰"},
                  {"cover bolt holes", "钻 8 个螺栓孔"},
                  {"leg wells", "开三个桩腿井"},
                  {"skid beams", "合并两条滑移梁"},
                  {"bow rake", "切出艏部斜底"},
                  {"rotary opening", "开转盘孔"},
                  {"mousehole", "开鼠洞"},
                  {"V-door notch", "开 V 形门缺口"},
                  {"setback pads", "合并两块立根台"},
                  {"bonnets", "合并两侧阀盖"},
                  {"operating cylinders", "合并两个液缸"},
                  {"vertical bore", "镗通径"},
                  {"side outlet", "合并侧出口"},
                  {"crankcase cover", "合并曲轴箱盖"},
                  {"crosshead bores", "镗三个十字头孔"},
                  {"pinion shaft bosses", "合并两个小齿轮轴座"},
                  {"bore", "镗内孔"},
                  {"bolt holes", "钻 24 个螺栓孔"},
                  {"hollow it out", "掏空"},
                  {"doors", "开两扇门"},
                  {"roof hatch", "开屋顶舱口"},
              },
              {
                  {"leg chord", ""},
                  {"spudcan", "chord sockets"},
                  {"hull", "leg wells"},
                  {"drill floor", "rotary opening"},
                  {"ram preventer", "bonnets"},
                  {"crane slewing ring", ""},
              }};

// ---- placing: x towards the bow, y to port, z up, the seabed at z = 0.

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
Frame boomFrame(const Vec3& o, double heading, double elevation) {
    const double h = radians(heading), e = radians(elevation);
    const Vec3 u{std::cos(e) * std::cos(h), std::cos(e) * std::sin(h), std::sin(e)};
    const Vec3 v{-std::sin(h), std::cos(h), 0.0};
    return {o, u, v, cross(u, v)};
}
const Frame kWorld{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

// ---- fasteners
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
    for (const double twist : {0.0, 4.0, -4.0, 9.0, -9.0, 15.0}) {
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

// ---- gratings and railings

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
void railing(const std::string& name, const Vec3& a, const Vec3& b, double spacing = 1500.0) {
    const double len = (b - a).length();
    const int bays = std::max(1, static_cast<int>(std::ceil(len / spacing)));
    for (int k = 0; k <= bays; ++k) {
        const Vec3 at = a + (b - a) * (static_cast<double>(k) / bays);
        add(name + " stanchion", rod(20.0, at, at + Vec3{0.0, 0.0, 1060.0}), kYellow);
    }
    add(name + " hand rail", rod(24.0, a + Vec3{0.0, 0.0, 1060.0}, b + Vec3{0.0, 0.0, 1060.0}), kYellow);
    add(name + " knee rail", rod(16.0, a + Vec3{0.0, 0.0, 550.0}, b + Vec3{0.0, 0.0, 550.0}), kYellow);
}

// ---- lattice booms: four chords of tube in pieces bolted at flanges,
// posts, cross members and diagonals, a gusset plate at every chord node
// with six bolts.

struct TrussSpec {
    int bays;
    double bay, hv, hw, rc, rm, rd;
    int splice;
};

void truss(const std::string& name, const Frame& f, const TrussSpec& s, const Vec3& paint) {
    const Fastener flangeBolt = fastener(20.0, 50.0), gussetBolt = fastener(20.0, 25.0);
    for (const double v : {-s.hv, s.hv}) {
        for (const double w : {0.0, s.hw}) {
            for (int a = 0; a < s.bays; a += s.splice) {
                const int b = std::min(a + s.splice, s.bays);
                add(name + " chord", rod(s.rc, f.at(a * s.bay + (a > 0 ? 25.0 : 0.0), v, w), f.at(b * s.bay - (b < s.bays ? 25.0 : 0.0), v, w)), paint);
            }
            for (int a = s.splice; a < s.bays; a += s.splice) {
                const double u = a * s.bay;
                add(name + " chord flange", rod(s.rc + 70.0, f.at(u - 25.0, v, w), f.at(u, v, w)), paint * 0.8);
                add(name + " chord flange", rod(s.rc + 70.0, f.at(u, v, w), f.at(u + 25.0, v, w)), paint * 0.8);
                for (int k = 0; k < 8; ++k) {
                    const double t = 2.0 * kPi * (k + 0.5) / 8.0, r = s.rc + 40.0;
                    bolt(name + " flange bolt", flangeBolt, f.at(u - 25.0, v + r * std::cos(t), w + r * std::sin(t)), f.u * -1.0);
                }
            }
        }
    }
    for (int i = 0; i <= s.bays; ++i) {
        const double u = i * s.bay;
        for (const double v : {-s.hv, s.hv}) add(name + " post", rod(s.rm, f.at(u, v, 0.0), f.at(u, v, s.hw)), paint);
        for (const double w : {0.0, s.hw}) add(name + " cross member", rod(s.rm, f.at(u, -s.hv, w), f.at(u, s.hv, w)), paint);
        for (const double v : {-s.hv, s.hv}) {
            const double side = v > 0.0 ? 1.0 : -1.0, face = v + side * (s.rc + 25.0);
            for (const double w : {0.0, s.hw}) {
                const double in = w > 0.0 ? -1.0 : 1.0;
                add(name + " gusset", f.put(brep::makeBox({500.0, 25.0, 340.0}, {u, v + side * (s.rc + 12.5), w + in * 110.0})), paint * 0.8);
                for (const double du : {-160.0, 0.0, 160.0}) {
                    for (const double dw : {170.0, 260.0}) bolt(name + " gusset bolt", gussetBolt, f.at(u + du, face, w + in * dw), f.v * side);
                }
            }
        }
    }
    for (int i = 0; i < s.bays; ++i) {
        const double u0 = i * s.bay, u1 = u0 + s.bay;
        const bool flip = i % 2 == 1;
        for (const double v : {-s.hv, s.hv}) add(name + " diagonal", rod(s.rd, f.at(u0, v, flip ? s.hw : 0.0), f.at(u1, v, flip ? 0.0 : s.hw)), paint);
        for (const double w : {0.0, s.hw}) add(name + " diagonal", rod(s.rd, f.at(u0, flip ? s.hv : -s.hv, w), f.at(u1, flip ? -s.hv : s.hv, w)), paint);
    }
}

// ---- the legs: each a triangle of three chords 12 m apart, from the top
// of its spudcan (z = 3 m) up past the jackhouse; every chord a tube with a
// rack plate through it, teeth on both edges, in bays of 4.2 m.

const double kDeckZ = 52500.0, kHullBottom = 45000.0;
const Vec2 kLegAt[3] = {{24000.0, 0.0}, {-16000.0, 21000.0}, {-16000.0, -21000.0}};
const double kLegTurn[3] = {0.0, 180.0, 180.0};
const char* kLegName[3] = {"bow leg", "port leg", "starboard leg"};
const double kChordR = 12000.0 / std::sqrt(3.0);
const double kLegBottom = 3000.0, kBay = 4200.0;
const int kBays = 26;
const double kLegTop = kLegBottom + kBays * kBay;
// The rack: 350 mm pitch, its pitch lines 620 mm either side of the chord.
const double kPitch = 350.0, kRackPitchLine = 620.0;
const double kPinionM = kPitch / kPi;  // module of the 7 tooth pinions
const double kPinionAt = kRackPitchLine + 3.5 * kPinionM;
const double kJackLevels[3] = {54100.0, 55500.0, 56900.0};  // rack spaces face the pinions here

// The frame of chord j of leg i: x outwards from the leg's centre, y along
// the tangent, z up.
struct Chord {
    Vec3 c, r, t;
};
Chord chordOf(int leg, int j) {
    const double a = radians(kLegTurn[leg] + 120.0 * j);
    const Vec3 r{std::cos(a), std::sin(a), 0.0}, t{-std::sin(a), std::cos(a), 0.0};
    return {Vec3{kLegAt[leg].x, kLegAt[leg].y, 0.0} + r * kChordR, r, t};
}

brep::Body chordKit;

void makeChordKit() {
    // The rack plate's outline in (tangent, z): teeth of 20 degree flanks
    // on both edges, centred at 175 + 350 k.
    const double root = kRackPitchLine - 1.25 * kPinionM, tip = kRackPitchLine + kPinionM;
    const double half = 0.25 * kPitch, slope = std::tan(radians(20.0));
    const double atRoot = half + 1.25 * kPinionM * slope, atTip = half - kPinionM * slope;
    std::vector<Vec2> plate{{root, 0.0}};
    for (int k = 0; k < 12; ++k) {
        const double c = 0.5 * kPitch + kPitch * k;
        plate.insert(plate.end(), {{root, c - atRoot}, {tip, c - atTip}, {tip, c + atTip}, {root, c + atRoot}});
    }
    plate.push_back({root, kBay});
    plate.push_back({-root, kBay});
    for (int k = 11; k >= 0; --k) {
        const double c = 0.5 * kPitch + kPitch * k;
        plate.insert(plate.end(), {{-root, c + atRoot}, {-tip, c + atTip}, {-tip, c - atTip}, {-root, c - atRoot}});
    }
    plate.push_back({-root, 0.0});
    brep::Body b = alongX(plate, -90.0, 90.0);
    b = step("leg chord", "chord tube", b, [](const brep::Body& x) { return x | brep::makeCylinder(380.0, kBay); });
    chordKit = b;
}

void leg(int i) {
    const std::string n = kLegName[i];
    std::printf("%s\n", n.c_str());
    const Vec3 centre{kLegAt[i].x, kLegAt[i].y, 0.0};
    Chord ch[3];
    for (int j = 0; j < 3; ++j) ch[j] = chordOf(i, j);
    for (int j = 0; j < 3; ++j) {
        const Mat4 m = basis(ch[j].r, ch[j].t, kUp, ch[j].c);
        for (int b = 0; b < kBays; ++b) add(n + " chord", chordKit.transformed(m * T({0.0, 0.0, kLegBottom + kBay * b})), kLeg);
        add(n + " chord cap", brep::makeCylinder(450.0, 60.0).translated(ch[j].c + Vec3{0.0, 0.0, kLegTop}), kLegDark);
    }
    const auto at = [&](int j, double z) { return ch[j % 3].c + Vec3{0.0, 0.0, z}; };
    for (int b = 0; b <= kBays; ++b) {
        const double z0 = kLegBottom + kBay * b + (b == kBays ? -300.0 : 300.0);
        for (int j = 0; j < 3; ++j) {
            add(n + " horizontal brace", rod(180.0, at(j, z0), at(j + 1, z0)), kLeg);
            add(n + " span breaker", rod(130.0, at(j, z0), centre + Vec3{0.0, 0.0, z0}), kLeg);
            if (b < kBays) {
                const double z1 = z0 + kBay;
                const bool flip = b % 2 == 1;
                add(n + " diagonal brace", rod(150.0, at(j, flip ? z1 : z0), at(j + 1, flip ? z0 : z1)), kLeg);
            }
        }
    }
    // An obstruction light on top of the first chord.
    add(n + " obstruction light", brep::revolve({{0.0, 0.0}, {160.0, 0.0}, {160.0, 220.0}, {90.0, 330.0}, {0.0, 330.0}}).translated(at(0, kLegTop + 60.0)), kRed);
}

void spudcans() {
    std::printf("spudcans\n");
    const char* n = "spudcan";
    brep::Body b = brep::revolve({{0.0, -1200.0}, {2500.0, 0.0}, {9000.0, 1000.0}, {9000.0, 2000.0}, {7600.0, 3000.0}, {0.0, 3000.0}});
    b = step(n, "chord sockets", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j < 3; ++j) {
            const double a = radians(120.0 * j);
            y = y | brep::makeCylinder(650.0, 700.0).translated({kChordR * std::cos(a), kChordR * std::sin(a), 2900.0});
        }
        return y;
    });
    b = step(n, "jetting ports", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) {
            const double a = radians(15.0 + 30.0 * k);
            y = y - brep::makeCylinder(120.0, 500.0).translated({4500.0 * std::cos(a), 4500.0 * std::sin(a), 2700.0});
        }
        return y;
    });
    for (int i = 0; i < 3; ++i) add(std::string(kLegName[i]) + " spudcan", b.rotated(kUp, radians(kLegTurn[i])).translated({kLegAt[i].x, kLegAt[i].y, 0.0}), kLegDark);
}

// ---- the hull

const std::vector<Vec2> kHullOutline{{-26000.0, -30000.0}, {12000.0, -30000.0}, {34000.0, -9000.0}, {34000.0, 9000.0}, {12000.0, 30000.0}, {-26000.0, 30000.0}};

std::vector<Vec2> triangle(const Vec2& c, double r, double turn) {
    std::vector<Vec2> t;
    for (int j = 0; j < 3; ++j) {
        const double a = radians(turn + 120.0 * j);
        t.push_back({c.x + r * std::cos(a), c.y + r * std::sin(a)});
    }
    return t;
}

void hull() {
    std::printf("hull\n");
    const char* n = "hull";
    brep::Body b = brep::extrude(kHullOutline, kDeckZ - kHullBottom).translated({0.0, 0.0, kHullBottom});
    b = step(n, "leg wells", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < 3; ++i) y = y - brep::extrude(triangle(kLegAt[i], 9000.0, kLegTurn[i]), 10000.0).translated({0.0, 0.0, kHullBottom - 1000.0});
        return y;
    });
    b = step(n, "skid beams", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y | brep::makeBox({36000.0, 1200.0, 500.0}, {-8000.0, s * 7000.0, kDeckZ + 200.0});
        return y;
    });
    b = step(n, "bow rake", b, [](const brep::Body& x) {
        return x - brep::makeBox({20000.0, 80000.0, 20000.0}, {10000.0, 0.0, -10000.0}).transformed(T({28000.0, 0.0, kHullBottom}) * R(kY, -20.0));
    });
    add(n, b, kHull);

    // Leg well trunks: a plate lining each side of the wells.
    for (int i = 0; i < 3; ++i) {
        const std::vector<Vec2> t = triangle(kLegAt[i], 9000.0, kLegTurn[i]);
        for (int j = 0; j < 3; ++j) {
            const Vec2 p = t[j], q = t[(j + 1) % 3];
            const Vec3 a{p.x, p.y, kHullBottom}, c{q.x, q.y, kHullBottom};
            const Vec3 u = (c - a).normalized();
            const double len = (c - a).length();
            add(std::string(kLegName[i]) + " well lining",
                brep::makeBox({len, 30.0, kDeckZ - kHullBottom}, {0.5 * len, 0.0, 0.5 * (kDeckZ - kHullBottom)}).transformed(basis(u, cross(kUp, u), kUp, a)), kHullDark);
        }
    }
    // Bollards along the sides and the deck railing round the edge, open
    // where the cantilever leaves the stern.
    const brep::Body bollard = brep::revolve({{0.0, 0.0}, {320.0, 0.0}, {320.0, 60.0}, {180.0, 60.0}, {180.0, 520.0}, {240.0, 520.0}, {240.0, 580.0}, {0.0, 580.0}});
    for (const double x : {-20000.0, -8000.0, 4000.0}) {
        for (const double s : {-1.0, 1.0}) {
            for (const double dx : {-350.0, 350.0}) add("bollard", bollard.translated({x + dx, s * 29000.0, kDeckZ}), kBlack);
        }
    }
    const std::vector<std::pair<Vec2, Vec2>> edges{{kHullOutline[0], kHullOutline[1]}, {kHullOutline[1], kHullOutline[2]}, {kHullOutline[2], kHullOutline[3]},
                                                   {kHullOutline[3], kHullOutline[4]}, {kHullOutline[4], kHullOutline[5]}, {kHullOutline[5], {-26000.0, 9800.0}},
                                                   {{-26000.0, -9800.0}, kHullOutline[0]}};
    for (const auto& [p, q] : edges) {
        // Pulled in 250 mm from the edge, towards the middle of the deck.
        const Vec2 d{q.x - p.x, q.y - p.y};
        const double len = std::hypot(d.x, d.y);
        Vec2 in{-d.y / len * 250.0, d.x / len * 250.0};
        const Vec2 mid{0.5 * (p.x + q.x), 0.5 * (p.y + q.y)};
        if (mid.x * in.x + mid.y * in.y > 0.0) in = {-in.x, -in.y};
        railing("deck railing", {p.x + in.x, p.y + in.y, kDeckZ}, {q.x + in.x, q.y + in.y, kDeckZ});
    }
}

// ---- jacking: at each chord a jackcase of plates holding six jacking
// units, three each side of the rack; each unit a 7 tooth pinion on a shaft
// out to its gearbox, the motor behind, bolts.

struct JackKit {
    brep::Body pinion[2], shaft, housing, motor, cowl, terminal;
    Fastener coverBolt, flangeBolt;
};
JackKit jack;

// Unit coordinates: X along the chord's tangent, Y up, Z outwards from the
// leg; the pinion's centre at the origin.
void makeJackKit() {
    for (int side = 0; side < 2; ++side) {
        // The rack lies at -X from a pinion on the +t side, at +X from one
        // on the -t side: a tooth points at it.
        const double angle = side == 0 ? 180.0 : 0.0;
        jack.pinion[side] =
            brep::extrude(gm::gearOutline(7, kPinionM, false), 160.0).translated({0.0, 0.0, -80.0}).rotated(kUp, radians(toothAt(angle, 7, false)));
    }
    jack.shaft = brep::makeCylinder(150.0, 1400.0).translated({0.0, 0.0, -300.0});
    const char* n = "jacking gearbox";
    brep::Body h = brep::makeBox({700.0, 1100.0, 800.0}, {0.0, 0.0, 660.0});
    h = step(n, "output boss", h, [](const brep::Body& x) { return x | brep::makeCylinder(260.0, 140.0).translated({0.0, 0.0, 160.0}); });
    h = step(n, "motor flange", h, [](const brep::Body& x) { return x | brep::makeCylinder(330.0, 140.0).translated({0.0, 0.0, 1030.0}); });
    h = step(n, "cover bolt holes", h, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double hx : {-250.0, 250.0}) {
            for (const double hz : {360.0, 560.0, 760.0, 960.0}) y = y - brep::makeCylinder(14.0, 120.0).rotated(kX, -kPi / 2.0).translated({hx, 470.0, hz});
        }
        return y;
    });
    jack.housing = h;
    std::vector<Vec2> m{{0.0, 1170.0}, {300.0, 1170.0}, {300.0, 1200.0}};
    for (int k = 0; k < 10; ++k) {
        const double a = 1200.0 + 75.0 * k;
        m.insert(m.end(), {{345.0, a + 15.0}, {345.0, a + 45.0}, {300.0, a + 60.0}, {300.0, a + 75.0}});
    }
    m.insert(m.end(), {{260.0, 1980.0}, {0.0, 1980.0}});
    jack.motor = brep::revolve(m);
    jack.cowl = brep::revolve({{0.0, 1990.0}, {320.0, 1990.0}, {320.0, 2150.0}, {200.0, 2240.0}, {0.0, 2240.0}});
    jack.terminal = brep::makeBox({260.0, 240.0, 300.0}, {0.0, 450.0, 1500.0});
    jack.coverBolt = fastener(24.0, 40.0);
    jack.flangeBolt = fastener(20.0, 40.0);
}

int jackUnits = 0;

void jackUnit(const std::string& name, const Mat4& m, int side) {
    add(name + " pinion", jack.pinion[side].transformed(m), kSteel);
    add(name + " pinion shaft", jack.shaft.transformed(m), kSteel);
    add(name + " gearbox", jack.housing.transformed(m), kBlue);
    add(name + " motor", jack.motor.transformed(m), kBlue);
    add(name + " fan cowl", jack.cowl.transformed(m), kGrey);
    add(name + " terminal box", jack.terminal.transformed(m), kGrey);
    for (const double hx : {-250.0, 250.0}) {
        for (const double hz : {360.0, 560.0, 760.0, 960.0}) bolt(name + " cover bolt", jack.coverBolt, {hx, 550.0, hz}, {0.0, 1.0, 0.0}, false, m);
    }
    for (int k = 0; k < 6; ++k) {
        const double a = radians(30.0 + 60.0 * k);
        bolt(name + " flange bolt", jack.flangeBolt, {290.0 * std::cos(a), 290.0 * std::sin(a), 1170.0}, {0.0, 0.0, 1.0}, false, m);
    }
    ++jackUnits;
}

void jackhouse(int i) {
    const std::string n = std::string(kLegName[i]) + " jack";
    std::printf("%s\n", n.c_str());
    for (int j = 0; j < 3; ++j) {
        const Chord ch = chordOf(i, j);
        const Mat4 local = basis(ch.r, ch.t, kUp, ch.c);  // x out, y tangent, z up
        const Frame f{ch.c, ch.r, ch.t, kUp};
        for (int side = 0; side < 2; ++side) {
            const double s = side == 0 ? 1.0 : -1.0;
            for (const double z : kJackLevels) jackUnit(n + "ing unit", basis(ch.t, kUp, ch.r, ch.c + ch.t * (s * kPinionAt) + Vec3{0.0, 0.0, z}), side);
        }
        // The jackcase: inner and outer plates with the shaft holes, two
        // side plates; leg guides above and below.
        const double z0 = kDeckZ, z1 = 57700.0, zm = 0.5 * (z0 + z1);
        for (const double x : {-230.0, 230.0}) {
            brep::Body p = brep::makeBox({60.0, 3400.0, z1 - z0}, {x, 0.0, zm});
            try {
                for (const double s : {-1.0, 1.0}) {
                    for (const double z : kJackLevels) p = p - cylinderAlongX(170.0, x - 50.0, x + 50.0, s * kPinionAt, z);
                }
            } catch (const std::exception& e) {
                std::printf("  jackcase holes left out: %s\n", e.what());
            }
            add(n + "case plate", p.transformed(local), kHullDark);
        }
        for (const double x : {-230.0, 230.0}) {
            for (const double s : {-1.0, 1.0}) add(n + "case post", f.put(brep::makeBox({100.0, 100.0, z1 - z0}, {x, s * 1650.0, zm})), kHullDark);
        }
        for (const double z : {z0 + 300.0, z1 + 150.0}) {
            for (const double s : {-1.0, 1.0}) add(n + " leg guide", f.put(brep::makeBox({120.0, 500.0, 300.0}, {s * 150.0, 0.0, z})), kSteel);
        }
        // A platform over the units, posts down to the deck, a railing.
        const double top = 57900.0;
        grating(n + " platform", f, 450.0, 2400.0, -1750.0, 1750.0, top);
        for (const double y : {-1700.0, 1700.0}) {
            add(n + " platform beam", f.put(brep::makeBox({2000.0, 120.0, 200.0}, {1425.0, y, top - 130.0})), kHullDark);
            add(n + " platform post", rod(80.0, f.at(2350.0, y, kDeckZ), f.at(2350.0, y, top - 230.0)), kHullDark);
        }
        railing(n + " platform railing", f.at(2380.0, -1750.0, top), f.at(2380.0, 1750.0, top), 1200.0);
    }
}

// ---- the cantilever, drill floor and derrick, over the well at kWell

const Vec3 kWell{-40000.0, 0.0, 0.0};
const double kCantTop = 58300.0, kFloor = 64500.0;
const int kDBays = 16;
const double kDBay = 3000.0;
double derrickHalf(int k) { return 6000.0 - 4000.0 * k / kDBays; }
Vec3 corner(int k, double sx, double sy) {
    const double h = derrickHalf(k);
    return {kWell.x + sx * h, kWell.y + sy * h, kFloor + k * kDBay};
}

void cantilever() {
    std::printf("cantilever\n");
    for (const double s : {-1.0, 1.0}) {
        add("cantilever girder",
            alongX({{-600.0, 0.0}, {600.0, 0.0}, {600.0, 60.0}, {25.0, 60.0}, {25.0, 4940.0}, {600.0, 4940.0}, {600.0, 5000.0}, {-600.0, 5000.0}, {-600.0, 4940.0},
                    {-25.0, 4940.0}, {-25.0, 60.0}, {-600.0, 60.0}},
                   -48000.0, -14000.0)
                .translated({0.0, s * 7000.0, 53000.0}),
            kHull);
        for (double x = -46000.0; x < -15000.0; x += 3000.0) add("cantilever girder stiffener", brep::makeBox({30.0, 1100.0, 4880.0}, {x, s * 7000.0, 55500.0}), kHullDark);
    }
    for (const double x : {-47000.0, -44000.0, -36000.0, -33000.0, -30000.0, -27500.0}) add("cantilever cross beam", brep::makeBox({600.0, 12800.0, 1000.0}, {x, 0.0, 57500.0}), kHullDark);
    brep::Body deck = brep::makeBox({20000.0, 15200.0, 300.0}, {-38000.0, 0.0, kCantTop - 150.0});
    try {
        deck = deck - brep::makeCylinder(1300.0, 600.0).translated(kWell + Vec3{0.0, 0.0, kCantTop - 450.0});
    } catch (const std::exception& e) {
        std::printf("  well opening left out: %s\n", e.what());
    }
    add("cantilever deck", deck, kHull);

    // The substructure: four columns, braces, up to the drill floor.
    for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) {
            add("substructure column", brep::makeBox({800.0, 800.0, kFloor - 500.0 - kCantTop}, kWell + Vec3{sx * 7000.0, sy * 7000.0, 0.5 * (kFloor - 500.0 + kCantTop)}), kWhite);
        }
    }
    for (const double sy : {-1.0, 1.0}) {
        add("substructure brace", rod(120.0, kWell + Vec3{-7000.0, sy * 7000.0, kCantTop + 300.0}, kWell + Vec3{7000.0, sy * 7000.0, kFloor - 800.0}), kWhite);
        add("substructure brace", rod(120.0, kWell + Vec3{7000.0, sy * 7000.0, kCantTop + 300.0}, kWell + Vec3{-7000.0, sy * 7000.0, kFloor - 800.0}), kWhite);
    }
    add("substructure brace", rod(120.0, kWell + Vec3{-7000.0, -7000.0, kCantTop + 300.0}, kWell + Vec3{-7000.0, 7000.0, kFloor - 800.0}), kWhite);
    add("substructure brace", rod(120.0, kWell + Vec3{-7000.0, 7000.0, kCantTop + 300.0}, kWell + Vec3{-7000.0, -7000.0, kFloor - 800.0}), kWhite);

    const char* n = "drill floor";
    brep::Body f = brep::makeBox({16000.0, 16000.0, 500.0}, kWell + Vec3{0.0, 0.0, kFloor - 250.0});
    f = step(n, "rotary opening", f, [](const brep::Body& x) { return x - brep::makeCylinder(900.0, 900.0).translated(kWell + Vec3{0.0, 0.0, kFloor - 700.0}); });
    f = step(n, "mousehole", f, [](const brep::Body& x) { return x - brep::makeCylinder(300.0, 900.0).translated(kWell + Vec3{2500.0, 2500.0, kFloor - 700.0}); });
    f = step(n, "V-door notch", f, [](const brep::Body& x) { return x - brep::makeBox({1000.0, 2000.0, 1000.0}, kWell + Vec3{8000.0, 0.0, kFloor - 250.0}); });
    f = step(n, "setback pads", f, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double s : {-1.0, 1.0}) y = y | brep::makeBox({1300.0, 2700.0, 200.0}, kWell + Vec3{2730.0, s * 2300.0, kFloor + 50.0});
        return y;
    });
    add(n, f, kWhite);
    add("rotary table", brep::revolve({{350.0, -500.0}, {880.0, -500.0}, {880.0, 0.0}, {1150.0, 0.0}, {1150.0, 260.0}, {350.0, 260.0}}).translated(kWell + Vec3{0.0, 0.0, kFloor}),
        kSteel);
    add("master bushing", brep::revolve({{150.0, 0.0}, {350.0, 0.0}, {350.0, 260.0}, {150.0, 260.0}}).translated(kWell + Vec3{0.0, 0.0, kFloor}), kGrey);

    // The driller's cabin on the port side, an iron roughneck by the well.
    const Vec3 cab = kWell + Vec3{-2000.0, 7200.0, kFloor + 1400.0};
    add("driller's cabin", brep::makeBox({3000.0, 1500.0, 2800.0}, cab), kWhite);
    add("driller's cabin roof", brep::makeBox({3200.0, 1700.0, 100.0}, cab + Vec3{0.0, 0.0, 1450.0}), kGrey);
    add("driller's cabin window", brep::makeBox({2600.0, 20.0, 1200.0}, cab + Vec3{0.0, -760.0, 400.0}), kGlass);
    add("driller's cabin window", brep::makeBox({20.0, 1100.0, 1200.0}, cab + Vec3{1510.0, 0.0, 400.0}), kGlass);
    add("iron roughneck column", brep::makeBox({600.0, 600.0, 2200.0}, kWell + Vec3{1500.0, -2600.0, kFloor + 1100.0}), kRed);
    add("iron roughneck arm", brep::makeBox({500.0, 1800.0, 400.0}, kWell + Vec3{1500.0, -1500.0, kFloor + 1600.0}), kRed);
    add("iron roughneck tongs", brep::makeCylinder(400.0, 700.0).translated(kWell + Vec3{1500.0, -500.0, kFloor + 1100.0}), kGrey);

    // The catwalk on the deck and its ramp up to the V-door.
    add("catwalk", brep::makeBox({14000.0, 1600.0, 1000.0}, {-15000.0, 0.0, kDeckZ + 500.0}), kYellow);
    add("catwalk skate", brep::makeBox({2000.0, 600.0, 250.0}, {-12000.0, 0.0, kDeckZ + 1125.0}), kGrey);
    const Vec3 lo{-22000.0, 0.0, kDeckZ + 1000.0}, hi = kWell + Vec3{7500.0, 0.0, kFloor};
    const Vec3 u = (hi - lo).normalized();
    const Vec3 side{0.0, 1.0, 0.0};
    const Frame ramp{lo, u, side, cross(u, side)};
    const double len = (hi - lo).length();
    add("catwalk ramp", ramp.put(brep::makeBox({len, 1600.0, 40.0}, {0.5 * len, 0.0, -20.0})), kYellow);
    for (const double s : {-1.0, 1.0}) add("catwalk ramp side", ramp.put(brep::makeBox({len, 30.0, 300.0}, {0.5 * len, s * 800.0, 150.0})), kYellow);
    for (const double at : {0.3, 0.65}) {
        const Vec3 p = ramp.at(at * len, 0.0, -40.0);
        add("catwalk ramp leg", rod(90.0, {p.x, p.y, p.x < -26000.0 ? kCantTop : kDeckZ}, p), kYellow);
    }
}

std::size_t standCount = 0;

void derrick() {
    std::printf("derrick\n");
    const Fastener gussetBolt = fastener(20.0, 60.0);
    // Legs in pieces, a horizontal ring at every level, an X in every bay
    // of every face but the lowest three of the V-door face (+x).
    for (int k = 0; k < kDBays; ++k) {
        for (const double sx : {-1.0, 1.0}) {
            for (const double sy : {-1.0, 1.0}) add("derrick leg", rod(260.0, corner(k, sx, sy), corner(k + 1, sx, sy)), kWhite);
        }
    }
    struct Face {
        bool alongX;  // the face's own direction
        double s;     // which side
    };
    const Face faces[4] = {{false, 1.0}, {false, -1.0}, {true, 1.0}, {true, -1.0}};
    const auto pt = [](const Face& f, int k, double t) { return f.alongX ? corner(k, t, f.s) : corner(k, f.s, t); };
    for (const Face& f : faces) {
        const bool vdoor = !f.alongX && f.s > 0.0;
        for (int k = 1; k <= kDBays; ++k) {
            if (vdoor && k < 3) continue;
            add("derrick horizontal", rod(110.0, pt(f, k, -1.0), pt(f, k, 1.0)), kWhite);
        }
        for (int k = 0; k < kDBays; ++k) {
            if (vdoor && k < 3) continue;
            add("derrick diagonal", rod(90.0, pt(f, k, -1.0), pt(f, k + 1, 1.0)), kWhite);
            add("derrick diagonal", rod(90.0, pt(f, k, 1.0), pt(f, k + 1, -1.0)), kWhite);
        }
        // A gusset plate at every node of the face, outside, six bolts.
        const Vec3 outward = f.alongX ? Vec3{0.0, f.s, 0.0} : Vec3{f.s, 0.0, 0.0};
        const Vec3 e = f.alongX ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
        for (int k = 0; k <= kDBays; ++k) {
            for (const double t : {-1.0, 1.0}) {
                const Vec3 c = pt(f, k, t);
                const Vec3 d = (pt(f, std::min(k + 1, kDBays), t) - pt(f, std::max(k - 1, 0), t)).normalized();
                Vec3 n = cross(e, d).normalized();
                if (dot(n, outward) < 0.0) n = n * -1.0;
                const Vec3 u = e * -t;
                const Vec3 v = cross(n, u);
                const double up = v.z > 0.0 ? 1.0 : -1.0;
                const Frame g{c + n * 272.0, u, v, n};
                add("derrick gusset", g.put(brep::makeBox({600.0, 560.0, 25.0}, {420.0, 0.0, 0.0})), kWhite * 0.85);
                for (const double a : {260.0, 420.0, 580.0}) {
                    for (const double b : {-170.0, 170.0}) bolt("derrick gusset bolt", gussetBolt, g.at(a, b * up, 12.5), n);
                }
            }
        }
    }

    // The racking board on the V-door side at 27 m, its fingers between the
    // rows of stands; the monkey board outside.
    const double board = kFloor + 9.0 * kDBay;
    const double h9 = derrickHalf(9);
    add("racking board beam", brep::makeBox({200.0, 2.0 * h9 - 400.0, 300.0}, kWell + Vec3{h9 - 650.0, 0.0, board}), kWhite);
    for (const double s : {-1.0, 1.0}) {
        for (int i = 0; i <= 11; ++i) add("racking board finger", brep::makeBox({1700.0, 60.0, 150.0}, kWell + Vec3{h9 - 1600.0, s * (980.0 + 220.0 * i), board}), kYellow);
    }
    grating("monkey board", kWorld, kWell.x + h9 + 50.0, kWell.x + h9 + 1250.0, -1500.0, 1500.0, board - 200.0);
    railing("monkey board railing", kWell + Vec3{h9 + 1250.0, -1500.0, board - 200.0}, kWell + Vec3{h9 + 1250.0, 1500.0, board - 200.0}, 1000.0);

    // Stands of drill pipe on the setback pads, three joints each.
    const brep::Body stand = brep::revolve({{0.0, 0.0},      {84.0, 0.0},     {84.0, 420.0},   {63.0, 520.0},   {63.0, 9150.0},  {84.0, 9250.0},
                                            {84.0, 9900.0},  {63.0, 10000.0}, {63.0, 18700.0}, {84.0, 18800.0}, {84.0, 19450.0}, {63.0, 19550.0},
                                            {63.0, 27500.0}, {84.0, 27600.0}, {84.0, 28000.0}, {0.0, 28000.0}});
    for (int row = 0; row < 4; ++row) {
        for (const double s : {-1.0, 1.0}) {
            for (int i = 0; i < 11; ++i) {
                add("drill pipe stand", stand.translated(kWell + Vec3{2400.0 + 220.0 * row, s * (1090.0 + 220.0 * i), kFloor + 150.0}), kPipe);
                ++standCount;
            }
        }
    }

    // The crown: a platform with a railing, seven sheaves.
    const double top = kFloor + kDBays * kDBay;
    add("crown platform", brep::makeBox({5200.0, 5200.0, 200.0}, kWell + Vec3{0.0, 0.0, top + 100.0}), kWhite);
    const double c = 2600.0;
    const Vec3 crn[4] = {kWell + Vec3{-c, -c, top + 200.0}, kWell + Vec3{c, -c, top + 200.0}, kWell + Vec3{c, c, top + 200.0}, kWell + Vec3{-c, c, top + 200.0}};
    for (int k = 0; k < 4; ++k) railing("crown railing", crn[k], crn[(k + 1) % 4], 1300.0);
    const brep::Body crownSheave = revolveY({{100.0, -60.0}, {750.0, -60.0}, {750.0, -30.0}, {700.0, 0.0}, {750.0, 30.0}, {750.0, 60.0}, {100.0, 60.0}});
    for (int k = 0; k < 7; ++k) add("crown sheave", crownSheave.translated(kWell + Vec3{0.0, -1500.0 + 500.0 * k, top + 1300.0}), kSteel);
    add("crown sheave axle", cylinderAlongY(110.0, -1900.0, 1900.0, kWell.x, top + 1300.0), kSteel);
    for (const double y : {-1950.0, 1950.0}) add("crown frame", brep::makeBox({2000.0, 100.0, 1800.0}, kWell + Vec3{0.0, y, top + 1100.0}), kWhite * 0.85);

    // The travelling block, hook and top drive on its guide rails.
    const double block = 98000.0;
    const brep::Body blockSheave = revolveY({{90.0, -55.0}, {650.0, -55.0}, {650.0, -28.0}, {605.0, 0.0}, {650.0, 28.0}, {650.0, 55.0}, {90.0, 55.0}});
    for (int k = 0; k < 6; ++k) add("travelling block sheave", blockSheave.translated(kWell + Vec3{0.0, -1250.0 + 500.0 * k, block}), kSteel);
    for (const double y : {-1650.0, 1650.0}) add("travelling block plate", brep::makeBox({1600.0, 60.0, 1700.0}, kWell + Vec3{0.0, y, block - 200.0}), kYellow);
    add("travelling block axle", cylinderAlongY(100.0, -1700.0, 1700.0, kWell.x, block), kSteel);
    add("hook", rod(140.0, kWell + Vec3{0.0, 0.0, block - 1900.0}, kWell + Vec3{0.0, 0.0, block - 1050.0}), kSteel);
    add("hook body", brep::makeBox({500.0, 300.0, 600.0}, kWell + Vec3{0.0, 0.0, block - 2100.0}), kYellow);
    for (const double s : {-1.0, 1.0}) add("top drive bail", rod(50.0, kWell + Vec3{s * 300.0, 0.0, block - 2400.0}, kWell + Vec3{s * 300.0, 0.0, block - 3400.0}), kSteel);
    add("top drive body", brep::makeBox({1300.0, 1100.0, 2600.0}, kWell + Vec3{0.0, 0.0, 91000.0}), kRed);
    add("top drive swivel", brep::makeCylinder(300.0, 700.0).translated(kWell + Vec3{0.0, 0.0, 92300.0}), kSteel);
    gearMotor("top drive motor", 1.6, kWell + Vec3{0.0, 550.0, 91300.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0});
    add("top drive dolly", brep::makeBox({1700.0, 1800.0, 1400.0}, kWell + Vec3{-1150.0, 0.0, 91000.0}), kRed * 0.8);
    for (const double y : {-700.0, 700.0}) add("top drive guide rail", brep::makeBox({200.0, 200.0, 44000.0}, kWell + Vec3{-1800.0, y, 66000.0 + 22000.0}), kGrey);
    add("drill string", rod(63.0, kWell + Vec3{0.0, 0.0, 58000.0}, kWell + Vec3{0.0, 0.0, 89700.0}), kPipe);
    // Twelve falls of drill line between the sheaves, the fast line down to
    // the drawworks.
    for (int k = 0; k < 6; ++k) {
        for (const double x : {-700.0, 700.0}) {
            add("drill line", rod(20.0, kWell + Vec3{x, -1250.0 + 500.0 * k, block}, kWell + Vec3{x, -1250.0 + 500.0 * k + 250.0, top + 1300.0}), kRope);
        }
    }
    add("fast line", rod(22.0, kWell + Vec3{-4500.0, 0.0, kFloor + 1700.0}, kWell + Vec3{-750.0, 1500.0, top + 1300.0}), kRope);

    // The drawworks at the back: drum, brake discs and callipers, a gear
    // motor at each end, on a skid.
    const Vec3 dw = kWell + Vec3{-4500.0, 0.0, kFloor + 1100.0};
    add("drawworks skid", brep::makeBox({2400.0, 9000.0, 400.0}, dw + Vec3{0.0, 0.0, -900.0}), kRed * 0.8);
    add("drawworks drum",
        revolveY({{180.0, -1000.0}, {950.0, -1000.0}, {950.0, -880.0}, {600.0, -880.0}, {600.0, 880.0}, {950.0, 880.0}, {950.0, 1000.0}, {180.0, 1000.0}}).translated(dw), kSteel);
    add("drawworks shaft", cylinderAlongY(170.0, dw.y - 2400.0, dw.y + 2400.0, dw.x, dw.z), kSteel);
    for (const double s : {-1.0, 1.0}) {
        add("drawworks brake disc", revolveY({{170.0, -40.0}, {1050.0, -40.0}, {1050.0, 40.0}, {170.0, 40.0}}).translated(dw + Vec3{0.0, s * 1250.0, 0.0}), kGrey);
        for (const double a : {-35.0, 35.0}) {
            const Vec3 at = dw + Vec3{-980.0 * std::cos(radians(a)), s * 1250.0, 980.0 * std::sin(radians(a))};
            add("drawworks brake calliper", brep::makeBox({260.0, 260.0, 300.0}, at), kRed);
        }
        add("drawworks bearing block", brep::makeBox({700.0, 300.0, 1100.0}, dw + Vec3{0.0, s * 1650.0, -350.0}), kRed * 0.8);
        gearMotor("drawworks motor", 2.0, dw + Vec3{0.0, s * 2450.0, 0.0}, {0.0, -s, 0.0}, {0.0, 0.0, 1.0});
    }
}

// ---- the blowout preventer stack on the conductor

const double kStackBase = 47000.0;

void bopStack() {
    std::printf("BOP stack\n");
    const char* n = "ram preventer";
    brep::Body b = brep::makeBox({1300.0, 1300.0, 900.0});
    b = step(n, "bonnets", b, [](const brep::Body& x) { return x | cylinderAlongY(420.0, 600.0, 1500.0, 0.0, 0.0) | cylinderAlongY(420.0, -1500.0, -600.0, 0.0, 0.0); });
    b = step(n, "operating cylinders", b,
             [](const brep::Body& x) { return x | cylinderAlongY(300.0, 1450.0, 2400.0, 0.0, 0.0) | cylinderAlongY(300.0, -2400.0, -1450.0, 0.0, 0.0); });
    b = step(n, "vertical bore", b, [](const brep::Body& x) { return x - brep::makeCylinder(280.0, 1000.0).translated({0.0, 0.0, -500.0}); });
    b = step(n, "side outlet", b, [](const brep::Body& x) { return x | cylinderAlongX(200.0, 600.0, 1000.0, 0.0, 0.0); });

    const brep::Body ring = brep::revolve({{300.0, 0.0}, {900.0, 0.0}, {900.0, 200.0}, {300.0, 200.0}});
    const brep::Body stud = brep::makeCylinder(28.0, 520.0);
    const brep::Body nut = gm::hexNut(30.0, 80.0, 45.0);
    const auto joint = [&](double z) {  // a flanged joint from z to z + 200, sixteen studs
        add("BOP flange", ring.translated(kWell + Vec3{0.0, 0.0, z}), kRed * 0.85);
        for (int k = 0; k < 16; ++k) {
            const double a = radians(11.25 + 22.5 * k);
            const Vec3 p = kWell + Vec3{780.0 * std::cos(a), 780.0 * std::sin(a), z};
            add("BOP stud", stud.translated(p + Vec3{0.0, 0.0, -160.0}), kSteel);
            add("BOP stud nut", nut.translated(p + Vec3{0.0, 0.0, 200.0}), kBlack);
            add("BOP stud nut", nut.translated(p + Vec3{0.0, 0.0, -45.0}), kBlack);
        }
    };
    const brep::Body wheel = brep::makeTorus(240.0, 22.0);
    double z = kStackBase;
    joint(z);
    z += 200.0;
    for (int r = 0; r < 3; ++r) {
        const Vec3 c = kWell + Vec3{0.0, 0.0, z + 450.0};
        add("ram preventer", b.translated(c), kRed);
        // A gate valve on the side outlet and its hand wheel; a line to the
        // choke manifold.
        add("BOP outlet flange", cylinderAlongX(280.0, 1000.0, 1080.0, 0.0, 0.0).translated(c), kRed * 0.85);
        add("gate valve body", brep::makeBox({420.0, 420.0, 520.0}, c + Vec3{1300.0, 0.0, 0.0}), kGrey);
        add("gate valve flange", cylinderAlongX(240.0, 1510.0, 1580.0, 0.0, 0.0).translated(c), kGrey);
        add("gate valve stem", rod(35.0, c + Vec3{1300.0, 0.0, 260.0}, c + Vec3{1300.0, 0.0, 760.0}), kSteel);
        add("gate valve hand wheel", wheel.translated(c + Vec3{1300.0, 0.0, 760.0}), kYellow);
        for (int k = 0; k < 4; ++k) add("gate valve spoke", brep::makeBox({480.0, 30.0, 30.0}).rotated(kUp, radians(45.0 * k)).translated(c + Vec3{1300.0, 0.0, 760.0}), kYellow);
        add("choke line", rod(80.0, c + Vec3{1580.0, 0.0, 0.0}, c + Vec3{2400.0, 0.0, 0.0}), kSteel);
        z += 900.0;
        joint(z);
        z += 200.0;
    }
    add("choke manifold header", rod(110.0, kWell + Vec3{2400.0, 0.0, kStackBase + 400.0}, kWell + Vec3{2400.0, 0.0, z + 600.0}), kSteel);
    add("annular preventer", brep::revolve({{280.0, 0.0}, {1100.0, 0.0}, {1100.0, 700.0}, {800.0, 1300.0}, {450.0, 1500.0}, {280.0, 1500.0}}).translated(kWell + Vec3{0.0, 0.0, z}),
        kRed);
    z += 1500.0;
    joint(z);
    z += 200.0;
    add("bell nipple", brep::revolve({{300.0, 0.0}, {400.0, 0.0}, {400.0, kCantTop - 300.0 - z}, {300.0, kCantTop - 300.0 - z}}).translated(kWell + Vec3{0.0, 0.0, z}), kSteel);
    add("flow line", rod(150.0, kWell + Vec3{0.0, -350.0, kCantTop - 1500.0}, kWell + Vec3{0.0, -6500.0, kCantTop - 2500.0}), kSteel);
    // Handling beams under the deck and chain hoists to the stack.
    for (const double y : {-2200.0, 2200.0}) {
        add("BOP handling beam", brep::makeBox({12000.0, 300.0, 500.0}, kWell + Vec3{0.0, y, kCantTop - 550.0}), kHullDark);
        add("BOP chain hoist", rod(30.0, kWell + Vec3{0.0, y, kCantTop - 800.0}, kWell + Vec3{0.0, y * 0.45, z - 600.0}), kRope);
    }

    // The conductor down to the seabed in four joints, flanged and bolted.
    const Fastener riserBolt = fastener(36.0, 200.0);
    for (int k = 0; k < 4; ++k) {
        const double z0 = 11750.0 * k, z1 = z0 + 11750.0;
        add("conductor", brep::revolve({{330.0, 0.0}, {380.0, 0.0}, {380.0, z1 - z0}, {330.0, z1 - z0}}).translated(kWell + Vec3{0.0, 0.0, z0}), kGrey);
        if (k == 0) continue;
        for (const double dz : {-100.0, 0.0}) {
            add("conductor flange", brep::revolve({{380.0, 0.0}, {720.0, 0.0}, {720.0, 100.0}, {380.0, 100.0}}).translated(kWell + Vec3{0.0, 0.0, z0 + dz}), kGrey * 0.85);
        }
        for (int j = 0; j < 12; ++j) {
            const double a = radians(15.0 + 30.0 * j);
            bolt("conductor flange bolt", riserBolt, kWell + Vec3{600.0 * std::cos(a), 600.0 * std::sin(a), z0 + 100.0}, kUp);
        }
    }
    // A guide at the hull's level, hung from the cantilever.
    add("conductor guide", brep::revolve({{400.0, 0.0}, {900.0, 0.0}, {900.0, 400.0}, {400.0, 400.0}}).translated(kWell + Vec3{0.0, 0.0, 42000.0}), kHullDark);
    for (const double s : {-1.0, 1.0}) add("conductor guide hanger", rod(90.0, kWell + Vec3{0.0, s * 800.0, 42400.0}, kWell + Vec3{0.0, s * 7000.0, 53000.0}), kHullDark);
}

// ---- the pipe deck: drill pipe and casing in racks beside the catwalk

std::size_t pipeCount = 0;

void pipeDeck() {
    std::printf("pipe deck\n");
    const brep::Body pipe = revolveX({{0.0, 0.0}, {84.0, 0.0}, {84.0, 400.0}, {63.0, 480.0}, {63.0, 9200.0}, {84.0, 9250.0}, {84.0, 9500.0}, {0.0, 9500.0}});
    for (const double x : {-20000.0, -17000.0, -14000.0, -11500.0}) add("pipe rack beam", brep::makeBox({300.0, 5200.0, 300.0}, {x, 4100.0, kDeckZ + 150.0}), kHullDark);
    for (int layer = 0; layer < 6; ++layer) {
        for (int k = 0; k < 25; ++k) {
            const double y = 1800.0 + 180.0 * k + (layer % 2 ? 90.0 : 0.0);
            if (layer % 2 && k == 24) continue;
            add("drill pipe", pipe.translated({-20800.0, y, kDeckZ + 384.0 + 160.0 * layer}), kPipe);
            ++pipeCount;
        }
    }
    const brep::Body casing = revolveX({{0.0, 0.0}, {170.0, 0.0}, {170.0, 11700.0}, {195.0, 11700.0}, {195.0, 12000.0}, {0.0, 12000.0}});
    for (const double x : {-21000.0, -17000.0, -13000.0, -10500.0}) add("pipe rack beam", brep::makeBox({300.0, 5200.0, 300.0}, {x, 9300.0, kDeckZ + 150.0}), kHullDark);
    for (int layer = 0; layer < 4; ++layer) {
        for (int k = 0; k < 12; ++k) {
            const double y = 7200.0 + 400.0 * k + (layer % 2 ? 200.0 : 0.0);
            if (layer % 2 && k == 11) continue;
            add("casing", casing.translated({-22500.0, y, kDeckZ + 300.0 + 195.0 + 350.0 * layer}), kCasing);
            ++pipeCount;
        }
    }
    for (const double x : {-20000.0, -11500.0}) {
        for (const double y : {1550.0, 6650.0}) add("pipe rack stanchion", brep::makeBox({200.0, 200.0, 1600.0}, {x, y, kDeckZ + 1100.0}), kYellow);
    }
    for (const double x : {-21000.0, -10500.0}) {
        for (const double y : {6800.0, 11900.0}) add("pipe rack stanchion", brep::makeBox({200.0, 200.0, 1800.0}, {x, y, kDeckZ + 1200.0}), kYellow);
    }
}

// ---- the mud pumps and tanks on the starboard side

void mudPumps() {
    std::printf("mud pumps\n");
    const char* n = "mud pump frame";
    brep::Body f = brep::makeBox({3000.0, 2200.0, 1800.0}, {0.0, 0.0, 1200.0});
    f = step(n, "crankcase cover", f, [](const brep::Body& x) { return x | brep::makeBox({2400.0, 1600.0, 350.0}, {0.0, 0.0, 2250.0}); });
    f = step(n, "crosshead bores", f, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double px : {-900.0, 0.0, 900.0}) y = y - cylinderAlongY(220.0, -1200.0, -900.0, px, 1200.0);
        return y;
    });
    f = step(n, "pinion shaft bosses", f, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double px : {-900.0, 900.0}) y = y | cylinderAlongY(260.0, 1050.0, 1250.0, px, 1500.0);
        return y;
    });
    const Fastener moduleBolt = fastener(30.0, 60.0);
    for (int p = 0; p < 3; ++p) {
        const std::string name = "mud pump " + std::to_string(p + 1);
        const Vec3 o{-20000.0 + 4500.0 * p, -5600.0, kDeckZ};
        add(name + " skid", brep::makeBox({4200.0, 5400.0, 300.0}, o + Vec3{0.0, -600.0, 150.0}), kGrey);
        add(n, f.translated(o), kBlue);
        for (const double px : {-900.0, 0.0, 900.0}) {
            add(name + " liner", cylinderAlongY(170.0, -1500.0, -1050.0, px, 1200.0).translated(o), kSteel);
            add(name + " fluid module", brep::makeBox({800.0, 900.0, 1000.0}, o + Vec3{px, -1950.0, 1200.0}), kBlue * 0.8);
            add(name + " valve cover", brep::makeCylinder(190.0, 160.0).translated(o + Vec3{px, -1950.0, 1700.0}), kSteel);
            add(name + " valve cover", cylinderAlongY(190.0, -2560.0, -2400.0, px, 1200.0).translated(o), kSteel);
            for (int k = 0; k < 8; ++k) {
                const double a = radians(22.5 + 45.0 * k);
                bolt(name + " module bolt", moduleBolt, o + Vec3{px + 330.0 * std::cos(a), -2400.0, 1200.0 + 330.0 * std::sin(a)}, {0.0, -1.0, 0.0}, false);
            }
        }
        add(name + " suction manifold", cylinderAlongX(200.0, -1600.0, 1600.0, -1950.0, 450.0).translated(o), kSteel);
        add(name + " discharge manifold", cylinderAlongX(120.0, -1400.0, 2000.0, -1700.0, 1900.0).translated(o), kSteel);
        add(name + " pulsation dampener", brep::makeSphere(420.0).translated(o + Vec3{2000.0, -1700.0, 2500.0}), kRed);
        add(name + " dampener neck", brep::makeCylinder(150.0, 600.0).translated(o + Vec3{2000.0, -1700.0, 1800.0}), kSteel);
        for (const double px : {-900.0, 900.0}) gearMotor(name + " motor", 1.7, o + Vec3{px, 1250.0, 1500.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0});
    }
    // Mud tanks along the starboard edge, agitators on top, gratings.
    for (int t = 0; t < 3; ++t) {
        const double x = -19500.0 + 4300.0 * t;
        add("mud tank", brep::makeBox({4000.0, 3000.0, 3000.0}, {x, -10500.0, kDeckZ + 1500.0}), kHullDark);
        for (const double dx : {-1000.0, 1000.0}) {
            add("agitator gearbox", brep::makeBox({500.0, 500.0, 400.0}, {x + dx, -9900.0, kDeckZ + 3200.0}), kBlue);
            add("agitator motor", brep::revolve({{0.0, 0.0}, {220.0, 0.0}, {220.0, 600.0}, {150.0, 680.0}, {0.0, 680.0}}).translated({x + dx, -9900.0, kDeckZ + 3400.0}), kBlue);
        }
        grating("mud tank", kWorld, x - 1900.0, x + 1900.0, -12000.0, -10900.0, kDeckZ + 3050.0);
        railing("mud tank railing", {x - 1900.0, -11950.0, kDeckZ + 3050.0}, {x + 1900.0, -11950.0, kDeckZ + 3050.0}, 1300.0);
    }
}

// ---- the living quarters, helideck, lifeboats

const Vec3 kQuarters{5000.0, 0.0, kDeckZ};  // the middle of its foot
const double kStorey = 3200.0;
const Vec3 kHelideck{4000.0, 0.0, 68000.0};
std::size_t windowCount = 0;

void quarters() {
    std::printf("living quarters\n");
    const char* n = "living quarters";
    const double H = 4.0 * kStorey;
    brep::Body b = brep::makeBox({16000.0, 18000.0, H}, kQuarters + Vec3{0.0, 0.0, 0.5 * H});
    b = step(n, "hollow it out", b, [&](const brep::Body& x) { return x - brep::makeBox({15600.0, 17600.0, H}, kQuarters + Vec3{0.0, 0.0, 0.5 * H - 200.0}); });
    b = step(n, "doors", b, [](const brep::Body& x) {
        return x - brep::makeBox({600.0, 1100.0, 2200.0}, kQuarters + Vec3{-8000.0, -6000.0, 1100.0}) -
               brep::makeBox({600.0, 1100.0, 2200.0}, kQuarters + Vec3{8000.0, 6000.0, 1100.0});
    });
    b = step(n, "roof hatch", b, [&](const brep::Body& x) { return x - brep::makeBox({1200.0, 1200.0, 600.0}, kQuarters + Vec3{5000.0, -6000.0, H}); });
    add(n, b, kWhite);
    add("quarters door", brep::makeBox({40.0, 1080.0, 2180.0}, kQuarters + Vec3{-7960.0, -6000.0, 1090.0}), kGrey);
    add("quarters door", brep::makeBox({40.0, 1080.0, 2180.0}, kQuarters + Vec3{7960.0, 6000.0, 1090.0}), kGrey);

    // Windows: a frame and a pane, standing proud of the walls.
    const brep::Body frame = brep::makeBox({1200.0, 80.0, 900.0}) - brep::makeBox({1080.0, 200.0, 780.0});
    const brep::Body pane = brep::makeBox({1080.0, 12.0, 780.0});
    const auto window = [&](const Vec3& at, bool facingY) {
        const Mat4 m = T(at) * (facingY ? Mat4::identity() : R(kUp, 90.0));
        add("quarters window frame", frame.transformed(m), kGrey);
        add("quarters window", pane.transformed(m), kGlass);
        ++windowCount;
    };
    for (int f = 0; f < 4; ++f) {
        const double z = kDeckZ + kStorey * f + 1700.0;
        for (int i = 0; i < 8; ++i) {
            for (const double s : {-1.0, 1.0}) window({kQuarters.x - 7000.0 + 2000.0 * i, s * 9040.0, z}, true);
        }
        for (int i = 0; i < 9; ++i) {
            for (const double s : {-1.0, 1.0}) {
                const double y = -8000.0 + 2000.0 * i;
                if (f == 0 && std::abs(y - s * 6000.0) < 10.0) continue;
                window({kQuarters.x + s * 8040.0, y, z}, false);
            }
        }
        if (f > 0) {
            const double zb = kStorey * f;
            for (const double s : {-1.0, 1.0}) {
                add("quarters floor band", brep::makeBox({16200.0, 100.0, 150.0}, kQuarters + Vec3{0.0, s * 9050.0, zb}), kGrey);
                add("quarters floor band", brep::makeBox({100.0, 18200.0, 150.0}, kQuarters + Vec3{s * 8050.0, 0.0, zb}), kGrey);
            }
        }
    }

    // An outside stair up the bow end, a flight a storey.
    for (int f = 0; f < 4; ++f) {
        const double z0 = kDeckZ + kStorey * f, x = kQuarters.x + 9000.0;
        const double y0 = f % 2 ? 4000.0 : -4000.0, y1 = -y0;
        const Vec3 a{x, y0, z0}, c{x, y1, z0 + kStorey};
        const Vec3 u = (c - a).normalized();
        const Vec3 side{-1.0, 0.0, 0.0};
        const Frame st{a, u, side, cross(u, side)};
        const double len = (c - a).length();
        for (const double s : {-1.0, 1.0}) add("quarters stair stringer", st.put(brep::makeBox({len, 20.0, 300.0}, {0.5 * len, s * 600.0, 0.0})), kGrey);
        for (int k = 1; k < 18; ++k) add("quarters stair tread", brep::makeBox({1180.0, 280.0, 30.0}, a + (c - a) * (k / 18.0)), kGrating);
        add("quarters stair landing", brep::makeBox({1300.0, 1600.0, 60.0}, {x, y1 + (y1 > 0 ? 800.0 : -800.0), z0 + kStorey}), kGrating);
        add("quarters stair rail", rod(22.0, a + Vec3{600.0, 0.0, 1000.0}, c + Vec3{600.0, 0.0, 1000.0}), kYellow);
    }

    // Life raft canisters along the roof edges.
    const brep::Body canister = revolveX({{0.0, 0.0}, {300.0, 0.0}, {350.0, 60.0}, {350.0, 1240.0}, {300.0, 1300.0}, {0.0, 1300.0}});
    for (const double s : {-1.0, 1.0}) {
        for (int k = 0; k < 9; ++k) {
            const double x = kQuarters.x - 7300.0 + 1600.0 * k;
            add("life raft", canister.translated({x, s * 8300.0, kDeckZ + H + 550.0}), kWhite);
            add("life raft cradle", brep::makeBox({1100.0, 600.0, 200.0}, {x + 650.0, s * 8300.0, kDeckZ + H + 100.0}), kGrey);
        }
    }

    // The lifeboats on davits off the sides.
    const brep::Body boat = revolveX({{0.0, 0.0}, {700.0, 350.0}, {1250.0, 1450.0}, {1500.0, 3050.0}, {1500.0, 5450.0}, {1250.0, 7050.0}, {700.0, 8150.0}, {0.0, 8500.0}});
    const brep::Body band = revolveX({{1505.0, 3300.0}, {1530.0, 3300.0}, {1530.0, 5200.0}, {1505.0, 5200.0}});
    for (const double s : {-1.0, 1.0}) {
        for (const double x : {kQuarters.x - 6500.0, kQuarters.x + 1500.0}) {
            const Vec3 o{x, s * 11000.0, kDeckZ + 5200.0};
            add("lifeboat", boat.translated(o), kOrange);
            add("lifeboat window band", band.translated(o), kBlack);
            for (const double dx : {2500.0, 6000.0}) add("lifeboat hatch", brep::makeCylinder(300.0, 500.0).translated(o + Vec3{dx, 0.0, 1150.0}), kOrange * 0.85);
            add("lifeboat rudder", brep::makeBox({500.0, 60.0, 900.0}, o + Vec3{-200.0, 0.0, -400.0}), kBlack);
            for (const double dx : {1500.0, 7000.0}) {
                const Vec3 top{o.x + dx, s * 10700.0, o.z + 2600.0};
                add("davit arm", rod(110.0, {o.x + dx, s * 9050.0, kDeckZ + kStorey}, {o.x + dx, s * 9050.0, top.z}), kWhite);
                add("davit arm", rod(110.0, {o.x + dx, s * 9050.0, top.z}, top + Vec3{0.0, s * 300.0, 0.0}), kWhite);
                add("lifeboat fall", rod(16.0, top + Vec3{0.0, s * 300.0, 0.0}, o + Vec3{dx, 0.0, 1500.0}), kRope);
            }
        }
    }
}

void helideck() {
    std::printf("helideck\n");
    std::vector<Vec2> outer, inner;
    for (int k = 0; k < 8; ++k) {
        const double a = radians(22.5 + 45.0 * k);
        outer.push_back({kHelideck.x + 10800.0 * std::cos(a), kHelideck.y + 10800.0 * std::sin(a)});
        inner.push_back({kHelideck.x + 10200.0 * std::cos(a), kHelideck.y + 10200.0 * std::sin(a)});
    }
    add("helideck ring girder", brep::extrude(outer, 400.0, {inner}).translated({0.0, 0.0, kHelideck.z - 400.0}), kGreen * 0.8);
    for (int k = 0; k < 8; ++k) {
        const double a = radians(45.0 * k);
        add("helideck radial beam", brep::makeBox({9600.0, 250.0, 400.0}, {4800.0, 0.0, 0.0}).rotated(kUp, a).translated(kHelideck + Vec3{0.0, 0.0, -200.0}), kGreen * 0.8);
        const Vec3 foot{kHelideck.x + 7000.0 * std::cos(a), kHelideck.y + 7000.0 * std::sin(a), kDeckZ + 4.0 * kStorey};
        add("helideck column", rod(200.0, foot, {foot.x, foot.y, kHelideck.z - 400.0}), kWhite);
        const double b = radians(45.0 * (k + 1));
        const Vec3 next{kHelideck.x + 7000.0 * std::cos(b), kHelideck.y + 7000.0 * std::sin(b), kHelideck.z - 450.0};
        add("helideck brace", rod(90.0, foot, next), kWhite);
    }
    // Aluminium planks of a ribbed extrusion, 300 wide, cut to the circle.
    const std::vector<Vec2> plank{{150.0, 150.0}, {150.0, 138.0}, {105.0, 138.0},  {105.0, 40.0},   {95.0, 40.0},    {95.0, 138.0},
                                  {5.0, 138.0},   {5.0, 40.0},    {-5.0, 40.0},    {-5.0, 138.0},   {-95.0, 138.0},  {-95.0, 40.0},
                                  {-105.0, 40.0}, {-105.0, 138.0}, {-150.0, 138.0}, {-150.0, 150.0}};
    for (double y = -9900.0; y < 9901.0; y += 300.0) {
        const double half = std::sqrt(std::max(0.0, 10150.0 * 10150.0 - y * y));
        add("helideck plank", alongX(plank, kHelideck.x - half, kHelideck.x + half).translated({0.0, kHelideck.y + y, kHelideck.z}), kGreen);
    }
    const double top = kHelideck.z + 150.0;
    add("helideck circle", brep::revolve({{4300.0, 0.0}, {4800.0, 0.0}, {4800.0, 8.0}, {4300.0, 8.0}}).translated({kHelideck.x, kHelideck.y, top}), kYellow);
    add("helideck letter H", brep::makeBox({3000.0, 450.0, 8.0}, {kHelideck.x, kHelideck.y - 1000.0, top + 4.0}), kMark);
    add("helideck letter H", brep::makeBox({3000.0, 450.0, 8.0}, {kHelideck.x, kHelideck.y + 1000.0, top + 4.0}), kMark);
    add("helideck letter H", brep::makeBox({450.0, 1550.0, 8.0}, {kHelideck.x, kHelideck.y, top + 4.0}), kMark);
    for (int k = 0; k < 8; ++k) {
        const Vec2 p = outer[k], q = outer[(k + 1) % 8];
        const Vec3 a{p.x, p.y, top}, c{q.x, q.y, top};
        const Vec3 u = (c - a).normalized();
        // The octagon runs anticlockwise: up x u points inwards, -v outwards.
        const Frame e{a, u, cross(kUp, u), kUp};
        const double len = (c - a).length();
        add("helideck safety net", e.put(brep::makeBox({len - 200.0, 1500.0, 20.0}, {0.5 * len, -750.0, -150.0})), kBlack);
        for (const double at : {0.15, 0.5, 0.85}) add("helideck net bracket", e.put(brep::makeBox({80.0, 1500.0, 120.0}, {at * len, -750.0, -230.0})), kGrey);
        for (const double at : {0.25, 0.75}) {
            add("helideck perimeter light", brep::revolve({{0.0, 0.0}, {70.0, 0.0}, {70.0, 120.0}, {40.0, 160.0}, {0.0, 160.0}}).translated(e.at(at * len, 700.0, 0.0)), kLight);
        }
    }
    // A stair from the roof.
    const Vec3 a{-1500.0, -8800.0, kDeckZ + 4.0 * kStorey}, c{-1500.0, -4000.0, top};
    add("helideck stair", rod(40.0, a + Vec3{-500.0, 0.0, 0.0}, c + Vec3{-500.0, 0.0, 0.0}), kGrey);
    add("helideck stair", rod(40.0, a + Vec3{500.0, 0.0, 0.0}, c + Vec3{500.0, 0.0, 0.0}), kGrey);
    for (int k = 1; k < 10; ++k) add("helideck stair tread", brep::makeBox({1000.0, 250.0, 30.0}, a + (c - a) * (k / 10.0)), kGrating);
}

// ---- the pedestal cranes

struct CraneSpec {
    const char* name;
    Vec2 at;
    double heading, elevation;
};
const CraneSpec kCranes[3] = {{"port crane", {-2000.0, 26500.0}, 60.0, 35.0},
                              {"starboard crane", {-2000.0, -26500.0}, 250.0, 30.0},
                              {"bow crane", {15500.0, 21000.0}, 20.0, 45.0}};
const TrussSpec kCraneBoom{12, 3000.0, 800.0, 1600.0, 110.0, 70.0, 60.0, 6};

brep::Body craneRingKit;

void crane(const CraneSpec& c) {
    const std::string n = c.name;
    std::printf("%s\n", n.c_str());
    const double zp = kDeckZ + 9000.0;
    const Vec3 base{c.at.x, c.at.y, kDeckZ};
    add(n + " pedestal", brep::revolve({{0.0, 0.0}, {1500.0, 0.0}, {1500.0, 8800.0}, {0.0, 8800.0}}).translated(base), kYellow);
    add(n + " pedestal flange", brep::revolve({{1200.0, 0.0}, {1900.0, 0.0}, {1900.0, 200.0}, {1200.0, 200.0}}).translated(base + Vec3{0.0, 0.0, 8600.0}), kYellow * 0.85);
    if (craneRingKit.faces.empty()) {
        const char* r = "crane slewing ring";
        brep::Body g = brep::extrude(gm::gearOutline(150, 25.0, false), 200.0);
        g = step(r, "bore", g, [](const brep::Body& x) { return x - brep::makeCylinder(1300.0, 400.0).translated({0.0, 0.0, -100.0}); });
        g = step(r, "bolt holes", g, [](const brep::Body& x) {
            brep::Body y = x;
            for (int k = 0; k < 24; ++k) {
                const double a = radians(7.5 + 15.0 * k);
                y = y - brep::makeCylinder(25.0, 400.0).translated({1550.0 * std::cos(a), 1550.0 * std::sin(a), -100.0});
            }
            return y;
        });
        craneRingKit = g;
    }
    add(n + " slewing ring", craneRingKit.translated({c.at.x, c.at.y, zp - 200.0}), kSteel);
    const Fastener ringBolt = fastener(36.0, 400.0);
    for (int k = 0; k < 24; ++k) {
        const double a = radians(7.5 + 15.0 * k);
        bolt(n + " ring bolt", ringBolt, {c.at.x + 1550.0 * std::cos(a), c.at.y + 1550.0 * std::sin(a), zp - 400.0}, {0.0, 0.0, -1.0});
    }
    const Frame f = boomFrame({c.at.x, c.at.y, zp}, c.heading, 0.0);
    add(n + " slewing deck", f.put(brep::makeBox({7400.0, 4400.0, 300.0}, {-1200.0, 0.0, 150.0})), kYellow * 0.85);
    // The slewing pinion behind the axis, meshing with the ring's teeth.
    const Vec3 pin = f.at(-2087.5, 0.0, -200.0);
    const double back = c.heading + 180.0;
    add(n + " slewing pinion", gm::spurGear("crane slewing pinion", 17, 25.0, 200.0, 60.0).rotated(kUp, radians(toothAt(c.heading, 17, true))).translated(pin), kSteel);
    gearMotor(n + " slewing drive", 1.2, pin + Vec3{0.0, 0.0, 330.0}, {0.0, 0.0, -1.0}, {std::cos(radians(back)), std::sin(radians(back)), 0.0});
    add(n + " machinery house", f.put(brep::makeBox({4500.0, 3800.0, 3000.0}, {-2700.0, 0.0, 1800.0})), kYellow);
    for (int k = 0; k < 4; ++k) add(n + " house louvre", f.put(brep::makeBox({1200.0, 40.0, 100.0}, {-3500.0, 1920.0, 1100.0 + 250.0 * k})), kYellow * 0.75);
    add(n + " cab", f.put(brep::makeBox({2000.0, 1600.0, 2200.0}, {900.0, -2100.0, 1400.0})), kWhite);
    add(n + " cab window", f.put(brep::makeBox({20.0, 1400.0, 1100.0}, {1910.0, -2100.0, 1700.0})), kGlass);
    add(n + " cab window", f.put(brep::makeBox({1600.0, 20.0, 1100.0}, {900.0, -2910.0, 1700.0})), kGlass);
    // The A-frame and the boom.
    const Vec3 apex = f.at(-1500.0, 0.0, 9500.0);
    for (const double s : {-1.0, 1.0}) {
        add(n + " A-frame leg", rod(150.0, f.at(-4500.0, s * 1600.0, 3300.0), apex + f.v * (s * 500.0)), kYellow);
        add(n + " A-frame leg", rod(150.0, f.at(500.0, s * 1600.0, 300.0), apex + f.v * (s * 500.0)), kYellow);
    }
    add(n + " A-frame sheave", f.put(revolveY({{60.0, -50.0}, {500.0, -50.0}, {500.0, 50.0}, {60.0, 50.0}}).translated({-1500.0, 0.0, 9500.0})), kSteel);
    const Frame boom = boomFrame(f.at(1500.0, 0.0, 600.0), c.heading, c.elevation);
    truss(n + " boom", boom, kCraneBoom, kYellow);
    add(n + " boom foot pin", f.put(cylinderAlongY(120.0, -1100.0, 1100.0, 1500.0, 600.0)), kSteel);
    const double L = kCraneBoom.bays * kCraneBoom.bay;
    add(n + " boom head", boom.put(brep::makeBox({800.0, 1800.0, 1800.0}, {L + 300.0, 0.0, 800.0})), kYellow * 0.85);
    const brep::Body sheave = revolveY({{60.0, -60.0}, {550.0, -60.0}, {550.0, -30.0}, {500.0, 0.0}, {550.0, 30.0}, {550.0, 60.0}, {60.0, 60.0}});
    for (const double s : {-1.0, 1.0}) add(n + " boom tip sheave", boom.put(sheave.translated({L + 900.0, s * 300.0, 800.0})), kSteel);
    // Luffing pendants from the apex; the hoist rope down to the hook.
    const Vec3 tip = boom.at(L + 900.0, 0.0, 800.0);
    for (const double s : {-1.0, 1.0}) add(n + " luffing pendant", rod(30.0, apex + f.v * (s * 500.0), boom.at(L, s * kCraneBoom.hv, kCraneBoom.hw)), kRope);
    const Vec3 hook{tip.x, tip.y, tip.z - 14000.0};
    for (const double d : {-150.0, 150.0}) add(n + " hoist rope", rod(18.0, tip + Vec3{d, 0.0, -500.0}, hook + Vec3{d, 0.0, 800.0}), kRope);
    add(n + " hook block", brep::makeBox({700.0, 400.0, 1000.0}, hook + Vec3{0.0, 0.0, 400.0}), kOrange);
    add(n + " hook", brep::makeTorus(220.0, 60.0).rotated(kX, kPi / 2.0).translated(hook + Vec3{0.0, 0.0, -300.0}), kSteel);
    // The hoist winch on the house roof.
    const Vec3 drum = f.at(-3200.0, 0.0, 3800.0);
    add(n + " winch drum",
        f.put(revolveY({{120.0, -900.0}, {700.0, -900.0}, {700.0, -820.0}, {450.0, -820.0}, {450.0, 820.0}, {700.0, 820.0}, {700.0, 900.0}, {120.0, 900.0}})
                  .translated({-3200.0, 0.0, 3800.0})),
        kSteel);
    for (const double s : {-1.0, 1.0}) add(n + " winch frame", f.put(brep::makeBox({1200.0, 80.0, 900.0}, {-3200.0, s * 1000.0, 3450.0})), kYellow * 0.85);
    gearMotor(n + " winch drive", 1.2, drum + f.v * -1050.0, f.v, kUp);
    add(n + " hoist line", rod(18.0, drum + Vec3{0.0, 0.0, 450.0}, apex), kRope);
}

// ---- the flare boom off the starboard side

void flareBoom() {
    std::printf("flare boom\n");
    const Frame f = boomFrame({16000.0, -26000.0, kDeckZ + 1000.0}, -90.0, 12.0);
    const TrussSpec s{10, 2500.0, 600.0, 1200.0, 100.0, 60.0, 50.0, 5};
    truss("flare boom", f, s, kWhite);
    const double L = s.bays * s.bay;
    add("flare boom pedestal", brep::makeBox({1800.0, 1600.0, 1000.0}, {16000.0, -25600.0, kDeckZ + 500.0}), kHullDark);
    add("flare burner head", f.put(brep::makeBox({1200.0, 1600.0, 1400.0}, {L + 600.0, 0.0, 600.0})), kGrey);
    for (const double v : {-450.0, 0.0, 450.0}) add("flare burner nozzle", rod(150.0, f.at(L + 1200.0, v, 900.0), f.at(L + 1200.0, v, 900.0) + Vec3{0.0, -900.0, 600.0}), kBlack);
    add("flare gas line", rod(130.0, f.at(0.0, 0.0, 600.0), f.at(L, 0.0, 600.0)), kSteel);
    add("flare water line", rod(70.0, f.at(0.0, 300.0, 300.0), f.at(L, 300.0, 300.0)), kSteel);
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
// Looking out from inside the starboard leg at its outer chord, the near
// braces and the jackcase plates left out: the pinions on the rack.
const Look kJackView{"jackup_jacking.png", {-12536.0, -27000.0, 55400.0}, 5600.0, 60.0, 8.0,
                     {"starboard leg horizontal", "starboard leg span", "starboard leg diagonal", "jackcase plate"}};
const Look kSpudcanView{"jackup_spudcan.png", {24000.0, 0.0, 6000.0}, 30000.0, -140.0, 14.0};
const Look kFloorView{"jackup_drill_floor.png", {-40000.0, 0.0, 69000.0}, 20000.0, -120.0, 18.0, {"starboard leg", "starboard crane"}};
const Look kBopView{"jackup_bop.png", {-39500.0, 0.0, 50500.0}, 9500.0, 30.0, 6.0, {"cantilever girder"}};
const Look kCraneView{"jackup_crane.png", {16500.0, 21500.0, 65000.0}, 17000.0, 105.0, 18.0};
const Look kHelideckView{"jackup_helideck.png", {4000.0, 0.0, 64000.0}, 32000.0, -130.0, 32.0, {"bow leg"}};
const Look kPumpView{"jackup_mud_pumps.png", {-15500.0, -7000.0, 54500.0}, 16000.0, -100.0, 40.0, {"starboard leg", "starboard crane"}};
const Look kPipeView{"jackup_pipe_deck.png", {-16000.0, 6500.0, 54000.0}, 16000.0, 115.0, 28.0, {"port leg", "port crane"}};
const Look kDerrickView{"jackup_derrick.png", {-40000.0, 0.0, 88000.0}, 50000.0, -125.0, 12.0, {"port leg", "starboard leg"}};

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创自升式钻井平台 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:桩靴、桩腿、船体、升降装置、悬臂梁和钻台、井架、防喷器、管子甲板、泥浆泵、生活楼、吊机、火炬臂",
                  items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 34.0, inOrder, true);

    const auto shot = [&](const Look& l, const std::string& caption, double seconds) {
        showcase::record(caption, seconds, l.hide.empty() ? painted : without(painted, l.hide));
        aim(l.centre, l.width, l.azimuth, l.elevation);
    };
    std::snprintf(text, sizeof text, "★ 高光:每根弦管两侧各 3 个 7 齿小齿轮咬住齿条,全平台 %d 套升降单元;三条桩腿共 %zu 段齿条弦管", jackUnits,
                  countOf("leg chord") - countOf("chord cap"));
    shot(kJackView, text, 7.0);
    shot(kSpudcanView, "桩靴坐在海底(海面不画):三根弦管插进桩靴的座里,顶面 12 个冲桩水孔", 5.0);
    std::snprintf(text, sizeof text, "★ 高光:钻台上 %zu 根立根靠在指梁里,绞车两端各一台减速电机,顶驱沿导轨上下", standCount);
    shot(kFloorView, text, 7.0);
    std::snprintf(text, sizeof text, "井架:16 节,每个节点两块节点板,全井架 %zu 套节点板螺栓;天车 7 个滑轮、游车 6 个滑轮,12 股钻井绳",
                  countOf("derrick gusset bolt") - countOf("derrick gusset bolt nut"));
    shot(kDerrickView, text, 6.0);
    std::snprintf(text, sizeof text, "★ 高光:防喷器组:三个闸板防喷器和一个环形防喷器,%zu 根双头螺柱,每根两头各一个螺母", countOf("BOP stud") - countOf("BOP stud nut"));
    shot(kBopView, text, 7.0);
    std::snprintf(text, sizeof text, "三台三缸泥浆泵,每台两台减速电机;泥浆罐上铺格栅,全平台 %zu 块格栅", gratingCount);
    shot(kPumpView, text, 5.5);
    std::snprintf(text, sizeof text, "管子甲板:%zu 根钻杆和套管成排码放", pipeCount);
    shot(kPipeView, text, 5.0);
    std::snprintf(text, sizeof text, "★ 高光:吊机:150 齿回转齿圈,桁架吊臂上每个节点 4 块节点板;全平台 %d 台减速电机", motors);
    shot(kCraneView, text, 6.5);
    std::snprintf(text, sizeof text, "生活楼 %zu 扇窗,直升机甲板由 %zu 根带筋铝型材铺成,四艘救生艇挂在吊艇架上", windowCount, countOf("helideck plank"));
    shot(kHelideckView, text, 6.0);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "jackup", painted, text);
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
        makeChordKit();
        makeJackKit();
        spudcans();
        ++group;
        for (int i = 0; i < 3; ++i) leg(i);
        ++group;
        hull();
        ++group;
        for (int i = 0; i < 3; ++i) jackhouse(i);
        ++group;
        cantilever();
        ++group;
        derrick();
        ++group;
        bopStack();
        ++group;
        pipeDeck();
        ++group;
        mudPumps();
        ++group;
        quarters();
        helideck();
        ++group;
        for (const CraneSpec& c : kCranes) crane(c);
        ++group;
        flareBoom();
        std::printf("  %d jacking units, %zu stands, %zu pipes, %zu windows, %zu gratings, %d gear motors\n", jackUnits, standCount, pipeCount, windowCount,
                    gratingCount, motors);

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
        if (!picturesOnly) brep::writeStep(bodies, directory + "/jackup.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/jackup_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        if (!picturesOnly) writeStlBinary(all, directory + "/jackup.stl");
        std::printf("[%6.1f s] wrote jackup.step and jackup.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.05 * std::max(box.second.x - box.first.x, 1.9 * (box.second.z - box.first.z));
        const Shadow shadow = castShadow(painted, -1200.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<std::string>& hide = {}) {
            writePng(picture(hide.empty() ? painted : without(painted, hide), azimuth, elevation, 2400, 1350, &centre, width, &shadow),
                     directory + "/" + file);
        };
        view("jackup.png", middle, across, -135.0, 18.0);
        view("jackup_high.png", middle, across, -60.0, 38.0);
        view("jackup_rear.png", middle, across, 40.0, 16.0);
        for (const Look* l : {&kJackView, &kSpudcanView, &kFloorView, &kBopView, &kCraneView, &kHelideckView, &kPumpView, &kPipeView, &kDerrickView}) {
            view(l->file, l->centre, l->width, l->azimuth, l->elevation, l->hide);
        }
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (!picturesOnly && std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 20000.0});
            makeAssemblyFilm(directory, "jackup", painted, assemblyOrder(), from, middle, across, 60.0, -170.0, -130.0, 20.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "jackup", painted, -1200.0, 22.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

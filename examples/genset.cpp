// An original diesel generator set, every part an exact B-Rep solid: an
// inline six-cylinder engine cut open over its first three cylinders (liners,
// pistons with rings and pins, split connecting rods, a six-throw crankshaft
// in seven main bearings), a cylinder head with twenty-four valves, springs,
// retainers, keepers and bucket tappets under two overhead camshafts, a train
// of seven timing gears, a poly-V belt swept round four pulleys, a fan, a
// radiator of tubes and fins, a turbocharger with its compressor wheel, the
// exhaust and charge-air pipes, a flywheel with its ring gear and a starter,
// and a generator opened at one quarter: a hundred slotted stator
// laminations, windings, a four-pole rotor and its fan. All on a skid of
// channels with rubber mounts, a control panel and two batteries.
//
//   cad_genset <out directory>
//
// Writes genset.step, genset.stl, pictures and three films: the making
// (genset_film.mp4 and its captions), the set put together, going round it.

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
const Vec3 kEngine{0.13, 0.42, 0.33}, kCast{0.36, 0.37, 0.39}, kAluminium{0.76, 0.78, 0.81}, kSteel{0.62, 0.64, 0.68},
    kChrome{0.86, 0.87, 0.90}, kBlack{0.13, 0.135, 0.15}, kRubber{0.08, 0.08, 0.09}, kCopper{0.80, 0.42, 0.20},
    kLamination{0.40, 0.42, 0.46}, kGenerator{0.16, 0.30, 0.56}, kSkid{0.93, 0.63, 0.10}, kSpring{0.30, 0.34, 0.42},
    kCore{0.22, 0.23, 0.24}, kTank{0.55, 0.57, 0.60}, kRed{0.85, 0.10, 0.10}, kAmber{0.98, 0.65, 0.05},
    kGreen{0.15, 0.70, 0.25}, kBlue{0.15, 0.35, 0.75}, kBrass{0.83, 0.65, 0.30}, kHot{0.55, 0.36, 0.25},
    kBattery{0.20, 0.22, 0.25}, kPanel{0.80, 0.81, 0.78};

// ---- the making, for the film

Making making{{
                  {"engine block", "缸体", "一整块方料", kEngine},
                  {"crankshaft", "曲轴", "前端轴头", kSteel},
                  {"connecting rod", "连杆", "两端圆弧包络出杆身", kSteel},
                  {"piston", "活塞", "旋转出带内腔的毛坯", kAluminium},
                  {"cylinder head", "缸盖", "一整块方料", kAluminium},
                  {"camshaft", "凸轮轴", "一根光轴", kSteel},
                  {"valve cover", "气门室罩", "一块方料", kEngine},
                  {"oil pan", "油底壳", "一块方料", kEngine},
                  {"intake manifold", "进气歧管", "一块方料", kAluminium},
                  {"compressor wheel", "压气机叶轮", "锥形轮毂", kAluminium},
                  {"stator lamination", "定子冲片", "厚 2.5 mm 的圆环", kLamination},
                  {"generator fan", "发电机风扇", "一张圆盘", kSteel},
              },
              {
                  {"crankcase", "铣出曲轴箱和七道主轴承隔板"},
                  {"six cylinder bores", "镗出六个缸孔"},
                  {"main bearing tunnel", "镗出主轴承孔"},
                  {"ribs", "两侧合并加强筋"},
                  {"cutaway", "剖开前三缸"},
                  {"throw 1", "第 1 拐:主轴颈、两块曲柄臂、连杆轴颈"},
                  {"throw 2", "第 2 拐,转 240°"},
                  {"throw 3", "第 3 拐,转 120°"},
                  {"throw 4", "第 4 拐,转 120°"},
                  {"throw 5", "第 5 拐,转 240°"},
                  {"throw 6", "第 6 拐,与第 1 拐同向"},
                  {"rear journal and flange", "后主轴颈和飞轮法兰"},
                  {"pockets on both faces", "两面铣出工字槽"},
                  {"big and small end bores", "镗大头孔和小头孔"},
                  {"split off the cap", "剖分出连杆盖"},
                  {"combustion bowl", "车出燃烧室凹坑"},
                  {"three ring grooves", "车出三道环槽"},
                  {"valve pockets", "镗出 24 个气门弹簧座孔"},
                  {"injector bores", "钻 6 个喷油器孔"},
                  {"cutaway window", "侧面开剖视窗"},
                  {"seven journals", "合并七道轴颈"},
                  {"twelve lobes", "合并 12 个凸轮,按发火顺序错开"},
                  {"round the top edges", "顶部两条长棱倒圆 R30"},
                  {"hollow it out", "抽壳,壁厚 5"},
                  {"cut away over cylinders 1 to 3", "去掉前三缸上方的一段"},
                  {"round the bottom edges", "底部两条长棱倒圆 R40"},
                  {"flange", "合并安装法兰"},
                  {"round the long edges R25", "四条长棱倒圆 R25"},
                  {"six runners", "合并六根进气支管"},
                  {"ten blades", "合并 10 片叶片"},
                  {"forty-eight slots", "冲出 48 个线槽"},
                  {"quarter cut away", "剖去四分之一"},
                  {"twelve blades", "合并 12 片叶片"},
                  {"bore", "镗出轴孔"},
              },
              {
                  {"engine block", "six cylinder bores"},
                  {"engine block", "cutaway"},
                  {"crankshaft", "throw 6"},
                  {"connecting rod", "split off the cap"},
                  {"camshaft", "twelve lobes"},
                  {"oil pan", "hollow it out"},
                  {"compressor wheel", "ten blades"},
                  {"stator lamination", "forty-eight slots"},
              }};

// ---- placing

// Made on z, turned to lie along x: z goes to +x (x to -z, y stays).
brep::Body toX(const brep::Body& b) { return b.rotated(kY, kPi / 2.0); }
// Made on z, turned to lie along -x, or along +y.
brep::Body toMinusX(const brep::Body& b) { return b.rotated(kY, -kPi / 2.0); }
brep::Body toY(const brep::Body& b) { return b.rotated(kX, -kPi / 2.0); }
// Turned about the x axis through (y, z) = (0, 0) by `degrees`: +y towards +z.
brep::Body roll(const brep::Body& b, double degrees) { return b.rotated(kX, radians(degrees)); }

// A socket head cap screw of diameter d, its head on z = 0..d, shank down.
brep::Body screw(double d, double length) { return gm::capScrew(0.5 * d, length, 0.8 * d, d, 0.75 * d); }

// A gear made on z, turned so that it lies along x from x0 with a tooth
// along the angle w (degrees, in the y-z plane from +y towards +z).
brep::Body gearOnX(const brep::Body& g, double w, double x0, double y, double z) {
    return g.rotated(kUp, radians(w + 90.0)).rotated(kY, kPi / 2.0).translated({x0, y, z});
}
// How far to turn a gear of n2 teeth at angle `towards` (degrees) from a
// gear of n1 turned by r1, so that their teeth mesh.
double mate(double r1, int n1, double towards, int n2) { return towards + 180.0 + (towards - r1) * n1 / n2 + 180.0 / n2; }
Vec3 at3(double x, const Vec2& yz) { return {x, yz.x, yz.y}; }
double toDegrees(double r) { return r * 180.0 / kPi; }
double angleOf(const Vec2& from, const Vec2& to) { return toDegrees(std::atan2(to.y - from.y, to.x - from.x)); }

// ---- the engine: cylinders along x, the crank axis at y = 0, z = kZc

const double kZc = 650.0, kPitch = 140.0, kThrow = 65.0, kRod = 220.0, kDeck = 1011.0, kHeadTop = 1123.0, kCamZ = 1161.0;
const double kThrowAngle[6] = {0.0, 240.0, 120.0, 120.0, 240.0, 0.0};
const double kPhase = 40.0;  // the crank angle it is shown at
double cylX(int i) { return 70.0 + kPitch * i; }
double crankAngle(int i) { return kPhase + kThrowAngle[i]; }
// Crank pin and piston pin of a cylinder, (y, z).
Vec2 crankPin(int i) {
    const double a = radians(crankAngle(i));
    return {kThrow * std::sin(a), kZc + kThrow * std::cos(a)};
}
Vec2 pistonPin(int i) {
    const double a = radians(crankAngle(i));
    return {0.0, kZc + kThrow * std::cos(a) + std::sqrt(kRod * kRod - std::pow(kThrow * std::sin(a), 2.0))};
}

// The cut that opens the front three cylinders towards -y.
brep::Body cutaway(double z0, double z1, double x1 = 440.0) {
    return brep::makeBox({x1 + 45.0, 300.0, z1 - z0}, {0.5 * (x1 - 45.0), -170.0, 0.5 * (z0 + z1)});
}

void block() {
    std::printf("engine block\n");
    const char* n = "engine block";
    brep::Body b = brep::makeBox({900.0, 300.0, kDeck - 590.0}, {420.0, 0.0, 0.5 * (590.0 + kDeck)});
    b = step(n, "crankcase", b, [](const brep::Body& x) {
        brep::Body y = x - brep::makeBox({870.0, 270.0, 62.0}, {420.0, 0.0, 620.0});
        for (int i = 0; i < 6; ++i) y = y - brep::makeBox({114.0, 270.0, 130.0}, {kPitch * i + 70.0, 0.0, 705.0});
        return y;
    });
    b = step(n, "six cylinder bores", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < 6; ++i) y = y - brep::makeCylinder(59.0, 270.0).translated({cylX(i), 0.0, 760.0});
        return y;
    });
    b = step(n, "main bearing tunnel", b, [](const brep::Body& x) { return x - cylinderAlongX(42.0, -40.0, 880.0, 0.0, kZc); });
    b = step(n, "ribs", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 1; j <= 5; ++j) {
            for (const double side : {-1.0, 1.0}) y = y | brep::makeBox({16.0, 20.0, 400.0}, {kPitch * j, side * 160.0, 800.0});
        }
        return y;
    });
    b = step(n, "cutaway", b, [](const brep::Body& x) { return x - cutaway(580.0, 1020.0); });
    add("engine block", b, kEngine);

    // Wet liners; those in the cut opened with it.
    const brep::Body liner = brep::revolve({{55.0, 0.0}, {59.0, 0.0}, {59.0, 240.0}, {55.0, 240.0}});
    for (int i = 0; i < 6; ++i) {
        brep::Body l = liner.translated({cylX(i), 0.0, kDeck - 240.0});
        if (i < 3) l = l - cutaway(580.0, 1020.0);
        add("cylinder liner", l, kChrome);
    }
    // Main bearing caps, two screws each.
    const brep::Body cap = brep::makeBox({26.0, 140.0, 50.0}, {0.0, 0.0, 625.0}) - cylinderAlongX(42.0, -20.0, 20.0, 0.0, kZc);
    const brep::Body capScrew = gm::upsideDown(screw(12.0, 80.0));
    for (int j = 0; j <= 6; ++j) {
        brep::Body c = cap.translated({kPitch * j, 0.0, 0.0});
        if (j <= 3) c = c - cutaway(580.0, 1020.0);
        add("main bearing cap", c, kCast);
        for (const double y : {-55.0, 55.0}) add("main bearing cap screw", capScrew.translated({kPitch * j, y, 600.0}), kBlack);
    }
}

void crankshaft() {
    std::printf("crankshaft\n");
    const char* n = "crankshaft";
    // Built on the x axis, then raised to the crank axis.
    brep::Body crank = cylinderAlongX(30.0, -165.0, -15.0, 0.0, 0.0);
    // One throw with its pin straight up (+z): a main journal, a web, the
    // pin, a web; the webs carry the counterweight opposite the pin.
    std::vector<std::pair<Vec2, double>> web{{{0.0, 0.0}, 50.0}, {{0.0, kThrow}, 42.0}};
    for (int k = -50; k <= 50; k += 10) {
        const double a = radians(180.0 + k);
        web.push_back({{95.0 * std::sin(a), 95.0 * std::cos(a)}, 0.0});
    }
    const std::vector<Vec2> webOutline = hull(web, 48);
    static const char* names[6] = {"throw 1", "throw 2", "throw 3", "throw 4", "throw 5", "throw 6"};
    for (int i = 0; i < 6; ++i) {
        const double x = kPitch * i;
        crank = step(n, names[i], crank, [&](const brep::Body& c) {
            brep::Body t = cylinderAlongX(38.0, x - 15.0, x + 15.0, 0.0, 0.0);
            t = t | alongX(webOutline, x + 15.0, x + 48.0);
            t = t | cylinderAlongX(35.0, x + 48.0, x + 92.0, 0.0, kThrow);
            t = t | alongX(webOutline, x + 92.0, x + 125.0);
            return c | roll(t, -crankAngle(i));
        });
    }
    crank = step(n, "rear journal and flange", crank, [](const brep::Body& c) {
        return c | cylinderAlongX(38.0, kPitch * 6 - 15.0, 870.0, 0.0, 0.0) | cylinderAlongX(70.0, 870.0, 890.0, 0.0, 0.0);
    });
    add("crankshaft", crank.translated({0.0, 0.0, kZc}), kSteel);
}

void pistonsAndRods() {
    std::printf("pistons and rods\n");
    // The piston: crown at z = 0, the pin 55 below it.
    const char* n = "piston";
    brep::Body piston = brep::revolve({{0.0, 0.0}, {54.6, 0.0}, {54.6, -90.0}, {47.0, -90.0}, {47.0, -40.0}, {0.0, -40.0}});
    piston = step(n, "combustion bowl", piston, [](const brep::Body& x) {
        return x - brep::revolve({{0.0, -14.0}, {26.0, -17.0}, {37.0, 1.0}, {0.0, 1.0}});
    });
    piston = step(n, "three ring grooves", piston, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double z : {-10.0, -18.0, -26.0}) y = y - brep::revolve({{50.6, z - 3.0}, {60.0, z - 3.0}, {60.0, z}, {50.6, z}});
        return y;
    });
    const brep::Body ring = brep::revolve({{51.0, 0.0}, {55.0, 0.0}, {55.0, 2.8}, {51.0, 2.8}});
    const brep::Body pin = cylinderAlongX(16.0, -36.0, 36.0, 0.0, -55.0);
    const brep::Body clip = toX(brep::makeTorus(13.0, 1.5));

    // The connecting rod: the big end at the origin, the small end at
    // (0, kRod) in y-z, 36 wide along x.
    n = "connecting rod";
    brep::Body rod = alongX(hull({{{0.0, 0.0}, 50.0}, {{0.0, kRod}, 25.0}, {{-43.0, -12.0}, 12.0}, {{43.0, -12.0}, 12.0}}), -18.0, 18.0);
    rod = step(n, "pockets on both faces", rod, [](const brep::Body& x) {
        const std::vector<Vec2> pocket = hull({{{0.0, 80.0}, 15.0}, {{0.0, 165.0}, 10.0}});
        return x - alongX(pocket, 12.0, 20.0) - alongX(pocket, -20.0, -12.0);
    });
    rod = step(n, "big and small end bores", rod, [](const brep::Body& x) {
        return x - cylinderAlongX(35.5, -30.0, 30.0, 0.0, 0.0) - cylinderAlongX(16.5, -30.0, 30.0, 0.0, kRod);
    });
    const brep::Body lower = brep::makeBox({60.0, 140.0, 80.0}, {0.0, 0.0, -40.0});
    brep::Body rodCap = rod & lower;
    rod = step(n, "split off the cap", rod, [&](const brep::Body& x) { return x - lower; });
    const brep::Body rodScrew = gm::upsideDown(screw(10.0, 55.0));

    for (int i = 0; i < 6; ++i) {
        const Vec2 cp = crankPin(i), pp = pistonPin(i);
        const double tilt = toDegrees(std::atan2(-(pp.x - cp.x), pp.y - cp.y));
        const auto place = [&](const brep::Body& b) { return roll(b, tilt).translated({cylX(i), cp.x, cp.y}); };
        add("connecting rod", place(rod), kSteel);
        add("connecting rod cap", place(rodCap), kSteel);
        for (const double y : {-43.0, 43.0}) add("connecting rod screw", place(rodScrew.translated({0.0, y, -24.0})), kBlack);
        const Vec3 top{cylX(i), 0.0, pp.y + 55.0};
        add("piston", piston.translated(top), kAluminium);
        for (const double z : {-12.9, -20.9, -28.9}) add("piston ring", ring.translated(top + Vec3{0.0, 0.0, z}), kBlack);
        add("piston pin", pin.translated(top), kChrome);
        for (const double x : {-37.0, 37.0}) add("circlip", clip.translated(top + Vec3{x, 0.0, -55.0}), kBlack);
    }
}

// ---- the head and the valve train

void head() {
    std::printf("cylinder head\n");
    add("head gasket", [] {
        brep::Body g = brep::makeBox({900.0, 300.0, 2.0}, {420.0, 0.0, kDeck + 1.0});
        for (int i = 0; i < 6; ++i) g = g - brep::makeCylinder(56.0, 10.0).translated({cylX(i), 0.0, kDeck - 5.0});
        return g - cutaway(1000.0, 1020.0);
    }(), kBlack);
    const char* n = "cylinder head";
    brep::Body h = brep::makeBox({900.0, 320.0, kHeadTop - kDeck - 2.0}, {420.0, 0.0, 0.5 * (kDeck + 2.0 + kHeadTop)});
    h = step(n, "valve pockets", h, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < 6; ++i) {
            for (const double dx : {-24.0, 24.0}) {
                for (const double side : {-30.0, 30.0}) y = y - brep::makeCylinder(17.5, 60.0).translated({cylX(i) + dx, side, 1073.0});
            }
        }
        return y;
    });
    h = step(n, "injector bores", h, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < 6; ++i) y = y - brep::makeCylinder(10.0, 140.0).translated({cylX(i), 0.0, 1000.0});
        return y;
    });
    h = step(n, "cutaway window", h, [](const brep::Body& x) { return x - cutaway(1000.0, 1112.0); });
    add("cylinder head", h, kAluminium);

    // Head screws: fourteen by the bulkheads, twelve by the cylinders.
    const brep::Body headScrew = screw(14.0, 150.0), headWasher = gm::washer(7.5, 14.0, 3.0);
    // (those in the cut are left out, so as not to hide the valves)
    const auto inCut = [](double x, double y) { return y < 0.0 && x < 440.0; };
    for (int j = 0; j <= 6; ++j) {
        for (const double y : {-85.0, 85.0}) {
            if (inCut(kPitch * j, y)) continue;
            add("head screw washer", headWasher.translated({kPitch * j, y, kHeadTop}), kSteel);
            add("head screw", headScrew.translated({kPitch * j, y, kHeadTop + 3.0}), kBlack);
        }
    }
    for (int i = 0; i < 6; ++i) {
        for (const double y : {-125.0, 125.0}) {
            if (inCut(cylX(i), y)) continue;
            add("head screw washer", headWasher.translated({cylX(i), y, kHeadTop}), kSteel);
            add("head screw", headScrew.translated({cylX(i), y, kHeadTop + 3.0}), kBlack);
        }
    }
}

void valveTrain() {
    std::printf("valve train\n");
    ++group;
    // Valve, face at z = 0.
    const brep::Body valve = brep::revolve({{0.0, 0.0}, {19.0, 0.0}, {19.0, 1.5}, {17.0, 3.0}, {6.0, 10.0}, {4.0, 16.0}, {4.0, 102.0}, {0.0, 102.0}});
    // The spring: eight coils as a wavy tube, 37 tall.
    std::vector<Vec2> coils{{10.0, 0.0}, {14.5, 0.0}};
    for (int k = 0; k < 8; ++k) {
        const double z = 1.0 + 4.5 * k;
        coils.push_back({14.5, z + 1.2});
        coils.push_back({12.3, z + 2.6});
        coils.push_back({14.5, z + 4.0});
    }
    coils.push_back({14.5, 37.0});
    coils.push_back({10.0, 37.0});
    const brep::Body spring = brep::revolve(coils);
    const brep::Body retainer = brep::revolve({{4.0, 0.0}, {9.0, 0.0}, {15.0, 4.0}, {15.0, 6.0}, {4.0, 6.0}});
    const brep::Body keeper = brep::revolve({{4.0, 0.0}, {6.5, 0.0}, {5.5, 6.0}, {4.0, 6.0}});
    const brep::Body keeperHalf = keeper & brep::makeBox({20.0, 10.0, 10.0}, {0.0, 5.0, 3.0});
    const brep::Body seal = brep::revolve({{4.0, 0.0}, {7.5, 0.0}, {7.5, 6.0}, {4.0, 6.0}});
    const brep::Body tappet = brep::revolve({{0.0, 25.0}, {16.5, 25.0}, {16.5, 0.0}, {14.0, 0.0}, {14.0, 22.0}, {0.0, 22.0}});
    for (int i = 0; i < 6; ++i) {
        for (const double dx : {-24.0, 24.0}) {
            for (const double side : {-30.0, 30.0}) {
                const Vec3 p{cylX(i) + dx, side, 0.0};
                const bool intake = side > 0;
                add(intake ? "intake valve" : "exhaust valve", valve.translated(p + Vec3{0.0, 0.0, kDeck + 2.5}), intake ? kChrome : kHot);
                add("valve stem seal", seal.translated(p + Vec3{0.0, 0.0, 1073.0}), kRubber);
                add("valve spring", spring.translated(p + Vec3{0.0, 0.0, 1073.0}), kSpring);
                add("spring retainer", retainer.translated(p + Vec3{0.0, 0.0, 1110.0}), kSteel);
                add("valve keeper", keeperHalf.translated(p + Vec3{0.0, 0.0, 1110.0}), kBlack);
                add("valve keeper", keeperHalf.rotated(kUp, kPi).translated(p + Vec3{0.0, 0.0, 1110.0}), kBlack);
                add("bucket tappet", tappet.translated(p + Vec3{0.0, 0.0, 1116.0}), kSteel);
            }
        }
    }

    // Two camshafts on the x axis of their own, lobes up for cylinder 1.
    ++group;
    const char* n = "camshaft";
    brep::Body cam = cylinderAlongX(16.0, -95.0, 860.0, 0.0, 0.0);
    cam = step(n, "seven journals", cam, [](const brep::Body& x) {
        brep::Body y = x;
        for (int j = 0; j <= 6; ++j) y = y | cylinderAlongX(22.0, kPitch * j - 12.0, kPitch * j + 12.0, 0.0, 0.0);
        return y;
    });
    cam = step(n, "twelve lobes", cam, [](const brep::Body& x) {
        const std::vector<Vec2> lobe = hull({{{0.0, 0.0}, 20.0}, {{0.0, 9.0}, 11.0}}, 48);
        brep::Body y = x;
        for (int i = 0; i < 6; ++i) {
            for (const double dx : {-24.0, 24.0}) {
                y = y | roll(alongX(lobe, cylX(i) + dx - 9.0, cylX(i) + dx + 9.0), -0.5 * kThrowAngle[i]);
            }
        }
        return y;
    });
    add("intake camshaft", roll(cam, -0.5 * kPhase).translated({0.0, 30.0, kCamZ}), kSteel);
    add("exhaust camshaft", roll(cam, -0.5 * kPhase + 70.0).translated({0.0, -30.0, kCamZ}), kSteel);
    const brep::Body camCap = brep::makeBox({24.0, 52.0, 70.0}, {0.0, 0.0, kHeadTop + 35.0}) - cylinderAlongX(22.0, -20.0, 20.0, 0.0, kCamZ);
    const brep::Body capScrew = screw(8.0, 60.0);
    for (int j = 0; j <= 6; ++j) {
        for (const double side : {-30.0, 30.0}) {
            add("camshaft bearing cap", camCap.translated({kPitch * j, side, 0.0}), kAluminium);
            for (const double dy : {-17.0, 17.0}) add("cap screw", capScrew.translated({kPitch * j, side + dy, kHeadTop + 70.0}), kBlack);
        }
    }

    // The valve cover, cut away over the first three cylinders.
    ++group;
    n = "valve cover";
    brep::Body cover = brep::makeBox({880.0, 220.0, 120.0}, {420.0, 0.0, kHeadTop + 60.0});
    cover = step(n, "round the top edges", cover, [](const brep::Body& x) {
        std::vector<int> top;
        for (const int e : gm::linesAlong(x, kX)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            if (std::abs(x.vertices[static_cast<std::size_t>(edge.start)].z - (kHeadTop + 120.0)) < 1e-6) top.push_back(e);
        }
        return brep::fillet(x, top, 30.0);
    });
    cover = step(n, "hollow it out", cover, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, {0.0, 0.0, -1.0}), 5.0); });
    cover = step(n, "cut away over cylinders 1 to 3", cover, [](const brep::Body& x) {
        return x - brep::makeBox({490.0, 300.0, 200.0}, {195.0, 0.0, kHeadTop + 60.0});
    });
    add("valve cover", cover, kEngine);
    for (int k = 0; k < 6; ++k) add("valve cover screw", screw(8.0, 20.0).translated({500.0 + 64.0 * k, 0.0, kHeadTop + 120.0}), kBlack);
    add("oil filler cap", brep::revolve({{0.0, 0.0}, {30.0, 0.0}, {30.0, 14.0}, {22.0, 22.0}, {0.0, 22.0}}).translated({800.0, 60.0, kHeadTop + 115.0}),
        kAmber);

    // Fuel: a rail on the intake side, a line and an injector per cylinder.
    ++group;
    add("fuel rail", cylinderAlongX(12.0, 40.0, 800.0, 150.0, 1195.0), kSteel);
    for (const double x : {140.0, 420.0, 700.0}) add("fuel rail bracket", brep::makeBox({20.0, 20.0, 64.0}, {x, 150.0, kHeadTop + 32.0}), kSteel);
    const brep::Body injector =
        brep::revolve({{0.0, 0.0}, {4.0, 0.0}, {7.0, 6.0}, {7.0, 70.0}, {12.0, 74.0}, {12.0, 104.0}, {6.0, 110.0}, {0.0, 110.0}});
    for (int i = 0; i < 6; ++i) {
        add("injector", injector.translated({cylX(i), 0.0, 1040.0}), kChrome);
        add("injector clamp", brep::makeBox({20.0, 44.0, 8.0}, {cylX(i), 0.0, 1128.0}), kSteel);
        const brep::Path line = brep::Path({cylX(i), 150.0, 1195.0}, {0.0, -1.0, 0.0}).line(110.0).arc(40.0, kPi / 2.0, {0.0, 0.0, -1.0}).line(5.0);
        add("high pressure line", brep::sweepCircle(4.0, line), kSteel);
    }
}

// ---- the timing gears and the front of the engine

// Where two circles (centre, radius) cross, the one further along +y.
Vec2 crossing(const Vec2& a, double ra, const Vec2& b, double rb) {
    const double d = std::hypot(b.x - a.x, b.y - a.y);
    const double along = (ra * ra - rb * rb + d * d) / (2.0 * d), off = std::sqrt(ra * ra - along * along);
    const Vec2 u{(b.x - a.x) / d, (b.y - a.y) / d}, m{a.x + u.x * along, a.y + u.y * along};
    const Vec2 p{m.x - u.y * off, m.y + u.x * off}, q{m.x + u.y * off, m.y - u.x * off};
    return p.x > q.x ? p : q;
}

// A closed path round circles (centre, radius) in the y-z plane at x, the
// circles in counter-clockwise order, all on its inside.
brep::Path beltPath(const std::vector<std::pair<Vec2, double>>& circles, double x) {
    const std::size_t n = circles.size();
    std::vector<double> normal(n);  // of the tangent from circle i to i + 1, at both ends
    for (std::size_t i = 0; i < n; ++i) {
        const auto& [ci, ri] = circles[i];
        const auto& [cj, rj] = circles[(i + 1) % n];
        const double d = std::hypot(cj.x - ci.x, cj.y - ci.y);
        normal[i] = std::atan2(cj.y - ci.y, cj.x - ci.x) - std::acos((ri - rj) / d);
    }
    const auto on = [&](std::size_t i, double a) {
        const auto& [c, r] = circles[i % n];
        return Vec2{c.x + r * std::cos(a), c.y + r * std::sin(a)};
    };
    const Vec2 start = on(0, normal[0]);
    brep::Path path(at3(x, start), {0.0, -std::sin(normal[0]), std::cos(normal[0])}, kX);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec2 a = on(i, normal[i]), b = on(i + 1, normal[i]);
        path.line(std::hypot(b.x - a.x, b.y - a.y));
        double turn = normal[(i + 1) % n] - normal[i];
        while (turn <= 0.0) turn += 2.0 * kPi;
        while (turn > 2.0 * kPi) turn -= 2.0 * kPi;
        path.arc(circles[(i + 1) % n].second, turn, {0.0, -std::cos(normal[i]), -std::sin(normal[i])});
    }
    return path;
}

// Where the front of the engine has its parts, (y, z).
const Vec2 kCrank{0.0, kZc}, kFanAxis{0.0, 990.0}, kAlternator{-210.0, 960.0}, kTensioner{150.0, 830.0};

void timingGears() {
    std::printf("timing gears\n");
    ++group;
    // Crank 40 teeth, two idlers of 64, a compound idler of 60 and 18, the
    // camshaft gears of 24 meshing with each other: the camshafts turn at
    // half the crank's speed (40/60 x 18/24 = 1/2).
    const Vec2 cam{30.0, kCamZ}, camExhaust{-30.0, kCamZ};
    const Vec2 compound{cam.x + 52.5 * std::cos(radians(-45.0)), cam.y + 52.5 * std::sin(radians(-45.0))};
    const Vec2 idlerA{kCrank.x + 156.0 * std::sin(radians(35.0)), kCrank.y + 156.0 * std::cos(radians(35.0))};
    const Vec2 idlerB = crossing(idlerA, 192.0, compound, 186.0);
    std::printf("  idlers at (%.1f, %.1f), (%.1f, %.1f), (%.1f, %.1f)\n", idlerA.x, idlerA.y, idlerB.x, idlerB.y, compound.x, compound.y);

    const brep::Body crankGear = gm::spurGear("crank gear", 40, 3.0, 25.0, 30.0);
    const brep::Body idler = gm::spurGear("idler gear", 64, 3.0, 25.0, 25.0);
    const brep::Body big = gm::spurGear("compound gear", 60, 3.0, 25.0, 25.0);
    const brep::Body small = gm::spurGear("compound pinion", 18, 2.5, 25.0, 12.0);
    const brep::Body camGear = gm::spurGear("camshaft gear", 24, 2.5, 25.0, 16.0);
    const double r0 = kPhase;
    const double rA = mate(r0, 40, angleOf(kCrank, idlerA), 64);
    const double rB = mate(rA, 64, angleOf(idlerA, idlerB), 64);
    const double rC = mate(rB, 64, angleOf(idlerB, compound), 60);
    const double rS = rC;  // the pinion turns with the gear
    const double rI = mate(rS, 18, angleOf(compound, cam), 24);
    const double rE = mate(rI, 24, angleOf(cam, camExhaust), 24);
    add("crank gear", gearOnX(crankGear, r0, -65.0, kCrank.x, kCrank.y), kSteel);
    add("idler gear", gearOnX(idler, rA, -65.0, idlerA.x, idlerA.y), kSteel);
    add("idler gear", gearOnX(idler, rB, -65.0, idlerB.x, idlerB.y), kSteel);
    add("compound gear", gearOnX(big, rC, -65.0, compound.x, compound.y), kSteel);
    add("compound pinion", gearOnX(small, rS, -90.0, compound.x, compound.y), kBrass);
    add("intake camshaft gear", gearOnX(camGear, rI, -90.0, cam.x, cam.y), kBrass);
    add("exhaust camshaft gear", gearOnX(camGear, rE, -90.0, camExhaust.x, camExhaust.y), kBrass);
    // Hubs, screws, the plate behind them.
    for (const Vec2& c : {idlerA, idlerB, compound}) {
        add("idler hub", cylinderAlongX(c.x == compound.x ? 11.5 : 24.0, -96.0, -38.0, c.x, c.y), kCast);
        add("idler screw", toMinusX(screw(16.0, 40.0)).translated(at3(-96.0, c)), kBlack);
    }
    for (const Vec2& c : {cam, camExhaust}) add("camshaft gear screw", toMinusX(screw(12.0, 30.0)).translated(at3(-95.0, c)), kBlack);
    std::vector<std::pair<Vec2, double>> plate{{kCrank, 85.0}, {idlerA, 115.0}, {idlerB, 115.0}, {compound, 110.0}, {cam, 50.0}, {camExhaust, 50.0}};
    add("gear case back plate", alongX(hull(plate, 48), -38.0, -31.0), kCast);
}

void frontEnd() {
    std::printf("front end\n");
    ++group;
    // Pulleys, x -125..-85.
    const auto pulley = [&](double r, int ribs) {
        std::vector<Vec2> p{{std::min(30.0, 0.5 * r), 0.0}, {r, 0.0}};
        for (int k = 0; k < ribs; ++k) {
            const double z = 6.0 + 7.0 * k;
            p.push_back({r, z});
            p.push_back({r - 4.0, z + 3.5});
        }
        p.push_back({r, 6.0 + 7.0 * ribs});
        p.push_back({r, 40.0});
        p.push_back({std::min(30.0, 0.5 * r), 40.0});
        return toX(brep::revolve(p));
    };
    add("crank pulley", pulley(100.0, 4).translated(at3(-125.0, kCrank)), kCast);
    add("torsional damper", toX(brep::revolve({{30.0, 0.0}, {110.0, 0.0}, {110.0, 30.0}, {30.0, 30.0}})).translated(at3(-160.0, kCrank)), kBlack);
    add("crank nose screw", toMinusX(screw(20.0, 40.0)).translated(at3(-160.0, kCrank)), kBlack);
    add("fan pulley", pulley(65.0, 4).translated(at3(-125.0, kFanAxis)), kCast);
    add("water pump", toX(brep::revolve({{0.0, 0.0}, {60.0, 0.0}, {60.0, 19.0}, {0.0, 19.0}})).translated(at3(-85.0, kFanAxis)), kCast);
    add("alternator pulley", pulley(40.0, 4).translated(at3(-125.0, kAlternator)), kSteel);
    add("tensioner pulley", toX(brep::revolve({{10.0, 0.0}, {35.0, 0.0}, {35.0, 40.0}, {10.0, 40.0}})).translated(at3(-125.0, kTensioner)), kSteel);
    add("tensioner arm", alongX(hull({{kTensioner, 22.0}, {{kTensioner.x - 70.0, kTensioner.y - 60.0}, 26.0}}), -85.0, -70.0), kCast);
    // The alternator.
    add("alternator", toX(brep::revolve({{0.0, 0.0}, {60.0, 0.0}, {70.0, 12.0}, {70.0, 110.0}, {60.0, 125.0}, {0.0, 125.0}})).translated(at3(-85.0, kAlternator)),
        kAluminium);
    add("alternator bracket", brep::makeBox({20.0, 80.0, 120.0}, {-40.0, -165.0, 900.0}), kCast);

    // The belt: one sweep round the four pulleys.
    {
        const std::vector<std::pair<Vec2, double>> round{{kCrank, 103.0}, {kTensioner, 38.0}, {kFanAxis, 68.0}, {kAlternator, 43.0}};
        const brep::Path path = beltPath(round, -105.0);
        brep::Body belt = step("drive belt", "sweep round four pulleys", brep::Body{}, [&](const brep::Body&) {
            return brep::sweep({{-12.0, -3.0}, {12.0, -3.0}, {12.0, 3.0}, {-12.0, 3.0}}, path);
        });
        if (!belt.faces.empty()) add("drive belt", belt, kRubber);
    }

    // The fan on a spacer, eight blades pitched 30 degrees.
    add("fan spacer", cylinderAlongX(25.0, -262.0, -125.0, kFanAxis.x, kFanAxis.y), kSteel);
    add("fan hub", toX(brep::revolve({{0.0, 0.0}, {70.0, 0.0}, {70.0, 38.0}, {0.0, 38.0}})).translated(at3(-300.0, kFanAxis)), kBlack);
    const brep::Body blade = brep::makeBox({4.0, 80.0, 200.0}, {0.0, 0.0, 170.0}).rotated(kUp, radians(30.0));
    for (int k = 0; k < 8; ++k) add("fan blade", roll(blade, 45.0 * k).translated(at3(-281.0, kFanAxis)), kBlack);
}

// ---- manifolds, turbocharger, exhaust

void airAndExhaust() {
    std::printf("air and exhaust\n");
    ++group;
    const char* n = "intake manifold";
    brep::Body plenum = brep::makeBox({820.0, 80.0, 100.0}, {440.0, 230.0, 1060.0});
    plenum = step(n, "round the long edges R25", plenum, [](const brep::Body& x) { return brep::fillet(x, gm::linesAlong(x, kX), 25.0); });
    plenum = step(n, "six runners", plenum, [](const brep::Body& x) {
        brep::Body y = x;
        for (int i = 0; i < 6; ++i) y = y | cylinderAlongY(22.0, 160.0, 192.0, cylX(i), 1060.0);
        return y;
    });
    add("intake manifold", plenum, kAluminium);
    for (int i = 0; i < 6; ++i) {
        for (const double dz : {-32.0, 32.0}) add("manifold screw", toY(screw(8.0, 25.0)).translated({cylX(i), 172.0, 1060.0 + dz}), kBlack);
    }

    // The exhaust: six runners bending into a collector.
    for (int i = 0; i < 6; ++i) {
        add("exhaust flange", brep::makeBox({70.0, 12.0, 70.0}, {cylX(i), -166.0, 1060.0}), kHot);
        for (const double dz : {-25.0, 25.0}) {
            add("exhaust stud nut", gm::hexNut(5.0, 13.0, 7.0).rotated(kX, kPi / 2.0).translated({cylX(i) - 25.0, -172.0, 1060.0 + dz}), kBlack);
        }
        const brep::Path runner = brep::Path({cylX(i), -172.0, 1060.0}, {0.0, -1.0, 0.0}).line(13.0).arc(50.0, kPi / 2.0, kX).line(45.0);
        add("exhaust runner", brep::sweepCircle(26.0, runner), kHot);
    }
    add("exhaust collector", cylinderAlongX(38.0, 100.0, 870.0, -235.0, 1060.0), kHot);
    add("collector end cap", cylinderAlongX(38.0, 90.0, 100.0, -235.0, 1060.0), kHot);
    add("turbine inlet elbow",
        brep::sweepCircle(38.0, brep::Path({870.0, -235.0, 1060.0}, kX).arc(70.0, kPi / 2.0, kUp).line(25.0)), kHot);

    // The turbocharger on x: turbine, bearing housing, compressor with its
    // wheel in sight down the inlet.
    ++group;
    const Vec3 turbo{920.0, -235.0, 1230.0};
    add("turbine housing", toX(brep::makeTorus(75.0, 40.0) | brep::makeCylinder(75.0, 40.0).translated({0.0, 0.0, -20.0})).translated(turbo + Vec3{20.0, 0.0, 0.0}),
        kHot);
    add("bearing housing",
        toX(brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {45.0, 10.0}, {38.0, 10.0}, {38.0, 50.0}, {45.0, 50.0}, {45.0, 60.0}, {0.0, 60.0}})).translated(turbo + Vec3{40.0, 0.0, 0.0}),
        kCast);
    add("compressor housing",
        toX(brep::revolve({{0.0, 0.0}, {120.0, 0.0}, {125.0, 20.0}, {120.0, 45.0}, {90.0, 60.0}, {50.0, 68.0}, {50.0, 110.0}, {42.0, 110.0}, {42.0, 30.0}, {0.0, 30.0}}))
            .translated(turbo + Vec3{100.0, 0.0, 0.0}),
        kAluminium);
    n = "compressor wheel";
    brep::Body wheel = brep::revolve({{0.0, 0.0}, {30.0, 0.0}, {12.0, 35.0}, {0.0, 35.0}});
    wheel = step(n, "ten blades", wheel, [](const brep::Body& x) {
        const brep::Body wedge =
            brep::extrude({{0.0, 0.0}, {38.0 * std::cos(radians(-2.0)), 38.0 * std::sin(radians(-2.0))}, {38.0 * std::cos(radians(2.0)), 38.0 * std::sin(radians(2.0))}},
                          28.0)
                .translated({0.0, 0.0, 2.0});
        brep::Body y = x;
        for (int k = 0; k < 10; ++k) y = y | wedge.rotated(kUp, radians(36.0 * k));
        return y;
    });
    add("compressor wheel", toX(wheel).translated(turbo + Vec3{130.0, 0.0, 0.0}), kAluminium);
    add("compressor nut", toX(gm::hexNut(4.0, 14.0, 8.0)).translated(turbo + Vec3{165.0, 0.0, 0.0}), kBrass);
    for (const double x : {60.0, 100.0}) add("v-band clamp", toX(brep::makeTorus(50.0, 6.0)).translated(turbo + Vec3{x, 0.0, 0.0}), kSteel);

    // Charge air over the top to the intake, the downpipe up to the muffler.
    // (into the end of the intake manifold).
    const brep::Path charge = brep::Path({1065.0, -235.0, 1340.0}, kUp)
                                  .line(30.0)
                                  .arc(80.0, kPi / 2.0, kY)
                                  .line(310.0)
                                  .arc(80.0, kPi / 2.0, {0.0, 0.0, -1.0})
                                  .line(230.0)
                                  .arc(80.0, kPi / 2.0, kX * -1.0)
                                  .line(135.0);
    add("charge air pipe", brep::sweepCircle(32.0, charge), kAluminium);
    add("hose clamp", brep::makeTorus(34.0, 4.0).translated({1065.0, -235.0, 1352.0}), kSteel);
    add("hose clamp", toX(brep::makeTorus(34.0, 4.0)).translated({870.0, 235.0, 1060.0}), kSteel);
    const brep::Path down = brep::Path({940.0, -235.0, 1345.0}, kUp).line(105.0).arc(100.0, kPi / 2.0, kX).line(90.0);
    add("downpipe", brep::sweepCircle(36.0, down), kHot);
    add("muffler", toX(brep::revolve({{0.0, 0.0}, {60.0, 0.0}, {120.0, 40.0}, {120.0, 560.0}, {60.0, 600.0}, {0.0, 600.0}})).translated({1130.0, -235.0, 1550.0}),
        kCast);
    for (const double x : {1230.0, 1500.0}) {
        add("muffler strap", toX(brep::revolve({{120.0, 0.0}, {128.0, 0.0}, {128.0, 40.0}, {120.0, 40.0}})).translated({x - 20.0, -235.0, 1550.0}), kSteel);
        // standing on the top of the generator frame, out of the opened quarter
        add("muffler post", brep::makeBox({50.0, 50.0, 480.0}, {x, 60.0, 1220.0}), kSkid);
        add("muffler arm", brep::makeBox({40.0, 345.0, 30.0}, {x, -97.5, 1445.0}), kSkid);
    }
    const brep::Path tail = brep::Path({1730.0, -235.0, 1550.0}, kX).line(40.0).arc(80.0, kPi / 2.0, kUp).line(250.0);
    add("tail pipe", brep::sweepCircle(36.0, tail), kHot);
    add("rain cap", brep::makeBox({90.0, 90.0, 6.0}, {1850.0, -235.0, 1883.0}), kBlack);

    // The air filter, behind the compressor inlet, held by an arm off the post.
    add("inlet hose", cylinderAlongX(46.0, 1135.0, 1195.0, -235.0, 1230.0), kRubber);
    add("air filter",
        toX(brep::revolve({{0.0, 0.0}, {60.0, 0.0}, {110.0, 30.0}, {110.0, 270.0}, {90.0, 300.0}, {0.0, 300.0}})).translated({1190.0, -235.0, 1230.0}), kBlack);
    add("air filter strap", toX(brep::revolve({{110.0, 0.0}, {116.0, 0.0}, {116.0, 30.0}, {110.0, 30.0}})).translated({1385.0, -235.0, 1230.0}), kSteel);
    add("air filter arm", brep::makeBox({30.0, 180.0, 30.0}, {1400.0, -30.0, 1230.0}), kSkid);
    add("air filter arm post", brep::makeBox({30.0, 30.0, 250.0}, {1400.0, 60.0, 1110.0}), kSkid);
}

// ---- lubrication, flywheel, starter

void oilAndFlywheel() {
    std::printf("oil and flywheel\n");
    ++group;
    const char* n = "oil pan";
    brep::Body pan = brep::makeBox({860.0, 270.0, 220.0}, {420.0, 0.0, 480.0});
    pan = step(n, "round the bottom edges", pan, [](const brep::Body& x) {
        std::vector<int> bottom;
        for (const int e : gm::linesAlong(x, kX)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            if (std::abs(x.vertices[static_cast<std::size_t>(edge.start)].z - 370.0) < 1e-6) bottom.push_back(e);
        }
        return brep::fillet(x, bottom, 40.0);
    });
    pan = step(n, "hollow it out", pan, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 5.0); });
    pan = step(n, "flange", pan, [](const brep::Body& x) {
        return x | brep::extrude(rectangle(-25.0, -155.0, 865.0, 155.0), 12.0, {rectangle(-7.0, -132.0, 847.0, 132.0)}).translated({0.0, 0.0, 578.0});
    });
    pan = step(n, "cutaway", pan, [](const brep::Body& x) { return x - cutaway(360.0, 600.0); });
    add("oil pan", pan, kEngine);
    const brep::Body panScrew = gm::upsideDown(screw(8.0, 25.0));
    for (int k = 0; k < 9; ++k) {
        for (const double y : {-145.0, 145.0}) {
            const double x = -15.0 + 108.75 * k;
            if (y < 0.0 && x < 440.0) continue;  // in the cut
            add("oil pan screw", panScrew.translated({x, y, 578.0}), kBlack);
        }
    }
    add("drain plug", toY(gm::hexNut(4.0, 22.0, 12.0)).translated({700.0, 135.0, 400.0}), kBlack);
    add("dipstick tube", brep::makeCylinder(6.0, 400.0).translated({560.0, 165.0, 600.0}), kSteel);
    add("dipstick handle", toY(brep::makeTorus(15.0, 3.5)).translated({560.0, 165.0, 1018.0}), kAmber);
    add("oil filter head", brep::makeBox({80.0, 40.0, 80.0}, {660.0, 190.0, 700.0}), kCast);
    add("oil filter", toY(brep::revolve({{0.0, 0.0}, {50.0, 0.0}, {50.0, 130.0}, {40.0, 140.0}, {0.0, 140.0}})).translated({660.0, 210.0, 700.0}), kBlue);
    add("oil cooler", brep::makeBox({300.0, 25.0, 120.0}, {350.0, 182.5, 740.0}), kCast);
    for (int k = 0; k < 12; ++k) add("oil cooler fin", brep::makeBox({4.0, 20.0, 110.0}, {212.5 + 25.0 * k, 205.0, 740.0}), kCast);

    // Flywheel with its ring gear, the housing, the starter.
    ++group;
    add("flywheel", toX(brep::revolve({{40.0, 0.0}, {185.0, 0.0}, {185.0, 45.0}, {150.0, 45.0}, {150.0, 30.0}, {70.0, 30.0}, {70.0, 45.0}, {40.0, 45.0}}))
                        .translated({890.0, 0.0, kZc}),
        kCast);
    {
        brep::Body ring = brep::extrude(gm::gearOutline(128, 3.0, false), 20.0);
        ring = step("flywheel ring gear", "bore", ring, [](const brep::Body& x) { return x - brep::makeCylinder(185.0, 30.0).translated({0.0, 0.0, -5.0}); });
        add("flywheel ring gear", gearOnX(ring, 0.0, 905.0, 0.0, kZc), kSteel);
    }
    const brep::Body fwScrew = screw(12.0, 30.0);
    for (int k = 0; k < 8; ++k) {
        const double a = radians(22.5 + 45.0 * k);
        add("flywheel screw", toX(fwScrew).translated({935.0, 55.0 * std::cos(a), kZc + 55.0 * std::sin(a)}), kBlack);
    }
    add("drive plate", cylinderAlongX(230.0, 935.0, 945.0, 0.0, kZc), kSteel);
    const brep::Body bell = toX(brep::revolve(
        {{240.0, 0.0}, {275.0, 0.0}, {275.0, 10.0}, {262.0, 10.0}, {320.0, 72.0}, {345.0, 72.0}, {345.0, 90.0}, {308.0, 90.0}, {250.0, 10.0}, {240.0, 10.0}}));
    add("flywheel housing", bell.translated({870.0, 0.0, kZc}), kEngine);
    const brep::Body bellScrew = screw(10.0, 30.0);
    for (int k = 0; k < 16; ++k) {
        const double a = radians(11.25 + 22.5 * k);
        add("flywheel housing screw", toX(bellScrew).translated({960.0, 330.0 * std::cos(a), kZc + 330.0 * std::sin(a)}), kBlack);
    }
    // The starter beside the block, its pinion in the ring gear.
    const Vec2 starter{-208.5, kZc};
    add("starter motor", toX(brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {55.0, 15.0}, {55.0, 200.0}, {45.0, 215.0}, {0.0, 215.0}})).translated(at3(640.0, starter)),
        kBlack);
    add("starter solenoid", cylinderAlongX(28.0, 660.0, 820.0, starter.x - 20.0, starter.y + 75.0), kBlack);
    add("starter nose", cylinderAlongX(40.0, 855.0, 885.0, starter.x, starter.y), kAluminium);
    add("starter pinion", gearOnX(gm::spurGear("starter pinion", 11, 3.0, 20.0, 6.0), toothAt(0.0, 11, true), 905.0, starter.x, starter.y), kSteel);
}

// ---- the generator

const double kGenX0 = 1000.0, kGenX1 = 1560.0;

// The quarter opened in the film: towards -y, above the axis.
brep::Body quarter(double x0, double x1) { return brep::makeBox({x1 - x0, 420.0, 420.0}, {0.5 * (x0 + x1), -210.0, kZc + 210.0}); }

void generator() {
    std::printf("generator\n");
    ++group;
    add("adapter ring", toX(brep::revolve({{300.0, 0.0}, {350.0, 0.0}, {350.0, 40.0}, {300.0, 40.0}})).translated({960.0, 0.0, kZc}), kGenerator);
    // The frame: a tube with cooling fins all round, opened at one quarter.
    std::vector<Vec2> frame{{305.0, 0.0}, {360.0, 0.0}, {360.0, 15.0}, {330.0, 15.0}};
    for (double z = 40.0; z + 20.0 < kGenX1 - kGenX0 - 15.0; z += 40.0) {
        for (const Vec2& p : {Vec2{330.0, z}, Vec2{350.0, z}, Vec2{350.0, z + 8.0}, Vec2{330.0, z + 8.0}}) frame.push_back(p);
    }
    const double length = kGenX1 - kGenX0;
    for (const Vec2& p : {Vec2{330.0, length - 15.0}, Vec2{360.0, length - 15.0}, Vec2{360.0, length}, Vec2{305.0, length}}) frame.push_back(p);
    brep::Body body = toX(brep::revolve(frame)).translated({kGenX0, 0.0, kZc});
    body = step("generator frame", "quarter cut away", body, [](const brep::Body& x) { return x - quarter(kGenX0 - 10.0, kGenX1 + 10.0); });
    add("generator frame", body, kGenerator);
    for (int k = 0; k < 24; ++k) {
        const double a = 7.5 + 15.0 * k;
        if (a > 88.0 && a < 182.0) continue;  // in the opened quarter
        for (const double x : {kGenX0, kGenX1}) {
            const brep::Body s = x < 1200.0 ? toMinusX(screw(10.0, 30.0)) : toX(screw(10.0, 30.0));
            add("frame flange screw", s.translated({x, 345.0 * std::cos(radians(a)), kZc + 345.0 * std::sin(radians(a))}), kBlack);
        }
    }
    for (const double x : {1100.0, 1500.0}) {
        for (const double side : {-1.0, 1.0}) add("generator foot", brep::makeBox({80.0, 80.0, 170.0}, {x, side * 290.0, 385.0}), kGenerator);
    }

    // Two hundred stator laminations of 2.5 mm, 48 slots, opened like the frame.
    ++group;
    const char* n = "stator lamination";
    brep::Body lam = toX(brep::revolve({{200.0, 0.0}, {305.0, 0.0}, {305.0, 2.5}, {200.0, 2.5}}));
    lam = step(n, "forty-eight slots", lam, [](const brep::Body& x) {
        brep::Body y = x;
        const brep::Body slot = brep::makeBox({20.0, 40.0, 10.0}, {2.5, 215.0, 0.0});
        for (int k = 0; k < 48; ++k) y = y - roll(slot, 3.75 + 7.5 * k);
        return y;
    });
    lam = step(n, "quarter cut away", lam, [](const brep::Body& x) { return x - quarter(-10.0, 15.0).translated({0.0, 0.0, -kZc}); });
    for (int k = 0; k < 200; ++k) add("stator lamination", lam.translated({1020.0 + 2.5 * k, 0.0, kZc}), kLamination);

    // Windings: a copper bar in each slot outside the opened quarter, a loop
    // at each end from one slot to the slot six on.
    ++group;
    const auto opened = [](double degreesAt) {
        const double a = std::fmod(degreesAt + 360.0, 360.0);
        return a > 88.0 && a < 182.0;
    };
    const brep::Body bar = brep::makeBox({520.0, 30.0, 8.0}, {1270.0, 217.0, 0.0});
    for (int k = 0; k < 48; ++k) {
        const double a = 3.75 + 7.5 * k;
        if (opened(a)) continue;
        add("winding bar", roll(bar, a).translated({0.0, 0.0, kZc}), kCopper);
    }
    for (int k = 0; k < 48; k += 2) {
        const double a = 3.75 + 7.5 * k, b = a + 45.0;
        if (opened(a) || opened(b)) continue;
        const Vec3 p{0.0, 217.0 * std::cos(radians(a)), kZc + 217.0 * std::sin(radians(a))};
        const Vec3 q{0.0, 217.0 * std::cos(radians(b)), kZc + 217.0 * std::sin(radians(b))};
        const Vec3 across = q - p;
        const double chord = across.length();
        for (const double end : {-1.0, 1.0}) {
            const Vec3 from{end > 0 ? 1530.0 : 1010.0, p.y, p.z};
            const brep::Path loop = brep::Path(from, kX * end)
                                        .line(10.0)
                                        .arc(25.0, kPi / 2.0, across.normalized())
                                        .line(chord - 50.0)
                                        .arc(25.0, kPi / 2.0, kX * -end)
                                        .line(10.0);
            add("end winding", brep::sweepCircle(5.0, loop), kCopper);
        }
    }

    // The rotor: four salient poles, a hundred laminations, a field coil on
    // each pole, the shaft, the fan.
    ++group;
    std::vector<Vec2> poles;
    for (int p = 0; p < 4; ++p) {
        const double c = radians(45.0 + 90.0 * p);
        const auto put = [&](double u, double v) { poles.push_back({u * std::cos(c) - v * std::sin(c), u * std::sin(c) + v * std::cos(c)}); };
        const double hub = std::asin(55.0 / 90.0);
        put(90.0 * std::cos(hub), -55.0);
        put(160.0, -55.0);
        put(170.0 * std::cos(radians(-40.0)), 170.0 * std::sin(radians(-40.0)));
        for (int k = 0; k <= 16; ++k) {
            const double a = radians(-40.0 + 5.0 * k);
            put(192.0 * std::cos(a), 192.0 * std::sin(a));
        }
        put(170.0 * std::cos(radians(40.0)), 170.0 * std::sin(radians(40.0)));
        put(160.0, 55.0);
        put(90.0 * std::cos(hub), 55.0);
        for (int k = 1; k < 6; ++k) {
            const double a = hub + (kPi / 2.0 - 2.0 * hub) * k / 6.0;
            put(90.0 * std::cos(a), 90.0 * std::sin(a));
        }
    }
    std::vector<Vec2> shaftHole;
    for (int k = 0; k < 48; ++k) shaftHole.push_back({60.0 * std::cos(-2.0 * kPi * k / 48), 60.0 * std::sin(-2.0 * kPi * k / 48)});
    const brep::Body rotorLam = alongX(poles, 0.0, 2.5, {shaftHole});
    for (int k = 0; k < 200; ++k) add("rotor lamination", rotorLam.translated({1020.0 + 2.5 * k, 0.0, kZc}), kLamination);
    const brep::Body coil = brep::makeBox({512.0, 150.0, 50.0}, {1270.0, 0.0, 120.0}) - brep::makeBox({504.0, 113.0, 60.0}, {1270.0, 0.0, 120.0});
    for (int p = 0; p < 4; ++p) add("field coil", roll(coil, 45.0 + 90.0 * p - 90.0).translated({0.0, 0.0, kZc}), kCopper);
    add("generator shaft",
        toX(brep::revolve({{0.0, 0.0}, {50.0, 0.0}, {50.0, 60.0}, {60.0, 60.0}, {60.0, 690.0}, {50.0, 690.0}, {50.0, 755.0}, {0.0, 755.0}})).translated({945.0, 0.0, kZc}),
        kSteel);
    n = "generator fan";
    // (inside the windings' end loops, between the rotor and the bracket)
    brep::Body fan = cylinderAlongX(150.0, 0.0, 6.0, 0.0, 0.0);
    fan = step(n, "twelve blades", fan, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y | roll(brep::makeBox({27.0, 6.0, 65.0}, {16.5, 0.0, 112.5}), 30.0 * k);
        return y;
    });
    fan = step(n, "bore", fan, [](const brep::Body& x) { return x - cylinderAlongX(60.0, -10.0, 50.0, 0.0, 0.0); });
    add("generator fan", fan.translated({1528.0, 0.0, kZc}), kSteel);

    // The far end: bracket, exciter cover, terminal box.
    ++group;
    add("end bracket", toX(brep::revolve({{70.0, 0.0}, {360.0, 0.0}, {360.0, 15.0}, {110.0, 60.0}, {70.0, 60.0}})).translated({kGenX1, 0.0, kZc}), kGenerator);
    add("exciter cover", toX(brep::revolve({{170.0, 0.0}, {180.0, 0.0}, {180.0, 80.0}, {0.0, 80.0}, {0.0, 72.0}, {170.0, 72.0}})).translated({1620.0, 0.0, kZc}),
        kGenerator);
    for (int k = 0; k < 8; ++k) add("exciter cover slat", roll(brep::makeBox({60.0, 30.0, 8.0}, {1660.0, 0.0, 184.0}), 22.5 + 45.0 * k).translated({0.0, 0.0, kZc}), kBlack);
    add("terminal box", brep::makeBox({300.0, 120.0, 260.0}, {1300.0, 400.0, 690.0}), kGenerator);
    add("terminal box lid", brep::makeBox({290.0, 10.0, 250.0}, {1300.0, 465.0, 690.0}), kGenerator);
    for (const double x : {1170.0, 1300.0, 1430.0}) {
        for (const double z : {575.0, 805.0}) add("lid screw", toY(screw(6.0, 12.0)).translated({x, 470.0, z}), kBlack);
    }
    const brep::Body gland = toX(brep::revolve({{0.0, 0.0}, {22.0, 0.0}, {22.0, 14.0}, {16.0, 20.0}, {16.0, 40.0}, {0.0, 40.0}}));
    for (const double y : {350.0, 380.0, 410.0}) {
        add("cable gland", gland.scaled(0.6).translated({1450.0, y, 650.0}), kBlack);
        const brep::Path cable = brep::Path({1474.0, y, 650.0}, kX).line(226.0).arc(100.0, kPi / 2.0, kUp).line(250.0);
        add("power cable", brep::sweepCircle(9.0, cable), kRubber);
    }
}

// ---- cooling

void radiator() {
    std::printf("radiator\n");
    ++group;
    const double x0 = -470.0, x1 = -400.0, z0 = 620.0, z1 = 1360.0;
    for (const double row : {-452.0, -418.0}) {
        for (int k = 0; k < 31; ++k) add("radiator tube", brep::makeBox({28.0, 3.0, z1 - z0}, {row, -330.0 + 22.0 * k, 0.5 * (z0 + z1)}), kCore);
    }
    for (int k = 0; k < 184; ++k) add("radiator fin", brep::makeBox({66.0, 680.0, 0.8}, {0.5 * (x0 + x1), 0.0, z0 + 2.0 + 4.0 * k}), kTank);
    const char* n = "radiator tank";
    brep::Body tank = brep::makeBox({90.0, 700.0, 70.0}, {0.5 * (x0 + x1), 0.0, 35.0});
    tank = step(n, "round the long edges R20", tank, [](const brep::Body& x) { return brep::fillet(x, gm::linesAlong(x, kY), 20.0); });
    add("radiator top tank", tank.translated({0.0, 0.0, z1}), kBrass);
    add("radiator bottom tank", tank.translated({0.0, 0.0, z0 - 70.0}), kBrass);
    for (const double side : {-1.0, 1.0}) {
        add("radiator side frame", brep::makeBox({90.0, 12.0, z1 - z0 + 140.0}, {0.5 * (x0 + x1), side * 356.0, 0.5 * (z0 + z1)}), kBlack);
        add("radiator post", brep::makeBox({40.0, 30.0, 350.0}, {0.5 * (x0 + x1), side * 340.0, 375.0}), kSkid);
    }
    add("filler neck", brep::makeCylinder(25.0, 40.0).translated({-435.0, 250.0, z1 + 70.0}), kBrass);
    add("radiator cap", brep::revolve({{0.0, 0.0}, {34.0, 0.0}, {34.0, 10.0}, {20.0, 18.0}, {0.0, 18.0}}).translated({-435.0, 250.0, z1 + 110.0}), kBlack);
    // Hoses: the bottom one straight to the block, the top one up from the
    // thermostat and over to the top tank.
    add("thermostat housing", brep::makeBox({50.0, 50.0, 40.0}, {0.0, 135.0, kHeadTop + 20.0}), kAluminium);
    add("bottom hose", cylinderAlongX(22.0, -400.0, -30.0, 110.0, 590.0), kRubber);
    {
        const double r = 60.0, s = std::sin(kPi / 4.0);
        const double l = (1395.0 - 1303.0 - 2.0 * r * (1.0 - s)) / s;
        const brep::Path top = brep::Path({0.0, 135.0, kHeadTop + 40.0}, kUp)
                                   .line(80.0)
                                   .arc(r, kPi / 2.0, kX * -1.0)
                                   .arc(r, kPi / 4.0, kUp)
                                   .line(l)
                                   .arc(r, kPi / 4.0, kX * -1.0)
                                   .line(395.0 - 60.0 - 2.0 * r * s - l * s);
        add("top hose", brep::sweepCircle(22.0, top), kRubber);
    }
    for (const Vec3& p : {Vec3{-390.0, 110.0, 590.0}, Vec3{-50.0, 110.0, 590.0}}) add("hose clamp", toX(brep::makeTorus(24.0, 3.0)).translated(p), kSteel);
    // The fan shroud and guard.
    add("fan shroud", brep::makeBox({10.0, 720.0, 760.0}, {-365.0, 0.0, 990.0}) - cylinderAlongX(285.0, -380.0, -350.0, kFanAxis.x, kFanAxis.y), kBlack);
    add("shroud ring", toX(brep::revolve({{285.0, 0.0}, {292.0, 0.0}, {292.0, 60.0}, {285.0, 60.0}})).translated(at3(-360.0, kFanAxis)), kBlack);
    for (const double r : {80.0, 130.0, 180.0, 230.0, 280.0}) add("fan guard ring", toX(brep::makeTorus(r, 3.0)).translated(at3(-235.0, kFanAxis)), kSteel);
    for (int k = 0; k < 8; ++k) add("fan guard spoke", roll(brep::makeBox({6.0, 4.0, 210.0}, {0.0, 0.0, 180.0}), 22.5 + 45.0 * k).translated(at3(-235.0, kFanAxis)), kSteel);
}

// ---- the skid, mounts, panel, batteries

void skid() {
    std::printf("skid\n");
    const double x0 = -600.0, x1 = 1900.0;
    add("drip tray", brep::makeBox({x1 - x0, 940.0, 10.0}, {0.5 * (x0 + x1), 0.0, -5.0}), kBlack);
    for (const double side : {-1.0, 1.0}) {
        std::vector<Vec2> c{{-470.0, 0.0}, {-370.0, 0.0}, {-370.0, 12.0}, {-458.0, 12.0}, {-458.0, 188.0}, {-370.0, 188.0}, {-370.0, 200.0}, {-470.0, 200.0}};
        if (side > 0) {
            for (Vec2& p : c) p.x = -p.x;
        }
        brep::Body channel = alongX(c, x0, x1);
        channel = step("skid channel", "lifting holes", channel, [&](const brep::Body& x) {
            brep::Body y = x;
            for (const double hx : {-520.0, 1820.0}) y = y - cylinderAlongY(30.0, side > 0 ? 440.0 : -490.0, side > 0 ? 490.0 : -440.0, hx, 100.0);
            return y;
        });
        add("skid channel", channel, kSkid);
    }
    for (const double x : {-450.0, 110.0, 1100.0, 1500.0, 1800.0}) {
        add("skid cross member",
            alongY({{x - 40.0, 40.0}, {x + 40.0, 40.0}, {x + 40.0, 50.0}, {x - 30.0, 50.0}, {x - 30.0, 190.0}, {x + 40.0, 190.0}, {x + 40.0, 200.0}, {x - 40.0, 200.0}},
                   -458.0, 458.0),
            kSkid);
    }
    // Each cross member bolted through the channel webs.
    const brep::Body skidScrew = screw(16.0, 40.0);
    const brep::Body skidNut = gm::hexNut(8.0, 24.0, 13.0);
    for (const double x : {-450.0, 110.0, 1100.0, 1500.0, 1800.0}) {
        for (const double side : {-1.0, 1.0}) {
            for (const double dx : {-22.0, 22.0}) {
                for (const double z : {80.0, 160.0}) {
                    // head outside the web, pointing out; nut inside
                    add("skid screw", skidScrew.rotated(kX, side * -kPi / 2.0).translated({x + dx, side * 470.0, z}), kBlack);
                    add("skid nut", skidNut.rotated(kX, side * kPi / 2.0).translated({x + dx, side * 458.0, z}), kBlack);
                }
            }
        }
    }
    // Rubber mounts: four under the engine, four under the generator.
    ++group;
    const brep::Body base = brep::makeBox({160.0, 160.0, 10.0}, {0.0, 0.0, 5.0});
    const brep::Body rubber = brep::revolve({{0.0, 10.0}, {55.0, 10.0}, {55.0, 20.0}, {45.0, 50.0}, {55.0, 80.0}, {55.0, 90.0}, {0.0, 90.0}});
    const brep::Body top = brep::makeBox({120.0, 120.0, 10.0}, {0.0, 0.0, 95.0});
    const brep::Body baseScrew = screw(12.0, 20.0);
    const auto mount = [&](const Vec3& at) {
        add("mount base plate", base.translated(at), kBlack);
        add("rubber mount", rubber.translated(at), kRubber);
        add("mount top plate", top.translated(at), kBlack);
        for (const double dx : {-62.0, 62.0}) {
            for (const double dy : {-62.0, 62.0}) add("mount screw", baseScrew.translated(at + Vec3{dx, dy, 10.0}), kBlack);
        }
    };
    for (const double side : {-1.0, 1.0}) {
        add("engine mount pedestal", brep::makeBox({80.0, 80.0, 290.0}, {110.0, side * 280.0, 345.0}), kSkid);
        mount({110.0, side * 280.0, 490.0});
        add("engine mount bracket", brep::makeBox({100.0, 180.0, 40.0}, {110.0, side * 240.0, 610.0}), kEngine);
        add("engine mount gusset", brep::makeBox({12.0, 100.0, 120.0}, {110.0, side * 200.0, 690.0}), kEngine);
        for (const double x : {1100.0, 1500.0}) mount({x, side * 290.0, 200.0});
    }
}

void panelAndBatteries() {
    std::printf("panel and batteries\n");
    ++group;
    for (const double y : {-250.0, 250.0}) add("panel post", brep::makeBox({60.0, 60.0, 1100.0}, {1800.0, y, 750.0}), kSkid);
    const char* n = "control panel";
    brep::Body panel = brep::makeBox({60.0, 840.0, 500.0}, {1800.0, 0.0, 1250.0});
    panel = step(n, "round the upright edges R8", panel, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 8.0); });
    add("control panel", panel, kPanel);
    add("panel door", brep::makeBox({10.0, 800.0, 460.0}, {1835.0, 0.0, 1250.0}), kPanel);
    add("display", brep::makeBox({6.0, 240.0, 160.0}, {1843.0, -200.0, 1360.0}), kBlack);
    add("display glass", brep::makeBox({3.0, 220.0, 140.0}, {1847.0, -200.0, 1360.0}), kBlue);
    const brep::Body gauge = toX(brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {45.0, 14.0}, {0.0, 14.0}}));
    for (int k = 0; k < 4; ++k) {
        add("gauge", gauge.translated({1840.0, 40.0 + 100.0 * k, 1380.0}), kBlack);
        add("gauge face", toX(brep::makeCylinder(38.0, 2.0)).translated({1854.0, 40.0 + 100.0 * k, 1380.0}), kPanel);
    }
    const Vec3 colours[5] = {kGreen, kRed, kAmber, kBlue, kBlack};
    for (int k = 0; k < 5; ++k) add("push button", toX(brep::makeCylinder(16.0, 22.0)).translated({1840.0, -300.0 + 80.0 * k, 1160.0}), colours[k]);
    add("emergency stop collar", toX(brep::makeCylinder(42.0, 10.0)).translated({1840.0, 250.0, 1160.0}), kAmber);
    add("emergency stop", toX(brep::revolve({{0.0, 0.0}, {34.0, 0.0}, {34.0, 18.0}, {26.0, 26.0}, {0.0, 26.0}})).translated({1850.0, 250.0, 1160.0}), kRed);
    add("door handle", brep::makeBox({30.0, 30.0, 140.0}, {1855.0, 360.0, 1250.0}), kBlack);
    add("circuit breaker", brep::makeBox({50.0, 120.0, 140.0}, {1865.0, 130.0, 1090.0}), kBlack);
    add("breaker handle", brep::makeBox({30.0, 20.0, 50.0}, {1900.0, 130.0, 1100.0}), kRed);

    // Two batteries on a tray, a cable to the starter.
    add("battery tray", brep::makeBox({260.0, 200.0, 10.0}, {-150.0, -360.0, 205.0}), kBlack);
    const brep::Body terminal = brep::makeCylinder(9.0, 18.0);
    for (const double x : {-210.0, -90.0}) {
        add("battery", brep::makeBox({110.0, 180.0, 220.0}, {x, -360.0, 320.0}), kBattery);
        add("battery lid", brep::makeBox({114.0, 184.0, 14.0}, {x, -360.0, 437.0}), kBlack);
        add("battery terminal +", terminal.translated({x - 30.0, -420.0, 444.0}), kRed);
        add("battery terminal -", terminal.translated({x + 30.0, -420.0, 444.0}), kBlack);
        for (int k = 0; k < 3; ++k) add("cell cap", brep::makeCylinder(10.0, 8.0).translated({x, -330.0 + 30.0 * k, 444.0}), kAmber);
    }
    add("battery link", brep::makeBox({70.0, 12.0, 6.0}, {-150.0, -420.0, 465.0}), kRed);
    const brep::Path cable = brep::Path({-240.0, -420.0, 462.0}, kUp)
                                 .line(20.0)
                                 .arc(60.0, kPi / 2.0, kX)
                                 .line(800.0)
                                 .arc(60.0, kPi / 2.0, kY)
                                 .line(30.0)
                                 .arc(60.0, kPi / 2.0, kUp)
                                 .line(30.0);
    add("starter cable", brep::sweepCircle(9.0, cable), kRed);
}

// ---- showing it

// The parts but those whose names contain any of `words`: to see past
// what stands in front.
std::vector<Painted> without(const std::vector<Painted>& painted, std::initializer_list<const char*> words) {
    std::vector<Painted> kept;
    for (std::size_t i = 0; i < items.size(); ++i) {
        bool out = false;
        for (const char* w : words) out = out || items[i].name.find(w) != std::string::npos;
        if (!out) kept.push_back(painted[i]);
    }
    return kept;
}
const std::initializer_list<const char*> kFront{"radiator", "fan blade", "fan hub", "fan spacer", "fan guard", "shroud", "hose", "filler"};
// In front of the compressor inlet, seen from the far end.
const std::initializer_list<const char*> kInlet{"air filter", "inlet hose", "panel", "display", "gauge", "push button", "emergency", "breaker", "door handle", "power cable"};
const std::initializer_list<const char*> kExhaust{"exhaust runner", "exhaust flange", "exhaust stud", "collector", "turbine inlet"};

// ---- the film of the making

void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across, std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];
    std::snprintf(text, sizeof text, "#原创直列六缸柴油发电机组 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    showcase::record(text, 4.5, {});

    making.record();

    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:底座、缸体、曲轴连杆活塞、缸盖与配气机构、正时齿轮、前端皮带、进排气与增压器、油底壳与飞轮、发电机、散热器、控制柜", items.size());
    std::vector<Painted> inOrder;
    for (const std::size_t i : assemblyOrder()) inOrder.push_back(painted[i]);
    showcase::record(text, 32.0, inOrder, true);

    // Close looks; the exhaust and, at the front, the radiator and fan stand
    // aside where they would hide what is shown.
    const std::vector<Painted> open = without(painted, kFront), inside = without(painted, kExhaust);
    showcase::record("★ 高光:剖开前三缸:缸套、带三道环的活塞、剖分式连杆、六拐曲轴和平衡块,曲柄按 1-5-3-6-2-4 发火顺序错开(排气歧管暂时移开)", 6.0, inside);
    aim({230.0, -60.0, 780.0}, 1150.0, -100.0, 8.0);
    showcase::record("★ 高光:缸盖剖视窗里的 24 气门:气门、弹簧、弹簧座、锁片、挺柱,上面两根凸轮轴", 6.0, inside);
    aim({210.0, -30.0, 1080.0}, 720.0, -95.0, 6.0);
    showcase::record("★ 高光:七个正时齿轮,曲轴 40 齿 → 惰轮 64 → 64 → 双联 60/18 → 凸轮轴 24,两根凸轮轴的齿轮互相啮合,转速正好是曲轴的一半", 7.0, open);
    aim({-60.0, 30.0, 920.0}, 760.0, -20.0, 12.0);
    showcase::record("★ 高光:一条多楔带一次扫掠绕过曲轴、张紧轮、风扇和充电发电机四个带轮", 5.5, open);
    aim({-105.0, -30.0, 830.0}, 820.0, -35.0, 14.0);
    showcase::record("★ 高光:增压器:涡轮壳、中间壳、压气机壳;从进口看进去是 10 片叶片的叶轮(空滤和进气软管暂时移开)", 6.0, without(painted, kInlet));
    aim({1060.0, -235.0, 1230.0}, 560.0, -150.0, 12.0);
    showcase::record("★ 高光:发电机剖开四分之一:200 片定子冲片、铜绕组、200 片转子冲片叠成的四极转子", 6.0, painted);
    aim({1290.0, -120.0, 740.0}, 1150.0, -105.0, 34.0);
    showcase::record("散热器:两排共 62 根扁管、184 片散热片,上下水室,风扇护罩", 5.0, painted);
    aim({-430.0, 0.0, 990.0}, 1300.0, -30.0, 14.0);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "genset", painted, text);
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
    try {
        making.watch();
        skid();
        ++group;
        block();
        ++group;
        crankshaft();
        pistonsAndRods();
        ++group;
        head();
        valveTrain();
        timingGears();
        frontEnd();
        airAndExhaust();
        oilAndFlywheel();
        generator();
        radiator();
        panelAndBatteries();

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
        brep::writeStep(bodies, directory + "/genset.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        if (exportForRender(meshes, directory + "/genset_render")) return 0;
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        writeStlBinary(all, directory + "/genset.stl");
        std::printf("[%6.1f s] wrote genset.step and genset.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.45 * std::max(box.second.x - box.first.x, box.second.y - box.first.y);
        const Shadow shadow = castShadow(painted, -10.0);
        const auto view = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation,
                              const std::vector<Painted>* parts = nullptr) {
            writePng(picture(parts ? *parts : painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        const std::vector<Painted> inside = without(painted, kExhaust), open = without(painted, kFront);
        view("genset.png", middle, across, -58.0, 22.0);
        view("genset_high.png", middle, across, -35.0, 45.0);
        view("genset_side.png", middle, across, 120.0, 20.0);
        view("genset_cutaway.png", {230.0, -60.0, 800.0}, 1250.0, -100.0, 10.0, &inside);
        view("genset_valves.png", {210.0, -30.0, 1080.0}, 760.0, -95.0, 6.0, &inside);
        view("genset_gears.png", {-60.0, 30.0, 920.0}, 800.0, -20.0, 12.0, &open);
        const std::vector<Painted> intoInlet = without(painted, kInlet);
        view("genset_turbo.png", {1060.0, -235.0, 1230.0}, 600.0, -150.0, 12.0, &intoInlet);
        view("genset_generator.png", {1290.0, -120.0, 740.0}, 1200.0, -105.0, 34.0);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 1400.0});
            makeAssemblyFilm(directory, "genset", painted, assemblyOrder(), from, middle, across, 60.0, -80.0, -40.0, 24.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "genset", painted, -10.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

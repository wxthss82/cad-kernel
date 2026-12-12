// An original robot cell, every part an exact B-Rep solid: a six-axis
// industrial robot (a slewing ring of 110 teeth driven by a pinion, a
// turret with shoulder cheeks, a pocketed lower arm with a gas spring and a
// dress pack of cables, an elbow, a forearm that rolls, a wrist fork, a
// parallel gripper holding a gear), a conveyor of T-slot profiles with
// thirty rollers carrying pallets of gears, a turntable driven through a
// ring gear, a control cabinet with a light tower, and a mesh fence. Seven
// of the joints and drives are the servo gear motor of cad_gearmotor (in
// gearmotor.hpp), scaled to size: some two thousand parts.
//
//   cad_robot_cell <out directory>
//
// Writes robot_cell.step, robot_cell.stl, pictures and two films (the cell
// put together, and going round it).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <string>
#include <vector>

#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/render.hpp"
#include "assembly_kit.hpp"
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
const Vec3 kRobot{0.95, 0.47, 0.08}, kRobotDark{0.22, 0.23, 0.25}, kSteel{0.62, 0.64, 0.68}, kChrome{0.86, 0.87, 0.90},
    kBlack{0.13, 0.135, 0.15}, kAluminium{0.76, 0.78, 0.81}, kFence{0.95, 0.80, 0.10}, kMesh{0.18, 0.19, 0.21},
    kCabinet{0.80, 0.81, 0.78}, kRed{0.85, 0.10, 0.10}, kAmber{0.98, 0.65, 0.05}, kGreen{0.15, 0.70, 0.25},
    kBlue{0.15, 0.35, 0.75}, kBrass{0.83, 0.65, 0.30}, kRubber{0.08, 0.08, 0.09}, kPallet{0.30, 0.45, 0.60},
    kFloorMark{0.95, 0.85, 0.10};

// ---- the making, for the film: the main parts, the names of their steps,
// and the moments the film slows down for: (part, step); an empty step is
// the start.

Making making{{
    {"robot pedestal", "机器人底座", "旋转出带台阶的空心圆柱", {0.95, 0.47, 0.08}},
    {"slewing ring", "J1 回转齿圈", "拉伸出 110 个渐开线齿", {0.62, 0.64, 0.68}},
    {"turret", "转座", "旋转出轴承座圈", {0.95, 0.47, 0.08}},
    {"lower arm", "大臂", "两端圆弧包络成锥形臂", {0.95, 0.47, 0.08}},
    {"elbow", "肘部", "两段圆弧包络出外形", {0.95, 0.47, 0.08}},
    {"forearm", "小臂", "连接法兰圆盘", {0.95, 0.47, 0.08}},
    {"wrist", "手腕", "J5 轴毂", {0.95, 0.47, 0.08}},
    {"gripper body", "夹爪本体", "一块方料", {0.76, 0.78, 0.81}},
    {"gripper jaw", "夹指", "一块指板", {0.22, 0.23, 0.25}},
    {"table", "转台台面", "直径 490 的圆盘", {0.62, 0.64, 0.68}},
    {"gear blank", "转台上的齿坯", "拉伸出 40 个渐开线齿", {0.83, 0.65, 0.30}},
              },
              {
    {"eight ribs", "合并八条加强筋"},
    {"chamfer the top", "顶面外圆倒角"},
    {"chamfer every tooth edge", "每条齿边倒角"},
    {"bore", "镗出内孔"},
    {"chamfer the bore", "内孔倒角"},
    {"platform", "合并平台(四角倒圆 R90)"},
    {"two cheeks", "合并两侧肩板,J2 轴座成形"},
    {"bore for axis 2", "镗出 J2 轴孔"},
    {"lightening holes", "两侧打减重孔"},
    {"pockets on both sides", "两侧铣出减重槽"},
    {"bores and lightening holes", "镗两端轴孔,再打两个减重孔"},
    {"roll bearing housing", "合并 J4 轴承座"},
    {"bore for axis 3", "镗出 J3 轴孔"},
    {"chamfer the housing", "轴承座外圆倒角"},
    {"tube", "合并管身"},
    {"fork", "合并腕部叉架"},
    {"bores for axis 5", "镗出 J5 轴孔"},
    {"bolt holes in the flange", "法兰上钻 12 个螺栓孔"},
    {"chamfer the flange", "法兰倒角"},
    {"body and flange", "合并本体与工具法兰"},
    {"round the edges R12", "四条长棱倒圆 R12"},
    {"ports", "钻两个气口"},
    {"carriage", "合并滑座"},
    {"chamfer the tip", "指尖倒角"},
    {"eight T-slots", "铣出八条 T 形槽"},
              },
              {
    {"slewing ring", ""},        {"robot pedestal", "eight ribs"}, {"turret", "two cheeks"},
    {"lower arm", "pockets on both sides"}, {"forearm", "bolt holes in the flange"}, {"table", "eight T-slots"},
    {"gear blank", ""},
              }};

// ---- the gear motor, scaled and placed

std::vector<gm::Part> motorParts;

// A gear motor scaled by s with the end of its output shaft at `end`, the
// shaft pointing along `shaft`, its terminal box towards `box`.
void drive(const std::string& name, double s, const Vec3& end, const Vec3& shaft, const Vec3& box) {
    const Vec3 z = shaft.normalized();
    const Vec3 x = (box - z * dot(box, z)).normalized() * -1.0;
    const Mat4 m = basis(x, cross(z, x), z, end) * S(s) * T({0.0, 0.0, -520.0});
    for (const gm::Part& p : motorParts) {
        if (p.name.find("foot") != std::string::npos) continue;
        add(name + ": " + p.name, p.body.transformed(m), p.colour);
    }
}

brep::Body screw(double scale, double length) { return gm::capScrew(4.0 * scale, length, 6.5 * scale, 8.0 * scale, 6.0 * scale); }

// ---- the robot

// Joint angles (degrees) of the pose it is shown in, and the frames of the
// links: axis 1 vertical, 2 and 3 along y of their links, 4 along x, 5
// along y, 6 along x.
const double q1 = 25.0, q2 = 15.0, q3 = 20.0, q4 = 0.0, q5 = 30.0, q6 = 0.0;
const Mat4 F1 = R(kUp, q1);
const Mat4 F2 = F1 * T({250.0, 0.0, 900.0}) * R(kY, q2);
const Mat4 F3 = F2 * T({0.0, 0.0, 1150.0}) * R(kY, q3);
const Mat4 F4 = F3 * T({0.0, 0.0, 200.0}) * R(kX, q4);
const Mat4 F5 = F4 * T({1250.0, 0.0, 0.0}) * R(kY, q5);
const Mat4 F6 = F5 * T({200.0, 0.0, 0.0}) * R(kX, q6);

void robot() {
    std::printf("robot\n");
    // The foot: a floor plate with twelve anchors, a ribbed pedestal.
    const char* n = "robot floor plate";
    brep::Body plate = brep::makeBox({900.0, 900.0, 40.0}, {0.0, 0.0, 20.0});
    plate = step(n, "round the corners R80", plate, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 80.0); });
    plate = step(n, "anchor holes", plate, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(13.0, 60.0).translated(gm::polar(390.0, 15.0 + 30.0 * k, -10.0));
        return y;
    });
    add("robot floor plate", plate, kRobotDark);
    const brep::Body anchor = screw(3.0, 60.0), anchorWasher = gm::washer(13.5, 26.0, 4.0);
    for (int k = 0; k < 12; ++k) {
        const double a = 15.0 + 30.0 * k;
        add("anchor washer", gm::at(anchorWasher, a, gm::polar(390.0, a, 40.0)), kSteel);
        add("anchor bolt", gm::at(anchor, a, gm::polar(390.0, a, 44.0)), kBlack);
    }
    n = "robot pedestal";
    brep::Body pedestal = brep::revolve({{150.0, 40.0}, {340.0, 40.0}, {340.0, 100.0}, {300.0, 100.0}, {300.0, 420.0}, {150.0, 420.0}});
    pedestal = step(n, "eight ribs", pedestal, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) y = y | gm::at(brep::makeBox({40.0, 24.0, 300.0}, {310.0, 0.0, 250.0}), 22.5 + 45.0 * k, {});
        return y;
    });
    pedestal = step(n, "chamfer the top", pedestal, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 300.0, 420.0), 4.0); });
    add("robot pedestal", pedestal, kRobot);

    // Axis 1: a slewing ring of 110 teeth on the turret, driven by a pinion
    // of 16 on the shaft of a gear motor standing behind the pedestal.
    ++group;
    const double ringAt = toothAt(180.0 - q1, 110, false);
    const brep::Body ring = gm::spurGear("slewing ring", 110, 6.0, 40.0, 230.0);
    add("slewing ring", ring.rotated(kUp, radians(ringAt)).transformed(F1).translated({0.0, 0.0, 420.0}), kSteel);
    const brep::Body pinion = gm::spurGear("axis 1 pinion", 16, 6.0, 40.0, 0.75 * 18.0);
    add("axis 1 pinion", pinion.rotated(kUp, radians(toothAt(0.0, 16, true))).translated({-378.0, 0.0, 420.0}), kSteel);
    drive("axis 1 drive", 0.75, {-378.0, 0.0, 440.0}, kUp, {-1.0, 0.0, 0.0});

    // The turret: a hub, a platform, two cheeks carrying axis 2.
    ++group;
    n = "turret";
    brep::Body turret = brep::revolve({{230.0, 460.0}, {330.0, 460.0}, {330.0, 540.0}, {230.0, 540.0}});
    turret = step(n, "platform", turret, [](const brep::Body& x) {
        brep::Body p = brep::makeBox({620.0, 560.0, 70.0}, {120.0, 0.0, 570.0});
        p = brep::fillet(p, uprightLines(p), 90.0);
        return x | p;
    });
    turret = step(n, "two cheeks", turret, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double side : {-1.0, 1.0}) {
            const double y0 = side > 0 ? 180.0 : -260.0;
            y = y | brep::makeBox({320.0, 80.0, 330.0}, {250.0, y0 + 40.0, 735.0}) | cylinderAlongY(180.0, y0, y0 + 80.0, 250.0, 900.0);
        }
        return y;
    });
    turret = step(n, "bore for axis 2", turret, [](const brep::Body& x) { return x - cylinderAlongY(100.0, -300.0, 300.0, 250.0, 900.0); });
    turret = step(n, "lightening holes", turret, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double side : {-1.0, 1.0}) y = y - cylinderAlongY(55.0, side > 0 ? 170.0 : -270.0, side > 0 ? 270.0 : -170.0, 250.0, 690.0);
        return y;
    });
    add("turret", turret.transformed(F1), kRobot);
    drive("axis 2 drive", 1.0, F1.transformPoint({250.0, -120.0, 900.0}), F1.transformVector(kY), F1.transformVector({-1.0, 0.0, 0.0}));
    // A gas spring that carries the arm's weight.
    {
        const Vec3 a = F1.transformPoint({-120.0, -310.0, 640.0}), b = F2.transformPoint({-120.0, -310.0, 520.0});
        const double length = (b - a).length();
        const Mat4 m = along(a, b - a, F1.transformVector(kX));
        add("gas spring tube", brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {45.0, 0.62 * length}, {0.0, 0.62 * length}}).transformed(m), kRobotDark);
        add("gas spring rod", brep::revolve({{0.0, 0.6 * length}, {20.0, 0.6 * length}, {20.0, length}, {0.0, length}}).transformed(m), kChrome);
        // Lugs: one on the turret platform, one on the side of the arm.
        add("gas spring lug", brep::makeBox({80.0, 90.0, 55.0}, {-120.0, -305.0, 632.5}).transformed(F1), kRobotDark);
        add("gas spring lug", brep::makeBox({80.0, 130.0, 70.0}, {-120.0, -205.0, 520.0}).transformed(F2), kRobotDark);
        for (const Vec3& at : {a, b}) {
            add("gas spring eye", brep::makeCylinder(30.0, 90.0).translated({0.0, 0.0, -45.0}).transformed(along(at, F1.transformVector(kY), F1.transformVector(kX))),
                kSteel);
        }
    }

    // The lower arm: a tapered link, pocketed on both sides.
    ++group;
    n = "lower arm";
    brep::Body lower = alongY(hull({{{0.0, 0.0}, 175.0}, {{0.0, 1150.0}, 150.0}}), -150.0, 150.0);
    lower = step(n, "pockets on both sides", lower, [](const brep::Body& x) {
        const std::vector<Vec2> pocket = hull({{{0.0, 300.0}, 95.0}, {{0.0, 880.0}, 80.0}});
        return x - alongY(pocket, 125.0, 160.0) - alongY(pocket, -160.0, -125.0);
    });
    lower = step(n, "bores and lightening holes", lower, [](const brep::Body& x) {
        brep::Body y = x - cylinderAlongY(90.0, -200.0, 200.0, 0.0, 0.0) - cylinderAlongY(75.0, -200.0, 200.0, 0.0, 1150.0);
        for (const double z : {430.0, 750.0}) y = y - cylinderAlongY(45.0, -200.0, 200.0, 0.0, z);
        return y;
    });
    add("lower arm", lower.transformed(F2), kRobot);
    add("axis 2 shaft", cylinderAlongY(90.0, -175.0, 175.0, 0.0, 0.0).transformed(F2), kSteel);
    // The dress pack: three cables up the back of the arm, strapped down.
    {
        const double offsets[3] = {-38.0, 0.0, 38.0}, radii[3] = {16.0, 12.0, 12.0};
        for (int k = 0; k < 3; ++k) {
            const Vec3 start = F2.transformPoint({-200.0, offsets[k], 150.0});
            const brep::Path path =
                brep::Path(start, F2.transformVector(kUp)).line(860.0).arc(150.0, radians(70.0), F2.transformVector(kX)).line(60.0);
            add("cable " + std::to_string(k + 1), brep::sweepCircle(radii[k], path), k == 0 ? kBlack : kRubber);
        }
        for (const double z : {250.0, 500.0, 750.0, 950.0}) {
            add("cable strap", brep::makeBox({10.0, 120.0, 30.0}, {-221.0, 0.0, z}).transformed(F2), kSteel);
            add("strap bracket", brep::makeBox({50.0, 24.0, 30.0}, {-150.0, 72.0, z}).transformed(F2), kSteel);
        }
    }

    // The elbow, with axis 3 and the roll drive behind it.
    ++group;
    n = "elbow";
    // Its front is flat where the roll bearing housing stands on it.
    brep::Body elbow = alongY(hull({{{0.0, 0.0}, 160.0}, {{20.0, 200.0}, 150.0}, {{200.0, 30.0}, 0.0}, {{200.0, 370.0}, 0.0}}), -130.0, 130.0);
    elbow = step(n, "roll bearing housing", elbow, [](const brep::Body& x) { return x | cylinderAlongX(150.0, 200.0, 300.0, 0.0, 200.0); });
    elbow = step(n, "bore for axis 3", elbow, [](const brep::Body& x) { return x - cylinderAlongY(75.0, -200.0, 200.0, 0.0, 0.0); });
    elbow = step(n, "chamfer the housing", elbow, [](const brep::Body& x) { return brep::chamfer(x, circlesAtX(x, 150.0, 300.0), 4.0); });
    add("elbow", elbow.transformed(F3), kRobot);
    drive("axis 3 drive", 0.85, F3.transformPoint({0.0, 110.0, 0.0}), F3.transformVector(kY * -1.0), F3.transformVector(kX * -1.0));
    drive("axis 4 drive", 0.6, F3.transformPoint({-120.0, 0.0, 200.0}), F3.transformVector(kX), F3.transformVector(kUp));

    // The forearm: a flange bolted to the roll bearing, a tube, a cable
    // conduit, the wrist fork.
    ++group;
    n = "forearm";
    brep::Body fore = cylinderAlongX(160.0, 300.0, 330.0, 0.0, 0.0);
    fore = step(n, "tube", fore, [](const brep::Body& x) { return x | cylinderAlongX(115.0, 325.0, 1080.0, 0.0, 0.0); });
    fore = step(n, "fork", fore, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double side : {-1.0, 1.0}) {
            const double y0 = side > 0 ? 90.0 : -130.0;
            y = y | brep::makeBox({300.0, 40.0, 140.0}, {1150.0, y0 + 20.0, 0.0}) | cylinderAlongY(85.0, y0, y0 + 40.0, 1250.0, 0.0);
        }
        return y;
    });
    fore = step(n, "bores for axis 5", fore, [](const brep::Body& x) { return x - cylinderAlongY(45.0, -200.0, 200.0, 1250.0, 0.0); });
    fore = step(n, "bolt holes in the flange", fore, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) {
            const double a = radians(15.0 + 30.0 * k);
            y = y - cylinderAlongX(6.5, 290.0, 340.0, 140.0 * std::cos(a), 140.0 * std::sin(a));
        }
        return y;
    });
    fore = step(n, "chamfer the flange", fore, [](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAtX(x, 160.0, 300.0), circlesAtX(x, 160.0, 330.0)), 3.0);
    });
    add("forearm", fore.transformed(F4), kRobot);
    {
        const brep::Body flangeScrew = screw(1.3, 30.0).rotated(kY, kPi / 2.0);
        for (int k = 0; k < 12; ++k) {
            const double a = radians(15.0 + 30.0 * k);
            add("forearm flange screw", flangeScrew.translated({330.0, 140.0 * std::cos(a), 140.0 * std::sin(a)}).transformed(F4), kBlack);
        }
        add("cable conduit", cylinderAlongX(28.0, 420.0, 980.0, 0.0, 160.0).transformed(F4), kRubber);
        for (const double x : {480.0, 920.0}) add("conduit bracket", brep::makeBox({30.0, 40.0, 60.0}, {x, 0.0, 120.0}).transformed(F4), kSteel);
    }
    drive("axis 5 drive", 0.42, F4.transformPoint({1250.0, -100.0, 0.0}), F4.transformVector(kY), F4.transformVector(kUp));

    // The wrist and the tool flange.
    ++group;
    n = "wrist";
    brep::Body wrist = cylinderAlongY(80.0, -88.0, 88.0, 0.0, 0.0);
    wrist = step(n, "body and flange", wrist, [](const brep::Body& x) {
        return x | brep::makeBox({240.0, 176.0, 140.0}, {60.0, 0.0, 0.0}) | cylinderAlongX(85.0, 180.0, 200.0, 0.0, 0.0);
    });
    wrist = step(n, "chamfer the flange", wrist, [](const brep::Body& x) { return brep::chamfer(x, circlesAtX(x, 85.0, 200.0), 2.0); });
    add("wrist", wrist.transformed(F5), kRobot);
    add("axis 5 shaft", cylinderAlongY(45.0, -135.0, 135.0, 0.0, 0.0).transformed(F5), kSteel);

    // The gripper: an adapter, a body on two guide rods, two jaws, a gear
    // held between them.
    ++group;
    add("gripper adapter", cylinderAlongX(85.0, 0.0, 15.0, 0.0, 0.0).transformed(F6), kAluminium);
    n = "gripper body";
    brep::Body body = brep::makeBox({100.0, 240.0, 110.0}, {65.0, 0.0, 0.0});
    body = step(n, "round the edges R12", body, [](const brep::Body& x) { return brep::fillet(x, gm::linesAlong(x, kX), 12.0); });
    body = step(n, "ports", body, [](const brep::Body& x) {
        return x - brep::makeCylinder(6.0, 30.0).translated({45.0, -40.0, 40.0}) - brep::makeCylinder(6.0, 30.0).translated({85.0, 40.0, 40.0});
    });
    add("gripper body", body.transformed(F6), kAluminium);
    for (const double z : {-32.0, 32.0}) add("guide rod", cylinderAlongY(9.0, -150.0, 150.0, 65.0, z).transformed(F6), kChrome);
    const brep::Body fitting = brep::revolve({{0.0, 0.0}, {8.0, 0.0}, {8.0, 10.0}, {5.0, 10.0}, {5.0, 25.0}, {0.0, 25.0}});
    for (const double py : {-40.0, 40.0}) add("air fitting", fitting.translated({py < 0 ? 45.0 : 85.0, py, 55.0}).transformed(F6), kBrass);
    for (const double side : {-1.0, 1.0}) {
        n = "gripper jaw";
        const double y0 = side > 0 ? 40.0 : -62.0;
        brep::Body jaw = brep::makeBox({135.0, 22.0, 90.0}, {182.5, y0 + 11.0, 0.0});
        jaw = step(n, "carriage", jaw, [&](const brep::Body& x) { return x | brep::makeBox({50.0, 40.0, 100.0}, {140.0, y0 + 11.0 + side * 30.0, 0.0}); });
        jaw = step(n, "chamfer the tip", jaw, [](const brep::Body& x) {
            std::vector<int> tip;
            for (const int e : brep::sharpEdges(x)) {
                const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
                const Vec3 a = x.vertices[static_cast<std::size_t>(edge.start)], b = x.vertices[static_cast<std::size_t>(edge.end)];
                if (std::abs(a.x - 250.0) < 1e-6 && std::abs(b.x - 250.0) < 1e-6) tip.push_back(e);
            }
            return brep::chamfer(x, tip, 4.0);
        });
        add("gripper jaw", jaw.transformed(F6), kRobotDark);
    }
    const brep::Body held = gm::spurGear("held gear", 20, 3.0, 76.0, 10.0);
    add("gear in the gripper", held.translated({0.0, 0.0, -38.0}).rotated(kX, -kPi / 2.0).translated({205.0, 0.0, 0.0}).transformed(F6), kBrass);
}

// ---- the conveyor

// An aluminium profile w wide and h tall with T-slots every 40 mm, as a
// polygon centred on the origin; and its bores.
std::vector<Vec2> tSlotProfile(double w, double h) {
    std::vector<Vec2> out;
    const auto slot = [&](const Vec2& at, const Vec2& in, const Vec2& along) {
        // In from `at`: an opening of 10, an undercut of 20, 12 deep.
        const auto p = [&](double a, double d) { return Vec2{at.x + along.x * a + in.x * d, at.y + along.y * a + in.y * d}; };
        for (const Vec2& q : {p(-5.0, 0.0), p(-5.0, 4.0), p(-10.0, 4.0), p(-10.0, 12.0), p(10.0, 12.0), p(10.0, 4.0), p(5.0, 4.0), p(5.0, 0.0)}) {
            out.push_back(q);
        }
    };
    const auto side = [&](const Vec2& a, const Vec2& b, const Vec2& in) {
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        const Vec2 along{(b.x - a.x) / length, (b.y - a.y) / length};
        out.push_back(a);
        const int slots = static_cast<int>(std::round(length / 40.0));
        for (int k = 0; k < slots; ++k) {
            const double t = (k + 0.5) * length / slots;
            slot({a.x + along.x * t, a.y + along.y * t}, in, along);
        }
    };
    const double x = 0.5 * w, z = 0.5 * h;
    side({-x, -z}, {x, -z}, {0.0, 1.0});
    side({x, -z}, {x, z}, {-1.0, 0.0});
    side({x, z}, {-x, z}, {0.0, -1.0});
    side({-x, z}, {-x, -z}, {1.0, 0.0});
    return out;
}
std::vector<std::vector<Vec2>> tSlotBores(double w, double h) {
    std::vector<std::vector<Vec2>> holes;
    const int n = static_cast<int>(std::round(h / w));
    for (int k = 0; k < n; ++k) {
        const double z = -0.5 * h + (k + 0.5) * h / n;
        std::vector<Vec2> hole;
        for (int i = 0; i < 24; ++i) hole.push_back({7.0 * std::cos(2.0 * kPi * i / 24), z + 7.0 * std::sin(2.0 * kPi * i / 24)});
        holes.push_back(hole);
    }
    return holes;
}
std::vector<Vec2> shifted(std::vector<Vec2> p, double dx, double dz) {
    for (Vec2& q : p) q = {q.x + dx, q.y + dz};
    return p;
}
std::vector<std::vector<Vec2>> shifted(std::vector<std::vector<Vec2>> h, double dx, double dz) {
    for (auto& p : h) p = shifted(p, dx, dz);
    return h;
}

const double kConveyorX0 = 1400.0, kConveyorX1 = 2000.0, kConveyorY0 = -1250.0, kConveyorY1 = 2450.0, kRollerZ = 830.0;

void conveyor() {
    std::printf("conveyor\n");
    ++group;
    // Legs with levelling feet, cross braces.
    const std::vector<Vec2> leg = tSlotProfile(80.0, 80.0);
    for (const double y : {-1100.0, 600.0, 2300.0}) {
        for (const double x : {kConveyorX0, kConveyorX1}) {
            add("conveyor leg", brep::extrude(leg, 690.0, tSlotBores(80.0, 80.0)).translated({x, y, 70.0}), kAluminium);
            add("levelling foot pad", brep::revolve({{0.0, 0.0}, {45.0, 0.0}, {45.0, 12.0}, {30.0, 18.0}, {0.0, 18.0}}).translated({x, y, 0.0}), kRubber);
            add("levelling foot screw", brep::makeCylinder(10.0, 52.0).translated({x, y, 18.0}), kChrome);
            add("levelling foot nut", gm::hexNut(10.0, 30.0, 12.0).translated({x, y, 40.0}), kSteel);
        }
        add("conveyor brace", alongX(tSlotProfile(80.0, 80.0), kConveyorX0 + 40.0, kConveyorX1 - 40.0, tSlotBores(80.0, 80.0)).translated({0.0, y, 300.0}),
            kAluminium);
    }
    // The side profiles, 80 x 160.
    for (const double x : {kConveyorX0, kConveyorX1}) {
        add("conveyor side profile",
            alongY(shifted(tSlotProfile(80.0, 160.0), x, 840.0), kConveyorY0, kConveyorY1, shifted(tSlotBores(80.0, 160.0), x, 840.0)), kAluminium);
        for (const double y : {kConveyorY0 - 10.0, kConveyorY1}) add("end cap", brep::makeBox({80.0, 10.0, 160.0}, {x, y + 5.0, 840.0}), kBlack);
    }
    // Angle brackets where the legs meet the sides.
    const brep::Body bracket = alongY({{0.0, 0.0}, {60.0, 0.0}, {60.0, 8.0}, {8.0, 8.0}, {8.0, 60.0}, {0.0, 60.0}}, -20.0, 20.0);
    for (const double y : {-1100.0, 600.0, 2300.0}) {
        for (const double x : {kConveyorX0, kConveyorX1}) {
            const double out = x < 1700.0 ? -1.0 : 1.0;  // the bracket sits on the outer face of the leg, under the side
            add("angle bracket", bracket.rotated(kUp, out > 0 ? kPi : 0.0).translated({x + out * 40.0, y + 60.0, 700.0}), kSteel);
        }
    }
    // Thirty rollers on shafts.
    const brep::Body roller = brep::revolve({{8.5, 0.0}, {27.0, 0.0}, {30.0, 3.0}, {30.0, 497.0}, {27.0, 500.0}, {8.5, 500.0}}).rotated(kY, kPi / 2.0);
    const brep::Body shaft = brep::revolve({{0.0, 0.0}, {8.0, 0.0}, {8.0, 560.0}, {0.0, 560.0}}).rotated(kY, kPi / 2.0);
    for (int k = 0; k < 30; ++k) {
        const double y = kConveyorY0 + 70.0 + 120.0 * k;
        add("roller", roller.translated({kConveyorX0 + 50.0, y, kRollerZ}), kChrome);
        add("roller shaft", shaft.translated({kConveyorX0 + 20.0, y, kRollerZ}), kSteel);
    }
    // Guide rails along both sides.
    for (const double x : {kConveyorX0 + 46.0, kConveyorX1 - 46.0}) {
        add("guide rail", brep::makeBox({6.0, kConveyorY1 - kConveyorY0 - 40.0, 50.0}, {x, 0.5 * (kConveyorY0 + kConveyorY1), 905.0}), kBlue);
    }
    // The drive: a gear motor on the far side, its shaft in the last roller.
    const double driveY = kConveyorY0 + 70.0 + 120.0 * 29;
    drive("conveyor drive", 0.55, {kConveyorX1 + 45.0, driveY, kRollerZ}, kX * -1.0, kUp);
    add("torque arm", brep::makeBox({12.0, 160.0, 220.0}, {kConveyorX1 + 120.0, driveY - 60.0, 700.0}), kSteel);
    // A light curtain by the place the robot picks from.
    for (const double x : {kConveyorX0 - 60.0, kConveyorX1 + 60.0}) {
        const double in = x < 1700.0 ? 1.0 : -1.0;
        add("sensor post", brep::extrude(tSlotProfile(40.0, 40.0), 500.0).translated({x, 500.0, 840.0}), kAluminium);
        add("sensor head", brep::makeBox({30.0, 40.0, 60.0}, {x + in * 35.0, 500.0, 1200.0}), kAmber);
        add("sensor lens", cylinderAlongX(10.0, x + in * 50.0 - (in < 0 ? 5.0 : 0.0), x + in * 50.0 + (in > 0 ? 5.0 : 0.0), 500.0, 1200.0), kRed);
    }

    // Pallets with gears on them; the one under the gripper empty.
    ++group;
    const brep::Body gear = gm::spurGear("workpiece gear", 30, 4.0, 30.0, 15.0);
    for (const double y : {-950.0, -350.0, 250.0, 800.0, 1450.0, 2050.0}) {
        brep::Body pallet = brep::makeBox({480.0, 400.0, 30.0}, {1700.0, y, 875.0});
        pallet = step("pallet", "locating holes", pallet, [&](const brep::Body& x) {
            brep::Body p = x;
            for (const double dx : {-200.0, 200.0}) p = p - brep::makeCylinder(10.0, 40.0).translated({1700.0 + dx, y + 160.0, 850.0});
            return p;
        });
        add("pallet", pallet, kPallet);
        if (std::abs(y - 800.0) > 1.0) {
            add("gear on a pallet", gear.rotated(kUp, radians(7.0 * y / 100.0)).translated({1700.0, y, 890.0}), kBrass);
            add("gear on a pallet, second", gear.rotated(kUp, radians(3.0 * y / 100.0)).translated({1700.0, y, 920.0}), kBrass);
        }
    }
}

// ---- the turntable

void turntable() {
    std::printf("turntable\n");
    ++group;
    const Vec3 at{900.0, -1650.0, 0.0};
    const char* n = "turntable base";
    brep::Body base = brep::makeBox({720.0, 720.0, 80.0}, {0.0, 0.0, 40.0});
    base = step(n, "round the corners R70", base, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 70.0); });
    base = step(n, "column", base, [](const brep::Body& x) { return x | brep::makeCylinder(200.0, 530.0).translated({0.0, 0.0, 70.0}); });
    add("turntable base", base.translated(at), kRobotDark);
    // A ring of 100 teeth under the table, a pinion of 16 on a gear motor.
    add("turntable ring gear", gm::spurGear("turntable ring", 100, 5.0, 40.0, 150.0).rotated(kUp, radians(toothAt(0.0, 100, false))).translated(at + Vec3{0.0, 0.0, 610.0}),
        kSteel);
    add("turntable pinion",
        gm::spurGear("turntable pinion", 16, 5.0, 40.0, 0.6 * 18.0).rotated(kUp, radians(toothAt(180.0, 16, true))).translated(at + Vec3{290.0, 0.0, 610.0}), kSteel);
    drive("turntable drive", 0.6, at + Vec3{290.0, 0.0, 650.0}, kUp, {1.0, 0.0, 0.0});
    add("drive bracket", brep::makeBox({160.0, 140.0, 20.0}, {250.0, 0.0, 545.0}).translated(at), kRobotDark);
    n = "table";
    brep::Body table = brep::makeCylinder(245.0, 45.0).translated({0.0, 0.0, 650.0});
    table = step(n, "eight T-slots", table, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) y = y - gm::at(brep::makeBox({140.0, 18.0, 20.0}, {200.0, 0.0, 690.0}), 22.5 + 45.0 * k, {});
        return y;
    });
    add("table", table.translated(at), kSteel);
    // A big gear blank clamped on it.
    add("gear blank", gm::spurGear("gear blank", 40, 8.0, 60.0, 40.0).translated(at + Vec3{0.0, 0.0, 695.0}), kBrass);
    for (int k = 0; k < 4; ++k) {
        const double a = 22.5 + 90.0 * k;
        add("clamp", gm::at(brep::makeBox({70.0, 30.0, 25.0}, {200.0, 0.0, 707.5}), a, at), kBlack);
        add("clamp screw", gm::at(screw(1.6, 30.0), a, at + gm::polar(215.0, a, 720.0)), kBlack);
    }
}

// ---- the cabinet and the fence

void cabinet() {
    std::printf("cabinet\n");
    ++group;
    const Vec3 at{-1150.0, 2500.0, 0.0};
    const char* n = "control cabinet";
    brep::Body box = brep::makeBox({800.0, 500.0, 1800.0}, {0.0, 0.0, 1000.0});
    box = step(n, "round the upright edges R10", box, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 10.0); });
    add("control cabinet", box.translated(at), kCabinet);
    add("cabinet plinth", brep::makeBox({780.0, 480.0, 100.0}, {0.0, 0.0, 50.0}).translated(at), kBlack);
    add("cabinet door", brep::makeBox({740.0, 20.0, 1700.0}, {0.0, -260.0, 1000.0}).translated(at), kCabinet);
    for (int k = 0; k < 8; ++k) {
        add("vent louvre", brep::makeBox({300.0, 8.0, 10.0}, {0.0, -274.0, 300.0 + 25.0 * k}).translated(at), kBlack);
    }
    add("door handle", brep::makeBox({30.0, 40.0, 220.0}, {320.0, -285.0, 1000.0}).translated(at), kBlack);
    add("screen", brep::makeBox({360.0, 12.0, 260.0}, {-60.0, -276.0, 1450.0}).translated(at), kBlack);
    add("screen glass", brep::makeBox({330.0, 4.0, 230.0}, {-60.0, -284.0, 1450.0}).translated(at), kBlue);
    const Vec3 colours[4] = {kGreen, kAmber, kBlue, kBlack};
    for (int k = 0; k < 4; ++k) add("button", cylinderAlongY(18.0, -300.0, -270.0, -180.0 + 80.0 * k, 1220.0).translated(at), colours[k]);
    add("emergency stop collar", cylinderAlongY(40.0, -290.0, -270.0, 220.0, 1450.0).translated(at), kAmber);
    add("emergency stop", cylinderAlongY(32.0, -320.0, -290.0, 220.0, 1450.0).translated(at), kRed);
    // A light tower on top.
    const Vec3 lamp = at + Vec3{300.0, 150.0, 1900.0};
    add("light tower base", brep::makeCylinder(35.0, 40.0).translated(lamp), kBlack);
    add("light tower pole", brep::makeCylinder(12.0, 160.0).translated(lamp + Vec3{0.0, 0.0, 40.0}), kChrome);
    const Vec3 lights[3] = {kGreen, kAmber, kRed};
    for (int k = 0; k < 3; ++k) add("signal lamp", brep::makeCylinder(32.0, 70.0).translated(lamp + Vec3{0.0, 0.0, 200.0 + 72.0 * k}), lights[k]);
    add("light tower cap", brep::makeCylinder(32.0, 16.0).translated(lamp + Vec3{0.0, 0.0, 416.0}), kBlack);
}

void fence() {
    std::printf("fence\n");
    ++group;
    // Posts along three sides (the front left open), mesh panels between.
    const double x0 = -1650.0, x1 = 2850.0, y0 = -2450.0, y1 = 3050.0;
    std::vector<Vec3> posts;
    std::vector<std::pair<Vec3, Vec3>> spans;
    const auto side = [&](const Vec3& a, const Vec3& b, int panels) {
        for (int k = 0; k <= panels; ++k) {
            const Vec3 p = a + (b - a) * (static_cast<double>(k) / panels);
            bool seen = false;
            for (const Vec3& u : posts) seen = seen || (u - p).length() < 1.0;
            if (!seen) posts.push_back(p);
            if (k < panels) spans.push_back({p, a + (b - a) * (static_cast<double>(k + 1) / panels)});
        }
    };
    side({x0, y0, 0.0}, {x0, y1, 0.0}, 4);
    side({x0, y1, 0.0}, {x1, y1, 0.0}, 3);
    side({x1, y1, 0.0}, {x1, y0, 0.0}, 4);
    const brep::Body post = brep::extrude(rectangle(-30.0, -30.0, 30.0, 30.0), 2000.0, {rectangle(-26.0, -26.0, 26.0, 26.0)});
    const brep::Body foot = brep::extrude(rectangle(-75.0, -75.0, 75.0, 75.0), 10.0, {rectangle(-30.0, -30.0, 30.0, 30.0)});
    const brep::Body bolt = screw(1.2, 20.0);
    for (const Vec3& p : posts) {
        add("fence post", post.translated(p), kFence);
        add("post foot", foot.translated(p), kFence);
        for (const double dx : {-55.0, 55.0}) {
            for (const double dy : {-55.0, 55.0}) add("post anchor", bolt.translated(p + Vec3{dx, dy, 10.0}), kBlack);
        }
        add("post cap", brep::makeBox({62.0, 62.0, 6.0}, {0.0, 0.0, 2003.0}).translated(p), kBlack);
    }
    // A panel: a tube frame and a welded mesh of 50 mm squares: a layer of
    // upright wires 5 mm thick on a layer of level ones, each a comb whose
    // back is hidden in the frame.
    for (const auto& [a, b] : spans) {
        const double length = (b - a).length() - 80.0, height = 1800.0;
        const int nx = static_cast<int>(std::floor((length - 40.0) / 50.0)), nz = static_cast<int>(std::floor((height - 40.0) / 50.0));
        const double sx = 0.5 * (length - nx * 50.0), sz = 0.5 * (height - nz * 50.0);
        std::vector<Vec2> upright{{15.0, 15.0}, {length - 15.0, 15.0}, {length - 15.0, 20.0}};
        for (int i = nx; i >= 0; --i) {
            const double w = sx + 50.0 * i;
            for (const Vec2& q : {Vec2{w + 2.5, 20.0}, Vec2{w + 2.5, height - 15.0}, Vec2{w - 2.5, height - 15.0}, Vec2{w - 2.5, 20.0}}) upright.push_back(q);
        }
        upright.push_back({15.0, 20.0});
        std::vector<Vec2> level{{15.0, 15.0}, {20.0, 15.0}};
        for (int j = 0; j <= nz; ++j) {
            const double h = sz + 50.0 * j;
            for (const Vec2& q : {Vec2{20.0, h - 2.5}, Vec2{length - 15.0, h - 2.5}, Vec2{length - 15.0, h + 2.5}, Vec2{20.0, h + 2.5}}) level.push_back(q);
        }
        level.push_back({20.0, height - 15.0});
        level.push_back({15.0, height - 15.0});
        const brep::Body mesh = alongY(upright, -2.5, 0.0);
        const brep::Body meshLevel = alongY(level, 0.0, 2.5);
        const brep::Body frame = alongY(rectangle(0.0, 0.0, length, height), -12.5, 12.5, {rectangle(20.0, 20.0, length - 20.0, height - 20.0)});
        const Vec3 d = (b - a).normalized();
        const Mat4 m = basis(d, cross(kUp, d), kUp, a + d * 40.0 + Vec3{0.0, 0.0, 150.0});
        add("fence panel frame", frame.transformed(m), kFence);
        add("fence mesh, upright wires", mesh.transformed(m), kMesh);
        add("fence mesh, level wires", meshLevel.transformed(m), kMesh);
    }
    // Floor markings round the robot.
    add("floor marking", brep::makeBox({2700.0, 80.0, 2.0}, {0.0, -1350.0, 1.0}), kFloorMark);
    add("floor marking", brep::makeBox({80.0, 2700.0, 2.0}, {-1350.0, 0.0, 1.0}), kFloorMark);
}

// ---- showing it

// The film of the making: the gear motor coming together, the main parts
// growing step by step, the whole cell put together part by part, close
// looks at the best of it, and once round the finished cell. The moments
// worth stopping for go slower, closer, and say so. Writes
// robot_cell_film.mp4 and robot_cell_film_captions.tsv.
void makingOf(const std::string& directory, const std::vector<Painted>& painted, const Vec3& middle, double across,
              std::size_t faces, int invalid) {
    film = Film{};
    film.on = true;
    film.centre = middle;
    film.across = across;
    char text[512];

    std::snprintf(text, sizeof text, "#原创六轴机器人工作站 · 制作过程  %zu 个零件,%zu 个面,每一个都是精确的 B-Rep 实体", items.size(), faces);
    record(text, 4.5, {});

    // The gear motor every joint is made of.
    {
        std::vector<std::pair<std::string, const brep::Body*>> bodies;
        for (const gm::Part& p : motorParts) bodies.push_back({p.name, &p.body});
        const std::vector<TriMesh> meshes = meshesOf(bodies);
        std::vector<Painted> motor;
        for (std::size_t i = 0; i < meshes.size(); ++i) motor.push_back({meshes[i], motorParts[i].colour});
        std::snprintf(text, sizeof text,
                      "★ 高光:先造一台两级行星减速伺服电机,%zu 个零件逐个就位。机器人的六个关节、输送线和转台的驱动,都是它按 0.42 到 1 倍缩放而来",
                      motorParts.size());
        record(text, 13.0, motor, true);
        aim({0.0, 0.0, 260.0}, 1150.0, -58.0, 22.0);
    }

    making.record();

    // The whole cell, part by part in the order it goes together.
    const std::vector<std::size_t> order = assemblyOrder();
    std::vector<Painted> inOrder;
    for (const std::size_t i : order) inOrder.push_back(painted[i]);
    std::snprintf(text, sizeof text, "把 %zu 个零件按装配顺序装上去:地脚、底座、J1、转座、大臂、肘部、小臂、手腕、夹爪,再是输送线、托盘、转台、电控柜和安全围栏",
                  items.size());
    record(text, 32.0, inOrder, true);

    // Close looks.
    record("★ 高光:16 齿小齿轮与 110 齿回转齿圈啮合,齿对齿,J1 就这样转动", 5.5, painted);
    aim({-345.0, 0.0, 440.0}, 650.0, -115.0, 16.0);
    record("大臂背后,三根线缆沿直线和圆弧扫掠成形,四道卡箍把它们固定住", 5.0, painted);
    aim(F2.transformPoint({-150.0, 0.0, 600.0}), 2300.0, -105.0, 14.0);
    record("★ 高光:平行夹爪夹着一枚 20 齿齿轮,两根导杆、两个气口", 5.5, painted);
    aim(F6.transformPoint({140.0, 0.0, 0.0}), 750.0, -70.0, 16.0);
    record("★ 高光:转台,100 齿齿圈由 16 齿小齿轮驱动,台面上压着一枚 40 齿齿坯", 5.5, painted);
    aim({950.0, -1650.0, 580.0}, 1300.0, -45.0, 22.0);
    record("输送线:30 根辊筒、带 T 形槽的铝型材,末端由一台减速电机直接驱动", 5.0, painted);
    aim({2050.0, 2120.0, 820.0}, 1400.0, -25.0, 20.0);

    std::snprintf(text, sizeof text, "完成:%zu 个零件 · %zu 个面 · %d 个无效实体", items.size(), faces, invalid);
    makeFilm(directory, "robot_cell", painted, text);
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
        std::printf("the gear motor\n");
        motorParts = gm::build();
        making.watch();
        robot();
        conveyor();
        turntable();
        cabinet();
        fence();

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
        brep::writeStep(bodies, directory + "/robot_cell.step");
        std::vector<std::pair<std::string, const brep::Body*>> toMesh;
        for (const Item& it : items) toMesh.push_back({it.name, &it.body});
        const std::vector<TriMesh> meshes = meshesOf(toMesh);
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < items.size(); ++i) {
            painted.push_back({meshes[i], items[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        writeStlBinary(all, directory + "/robot_cell.stl");
        std::printf("[%6.1f s] wrote robot_cell.step and robot_cell.stl (%zu triangles)\n", seconds(), all.triangles.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.40 * std::max(box.second.x - box.first.x, box.second.y - box.first.y);
        const Shadow shadow = castShadow(painted, 0.0);
        writePng(picture(painted, -58.0, 26.0, 2400, 1350, &middle, across, &shadow), directory + "/robot_cell.png");
        writePng(picture(painted, -35.0, 48.0, 2400, 1350, &middle, across, &shadow), directory + "/robot_cell_high.png");
        writePng(picture(painted, -120.0, 22.0, 2400, 1350, &middle, across, &shadow), directory + "/robot_cell_side.png");
        // Close-ups: the robot, its gripper, the turntable, the conveyor drive, the foot.
        const auto closeUp = [&](const std::string& file, const Vec3& centre, double width, double azimuth, double elevation) {
            writePng(picture(painted, azimuth, elevation, 2400, 1350, &centre, width, &shadow), directory + "/" + file);
        };
        closeUp("robot_cell_robot.png", {300.0, 200.0, 1100.0}, 3400.0, -70.0, 18.0);
        closeUp("robot_cell_gripper.png", F6.transformPoint({100.0, 0.0, 0.0}), 900.0, -75.0, 20.0);
        closeUp("robot_cell_turntable.png", {950.0, -1650.0, 560.0}, 1300.0, -50.0, 22.0);
        closeUp("robot_cell_conveyor_drive.png", {2050.0, 2150.0, 800.0}, 1400.0, -40.0, 22.0);
        closeUp("robot_cell_base.png", {-250.0, -100.0, 420.0}, 1700.0, -115.0, 18.0);
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            makingOf(directory, painted, middle, across, faces, invalid);
            const std::vector<std::size_t> order = assemblyOrder();
            const std::vector<Vec3> from(items.size(), Vec3{0.0, 0.0, 1600.0});
            makeAssemblyFilm(directory, "robot_cell", painted, order, from, middle, across, 60.0, -80.0, -40.0, 26.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "robot_cell", painted, 0.0, 24.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

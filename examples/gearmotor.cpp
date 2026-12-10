// An original servo gear motor, every part an exact B-Rep solid: a square
// motor (stator with its slots and windings, a rotor with buried magnets,
// shaft, two ball bearings, an encoder with a slotted code disc, a terminal
// box with a cable gland, tie rods), a two-stage planetary gearbox (an
// 18-tooth sun and three 21-tooth planets in a 60-tooth ring, then a
// 12-tooth sun and four 18-tooth planets in a 48-tooth ring, all with
// involute teeth set to mesh, carriers, pins), an output shaft on two
// bearings with a seal and a key, ribbed housings bolted together, feet,
// an eye bolt; some three hundred parts.
//
//   cad_gearmotor <out directory>
//
// Writes gearmotor.step (every part, exact), gearmotor.stl, pictures (the
// whole, cut open, taken apart, the gear train and the motor inside), a
// film of the parts coming together and a film going round it cut open.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <string>
#include <thread>
#include <vector>

#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using namespace showcase;

namespace {

// The motor and the gearbox are built standing on the z axis (the motor's
// back at z = 0, the output shaft's end at z = 520); at the end everything
// is laid down with the axis along x, the side at -x up.
constexpr Vec3 kX{1.0, 0.0, 0.0}, kY{0.0, 1.0, 0.0};

// ---- colours
const Vec3 kBlack{0.13, 0.135, 0.15}, kAluminium{0.78, 0.80, 0.83}, kHousing{0.20, 0.33, 0.52},
    kOrange{0.92, 0.46, 0.12}, kSteel{0.62, 0.64, 0.68}, kBrass{0.83, 0.65, 0.30}, kChrome{0.86, 0.87, 0.90},
    kCopper{0.80, 0.42, 0.20}, kLamination{0.38, 0.40, 0.44}, kMagnet{0.28, 0.28, 0.34}, kRubber{0.08, 0.08, 0.09},
    kCast{0.30, 0.31, 0.34}, kGreen{0.25, 0.55, 0.45}, kPlate{0.85, 0.85, 0.80};

enum Kind { kWhole, kOpened, kFastener };  // kept whole / cut open in the cutaway / left out there when in the cut

struct Part {
    std::string name;
    brep::Body body;
    Vec3 colour;
    Kind kind;
    Vec3 extra;  // where it goes, besides along the axis, when taken apart
};

std::vector<Part> parts;

void add(const std::string& name, const brep::Body& body, const Vec3& colour, Kind kind, const Vec3& extra = {}) {
    parts.push_back({name, body, colour, kind, extra});
}

brep::Body at(const brep::Body& body, double angleDegrees, const Vec3& to) {
    return body.rotated(kUp, radians(angleDegrees)).translated(to);
}
Vec3 polar(double radius, double angleDegrees, double z) {
    return {radius * std::cos(radians(angleDegrees)), radius * std::sin(radians(angleDegrees)), z};
}
std::vector<Vec2> regular(int sides, double radius, double turnDegrees = 0.0) {
    std::vector<Vec2> points;
    for (int k = 0; k < sides; ++k) {
        const double a = radians(turnDegrees + 360.0 * k / sides);
        points.push_back({radius * std::cos(a), radius * std::sin(a)});
    }
    return points;
}
// Turned so that the part's +z points along -x (up, once laid down), or +y.
brep::Body pointingUp(const brep::Body& b) { return b.rotated(kY, -kPi / 2.0); }
brep::Body pointingY(const brep::Body& b) { return b.rotated(kX, -kPi / 2.0); }
brep::Body upsideDown(const brep::Body& b) { return b.rotated(kX, kPi); }

// Straight edges of a body that run along a direction.
std::vector<int> linesAlong(const brep::Body& body, const Vec3& direction) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 d = body.vertices[static_cast<std::size_t>(edge.end)] - body.vertices[static_cast<std::size_t>(edge.start)];
        if (std::abs(dot(d, direction)) > 0.999 * d.length()) found.push_back(e);
    }
    return found;
}

// ---- gears

// The outline of a spur gear of `teeth` involute teeth, module m, 20 degree
// pressure angle: an external gear's teeth, or the hole of an internal
// (ring) gear, whose tooth spaces are centred at 2 pi k / teeth.
std::vector<Vec2> gearOutline(int teeth, double m, bool internal) {
    const double alpha = radians(20.0);
    const auto inv = [](double a) { return std::tan(a) - a; };
    const double rp = 0.5 * m * teeth, rb = rp * std::cos(alpha);
    const double inner = internal ? rp - m : rp - 1.25 * m;  // where a tooth (or space) starts
    const double outer = internal ? rp + 1.25 * m : rp + m;
    const auto half = [&](double r) {  // half the angle a tooth (internal: a space) takes at radius r
        const double flank = inv(std::acos(rb / std::max(r, rb)));
        return internal ? kPi / (2.0 * teeth) - inv(alpha) + flank : kPi / (2.0 * teeth) + inv(alpha) - flank;
    };
    std::vector<Vec2> outline;
    const int steps = 7;
    for (int k = 0; k < teeth; ++k) {
        const double c = 2.0 * kPi * k / teeth;
        std::vector<std::pair<double, double>> flank;
        if (!internal && inner < rb) flank.push_back({inner, half(rb)});
        const double from = internal ? inner : std::max(inner, rb);
        for (int i = 0; i <= steps; ++i) {
            const double r = from + (outer - from) * i / steps;
            flank.push_back({r, half(r)});
        }
        for (const auto& [r, h] : flank) outline.push_back({r * std::cos(c - h), r * std::sin(c - h)});
        for (auto f = flank.rbegin(); f != flank.rend(); ++f) {
            outline.push_back({f->first * std::cos(c + f->second), f->first * std::sin(c + f->second)});
        }
    }
    return outline;
}

// With a key way of width `key` (0: none) the bore is left sharp: its
// chamfer would meet the key way's sides in hyperbolas.
brep::Body spurGear(const char* name, int teeth, double m, double width, double bore, double key = 0.0) {
    brep::Body b = brep::extrude(gearOutline(teeth, m, false), width);
    std::printf("  %-18s %-34s %4zu faces\n", name, "involute teeth", b.faces.size());
    b = step(name, "chamfer every tooth edge", b, [&](const brep::Body& x) {
        return brep::chamfer(x, join(linesAt(x, 0.0), linesAt(x, width)), 0.4 * m);
    });
    b = step(name, "bore", b, [&](const brep::Body& x) {
        return x - brep::makeCylinder(bore, width + 4.0).translated({0.0, 0.0, -2.0});
    });
    if (key > 0.0) {
        return step(name, "key way", b, [&](const brep::Body& x) {
            return x - brep::makeBox({key, key, width + 10.0}, {bore + 0.25 * key, 0.0, 0.5 * width});
        });
    }
    b = step(name, "chamfer the bore", b, [&](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, bore, 0.0), circlesAt(x, bore, width)), 0.6);
    });
    return b;
}

// Bored to the tips of its teeth, then the spaces cut one by one (one cut
// of the whole outline would split the end faces along a thousand edges
// at once, which is slow).
brep::Body ringGear(const char* name, int teeth, double m, double width, double outside) {
    const double tips = 0.5 * m * teeth - m;
    const double bore = tips + 0.05;  // so that the flanks cross the bore cleanly
    brep::Body b = brep::revolve({{bore, 0.0}, {outside, 0.0}, {outside, width}, {bore, width}});
    b = step(name, "cut the tooth spaces", b, [&](const brep::Body& x) {
        // One space: its flanks, closed inside the tip circle.
        const std::vector<Vec2> outline = gearOutline(teeth, m, true);
        const std::size_t each = outline.size() / static_cast<std::size_t>(teeth);
        std::vector<Vec2> space(outline.begin(), outline.begin() + static_cast<std::ptrdiff_t>(each));
        const double h = kPi / teeth;
        space.insert(space.begin(), Vec2{(tips - 2.0) * std::cos(-h), (tips - 2.0) * std::sin(-h)});
        space.push_back({(tips - 2.0) * std::cos(h), (tips - 2.0) * std::sin(h)});
        const brep::Body cutter = brep::extrude(space, width + 4.0).translated({0.0, 0.0, -2.0});
        brep::Body y = x;
        for (int k = 0; k < teeth; ++k) y = y - cutter.rotated(kUp, 2.0 * kPi * k / teeth);
        return y;
    });
    b = step(name, "chamfer the outside", b, [&](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, outside, 0.0), circlesAt(x, outside, width)), 1.0);
    });
    return b;
}

// How far a planet is turned so that it meshes with a sun whose tooth
// points along +x and with the ring around them (the ring's spaces at
// 2 pi k / ring when the planets have an odd count of teeth, else half a
// pitch on): the planet at `angle` (radians) round the sun.
double planetTurn(double angle, int sun, int planet) {
    return angle + kPi + kPi / planet + angle * sun / planet;
}

// ---- standard pieces

// A socket head cap screw: head of radius rh and height hh on z = 0..hh,
// shank of radius rs down to z = -length, a hexagon socket.
brep::Body capScrew(double rs, double length, double rh, double hh, double socket) {
    const double c = 0.12 * rs + 0.1;
    brep::Body b = brep::revolve({{0.0, -length}, {rs - c, -length}, {rs, -length + c}, {rs, 0.0}, {rh, 0.0},
                                  {rh, hh - c * 1.5}, {rh - c * 1.5, hh}, {0.0, hh}});
    return b - brep::extrude(regular(6, socket / std::sqrt(3.0), 30.0), 0.6 * hh + 1.0).translated({0.0, 0.0, 0.4 * hh});
}
brep::Body hexNut(double bore, double across, double height) {
    brep::Body b = brep::extrude(regular(6, across / std::sqrt(3.0), 30.0), height) -
                   brep::makeCylinder(bore, height + 2.0).translated({0.0, 0.0, -1.0});
    return step("hex nut", "chamfer", b, [&](const brep::Body& x) {
        return brep::chamfer(x, join(linesAt(x, 0.0), linesAt(x, height)), 0.08 * across);
    });
}
brep::Body washer(double inside, double outside, double thick) {
    return brep::revolve({{inside, 0.0}, {outside, 0.0}, {outside, thick}, {inside, thick}});
}

// A deep groove ball bearing standing on z: races, balls on the pitch
// circle in grooves.
void ballBearing(const std::string& name, double bore, double outside, double width, double z, int balls) {
    const double pitch = 0.5 * (bore + outside), ball = 0.28 * (outside - bore);
    const double t = 0.5 * (outside - bore) - 0.55 * ball;
    const brep::Body groove = brep::makeTorus(pitch, ball + 0.15).translated({0.0, 0.0, 0.5 * width});
    brep::Body inner = brep::revolve({{bore, 0.0}, {bore + t, 0.0}, {bore + t, width}, {bore, width}});
    inner = step(name.c_str(), "inner race: groove", inner, [&](const brep::Body& x) { return x - groove; });
    inner = step(name.c_str(), "inner race: chamfers", inner, [&](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, bore, 0.0), circlesAt(x, bore, width)), 0.4);
    });
    brep::Body outer = brep::revolve({{outside - t, 0.0}, {outside, 0.0}, {outside, width}, {outside - t, width}});
    outer = step(name.c_str(), "outer race: groove", outer, [&](const brep::Body& x) { return x - groove; });
    outer = step(name.c_str(), "outer race: chamfers", outer, [&](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, outside, 0.0), circlesAt(x, outside, width)), 0.5);
    });
    add(name + " inner race", inner.translated({0.0, 0.0, z}), kChrome, kOpened);
    add(name + " outer race", outer.translated({0.0, 0.0, z}), kChrome, kOpened);
    const brep::Body sphere = brep::makeSphere(ball);
    for (int k = 0; k < balls; ++k) {
        add(name + " ball " + std::to_string(k + 1), sphere.translated(polar(pitch, 360.0 * k / balls, z + 0.5 * width)), kChrome,
            kWhole);
    }
}

// M8 screws through a ring of holes, a washer under each head, washers and
// nuts on the far side. The heads face +z from `headAt` when `up`, else -z;
// the joint is `grip` long.
void boltCircle(const std::string& name, int count, double radius, double turnDegrees, double headAt, bool up, double grip) {
    const double washerT = 1.6, nutH = 6.5;
    const double length = grip + washerT + nutH + 2.0;
    const brep::Body bolt = capScrew(4.0, length, 6.5, 8.0, 6.0);
    static const brep::Body nut = hexNut(4.0, 13.0, 6.5);
    static const brep::Body ring = washer(4.3, 8.0, washerT);
    const double s = up ? 1.0 : -1.0;
    const Vec3 away{0.0, 0.0, s * 45.0};
    for (int k = 0; k < count; ++k) {
        const double a = turnDegrees + 360.0 * k / count;
        const std::string n = name + " " + std::to_string(k + 1);
        add(n + " screw", at(up ? bolt : upsideDown(bolt), a, polar(radius, a, headAt + s * washerT)), kBlack, kFastener, away * 1.6);
        add(n + " washer", at(ring, a, polar(radius, a, up ? headAt : headAt - washerT)), kSteel, kFastener, away * 1.2);
        const double far = headAt - s * grip;
        add(n + " washer, nut side", at(ring, a, polar(radius, a, up ? far - washerT : far)), kSteel, kFastener, away * -1.2);
        add(n + " nut", at(nut, a, polar(radius, a, up ? far - washerT - nutH : far + washerT)), kBlack, kFastener, away * -1.6);
    }
}

// ---- the motor

void motor() {
    std::printf("motor\n");
    // The square frame: rounded corners, grooves for cooling, channels for
    // the tie rods, bored for the stator.
    const char* n = "motor frame";
    brep::Body frame = brep::makeBox({120.0, 120.0, 160.0}, {0.0, 0.0, 125.0});
    frame = step(n, "round the corners R18", frame, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 18.0); });
    frame = step(n, "bore for the stator", frame, [](const brep::Body& x) {
        return x - brep::makeCylinder(58.0, 170.0).translated({0.0, 0.0, 40.0});
    });
    frame = step(n, "channels for the tie rods", frame, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double a : {45.0, 135.0, 225.0, 315.0}) y = y - brep::makeCylinder(8.0, 170.0).translated(polar(70.71, a, 40.0));
        return y;
    });
    frame = step(n, "twenty cooling grooves", frame, [](const brep::Body& x) {
        brep::Body y = x;
        for (int side = 0; side < 4; ++side) {
            for (int k = -2; k <= 2; ++k) y = y - at(brep::makeBox({6.0, 5.0, 130.0}, {60.0, 15.0 * k, 125.0}), 90.0 * side, {});
        }
        return y;
    });
    add("motor frame", frame, kBlack, kOpened);

    // End shields, square like the frame, bored for the bearings.
    const auto shield = [&](const char* name, double z0, double z1) {
        brep::Body s = brep::makeBox({120.0, 120.0, z1 - z0}, {0.0, 0.0, 0.5 * (z0 + z1)});
        s = step(name, "round the corners R18", s, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 18.0); });
        s = step(name, "bearing seat and tie rod holes", s, [&](const brep::Body& x) {
            brep::Body y = x - brep::makeCylinder(22.0, z1 - z0 + 10.0).translated({0.0, 0.0, z0 - 5.0});
            for (const double a : {45.0, 135.0, 225.0, 315.0}) {
                y = y - brep::makeCylinder(5.5, z1 - z0 + 10.0).translated(polar(70.71, a, z0 - 5.0));
            }
            return y;
        });
        s = step(name, "chamfer the bearing seat", s, [&](const brep::Body& x) {
            return brep::chamfer(x, join(circlesAt(x, 22.0, z0), circlesAt(x, 22.0, z1)), 1.0);
        });
        return s;
    };
    add("rear end shield", shield("rear end shield", 25.0, 45.0), kAluminium, kOpened, {0.0, 0.0, -40.0});
    add("front end shield", shield("front end shield", 205.0, 225.0), kAluminium, kOpened);

    // The stator: laminations with 24 slots, windings coming out at both ends.
    n = "stator";
    brep::Body stator = brep::revolve({{42.0, 70.0}, {58.0, 70.0}, {58.0, 180.0}, {42.0, 180.0}});
    stator = step(n, "24 slots", stator, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 24; ++k) y = y - at(brep::makeBox({12.0, 4.0, 120.0}, {47.0, 0.0, 125.0}), 15.0 * k, {});
        return y;
    });
    add("stator", stator, kLamination, kOpened);
    const brep::Body turns = brep::makeTorus(50.0, 6.0);
    add("winding, back", turns.translated({0.0, 0.0, 64.0}), kCopper, kOpened);
    add("winding, front", turns.translated({0.0, 0.0, 186.0}), kCopper, kOpened);

    // The rotor with eight magnets in slots under its skin (open at the
    // ends: a solid with a closed cavity cannot be written to STEP yet).
    n = "rotor";
    brep::Body rotor = brep::revolve({{10.0, 74.0}, {40.0, 74.0}, {40.0, 176.0}, {10.0, 176.0}});
    rotor = step(n, "slots for eight magnets", rotor, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) y = y - at(brep::makeBox({4.0, 18.0, 110.0}, {36.0, 0.0, 125.0}), 45.0 * k, {});
        return y;
    });
    add("rotor", rotor, kSteel, kWhole);
    for (int k = 0; k < 8; ++k) {
        add("magnet " + std::to_string(k + 1), at(brep::makeBox({4.0, 18.0, 96.0}, {36.0, 0.0, 125.0}), 45.0 * k, {}), kMagnet,
            kWhole);
    }

    // The shaft: through both bearings, stepped down for the sun at its end.
    n = "motor shaft";
    brep::Body shaft = brep::revolve({{0.0, 10.0}, {9.4, 10.0}, {10.0, 10.6}, {10.0, 262.0}, {8.0, 262.0}, {8.0, 290.4},
                                      {7.4, 291.0}, {0.0, 291.0}});
    shaft = step(n, "key way for the sun", shaft, [](const brep::Body& x) {
        return x - brep::makeBox({4.0, 4.0, 22.0}, {8.0, 0.0, 278.0});
    });
    add("motor shaft", shaft, kChrome, kWhole);
    add("sun key", brep::makeBox({4.0, 4.0, 20.0}, {8.0, 0.0, 278.0}), kSteel, kWhole);
    ballBearing("rear bearing", 10.0, 22.0, 10.0, 30.0, 9);
    ballBearing("front bearing", 10.0, 22.0, 10.0, 210.0, 9);

    // The encoder: a code disc of 60 slots on the end of the shaft, under
    // a cup of a cover.
    n = "code disc";
    brep::Body disc = brep::revolve({{10.0, 13.0}, {32.0, 13.0}, {32.0, 14.5}, {10.0, 14.5}});
    disc = step(n, "60 slots", disc, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 60; ++k) y = y - at(brep::makeBox({5.0, 1.2, 4.0}, {28.0, 0.0, 13.75}), 6.0 * k, {});
        return y;
    });
    add("code disc", disc, kGreen, kWhole, {0.0, 0.0, -30.0});
    n = "encoder cover";
    brep::Body cover = brep::makeCylinder(45.0, 25.0);
    cover = step(n, "chamfer the end", cover, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 45.0, 0.0), 3.0); });
    cover = step(n, "hollow it out, wall 3", cover, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 3.0); });
    add("encoder cover", cover, kBlack, kOpened, {0.0, 0.0, -90.0});
    const brep::Body small = upsideDown(capScrew(2.5, 12.0, 4.25, 5.0, 4.0));
    for (int k = 0; k < 4; ++k) {
        add("encoder screw " + std::to_string(k + 1), at(small, 45.0 + 90.0 * k, polar(36.0, 45.0 + 90.0 * k, 0.0)), kBlack, kFastener,
            {0.0, 0.0, -150.0});
    }

    // Tie rods from the back shield to the flange, nuts at the back.
    const brep::Body rod = brep::revolve({{0.0, 12.0}, {4.4, 12.0}, {5.0, 12.6}, {5.0, 236.0}, {0.0, 236.0}});
    const brep::Body nut = hexNut(5.0, 16.0, 8.0);
    for (int k = 0; k < 4; ++k) {
        const double a = 45.0 + 90.0 * k;
        add("tie rod " + std::to_string(k + 1), rod.translated(polar(70.71, a, 0.0)), kSteel, kFastener, {0.0, 0.0, -260.0});
        add("tie rod nut " + std::to_string(k + 1), at(nut, a, polar(70.71, a, 17.0)), kBlack, kFastener, {0.0, 0.0, -120.0});
    }

    // The flange that carries the gearbox.
    n = "motor flange";
    brep::Body flange = brep::makeBox({130.0, 130.0, 7.0}, {0.0, 0.0, 228.5});
    flange = step(n, "round the corners R12", flange, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 12.0); });
    flange = step(n, "round flange", flange, [](const brep::Body& x) {
        return x | brep::makeCylinder(96.0, 13.0).translated({0.0, 0.0, 232.0});
    });
    flange = step(n, "bore and holes", flange, [](const brep::Body& x) {
        brep::Body y = x - brep::makeCylinder(30.0, 40.0).translated({0.0, 0.0, 215.0});
        for (int k = 0; k < 8; ++k) y = y - brep::makeCylinder(4.5, 40.0).translated(polar(88.0, 22.5 + 45.0 * k, 215.0));
        for (const double a : {45.0, 135.0, 225.0, 315.0}) y = y - brep::makeCylinder(5.0, 12.0).translated(polar(70.71, a, 224.0));
        return y;
    });
    flange = step(n, "chamfer the round flange", flange, [](const brep::Body& x) {
        return brep::chamfer(x, circlesAt(x, 96.0, 245.0), 1.5);
    });
    add("motor flange", flange, kAluminium, kOpened);

    // The terminal box on top, hollowed, with its lid, four screws and a
    // cable gland on its side.
    n = "terminal box";
    brep::Body box = brep::makeBox({32.0, 70.0, 80.0}, {-76.0, 0.0, 135.0});
    box = step(n, "round the corners R8", box, [](const brep::Body& x) { return brep::fillet(x, linesAlong(x, kX), 8.0); });
    box = step(n, "hollow out, wall 3", box, [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kX * -1.0), 3.0); });
    box = step(n, "hole for the gland", box, [](const brep::Body& x) {
        return x - pointingY(brep::makeCylinder(7.0, 20.0)).translated({-76.0, 25.0, 155.0});
    });
    add("terminal box", box, kBlack, kOpened);
    n = "terminal box lid";
    brep::Body lid = brep::makeBox({6.0, 74.0, 84.0}, {-95.0, 0.0, 135.0});
    lid = step(n, "round the corners R10", lid, [](const brep::Body& x) { return brep::fillet(x, linesAlong(x, kX), 10.0); });
    lid = step(n, "screw holes", lid, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double py : {-28.0, 28.0}) {
            for (const double pz : {101.0, 169.0}) y = y - pointingUp(brep::makeCylinder(2.8, 20.0)).translated({-85.0, py, pz});
        }
        return y;
    });
    add("terminal box lid", lid, kBlack, kOpened, {-60.0, 0.0, 0.0});
    const brep::Body lidScrew = pointingUp(capScrew(2.5, 12.0, 4.25, 5.0, 4.0));
    for (const double py : {-28.0, 28.0}) {
        for (const double pz : {101.0, 169.0}) add("lid screw", lidScrew.translated({-98.0, py, pz}), kBlack, kFastener, {-110.0, 0.0, 0.0});
    }
    add("cable gland body",
        pointingY(brep::revolve({{0.0, 0.0}, {9.0, 0.0}, {9.0, 6.0}, {7.5, 6.0}, {7.5, 16.0}, {0.0, 16.0}})).translated({-76.0, 35.0, 155.0}),
        kRubber, kWhole, {0.0, 60.0, 0.0});
    add("cable gland nut", pointingY(hexNut(5.0, 18.0, 6.0)).translated({-76.0, 35.5, 155.0}), kRubber, kWhole, {0.0, 70.0, 0.0});
    const brep::Path cable = brep::Path({-76.0, 50.0, 155.0}, kY).line(20.0).arc(40.0, radians(90.0), kX).line(10.0);
    add("cable", brep::sweepCircle(4.5, cable), kRubber, kWhole, {0.0, 80.0, 0.0});

    // A name plate riveted to the near side.
    brep::Body plate = brep::makeBox({40.0, 1.5, 70.0}, {28.0, -60.75, 135.0});
    plate = step("name plate", "sunk field", plate, [](const brep::Body& x) {
        return x - brep::makeBox({32.0, 1.0, 50.0}, {28.0, -61.6, 140.0});
    });
    add("name plate", plate, kPlate, kWhole, {0.0, -40.0, 0.0});
    for (const double px : {12.0, 44.0}) {
        for (const double pz : {104.0, 166.0}) {
            add("rivet", pointingY(brep::makeCylinder(1.8, 1.0)).translated({px, -62.5, pz}), kSteel, kWhole, {0.0, -50.0, 0.0});
        }
    }
}

// ---- the gearbox

// A housing ring: a ribbed drum between two flanges, bored for its ring gear.
brep::Body housing(const char* name, double z0, double z1, double bore) {
    brep::Body b = brep::revolve({{bore, z0}, {96.0, z0}, {96.0, z0 + 12.0}, {78.0, z0 + 12.0}, {78.0, z1 - 12.0},
                                  {96.0, z1 - 12.0}, {96.0, z1}, {bore, z1}});
    std::printf("  %-18s %-34s %4zu faces\n", name, "drum and flanges", b.faces.size());
    b = step(name, "twelve ribs", b, [&](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y | at(brep::makeBox({16.0, 6.0, z1 - z0 - 23.0}, {83.0, 0.0, 0.5 * (z0 + z1)}), 30.0 * k, {});
        return y;
    });
    b = step(name, "chamfer the flanges", b, [&](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, 96.0, z0), circlesAt(x, 96.0, z1)), 1.5);
    });
    return b;
}

void gearbox() {
    std::printf("gearbox\n");
    // Stage 1: sun 18, planets 21, ring 60, module 2.
    brep::Body h1 = housing("housing, stage 1", 245.0, 315.0, 66.0);
    h1 = step("housing, stage 1", "bolt holes", h1, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) y = y - brep::makeCylinder(4.5, 20.0).translated(polar(88.0, 22.5 + 45.0 * k, 240.0));
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(4.5, 20.0).translated(polar(88.0, 15.0 + 30.0 * k, 300.0));
        return y;
    });
    add("housing, stage 1", h1, kHousing, kOpened);
    add("ring gear, stage 1", ringGear("ring gear 1", 60, 2.0, 24.0, 66.0).translated({0.0, 0.0, 266.0}), kSteel, kOpened);

    const brep::Body sun1 = spurGear("sun 1", 18, 2.0, 24.0, 8.0, 4.0);
    add("sun, stage 1", sun1.translated({0.0, 0.0, 266.0}), kBrass, kWhole);
    const brep::Body planet1 = spurGear("planet 1", 21, 2.0, 22.0, 6.5);
    const brep::Body pin1 = brep::revolve({{0.0, 259.0}, {5.4, 259.0}, {6.0, 259.6}, {6.0, 298.4}, {5.4, 299.0}, {0.0, 299.0}});
    for (int k = 0; k < 3; ++k) {
        const double a = 120.0 * k;
        add("planet, stage 1, " + std::to_string(k + 1),
            planet1.rotated(kUp, planetTurn(radians(a), 18, 21)).translated(polar(39.0, a, 267.0)), kSteel, kWhole);
        add("planet pin, stage 1, " + std::to_string(k + 1), pin1.translated(polar(39.0, a, 0.0)), kChrome, kWhole);
    }

    // Carrier 1, the sun of stage 2 sits on its shaft.
    const char* n = "carrier 1";
    brep::Body c1 = brep::revolve({{22.0, 259.0}, {56.0, 259.0}, {56.0, 265.0}, {22.0, 265.0}});
    c1 = step(n, "output plate, posts, shaft", c1, [](const brep::Body& x) {
        brep::Body y = x | brep::makeCylinder(56.0, 8.0).translated({0.0, 0.0, 291.0}) |
                       brep::makeCylinder(15.0, 43.0).translated({0.0, 0.0, 298.0});
        for (const double a : {60.0, 180.0, 300.0}) y = y | brep::makeCylinder(9.0, 27.0).translated(polar(39.0, a, 264.5));
        return y;
    });
    c1 = step(n, "holes for the pins", c1, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double a : {0.0, 120.0, 240.0}) y = y - brep::makeCylinder(6.0, 50.0).translated(polar(39.0, a, 254.0));
        return y;
    });
    c1 = step(n, "chamfer the plates", c1, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 56.0, 259.0), circlesAt(x, 56.0, 265.0)),
                                     join(circlesAt(x, 56.0, 291.0), circlesAt(x, 56.0, 299.0))), 1.0);
    });
    add("carrier, stage 1", c1, kOrange, kWhole);
    add("sun, stage 2", spurGear("sun 2", 12, 2.5, 34.0, 4.0).translated({0.0, 0.0, 339.0}), kBrass, kWhole);

    // Stage 2: sun 12, planets 18, ring 48, module 2.5; four planets.
    brep::Body h2 = housing("housing, stage 2", 315.0, 395.0, 68.0);
    h2 = step("housing, stage 2", "bolt holes", h2, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(4.5, 20.0).translated(polar(88.0, 15.0 + 30.0 * k, 310.0));
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(4.5, 20.0).translated(polar(88.0, 15.0 + 30.0 * k, 380.0));
        return y;
    });
    add("housing, stage 2", h2, kHousing, kOpened);
    add("ring gear, stage 2", ringGear("ring gear 2", 48, 2.5, 34.0, 68.0).rotated(kUp, kPi / 48.0).translated({0.0, 0.0, 339.0}),
        kSteel, kOpened);
    const brep::Body planet2 = spurGear("planet 2", 18, 2.5, 32.0, 5.5);
    const brep::Body pin2 = brep::revolve({{0.0, 333.0}, {4.4, 333.0}, {5.0, 333.6}, {5.0, 381.4}, {4.4, 382.0}, {0.0, 382.0}});
    for (int k = 0; k < 4; ++k) {
        const double a = 90.0 * k;
        add("planet, stage 2, " + std::to_string(k + 1),
            planet2.rotated(kUp, planetTurn(radians(a), 12, 18)).translated(polar(37.5, a, 340.0)), kSteel, kWhole);
        add("planet pin, stage 2, " + std::to_string(k + 1), pin2.translated(polar(37.5, a, 0.0)), kChrome, kWhole);
    }

    // Carrier 2 and the output shaft in one piece.
    n = "output shaft";
    brep::Body c2 = brep::revolve({{17.0, 333.0}, {54.0, 333.0}, {54.0, 339.0}, {17.0, 339.0}});
    c2 = step(n, "plate, posts and shaft", c2, [](const brep::Body& x) {
        // The shaft is bored through on its axis (a centre hole at the end).
        brep::Body y = x | brep::makeCylinder(54.0, 8.0).translated({0.0, 0.0, 374.0}) |
                       brep::revolve({{3.0, 376.0}, {28.0, 376.0}, {28.0, 395.0}, {20.0, 395.0}, {20.0, 452.0}, {18.0, 452.0},
                                      {18.0, 518.5}, {16.5, 520.0}, {3.0, 520.0}});
        for (int k = 0; k < 4; ++k) y = y | brep::makeCylinder(6.0, 36.0).translated(polar(47.0, 45.0 + 90.0 * k, 338.5));
        return y;
    });
    c2 = step(n, "holes for the pins", c2, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 4; ++k) y = y - brep::makeCylinder(5.0, 60.0).translated(polar(37.5, 90.0 * k, 328.0));
        return y;
    });
    c2 = step(n, "round the shoulder R2", c2, [](const brep::Body& x) { return brep::fillet(x, circlesAt(x, 20.0, 395.0), 2.0); });
    c2 = step(n, "key way", c2, [](const brep::Body& x) {
        return x - brep::makeBox({6.0, 7.0, 50.0}, {0.0, -18.0, 482.0});
    });
    c2 = step(n, "chamfer the plates", c2, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 54.0, 333.0), circlesAt(x, 54.0, 339.0)),
                                     join(circlesAt(x, 54.0, 374.0), circlesAt(x, 54.0, 382.0))), 0.6);
    });
    add("output shaft and carrier", c2, kOrange, kWhole);
    add("output key", brep::makeBox({6.0, 6.0, 44.0}, {0.0, -17.0, 482.0}), kSteel, kWhole, {0.0, -40.0, 30.0});

    // The output cover with two bearings, a spacer and a seal.
    n = "output cover";
    brep::Body cap = brep::revolve({{37.0, 395.0}, {96.0, 395.0}, {96.0, 407.0}, {76.0, 407.0}, {76.0, 440.0}, {56.0, 452.0},
                                    {30.0, 452.0}, {30.0, 447.0}, {37.0, 447.0}});
    cap = step(n, "bolt holes", cap, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y - brep::makeCylinder(4.5, 20.0).translated(polar(88.0, 15.0 + 30.0 * k, 390.0));
        return y;
    });
    cap = step(n, "chamfer the flange", cap, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 96.0, 407.0), 1.5); });
    add("output cover", cap, kAluminium, kOpened);
    ballBearing("output bearing, inner", 20.0, 37.0, 14.0, 397.0, 12);
    ballBearing("output bearing, outer", 20.0, 37.0, 14.0, 431.0, 12);
    add("bearing spacer", brep::revolve({{20.0, 411.0}, {25.0, 411.0}, {25.0, 431.0}, {20.0, 431.0}}), kSteel, kOpened);
    add("shaft seal", brep::revolve({{20.0, 447.0}, {30.0, 447.0}, {30.0, 452.0}, {22.0, 452.0}, {20.0, 450.0}}), kRubber, kOpened);

    // The joints, bolted.
    boltCircle("flange bolt", 8, 88.0, 22.5, 257.0, true, 25.0);
    boltCircle("stage bolt", 12, 88.0, 15.0, 303.0, false, 24.0);
    boltCircle("cover bolt", 12, 88.0, 15.0, 383.0, false, 24.0);

    // An eye bolt on top for lifting.
    add("eye bolt collar", pointingUp(brep::makeCylinder(10.0, 5.0)).translated({-90.0, 0.0, 355.0}), kSteel, kWhole, {-90.0, 0.0, 0.0});
    add("eye bolt ring", brep::makeTorus(12.0, 4.0).rotated(kX, kPi / 2.0).translated({-111.0, 0.0, 355.0}), kSteel, kWhole,
        {-110.0, 0.0, 0.0});
}

// ---- the feet

void feet() {
    std::printf("feet\n");
    const auto foot = [&](const char* name, double z0, double z1, double cradle, double top) {
        // A base plate with four holes and a web up to the motor or the cover.
        brep::Body b = brep::makeBox({14.0, 220.0, z1 - z0 + 40.0}, {123.0, 0.0, 0.5 * (z0 + z1)});
        b = step(name, "round the corners R12", b, [](const brep::Body& x) { return brep::fillet(x, linesAlong(x, kX), 12.0); });
        b = step(name, "web", b, [&](const brep::Body& x) {
            return x | brep::makeBox({118.0 - top, 120.0, z1 - z0}, {0.5 * (top + 118.0), 0.0, 0.5 * (z0 + z1)});
        });
        if (cradle > 0.0) {
            b = step(name, "cradle for the cover", b, [&](const brep::Body& x) {
                return x - brep::makeCylinder(cradle, 200.0).translated({0.0, 0.0, z0 - 100.0});
            });
        }
        b = step(name, "four holes", b, [&](const brep::Body& x) {
            brep::Body y = x;
            for (const double py : {-85.0, 85.0}) {
                for (const double pz : {z0 - 8.0, z1 + 8.0}) y = y - pointingUp(brep::makeCylinder(6.5, 40.0)).translated({140.0, py, pz});
            }
            return y;
        });
        add(name, b, kCast, kWhole, {130.0, 0.0, 0.0});
        const brep::Body bolt = pointingUp(capScrew(6.0, 20.0, 9.0, 10.0, 8.0));
        const brep::Body ring = pointingUp(washer(6.4, 12.0, 2.0));
        for (const double py : {-85.0, 85.0}) {
            for (const double pz : {z0 - 8.0, z1 + 8.0}) {
                add(std::string(name) + " washer", ring.translated({116.0, py, pz}), kSteel, kFastener, {40.0, 0.0, 0.0});
                add(std::string(name) + " bolt", bolt.translated({114.0, py, pz}), kBlack, kFastener, {-30.0, 0.0, 0.0});
            }
        }
    };
    foot("motor foot", 115.0, 155.0, 0.0, 60.0);
    foot("gearbox foot", 418.0, 438.0, 76.0, 40.0);
}

// ---- showing it

TriMesh meshOf(const brep::Body& body) { return body.tessellate(72).triangulate(); }

std::pair<Vec3, Vec3> boundsOf(const TriMesh& mesh) {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (const Vec3& p : mesh.vertices) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    return {low, high};
}

// Laid down: the axis along x, -x (the terminal box) up, on the ground,
// the middle of its length at x = 0.
brep::Body laidDown(const brep::Body& b) { return b.rotated(kY, kPi / 2.0).translated({-260.0, 0.0, 130.0}); }
Vec3 laidDown(const Vec3& v) { return {v.z, v.y, -v.x}; }

std::vector<TriMesh> meshesOf(const std::vector<brep::Body>& bodies) {
    std::vector<TriMesh> meshes(bodies.size());
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> workers;
    const unsigned threads = std::clamp<unsigned>(std::thread::hardware_concurrency(), 1, 8);
    for (unsigned t = 0; t < threads; ++t) {
        workers.emplace_back([&] {
            for (std::size_t i = next++; i < bodies.size(); i = next++) meshes[i] = meshOf(bodies[i]);
        });
    }
    for (std::thread& w : workers) w.join();
    return meshes;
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
        motor();
        gearbox();
        feet();

        std::size_t faces = 0;
        double volume = 0.0;
        int invalid = 0;
        for (const Part& p : parts) {
            faces += p.body.faces.size();
            const brep::Report report = p.body.validate();
            if (!report.ok()) {
                ++invalid;
                std::printf("  INVALID %s: %s\n", p.name.c_str(), report.problems.front().c_str());
            }
            volume += p.body.massProperties().volume;
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %d invalid, volume %.0f mm3\n", seconds(), parts.size(), faces, invalid, volume);

        // Whole, laid down.
        std::vector<brep::Body> whole;
        for (const Part& p : parts) {
            whole.push_back(laidDown(p.body));
            whole.back().name = p.name;
        }
        brep::writeStep(whole, directory + "/gearmotor.step");
        const std::vector<TriMesh> meshes = meshesOf(whole);
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            painted.push_back({meshes[i], parts[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        writeStlBinary(all, directory + "/gearmotor.stl");
        std::printf("[%6.1f s] wrote gearmotor.step and gearmotor.stl (%zu triangles)\n", seconds(), all.triangles.size());

        // Cut open: the quarter towards the camera and up taken away from
        // the housings, the fasteners there left out, the gears whole.
        const brep::Body quarter = brep::makeBox({400.0, 400.0, 700.0}, {-200.0, -200.0, 260.0});
        std::vector<brep::Body> opened;
        std::vector<std::size_t> openedFrom;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const Part& p = parts[i];
            brep::Body b = p.body;
            if (p.kind == kOpened) {
                b = step(p.name.c_str(), "cut away a quarter", b, [&](const brep::Body& x) { return x - quarter; });
            } else if (p.kind == kFastener) {
                const auto box = boundsOf(meshes[i]);  // laid down: up is -x before, near is -y
                const Vec3 c = (box.first + box.second) * 0.5;
                if (c.z > 130.0 && c.y < 0.0) continue;
            }
            if (b.faces.empty()) continue;
            opened.push_back(laidDown(b));
            openedFrom.push_back(i);
        }
        const std::vector<TriMesh> openedMeshes = meshesOf(opened);
        std::vector<Painted> cut;
        for (std::size_t i = 0; i < opened.size(); ++i) cut.push_back({openedMeshes[i], parts[openedFrom[i]].colour});
        std::printf("[%6.1f s] cut open: %zu parts\n", seconds(), cut.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.25 * (box.second.x - box.first.x);
        const Shadow shadow = castShadow(painted, 0.0);
        const Shadow cutShadow = castShadow(cut, 0.0);
        writePng(picture(painted, -55.0, 24.0, 2400, 1350, &middle, across, &shadow), directory + "/gearmotor.png");
        writePng(picture(painted, 125.0, 20.0, 2400, 1350, &middle, across, &shadow), directory + "/gearmotor_back.png");
        writePng(picture(cut, -70.0, 30.0, 2400, 1350, &middle, across, &cutShadow), directory + "/gearmotor_cutaway.png");
        writePng(picture(cut, -95.0, 12.0, 2400, 1350, &middle, 0.85 * across, &cutShadow), directory + "/gearmotor_cutaway_side.png");

        // Close-ups: the gear train and the motor inside.
        std::vector<Painted> train, inside;
        for (std::size_t i = 0; i < cut.size(); ++i) {
            const Part& p = parts[openedFrom[i]];
            if (p.kind == kFastener) continue;
            const auto has = [&](const char* word) { return p.name.find(word) != std::string::npos; };
            if (has("planet") || has("sun") || has("carrier") || has("ring gear") || has("output shaft")) train.push_back(cut[i]);
            const auto b = boundsOf(cut[i].mesh);
            if (0.5 * (b.first.x + b.second.x) < -30.0 && !has("foot")) inside.push_back(cut[i]);
        }
        writePng(picture(train, -60.0, 28.0, 2400, 1350), directory + "/gearmotor_gear_train.png");
        writePng(picture(inside, -70.0, 26.0, 2400, 1350), directory + "/gearmotor_motor_inside.png");

        // Taken apart: along the axis, spread out from the middle, each part
        // also moved its own way.
        std::vector<Painted> apart;
        std::vector<Vec3> away(parts.size());
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const auto b = boundsOf(meshes[i]);
            away[i] = Vec3{1.1 * 0.5 * (b.first.x + b.second.x), 0.0, 0.0} + laidDown(parts[i].extra) * 1.5;
            Painted moved = painted[i];
            for (Vec3& v : moved.mesh.vertices) v = v + away[i];
            apart.push_back(std::move(moved));
        }
        writePng(picture(apart, -60.0, 26.0, 2400, 1350), directory + "/gearmotor_exploded.png");
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            // The parts come in: the feet first, then from the back to the
            // output, each from where it lies taken apart and from above.
            std::vector<std::size_t> order(parts.size());
            std::vector<double> key(parts.size());
            for (std::size_t i = 0; i < parts.size(); ++i) {
                order[i] = i;
                const auto b = boundsOf(meshes[i]);
                key[i] = 0.5 * (b.first.x + b.second.x) + (parts[i].kind == kFastener ? 60.0 : 0.0);
                if (parts[i].name.find("foot") != std::string::npos && parts[i].kind != kFastener) key[i] = -1e9;
            }
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return key[a] < key[b]; });
            std::vector<Vec3> from(parts.size());
            for (std::size_t i = 0; i < parts.size(); ++i) from[i] = away[i] * 0.8 + Vec3{0.0, 0.0, 260.0};
            makeAssemblyFilm(directory, "gearmotor", painted, order, from, middle, 1.1 * across, 45.0, -80.0, -40.0, 22.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "gearmotor_cutaway", cut, 0.0, 20.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

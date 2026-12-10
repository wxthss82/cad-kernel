// An original single-seat fighter, made up for this example: a fuselage
// with a hard chine along its forebody, a bubble canopy, side intakes, a
// cranked delta wing, two tails canted outwards, all-moving tailplanes,
// two engines, landing gear and four missiles under the wings. About
// 18 m long. Not taken from any real aircraft.
//
// Wings, tails and tailplanes are lofted through NACA four-digit sections;
// flaps and ailerons are carved out of the wings.
//
// x runs from the nose to the tail, y to the left (port), z up from the
// ground; mm.
//
//   cad_fighter [directory] [--film]   writes fighter.step, fighter.stl, three pictures and
//                                      fighter_showcase.mp4 (the finished jet, all the way round)
//
// --film also writes fighter_film.mp4, the jet being built step by step,
// and fighter_film_captions.tsv (see tools/film_compose.py).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/io.hpp"
#include "cad/nurbs.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using nurbs::Curve;
using nurbs::Surface;

namespace {

using namespace showcase;

const Vec3 kX{1, 0, 0}, kY{0, 1, 0}, kZ{0, 0, 1};
const double kLength = 17000.0;
// The wing's chord plane: high enough that its underside meets the
// fuselage well above the chine, where the skin's two patches meet.
const double kWingZ = 2620.0;

const Vec3 kSkin{0.56, 0.59, 0.63}, kDarkSkin{0.42, 0.45, 0.49}, kCanopy{0.16, 0.15, 0.10}, kIntake{0.08, 0.08, 0.09},
    kNozzle{0.30, 0.29, 0.28}, kGear{0.75, 0.76, 0.77}, kTyre{0.06, 0.06, 0.06}, kMissile{0.90, 0.90, 0.88};

// ---- the fuselage: superelliptic sections with a hard chine along the forebody

const Profile kHalfWidth{{0, 300, 1500, 3500, 5500, 9000, 14000, 16000, kLength}, {90, 260, 560, 820, 1080, 1280, 1230, 1120, 1000}};
const Profile kTop{{0, 800, 2000, 3000, 5000, 7000, 11000, 15000, kLength}, {2460, 2650, 2900, 3050, 3150, 3180, 3120, 2980, 2850}};
const Profile kBottom{{0, 800, 2000, 6000, 15000, kLength}, {2360, 2200, 2000, 1800, 1850, 2050}};
const Profile kSquare{{0, 2000, 8000, kLength}, {2.2, 2.8, 3.4, 3.0}};
const Profile kChineDepth{{0, 1000, 6000, 9000}, {20.0, 70.0, 70.0, 0.0}};

double chineLine(double x) { return kBottom(x) + 0.42 * (kTop(x) - kBottom(x)); }
double chineIn(double x, double z) {
    const double reach = 0.9 * (chineLine(x) - kBottom(x)), steep = 0.25;
    const double q = (chineLine(x) - z) / reach;
    if (q <= 0.0 || q >= 1.0) return 0.0;
    const auto smooth = [](double t) { return t * t * (3.0 - 2.0 * t); };
    const double t = q / steep;
    return kChineDepth(x) * (q < steep ? t * (2.0 - t) : 1.0 - smooth((q - steep) / (1.0 - steep)));
}

std::vector<Vec3> fuselageSection(double x, int below, int above) {
    const double zb = kBottom(x), zt = kTop(x), w = kHalfWidth(x), n = kSquare(x);
    const double zc = 0.5 * (zb + zt), h = 0.5 * (zt - zb);
    const auto pointAt = [&](double angle) {
        const double c = std::max(std::cos(angle), 0.0), s = std::sin(angle);
        double y = w * std::pow(c, 2.0 / n);
        const double z = zc + h * (s < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(s), 2.0 / n);
        y -= chineIn(x, z) * std::min(1.0, y / (0.8 * w));
        return Vec3{x, y, z};
    };
    const double up = (chineLine(x) - zc) / h;
    const double turn = std::asin((up < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(up), 0.5 * n));
    std::vector<Vec3> lower, upper;
    for (int i = 0; i <= 2000; ++i) {
        lower.push_back(pointAt(-0.5 * kPi + (turn + 0.5 * kPi) * i / 2000));
        upper.push_back(pointAt(turn + (0.5 * kPi - turn) * i / 2000));
    }
    lower.front().y = upper.back().y = 0.0;
    upper.front() = lower.back();
    std::vector<Vec3> out = evenly(lower, below);
    const std::vector<Vec3> rest = evenly(upper, above);
    out.insert(out.end(), rest.begin() + 1, rest.end());
    return out;
}

// A solid from half cross-sections that begin and end in a mirror plane:
// a skin through them (in patches meeting along the given columns), flat
// ends, and the mirror image in the plane dot(normal, p) == w.
nurbs::Shell solidThrough(const std::vector<std::vector<Vec3>>& grid, const std::vector<int>& creases, const Vec3& normal,
                          double w = 0.0) {
    const std::vector<Surface> skin = nurbs::interpolateCreased(grid, creases, 3, 3);
    // The flat ends are outlined by points along the ends of the skin: too
    // far apart and they miss its edges, too close and they weld together.
    // Which spacing joins up depends on the size; the first that does is kept.
    nurbs::Shell shell;
    for (const double spacing : {4.5, 3.5, 5.5, 3.0, 6.5, 2.5, 8.0, 2.0}) {
        std::vector<nurbs::TrimmedSurface> faces;
        for (const Surface& patch : skin) faces.push_back(nurbs::trimmed(patch));
        for (const bool first : {true, false}) {
            std::vector<Vec3> outline;
            for (const Surface& patch : skin) {
                const double u = first ? patch.firstU() : patch.lastU();
                const int n = std::clamp(static_cast<int>(patch.isoU(u).length() / spacing), 16, 900);
                if (!outline.empty()) outline.pop_back();
                for (int i = 0; i <= n; ++i) outline.push_back(patch.at(u, patch.firstV() + (patch.lastV() - patch.firstV()) * i / n));
            }
            faces.push_back(nurbs::flat(outline));
        }
        shell = nurbs::symmetric(nurbs::sew(faces), normal, w);
        if (shell.closed()) break;
    }
    return shell;
}

// ---- lifting surfaces: NACA four-digit sections along a span

struct Station {
    double span, leading, chord;
};

// The upper half of a symmetric section of the given thickness (a share
// of the chord), in the plane y = span with the chord along x at z = 0:
// up the blunt trailing edge (0.8 % of the chord thick; real wings
// are blunt too, and a knife edge would leave slivers wherever it is cut across), then
// round to the leading edge.
std::vector<Vec3> airfoilHalf(const Station& s, double thickness, int count) {
    std::vector<Vec3> out{{s.leading + s.chord, s.span, 0.0}};
    const double blunt = 0.004 * s.chord;
    for (int i = 0; i < count; ++i) {
        const double theta = kPi * (1.0 - static_cast<double>(i) / (count - 1));
        const double xi = 0.5 * (1.0 - std::cos(theta));  // 1 at the trailing edge, 0 at the leading
        const double z = 5.0 * thickness * s.chord *
                             (0.2969 * std::sqrt(xi) - 0.1260 * xi - 0.3516 * xi * xi + 0.2843 * xi * xi * xi -
                              0.1015 * xi * xi * xi * xi) +
                         blunt * xi;
        out.push_back({s.leading + xi * s.chord, s.span, i + 1 == count ? 0.0 : z});
    }
    return out;
}

// A wing (or tail) along y through the stations, its chord plane at z = 0,
// closed with flat ends. The trailing edge is a patch of its own.
nurbs::Shell lifting(const std::vector<Station>& stations, double thickness) {
    std::vector<std::vector<Vec3>> grid;
    for (const Station& s : stations) grid.push_back(airfoilHalf(s, thickness, 25));
    return solidThrough(grid, {1}, kZ, 0.0);
}

// A body of revolution about a line along x through (y, z): the profile
// gives the radius along it, from a point on the axis to another.
nurbs::Shell turnedX(const std::vector<std::pair<double, double>>& profile, double y, double z, double turn = 0.37) {
    std::vector<Vec3> points;
    for (const auto& [x, r] : profile) points.push_back({x, y, z + r});
    const nurbs::Shell shell = nurbs::sew({nurbs::trimmed(nurbs::revolve(nurbs::uniform(2, points), {0, y, z}, kX))});
    return shell.rotated({0, y, z}, kX, turn);
}

nurbs::Shell cylinderAlong(const Vec3& base, const Vec3& axis, double radius, double turn = 0.4) {
    return nurbs::prism(nurbs::circle(base, axis.normalized(), radius), axis).rotated(base, axis.normalized(), turn);
}

Mat4 at(double x, double y, double z) { return Mat4::translation({x, y, z}); }

// Where the wing's edges are at a span: leading and trailing, along a
// cranked planform (root, crank, tip).
double wingLeading(double s) { return s < 2200.0 ? 6000.0 + (s - 500.0) * (2800.0 / 1700.0) : 8800.0 + (s - 2200.0) * (2800.0 / 3000.0); }
double wingTrailing(double s) { return s < 2200.0 ? 14200.0 - (s - 500.0) * (600.0 / 1700.0) : 13600.0 - (s - 2200.0) * (700.0 / 3000.0); }

int build(const std::string& directory) {
    nurbs::Assembly jet;
    jet.name = "fighter";
    const int cells = 3;
    const auto scene = [&](const std::string& caption, double secondsLong, int fresh, std::vector<Painted> extra,
                           const nurbs::Shell* body) {
        if (!film.on) return;
        std::vector<Painted> parts;
        if (body) parts.push_back({body->tessellate(cells, cells), kSkin});
        const int count = static_cast<int>(jet.instances.size());
        Vec3 l{1e300, 1e300, 1e300}, h{-1e300, -1e300, -1e300};
        for (int i = 0; i < count; ++i) {
            const nurbs::Instance& instance = jet.instances[static_cast<std::size_t>(i)];
            auto found = film.meshes.find(instance.name);
            if (found == film.meshes.end()) found = film.meshes.emplace(instance.name, jet.placed(i).tessellate(cells, cells)).first;
            const bool isFresh = i >= count - fresh;
            parts.push_back({found->second, isFresh ? kHighlight : jet.parts[static_cast<std::size_t>(instance.part)].colour});
            if (isFresh) {
                for (const Vec3& p : found->second.vertices) {
                    l = {std::min(l.x, p.x), std::min(l.y, p.y), std::min(l.z, p.z)};
                    h = {std::max(h.x, p.x), std::max(h.y, p.y), std::max(h.z, p.z)};
                }
            }
        }
        for (Painted& more : extra) parts.push_back(std::move(more));
        record(caption, secondsLong, std::move(parts));
        if (fresh > 0) aimAt(l, h);
    };
    const auto place = [&](const std::string& name, const nurbs::Shell& shell, const Vec3& colour, const Mat4& where = Mat4::identity()) {
        if (!shell.closed()) throw std::runtime_error("the " + name + " did not close");
        jet.place(jet.add(name, shell, colour), where, name);
    };
    record("#用自己写的 C++ CAD 内核，造一架原创设计的战斗机", 3.0, {});

    // ---- fuselage
    const std::vector<double> stations{0,    120,  350,  700,  1200, 1800, 2600, 3500, 4500, 5500,  6500,  7500,
                                       8500, 9500, 10500, 11500, 12500, 13500, 14500, 15300, 16000, 16600, kLength};
    const int below = 18, above = 22;
    std::vector<std::vector<Vec3>> grid;
    for (const double x : stations) grid.push_back(fuselageSection(x, below, above));
    nurbs::Shell body = solidThrough(grid, {below - 1}, kY);
    say("fuselage", body);
    if (!body.closed()) throw std::runtime_error("the fuselage did not close");
    const nurbs::Shell whole = body;
    if (film.on) {
        std::vector<Painted> lines;
        for (const std::vector<Vec3>& half : grid) {
            lines.push_back({ribbon(half, {14, 0, 0}), kLineColour});
            lines.push_back({ribbon(mirroredLine(half), {14, 0, 0}), kLineColour});
        }
        record("1  机身：23 个横断面，前机身两侧有一道硬折边", 3.5, lines, true);
        record("2  沿断面蒙出机身，镜像成封闭实体", 2.5, {{body.tessellate(cells, cells), kSkin}});
    }

    // ---- canopy: a bubble standing on the fuselage, what lies outside it
    {
        const Profile half{{2700, 3300, 4200, 5300, 6200}, {120, 380, 440, 400, 150}};
        const Profile top{{2700, 3200, 4000, 5000, 5800, 6200}, {2950, 3420, 3640, 3580, 3350, 3120}};
        std::vector<std::vector<Vec3>> bubble;
        for (const double x : {2700.0, 2900.0, 3200.0, 3600.0, 4000.0, 4500.0, 5000.0, 5500.0, 5900.0, 6200.0}) {
            std::vector<Vec3> dense;
            const double zb = 2700.0, zt = top(x), w = half(x), n = 2.3, zc = 0.5 * (zb + zt), hh = 0.5 * (zt - zb);
            for (int i = 0; i <= 1000; ++i) {
                const double a = -0.5 * kPi + kPi * i / 1000;
                const double c = std::max(std::cos(a), 0.0), sn = std::sin(a);
                dense.push_back({x, w * std::pow(c, 2.0 / n), zc + hh * (sn < 0 ? -1.0 : 1.0) * std::pow(std::abs(sn), 2.0 / n)});
            }
            dense.front().y = dense.back().y = 0.0;
            bubble.push_back(evenly(dense, 31));
        }
        const nurbs::Shell canopy = nurbs::subtract(solidThrough(bubble, {}, kY), whole);
        say("canopy", canopy);
        place("canopy", canopy, kCanopy);
        scene("3  座舱盖：一个气泡形实体减去机身，只留外面的部分", 2.5, 1, {}, &body);
    }

    // ---- carved from the fuselage: the two intakes
    const auto take = [&](const std::string& name, const nurbs::Shell& cutter, const Vec3& colour, const std::string& caption) {
        const nurbs::Shell piece = carve(body, cutter, name.c_str());
        place(name, piece, colour);
        scene(caption, 1.8, 1, {}, &body);
    };
    {
        const std::vector<Vec3> mouth{{4700, 1250, 2040}, {4700, 1250, 2600}, {4700, 860, 2600}, {4700, 740, 2040}};
        const nurbs::Shell intake = nurbs::prism(rounded(mouth, 70.0), kX * 1600.0);
        take("intake left", intake, kIntake, "4  从机身上切下零件（橙色）：左进气道");
        take("intake right", intake.mirrored(kY), kIntake, "4  从机身上切下零件（橙色）：右进气道");
    }

    // ---- wings: NACA 0045-ish sections along a cranked planform; flaps and ailerons carved out
    {
        std::vector<Station> st;
        for (const double s : {500.0, 900.0, 1400.0, 1900.0, 2200.0, 2500.0, 3200.0, 4000.0, 4700.0, 5200.0}) {
            st.push_back({s, wingLeading(s), wingTrailing(s) - wingLeading(s)});
        }
        const double zWing = kWingZ;
        const nurbs::Shell wingLocal = lifting(st, 0.045);
        nurbs::Shell left = nurbs::subtract(wingLocal.transformed(at(0, 0, zWing)), whole);
        say("wing", left);
        if (film.on) {
            std::vector<Painted> lines;
            for (const Station& s : st) {
                std::vector<Vec3> top = airfoilHalf(s, 0.045, 25);
                top.erase(top.begin());
                for (Vec3& p : top) p.z += zWing;
                std::vector<Vec3> bottom = top;
                for (Vec3& p : bottom) p.z = 2.0 * zWing - p.z;
                lines.push_back({ribbon(top, {0, 10, 0}), kLineColour});
                lines.push_back({ribbon(bottom, {0, 10, 0}), kLineColour});
            }
            record("5  机翼：沿翼展取 10 个 NACA 翼型，前缘在中段折一下（双三角翼）", 3.0, lines, true);
            aimAt({6000, 500, 2400}, {14200, 5200, 2800});
        }
        const auto flapCutter = [&](double s0, double s1) {
            // The outline starts on its back edge, behind the wing, so its seam
            // crosses nothing.
            const std::vector<Vec3> outline{{wingTrailing(s0) + 150, s0, 2200}, {wingTrailing(s1) + 150, s1, 2200},
                                            {wingTrailing(s1) - 650, s1, 2200}, {wingTrailing(s0) - 650, s0, 2200}};
            return nurbs::prism(rounded(outline, 30.0), kZ * 600.0);
        };
        const nurbs::Shell flap = carve(left, flapCutter(1450.0, 2100.0), "flap");
        const nurbs::Shell aileron = carve(left, flapCutter(2650.0, 4700.0), "aileron");
        place("wing left", left, kSkin);
        place("wing right", left.mirrored(kY), kSkin);
        scene("5  机翼插进机身，减去机身只留外面的部分", 2.0, 2, {}, &body);
        place("flap left", flap, kDarkSkin);
        place("flap right", flap.mirrored(kY), kDarkSkin);
        place("aileron left", aileron, kDarkSkin);
        place("aileron right", aileron.mirrored(kY), kDarkSkin);
        scene("6  从机翼后缘切下襟翼和副翼", 2.5, 4, {}, &body);
    }

    // ---- two tails canted outwards, and the all-moving tailplanes
    {
        std::vector<Station> st;
        for (const double s : {-300.0, 300.0, 1000.0, 1800.0, 2600.0}) {
            const double t = (s + 300.0) / 2900.0;
            st.push_back({s, 13300.0 + 1900.0 * t, 3000.0 - 1900.0 * t});
        }
        const nurbs::Shell tailLocal = lifting(st, 0.04);
        // Span (y) turned up and out: 20 degrees off the vertical.
        const Mat4 stand = at(0, 650, 2900) * Mat4::rotation(kX, 70.0 * kPi / 180.0);
        const nurbs::Shell tail = nurbs::subtract(tailLocal.transformed(stand), whole);
        say("tail", tail);
        place("tail left", tail, kSkin);
        place("tail right", tail.mirrored(kY), kSkin);
        scene("7  双垂尾：同样用翼型放样，向外倾斜 20 度", 2.5, 2, {}, &body);

        std::vector<Station> sp;
        for (const double s : {1150.0, 1700.0, 2400.0, 3000.0, 3500.0}) {
            const double t = (s - 1150.0) / 2350.0;
            sp.push_back({s, 14600.0 + 1700.0 * t, 2600.0 - 1700.0 * t});
        }
        const nurbs::Shell plane = nurbs::subtract(lifting(sp, 0.04).transformed(at(0, 0, 2460)), whole);
        say("tailplane", plane);
        place("tailplane left", plane, kSkin);
        place("tailplane right", plane.mirrored(kY), kSkin);
        scene("8  全动平尾", 2.0, 2, {}, &body);
    }

    // ---- engines: two turned nozzles, hollow, standing out of the flat end
    // of the fuselage (where they start they lie well inside its outline,
    // so the fuselage cuts them square)
    {
        const std::vector<std::pair<double, double>> outside{{16950, 0},  {16950, 330}, {17300, 360},
                                                             {17900, 385}, {18400, 350}, {18400, 0}};
        const std::vector<std::pair<double, double>> inside{{17100, 0},  {17100, 240}, {17700, 300},
                                                            {18400, 310}, {18600, 310}, {18600, 0}};
        const double zAxis = 0.5 * (kBottom(kLength) + kTop(kLength));
        for (const double y : {480.0, -480.0}) {
            nurbs::Shell nozzle = nurbs::subtract(turnedX(outside, y, zAxis, 0.37), turnedX(inside, y, zAxis, 1.1));
            nozzle = nurbs::subtract(nozzle, whole);
            say("nozzle", nozzle);
            place(y > 0 ? "nozzle left" : "nozzle right", nozzle, kNozzle);
        }
        scene("9  两台发动机的尾喷管：旋转体挖空，从机身尾端伸出", 2.5, 2, {}, &body);
    }

    // ---- missiles under the wings, on pylons
    {
        nurbs::Shell missile = turnedX({{0, 0}, {0, 20}, {250, 80}, {500, 90}, {2800, 90}, {3000, 90}, {3000, 0}}, 0, 0, 0.37);
        // Four fins at the tail and four small ones ahead: each set one
        // cross-shaped block along the missile (its outline starts at the
        // tip of an arm, well away from the body), turned to an X.
        const auto cross = [](double x, double length, double reach, double half) {
            std::vector<Vec3> outline;
            for (int arm = 0; arm < 4; ++arm) {
                const double a = 0.5 * kPi * arm;
                const Vec3 out{0, std::cos(a), std::sin(a)}, side{0, -std::sin(a), std::cos(a)};
                const Vec3 o{x, 0, 0};
                outline.push_back(o + out * reach - side * half);
                outline.push_back(o + out * reach + side * half);
                outline.push_back(o + out * half + side * half);
            }
            std::rotate(outline.begin(), outline.begin() + 1, outline.end());
            return nurbs::prism(rounded(outline, 0.4 * half), kX * length).rotated({0, 0, 0}, kX, 0.25 * kPi);
        };
        missile = nurbs::unite(missile, cross(2500.0, 420.0, 280.0, 22.0));
        missile = nurbs::unite(missile, cross(600.0, 200.0, 170.0, 15.0));
        say("missile", missile);
        const int missilePart = jet.add("missile", missile, kMissile);
        const nurbs::Shell pylon = box({0, -45, 0}, {1500, 90, 330});
        const int pylonPart = jet.add("pylon", pylon, kDarkSkin);
        int k = 0;
        for (const double s : {2600.0, 3800.0}) {
            const double x = wingLeading(s) + 0.18 * (wingTrailing(s) - wingLeading(s));
            for (const double side : {1.0, -1.0}) {
                ++k;
                jet.place(pylonPart, at(x + 300, side * s, kWingZ - 380), "pylon " + std::to_string(k));
                jet.place(missilePart, at(x, side * s, kWingZ - 470), "missile " + std::to_string(k));
            }
        }
        scene("10  四枚导弹：弹体旋转体，并上十字形弹翼，挂在挂架上", 3.0, 8, {}, &body);
    }

    // ---- landing gear: struts and wheels
    {
        const auto wheel = [&](double radius, double width) {
            return cylinderAlong({0, -0.5 * width, 0}, kY * width, radius, 0.3);
        };
        const nurbs::Shell noseWheel = wheel(300.0, 180.0), mainWheel = wheel(380.0, 260.0);
        const int noseWheelPart = jet.add("nose wheel", noseWheel, kTyre);
        const int mainWheelPart = jet.add("main wheel", mainWheel, kTyre);
        place("nose strut", cylinderAlong({2600, 0, 300}, kZ * 1850.0, 55.0), kGear);
        jet.place(noseWheelPart, at(2600, 0, 300), "nose wheel");
        for (const double y : {1500.0, -1500.0}) {
            place(y > 0 ? "main strut left" : "main strut right", cylinderAlong({9600, y, 380}, kZ * 1700.0, 80.0), kGear);
            jet.place(mainWheelPart, at(9600, y + (y > 0 ? 140.0 : -140.0), 380), y > 0 ? "main wheel left" : "main wheel right");
        }
        scene("11  起落架：支柱和机轮", 2.5, 6, {}, &body);
    }

    const int bodyPart = jet.add("fuselage", body, kSkin);
    jet.instances.insert(jet.instances.begin(), nurbs::Instance{"fuselage", bodyPart, Mat4::identity()});
    say("fuselage, all cut", body);

    // ---- what came out
    const std::pair<Vec3, Vec3> all = jet.bounds();
    std::printf("\nparts %zu, instances %zu\n", jet.parts.size(), jet.instances.size());
    std::printf("length %.0f, span %.0f, height %.0f\n", all.second.x - all.first.x, all.second.y - all.first.y,
                all.second.z - all.first.z);
    for (std::size_t k = 0; k < jet.parts.size(); ++k) {
        const nurbs::Shell& shell = jet.parts[k].shell;
        std::printf("   %-20s %3zu faces  %9.4f m3\n", jet.parts[k].name.c_str(), shell.faces.size(), shell.volume() * 1e-9);
    }
    nurbs::writeStep(jet, directory + "/fighter.step");
    std::vector<Painted> painted;
    TriMesh everything;
    for (int i = 0; i < static_cast<int>(jet.instances.size()); ++i) {
        const nurbs::Part& part = jet.parts[static_cast<std::size_t>(jet.instances[static_cast<std::size_t>(i)].part)];
        const bool turnedPart = part.name == "missile" || part.name.find("nozzle") != std::string::npos ||
                                part.name.find("wheel") != std::string::npos || part.name == "canopy";
        const int n = turnedPart ? 8 : 4;
        painted.push_back({jet.placed(i).tessellate(n, n), part.colour});
        const TriMesh& mesh = painted.back().mesh;
        const std::uint32_t base = static_cast<std::uint32_t>(everything.vertices.size());
        everything.vertices.insert(everything.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) everything.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    writeStlBinary(everything, directory + "/fighter.stl");
    const Shadow shadow = castShadow(painted, 0.0);
    const Vec3 middle{9000, 0, 2000};
    writePng(picture(painted, 90.0, 0.0, 1600, 640, &middle, 19500.0), directory + "/fighter_side.png");
    writePng(picture(painted, 35.0, 22.0, 1600, 900, &middle, 21000.0, &shadow), directory + "/fighter_front.png");
    writePng(picture(painted, 150.0, 35.0, 1600, 900, &middle, 21000.0, &shadow), directory + "/fighter_rear.png");
    std::printf("[%6.1f s] wrote %s/fighter.step, fighter.stl (%zu triangles) and three pictures\n", seconds(), directory.c_str(),
                everything.triangles.size());
    film.centre = {9000.0, 0.0, 2000.0};
    film.across = 21000.0;
    makeShowcase(directory, "fighter", painted, 0.0, 16.0);
    if (film.on) makeFilm(directory, "fighter", painted, "完成：一架原创设计的战斗机，长约 18 米");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string directory = "out";
        film.centre = {9000.0, 0.0, 2000.0};
        film.across = 21000.0;
        for (int k = 1; k < argc; ++k) {
            if (std::string(argv[k]) == "--film") {
                film.on = true;
            } else {
                directory = argv[k];
            }
        }
        return build(directory);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "fighter: %s\n", error.what());
        return 1;
    }
}

// A Mercedes-Benz saloon, in the proportions of the published figures of
// the long-wheelbase saloon: 4882 mm long, 1820 mm wide, 1461 mm high, 2954 mm between
// the axles. The shape is drawn from those published figures and from what
// such a car looks like; it is not the maker's data.
//
// x runs from the nose to the tail, y to the left, z up from the road; mm.
//
//   cad_benz [directory] [--draft] [--film]   writes benz.step, benz.stl and three pictures
//
// --draft leaves the rounded edges of the rims out and meshes more coarsely:
// about half the time, for trying a change of shape.
// --film also writes benz_film.mp4, the car being built step by step
// (through ffmpeg, which must be on the path), and benz_film_captions.tsv,
// what to say over each step: start and end in seconds, and the text.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <future>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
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

const double kLength = 4882.0, kWidth = 1820.0, kHeight = 1461.0, kWheelbase = 2954.0;
const double kFrontAxle = 830.0, kRearAxle = kFrontAxle + kWheelbase;
const double kTyreRadius = 328.0, kTyreWidth = 225.0, kRimRadius = 216.0;  // 225/50 R 17
const double kTrack = 1590.0;

const Vec3 kY{0, 1, 0};
const Vec3 kPaint{0.78, 0.80, 0.83};

// The car seen from the side and from above.
// (A long bonnet that starts high above an upright nose, the roof at its
// highest over the front seats and falling in one sweep to a short, high
// boot lid: the outline of the current saloon.)
// The nose and the tail are rounded off in every direction: over the last
// few centimetres the top comes down, the floor comes up and the sides
// come in, so that what is left of the end is a small patch.
const Profile kTop{{0, 10, 30, 60, 120, 300, 700, 1100, 1300, 1500, 1800, 2100, 2500, 2900, 3300, 3700, 4000, 4250, 4600,
                    4700, 4780, 4830, 4860, 4875, 4882},
                   {610, 650, 690, 722, 770, 815, 872, 935, 985, 1120, 1310, 1425, 1461, 1456, 1422, 1305, 1182, 1104, 1076,
                    1063, 1046, 1030, 1005, 975, 930}};
const Profile kBottom{{0, 10, 30, 60, 120, 200, 600, 4200, 4650, 4750, 4820, 4855, 4875, 4882},
                      {400, 350, 305, 270, 235, 205, 170, 180, 240, 280, 330, 380, 430, 490}};
const Profile kHalfWidth{{0, 8, 25, 55, 100, 160, 250, 500, 1000, 2000, 3500, 4300, 4600, 4700, 4780, 4830, 4860, 4875, 4882},
                         {300, 420, 520, 610, 690, 750, 810, 880, 905, 910, 910, 895, 860, 830, 770, 700, 610, 500, 320}};
// How square the cross-section is (2 is an ellipse), and how much the
// cabin leans in above the waist.
const Profile kSquare{{0, 500, 1500, 3500, 4882}, {2.6, 3.2, 3.6, 3.6, 2.8}};
const Profile kLean{{1150, 1500, 2100, 3300, 3900, 4250}, {0.0, 0.14, 0.20, 0.20, 0.14, 0.0}};

double waist(double x) { return 960.0 + 40.0 * std::clamp((x - 1300.0) / 2800.0, 0.0, 1.0); }

// The line along the side, from the front wheel arch to the tail lamp:
// below it the side is drawn in, at once just under the line and less and
// less further down, so that the line stands out as a crease. Ahead of the
// wheel arch it only marks where the two halves of the skin meet, and
// drops with the bonnet.
const Profile kShoulder{{900, 1600, 4200, 4700}, {0.0, 1.0, 1.0, 0.0}};
const Profile kShoulderDrop{{0, 250, 450, 700, 900}, {330, 265, 205, 125, 0}};
double shoulderLine(double x) {
    return 885.0 + 30.0 * std::clamp((x - 1300.0) / 3200.0, 0.0, 1.0) - kShoulderDrop(x);
}
double drawnIn(double x, double z) {
    const double depth = 14.0, reach = 330.0, steep = 0.3;
    const double q = (shoulderLine(x) - z) / reach;
    if (q <= 0.0 || q >= 1.0) return 0.0;
    const auto smooth = [](double t) { return t * t * (3.0 - 2.0 * t); };
    const double t = q / steep;
    return depth * kShoulder(x) * (q < steep ? t * (2.0 - t) : 1.0 - smooth((q - steep) / (1.0 - steep)));
}

// The two ribs along the bonnet, from beside the grille back to the foot
// of the windscreen, wider apart there: outboard of each the bonnet falls
// away at once and less and less further out, so that the middle stands
// up as a dome. Beyond the bonnet the line only marks where two patches of
// the skin meet.
const Profile kRib{{300, 550, 1100, 1350}, {0.0, 1.0, 1.0, 0.0}};
const Profile kRibOut{{0, 300, 1300, 4500, 4800, 4860, 4882}, {150, 220, 420, 420, 380, 300, 120}};
double ribDrop(double x, double y) {
    const double depth = 7.0, reach = 220.0, steep = 0.3;
    const double q = (y - kRibOut(x)) / reach;
    if (q <= 0.0 || q >= 1.0) return 0.0;
    const auto smooth = [](double t) { return t * t * (3.0 - 2.0 * t); };
    const double t = q / steep;
    return depth * kRib(x) * (q < steep ? t * (2.0 - t) : 1.0 - smooth((q - steep) / (1.0 - steep)));
}

// The line low along the side, from behind the front wheel arch rising
// to the rear one: below it the sill is drawn in, at once just under the
// line and less and less towards the floor. Elsewhere it only marks where
// two patches of the skin meet.
const Profile kSill{{1250, 1500, 3100, 3360}, {0.0, 1.0, 1.0, 0.0}};
const Profile kSillLine{{0, 1215, 3399, 4882}, {440, 425, 520, 560}};
double sillIn(double x, double z) {
    const double depth = 10.0, reach = 170.0, steep = 0.3;
    const double q = (kSillLine(x) - z) / reach;
    if (q <= 0.0 || q >= 1.0) return 0.0;
    const auto smooth = [](double t) { return t * t * (3.0 - 2.0 * t); };
    const double t = q / steep;
    return depth * kSill(x) * (q < steep ? t * (2.0 - t) : 1.0 - smooth((q - steep) / (1.0 - steep)));
}

// Half a cross-section at a station, finely drawn: from the middle of the
// floor round the side up to the shoulder line, and from there to the
// middle of the top.
struct Outline {
    // Up to the sill line, on to the shoulder line, on to the rib line, on to the top.
    std::vector<std::vector<Vec3>> parts;
};
Outline outline(double x) {
    const double zb = kBottom(x), zt = kTop(x), w = kHalfWidth(x), n = kSquare(x), lean = kLean(x);
    const double zc = 0.5 * (zb + zt), h = 0.5 * (zt - zb), belt = waist(x);
    const double cabin = std::clamp((zt - belt) / 150.0, 0.0, 1.0);
    const double much = cabin * cabin * (3.0 - 2.0 * cabin) * lean;
    const auto pointAt = [&](double angle) {
        const double c = std::max(std::cos(angle), 0.0), s = std::sin(angle);
        double y = w * std::pow(c, 2.0 / n);
        const double z = zc + h * (s < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(s), 2.0 / n);
        if (z > belt && zt > belt) y *= 1.0 - much * std::pow((z - belt) / (zt - belt), 1.3);
        y -= (drawnIn(x, z) + sillIn(x, z)) * std::min(1.0, y / (0.8 * w));
        return Vec3{x, y, z - ribDrop(x, y)};
    };
    // The angle at which the outline reaches a height on the side.
    const auto angleAt = [&](double z, const char* what) {
        const double up = (z - zc) / h;
        if (std::abs(up) >= 0.98) throw std::runtime_error(std::string("the ") + what + " line leaves the body");
        return std::asin((up < 0.0 ? -1.0 : 1.0) * std::pow(std::abs(up), 0.5 * n));
    };
    const double sill = angleAt(kSillLine(x), "sill"), turn = angleAt(shoulderLine(x), "shoulder");
    if (!(sill < turn)) throw std::runtime_error("the sill line lies above the shoulder");
    // Where the rib line crosses: the side falls inwards all the way up.
    const double rib = kRibOut(x);
    if (!(pointAt(turn).y > rib)) throw std::runtime_error("the rib line lies outside the shoulder");
    double lo = turn, hi = 0.5 * kPi;
    for (int pass = 0; pass < 100; ++pass) {
        const double mid = 0.5 * (lo + hi);
        (pointAt(mid).y > rib ? lo : hi) = mid;
    }
    const std::vector<double> at{-0.5 * kPi, sill, turn, 0.5 * (lo + hi), 0.5 * kPi};
    const int fine = 2000;
    Outline out;
    for (std::size_t k = 0; k + 1 < at.size(); ++k) {
        std::vector<Vec3> part;
        for (int i = 0; i <= fine; ++i) part.push_back(pointAt(at[k] + (at[k + 1] - at[k]) * i / fine));
        if (k > 0) part.front() = out.parts.back().back();
        out.parts.push_back(std::move(part));
    }
    out.parts.front().front().y = out.parts.back().back().y = 0.0;
    return out;
}

// The same as `count` points evenly spaced along it.
std::vector<Vec3> section(double x, int count) {
    const Outline o = outline(x);
    std::vector<Vec3> all = o.parts.front();
    for (std::size_t k = 1; k < o.parts.size(); ++k) all.insert(all.end(), o.parts[k].begin() + 1, o.parts[k].end());
    return evenly(all, count);
}

// And as so many points along each part (up to the sill line, on to the
// shoulder line, on to the rib line, on to the top), evenly spaced: the
// points two parts share are on the lines.
std::vector<Vec3> sectionAtLines(double x, const std::vector<int>& counts) {
    const Outline o = outline(x);
    std::vector<Vec3> out = evenly(o.parts.front(), counts.front());
    for (std::size_t k = 1; k < o.parts.size(); ++k) {
        const std::vector<Vec3> rest = evenly(o.parts[k], counts[k]);
        out.insert(out.end(), rest.begin() + 1, rest.end());
    }
    return out;
}

// Half a cross-section moved inwards by `depth` all round: what the inside
// of a skin of that thickness looks like.
std::vector<Vec3> sectionWithin(double x, int count, double depth) {
    const std::vector<Vec3> outer = section(x, 1200);
    std::vector<Vec3> dense;
    for (std::size_t i = 0; i < outer.size(); ++i) {
        const Vec3 along = outer[std::min(i + 1, outer.size() - 1)] - outer[i > 0 ? i - 1 : 0];
        Vec3 inwards = Vec3{0, -along.z, along.y}.normalized();
        if (i == 0) inwards = {0, 0, 1};
        if (i + 1 == outer.size()) inwards = {0, 0, -1};
        Vec3 p = outer[i] + inwards * depth;
        p.y = std::max(p.y, 0.0);
        dense.push_back(p);
    }
    dense.front().y = dense.back().y = 0.0;
    return evenly(dense, count);
}

// How far out the side of the body is at a station and a height.
double sideAt(double x, double z) {
    const std::vector<Vec3> points = section(x, 400);
    double y = 0.0;
    for (std::size_t i = 0; i + 1 < points.size(); ++i) {
        if ((points[i].z - z) * (points[i + 1].z - z) <= 0.0) y = std::max(y, 0.5 * (points[i].y + points[i + 1].y));
    }
    return y;
}

std::string chineseName(const std::string& name) {
    static const std::map<std::string, std::string> names{
        {"front side windows", "前侧窗玻璃"}, {"rear side windows", "后侧窗玻璃"}, {"windscreen", "前风挡玻璃"},
        {"rear window", "后风挡玻璃"}, {"door handle rear left", "左后门把手"}, {"door handle front left", "左前门把手"},
        {"rear door left", "左后门"}, {"front door left", "左前门"}, {"door handle rear right", "右后门把手"},
        {"door handle front right", "右前门把手"}, {"rear door right", "右后门"}, {"front door right", "右前门"},
        {"headlamp left", "左前灯"}, {"headlamp right", "右前灯"}, {"tail lamp left", "左尾灯"},
        {"tail lamp right", "右尾灯"}, {"star", "三叉星"}, {"badge", "圆徽"}, {"grille", "格栅"},
        {"bonnet", "发动机盖"}, {"boot lid", "行李箱盖"}, {"front bumper", "前保险杠"}, {"rear bumper", "后保险杠"}};
    const auto found = names.find(name);
    return found == names.end() ? name : found->second;
}

int build(const std::string& directory, bool draft) {
    // ---- the body: a skin through cross-sections, closed at the ends, and its mirror image
    // Close together at the ends, where the nose and the tail turn round.
    const std::vector<double> stations{0,    8,    25,   55,   100,  160,  250,  350,  450,  700,  950,  1150, 1300,
                                       1450, 1650, 1850, 2050, 2300, 2600, 2900, 3200, 3450, 3700, 3900, 4100, 4300,
                                       4500, 4600, 4700, 4780, 4830, 4860, 4875, kLength};
    // A solid from half cross-sections: a skin through them (in patches that
    // meet along the given columns of points, where it may have a crease),
    // flat ends, and the mirror image.
    const auto solidThrough = [](const std::vector<std::vector<Vec3>>& grid, const std::vector<int>& creases) {
        const std::vector<Surface> skin = nurbs::interpolateCreased(grid, creases, 3, 3);
        std::vector<nurbs::TrimmedSurface> faces;
        for (const Surface& patch : skin) faces.push_back(nurbs::trimmed(patch));
        for (const bool front : {true, false}) {
            std::vector<Vec3> outline;
            for (const Surface& patch : skin) {
                // About every 3 mm: finer than that the points would weld together.
                const double u = front ? patch.firstU() : patch.lastU();
                const int n = std::clamp(static_cast<int>(patch.isoU(u).length() / 3.0), 16, 600);
                if (!outline.empty()) outline.pop_back();  // the corner, once
                for (int i = 0; i <= n; ++i) outline.push_back(patch.at(u, patch.firstV() + (patch.lastV() - patch.firstV()) * i / n));
            }
            faces.push_back(nurbs::flat(outline));
        }
        return nurbs::symmetric(nurbs::sew(faces), kY);
    };
    // Points across each part of a section: floor to sill line, on to the
    // shoulder, on to the rib, on to the top.
    const std::vector<int> counts{26, 13, 17, 10};
    std::vector<int> creases;
    for (std::size_t k = 0, column = 0; k + 1 < counts.size(); ++k) {
        column += static_cast<std::size_t>(counts[k] - 1);
        creases.push_back(static_cast<int>(column));
    }
    std::vector<std::vector<Vec3>> grid;
    for (const double x : stations) grid.push_back(sectionAtLines(x, counts));
    nurbs::Shell body = solidThrough(grid, creases);
    say("body", body);
    if (!body.closed()) throw std::runtime_error("the body did not close");
    if (film.on) {
        record("#用自己写的 C++ CAD 内核，一步一步造一辆奔驰轿车", 3.0, {});
        std::vector<Painted> lines;
        for (const double x : stations) {
            const std::vector<Vec3> half = section(x, 240);
            lines.push_back({ribbon(half, {6, 0, 0}), kLineColour});
            lines.push_back({ribbon(mirroredLine(half), {6, 0, 0}), kLineColour});
        }
        record("1  按公开尺寸（长 4882、宽 1820、高 1461 毫米）画出 27 个横断面", 4.5, lines, true);
        for (const int column : creases) {
            std::vector<Vec3> points;
            for (const std::vector<Vec3>& row : grid) points.push_back(row[static_cast<std::size_t>(column)]);
            const Curve along = nurbs::interpolate(points);
            std::vector<Vec3> line;
            for (int i = 0; i <= 400; ++i) line.push_back(along.at(along.first() + (along.last() - along.first()) * i / 400));
            lines.push_back({ribbon(line, {0, 0, 8}), kCreaseColour});
            lines.push_back({ribbon(mirroredLine(line), {0, 0, 8}), kCreaseColour});
        }
        record("2  在断面上取三条折线：门槛线、肩线、发动机盖上的筋", 3.0, lines);
        record("3  沿断面蒙出车身：四张曲面在折线上精确相接，左右镜像成封闭实体", 3.5,
               {{body.tessellate(2, 2), kPaint}});
    }
    const nurbs::Shell whole = body;  // before anything is cut out of it

    // ---- wheel arches: round cutters from inside the body out through its side
    const double archRadius = 385.0, archInner = 555.0;
    if (film.on) {
        std::vector<Painted> parts{{body.tessellate(2, 2), kPaint}};
        for (const double axle : {kFrontAxle, kRearAxle}) {
            const nurbs::Shell left = nurbs::prism(nurbs::circle({axle, archInner, kTyreRadius}, kY, archRadius), kY * 520.0);
            parts.push_back({left.tessellate(2, 2), kHighlight});
            parts.push_back({left.mirrored(kY).tessellate(2, 2), kHighlight});
        }
        record("4  用四个圆柱从车身里切出轮拱", 2.5, parts);
    }
    for (const double axle : {kFrontAxle, kRearAxle}) {
        // Turned about its own axis so that its seam meets nothing head on.
        const nurbs::Shell left = nurbs::prism(nurbs::circle({axle, archInner, kTyreRadius}, kY, archRadius), kY * 520.0)
                                      .rotated({axle, 0, kTyreRadius}, kY, 0.37);
        body = nurbs::subtract(body, left);
        body = nurbs::subtract(body, left.mirrored(kY));
    }
    say("with wheel arches", body);
    record("4  用四个圆柱从车身里切出轮拱", 1.5, {{body.tessellate(2, 2), kPaint}});
    if (!body.closed()) throw std::runtime_error("the wheel arches left the body open");
    const double beforeCarving = body.volume();

    // ---- glass, lamps and grille: carved out of the body, flush with it
    const Vec3 dark{0.06, 0.08, 0.10};
    nurbs::Assembly car;
    car.name = "Mercedes-Benz saloon";
    // A scene of the car as it stands: the body (while it is still apart
    // from the parts), the parts placed so far with the newest `fresh` of
    // them picked out, and whatever else is given.
    bool bodyApart = true;
    const int filmCells = draft ? 2 : 3;
    const auto shoot = [&](const std::string& caption, double secondsLong, int fresh, std::vector<Painted> extra) {
        if (!film.on) return;
        std::vector<Painted> parts;
        if (bodyApart) parts.push_back({body.tessellate(filmCells, filmCells), kPaint});
        const int count = static_cast<int>(car.instances.size());
        for (int i = 0; i < count; ++i) {
            const nurbs::Instance& instance = car.instances[static_cast<std::size_t>(i)];
            const nurbs::Part& part = car.parts[static_cast<std::size_t>(instance.part)];
            auto found = film.meshes.find(instance.name);
            if (found == film.meshes.end()) {
                const int cells = part.name == "rim" ? 1 : filmCells;
                found = film.meshes.emplace(instance.name, car.placed(i).tessellate(cells, cells)).first;
            }
            parts.push_back({found->second, i >= count - fresh ? kHighlight : part.colour});
        }
        for (Painted& more : extra) parts.push_back(std::move(more));
        record(caption, secondsLong, std::move(parts));
        if (fresh > 0) {
            Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
            for (int i = count - fresh; i < count; ++i) {
                for (const Vec3& p : film.meshes.at(car.instances[static_cast<std::size_t>(i)].name).vertices) {
                    low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
                    high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
                }
            }
            aimAt(low, high);
        }
    };
    const auto addPiece = [&](const char* name, const nurbs::Shell& piece, const Vec3& colour) {
        car.place(car.add(name, piece, colour));
        shoot("5  从车身上切下零件（橙色）：" + chineseName(name), 1.3, 1, {});
    };
    double taken = 0.0;  // the volume carved out of the body
    const auto take = [&](const nurbs::Shell& cutter, const char* name) {
        nurbs::Shell piece = carve(body, cutter, name);
        taken += piece.volume();
        return piece;
    };
    // Glass: what a window opening holds of the body is a block; the pane
    // is the outer few millimetres of it, the part outside a second body
    // drawn that much further in.
    const double glassThickness = 8.0;
    std::vector<std::vector<Vec3>> gridWithin;
    for (const double x : stations) {
        if (x >= 700.0 && x <= 4500.0) gridWithin.push_back(sectionWithin(x, 41, glassThickness));
    }
    const nurbs::Shell within = solidThrough(gridWithin, {});
    say("body within the glass", within);
    if (!within.closed()) throw std::runtime_error("the body within the glass did not close");
    const auto addGlass = [&](const char* name, const nurbs::Shell& block) {
        const nurbs::Shell pane = nurbs::subtract(block, within);
        say((std::string(name) + ", pane").c_str(), pane);
        if (pane.faces.empty() || !pane.closed()) throw std::runtime_error(std::string("no pane for the ") + name);
        addPiece(name, pane, dark);
    };
    // Side windows: two openings right through the cabin, from the side,
    // with the pillar between the doors left standing. The sill and the
    // top of the rear one are not quite in line with those of the front
    // one: walls of two cutters must not lie in one plane.
    {
        const std::vector<Vec3> front{{1480, -1000, 1005}, {2290, -1000, 1017.3}, {2290, -1000, 1345.3}, {2080, -1000, 1330}};
        addGlass("front side windows", take(nurbs::prism(rounded(front, 55.0), kY * 2000.0), "front side windows"));
        const std::vector<Vec3> rear{{2380, -1000, 1023.0}, {3790, -1000, 1040},  {3500, -1000, 1295},
                                     {3100, -1000, 1345},   {2600, -1000, 1368}, {2380, -1000, 1347.0}};
        addGlass("rear side windows", take(nurbs::prism(rounded(rear, 55.0), kY * 2000.0), "rear side windows"));
    }
    // Windscreen and rear window: openings from the front and from the back.
    // Each outline begins on its side, not in the middle: where it begins
    // is the seam of the cutter's wall, and the two halves of the body
    // meet in the middle.
    {
        // Its lower edge is kept clear below the floor of the side opening
        // (1005 to 1040): an edge of a cutter must not lie in a face of the body.
        const std::vector<Vec3> front{{1050, 640, 992}, {1050, 545, 1500}, {1050, -545, 1500}, {1050, -640, 992}};
        addGlass("windscreen", take(nurbs::prism(rounded(front, 60.0), Vec3{915, 0, 0}), "windscreen"));
        const std::vector<Vec3> rear{{3475, 600, 1118}, {3475, 520, 1500}, {3475, -520, 1500}, {3475, -600, 1118}};
        addGlass("rear window", take(nurbs::prism(rounded(rear, 60.0), Vec3{1000, 0, 0}), "rear window"));
    }
    // Doors: the side of the body between the arches, from the sill up
    // into the window opening, taken off as one slab and then parted into
    // front and rear door, so that the two meet without a gap.
    {
        const Vec3 paint{0.78, 0.80, 0.83};
        const std::vector<Vec3> outline{{1330, 700, 240}, {3300, 700, 240}, {3300, 700, 620},
                                        {3560, 700, 800}, {3640, 700, 1075}, {1330, 700, 1075}};
        const nurbs::Shell slab = nurbs::prism(rounded(outline, 40.0), kY * 400.0);
        const nurbs::Shell parting = box({2330, 600, 100}, {1700, 600, 1100});
        // A handle on each door: a bar below the window, flush with the
        // door and as deep as the outer 50 mm or so of it.
        const auto handleAt = [&](double x) {
            const std::vector<Vec3> bar{{x, 850, 942}, {x + 190, 850, 942}, {x + 190, 850, 974}, {x, 850, 974}};
            return nurbs::prism(rounded(bar, 13.0), kY * 300.0);
        };
        const nurbs::Shell handleFront = handleAt(2085.0), handleRear = handleAt(3225.0);
        const Vec3 chrome{0.86, 0.87, 0.88};
        nurbs::Shell left = take(slab, "doors left");
        nurbs::Shell rearLeft = carve(left, parting, "rear door left");
        addPiece("door handle rear left", carve(rearLeft, handleRear, "door handle rear left"), chrome);
        addPiece("door handle front left", carve(left, handleFront, "door handle front left"), chrome);
        addPiece("rear door left", rearLeft, paint);
        addPiece("front door left", left, paint);
        nurbs::Shell right = take(slab.mirrored(kY), "doors right");
        nurbs::Shell rearRight = carve(right, parting.mirrored(kY), "rear door right");
        addPiece("door handle rear right", carve(rearRight, handleRear.mirrored(kY), "door handle rear right"), chrome);
        addPiece("door handle front right", carve(right, handleFront.mirrored(kY), "door handle front right"), chrome);
        addPiece("rear door right", rearRight, paint);
        addPiece("front door right", right, paint);
    }
    // Lamps and grille, each an outline seen from the front or from behind,
    // pushed into the body. The headlamps are slim and narrow towards the
    // grille; the grille is wider at the bottom than at the top, with the
    // star on a round badge in its middle; the tail lamps are flat
    // triangles that point inwards.
    {
        const Vec3 lens{0.92, 0.93, 0.90}, red{0.62, 0.04, 0.05}, black{0.10, 0.10, 0.11}, chrome{0.86, 0.87, 0.88};
        // (Its lower edge rises outwards: it has to cross the rim of the flat
        // of the nose, which falls outwards there, and not run along it.)
        const std::vector<Vec3> headOutline{{-60, 310, 638}, {-60, 560, 650}, {-60, 800, 692},
                                            {-60, 842, 768}, {-60, 600, 762}, {-60, 330, 706}};
        const nurbs::Shell head = nurbs::prism(rounded(headOutline, 22.0), Vec3{420, 0, 0});
        addPiece("headlamp left", take(head, "headlamp left"), lens);
        addPiece("headlamp right", take(head.mirrored(kY), "headlamp right"), lens);
        const std::vector<Vec3> tailOutline{{4950, 805, 872}, {4950, 812, 978}, {4950, 520, 990},
                                            {4950, 250, 968}, {4950, 250, 928}, {4950, 500, 888}};
        const nurbs::Shell tail = nurbs::prism(rounded(tailOutline, 18.0), Vec3{-250, 0, 0});
        addPiece("tail lamp left", take(tail, "tail lamp left"), red);
        addPiece("tail lamp right", take(tail.mirrored(kY), "tail lamp right"), red);
        // The outline of the grille begins on its side: not in the middle, where the halves of the body meet.
        const std::vector<Vec3> grilleOutline{{-60, 300, 640}, {-60, 362, 420}, {-60, -362, 420}, {-60, -300, 640}};
        nurbs::Shell grille = take(nurbs::prism(rounded(grilleOutline, 45.0), Vec3{200, 0, 0}), "grille");
        const nurbs::Shell badge =
            nurbs::prism(nurbs::circle({-40, 0, 533}, {1, 0, 0}, 64.0), Vec3{100, 0, 0}).rotated({0, 0, 533}, {1, 0, 0}, 0.4);
        nurbs::Shell disc = carve(grille, badge, "badge");
        // The star: three points, one straight up, cut half as deep as the
        // badge. Its points and the notches between them are 5 mm wide
        // and not sharp: the outline has to cross the middle of the car,
        // where the halves of the body meet, and not turn a corner on it.
        std::vector<Vec3> starOutline;
        for (int k = 0; k < 6; ++k) {
            const double angle = kPi / 6.0 + k * kPi / 3.0, reach = k % 2 == 0 ? 11.0 : 57.0;
            for (const double side : {-1.0, 1.0}) {
                const double a = angle + side * 2.5 / reach;
                starOutline.push_back({-40, reach * std::cos(a), 533 + reach * std::sin(a)});
            }
        }
        starOutline.push_back(starOutline.front());
        addPiece("star", carve(disc, nurbs::prism(nurbs::uniform(1, starOutline), Vec3{70, 0, 0}), "star"), chrome);
        addPiece("badge", disc, {0.16, 0.17, 0.19});
        addPiece("grille", grille, black);
    }
    // Bonnet and boot lid: cut from above, down to a level clear above
    // the wheel arches. Each outline begins on a side, away from the middle.
    {
        const Vec3 paint{0.78, 0.80, 0.83};
        const std::vector<Vec3> bonnet{{380, 560, 1300}, {1250, 720, 1300}, {1250, -720, 1300}, {380, -560, 1300}};
        addPiece("bonnet", take(nurbs::prism(rounded(bonnet, 70.0), Vec3{0, 0, -565}), "bonnet"), paint);
        const std::vector<Vec3> lid{{4150, 600, 1300}, {4690, 600, 1300}, {4690, -600, 1300}, {4150, -600, 1300}};
        addPiece("boot lid", take(nurbs::prism(rounded(lid, 60.0), Vec3{0, 0, -370}), "boot lid"), paint);
    }
    // Bumpers: the lower front and rear of the body, each back to the
    // middle of its wheel arch. Cut last, so that the grille keeps its
    // lower part.
    {
        const Vec3 paint{0.78, 0.80, 0.83};
        addPiece("front bumper", take(box({-100, -1000, 100}, {740, 2000, 440}), "front bumper"), paint);
        addPiece("rear bumper", take(box({4000, -1000, 100}, {1000, 2000, 590}), "rear bumper"), paint);
    }
    say("body, all cut", body);
    const double afterCarving = body.volume();
    // The cabin: the space between the wheel arches, inside a body drawn
    // 45 mm further in, taken out of the body. It opens into the window
    // and door openings.
    {
        std::vector<std::vector<Vec3>> gridCabin;
        for (const double x : {1360.0, 1450.0, 1650.0, 1850.0, 2050.0, 2300.0, 2600.0, 2900.0, 3200.0, 3340.0}) {
            gridCabin.push_back(sectionWithin(x, 41, 45.0));
        }
        const nurbs::Shell cabin = solidThrough(gridCabin, {});
        bodyApart = false;
        shoot("6  座舱：车身向里收 45 毫米的空腔，挖掉后和门窗开口相通", 2.5, 0, {{cabin.tessellate(2, 2), kHighlight}});
        bodyApart = true;
        say("cabin", cabin);
        if (!cabin.closed()) throw std::runtime_error("the cabin did not close");
        body = nurbs::subtract(body, cabin);
        say("body with its cabin", body);
        if (!body.closed()) throw std::runtime_error("the cabin left the body open");
    }
    const int bodyPart = car.add("body", body, {0.78, 0.80, 0.83});
    car.instances.insert(car.instances.begin(), nurbs::Instance{"body", bodyPart, Mat4::identity()});
    bodyApart = false;

    // ---- wheels: a turned shape, cut into tyre and rim; made once, set down four times
    {
        const double R = kTyreRadius, w = 0.5 * kTyreWidth, c = 38.0;
        const Curve profile = nurbs::uniform(2, {{0, -w, 0}, {0.5 * R, -w, 0}, {R - c, -w, 0}, {R, -w, 0}, {R, -w + c, 0},
                                                 {R, w - c, 0}, {R, w, 0}, {R - c, w, 0}, {0.5 * R, w, 0}, {0, w, 0}});
        const nurbs::Shell wheel = nurbs::sew({nurbs::trimmed(nurbs::revolve(profile, {0, 0, 0}, kY))});
        say("wheel blank", wheel);
        const nurbs::Shell bore =
            nurbs::prism(nurbs::circle({0, -200, 0}, kY, kRimRadius), kY * 400.0).rotated({0, 0, 0}, kY, 0.41);
        const nurbs::Shell tyre = nurbs::subtract(wheel, bore);
        nurbs::Shell rim = nurbs::common(wheel, bore);
        say("tyre", tyre);
        say("rim blank", rim);
        if (!tyre.closed() || !rim.closed()) throw std::runtime_error("the wheel did not come apart into tyre and rim");
        // Five pockets in the outer side of the rim leave five spokes and a
        // hub. They are set so that the seam of the turned face (towards
        // +x) runs along a spoke.
        const int spokes = 5;
        for (int k = 0; k < spokes; ++k) {
            const double middle = (0.5 + k) * 2.0 * kPi / spokes, half = 0.62 * kPi / spokes;
            const auto at = [&](double r, double t) {
                return Vec3{r * std::cos(middle + t * half), 38.0, r * std::sin(middle + t * half)};
            };
            const double r0 = 74.0, r1 = 192.0;
            const std::vector<Vec3> outline{at(r0, -1), at(r0, 0), at(r0, 1), at(r1, 1), at(r1, 0.5),
                                            at(r1, 0), at(r1, -0.5), at(r1, -1)};
            rim = nurbs::subtract(rim, nurbs::prism(rounded(outline, 16.0), kY * 150.0));
            if (!rim.closed()) throw std::runtime_error("a pocket left the rim open");
            // The edge round the mouth of the pocket and the one round its floor, rounded.
            const Vec3 mouth = at(r1, 0) + kY * (w - 38.0), foot = at(r1, 0);
            if (!draft) rim = nurbs::rounded(rim, {mouth, foot}, 4.0);
        }
        say("rim", rim);
        const int tyrePart = car.add("tyre", tyre, {0.05, 0.05, 0.05});
        const int rimPart = car.add("rim", rim, {0.80, 0.81, 0.83});
        const char* names[4] = {"front left", "rear left", "front right", "rear right"};
        for (int k = 0; k < 4; ++k) {
            Mat4 place = Mat4::translation({k % 2 ? kRearAxle : kFrontAxle, 0.5 * kTrack, kTyreRadius});
            if (k >= 2) place = Mat4::reflection(kY) * place;
            car.place(tyrePart, place, std::string("tyre ") + names[k]);
            car.place(rimPart, place, std::string("rim ") + names[k]);
        }
        shoot("7  车轮：旋转体分成轮胎和轮辋，轮辋上挖出五个凹坑，装到四个位置", 3.0, 8, {});
    }
    // ---- door mirrors: a flattened ball that reaches from inside the door out past the side
    // of the car, trimmed where it meets the body. Set so that the car is 2033 mm wide
    // over them, the published figure.
    {
        const double x = 1480.0, z = 1030.0, y = sideAt(x, z);
        const nurbs::Shell ball = nurbs::sew({nurbs::trimmed(nurbs::sphere({0, 0, 0}, 1.0))})
                                      .transformed(Mat4::translation({x, y + 146.55, z}) * Mat4::rotation({0, 0, 1}, 0.25) *
                                                   Mat4::rotation({1, 0, 0}, 0.30) * Mat4::scaling({64, 182, 74}));
        const nurbs::Shell mirror = nurbs::subtract(ball, whole);
        say("door mirror", mirror);
        if (!mirror.closed()) throw std::runtime_error("the door mirror did not close");
        const int part = car.add("door mirror", mirror, {0.78, 0.80, 0.83});
        car.place(part, Mat4::identity(), "door mirror left");
        car.place(part, Mat4::reflection(kY), "door mirror right");
        shoot("8  后视镜：压扁的球减去车身，左右各一个", 2.0, 2, {});
    }

    // ---- what came out
    const std::pair<Vec3, Vec3> all = car.bounds();
    const std::pair<Vec3, Vec3> shellBox = whole.bounds();
    std::printf("\nparts %zu, instances %zu\n", car.parts.size(), car.instances.size());
    std::printf("length %.1f (wanted %.0f), height %.1f (wanted %.0f)\n", all.second.x - all.first.x, kLength,
                all.second.z - all.first.z, kHeight);
    std::printf("width of the body %.1f (wanted %.0f), with door mirrors %.1f\n", shellBox.second.y - shellBox.first.y, kWidth,
                all.second.y - all.first.y);
    std::printf("wheelbase %.0f, track %.0f, tyres %.0f across\n", kWheelbase, kTrack, 2.0 * kTyreRadius);
    double total = 0.0;
    for (std::size_t k = 0; k < car.instances.size(); ++k) {
        const nurbs::Instance& instance = car.instances[k];
        const nurbs::Shell& shell = car.parts[static_cast<std::size_t>(instance.part)].shell;
        const double volume = shell.volume();
        total += volume;
        std::printf("   %-20s %3zu faces  %9.4f m3\n", instance.name.c_str(), shell.faces.size(), volume * 1e-9);
    }
    // The blocks carved out of the body and what is left of it make up the body again.
    std::printf("body with what was carved out of it %.5f m3, before carving %.5f m3 (off by %.1e)\n",
                (afterCarving + taken) * 1e-9, beforeCarving * 1e-9,
                std::abs(afterCarving + taken - beforeCarving) / beforeCarving);
    const Vec3 centre = car.centroid();
    std::printf("everything %.4f m3; centre of the volumes at (%.0f, %.0f, %.0f)\n", total * 1e-9, centre.x, centre.y, centre.z);

    // ---- files
    nurbs::writeStep(car, directory + "/benz.step");
    std::vector<Painted> painted;
    TriMesh everything;
    for (int i = 0; i < static_cast<int>(car.instances.size()); ++i) {
        const nurbs::Part& part = car.parts[static_cast<std::size_t>(car.instances[static_cast<std::size_t>(i)].part)];
        // The rounded edges of the rim have a span at every place the ball was
        // set down: one cell to the span is fine enough there.
        const int cells = part.name == "rim" ? 1 : draft ? 2 : 3;
        painted.push_back({car.placed(i).tessellate(cells, cells), part.colour});
        const TriMesh& mesh = painted.back().mesh;
        const std::uint32_t base = static_cast<std::uint32_t>(everything.vertices.size());
        everything.vertices.insert(everything.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) everything.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    writeStlBinary(everything, directory + "/benz.stl");
    writePng(picture(painted, 90.0, 0.0, 1600, 620), directory + "/benz_side.png");
    writePng(picture(painted, 38.0, 18.0, 1600, 900), directory + "/benz_front.png");
    writePng(picture(painted, 142.0, 22.0, 1600, 900), directory + "/benz_rear.png");
    std::printf("[%6.1f s] wrote %s/benz.step, benz.stl (%zu triangles), benz_side.png, benz_front.png, benz_rear.png\n",
                seconds(), directory.c_str(), everything.triangles.size());
    if (film.on) {
        makeFilm(directory, "benz", painted, "完成：27 种零件、34 个实例。外形按公开尺寸和照片造型，不是原厂数据");
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        bool draft = false;
        std::string directory = "out";
        for (int k = 1; k < argc; ++k) {
            if (std::string(argv[k]) == "--draft") {
                draft = true;
            } else if (std::string(argv[k]) == "--film") {
                film.on = true;
                film.centre = {2441.0, 0.0, 650.0};
                film.across = 5600.0;
            } else {
                directory = argv[k];
            }
        }
        return build(directory, draft);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "benz: %s\n", error.what());
        return 1;
    }
}

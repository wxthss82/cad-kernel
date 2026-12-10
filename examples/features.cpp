// A gallery of original parts made with the finishing features of the
// exact B-Rep kernel: fillets and chamfers, draft for moulding, and shells
// (hollowing out). Each part is built step by step, checked (a valid closed
// solid, its exact volume), and then all of them are set out on a floor in
// two staggered rows so that none hides another, and shown: a poster of
// close-ups, an overview, and a film going round the lot.
//
//   cad_features <out directory>
//
// Writes features.step (all parts, exact), features.stl, features_*.png
// and features_showcase.mp4 (when ffmpeg is on the path).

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
#include "showcase.hpp"

using namespace cad;
using namespace showcase;

namespace {

constexpr Vec3 kUp{0.0, 0.0, 1.0};

double radians(double degrees) { return degrees * kPi / 180.0; }

// One step of a part: done, or reported and left out (the part stays as it
// was before it).
brep::Body step(const char* part, const char* what, const brep::Body& before,
                const std::function<brep::Body(const brep::Body&)>& make) {
    try {
        brep::Body after = make(before);
        const brep::Report report = after.validate();
        if (!report.ok()) {
            std::printf("  %-18s %-34s INVALID (%s), left out\n", part, what, report.problems.front().c_str());
            return before;
        }
        std::printf("  %-18s %-34s %3zu faces, volume %10.1f mm3\n", part, what, after.faces.size(),
                    after.massProperties().volume);
        return after;
    } catch (const std::exception& e) {
        std::printf("  %-18s %-34s failed (%s), left out\n", part, what, e.what());
        return before;
    }
}

// Edges picked out by their kind and where they are.
std::vector<int> circlesAt(const brep::Body& body, double radius, double z) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - radius) < 1e-6 &&
            std::abs(edge.frame.origin.z - z) < 1e-6) {
            found.push_back(e);
        }
    }
    return found;
}
std::vector<int> uprightLines(const brep::Body& body) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 d = body.vertices[static_cast<std::size_t>(edge.end)] - body.vertices[static_cast<std::size_t>(edge.start)];
        if (std::abs(d.z) > 0.999 * d.length()) found.push_back(e);
    }
    return found;
}
std::vector<int> linesAt(const brep::Body& body, double z) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 a = body.vertices[static_cast<std::size_t>(edge.start)];
        const Vec3 b = body.vertices[static_cast<std::size_t>(edge.end)];
        if (std::abs(a.z - z) < 1e-6 && std::abs(b.z - z) < 1e-6) found.push_back(e);
    }
    return found;
}
std::vector<int> join(std::vector<int> a, const std::vector<int>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

struct Showpiece {
    std::string name, title;
    brep::Body body;
    Vec3 colour;
};

// ---- the parts

// A moulded tray: rounded corners, walls drafted 5 degrees to leave the
// mould, hollowed out from the top to a 3 mm wall, a chamfered foot.
brep::Body tray() {
    const char* n = "tray";
    brep::Body b = brep::makeBox({150.0, 100.0, 40.0}, {0.0, 0.0, 20.0});
    b = step(n, "round the upright corners R18", b, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 18.0); });
    b = step(n, "draft the walls 5 deg", b, [](const brep::Body& x) {
        return brep::draft(x, brep::facesAlong(x, kUp), -kUp, {0.0, 0.0, 0.0}, radians(5.0));
    });
    b = step(n, "hollow out from the top, wall 3", b,
             [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 3.0); });
    return b;
}

// A bearing housing: a flange and a hub, a bore and six bolt holes, the
// hub rounded into the flange, every rim chamfered.
brep::Body bearingHousing() {
    const char* n = "bearing housing";
    brep::Body b = brep::makeCylinder(58.0, 14.0) | brep::makeCylinder(30.0, 46.0);
    std::printf("  %-18s %-34s %3zu faces\n", n, "flange and hub", b.faces.size());
    b = step(n, "fillet hub into flange R8", b, [](const brep::Body& x) { return brep::fillet(x, circlesAt(x, 30.0, 14.0), 8.0); });
    b = step(n, "bore and 6 bolt holes", b, [](const brep::Body& x) {
        brep::Body y = x - brep::makeCylinder(18.0, 60.0).translated({0.0, 0.0, -5.0});
        for (int k = 0; k < 6; ++k) {
            y = y - brep::makeCylinder(5.5, 30.0).translated({47.0, 0.0, -5.0}).rotated(kUp, radians(60.0 * k + 30.0));
        }
        return y;
    });
    b = step(n, "chamfer the outer rims 2", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 58.0, 0.0), circlesAt(x, 58.0, 14.0)), circlesAt(x, 30.0, 46.0)), 2.0);
    });
    b = step(n, "chamfer the bore 2.5", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, 18.0, 0.0), circlesAt(x, 18.0, 46.0)), 2.5);
    });
    b = step(n, "chamfer the bolt holes 1", b, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 5.5, 14.0), 1.0); });
    return b;
}

// A heavy nut: a hexagonal prism, a bore, chamfers all round.
brep::Body nut() {
    const char* n = "hex nut";
    std::vector<Vec2> hexagon;
    for (int k = 0; k < 6; ++k) hexagon.push_back({42.0 * std::cos(radians(60.0 * k)), 42.0 * std::sin(radians(60.0 * k))});
    brep::Body b = brep::extrude(hexagon, 34.0) - brep::makeCylinder(20.0, 50.0).translated({0.0, 0.0, -8.0});
    std::printf("  %-18s %-34s %3zu faces\n", n, "hexagon less a bore", b.faces.size());
    b = step(n, "chamfer the hexagon edges 3", b,
             [](const brep::Body& x) { return brep::chamfer(x, join(linesAt(x, 0.0), linesAt(x, 34.0)), 3.0); });
    b = step(n, "chamfer the bore 3", b,
             [](const brep::Body& x) { return brep::chamfer(x, join(circlesAt(x, 20.0, 0.0), circlesAt(x, 20.0, 34.0)), 3.0); });
    return b;
}

// A stepped shaft: shoulders rounded where they meet the smaller diameter,
// their outer rims and the ends chamfered.
brep::Body shaft() {
    const char* n = "stepped shaft";
    brep::Body b = brep::revolve(
        {{0.0, 0.0}, {24.0, 0.0}, {24.0, 34.0}, {17.0, 34.0}, {17.0, 104.0}, {11.0, 104.0}, {11.0, 140.0}, {0.0, 140.0}});
    b = step(n, "fillet the shoulders R3 / R2", b, [](const brep::Body& x) {
        const brep::Body y = brep::fillet(x, circlesAt(x, 17.0, 34.0), 3.0);
        return brep::fillet(y, circlesAt(y, 11.0, 104.0), 2.0);
    });
    b = step(n, "chamfer the ends and steps 1.5", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 24.0, 0.0), circlesAt(x, 24.0, 34.0)), join(circlesAt(x, 17.0, 104.0), circlesAt(x, 11.0, 140.0))), 1.5);
    });
    return b;
}

// A soft block: every edge and corner rounded, then a through bore with
// chamfered rims.
brep::Body softBlock() {
    const char* n = "rounded block";
    brep::Body b = brep::makeBox({110.0, 70.0, 44.0}, {0.0, 0.0, 22.0});
    b = step(n, "fillet every edge R9", b, [](const brep::Body& x) { return brep::fillet(x, brep::sharpEdges(x), 9.0); });
    b = step(n, "two bores", b, [](const brep::Body& x) {
        const brep::Body hole = brep::makeCylinder(11.0, 70.0).translated({0.0, 0.0, -10.0});
        return x - hole.translated({-27.0, 0.0, 0.0}) - hole.translated({27.0, 0.0, 0.0});
    });
    b = step(n, "chamfer the bores 2", b,
             [](const brep::Body& x) { return brep::chamfer(x, join(circlesAt(x, 11.0, 0.0), circlesAt(x, 11.0, 44.0)), 2.0); });
    return b;
}

// A cup: a cylinder whose wall is drafted 6 degrees outwards, its foot
// chamfered, hollowed out from the top.
brep::Body cup() {
    const char* n = "drafted cup";
    brep::Body b = brep::makeCylinder(36.0, 90.0);
    b = step(n, "draft the wall 6 deg", b, [](const brep::Body& x) {
        return brep::draft(x, brep::facesAlong(x, kUp), -kUp, {0.0, 0.0, 0.0}, radians(6.0));
    });
    b = step(n, "chamfer the foot 4", b, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 36.0, 0.0), 4.0); });
    b = step(n, "hollow out from the top, wall 2.5", b,
             [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 2.5); });
    return b;
}

// A hopper: lofted from a wide rectangle down to a small square, hollowed
// out from the top.
brep::Body hopper() {
    const char* n = "hopper";
    brep::Body b = brep::loft({brep::Section::polygon({{-18.0, -18.0}, {18.0, -18.0}, {18.0, 18.0}, {-18.0, 18.0}}, 0.0),
                               brep::Section::polygon({{-66.0, -48.0}, {66.0, -48.0}, {66.0, 48.0}, {-66.0, 48.0}}, 100.0)});
    std::printf("  %-18s %-34s %3zu faces\n", n, "loft: square to rectangle", b.faces.size());
    b = step(n, "hollow out through both ends, wall 2", b, [](const brep::Body& x) {
        return brep::shell(x, join(brep::facesNamed(x, "start"), brep::facesNamed(x, "end")), 2.0);
    });
    return b;
}

// A pipe run: a rod swept along bends in two planes, hollowed out through
// both ends.
brep::Body pipe() {
    const char* n = "pipe run";
    const brep::Path run = brep::Path({0.0, 0.0, 0.0}, kUp)
                               .line(40.0)
                               .arc(35.0, radians(90.0), {1.0, 0.0, 0.0})
                               .line(40.0)
                               .arc(30.0, radians(90.0), {0.0, 0.0, 1.0})
                               .line(30.0);
    brep::Body b = brep::sweepCircle(18.0, run);
    std::printf("  %-18s %-34s %3zu faces\n", n, "rod swept along two bends", b.faces.size());
    b = step(n, "hollow out through both ends, wall 2", b, [](const brep::Body& x) {
        return brep::shell(x, join(brep::facesNamed(x, "start"), brep::facesNamed(x, "end")), 2.0);
    });
    return b;
}

// A knob: a twelve-tooth cog, every edge of its teeth chamfered top and
// bottom, a bore with chamfered rims, a raised hub.
brep::Body knob() {
    const char* n = "cog knob";
    std::vector<Vec2> cog;
    for (int k = 0; k < 12; ++k) {
        const double a = radians(30.0 * k);
        for (const auto& [r, da] : {std::pair{46.0, -9.0}, {58.0, -5.0}, {58.0, 5.0}, {46.0, 9.0}}) {
            cog.push_back({r * std::cos(a + radians(da)), r * std::sin(a + radians(da))});
        }
    }
    brep::Body b = brep::extrude(cog, 26.0);
    std::printf("  %-18s %-34s %3zu faces\n", n, "twelve-tooth cog", b.faces.size());
    b = step(n, "chamfer every tooth edge 2.5", b,
             [](const brep::Body& x) { return brep::chamfer(x, join(linesAt(x, 0.0), linesAt(x, 26.0)), 2.5); });
    b = step(n, "raised hub", b, [](const brep::Body& x) { return x | brep::makeCylinder(26.0, 40.0); });
    b = step(n, "fillet the hub into the cog R5", b, [](const brep::Body& x) { return brep::fillet(x, circlesAt(x, 26.0, 26.0), 5.0); });
    b = step(n, "bore", b, [](const brep::Body& x) { return x - brep::makeCylinder(12.0, 60.0).translated({0.0, 0.0, -10.0}); });
    b = step(n, "chamfer hub and bore rims 2", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 26.0, 40.0), circlesAt(x, 12.0, 40.0)), circlesAt(x, 12.0, 0.0)), 2.0);
    });
    return b;
}

// A motor bracket: an L of plate, the inside corner rounded, the outer
// corners rounded, holes through both legs with chamfered rims.
brep::Body bracket() {
    const char* n = "motor bracket";
    // The L in the xz plane, extruded along y: drawn in xy and turned up.
    brep::Body b = brep::extrude({{0.0, 0.0}, {120.0, 0.0}, {120.0, 12.0}, {12.0, 12.0}, {12.0, 100.0}, {0.0, 100.0}}, 90.0)
                       .rotated({1.0, 0.0, 0.0}, radians(90.0))
                       .translated({0.0, 45.0, 0.0});
    std::printf("  %-18s %-34s %3zu faces\n", n, "L of 12 mm plate", b.faces.size());
    // The edges along y: the inside corner and the outer ends.
    const auto alongY = [](const brep::Body& x, double px, double pz) {
        std::vector<int> found;
        for (const int e : brep::sharpEdges(x)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            if (edge.type != brep::CurveType::Line) continue;
            const Vec3 a = x.vertices[static_cast<std::size_t>(edge.start)];
            const Vec3 c = x.vertices[static_cast<std::size_t>(edge.end)];
            if (std::abs(a.x - px) < 1e-6 && std::abs(c.x - px) < 1e-6 && std::abs(a.z - pz) < 1e-6 && std::abs(c.z - pz) < 1e-6) {
                found.push_back(e);
            }
        }
        return found;
    };
    b = step(n, "round the inside corner R10", b, [&](const brep::Body& x) { return brep::fillet(x, alongY(x, 12.0, 12.0), 10.0); });
    b = step(n, "round the outer corners R6", b, [&](const brep::Body& x) {
        return brep::fillet(x, join(join(alongY(x, 120.0, 12.0), alongY(x, 0.0, 100.0)), join(alongY(x, 12.0, 100.0), alongY(x, 0.0, 0.0))), 6.0);
    });
    b = step(n, "holes in both legs", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double py : {-25.0, 25.0}) {
            y = y - brep::makeCylinder(6.0, 40.0).translated({85.0, py, -10.0});
            y = y - brep::makeCylinder(6.0, 40.0).rotated({0.0, 1.0, 0.0}, radians(90.0)).translated({-10.0, py, 65.0});
        }
        y = y - brep::makeCylinder(16.0, 40.0).translated({55.0, 0.0, -10.0});
        return y;
    });
    b = step(n, "chamfer the hole rims 1.5", b, [](const brep::Body& x) {
        std::vector<int> rims;
        for (const int e : brep::sharpEdges(x)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            if (edge.type == brep::CurveType::Circle && edge.start == edge.end) rims.push_back(e);
        }
        return brep::chamfer(x, rims, 1.5);
    });
    return b;
}

TriMesh meshOf(const brep::Body& body) { return body.tessellate(120).triangulate(); }

std::pair<Vec3, Vec3> boundsOf(const TriMesh& mesh) {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (const Vec3& p : mesh.vertices) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    return {low, high};
}

// Pictures side by side in rows.
Image sheet(const std::vector<Image>& tiles, int perRow) {
    const int w = tiles.front().width, h = tiles.front().height;
    const int rows = (static_cast<int>(tiles.size()) + perRow - 1) / perRow;
    Image out;
    out.width = w * perRow;
    out.height = h * rows;
    out.rgb.assign(static_cast<std::size_t>(out.width) * out.height * 3, 255);
    for (std::size_t k = 0; k < tiles.size(); ++k) {
        const int ox = static_cast<int>(k % perRow) * w, oy = static_cast<int>(k / perRow) * h;
        for (int y = 0; y < h; ++y) {
            std::copy_n(tiles[k].rgb.begin() + static_cast<std::ptrdiff_t>(y) * w * 3, w * 3,
                        out.rgb.begin() + (static_cast<std::ptrdiff_t>(oy + y) * out.width + ox) * 3);
        }
    }
    return out;
}

// ---- harder parts: many features one after another, as real parts have

// A die-cast heat sink: fifteen fins on a base, every wall drafted 1 degree
// to leave the die, the fins rounded into the base, their tips chamfered,
// counterbored holes for the screws at the corners.
brep::Body heatSink() {
    const char* n = "heat sink";
    brep::Body b = brep::makeBox({200.0, 110.0, 10.0}, {0.0, 0.0, 5.0});
    for (int k = 0; k < 15; ++k) {
        b = b | brep::makeBox({4.5, 96.0, 56.0}, {(k - 7) * 10.0, 0.0, 38.0});
    }
    std::printf("  %-18s %-34s %3zu faces\n", n, "base and 15 fins", b.faces.size());
    b = step(n, "draft the fin walls 1 deg", b, [](const brep::Body& x) {
        return brep::draft(x, join(brep::facesFacing(x, {1.0, 0.0, 0.0}), brep::facesFacing(x, {-1.0, 0.0, 0.0})), kUp,
                           {0.0, 0.0, 10.0}, radians(1.0));
    });
    b = step(n, "round the fin roots R1.5", b, [](const brep::Body& x) {
        std::vector<int> roots;
        for (const int e : linesAt(x, 10.0)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            const Vec3 d = x.vertices[static_cast<std::size_t>(edge.end)] - x.vertices[static_cast<std::size_t>(edge.start)];
            if (std::abs(d.y) > 0.9 * d.length() && std::abs(d.length() - 96.0) < 5.0) roots.push_back(e);
        }
        return brep::fillet(x, roots, 1.5);
    });
    b = step(n, "chamfer the fin tips 0.8", b, [](const brep::Body& x) {
        std::vector<int> tips;
        for (const int e : linesAt(x, 66.0)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            const Vec3 d = x.vertices[static_cast<std::size_t>(edge.end)] - x.vertices[static_cast<std::size_t>(edge.start)];
            if (std::abs(d.y) > 0.9 * d.length()) tips.push_back(e);
        }
        return brep::chamfer(x, tips, 0.8);
    });
    b = step(n, "counterbored screw holes", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double px : {-90.0, 90.0}) {
            for (const double py : {-42.0, 42.0}) {
                y = y - brep::makeCylinder(3.4, 30.0).translated({px, py, -10.0});
                y = y - brep::makeCylinder(6.0, 10.0).translated({px, py, 6.0});
            }
        }
        return y;
    });
    b = step(n, "chamfer the counterbores 0.6", b, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 6.0, 10.0), 0.6); });
    b = step(n, "chamfer the base edges 1.5", b, [](const brep::Body& x) { return brep::chamfer(x, linesAt(x, 0.0), 1.5); });
    return b;
}

// An injection-moulded enclosure: a rounded box drafted 1.5 degrees,
// hollowed out to 2.5 mm walls, then the inside of a real moulding: a cross
// of ribs, four screw bosses with blind holes, vent slots in the long wall.
brep::Body enclosure() {
    const char* n = "enclosure";
    brep::Body b = brep::makeBox({160.0, 110.0, 50.0}, {0.0, 0.0, 25.0});
    b = step(n, "round the upright corners R14", b, [](const brep::Body& x) { return brep::fillet(x, uprightLines(x), 14.0); });
    b = step(n, "draft the walls 1.5 deg", b, [](const brep::Body& x) {
        return brep::draft(x, brep::facesAlong(x, kUp), -kUp, {0.0, 0.0, 0.0}, radians(1.5));
    });
    b = step(n, "hollow out from the top, wall 2.5", b,
             [](const brep::Body& x) { return brep::shell(x, brep::facesFacing(x, kUp), 2.5); });
    b = step(n, "ribs across the floor", b, [](const brep::Body& x) {
        return x | brep::makeBox({150.0, 2.0, 20.0}, {0.0, 0.0, 12.0}) | brep::makeBox({2.0, 100.0, 20.0}, {0.0, 0.0, 12.0});
    });
    b = step(n, "four screw bosses", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double px : {-58.0, 58.0}) {
            for (const double py : {-34.0, 34.0}) y = y | brep::makeCylinder(6.0, 40.0).translated({px, py, 1.0});
        }
        return y;
    });
    b = step(n, "blind holes in the bosses", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (const double px : {-58.0, 58.0}) {
            for (const double py : {-34.0, 34.0}) y = y - brep::makeCylinder(2.2, 40.0).translated({px, py, 12.0});
        }
        return y;
    });
    b = step(n, "chamfer the bosses 0.8", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, 6.0, 41.0), circlesAt(x, 2.2, 41.0)), 0.8);
    });
    b = step(n, "seven vent slots", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = -3; k <= 3; ++k) y = y - brep::makeBox({5.0, 20.0, 24.0}, {k * 12.0, -55.0, 28.0});
        return y;
    });
    return b;
}

// A spur gear: 24 involute teeth of module 4, a web pocketed on both sides
// down to 8 mm, six lightening holes, a keyed bore, the pocket floors
// rounded, every tooth edge chamfered.
brep::Body gear() {
    const char* n = "spur gear";
    const int z = 24;
    const double m = 4.0, rp = 0.5 * m * z, ra = rp + m, rf = rp - 1.25 * m, rb = rp * std::cos(radians(20.0));
    const auto inv = [](double a) { return std::tan(a) - a; };
    const double half = kPi / (2.0 * z) + inv(radians(20.0));  // half a tooth, in angle, at the base circle
    std::vector<Vec2> outline;
    for (int k = 0; k < z; ++k) {
        const double c = 2.0 * kPi * k / z;
        std::vector<std::pair<double, double>> flank;  // radius, half angle
        flank.push_back({rf, half});
        for (int i = 0; i <= 8; ++i) {
            const double r = rb + (ra - rb) * i / 8.0;
            flank.push_back({r, half - inv(std::acos(rb / r))});
        }
        for (const auto& [r, h] : flank) outline.push_back({r * std::cos(c - h), r * std::sin(c - h)});
        for (auto f = flank.rbegin(); f != flank.rend(); ++f) outline.push_back({f->first * std::cos(c + f->second), f->first * std::sin(c + f->second)});
    }
    brep::Body b = brep::extrude(outline, 24.0);
    std::printf("  %-18s %-34s %3zu faces\n", n, "24 involute teeth", b.faces.size());
    b = step(n, "chamfer every tooth edge 0.8", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(linesAt(x, 0.0), linesAt(x, 24.0)), 0.8);
    });
    b = step(n, "pocket the web from both sides", b, [](const brep::Body& x) {
        const brep::Body ring = brep::makeCylinder(36.0, 8.0) - brep::makeCylinder(19.0, 20.0).translated({0.0, 0.0, -5.0});
        return x - ring.translated({0.0, 0.0, 16.0}) - ring;
    });
    b = step(n, "round the pocket floors R3", b, [](const brep::Body& x) {
        return brep::fillet(x, join(join(circlesAt(x, 36.0, 16.0), circlesAt(x, 19.0, 16.0)), join(circlesAt(x, 36.0, 8.0), circlesAt(x, 19.0, 8.0))), 3.0);
    });
    b = step(n, "six lightening holes", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 6; ++k) y = y - brep::makeCylinder(5.0, 40.0).translated({27.5, 0.0, -10.0}).rotated(kUp, radians(60.0 * k));
        return y;
    });
    b = step(n, "keyed bore", b, [](const brep::Body& x) {
        return x - brep::makeCylinder(10.0, 40.0).translated({0.0, 0.0, -10.0}) - brep::makeBox({6.0, 8.0, 40.0}, {0.0, 11.0, 12.0});
    });
    b = step(n, "chamfer the hub and holes 1", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, 5.0, 8.0), circlesAt(x, 5.0, 16.0)), 0.4);
    });
    return b;
}

// A centrifugal impeller: a back plate and a hub, twelve swept-back blades
// of curved section, a keyed bore, chamfered rims.
brep::Body impeller() {
    const char* n = "impeller";
    brep::Body b = brep::makeCylinder(80.0, 6.0) | brep::makeCylinder(20.0, 46.0);
    std::printf("  %-18s %-34s %3zu faces\n", n, "back plate and hub", b.faces.size());
    b = step(n, "chamfer the plate and hub 1.5", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(join(circlesAt(x, 80.0, 0.0), circlesAt(x, 80.0, 6.0)), circlesAt(x, 20.0, 46.0)), 1.5);
    });
    b = step(n, "twelve swept-back blades", b, [](const brep::Body& x) {
        // A blade: its centre line bends back as it goes out; 3 mm thick.
        std::vector<Vec2> side, other;
        for (int i = 0; i <= 30; ++i) {
            const double r = 17.0 + (74.0 - 17.0) * i / 30.0;
            const double a = -0.9 * (r - 17.0) / 57.0 * (r - 17.0) / 57.0;
            const Vec2 p{r * std::cos(a), r * std::sin(a)};
            const double da = -1.8 * (r - 17.0) / (57.0 * 57.0);  // d angle / d r
            const Vec2 along{std::cos(a) - r * std::sin(a) * da, std::sin(a) + r * std::cos(a) * da};
            const double l = std::hypot(along.x, along.y);
            const Vec2 normal{-along.y / l, along.x / l};
            side.push_back({p.x + 1.5 * normal.x, p.y + 1.5 * normal.y});
            other.push_back({p.x - 1.5 * normal.x, p.y - 1.5 * normal.y});
        }
        std::vector<Vec2> outline(other.begin(), other.end());
        outline.insert(outline.end(), side.rbegin(), side.rend());
        const brep::Body blade = brep::extrude(outline, 32.0).translated({0.0, 0.0, 5.0});
        brep::Body y = x;
        for (int k = 0; k < 12; ++k) y = y | blade.rotated(kUp, radians(30.0 * k));
        return y;
    });
    b = step(n, "chamfer the blade tips 0.6", b, [](const brep::Body& x) {
        std::vector<int> tips;
        for (const int e : linesAt(x, 37.0)) {
            const brep::Edge& edge = x.edges[static_cast<std::size_t>(e)];
            const Vec3 a = x.vertices[static_cast<std::size_t>(edge.start)], c = x.vertices[static_cast<std::size_t>(edge.end)];
            if (std::hypot(a.x, a.y) > 23.0 && std::hypot(c.x, c.y) > 23.0) tips.push_back(e);
        }
        return brep::chamfer(x, tips, 0.6);
    });
    b = step(n, "keyed bore", b, [](const brep::Body& x) {
        return x - brep::makeCylinder(9.0, 60.0).translated({0.0, 0.0, -5.0}) - brep::makeBox({5.0, 6.0, 60.0}, {0.0, 9.5, 20.0});
    });
    return b;
}

// A flywheel: rim, web and hub turned in one piece, the web rounded into
// rim and hub, eight lightening holes, every rim chamfered.
brep::Body flywheel() {
    const char* n = "flywheel";
    brep::Body b = brep::revolve({{14.0, 0.0}, {28.0, 0.0}, {28.0, 16.0}, {72.0, 16.0}, {72.0, 0.0}, {92.0, 0.0}, {92.0, 42.0},
                                  {72.0, 42.0}, {72.0, 26.0}, {28.0, 26.0}, {28.0, 42.0}, {14.0, 42.0}});
    std::printf("  %-18s %-34s %3zu faces\n", n, "rim, web and hub", b.faces.size());
    b = step(n, "round the web into rim and hub R5", b, [](const brep::Body& x) {
        return brep::fillet(x, join(join(circlesAt(x, 72.0, 16.0), circlesAt(x, 72.0, 26.0)), join(circlesAt(x, 28.0, 16.0), circlesAt(x, 28.0, 26.0))), 5.0);
    });
    b = step(n, "eight lightening holes", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 8; ++k) y = y - brep::makeCylinder(10.0, 60.0).translated({50.0, 0.0, -10.0}).rotated(kUp, radians(45.0 * k));
        return y;
    });
    b = step(n, "chamfer every rim 1.5", b, [](const brep::Body& x) {
        std::vector<int> rims;
        for (const double r : {92.0, 72.0, 28.0, 14.0}) {
            for (const double h : {0.0, 42.0}) rims = join(rims, circlesAt(x, r, h));
        }
        return brep::chamfer(x, rims, 1.5);
    });
    b = step(n, "chamfer the holes 1", b, [](const brep::Body& x) {
        return brep::chamfer(x, join(circlesAt(x, 10.0, 16.0), circlesAt(x, 10.0, 26.0)), 1.0);
    });
    return b;
}

// A castle nut: a hexagon with a round crown, six slots for a split pin,
// chamfered all round.
brep::Body castleNut() {
    const char* n = "castle nut";
    std::vector<Vec2> hexagon;
    for (int k = 0; k < 6; ++k) hexagon.push_back({36.0 * std::cos(radians(60.0 * k + 30.0)), 36.0 * std::sin(radians(60.0 * k + 30.0))});
    brep::Body b = brep::extrude(hexagon, 24.0) | brep::makeCylinder(28.0, 40.0);
    std::printf("  %-18s %-34s %3zu faces\n", n, "hexagon and crown", b.faces.size());
    b = step(n, "chamfer the hexagon 2.5", b, [](const brep::Body& x) { return brep::chamfer(x, linesAt(x, 0.0), 2.5); });
    b = step(n, "bore", b, [](const brep::Body& x) { return x - brep::makeCylinder(16.0, 60.0).translated({0.0, 0.0, -10.0}); });
    b = step(n, "chamfer the bore 2", b, [](const brep::Body& x) { return brep::chamfer(x, circlesAt(x, 16.0, 0.0), 2.0); });
    b = step(n, "six slots for the pin", b, [](const brep::Body& x) {
        brep::Body y = x;
        for (int k = 0; k < 3; ++k) y = y - brep::makeBox({80.0, 8.0, 12.0}, {0.0, 0.0, 40.0}).rotated(kUp, radians(60.0 * k));
        return y;
    });
    return b;
}


struct Gallery {
    std::string name;
    std::vector<std::pair<std::string, std::function<brep::Body()>>> makers;
    std::vector<Vec3> colours;
    std::vector<int> front, back;  // which go in the front row and which in the back
    std::vector<double> turn;      // each part turned about the vertical, degrees
    double pitch = 240.0, depth = 270.0;
};

// The parts made, set out in two staggered rows (each in a gap of the other
// row, so that from the front none hides another) and shown.
void show(const std::string& directory, const Gallery& g, const std::string& only) {
    std::vector<brep::Body> bodies(g.makers.size());
    std::vector<std::size_t> made;
    for (std::size_t i = 0; i < g.makers.size(); ++i) {
        if (!only.empty() && g.makers[i].first != only) continue;
        bodies[i] = g.makers[i].second();
        bodies[i].name = g.makers[i].first;
        made.push_back(i);
    }
    if (made.empty()) return;

    // Close-ups, each part on its own, on one sheet.
    std::vector<Image> tiles;
    for (const std::size_t i : made) {
        Image tile = picture({{meshOf(bodies[i]), g.colours[i]}}, 35.0, 38.0, 900, 700);
        writePng(tile, directory + "/" + g.name + "_" + g.makers[i].first + ".png");
        tiles.push_back(std::move(tile));
    }
    if (!only.empty()) return;
    writePng(sheet(tiles, static_cast<int>((tiles.size() + 1) / 2)), directory + "/" + g.name + "_sheet.png");

    std::vector<brep::Body> placed(bodies.size());
    const auto put = [&](int which, double x, double y) {
        const brep::Body body = bodies[static_cast<std::size_t>(which)].rotated(kUp, g.turn[static_cast<std::size_t>(which)] * kPi / 180.0);
        const auto box = boundsOf(meshOf(body));
        const Vec3 centre = (box.first + box.second) * 0.5;
        placed[static_cast<std::size_t>(which)] = body.translated({x - centre.x, y - centre.y, -box.first.z});
    };
    const double half = 0.5 * (static_cast<double>(std::max(g.front.size(), g.back.size())) - 1.0);
    for (std::size_t k = 0; k < g.front.size(); ++k) put(g.front[k], (static_cast<double>(k) - half - 0.25) * g.pitch, -0.45 * g.depth);
    for (std::size_t k = 0; k < g.back.size(); ++k) put(g.back[k], (static_cast<double>(k) - half + 0.25) * g.pitch, 0.55 * g.depth);

    std::vector<Painted> painted;
    TriMesh all;
    for (std::size_t i = 0; i < placed.size(); ++i) {
        const TriMesh mesh = meshOf(placed[i]);
        const auto base = static_cast<std::uint32_t>(all.vertices.size());
        all.vertices.insert(all.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        painted.push_back({mesh, g.colours[i]});
        placed[i].name = g.makers[i].first;
    }
    brep::writeStep(placed, directory + "/" + g.name + ".step");
    writeStlBinary(all, directory + "/" + g.name + ".stl");

    const auto box = boundsOf(all);
    const Vec3 middle = (box.first + box.second) * 0.5;
    const double across = 1.1 * (box.second.x - box.first.x);
    const Shadow shadow = castShadow(painted, 0.0);
    writePng(picture(painted, -90.0, 36.0, 2400, 1350, &middle, across, &shadow), directory + "/" + g.name + "_overview.png");
    writePng(picture(painted, -90.0, 62.0, 2400, 1350, &middle, across, &shadow), directory + "/" + g.name + "_above.png");
    std::printf("[%6.1f s] wrote %s: step, stl, pictures\n", seconds(), g.name.c_str());
    if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
        film.centre = middle;
        film.across = across;
        makeShowcase(directory, g.name, painted, 0.0, 20.0);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <out directory> [--only <part>]\n", argv[0]);
        return 2;
    }
    const std::string directory = argv[1];
    const std::string only = argc > 3 && std::string(argv[2]) == "--only" ? argv[3] : "";
    try {
        Gallery basic;
        basic.name = "features";
        basic.makers = {{"tray", tray},   {"bearing_housing", bearingHousing}, {"nut", nut},     {"shaft", shaft},
                        {"block", softBlock}, {"cup", cup},                   {"hopper", hopper}, {"pipe", pipe},
                        {"knob", knob},   {"bracket", bracket}};
        basic.colours = {{0.93, 0.47, 0.12}, {0.20, 0.42, 0.82}, {0.82, 0.66, 0.28}, {0.72, 0.74, 0.78}, {0.80, 0.16, 0.18},
                         {0.10, 0.62, 0.60}, {0.32, 0.34, 0.38}, {0.34, 0.66, 0.30}, {0.55, 0.30, 0.75}, {0.24, 0.26, 0.30}};
        basic.front = {4, 8, 0, 2, 5};
        basic.back = {3, 1, 9, 7, 6};
        basic.turn = {-15.0, 0.0, 15.0, 0.0, 20.0, 0.0, 15.0, 25.0, 0.0, -40.0};
        show(directory, basic, only);

        Gallery hard;
        hard.name = "masterpieces";
        hard.makers = {{"heat_sink", heatSink}, {"enclosure", enclosure}, {"gear", gear},
                       {"impeller", impeller},  {"flywheel", flywheel},   {"castle_nut", castleNut}};
        hard.colours = {{0.78, 0.80, 0.84}, {0.16, 0.17, 0.20}, {0.80, 0.62, 0.25}, {0.20, 0.45, 0.85}, {0.70, 0.12, 0.14}, {0.85, 0.70, 0.30}};
        hard.front = {5, 2, 4};
        hard.back = {0, 3, 1};
        hard.turn = {-20.0, 25.0, 0.0, 0.0, 0.0, 15.0};
        hard.pitch = 300.0;
        hard.depth = 300.0;
        show(directory, hard, only);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

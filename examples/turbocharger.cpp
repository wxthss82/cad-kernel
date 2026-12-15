// A turbocharger, a quarter of it cut away: the compressor wheel in its
// housing on top, the bearing housing with the shaft and its bearings in
// the middle, the turbine wheel in its housing below. Small, but nearly all
// curves: twisted blades with fillets at their roots, scrolls whose section
// grows round the wheel and runs out into a pipe, flanges and bosses.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <exception>
#include <future>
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

const Vec3 kZ{0, 0, 1};
const double kTolerance = 0.005;  // mm: points this close are one when sewing
const int kRound = 8;             // points round each end of a blade section

double radiansOf(double degrees) { return degrees * kPi / 180.0; }
double smoothstep(double t) {
    t = std::clamp(t, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// ---- profiles turned about the z axis, given as (r, z)

struct RZ {
    double r, z;
};

// A body of revolution from pieces of profile, each its own face: a piece
// is a run of (r, z) points, a straight line when it has two and a cubic
// through them otherwise. The pieces make a closed loop (or one from the
// axis back to it).
nurbs::Shell turnedPieces(const std::vector<std::vector<RZ>>& pieces, double turn = 0.37, double tolerance = kTolerance) {
    std::vector<nurbs::TrimmedSurface> faces;
    for (const std::vector<RZ>& piece : pieces) {
        std::vector<Vec3> points;
        for (const RZ& p : piece) points.push_back({p.r, 0.0, p.z});
        const Curve c = points.size() == 2 ? nurbs::line(points[0], points[1]) : nurbs::interpolate(points, 3);
        faces.push_back(nurbs::trimmed(nurbs::revolve(c, {0, 0, 0}, kZ)));
    }
    return nurbs::sew(faces, tolerance).rotated({0, 0, 0}, kZ, turn);
}

// A round bar: a circle of `radius` about `start`, pushed `length` along `along`.
nurbs::Shell rod(const Vec3& start, const Vec3& along, double radius, double length) {
    const Vec3 d = along.normalized();
    const Vec3 u = cross(d, std::abs(d.z) < 0.9 ? kZ : Vec3{1, 0, 0}).normalized();
    const Vec3 v = cross(d, u);
    return nurbs::prism(nurbs::arc(start, u * radius, v * radius, 0.37, 0.37 + 2.0 * kPi), d * length);
}

// A plate with rounded corners, square to `along`: `half` each way along u
// and w from `start`, `length` thick.
nurbs::Shell plate(const Vec3& start, const Vec3& u, const Vec3& w, double halfU, double halfW, double corner, const Vec3& along,
                   double length) {
    // The outline starts half way along its first side: let that be a side
    // along w, off the plane through `start` square to u, in which a cut
    // would run along the seam.
    const std::vector<Vec3> corners{start + u * halfU - w * halfW, start + u * halfU + w * halfW, start - u * halfU + w * halfW,
                                    start - u * halfU - w * halfW};
    return nurbs::prism(rounded(corners, corner), along.normalized() * length);
}

nurbs::Shell checked(const char* what, const nurbs::Shell& shell) {
    say(what, shell);
    if (!shell.closed()) {
        showGaps(what, shell);
        throw std::runtime_error(std::string(what) + " did not close");
    }
    return shell;
}

// The shell set down with its own z along `axis` and its origin at `at`,
// turned first about its own z by `turn`.
nurbs::Shell placed(const nurbs::Shell& s, const Vec3& at, const Vec3& axis, double turn = 0.0) {
    const Vec3 w = axis.normalized();
    const Vec3 u = cross(std::abs(w.z) < 0.9 ? kZ : Vec3{1, 0, 0}, w).normalized();
    const Vec3 v = cross(w, u);
    Mat4 m;
    const Vec3 columns[4] = {u, v, w, at};
    for (int c = 0; c < 4; ++c) {
        m.at(0, c) = columns[c].x;
        m.at(1, c) = columns[c].y;
        m.at(2, c) = columns[c].z;
    }
    return s.rotated({0, 0, 0}, kZ, turn).transformed(m);
}

// ---- blades and vanes: sections round a camber line, lofted

// A closed loop round a camber line (points `c`, the way across `side`,
// half the thickness `half`): the offsets either side, joined by round
// ends. It starts where the trailing round meets the pressure side; the
// corners (pressure side, leading round, suction side, trailing round) are
// at indices 0, along, along + kRound and 2 along + kRound.
std::vector<Vec3> loopRound(const std::vector<Vec3>& c, const std::vector<Vec3>& side, const std::vector<double>& half, int along) {
    const std::size_t dense = c.size() - 1;
    std::vector<double> at{0.0};
    for (std::size_t i = 1; i <= dense; ++i) at.push_back(at.back() + (c[i] - c[i - 1]).length());
    const double length = at.back();
    const auto sample = [&](double l, Vec3& point, Vec3& across, Vec3& tangent, double& h) {
        std::size_t i = 0;
        while (i + 2 <= dense && at[i + 1] < l) ++i;
        const double t = std::clamp((l - at[i]) / (at[i + 1] - at[i]), 0.0, 1.0);
        point = c[i] + (c[i + 1] - c[i]) * t;
        across = (side[i] * (1.0 - t) + side[i + 1] * t).normalized();
        tangent = (c[i + 1] - c[i]).normalized();
        h = half[i] * (1.0 - t) + half[i + 1] * t;
    };
    // Each round's radius is the half thickness where its centre is, so
    // that it meets the sides where they are, also where the thickness
    // changes along the camber.
    Vec3 p, a, tg;
    double h, rLead = 0.0, rTrail = 0.0;
    for (int k = 0; k < 8; ++k) {
        sample(rLead, p, a, tg, h);
        rLead = h;
        sample(length - rTrail, p, a, tg, h);
        rTrail = h;
    }
    std::vector<Vec3> out;
    for (int k = 0; k < along; ++k) {
        const double x = 0.5 * (1.0 + std::cos(kPi * k / along));
        sample(rLead + (length - rLead - rTrail) * x, p, a, tg, h);
        out.push_back(p - a * h);
    }
    sample(rLead, p, a, tg, h);
    for (int k = 0; k < kRound; ++k) {
        const double angle = kPi * k / kRound;
        out.push_back(p - a * (rLead * std::cos(angle)) - tg * (rLead * std::sin(angle)));
    }
    for (int k = 0; k < along; ++k) {
        const double x = 0.5 * (1.0 - std::cos(kPi * k / along));
        sample(rLead + (length - rLead - rTrail) * x, p, a, tg, h);
        out.push_back(p + a * h);
    }
    sample(length - rTrail, p, a, tg, h);
    for (int k = 0; k <= kRound; ++k) {
        const double angle = kPi * k / kRound;
        out.push_back(p + a * (rTrail * std::cos(angle)) + tg * (rTrail * std::sin(angle)));
    }
    out.back() = out.front();  // closed exactly, whatever is left of the radii's settling
    return out;
}

// A solid through such loops (one per row): the skin interpolated through
// them all, then cut into faces along the four corners and at the rows
// given, as a blade is drawn (root fillet, pressure and suction sides,
// leading and trailing rounds); each end closed by a Coons patch between
// the four pieces of its loop.
nurbs::Shell tubeThrough(const std::vector<std::vector<Vec3>>& grid, int along, const std::vector<int>& splitRows, double tolerance) {
    const Surface tube = nurbs::interpolate(grid, 3, 3);
    const Curve end = tube.isoU(tube.firstU());
    const auto vAt = [&](int k) { return end.closestParameter(grid.front()[static_cast<std::size_t>(k)]); };
    // The four corners, and each side cut again half way along (its fore
    // and aft halves).
    std::vector<double> vs{tube.firstV(), vAt(along / 2), vAt(along), vAt(along + kRound), vAt(along + kRound + along / 2),
                           vAt(2 * along + kRound), tube.lastV()};
    const Curve across = tube.isoV(tube.firstV());
    std::vector<double> us{tube.firstU()};
    for (const int r : splitRows) us.push_back(across.closestParameter(grid[static_cast<std::size_t>(r)].front()));
    us.push_back(tube.lastU());
    std::vector<nurbs::TrimmedSurface> faces;
    for (std::size_t i = 0; i + 1 < us.size(); ++i) {
        for (std::size_t j = 0; j + 1 < vs.size(); ++j) faces.push_back(nurbs::trimmed(tube.patch(us[i], us[i + 1], vs[j], vs[j + 1])));
    }
    for (const double u : {tube.firstU(), tube.lastU()}) {
        const Curve rim = tube.isoU(u);
        auto [pressure, rest] = rim.split(vs[2]);
        auto [lead, rest2] = rest.split(vs[3]);
        auto [suction, trail] = rest2.split(vs[5]);
        faces.push_back(nurbs::trimmed(nurbs::coons(pressure, suction, lead, trail)));
    }
    // Sewn as finely as what it goes on: sewing it again with that must
    // not find anything new to join.
    return nurbs::sew(faces, tolerance);
}

// ---- what the faces are

struct Kinds {
    int flat = 0, conic = 0, ruled = 0, free = 0;
    int total() const { return flat + conic + ruled + free; }
    Kinds& operator+=(const Kinds& o) {
        flat += o.flat, conic += o.conic, ruled += o.ruled, free += o.free;
        return *this;
    }
};

// Flat: all control points in a plane. Conic: rational (circles turned or
// pushed: cylinders, cones, tori, the turned profiles). Ruled: straight one
// way. Free: none of these, a free-form NURBS surface.
Kinds kindsOf(const nurbs::Shell& shell) {
    Kinds k;
    for (const nurbs::TrimmedSurface& face : shell.faces) {
        const Surface& s = face.surface;
        const Vec3 p0 = s.points.front();
        Vec3 p1 = p0;
        for (const Vec3& p : s.points) if ((p - p0).length() > (p1 - p0).length()) p1 = p;
        Vec3 n{0, 0, 0};
        for (const Vec3& p : s.points) {
            const Vec3 c = cross(p1 - p0, p - p0);
            if (c.length() > n.length()) n = c;
        }
        bool flat = true;
        if (n.length() > 1e-12) {
            n = n.normalized();
            for (const Vec3& p : s.points) flat = flat && std::abs(dot(p - p0, n)) < 1e-6;
        }
        if (flat) ++k.flat;
        else if (s.rational()) ++k.conic;
        else if (s.degreeU == 1 || s.degreeV == 1) ++k.ruled;
        else ++k.free;
    }
    return k;
}

// ---- a wheel: compressor or turbine
//
// Built with its axis on z and its nose up. A meridional coordinate m runs
// from the eye at the nose (0) to the rim (1), a span s from the hub (0) to
// the shroud (1). In a compressor the air comes in at the eye and leaves
// at the rim; in a turbine the gas comes in at the rim and leaves at the
// eye. The hub and the shroud are quarter ellipses in the (r, z) plane.

struct Wheel {
    const char* name = "compressor wheel";
    double r2 = 40.0;                               // radius of the rim
    double hubA = 30.0, hubZ0 = 4.0, hubB = 28.0;   // hub line: how far in, how high at the rim, how far up
    double shroudA = 14.0, shroudZ0 = 9.0, shroudB = 23.0;
    // The wrap: how far round (radians) the blade is at m, measured from
    // the rim, the same at every span so that the blade is made of radial
    // lines (no bending from spinning). `sweep` leans the blade back at the
    // rim; without it the blade leaves the rim radially.
    double wrap = 0.91, sweep = 0.78;
    int blades = 7;
    double from = 0.06, splitterFrom = 0.38, to = 0.95;  // splitterFrom 0: no splitters
    double thick = 0.75, taper = 0.4, fillet = 1.2;      // half thickness at the root, less at the tip
    double nose = 8.0;                                   // how far the nose stands above the eye
    double scallopRadius = 0.0, scallopAt = 0.0;         // scallops cut out of the back disc between blades
    std::vector<int> splitRows{5, 7};                    // rows of sections where the blade's skin is cut into faces

    RZ hubAt(double m) const {
        const double phi = 0.5 * kPi * m;
        return {r2 - hubA * std::cos(phi), hubZ0 + hubB * (1.0 - std::sin(phi))};
    }
    RZ shroudAt(double m) const {
        const double phi = 0.5 * kPi * m;
        return {r2 - shroudA * std::cos(phi), shroudZ0 + shroudB * (1.0 - std::sin(phi))};
    }
    RZ meridional(double m, double s) const {
        const RZ h = hubAt(m), t = shroudAt(m);
        return {h.r + s * (t.r - h.r), h.z + s * (t.z - h.z)};
    }
    double heightAt(double m) const {
        const RZ h = hubAt(m), t = shroudAt(m);
        return std::hypot(t.r - h.r, t.z - h.z);
    }
    double wrapAt(double m) const {
        const double q = 1.0 - m;
        return wrap * q * q + sweep * q;
    }
    Vec3 pointAt(double m, double s, double offsetTheta = 0.0) const {
        const RZ p = meridional(m, s);
        const double t = wrapAt(m) + offsetTheta;
        return {p.r * std::cos(t), p.r * std::sin(t), p.z};
    }

    // Half the blade thickness at a distance d from the hub along the span,
    // flared at the root into a fillet (below the hub it just keeps on).
    double halfThickness(double m, double d) const {
        const double s = d / heightAt(m);
        const double base = thick - taper * std::clamp(s, 0.0, 1.0);
        // A parabola, not a circle: its slope stays finite at the hub, so
        // the sections interpolate without ripples.
        double flare = fillet;
        if (d > 0.0) flare = d >= fillet ? 0.0 : fillet * (1.0 - d / fillet) * (1.0 - d / fillet);
        return base + flare;
    }

    // One closed section round the blade at a distance `d` from the hub
    // (or, given sFixed > -10, at that span), from m0 to m1: a run along
    // the camber, offset either side within the stream surface, with round
    // ends. Corners at indices 0, along, along + kRound, 2 along + kRound.
    std::vector<Vec3> bladeSection(double m0, double m1, double d, double sFixed, double offsetTheta, int along) const {
        const auto spanAt = [&](double m) { return sFixed > -10.0 ? sFixed : d / heightAt(m); };
        const auto distanceAt = [&](double m) { return sFixed > -10.0 ? sFixed * heightAt(m) : d; };
        const int dense = 400;
        std::vector<Vec3> c(dense + 1), side(dense + 1);
        std::vector<double> half(dense + 1);
        for (int i = 0; i <= dense; ++i) {
            const double m = m0 + (m1 - m0) * i / dense;
            c[static_cast<std::size_t>(i)] = pointAt(m, spanAt(m), offsetTheta);
            half[static_cast<std::size_t>(i)] = halfThickness(m, distanceAt(m));
        }
        for (int i = 0; i <= dense; ++i) {
            const std::size_t k = static_cast<std::size_t>(i);
            const Vec3 tangent = (c[std::min<std::size_t>(k + 1, dense)] - c[k > 0 ? k - 1 : 0]).normalized();
            const double m = m0 + (m1 - m0) * i / dense;
            const double s = spanAt(m);
            const Vec3 up = (pointAt(m, s + 0.05, offsetTheta) - pointAt(m, s - 0.05, offsetTheta)).normalized();
            side[k] = cross(up, tangent).normalized();
        }
        return loopRound(c, side, half, along);
    }

    // A blade as a closed shell: through sections from inside the hub to
    // the shroud, its skin cut into faces at the top of the root fillet
    // and half way up as well as along its four corners.
    nurbs::Shell bladeTube(double m0, double m1, double offsetTheta, double tolerance) const {
        const int along = 22;
        std::vector<std::vector<Vec3>> grid;
        // The row just above the fillet must stay clear of the one at 45 %
        // of the span: at the rim, where the blade is low, the two come
        // close, and through rows nearly on each other the skin folds.
        for (const double d : {-2.0, -0.8, 0.0, fillet / 3.0, 2.0 * fillet / 3.0, fillet, fillet + 0.5}) {
            grid.push_back(bladeSection(m0, m1, d, -100.0, offsetTheta, along));
        }
        for (const double s : {0.45, 0.72, 1.0}) grid.push_back(bladeSection(m0, m1, 0.0, s, offsetTheta, along));
        return tubeThrough(grid, along, splitRows, tolerance);
    }

    nurbs::Shell build() const {
        // The hub: back face, rim, the curved hub line up to the eye, the nose.
        std::vector<RZ> hubLine;
        for (int i = 0; i <= 12; ++i) hubLine.push_back(hubAt(1.0 - i / 12.0));
        const RZ eye = hubAt(0.0);
        nurbs::Shell hub = turnedPieces({{{0, -5}, {16, -5}},
                                         {{16, -5}, {r2 - 12.0, -1.5}, {r2, 0}},
                                         {{r2, 0}, {r2, hubZ0}},
                                         hubLine,
                                         {{eye.r, eye.z}, {eye.r, eye.z + nose}},
                                         {{eye.r, eye.z + nose}, {0, eye.z + nose}}});
        // Scallops: the back disc cut away between the blades, lighter at
        // the rim where it is hottest.
        if (scallopRadius > 0.0) {
            checked("hub", hub);
            for (int k = 0; k < blades; ++k) {
                const double angle = 2.0 * kPi * (k + 0.5) / blades;
                hub = checked("scalloped", nurbs::subtract(hub, rod({scallopAt * std::cos(angle), scallopAt * std::sin(angle), -10.0}, kZ,
                                                                    scallopRadius, 10.0 + hubZ0 + 1.0)));
            }
        }
        checked(name, hub);
        std::vector<nurbs::Shell> kinds{checked("blade", bladeTube(from, to, 0.0, hub.tolerance))};
        if (splitterFrom > 0.0) kinds.push_back(checked("splitter", bladeTube(splitterFrom, to, kPi / blades, hub.tolerance)));
        nurbs::Shell wheel = hub;
        for (int k = 0; k < blades; ++k) {
            for (const nurbs::Shell& blade : kinds) {
                wheel = checked(name, nurbs::unite(wheel, blade.rotated({0, 0, 0}, kZ, 2.0 * kPi * k / blades)));
            }
        }
        return wheel;
    }
};

Wheel compressorWheel() { return Wheel{}; }

// Radial inflow: the blades meet the gas radially at the rim (no sweep) and
// turn it to leave axially at the eye; eleven of them, thicker, no
// splitters, the back disc scalloped.
Wheel turbineWheel() {
    Wheel w;
    w.name = "turbine wheel";
    w.r2 = 36.0;
    w.hubA = 27.0, w.hubZ0 = 4.0, w.hubB = 24.0;
    w.shroudA = 8.0, w.shroudZ0 = 10.0, w.shroudB = 18.0;
    w.wrap = 1.05, w.sweep = 0.0;
    w.blades = 12;
    w.from = 0.04, w.splitterFrom = 0.0, w.to = 0.93;
    w.thick = 0.95, w.taper = 0.45, w.fillet = 1.4;
    w.nose = 6.0;
    w.scallopRadius = 8.0, w.scallopAt = 41.5;
    w.splitRows = {5, 7};
    return w;
}

// ---- a housing round a wheel
//
// What the flow fills: a body of revolution (the bore at the eye, the
// shroud that follows the blade tips, a vaneless gap round the rim and the
// opening at the back that the bearing housing closes), and the scroll
// round the gap that leads off tangentially through a pipe. The housing is
// a wall round that, less it.

struct Volute {
    const char* name = "compressor housing";
    Wheel wheel = compressorWheel();
    double gapOut = 60.0;                    // the outer radius of the vaneless gap
    double inlet = 62.0, back = -12.0, opening = 50.0;
    double scrollStart = radiansOf(30.0);    // where the scroll begins, past the tongue
    double bend = radiansOf(40.0);           // past a full turn it bends outwards for so long
    double bendOut = 45.0;                   // and so far out
    double pipeLength = 34.0;                // then runs straight
    // The scroll's section grows evenly with the angle round: an ellipse
    // whose height stops growing at `highest`, so that its top and bottom
    // never cross a face of the housing at a grazing angle. `startRadius`
    // and `endRadius` are those of the circle of the same area.
    double startRadius = 4.3, endRadius = 12.5, highest = 7.5, pipeRadius = 16.0;
    double wall = 3.5, pipeWall = 4.5;
    std::vector<std::vector<RZ>> outside;    // the wall's turned part

    double gapLow() const { return wheel.hubZ0 - 0.4; }
    double gapHigh() const { return wheel.shroudZ0 + 0.4; }
    double scrollZ() const { return 0.5 * (gapLow() + gapHigh()); }
    double bore() const { return wheel.r2 - wheel.shroudA + 0.4; }
    double eyeZ() const { return wheel.shroudZ0 + wheel.shroudB; }

    double equal(double theta) const {
        if (theta <= 2.0 * kPi) return startRadius + (endRadius - startRadius) * (theta - scrollStart) / (2.0 * kPi - scrollStart);
        return endRadius + 1.5 * std::min(1.0, (theta - 2.0 * kPi) / bend);
    }
    double high(double theta) const { return std::min(equal(theta), highest); }
    double wide(double theta) const { return equal(theta) * equal(theta) / high(theta); }
    // The middle of the section: far enough out that the gap's rim is
    // inside it, and past a full turn bending outwards, clear of the start.
    double middle(double theta) const {
        const double t = std::min(theta, 2.0 * kPi);
        const double share = 0.4 + 0.3 * (t - scrollStart) / (2.0 * kPi - scrollStart);
        double r = gapOut + share * wide(t);
        if (theta > 2.0 * kPi) {
            const double q = (theta - 2.0 * kPi) / bend;
            r += bendOut * q * q;
        }
        return r;
    }
    Vec3 point(double theta) const { return {middle(theta) * std::cos(theta), middle(theta) * std::sin(theta), scrollZ()}; }
    double last() const { return 2.0 * kPi + bend; }
    Vec3 pipeAlong() const { return (point(last()) - point(last() - 1e-4)).normalized(); }
    Vec3 pipeEnd() const { return point(last()) + pipeAlong() * pipeLength; }

    // An ellipse round a point of the path, square to it: `w` across
    // (level) and `h` up, its seam a little way round from the outside.
    static Curve ringAt(const Vec3& centre, const Vec3& along, double w, double h) {
        const Vec3 out = cross(along, kZ).normalized();
        const Vec3 up = cross(out, along).normalized();
        return nurbs::arc(centre, out * w, up * h, 0.37, 0.37 + 2.0 * kPi);
    }

    // The scroll and the pipe as one tube, `thicker` than the flow in it,
    // from `from` (radians round) to the pipe's end and `beyond`; or, given
    // `upTo`, only so far round. Flat ends.
    nurbs::Shell scroll(double thicker, double from, double beyond, double upTo = 0.0) const {
        std::vector<Curve> rings;
        const double to = upTo > 0.0 ? upTo : last();
        const int n = std::max(4, static_cast<int>(std::lround((to - from) / radiansOf(17.0))));
        for (int i = 0; i <= n; ++i) {
            const double theta = from + (to - from) * i / n;
            const Vec3 along = (point(theta + 1e-4) - point(theta - 1e-4)).normalized();
            rings.push_back(ringAt(point(theta), along, wide(theta) + thicker, high(theta) + thicker));
        }
        if (upTo <= 0.0) {
            // Straight on, the section rounding out to the pipe's circle.
            const Vec3 end = point(to);
            const Vec3 along = pipeAlong();
            for (int i = 1; i <= 3; ++i) {
                const double l = (pipeLength + beyond) * i / 3;
                const double q = smoothstep(std::min(l, pipeLength) / pipeLength);
                const double w = wide(to) + (pipeRadius - wide(to)) * q;
                const double h = high(to) + (pipeRadius - high(to)) * q;
                rings.push_back(ringAt(end + along * l, along, w + thicker, h + thicker));
            }
        }
        const Surface skin = nurbs::loft(rings, 3);
        std::vector<nurbs::TrimmedSurface> faces{nurbs::trimmed(skin)};
        // Each end closed by a Coons patch between the four quarters of its
        // ellipse: flat, and on the very same curve as the skin's edge (a
        // plate through points on it only comes near).
        for (const bool first : {true, false}) {
            const Curve rim = skin.isoV(first ? skin.firstV() : skin.lastV());
            const double a = rim.knots.front(), b = rim.knots.back();
            auto [q0, rest] = rim.split(a + 0.25 * (b - a));
            auto [q1, rest2] = rest.split(a + 0.5 * (b - a));
            auto [q2, q3] = rest2.split(a + 0.75 * (b - a));
            faces.push_back(nurbs::trimmed(nurbs::coons(q0, q2, q1, q3)));
        }
        return nurbs::sew(faces, kTolerance);
    }

    // The housing, with more on the outside (flanges, beads) and holes.
    nurbs::Shell build(const std::vector<nurbs::Shell>& more, const std::vector<nurbs::Shell>& holes) const {
        std::vector<RZ> shroud;
        for (int i = 0; i <= 12; ++i) {
            const double phi = 0.5 * kPi * i / 12.0;
            shroud.push_back({wheel.r2 + 0.4 - wheel.shroudA * std::cos(phi), gapHigh() + (wheel.shroudB - 0.4) * (1.0 - std::sin(phi))});
        }
        const double above = inlet + 2.0;
        const nurbs::Shell turnedAir = turnedPieces({{{0, above}, {bore(), above}},
                                                     {{bore(), above}, {bore(), eyeZ()}},
                                                     shroud,
                                                     {{wheel.r2 + 0.4, gapHigh()}, {gapOut, gapHigh()}},
                                                     {{gapOut, gapHigh()}, {gapOut, gapLow()}},
                                                     {{gapOut, gapLow()}, {opening, gapLow()}},
                                                     {{opening, gapLow()}, {opening, back}},
                                                     {{opening, back}, {0, back}}});
        checked("turned flow", turnedAir);
        const nurbs::Shell air = checked("flow", nurbs::unite(turnedAir, checked("scroll flow", scroll(0.0, scrollStart, 2.0))));
        // Round the scroll, and on along the pipe: in one piece the wall
        // would run through itself at the tongue, where the pipe passes
        // the start of the scroll.
        const nurbs::Shell turned = checked("turned wall", turnedPieces(outside, 0.9));
        const nurbs::Shell round = checked("scroll wall", scroll(this->wall, scrollStart - radiansOf(4.0), 0.0, 2.0 * kPi));
        const nurbs::Shell pipe = checked("pipe wall", scroll(pipeWall, radiansOf(340.0), 0.0));
        nurbs::Shell wall = checked("wall", nurbs::unite(checked("wall", nurbs::unite(turned, round)), pipe));
        for (const nurbs::Shell& m : more) wall = nurbs::unite(wall, checked("more", m));
        checked("wall", wall);
        nurbs::Shell housing = nurbs::subtract(wall, air);
        for (const nurbs::Shell& h : holes) housing = nurbs::subtract(housing, h);
        return checked(name, housing);
    }
};

nurbs::Shell compressorHousing() {
    Volute v;
    // The inlet has a bead for the hose clamp; so has the outlet.
    v.outside = {{{0, 62}, {30, 62}},       {{30, 62}, {30, 58}},   {{30, 58}, {32.5, 57}},
                 {{32.5, 57}, {32.5, 54}},  {{32.5, 54}, {30, 53}}, {{30, 53}, {30, 40}},
                 {{30, 40}, {37, 30}, {48, 22}, {62, 19.5}},        {{62, 19.5}, {62, -6}},
                 {{62, -6}, {0, -6}}};
    const Vec3 along = v.pipeAlong();
    const double outer = v.pipeRadius + v.pipeWall;
    const nurbs::Shell bead = rod(v.pipeEnd() - along * 10.0, along, outer + 1.6, 4.0);
    return v.build({bead}, {});
}

Volute turbineVolute() {
    Volute v;
    v.name = "turbine housing";
    v.wheel = turbineWheel();
    v.gapOut = 46.0;
    v.inlet = 50.0, v.back = -12.0, v.opening = 44.0;
    v.bendOut = 65.0, v.pipeLength = 30.0;
    v.startRadius = 6.2, v.endRadius = 14.0, v.highest = 9.0, v.pipeRadius = 15.0;
    // The exhaust leaves through the bore, which ends in a flange.
    v.outside = {{{0, 50}, {42, 50}},       {{42, 50}, {42, 44}}, {{42, 44}, {32, 44}}, {{32, 44}, {32, 36}},
                 {{32, 36}, {38, 28}, {46, 22}, {50, 20.5}},      {{50, 20.5}, {50, -6}},
                 {{50, -6}, {0, -6}}};
    return v;
}

// The gas comes in through the pipe, which ends in a square flange with
// four bolt holes; `flangeHole` gives where they are.
const double kFlangeHole = 18.0;
Vec3 flangeHole(const Volute& v, int k, double back) {
    const Vec3 along = v.pipeAlong();
    const Vec3 u = cross(along, kZ).normalized();
    const double a = k % 2 == 0 ? -1.0 : 1.0, b = k < 2 ? -1.0 : 1.0;
    return v.pipeEnd() - along * back + u * (kFlangeHole * a) + kZ * (kFlangeHole * b);
}

nurbs::Shell turbineHousing() {
    const Volute v = turbineVolute();
    const Vec3 along = v.pipeAlong();
    const Vec3 u = cross(along, kZ).normalized();
    const Vec3 end = v.pipeEnd();
    std::vector<nurbs::Shell> holes;
    for (int k = 0; k < 4; ++k) holes.push_back(rod(flangeHole(v, k, 11.0), along, 3.5, 13.0));
    for (int k = 0; k < 6; ++k) {
        const double angle = 2.0 * kPi * k / 6 + 0.3;
        holes.push_back(rod({37.0 * std::cos(angle), 37.0 * std::sin(angle), 42.0}, kZ, 2.8, 10.0));
    }
    const nurbs::Shell flange = plate(end - along * 7.0, u, kZ, 24.0, 24.0, 6.0, along, 8.0);
    return v.build({flange}, holes);
}

// ---- the middle: bearing housing, shaft, bearings, nut
//
// The compressor's back is at z = -5 and the turbine sits upside down
// below, its back at z = -91 (see turbineFrame).

const double kTurbineDrop = 96.0;
nurbs::Shell turbineFrame(const nurbs::Shell& s) { return s.rotated({0, 0, 0}, {1, 0, 0}, kPi).translated({0, 0, -kTurbineDrop}); }

nurbs::Shell bearingHousing() {
    // A closed profile round the bore: the back plate that closes the
    // compressor housing and follows the compressor wheel's back, the
    // body with its oil cavity and bearing seats, and the heat shield that
    // closes the turbine housing and follows the turbine wheel's back.
    const nurbs::Shell body = turnedPieces({{{7, -6}, {16, -6}},
                                            {{16, -6}, {28, -2.4}, {40.8, -0.9}},
                                            {{40.8, -0.9}, {40.8, 3.6}},
                                            {{40.8, 3.6}, {50, 3.6}},
                                            {{50, 3.6}, {50, -6}},
                                            {{50, -6}, {62, -6}},
                                            {{62, -6}, {62, -14}},
                                            {{62, -14}, {30, -14}},
                                            {{30, -14}, {30, -28}},
                                            {{30, -28}, {38, -34}},
                                            {{38, -34}, {38, -62}},
                                            {{38, -62}, {30, -68}},
                                            {{30, -68}, {30, -82}},
                                            {{30, -82}, {52, -82}},
                                            {{52, -82}, {52, -90}},
                                            {{52, -90}, {44, -90}},
                                            {{44, -90}, {44, -99.6}},
                                            {{44, -99.6}, {36.8, -99.6}},
                                            {{36.8, -99.6}, {36.8, -95.1}},
                                            {{36.8, -95.1}, {24, -93.6}, {16, -90}},
                                            {{16, -90}, {7, -90}},
                                            {{7, -90}, {7, -82}},
                                            {{7, -82}, {10, -82}},
                                            {{10, -82}, {10, -66}},
                                            {{10, -66}, {24, -60}},
                                            {{24, -60}, {24, -38}},
                                            {{24, -38}, {10, -32}},
                                            {{10, -32}, {10, -16}},
                                            {{10, -16}, {7, -16}},
                                            {{7, -16}, {7, -6}}});
    nurbs::Shell h = checked("bearing body", body);
    // Oil comes in at the top of the side through a round boss and drains
    // out of the bottom through a flanged one.
    const double z = -48.0;
    h = nurbs::unite(h, rod({28, 0, z}, {1, 0, 0}, 8.0, 20.0));
    h = nurbs::unite(h, plate({-28, 0, z}, {0, 1, 0}, kZ, 14.0, 11.0, 4.0, {-1, 0, 0}, 22.0));
    checked("bosses", h);
    h = nurbs::subtract(h, rod({50, 0, z}, {-1, 0, 0}, 3.0, 28.0));
    h = nurbs::subtract(h, rod({-52, 0, z}, {1, 0, 0}, 7.0, 30.0));
    for (const double y : {-9.5, 9.5}) h = nurbs::subtract(h, rod({-52, y, z}, {1, 0, 0}, 1.6, 6.0));
    // Bolt holes round the flange on the compressor's side.
    for (int k = 0; k < 6; ++k) {
        const double angle = 2.0 * kPi * k / 6 + 0.5;
        h = nurbs::subtract(h, rod({56.0 * std::cos(angle), 56.0 * std::sin(angle), -16.0}, kZ, 3.0, 12.0));
    }
    return checked("bearing housing", h);
}

nurbs::Shell shaft() {
    return checked("shaft", turnedPieces({{{0, -91}, {5, -91}},
                                          {{5, -91}, {5, -86}},
                                          {{5, -86}, {6.6, -86}},     // the seal's land on the turbine side
                                          {{6.6, -86}, {6.6, -84}},
                                          {{6.6, -84}, {5, -84}},
                                          {{5, -84}, {5, 48.4}},
                                          {{5, 48.4}, {4.4, 49}},
                                          {{4.4, 49}, {0, 49}}}));
}

nurbs::Shell bearing(double top) {
    return turnedPieces({{{5.3, top}, {9.7, top}}, {{9.7, top}, {9.7, top - 12}}, {{9.7, top - 12}, {5.3, top - 12}}, {{5.3, top - 12}, {5.3, top}}});
}

// ---- fasteners

// A hexagon `across` its flats from z0 to z1, its corners chamfered at both
// ends by a turned body a little taller (so that no faces lie on each
// other).
nurbs::Shell hexHead(double across, double z0, double z1) {
    const double a = 0.5 * across, r = across / std::sqrt(3.0), rho = a + 0.4 * (r - a), out = r + 0.15;
    std::vector<Vec3> corners;
    for (int k = 0; k < 6; ++k) corners.push_back({r * std::cos(kPi * k / 3 + 0.2), r * std::sin(kPi * k / 3 + 0.2), z0});
    const nurbs::Shell hex = nurbs::prism(rounded(corners, 0.05 * across), {0, 0, z1 - z0});
    const nurbs::Shell chamfers = turnedPieces({{{0, z0 - 1}, {rho - 1, z0 - 1}},
                                                {{rho - 1, z0 - 1}, {out, z0 + out - rho}},
                                                {{out, z0 + out - rho}, {out, z1 - (out - rho)}},
                                                {{out, z1 - (out - rho)}, {rho - 1, z1 + 1}},
                                                {{rho - 1, z1 + 1}, {0, z1 + 1}}},
                                               // its seam square to the middle of a flat, which it never
                                               // touches (elsewhere it might pass where a flat, the
                                               // chamfer and an end face meet)
                                               0.2 + kPi / 6.0);
    return nurbs::common(hex, chamfers);
}

nurbs::Shell nut() { return checked("nut", hexHead(16.0, 40.0, 47.0)); }

// A hex bolt, its head from z = 0 up, its shank down to -length with a
// chamfered tip.
nurbs::Shell bolt(double across, double head, double radius, double length) {
    const nurbs::Shell shank = turnedPieces({{{0, 0.6}, {radius, 0.6}},
                                             {{radius, 0.6}, {radius, -length + 0.4}},
                                             {{radius, -length + 0.4}, {radius - 0.4, -length}},
                                             {{radius - 0.4, -length}, {0, -length}}});
    return nurbs::unite(hexHead(across, 0.0, head), shank);
}

// A hex nut from z = 0 up, bored through.
nurbs::Shell hexNut(double across, double height, double bore) {
    return nurbs::subtract(hexHead(across, 0.0, height), rod({0, 0, -1}, kZ, bore, height + 2.0));
}

// ---- vanes
//
// A vane standing between two flat walls at the heights `zs`: sections
// round a cambered line through `pivot`, `beta` from the radial, the
// thickness either swelling in the middle (an airfoil) or growing to the
// trailing end (a wedge), the whole turned by `lean` from bottom to top.

struct VaneShape {
    double pivotRadius, beta, chord, camber, thin, thick, lean;
    bool wedge;
    double floor, ceiling, fillet;  // the walls it stands between, and the fillets at its roots
};

// The vane runs a little into either wall, flared into a fillet at each,
// and its skin is cut into faces where the fillets end.
nurbs::Shell vane(const VaneShape& v, double angle) {
    const int along = 16, dense = 200;
    const double f = v.fillet;
    const std::vector<double> zs{v.floor - 1.0, v.floor, v.floor + f / 3, v.floor + 2 * f / 3, v.floor + f,
                                 v.floor + f + (v.ceiling - v.floor - 2 * f) / 3, v.ceiling - f - (v.ceiling - v.floor - 2 * f) / 3,
                                 v.ceiling - f, v.ceiling - 2 * f / 3, v.ceiling - f / 3, v.ceiling, v.ceiling + 1.0};
    const Vec3 radial{std::cos(angle), std::sin(angle), 0.0}, tangential{-std::sin(angle), std::cos(angle), 0.0};
    const Vec3 pivot = radial * v.pivotRadius;
    std::vector<std::vector<Vec3>> grid;
    for (const double z : zs) {
        const double b = v.beta + v.lean * (z - v.floor) / (v.ceiling - v.floor);
        const Vec3 d = radial * std::cos(b) + tangential * std::sin(b);
        const Vec3 n = cross(kZ, d);
        // The flare: a parabola, as at the blades' roots.
        const double wall = std::min(z - v.floor, v.ceiling - z);
        const double flare = wall <= 0.0 ? f : wall >= f ? 0.0 : f * (1.0 - wall / f) * (1.0 - wall / f);
        std::vector<Vec3> c(dense + 1), side(dense + 1);
        std::vector<double> half(dense + 1);
        for (int i = 0; i <= dense; ++i) {
            const double s = static_cast<double>(i) / dense;
            c[static_cast<std::size_t>(i)] = pivot + d * ((s - 0.5) * v.chord) + n * (v.camber * 4.0 * s * (1.0 - s)) + kZ * z;
            // An airfoil fullest a third of the way along; a slope that stays finite at the ends.
            const double grow = v.wedge ? s : 6.75 * s * (1.0 - s) * (1.0 - s);
            half[static_cast<std::size_t>(i)] = v.thin + (v.thick - v.thin) * grow + flare;
        }
        for (int i = 0; i <= dense; ++i) {
            const std::size_t k = static_cast<std::size_t>(i);
            side[k] = cross(kZ, (c[std::min<std::size_t>(k + 1, dense)] - c[k > 0 ? k - 1 : 0]).normalized()).normalized();
        }
        grid.push_back(loopRound(c, side, half, along));
    }
    return tubeThrough(grid, along, {4, 7}, kTolerance);
}

// The compressor's diffuser: wedge vanes round the gap past the wheel's
// rim, leaning a little from the back plate to the housing.
const VaneShape kDiffuser{52.5, radiansOf(70.0), 14.0, 0.8, 0.3, 1.1, radiansOf(4.0), false, 3.6, 9.4, 1.0};
const int kDiffuserVanes = 17;
const double kDiffuserPhase = 0.3;  // where the first vane is, in pitches

// The turbine's nozzle: airfoil vanes on spindles, each turned to set the
// throat (variable geometry), here set half open.
const VaneShape kNozzle{41.5, radiansOf(125.0), 8.0, 0.5, 0.3, 1.2, radiansOf(3.0), false, 3.6, 10.4, 1.0};
const int kNozzleVanes = 15;

nurbs::Shell nozzleVane(double angle) {
    // The spindle under the camber line's middle, into the heat shield.
    const Vec3 radial{std::cos(angle), std::sin(angle), 0.0}, tangential{-std::sin(angle), std::cos(angle), 0.0};
    const Vec3 d = radial * std::cos(kNozzle.beta) + tangential * std::sin(kNozzle.beta);
    const Vec3 middle = radial * kNozzle.pivotRadius + cross(kZ, d) * kNozzle.camber;
    return nurbs::unite(vane(kNozzle, angle), rod(middle + kZ * 3.2, kZ * -1.0, 0.9, 11.0));
}

// ---- the oil feed: a bent pipe into the boss, with a union nut at
// either end

nurbs::Shell pipeAlong(const std::vector<Vec3>& points, double radius, double extend) {
    const Curve path = nurbs::interpolate(points, 3);
    const double t0 = path.knots.front(), t1 = path.knots.back();
    const auto along = [&](double t) { return (path.at(std::min(t1, t + 1e-4)) - path.at(std::max(t0, t - 1e-4))).normalized(); };
    std::vector<Curve> rings;
    const auto ring = [&](const Vec3& centre, const Vec3& a) {
        const Vec3 u = cross(a, std::abs(a.z) < 0.9 ? kZ : Vec3{1, 0, 0}).normalized();
        const Vec3 v = cross(a, u);
        rings.push_back(nurbs::arc(centre, u * radius, v * radius, 0.37, 0.37 + 2.0 * kPi));
    };
    if (extend > 0.0) ring(path.at(t0) - along(t0) * extend, along(t0));
    const int n = 14;
    for (int i = 0; i <= n; ++i) {
        const double t = t0 + (t1 - t0) * i / n;
        ring(path.at(t), along(t));
    }
    if (extend > 0.0) ring(path.at(t1) + along(t1) * extend, along(t1));
    const Surface skin = nurbs::loft(rings, 3);
    std::vector<nurbs::TrimmedSurface> faces{nurbs::trimmed(skin)};
    for (const bool first : {true, false}) {
        const Curve rim = skin.isoV(first ? skin.firstV() : skin.lastV());
        const double a = rim.knots.front(), b = rim.knots.back();
        auto [q0, rest] = rim.split(a + 0.25 * (b - a));
        auto [q1, rest2] = rest.split(a + 0.5 * (b - a));
        auto [q2, q3] = rest2.split(a + 0.75 * (b - a));
        faces.push_back(nurbs::trimmed(nurbs::coons(q0, q2, q1, q3)));
    }
    return nurbs::sew(faces, kTolerance);
}

const std::vector<Vec3> kOilPath{{46, 0, -48}, {58, 0, -48}, {68, -5, -42}, {74, -11, -32}, {76, -14, -20}};

nurbs::Shell oilPipe() {
    return checked("oil pipe", nurbs::subtract(checked("pipe", pipeAlong(kOilPath, 3.6, 0.0)), checked("bore", pipeAlong(kOilPath, 2.2, 1.5))));
}

// ---- the whole

const double kCutAt = 180.0;  // degrees: where the quarter cut away begins

struct Part {
    const char* name;
    nurbs::Shell shell;
    Vec3 colour;
    bool cut;
};

int build(const std::string& directory, const std::string& only) {
    const auto run = [](nurbs::Shell (*make)()) { return std::async(std::launch::async, make); };
    if (only == "compressor-housing" || only == "turbine-housing" || only == "bearing" || only == "turbine-wheel" ||
        only == "compressor-wheel" || only == "middle") {
        std::vector<Painted> parts;
        if (only == "compressor-housing") parts.push_back({compressorHousing().tessellate(8, 8), {0.75, 0.77, 0.80}});
        if (only == "turbine-housing") parts.push_back({turbineHousing().tessellate(8, 8), {0.52, 0.42, 0.38}});
        if (only == "bearing" || only == "middle") parts.push_back({bearingHousing().tessellate(8, 8), {0.42, 0.44, 0.47}});
        if (only == "middle") {
            parts.push_back({shaft().tessellate(8, 8), {0.72, 0.72, 0.74}});
            parts.push_back({nut().tessellate(8, 8), {0.72, 0.72, 0.74}});
        }
        if (only == "turbine-wheel") parts.push_back({turbineWheel().build().tessellate(6, 6), {0.62, 0.60, 0.56}});
        if (only == "compressor-wheel") parts.push_back({compressorWheel().build().tessellate(6, 6), {0.85, 0.80, 0.66}});
        writePng(picture(parts, 30.0, 35.0, 1200, 1000), directory + "/" + only + ".png");
        writePng(picture(parts, 210.0, -30.0, 1200, 1000), directory + "/" + only + "_back.png");
        return 0;
    }
    const bool wheels = only != "nowheels";
    // The big parts each on its own thread: the wheels take longest.
    auto compressor = run(+[] { return compressorWheel().build(); });
    auto turbine = run(+[] { return turbineFrame(turbineWheel().build()); });
    auto cHousing = run(compressorHousing);
    auto tHousing = run(+[] { return turbineFrame(turbineHousing()); });
    auto middle = run(bearingHousing);
    auto diffuser = std::async(std::launch::async, [] {
        std::vector<nurbs::Shell> out;
        for (int k = 0; k < kDiffuserVanes; ++k) out.push_back(checked("diffuser vane", vane(kDiffuser, 2.0 * kPi * (k + kDiffuserPhase) / kDiffuserVanes)));
        return out;
    });
    auto nozzle = std::async(std::launch::async, [] {
        std::vector<nurbs::Shell> out;
        for (int k = 0; k < kNozzleVanes; ++k) out.push_back(checked("nozzle vane", turbineFrame(nozzleVane(2.0 * kPi * (k + 0.2) / kNozzleVanes))));
        return out;
    });
    const Vec3 steel{0.34, 0.35, 0.38}, bright{0.70, 0.71, 0.73};
    std::vector<Part> parts;
    parts.push_back({"shaft", shaft(), bright, false});
    parts.push_back({"nut", nut(), bright, false});
    parts.push_back({"bearing", bearing(-18.0), {0.80, 0.58, 0.32}, true});
    parts.push_back({"bearing", bearing(-68.0), {0.80, 0.58, 0.32}, true});
    parts.push_back({"oil pipe", oilPipe(), {0.78, 0.55, 0.36}, true});
    // Fasteners: made once, set down where they go.
    const nurbs::Shell m6 = checked("bolt M6", bolt(10.0, 4.0, 2.8, 14.0));
    const nurbs::Shell m6nut = checked("nut M6", hexNut(10.0, 5.0, 2.8));
    const nurbs::Shell m3 = checked("bolt M3", bolt(7.0, 3.0, 1.5, 7.0));
    const nurbs::Shell unionNut = checked("union nut", hexNut(12.0, 7.0, 3.9));
    for (int k = 0; k < 6; ++k) {
        // The bearing housing onto the compressor housing, from below.
        const double a = 2.0 * kPi * k / 6 + 0.5;
        parts.push_back({"bolt", placed(m6, {56.0 * std::cos(a), 56.0 * std::sin(a), -14.0}, -1.0 * kZ, 0.3 * k), steel, true});
        // The exhaust flange: bolts up through it, nuts on top.
        const double b = 2.0 * kPi * k / 6 + 0.3;
        const Vec3 at{37.0 * std::cos(b), 37.0 * std::sin(b), 0.0};
        parts.push_back({"bolt", turbineFrame(placed(m6, at + kZ * 44.0, -1.0 * kZ, 0.4 * k)), steel, true});
        parts.push_back({"nut", turbineFrame(placed(m6nut, at + kZ * 50.0, kZ, 0.7 * k)), steel, true});
    }
    {
        // The turbine's inlet flange.
        const Volute v = turbineVolute();
        const Vec3 along = v.pipeAlong();
        for (int k = 0; k < 4; ++k) {
            parts.push_back({"bolt", turbineFrame(placed(m6, flangeHole(v, k, 7.0), -1.0 * along, 0.5 * k)), steel, true});
            parts.push_back({"nut", turbineFrame(placed(m6nut, flangeHole(v, k, -1.0), along, 0.9 * k)), steel, true});
        }
    }
    for (const double y : {-9.5, 9.5}) parts.push_back({"screw", placed(m3, {-50.0, y, -48.0}, {-1, 0, 0}, y), steel, true});
    {
        // Union nuts at both ends of the oil pipe.
        const Vec3 end = kOilPath.back(), before = kOilPath[kOilPath.size() - 2];
        parts.push_back({"union nut", placed(unionNut, {48.5, 0, -48}, {1, 0, 0}), steel, true});
        parts.push_back({"union nut", placed(unionNut, end - (end - before).normalized() * 9.0, (end - before).normalized(), 0.3), steel, true});
    }
    for (nurbs::Shell& s : diffuser.get()) parts.push_back({"diffuser vane", std::move(s), {0.66, 0.68, 0.72}, true});
    for (nurbs::Shell& s : nozzle.get()) parts.push_back({"nozzle vane", std::move(s), {0.58, 0.52, 0.46}, true});
    parts.push_back({"compressor housing", cHousing.get(), {0.76, 0.78, 0.81}, true});
    parts.push_back({"bearing housing", middle.get(), {0.40, 0.42, 0.45}, true});
    parts.push_back({"turbine housing", tHousing.get(), {0.50, 0.40, 0.36}, true});
    if (wheels) {
        parts.push_back({"compressor wheel", compressor.get(), {0.86, 0.82, 0.70}, false});
        parts.push_back({"turbine wheel", turbine.get(), {0.62, 0.60, 0.56}, false});
    }

    // What the faces are, part by part (kinds of the same name summed).
    std::vector<std::pair<std::string, std::pair<int, Kinds>>> table;
    Kinds all;
    for (const Part& p : parts) {
        const Kinds k = kindsOf(p.shell);
        all += k;
        auto it = std::find_if(table.begin(), table.end(), [&](const auto& row) { return row.first == p.name; });
        if (it == table.end()) table.push_back({p.name, {1, k}});
        else ++it->second.first, it->second.second += k;
    }
    std::printf("\n%-20s %5s %6s %6s %6s %6s %6s\n", "part", "count", "faces", "free", "ruled", "conic", "flat");
    for (const auto& [name, row] : table) {
        const Kinds& k = row.second;
        std::printf("%-20s %5d %6d %6d %6d %6d %6d\n", name.c_str(), row.first, k.total(), k.free, k.ruled, k.conic, k.flat);
    }
    std::printf("%-20s %5zu %6d %6d %6d %6d %6d\n\n", "all", parts.size(), all.total(), all.free, all.ruled, all.conic, all.flat);

    // A quarter cut away: what lies across the cut is cut, what lies
    // wholly in the quarter left out.
    const nurbs::Shell cutter = box({0, 0, -300}, {250, 250, 400}).rotated({0, 0, 0}, kZ, radiansOf(kCutAt));
    const auto inQuarter = [](const Vec3& p) {
        const double a = std::atan2(p.y, p.x) - radiansOf(kCutAt);
        const double w = std::remainder(a - 0.25 * kPi, 2.0 * kPi);
        return std::abs(w) < 0.25 * kPi && std::hypot(p.x, p.y) > 1e-9;
    };
    std::vector<Painted> whole, cut;
    Kinds cutKinds;
    for (Part& p : parts) {
        const TriMesh mesh = p.shell.tessellate(8, 8);
        whole.push_back({mesh, p.colour});
        int inside = 0;
        for (const Vec3& v : mesh.vertices) inside += inQuarter(v) ? 1 : 0;
        if (!p.cut || inside == 0) {
            cut.push_back({mesh, p.colour});
            cutKinds += kindsOf(p.shell);
            continue;
        }
        if (inside == static_cast<int>(mesh.vertices.size())) continue;
        try {
            const nurbs::Shell c = nurbs::subtract(p.shell, cutter);
            if (!c.closed()) throw std::runtime_error("open");
            cut.push_back({c.tessellate(8, 8), p.colour});
            cutKinds += kindsOf(c);
        } catch (const std::exception& e) {
            // Shown whole if it is mostly outside the quarter, else left out.
            const bool mostly = 2 * inside > static_cast<int>(mesh.vertices.size());
            std::printf("cutting a %s failed (%s): %s\n", p.name, e.what(), mostly ? "left out" : "shown whole");
            if (!mostly) {
                cut.push_back({mesh, p.colour});
                cutKinds += kindsOf(p.shell);
            }
        }
    }
    std::printf("with the quarter cut away: %d faces, %d free\n", cutKinds.total(), cutKinds.free);
    writePng(picture(cut, -30.0, 22.0, 1600, 1400), directory + "/turbocharger_cut.png");
    writePng(picture(cut, -60.0, -18.0, 1600, 1400), directory + "/turbocharger_cut_below.png");
    writePng(picture(whole, 40.0, 25.0, 1600, 1400), directory + "/turbocharger.png");
    writePng(picture(whole, 130.0, 15.0, 1600, 1400), directory + "/turbocharger_side.png");
    // Close-ups of the wheels in their rings of vanes.
    const auto some = [&](const std::vector<std::string>& names) {
        std::vector<Painted> out;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            if (std::find(names.begin(), names.end(), parts[i].name) != names.end()) out.push_back(whole[i]);
        }
        return out;
    };
    writePng(picture(some({"compressor wheel", "diffuser vane", "nut"}), 20.0, 48.0, 1400, 1200), directory + "/compressor_stage.png");
    writePng(picture(some({"turbine wheel", "nozzle vane"}), 20.0, -48.0, 1400, 1200), directory + "/turbine_stage.png");
    // One file of the whole, for a viewer.
    TriMesh everything;
    for (const Painted& p : whole) {
        const std::uint32_t base = static_cast<std::uint32_t>(everything.vertices.size());
        everything.vertices.insert(everything.vertices.end(), p.mesh.vertices.begin(), p.mesh.vertices.end());
        for (const auto& t : p.mesh.triangles) everything.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    writeStlBinary(everything, directory + "/turbocharger.stl");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string directory = "out", only;
        for (int k = 1; k < argc; ++k) {
            const std::string a = argv[k];
            if (a == "--only" && k + 1 < argc) only = argv[++k];
            else directory = a;
        }
        return build(directory, only);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "turbocharger: %s\n", error.what());
        return 1;
    }
}

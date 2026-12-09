// Offsets of curves and surfaces, and curves and surfaces made longer.
//
// An offset of a spline is in general not a spline, so it is fitted: a
// cubic spline through points of the true offset, with more points until
// it keeps to the tolerance in between as well. Extending is exact.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/nurbs.hpp"
#include "nurbs_fit.hpp"

namespace cad::nurbs {

namespace {

using fit::idx;
using fit::Interpolator;

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }
[[noreturn]] void cannot(const std::string& message) { throw std::runtime_error(message); }

double sizeOf(const std::vector<Vec3>& points) {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (const Vec3& p : points) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    return (high - low).length();
}

// ---- where to fit

// Knots (over 0..1) for a cubic fit of something defined over the given
// knots, and the parameters to interpolate at. Every span of the original
// gets `per` spans. Where the original is not twice differentiable the fit
// gets a triple knot, so that it may bend there as the original does.
struct Layout {
    std::vector<double> knots;
    std::vector<double> sites;
};

Layout layoutFor(const std::vector<double>& original, int degree, int per) {
    const double first = original.front();
    const double range = original.back() - first;
    std::vector<std::pair<double, int>> distinct;
    for (const double k : original) {
        const double x = (k - first) / range;
        if (!distinct.empty() && x - distinct.back().first < 1e-12) {
            ++distinct.back().second;
        } else {
            distinct.emplace_back(x, 1);
        }
    }
    Layout layout;
    layout.knots.assign(4, 0.0);
    for (std::size_t s = 0; s + 1 < distinct.size(); ++s) {
        const double x0 = distinct[s].first, x1 = distinct[s + 1].first;
        for (int j = 1; j < per; ++j) layout.knots.push_back(x0 + (x1 - x0) * j / per);
        if (s + 2 < distinct.size()) {
            const int copies = distinct[s + 1].second <= degree - 2 ? 1 : 3;
            for (int c = 0; c < copies; ++c) layout.knots.push_back(x1);
        }
    }
    for (int c = 0; c < 4; ++c) layout.knots.push_back(1.0);
    // The averages of three neighbouring knots: one for every basis
    // function, inside its reach, and on every triple knot.
    for (std::size_t i = 0; i + 4 < layout.knots.size(); ++i) {
        layout.sites.push_back((layout.knots[i + 1] + layout.knots[i + 2] + layout.knots[i + 3]) / 3.0);
    }
    return layout;
}

std::vector<double> stretched(const std::vector<double>& unit, double first, double last) {
    std::vector<double> out;
    for (const double k : unit) out.push_back(first + (last - first) * k);
    for (std::size_t c = 0; c < 4; ++c) {
        out[c] = first;
        out[out.size() - 1 - c] = last;
    }
    return out;
}

// The normal of a surface, also where it has none of its own (the pole of
// a sphere): there, the normal a little way towards the middle.
Vec3 normalNear(const Surface& surface, double u, double v, double least) {
    const double midU = 0.5 * (surface.firstU() + surface.lastU());
    const double midV = 0.5 * (surface.firstV() + surface.lastV());
    double step = 1e-7;
    for (int tries = 0; tries < 6; ++tries) {
        const SurfacePoint e = surface.evaluate(u, v);
        const Vec3 n = cross(e.du, e.dv);
        if (n.length() > least) return n.normalized();
        u += (midU - u) * step;
        v += (midV - v) * step;
        step *= 10.0;
    }
    cannot("nurbs::offset: the surface has no normal at some point");
}

// ---- points with weights, for making things longer

struct H4 {
    double x = 0.0, y = 0.0, z = 0.0, w = 0.0;
};
H4 operator+(const H4& a, const H4& b) { return {a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w}; }
H4 operator-(const H4& a, const H4& b) { return {a.x - b.x, a.y - b.y, a.z - b.z, a.w - b.w}; }
H4 operator*(const H4& a, double s) { return {a.x * s, a.y * s, a.z * s, a.w * s}; }

// Rows of control points along the direction that is made longer; each row
// holds one point for a curve, a whole line of them for a surface.
struct Rows {
    int degree = 1;
    std::vector<double> knots;
    std::vector<std::vector<H4>> at;
};

// Moves the end of the parameter range out by `delta`. Natural: the last
// span, which must stand alone (a knot of full multiplicity at its start,
// or no knot at all), goes on as the same polynomial. Tangent: a straight
// piece is added, in the direction and at the speed the end has.
void stretchLast(Rows& rows, double delta, Extension mode) {
    const int p = rows.degree;
    const int n = static_cast<int>(rows.at.size());
    const double end = rows.knots.back();
    const double start = rows.knots[idx(n - 1)];  // of the last span
    const std::size_t width = rows.at.front().size();
    if (mode == Extension::Natural) {
        const double ratio = (end + delta - start) / (end - start);
        for (std::size_t j = 0; j < width; ++j) {
            // De Casteljau's triangle at a ratio past one: its left edge
            // is the piece from the start of the span to the new end.
            std::vector<H4> work;
            for (int k = 0; k <= p; ++k) work.push_back(rows.at[idx(n - 1 - p + k)][j]);
            for (int r = 1; r <= p; ++r) {
                for (int i = 0; i + r <= p; ++i) {
                    work[idx(i)] = work[idx(i)] * (1.0 - ratio) + work[idx(i + 1)] * ratio;
                }
                rows.at[idx(n - 1 - p + r)][j] = work[0];
            }
        }
        for (int k = 0; k <= p; ++k) rows.knots[rows.knots.size() - 1 - idx(k)] = end + delta;
    } else {
        std::vector<std::vector<H4>> added(idx(p), std::vector<H4>(width));
        for (std::size_t j = 0; j < width; ++j) {
            const H4 last = rows.at[idx(n - 1)][j];
            const H4 speed = (last - rows.at[idx(n - 2)][j]) * (p / (end - start));
            for (int r = 1; r <= p; ++r) added[idx(r - 1)][j] = last + speed * (delta * r / p);
        }
        rows.at.insert(rows.at.end(), added.begin(), added.end());
        rows.knots.pop_back();
        for (int k = 0; k <= p; ++k) rows.knots.push_back(end + delta);
    }
    for (const std::vector<H4>& row : rows.at) {
        for (const H4& h : row) {
            if (!(h.w > 1e-12)) {
                cannot("nurbs::extend: the weights do not stay positive that far out; try a shorter piece");
            }
        }
    }
}

// How often the knot at the start of the last span is there, or `degree`
// when the last span is the only one.
int multiplicityBeforeLast(const std::vector<double>& knots, int degree, int count) {
    if (count == degree + 1) return degree;
    const double start = knots[idx(count - 1)];
    int times = 0;
    for (const double k : knots) times += k == start;
    return times;
}

Curve extendedAtEnd(const Curve& curve, double delta, Extension mode) {
    const int p = curve.degree;
    Curve work = curve;
    const double start = curve.knots[curve.points.size() - 1];
    const int have = multiplicityBeforeLast(curve.knots, p, static_cast<int>(curve.points.size()));
    if (mode == Extension::Natural && have < p) work = work.withKnot(start, p - have);
    Rows rows;
    rows.degree = p;
    rows.knots = work.knots;
    for (std::size_t i = 0; i < work.points.size(); ++i) {
        const double w = work.weights[i];
        rows.at.push_back({H4{work.points[i].x * w, work.points[i].y * w, work.points[i].z * w, w}});
    }
    stretchLast(rows, delta, mode);
    std::vector<Vec3> points;
    std::vector<double> weights;
    for (const std::vector<H4>& row : rows.at) {
        points.push_back({row[0].x / row[0].w, row[0].y / row[0].w, row[0].z / row[0].w});
        weights.push_back(row[0].w);
    }
    Curve out = makeCurve(p, std::move(points), rows.knots, std::move(weights));
    if (mode == Extension::Natural && have < p) {
        // The knot that was put in to set the last span apart goes again.
        try {
            out = out.withoutKnot(start, p - have, 1e-9 * (sizeOf(out.points) + 1e-300));
        } catch (const std::runtime_error&) {
        }
    }
    return out;
}

Surface extendedAtLastU(const Surface& surface, double delta, Extension mode) {
    const int p = surface.degreeU;
    Surface work = surface;
    const double start = surface.knotsU[idx(surface.countU - 1)];
    const int have = multiplicityBeforeLast(surface.knotsU, p, surface.countU);
    if (mode == Extension::Natural && have < p) work = work.withKnotU(start, p - have);
    Rows rows;
    rows.degree = p;
    rows.knots = work.knotsU;
    for (int i = 0; i < work.countU; ++i) {
        rows.at.emplace_back();
        for (int j = 0; j < work.countV; ++j) {
            const Vec3& q = work.point(i, j);
            const double w = work.weight(i, j);
            rows.at.back().push_back({q.x * w, q.y * w, q.z * w, w});
        }
    }
    stretchLast(rows, delta, mode);
    std::vector<Vec3> points;
    std::vector<double> weights;
    for (const std::vector<H4>& row : rows.at) {
        for (const H4& h : row) {
            points.push_back({h.x / h.w, h.y / h.w, h.z / h.w});
            weights.push_back(h.w);
        }
    }
    Surface out = makeSurface(p, work.degreeV, static_cast<int>(rows.at.size()), work.countV, std::move(points),
                              rows.knots, work.knotsV, std::move(weights));
    if (mode == Extension::Natural && have < p) {
        try {
            out = out.withoutKnotU(start, p - have, 1e-9 * (sizeOf(out.points) + 1e-300));
        } catch (const std::runtime_error&) {
        }
    }
    return out;
}

}  // namespace

Surface offset(const Surface& surface, double distance, const OffsetOptions& options) {
    surface.validate();
    if (options.tolerance < 0.0) bad("nurbs::offset: the tolerance cannot be negative");
    if (distance == 0.0) return surface;
    const double size = sizeOf(surface.points) + std::abs(distance);
    const double tolerance = options.tolerance > 0.0 ? options.tolerance : 1e-6 * size;
    const double rangeU = surface.lastU() - surface.firstU();
    const double rangeV = surface.lastV() - surface.firstV();
    const double least = 1e-9 * (size / rangeU) * (size / rangeV);  // of du x dv, to count as a normal
    const auto target = [&](double u, double v) {
        return surface.at(u, v) + normalNear(surface, u, v, least) * distance;
    };

    for (int per = 2; per <= 64; per *= 2) {
        const Layout lu = layoutFor(surface.knotsU, surface.degreeU, per);
        const Layout lv = layoutFor(surface.knotsV, surface.degreeV, per);
        const Interpolator overU(lu.sites, 3, lu.knots);
        const Interpolator overV(lv.sites, 3, lv.knots);
        const std::size_t nu = lu.sites.size(), nv = lv.sites.size();
        const auto uAt = [&](double x) { return surface.firstU() + rangeU * x; };
        const auto vAt = [&](double x) { return surface.firstV() + rangeV * x; };
        // Over v along each line of points, then over u across the lines.
        std::vector<std::vector<Vec3>> lines(nu);
        for (std::size_t i = 0; i < nu; ++i) {
            std::vector<Vec3> values;
            for (std::size_t j = 0; j < nv; ++j) values.push_back(target(uAt(lu.sites[i]), vAt(lv.sites[j])));
            lines[i] = overV.through(values);
        }
        std::vector<Vec3> points(nu * nv);
        for (std::size_t j = 0; j < nv; ++j) {
            std::vector<Vec3> column;
            for (std::size_t i = 0; i < nu; ++i) column.push_back(lines[i][j]);
            const std::vector<Vec3> fitted = overU.through(column);
            for (std::size_t i = 0; i < nu; ++i) points[i * nv + j] = fitted[i];
        }
        const Surface fitted =
            makeSurface(3, 3, static_cast<int>(nu), static_cast<int>(nv), std::move(points),
                        stretched(lu.knots, surface.firstU(), surface.lastU()),
                        stretched(lv.knots, surface.firstV(), surface.lastV()));
        // Half way between the points it was made to pass through.
        double worst = 0.0;
        for (std::size_t i = 0; i + 1 < nu; ++i) {
            for (std::size_t j = 0; j + 1 < nv; ++j) {
                const double u = uAt(0.5 * (lu.sites[i] + lu.sites[i + 1]));
                const double v = vAt(0.5 * (lv.sites[j] + lv.sites[j + 1]));
                const SurfacePoint e = fitted.evaluate(u, v);
                worst = std::max(worst, (e.p - target(u, v)).length());
                const Vec3 n = cross(e.du, e.dv);
                if (n.length() > least && dot(n, normalNear(surface, u, v, least)) < 0.0) {
                    cannot("nurbs::offset: the distance is more than the surface curves; the offset would "
                           "fold over itself");
                }
            }
        }
        if (worst <= tolerance) return fitted;
    }
    cannot("nurbs::offset: the offset could not be fitted to the tolerance; the surface may have a crease");
}

Curve offset(const Curve& curve, double distance, const Vec3& planeNormal, const OffsetOptions& options) {
    curve.validate();
    if (options.tolerance < 0.0) bad("nurbs::offset: the tolerance cannot be negative");
    if (planeNormal.length() < 1e-300) bad("nurbs::offset: the plane needs a normal");
    if (distance == 0.0) return curve;
    const Vec3 normal = planeNormal.normalized();
    const double size = sizeOf(curve.points) + std::abs(distance);
    const double tolerance = options.tolerance > 0.0 ? options.tolerance : 1e-6 * size;
    const double range = curve.last() - curve.first();
    const auto side = [&](double t) {
        const Vec3 out = cross(curve.tangent(t), normal);
        if (out.length() < 1e-9) cannot("nurbs::offset: the curve runs along the normal of the plane");
        return out.normalized();
    };
    const auto target = [&](double t) { return curve.at(t) + side(t) * distance; };

    for (int per = 2; per <= 256; per *= 2) {
        const Layout layout = layoutFor(curve.knots, curve.degree, per);
        const Interpolator over(layout.sites, 3, layout.knots);
        std::vector<Vec3> values;
        for (const double x : layout.sites) values.push_back(target(curve.first() + range * x));
        const Curve fitted = makeCurve(3, over.through(values), stretched(layout.knots, curve.first(), curve.last()));
        double worst = 0.0;
        for (std::size_t i = 0; i + 1 < layout.sites.size(); ++i) {
            const double t = curve.first() + range * 0.5 * (layout.sites[i] + layout.sites[i + 1]);
            worst = std::max(worst, (fitted.at(t) - target(t)).length());
            if (dot(fitted.derivatives(t, 1)[1], curve.tangent(t)) < 0.0) {
                cannot("nurbs::offset: the distance is more than the curve bends; the offset would turn back "
                       "on itself");
            }
        }
        if (worst <= tolerance) return fitted;
    }
    cannot("nurbs::offset: the offset could not be fitted to the tolerance; the curve may have a corner");
}

Curve extend(const Curve& curve, double length, bool atEnd, Extension mode) {
    curve.validate();
    if (!(length > 0.0)) bad("nurbs::extend: the length must be positive");
    if (!atEnd) {
        const Curve back = extend(curve.reversed(), length, true, mode).reversed();
        return back.reparametrised(curve.first() - (back.last() - curve.last()), curve.last());
    }
    const double speed = curve.derivatives(curve.last(), 1)[1].length();
    if (speed < 1e-300) cannot("nurbs::extend: the curve has no direction at its end");
    return extendedAtEnd(curve, length / speed, mode);
}

Surface extend(const Surface& surface, SurfaceEdge edge, double length, Extension mode) {
    surface.validate();
    if (!(length > 0.0)) bad("nurbs::extend: the length must be positive");
    switch (edge) {
        case SurfaceEdge::LastU: {
            // As fast as the edge moves on average.
            double speed = 0.0;
            for (int j = 0; j <= 8; ++j) {
                const double v = surface.firstV() + (surface.lastV() - surface.firstV()) * j / 8.0;
                speed += surface.evaluate(surface.lastU(), v).du.length() / 9.0;
            }
            if (speed < 1e-300) cannot("nurbs::extend: the surface has no direction across that edge");
            return extendedAtLastU(surface, length / speed, mode);
        }
        case SurfaceEdge::FirstU: {
            const Surface back = extend(surface.reversedU(), SurfaceEdge::LastU, length, mode).reversedU();
            return back.reparametrised(surface.firstU() - (back.lastU() - surface.lastU()), surface.lastU(),
                                       surface.firstV(), surface.lastV());
        }
        case SurfaceEdge::LastV:
            return extend(surface.transposed(), SurfaceEdge::LastU, length, mode).transposed();
        case SurfaceEdge::FirstV:
            return extend(surface.transposed(), SurfaceEdge::FirstU, length, mode).transposed();
    }
    bad("nurbs::extend: there is no such edge");
}

}  // namespace cad::nurbs

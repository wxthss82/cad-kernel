// Surfaces that join two others smoothly: a blend from an edge of one to
// an edge of the other, and the fillet a ball of constant radius leaves
// when it rolls along both.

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

// A point of an edge of a surface, and the direction that leaves the
// surface there: in its tangent plane, square to the edge.
struct Leaving {
    Vec3 p;
    Vec3 out;
};

Leaving leaving(const Surface& s, SurfaceEdge edge, double share) {
    const double u = s.firstU() + (s.lastU() - s.firstU()) * share;
    const double v = s.firstV() + (s.lastV() - s.firstV()) * share;
    SurfacePoint e;
    Vec3 along, out;
    switch (edge) {
        case SurfaceEdge::FirstU:
            e = s.evaluate(s.firstU(), v);
            along = e.dv;
            out = e.du * -1.0;
            break;
        case SurfaceEdge::LastU:
            e = s.evaluate(s.lastU(), v);
            along = e.dv;
            out = e.du;
            break;
        case SurfaceEdge::FirstV:
            e = s.evaluate(u, s.firstV());
            along = e.du;
            out = e.dv * -1.0;
            break;
        case SurfaceEdge::LastV:
            e = s.evaluate(u, s.lastV());
            along = e.du;
            out = e.dv;
            break;
    }
    if (along.length() < 1e-300) cannot("nurbs::blend: an edge shrinks to a point");
    const Vec3 unit = along.normalized();
    out = out - unit * dot(out, unit);
    if (out.length() < 1e-300) cannot("nurbs::blend: a surface has no direction across its edge");
    return {e.p, out.normalized()};
}

}  // namespace

Surface blend(const Surface& a, SurfaceEdge edgeA, const Surface& b, SurfaceEdge edgeB,
              const BlendOptions& options) {
    a.validate();
    b.validate();
    if (!(options.tensionA > 0.0) || !(options.tensionB > 0.0)) bad("nurbs::blend: the tensions must be positive");
    if (options.tolerance < 0.0) bad("nurbs::blend: the tolerance cannot be negative");
    // The second edge may run the other way: whichever keeps its ends
    // nearer to the ends of the first.
    const double straight = (leaving(a, edgeA, 0.0).p - leaving(b, edgeB, 0.0).p).length() +
                            (leaving(a, edgeA, 1.0).p - leaving(b, edgeB, 1.0).p).length();
    const double crossed = (leaving(a, edgeA, 0.0).p - leaving(b, edgeB, 1.0).p).length() +
                           (leaving(a, edgeA, 1.0).p - leaving(b, edgeB, 0.0).p).length();
    const bool turned = crossed < straight;

    // The four rows of a cubic from one edge to the other: it starts along
    // the direction that leaves the first surface and arrives against the
    // one that leaves the second.
    const auto rowsAt = [&](double share) {
        const Leaving from = leaving(a, edgeA, share);
        const Leaving to = leaving(b, edgeB, turned ? 1.0 - share : share);
        const double reach = (to.p - from.p).length() / 3.0;
        return std::vector<Vec3>{from.p, from.p + from.out * (reach * options.tensionA),
                                 to.p + to.out * (reach * options.tensionB), to.p};
    };
    std::vector<Vec3> all = a.points;
    all.insert(all.end(), b.points.begin(), b.points.end());
    const double tolerance = options.tolerance > 0.0 ? options.tolerance : 1e-6 * sizeOf(all);

    for (int count = 9; count <= 513; count = 2 * count - 1) {
        std::vector<double> params;
        for (int i = 0; i < count; ++i) params.push_back(static_cast<double>(i) / (count - 1));
        const Interpolator over(params, 3);
        std::vector<std::vector<Vec3>> values(4);
        for (const double s : params) {
            const std::vector<Vec3> rows = rowsAt(s);
            for (std::size_t r = 0; r < 4; ++r) values[r].push_back(rows[r]);
        }
        std::vector<Curve> fitted;
        for (std::size_t r = 0; r < 4; ++r) fitted.push_back(makeCurve(3, over.through(values[r]), over.knots()));
        double worst = 0.0;
        for (int i = 0; i + 1 < count; ++i) {
            const double s = (i + 0.5) / (count - 1);
            const std::vector<Vec3> rows = rowsAt(s);
            for (std::size_t r = 0; r < 4; ++r) worst = std::max(worst, (fitted[r].at(s) - rows[r]).length());
        }
        if (worst > tolerance) continue;
        std::vector<Vec3> points;
        for (std::size_t i = 0; i < fitted[0].points.size(); ++i) {
            for (std::size_t r = 0; r < 4; ++r) points.push_back(fitted[r].points[i]);
        }
        return makeSurface(3, 3, static_cast<int>(fitted[0].points.size()), 4, std::move(points), over.knots(),
                           {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0});
    }
    cannot("nurbs::blend: the edges could not be followed to the tolerance; one of them may have a corner");
}

namespace {

// What the ball does at one place: where it touches, and the arc between
// as a conic: its ends, the point where the tangents at the ends meet, and
// the weight of that point.
struct Station {
    Vec3 onA, onB, corner, centre;
    double weight = 1.0;
    std::pair<double, double> uvA, uvB;
};

// A ball of one radius rolling on two surfaces.
struct Rolling {
    const Surface& a;
    const Surface& b;
    double radius, towardsA, towardsB, tolerance, size;

    double apart() const { return std::max(1e-9 * size, 1e-3 * radius); }

    Station stationAt(const std::pair<double, double>& uvA, const std::pair<double, double>& uvB, const Vec3& centre) const {
        Station st;
        st.uvA = uvA;
        st.uvB = uvB;
        st.onA = a.at(st.uvA.first, st.uvA.second);
        st.onB = b.at(st.uvB.first, st.uvB.second);
        st.centre = centre;
        const Vec3 toA = st.onA - st.centre, toB = st.onB - st.centre;
        if (toA.length() < 0.5 * radius || toB.length() < 0.5 * radius) {
            cannot("nurbs::fillet: lost the surface under the ball");
        }
        const double cosine = std::clamp(dot(toA.normalized(), toB.normalized()), -1.0, 1.0);
        const double half = 0.5 * std::acos(cosine);
        if (half > 1.5) cannot("nurbs::fillet: the surfaces are too nearly tangent where the ball rolls");
        const Vec3 middle = toA.normalized() + toB.normalized();
        st.weight = std::cos(half);
        st.corner = middle.length() < 1e-12 ? st.onA : st.centre + middle.normalized() * (radius / st.weight);
        return st;
    }

    static Vec3 centreOn(const Surface& surface, double u, double v, double towards) {
        const SurfacePoint here = surface.evaluate(u, v);
        return here.p + here.normal() * towards;
    }

    // The ball set down on the true surfaces with its centre in the plane
    // through `in` across `across`, starting from a guess of where it
    // touches. False when that does not settle, or settles further than
    // `reach` from `in`.
    bool setDown(const Vec3& in, const Vec3& across, std::pair<double, double> uvA, std::pair<double, double> uvB,
                 double reach, Station& out) const {
        const double low[4] = {a.firstU(), a.firstV(), b.firstU(), b.firstV()};
        const double high[4] = {a.lastU(), a.lastV(), b.lastU(), b.lastV()};
        double x[4] = {uvA.first, uvA.second, uvB.first, uvB.second};
        for (int c = 0; c < 4; ++c) x[c] = std::clamp(x[c], low[c], high[c]);
        const auto miss = [&](const double* at, double* f) {
            const Vec3 ca = centreOn(a, at[0], at[1], towardsA), cb = centreOn(b, at[2], at[3], towardsB);
            f[0] = ca.x - cb.x;
            f[1] = ca.y - cb.y;
            f[2] = ca.z - cb.z;
            f[3] = dot((ca + cb) * 0.5 - in, across);
        };
        for (int round = 0; round < 24; ++round) {
            double f[4];
            miss(x, f);
            if (std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2]), std::abs(f[3])}) <= 1e-10 * size) {
                const Vec3 centre = (centreOn(a, x[0], x[1], towardsA) + centreOn(b, x[2], x[3], towardsB)) * 0.5;
                if ((centre - in).length() > reach) return false;
                out = stationAt({x[0], x[1]}, {x[2], x[3]}, centre);
                return true;
            }
            double J[4][5];
            for (int c = 0; c < 4; ++c) {
                double h = 1e-6 * (high[c] - low[c]);
                if (x[c] + h > high[c]) h = -h;
                double moved[4] = {x[0], x[1], x[2], x[3]}, g[4];
                moved[c] += h;
                miss(moved, g);
                for (int r = 0; r < 4; ++r) J[r][c] = (g[r] - f[r]) / h;
            }
            for (int r = 0; r < 4; ++r) J[r][4] = -f[r];
            for (int c = 0; c < 4; ++c) {  // elimination with the largest pivot of the column
                int pivot = c;
                for (int r = c + 1; r < 4; ++r) {
                    if (std::abs(J[r][c]) > std::abs(J[pivot][c])) pivot = r;
                }
                if (!(std::abs(J[pivot][c]) > 1e-14)) return false;
                for (int k = 0; k < 5; ++k) std::swap(J[c][k], J[pivot][k]);
                for (int r = 0; r < 4; ++r) {
                    if (r == c) continue;
                    const double m = J[r][c] / J[c][c];
                    for (int k = c; k < 5; ++k) J[r][k] -= m * J[c][k];
                }
            }
            for (int c = 0; c < 4; ++c) {
                // No further in one go than a fifth of the surface: far from the answer the step is a guess.
                const double step = std::clamp(J[c][4] / J[c][c], -0.2 * (high[c] - low[c]), 0.2 * (high[c] - low[c]));
                x[c] = std::clamp(x[c] + step, low[c], high[c]);
            }
        }
        return false;
    }

    // More stations wherever the ball strays between two of them: it is set
    // down again half way, and that is repeated while it shows. (Halving a
    // stretch quarters how far the contact strays from the chord. Where it
    // does not, something else is the matter, a crease of a surface say,
    // and more stations would not mend it.)
    std::vector<Station> refined(const std::vector<Station>& coarse, bool closed) const {
        const double low[4] = {a.firstU(), a.firstV(), b.firstU(), b.firstV()};
        const double high[4] = {a.lastU(), a.lastV(), b.lastU(), b.lastV()};
        std::vector<Station> stations;
        const auto between = [&](const auto& self, const Station& s0, const Station& s1, int depth, double before) -> void {
            const double chord = (s1.centre - s0.centre).length();
            if (depth >= 8 || chord <= 4.0 * apart()) return;
            const double steps[4] = {s1.uvA.first - s0.uvA.first, s1.uvA.second - s0.uvA.second,
                                     s1.uvB.first - s0.uvB.first, s1.uvB.second - s0.uvB.second};
            for (int c = 0; c < 4; ++c) {
                if (std::abs(steps[c]) > 0.5 * (high[c] - low[c])) return;  // over a seam
            }
            Station half;
            if (!setDown((s0.centre + s1.centre) * 0.5, (s1.centre - s0.centre).normalized(),
                         {0.5 * (s0.uvA.first + s1.uvA.first), 0.5 * (s0.uvA.second + s1.uvA.second)},
                         {0.5 * (s0.uvB.first + s1.uvB.first), 0.5 * (s0.uvB.second + s1.uvB.second)}, 0.5 * chord, half)) {
                return;
            }
            const double sag = std::max({(half.onA - (s0.onA + s1.onA) * 0.5).length(), (half.onB - (s0.onB + s1.onB) * 0.5).length(),
                                         (half.centre - (s0.centre + s1.centre) * 0.5).length()});
            if (sag <= tolerance || sag > 0.6 * before) return;
            self(self, s0, half, depth + 1, sag);
            stations.push_back(half);
            self(self, half, s1, depth + 1, sag);
        };
        for (std::size_t i = 0; i < coarse.size(); ++i) {
            stations.push_back(coarse[i]);
            const bool last = i + 1 == coarse.size();
            if (last && !closed) break;
            between(between, coarse[i], coarse[last ? 0 : i + 1], 0, 1e300);
        }
        return stations;
    }

    // The surface through the arcs at the stations.
    bool through(std::vector<Station> stations, bool closed, Fillet& made) const {
        if (closed && stations.size() > 2) {
            if ((stations.front().centre - stations.back().centre).length() <= apart()) stations.pop_back();
            stations.push_back(stations.front());
        }
        const std::size_t M = stations.size();
        if (M < 2) return false;
        std::vector<double> along(M, 0.0);
        for (std::size_t i = 1; i < M; ++i) {
            along[i] = along[i - 1] + (stations[i].centre - stations[i - 1].centre).length();
        }
        for (double& s : along) s /= along.back();

        // Through some of the stations, and through more until the others
        // are met within the tolerance as well: between every two taken,
        // the one that is missed by most joins them. So the surface gets
        // its spans where the ball's path bends, and few along a straight
        // run.
        std::vector<char> taken(M, 0);
        {
            const std::size_t count = std::min<std::size_t>(M, 9);
            for (std::size_t i = 0; i < count; ++i) taken[count == 1 ? 0 : (i * (M - 1) + (count - 1) / 2) / (count - 1)] = 1;
        }
        for (;;) {
            std::vector<std::size_t> chosen;
            for (std::size_t k = 0; k < M; ++k) {
                if (taken[k]) chosen.push_back(k);
            }
            std::vector<double> params;
            std::vector<Vec3> onA, onB, corner, weight;
            for (const std::size_t k : chosen) {
                params.push_back(along[k]);
                onA.push_back(stations[k].onA);
                onB.push_back(stations[k].onB);
                corner.push_back(stations[k].corner * stations[k].weight);
                weight.push_back({stations[k].weight, 0.0, 0.0});
            }
            const int degree = std::min(3, static_cast<int>(params.size()) - 1);
            const Interpolator over(params, degree);
            const Curve rowA = makeCurve(degree, over.through(onA), over.knots());
            const Curve rowB = makeCurve(degree, over.through(onB), over.knots());
            const Curve rowCorner = makeCurve(degree, over.through(corner), over.knots());
            const Curve rowWeight = makeCurve(degree, over.through(weight), over.knots());
            bool more = false;
            for (std::size_t c = 0; c + 1 < chosen.size(); ++c) {
                double worst = tolerance;
                std::size_t at = M;
                for (std::size_t k = chosen[c] + 1; k < chosen[c + 1]; ++k) {
                    const double w = rowWeight.at(along[k]).x;
                    const double miss = std::max({(rowA.at(along[k]) - stations[k].onA).length(),
                                                  (rowB.at(along[k]) - stations[k].onB).length(),
                                                  w > 1e-9 ? (rowCorner.at(along[k]) * (1.0 / w) - stations[k].corner).length()
                                                           : 1e300});
                    if (miss > worst) {
                        worst = miss;
                        at = k;
                    }
                }
                if (at < M) {
                    taken[at] = 1;
                    more = true;
                }
            }
            if (more) continue;
            std::vector<Vec3> points;
            std::vector<double> weights;
            for (std::size_t i = 0; i < rowA.points.size(); ++i) {
                const double w = rowWeight.points[i].x;
                if (!(w > 1e-9)) cannot("nurbs::fillet: the arc of the ball could not be fitted");
                points.push_back(rowA.points[i]);
                points.push_back(rowCorner.points[i] * (1.0 / w));
                points.push_back(rowB.points[i]);
                weights.insert(weights.end(), {1.0, w, 1.0});
            }
            made.surface = makeSurface(degree, 2, static_cast<int>(rowA.points.size()), 3, std::move(points),
                                       over.knots(), {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, std::move(weights));
            made.closed = closed;
            made.onA.clear();
            made.onB.clear();
            made.uvA.clear();
            made.uvB.clear();
            for (const Station& st : stations) {
                made.onA.push_back(st.onA);
                made.onB.push_back(st.onB);
                made.uvA.push_back(st.uvA);
                made.uvB.push_back(st.uvB);
            }
            return true;
        }
    }
};

Rolling rollingOn(const Surface& a, const Surface& b, double radius, const FilletOptions& options) {
    a.validate();
    b.validate();
    if (!(radius > 0.0)) bad("nurbs::fillet: the radius must be positive");
    if (options.tolerance < 0.0) bad("nurbs::fillet: the tolerance cannot be negative");
    std::vector<Vec3> all = a.points;
    all.insert(all.end(), b.points.begin(), b.points.end());
    const double size = sizeOf(all);
    return {a, b, radius, options.flipA ? -radius : radius, options.flipB ? -radius : radius,
            options.tolerance > 0.0 ? options.tolerance : 1e-5 * size, size};
}

}  // namespace

std::vector<Fillet> fillet(const Surface& a, const Surface& b, double radius, const FilletOptions& options) {
    const Rolling rolling = rollingOn(a, b, radius, options);

    // The centre of the ball keeps the radius away from both surfaces: it
    // runs along where their offsets meet. The offsets have the parameters
    // of the surfaces, so every point of that curve says where the ball
    // touches.
    OffsetOptions offsetOptions;
    offsetOptions.tolerance = 0.25 * rolling.tolerance;
    const Surface awayA = offset(a, rolling.towardsA, offsetOptions);
    const Surface awayB = offset(b, rolling.towardsB, offsetOptions);
    SectionOptions sectionOptions;
    sectionOptions.tolerance = rolling.tolerance;
    const std::vector<IntersectionCurve> spines = intersect(awayA, awayB, sectionOptions);

    std::vector<Fillet> fillets;
    for (const IntersectionCurve& spine : spines) {
        std::vector<Station> coarse;
        for (std::size_t i = 0; i < spine.points.size(); ++i) {
            // Stations almost on top of each other are left out: the
            // curves through them would swing between them and the next.
            if (!coarse.empty() && (spine.points[i] - coarse.back().centre).length() <= rolling.apart()) continue;
            coarse.push_back(rolling.stationAt(spine.uvA[i], spine.uvB[i], spine.points[i]));
        }
        // The spine follows the centre of the ball closely, but where the
        // ball touches can stray between two stations all the same (round a
        // tight bend of a surface).
        Fillet made;
        if (rolling.through(rolling.refined(coarse, spine.closed), spine.closed, made)) fillets.push_back(std::move(made));
    }
    return fillets;
}

Fillet fillet(const Surface& a, const Surface& b, double radius, const std::vector<FilletSeed>& seeds, bool closed,
              const FilletOptions& options) {
    const Rolling rolling = rollingOn(a, b, radius, options);
    if (seeds.size() < (closed ? 3u : 2u)) bad("nurbs::fillet: too few places to set the ball down");
    std::vector<Station> coarse;
    for (const FilletSeed& seed : seeds) {
        if (!(seed.across.length() > 0.0)) bad("nurbs::fillet: a place to set the ball down has no direction");
        Station st;
        const double within = seed.within > 0.0 ? seed.within : 8.0 * radius;
        bool down = rolling.setDown(seed.in, seed.across.normalized(), seed.uvA, seed.uvB, within, st);
        if (!down) {
            // From the nearest points of the surfaces instead (the guess may
            // have been across a seam from where the ball touches).
            down = rolling.setDown(seed.in, seed.across.normalized(), a.closestParameters(seed.in),
                                   b.closestParameters(seed.in), within, st);
        }
        if (!down) continue;
        if (!coarse.empty() && (st.centre - coarse.back().centre).length() <= rolling.apart()) continue;
        // The ball goes forward along the line. Where the line is known
        // only roughly (few points round a bend), a plane across it can be
        // so far askew that the ball comes down behind where it was: that
        // place is left out, and the stretch is filled in afterwards.
        if (!coarse.empty() && dot(st.centre - coarse.back().centre, seed.across) <= 0.0) continue;
        coarse.push_back(st);
    }
    if (2 * coarse.size() < seeds.size() || coarse.size() < (closed ? 3u : 2u)) {
        cannot("nurbs::fillet: a ball of that radius cannot be set down along the line (the radius is too large, or a surface ends too soon)");
    }
    Fillet made;
    if (!rolling.through(rolling.refined(coarse, closed), closed, made)) cannot("nurbs::fillet: the ball does not roll along the line");
    return made;
}

}  // namespace cad::nurbs

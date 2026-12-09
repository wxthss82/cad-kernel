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

std::vector<Fillet> fillet(const Surface& a, const Surface& b, double radius, const FilletOptions& options) {
    a.validate();
    b.validate();
    if (!(radius > 0.0)) bad("nurbs::fillet: the radius must be positive");
    if (options.tolerance < 0.0) bad("nurbs::fillet: the tolerance cannot be negative");
    std::vector<Vec3> all = a.points;
    all.insert(all.end(), b.points.begin(), b.points.end());
    const double size = sizeOf(all);
    const double tolerance = options.tolerance > 0.0 ? options.tolerance : 1e-5 * size;
    const double towardsA = options.flipA ? -radius : radius;
    const double towardsB = options.flipB ? -radius : radius;

    // The centre of the ball keeps the radius away from both surfaces: it
    // runs along where their offsets meet. The offsets have the parameters
    // of the surfaces, so every point of that curve says where the ball
    // touches.
    OffsetOptions offsetOptions;
    offsetOptions.tolerance = 0.25 * tolerance;
    const Surface awayA = offset(a, towardsA, offsetOptions);
    const Surface awayB = offset(b, towardsB, offsetOptions);
    SectionOptions sectionOptions;
    sectionOptions.tolerance = tolerance;
    const std::vector<IntersectionCurve> spines = intersect(awayA, awayB, sectionOptions);

    std::vector<Fillet> fillets;
    for (const IntersectionCurve& spine : spines) {
        // What the ball does at each point of the spine: where it touches,
        // and the arc between as a conic: its ends, the point where the
        // tangents at the ends meet, and the weight of that point.
        struct Station {
            Vec3 onA, onB, corner, centre;
            double weight = 1.0;
            std::pair<double, double> uvA, uvB;
        };
        std::vector<Station> stations;
        for (std::size_t i = 0; i < spine.points.size(); ++i) {
            Station st;
            st.uvA = spine.uvA[i];
            st.uvB = spine.uvB[i];
            st.onA = a.at(st.uvA.first, st.uvA.second);
            st.onB = b.at(st.uvB.first, st.uvB.second);
            st.centre = spine.points[i];
            const Vec3 toA = st.onA - st.centre, toB = st.onB - st.centre;
            if (toA.length() < 0.5 * radius || toB.length() < 0.5 * radius) {
                cannot("nurbs::fillet: lost the surface under the ball");
            }
            const double cosine = std::clamp(dot(toA.normalized(), toB.normalized()), -1.0, 1.0);
            const double half = 0.5 * std::acos(cosine);
            if (half > 1.5) cannot("nurbs::fillet: the surfaces are too nearly tangent where the ball rolls");
            const Vec3 middle = toA.normalized() + toB.normalized();
            st.weight = std::cos(half);
            st.corner = middle.length() < 1e-12 ? st.onA
                                                : st.centre + middle.normalized() * (radius / st.weight);
            if (!stations.empty() && (st.centre - stations.back().centre).length() <= 1e-9 * size) continue;
            stations.push_back(st);
        }
        if (spine.closed && stations.size() > 2) {
            if ((stations.front().centre - stations.back().centre).length() <= 1e-9 * size) stations.pop_back();
            stations.push_back(stations.front());
        }
        const std::size_t M = stations.size();
        if (M < 2) continue;
        std::vector<double> along(M, 0.0);
        for (std::size_t i = 1; i < M; ++i) {
            along[i] = along[i - 1] + (stations[i].centre - stations[i - 1].centre).length();
        }
        for (double& s : along) s /= along.back();

        // Through some of the stations, and through more until the others
        // are met within the tolerance as well.
        for (std::size_t count = std::min<std::size_t>(M, 9);; count = std::min(M, 2 * count - 1)) {
            std::vector<std::size_t> chosen;
            for (std::size_t i = 0; i < count; ++i) {
                const std::size_t k = count == 1 ? 0 : (i * (M - 1) + (count - 1) / 2) / (count - 1);
                if (chosen.empty() || k > chosen.back()) chosen.push_back(k);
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
            double worst = 0.0;
            for (std::size_t k = 0; k < M; ++k) {
                const double w = rowWeight.at(along[k]).x;
                worst = std::max({worst, (rowA.at(along[k]) - stations[k].onA).length(),
                                  (rowB.at(along[k]) - stations[k].onB).length(),
                                  w > 1e-9 ? (rowCorner.at(along[k]) * (1.0 / w) - stations[k].corner).length()
                                           : 1e300});
            }
            if (worst > tolerance && chosen.size() < M) continue;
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
            Fillet made;
            made.surface = makeSurface(degree, 2, static_cast<int>(rowA.points.size()), 3, std::move(points),
                                       over.knots(), {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, std::move(weights));
            made.closed = spine.closed;
            for (const Station& st : stations) {
                made.onA.push_back(st.onA);
                made.onB.push_back(st.onB);
                made.uvA.push_back(st.uvA);
                made.uvB.push_back(st.uvB);
            }
            fillets.push_back(std::move(made));
            break;
        }
    }
    return fillets;
}

}  // namespace cad::nurbs

// Surfaces through a network of curves: Gordon's construction, of which the
// Coons patch between four curves is the smallest case.
//
// With profiles running one way and guides the other, the surface is
//   (the surface through the profiles) + (the surface through the guides)
//   - (the surface through the points where they cross),
// all three interpolated at the same parameters, so that what the first two
// each get wrong the third takes away.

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

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }
[[noreturn]] void cannot(const std::string& message) { throw std::runtime_error(message); }

using fit::idx;
using fit::Interpolator;

// ---- one parameter for many curves

// A smooth map through increasing points that never turns back (Fritsch and
// Carlson's monotone cubic).
class Monotone {
public:
    Monotone(std::vector<double> x, std::vector<double> y) : x_(std::move(x)), y_(std::move(y)) {
        const std::size_t n = x_.size();
        std::vector<double> d(n - 1);
        for (std::size_t i = 0; i + 1 < n; ++i) d[i] = (y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i]);
        m_.assign(n, 0.0);
        m_.front() = d.front();
        m_.back() = d.back();
        for (std::size_t i = 1; i + 1 < n; ++i) {
            if (d[i - 1] * d[i] <= 0.0) continue;
            const double h0 = x_[i] - x_[i - 1], h1 = x_[i + 1] - x_[i];
            const double w1 = 2.0 * h1 + h0, w2 = h1 + 2.0 * h0;
            m_[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i]);
        }
    }

    double at(double x) const {
        std::size_t i = 0;
        while (i + 2 < x_.size() && x > x_[i + 1]) ++i;
        const double h = x_[i + 1] - x_[i];
        const double s = std::clamp((x - x_[i]) / h, 0.0, 1.0);
        const double s2 = s * s, s3 = s2 * s;
        return (2.0 * s3 - 3.0 * s2 + 1.0) * y_[i] + (s3 - 2.0 * s2 + s) * h * m_[i] +
               (-2.0 * s3 + 3.0 * s2) * y_[i + 1] + (s3 - s2) * h * m_[i + 1];
    }

private:
    std::vector<double> x_, y_, m_;
};

// Where two curves cross: by going from each to the nearest point of the
// other in turn. False when they stay further apart than the tolerance.
bool crossing(const Curve& c, const Curve& d, double tolerance, double& a, double& b) {
    double nearest = 1e300;
    for (int i = 0; i <= 48; ++i) {
        const double t = c.first() + (c.last() - c.first()) * i / 48.0;
        const Vec3 p = c.at(t);
        const double s = d.closestParameter(p);
        const double distance = (d.at(s) - p).length();
        if (distance < nearest) {
            nearest = distance;
            a = t;
            b = s;
        }
    }
    for (int step = 0; step < 200; ++step) {
        const double a1 = c.closestParameter(d.at(b));
        const double b1 = d.closestParameter(c.at(a1));
        const double moved =
            std::abs(a1 - a) / (c.last() - c.first()) + std::abs(b1 - b) / (d.last() - d.first());
        a = a1;
        b = b1;
        if (moved < 1e-14) break;
    }
    return (c.at(a) - d.at(b)).length() <= tolerance;
}

// The curves of one family over one parameter 0..1, with one degree and one
// knot vector, such that every one of them meets crossing l at x[l].
// `t[k][l]` is where curve k meets crossing l, increasing in l. Curves that
// already agree are kept as they are; the others are drawn again through
// `samples` points between neighbouring crossings, and through twice as
// many as long as that leaves them further than `fit` from the originals.
std::vector<Curve> aligned(const std::vector<Curve>& curves, const std::vector<std::vector<double>>& t,
                           int samples, double fit, std::vector<double>& x) {
    const std::size_t K = curves.size();
    const std::size_t L = t.front().size();
    bool exact = true;
    std::vector<std::vector<double>> part(K, std::vector<double>(L));
    for (std::size_t k = 0; k < K; ++k) {
        const Curve& c = curves[k];
        const double range = c.last() - c.first();
        exact = exact && !c.rational() && std::abs(t[k].front() - c.first()) <= 1e-9 * range &&
                std::abs(t[k].back() - c.last()) <= 1e-9 * range;
        for (std::size_t l = 0; l < L; ++l) {
            part[k][l] = (t[k][l] - t[k].front()) / (t[k].back() - t[k].front());
            exact = exact && std::abs(part[k][l] - part[0][l]) <= 1e-9;
        }
    }
    if (exact) {
        x = part[0];
        x.front() = 0.0;
        x.back() = 1.0;
        std::vector<Curve> same;
        for (const Curve& c : curves) same.push_back(c.reparametrised(0.0, 1.0));
        return compatible(same);
    }
    // Each crossing at the average of how far along the curves it is.
    x.assign(L, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
        const double whole = curves[k].length(t[k].front(), t[k].back());
        for (std::size_t l = 0; l < L; ++l) {
            x[l] += curves[k].length(t[k].front(), t[k][l]) / whole / static_cast<double>(K);
        }
    }
    x.front() = 0.0;
    x.back() = 1.0;
    for (std::size_t l = 0; l + 1 < L; ++l) {
        if (x[l + 1] - x[l] < 1e-9) cannot("nurbs::gordon: two crossings of the network fall together");
    }
    std::vector<Monotone> where;
    for (std::size_t k = 0; k < K; ++k) where.emplace_back(x, t[k]);
    for (int count = samples;; count *= 2) {
        std::vector<double> params;
        for (std::size_t l = 0; l + 1 < L; ++l) {
            for (int s = 0; s < count; ++s) params.push_back(x[l] + (x[l + 1] - x[l]) * s / count);
        }
        params.push_back(1.0);
        const Interpolator through(params, std::min(3, static_cast<int>(params.size()) - 1));
        std::vector<Curve> drawn;
        double worst = 0.0;
        for (std::size_t k = 0; k < K; ++k) {
            std::vector<Vec3> values;
            for (const double u : params) values.push_back(curves[k].at(where[k].at(u)));
            drawn.push_back(makeCurve(through.degree(), through.through(values), through.knots()));
            // Furthest off half way between the points it goes through.
            for (std::size_t i = 0; i + 1 < params.size(); ++i) {
                const double u = 0.5 * (params[i] + params[i + 1]);
                const Vec3 p = drawn.back().at(u);
                worst = std::max(worst, (curves[k].at(curves[k].closestParameter(p)) - p).length());
            }
        }
        if (worst <= fit || count >= 256) return drawn;
    }
}

// ---- three surfaces with one set of knots

// The knots of both lists, each as often as in the one that has it more.
std::vector<double> bothKnots(const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> out;
    std::size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        if (j == b.size() || (i < a.size() && a[i] < b[j] - 1e-10)) {
            out.push_back(a[i++]);
        } else if (i == a.size() || b[j] < a[i] - 1e-10) {
            out.push_back(b[j++]);
        } else {
            out.push_back(a[i]);
            ++i;
            ++j;
        }
    }
    return out;
}

// The knots of `want` that `have` lacks.
std::vector<double> lacking(const std::vector<double>& have, const std::vector<double>& want) {
    std::vector<double> out;
    std::size_t i = 0;
    for (const double k : want) {
        while (i < have.size() && have[i] < k - 1e-10) ++i;
        if (i < have.size() && std::abs(have[i] - k) <= 1e-10) {
            ++i;
        } else {
            out.push_back(k);
        }
    }
    return out;
}

Surface raised(Surface s, int degreeU, int degreeV) {
    if (s.degreeU < degreeU) s = s.elevatedU(degreeU - s.degreeU);
    if (s.degreeV < degreeV) s = s.elevatedV(degreeV - s.degreeV);
    return s;
}

Surface withKnots(Surface s, const std::vector<double>& knotsU, const std::vector<double>& knotsV) {
    const std::vector<double> u = lacking(s.knotsU, knotsU);
    if (!u.empty()) s = s.refinedU(u);
    const std::vector<double> v = lacking(s.knotsV, knotsV);
    if (!v.empty()) s = s.refinedV(v);
    return s;
}

double sizeOfAll(const std::vector<Curve>& a, const std::vector<Curve>& b) {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (const std::vector<Curve>* family : {&a, &b}) {
        for (const Curve& c : *family) {
            for (const Vec3& p : c.points) {
                low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
                high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
            }
        }
    }
    return (high - low).length();
}

}  // namespace

CurveNetwork gordonNetwork(const std::vector<Curve>& profilesIn, const std::vector<Curve>& guidesIn,
                           const NetworkOptions& options) {
    if (profilesIn.size() < 2 || guidesIn.size() < 2) {
        bad("nurbs::gordon: a network needs at least two curves each way");
    }
    if (options.samples < 3) bad("nurbs::gordon: at least three samples between crossings");
    if (options.tolerance < 0.0 || options.fit < 0.0) bad("nurbs::gordon: a tolerance cannot be negative");
    std::vector<Curve> profiles = profilesIn;
    std::vector<Curve> guides = guidesIn;
    for (const Curve& c : profiles) c.validate();
    for (const Curve& c : guides) c.validate();
    const std::size_t K = profiles.size();
    const std::size_t L = guides.size();
    const double size = sizeOfAll(profiles, guides);
    const double tolerance = options.tolerance > 0.0 ? options.tolerance : 1e-6 * size;
    const double fit = options.fit > 0.0 ? options.fit : 1e-5 * size;

    // Where every profile crosses every guide.
    std::vector<std::vector<double>> onProfile(K, std::vector<double>(L));
    std::vector<std::vector<double>> onGuide(L, std::vector<double>(K));
    for (std::size_t k = 0; k < K; ++k) {
        for (std::size_t l = 0; l < L; ++l) {
            if (!crossing(profiles[k], guides[l], tolerance, onProfile[k][l], onGuide[l][k])) {
                cannot("nurbs::gordon: profile " + std::to_string(k) + " and guide " + std::to_string(l) +
                       " do not meet");
            }
        }
    }
    // Every curve runs the way its family is listed: turned round if not.
    const auto inOrder = [](std::vector<Curve>& curves, std::vector<std::vector<double>>& t, const char* what) {
        for (std::size_t k = 0; k < curves.size(); ++k) {
            const double range = curves[k].last() - curves[k].first();
            bool up = true, down = true;
            for (std::size_t l = 0; l + 1 < t[k].size(); ++l) {
                up = up && t[k][l + 1] - t[k][l] > 1e-9 * range;
                down = down && t[k][l] - t[k][l + 1] > 1e-9 * range;
            }
            if (down) {
                for (double& value : t[k]) value = curves[k].first() + curves[k].last() - value;
                curves[k] = curves[k].reversed();
            } else if (!up) {
                cannot(std::string("nurbs::gordon: a ") + what +
                       " does not meet the curves of the other family in the order they are given");
            }
        }
    };
    inOrder(profiles, onProfile, "profile");
    inOrder(guides, onGuide, "guide");

    CurveNetwork net;
    const std::vector<Curve> along = aligned(profiles, onProfile, options.samples, fit, net.guideU);
    const std::vector<Curve> across = aligned(guides, onGuide, options.samples, fit, net.profileV);
    const std::vector<double>& us = net.guideU;
    const std::vector<double>& vs = net.profileV;
    const Interpolator overU(us, std::min(3, static_cast<int>(L) - 1));
    const Interpolator overV(vs, std::min(3, static_cast<int>(K) - 1));

    // Through the profiles: each row of their control points interpolated over v.
    const int n = static_cast<int>(along.front().points.size());
    std::vector<Vec3> first(idx(n) * K);
    for (int i = 0; i < n; ++i) {
        std::vector<Vec3> column;
        for (const Curve& c : along) column.push_back(c.points[idx(i)]);
        const std::vector<Vec3> fitted = overV.through(column);
        for (std::size_t j = 0; j < K; ++j) first[idx(i) * K + j] = fitted[j];
    }
    Surface s1 = makeSurface(along.front().degree, overV.degree(), n, static_cast<int>(K), first,
                             along.front().knots, overV.knots());

    // Through the guides: the same over u.
    const int m = static_cast<int>(across.front().points.size());
    std::vector<Vec3> second(L * idx(m));
    for (int j = 0; j < m; ++j) {
        std::vector<Vec3> row;
        for (const Curve& c : across) row.push_back(c.points[idx(j)]);
        const std::vector<Vec3> fitted = overU.through(row);
        for (std::size_t i = 0; i < L; ++i) second[i * idx(m) + idx(j)] = fitted[i];
    }
    Surface s2 = makeSurface(overU.degree(), across.front().degree, static_cast<int>(L), m, second,
                             overU.knots(), across.front().knots);

    // Through the crossings: over u for each profile, then over v.
    std::vector<std::vector<Vec3>> rows(K);
    for (std::size_t k = 0; k < K; ++k) {
        std::vector<Vec3> values;
        for (std::size_t l = 0; l < L; ++l) values.push_back((along[k].at(us[l]) + across[l].at(vs[k])) * 0.5);
        rows[k] = overU.through(values);
    }
    std::vector<Vec3> third(L * K);
    for (std::size_t i = 0; i < L; ++i) {
        std::vector<Vec3> column;
        for (std::size_t k = 0; k < K; ++k) column.push_back(rows[k][i]);
        const std::vector<Vec3> fitted = overV.through(column);
        for (std::size_t j = 0; j < K; ++j) third[i * K + j] = fitted[j];
    }
    Surface s3 = makeSurface(overU.degree(), overV.degree(), static_cast<int>(L), static_cast<int>(K), third,
                             overU.knots(), overV.knots());

    // All three with the same degrees and knots; then point by point.
    const int degreeU = std::max(s1.degreeU, s2.degreeU);
    const int degreeV = std::max(s1.degreeV, s2.degreeV);
    s1 = raised(std::move(s1), degreeU, degreeV);
    s2 = raised(std::move(s2), degreeU, degreeV);
    s3 = raised(std::move(s3), degreeU, degreeV);
    const std::vector<double> knotsU = bothKnots(bothKnots(s1.knotsU, s2.knotsU), s3.knotsU);
    const std::vector<double> knotsV = bothKnots(bothKnots(s1.knotsV, s2.knotsV), s3.knotsV);
    s1 = withKnots(std::move(s1), knotsU, knotsV);
    s2 = withKnots(std::move(s2), knotsU, knotsV);
    s3 = withKnots(std::move(s3), knotsU, knotsV);
    if (s1.points.size() != s2.points.size() || s1.points.size() != s3.points.size()) {
        cannot("nurbs::gordon: the three surfaces could not be brought to the same knots");
    }
    std::vector<Vec3> points(s1.points.size());
    for (std::size_t i = 0; i < points.size(); ++i) points[i] = s1.points[i] + s2.points[i] - s3.points[i];
    net.surface = makeSurface(degreeU, degreeV, s1.countU, s1.countV, std::move(points), s1.knotsU, s1.knotsV);
    return net;
}

Surface gordon(const std::vector<Curve>& profiles, const std::vector<Curve>& guides,
               const NetworkOptions& options) {
    return gordonNetwork(profiles, guides, options).surface;
}

Surface coons(const Curve& bottom, const Curve& top, const Curve& left, const Curve& right,
              const NetworkOptions& options) {
    return gordonNetwork({bottom, top}, {left, right}, options).surface;
}

}  // namespace cad::nurbs

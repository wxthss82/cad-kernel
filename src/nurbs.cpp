// NURBS curves and surfaces.
//
// Everything is computed on homogeneous control points (w x, w y, w z, w):
// there a rational curve is an ordinary B-spline, and knot insertion, degree
// elevation, interpolation and the tensor-product rules apply unchanged.
// The basis functions follow Piegl and Tiller, "The NURBS Book".

#include "cad/nurbs.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace cad::nurbs {

namespace {

using H4 = std::array<double, 4>;

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }
[[noreturn]] void cannot(const std::string& message) { throw std::runtime_error(message); }

std::size_t idx(int i) { return static_cast<std::size_t>(i); }
int count(const std::vector<Vec3>& v) { return static_cast<int>(v.size()); }

H4 lift(const Vec3& p, double w) { return {p.x * w, p.y * w, p.z * w, w}; }
Vec3 xyz(const H4& h) { return {h[0], h[1], h[2]}; }
void addScaled(H4& sum, const H4& h, double s) {
    for (std::size_t c = 0; c < 4; ++c) sum[c] += h[c] * s;
}

Vec3 anySquareTo(const Vec3& d) {
    const Vec3 other = std::abs(d.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    return cross(other, d).normalized();
}

double sizeOf(const std::vector<Vec3>& points) {
    AABB box;
    for (const Vec3& p : points) box.expand(p);
    return std::max(1e-300, box.valid ? box.size().length() : 0.0);
}

// ---------------------------------------------------------------- knots and basis

void checkKnots(const std::vector<double>& U, int p, int n, const std::string& who) {
    if (p < 1) bad(who + "the degree must be 1 or more");
    if (n < p + 1) bad(who + "a degree of " + std::to_string(p) + " needs " + std::to_string(p + 1) +
                       " or more control points");
    if (U.size() != idx(n + p + 1)) {
        bad(who + std::to_string(n) + " control points of degree " + std::to_string(p) + " need " +
            std::to_string(n + p + 1) + " knots, not " + std::to_string(U.size()));
    }
    for (std::size_t i = 0; i < U.size(); ++i) {
        if (!std::isfinite(U[i])) bad(who + "a knot is not a number");
        if (i > 0 && U[i] < U[i - 1]) bad(who + "the knots must not decrease");
    }
    if (U[idx(p)] != U[0] || U[idx(n)] != U.back()) {
        bad(who + "the first and the last knot must each be repeated degree + 1 times");
    }
    if (!(U.back() > U[0])) bad(who + "the knots span no range");
    for (int i = 1; i < n; ++i) {
        if (!(U[idx(i + p)] > U[idx(i)])) {
            bad(who + "a knot is repeated more than `degree` times");
        }
    }
}

double clampTo(double t, const std::vector<double>& U) {
    return std::min(std::max(t, U.front()), U.back());
}

// The index k with U[k] <= t < U[k + 1] (the last stretch for t at the end).
int findSpan(const std::vector<double>& U, int p, int n, double t) {
    if (t >= U[idx(n)]) return n - 1;
    if (t <= U[idx(p)]) return p;
    return static_cast<int>(std::upper_bound(U.begin() + p, U.begin() + n + 1, t) - U.begin()) - 1;
}

// The basis functions that are not zero on a span and their derivatives:
// result[k][j] is the k-th derivative of N(span - p + j).
std::vector<std::vector<double>> dersBasis(int span, double t, int p, int nd,
                                           const std::vector<double>& U) {
    std::vector<std::vector<double>> ndu(idx(p + 1), std::vector<double>(idx(p + 1), 0.0));
    std::vector<double> left(idx(p + 1), 0.0);
    std::vector<double> right(idx(p + 1), 0.0);
    ndu[0][0] = 1.0;
    for (int j = 1; j <= p; ++j) {
        left[idx(j)] = t - U[idx(span + 1 - j)];
        right[idx(j)] = U[idx(span + j)] - t;
        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            ndu[idx(j)][idx(r)] = right[idx(r + 1)] + left[idx(j - r)];
            const double temp = ndu[idx(r)][idx(j - 1)] / ndu[idx(j)][idx(r)];
            ndu[idx(r)][idx(j)] = saved + right[idx(r + 1)] * temp;
            saved = left[idx(j - r)] * temp;
        }
        ndu[idx(j)][idx(j)] = saved;
    }
    std::vector<std::vector<double>> ders(idx(nd + 1), std::vector<double>(idx(p + 1), 0.0));
    for (int j = 0; j <= p; ++j) ders[0][idx(j)] = ndu[idx(j)][idx(p)];
    const int top = std::min(nd, p);
    std::vector<std::vector<double>> a(2, std::vector<double>(idx(p + 1), 0.0));
    for (int r = 0; r <= p; ++r) {
        std::size_t s1 = 0;
        std::size_t s2 = 1;
        a[0][0] = 1.0;
        for (int k = 1; k <= top; ++k) {
            double d = 0.0;
            const int rk = r - k;
            const int pk = p - k;
            if (r >= k) {
                a[s2][0] = a[s1][0] / ndu[idx(pk + 1)][idx(rk)];
                d = a[s2][0] * ndu[idx(rk)][idx(pk)];
            }
            const int j1 = rk >= -1 ? 1 : -rk;
            const int j2 = r - 1 <= pk ? k - 1 : p - r;
            for (int j = j1; j <= j2; ++j) {
                a[s2][idx(j)] = (a[s1][idx(j)] - a[s1][idx(j - 1)]) / ndu[idx(pk + 1)][idx(rk + j)];
                d += a[s2][idx(j)] * ndu[idx(rk + j)][idx(pk)];
            }
            if (r <= pk) {
                a[s2][idx(k)] = -a[s1][idx(k - 1)] / ndu[idx(pk + 1)][idx(r)];
                d += a[s2][idx(k)] * ndu[idx(r)][idx(pk)];
            }
            ders[idx(k)][idx(r)] = d;
            std::swap(s1, s2);
        }
    }
    double factor = p;
    for (int k = 1; k <= top; ++k) {
        for (int j = 0; j <= p; ++j) ders[idx(k)][idx(j)] *= factor;
        factor *= p - k;
    }
    return ders;
}

// Each distinct knot with the number of times it occurs.
std::vector<std::pair<double, int>> distinctKnots(const std::vector<double>& U) {
    const double tol = 1e-12 * std::max(1.0, U.back() - U.front());
    std::vector<std::pair<double, int>> out;
    for (const double u : U) {
        if (!out.empty() && u - out.back().first <= tol) {
            ++out.back().second;
        } else {
            out.push_back({u, 1});
        }
    }
    return out;
}

// The ends of the stretches between different knots.
std::vector<double> breaks(const std::vector<double>& U) {
    std::vector<double> out;
    for (const std::pair<double, int>& k : distinctKnots(U)) out.push_back(k.first);
    return out;
}

// ---------------------------------------------------------------- homogeneous curves

std::vector<H4> lifted(const Curve& c) {
    std::vector<H4> out;
    for (std::size_t i = 0; i < c.points.size(); ++i) out.push_back(lift(c.points[i], c.weights[i]));
    return out;
}

Curve lowered(int degree, const std::vector<H4>& Pw, std::vector<double> knots) {
    Curve c;
    c.degree = degree;
    c.knots = std::move(knots);
    for (const H4& h : Pw) {
        if (!(h[3] > 0.0)) cannot("nurbs: the result would have a weight that is not positive");
        c.points.push_back(xyz(h) / h[3]);
        c.weights.push_back(h[3]);
    }
    return c;
}

H4 pointH(int p, const std::vector<double>& U, const std::vector<H4>& Pw, double t) {
    const int n = static_cast<int>(Pw.size());
    const int span = findSpan(U, p, n, t);
    const std::vector<double> N = dersBasis(span, t, p, 0, U)[0];
    H4 sum{};
    for (int j = 0; j <= p; ++j) addScaled(sum, Pw[idx(span - p + j)], N[idx(j)]);
    return sum;
}

// One more knot at t, which must lie inside the range; a knot within
// rounding of t is repeated instead.
void insertOnce(int p, std::vector<double>& U, std::vector<H4>& Pw, double t) {
    const double tol = 1e-12 * std::max(1.0, U.back() - U.front());
    int present = 0;
    for (const double u : U) {
        if (std::abs(u - t) <= tol) {
            if (present == 0) t = u;
            ++present;
        }
    }
    if (present >= p) bad("nurbs: a knot cannot be repeated more than `degree` times");
    const int n = static_cast<int>(Pw.size());
    const int k = findSpan(U, p, n, t);
    std::vector<H4> Q(Pw.size() + 1);
    for (int i = 0; i <= n; ++i) {
        if (i <= k - p) {
            Q[idx(i)] = Pw[idx(i)];
        } else if (i > k) {
            Q[idx(i)] = Pw[idx(i - 1)];
        } else {
            const double a = (t - U[idx(i)]) / (U[idx(i + p)] - U[idx(i)]);
            H4 h{};
            addScaled(h, Pw[idx(i)], a);
            addScaled(h, Pw[idx(i - 1)], 1.0 - a);
            Q[idx(i)] = h;
        }
    }
    U.insert(U.begin() + k + 1, t);
    Pw = std::move(Q);
}

void requireInside(const std::vector<double>& U, double t, const char* what) {
    const double tol = 1e-12 * std::max(1.0, U.back() - U.front());
    if (!(t > U.front() + tol && t < U.back() - tol)) {
        bad(std::string("nurbs: ") + what + " needs a parameter strictly inside the range");
    }
}

// Solves A x = b for several right-hand sides at once; A is n by n, row by
// row, and is destroyed.
void solve(std::vector<double>& A, int n, std::vector<H4>& b, const char* what) {
    const auto at = [&](int r, int c) -> double& { return A[idx(r * n + c)]; };
    double largest = 0.0;
    for (const double v : A) largest = std::max(largest, std::abs(v));
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        for (int r = col + 1; r < n; ++r) {
            if (std::abs(at(r, col)) > std::abs(at(pivot, col))) pivot = r;
        }
        if (!(std::abs(at(pivot, col)) > 1e-12 * largest)) {
            cannot(std::string("nurbs: ") + what);
        }
        if (pivot != col) {
            for (int c = 0; c < n; ++c) std::swap(at(pivot, c), at(col, c));
            std::swap(b[idx(pivot)], b[idx(col)]);
        }
        for (int r = col + 1; r < n; ++r) {
            const double f = at(r, col) / at(col, col);
            if (f == 0.0) continue;
            for (int c = col; c < n; ++c) at(r, c) -= f * at(col, c);
            addScaled(b[idx(r)], b[idx(col)], -f);
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        for (int c = r + 1; c < n; ++c) addScaled(b[idx(r)], b[idx(c)], -at(r, c));
        for (std::size_t k = 0; k < 4; ++k) b[idx(r)][k] /= at(r, r);
    }
}

// Row of all n basis functions at t.
void basisRow(int p, const std::vector<double>& U, int n, double t, double* row) {
    const int span = findSpan(U, p, n, t);
    const std::vector<double> N = dersBasis(span, t, p, 0, U)[0];
    for (int j = 0; j < n; ++j) row[j] = 0.0;
    for (int j = 0; j <= p; ++j) row[span - p + j] = N[idx(j)];
}

// Control points of the spline that takes the values Q at the parameters.
std::vector<H4> interpolateH(int p, const std::vector<double>& U, const std::vector<double>& params,
                             std::vector<H4> Q) {
    const int n = static_cast<int>(Q.size());
    std::vector<double> A(idx(n * n), 0.0);
    for (int i = 0; i < n; ++i) basisRow(p, U, n, params[idx(i)], &A[idx(i * n)]);
    solve(A, n, Q, "the points cannot be interpolated; two of them may coincide");
    return Q;
}

// Knots that suit interpolation at the parameters (each the mean of p
// successive parameters).
std::vector<double> averagedKnots(const std::vector<double>& params, int p) {
    const int n = static_cast<int>(params.size());
    std::vector<double> U(idx(p + 1), params.front());
    for (int j = 1; j < n - p; ++j) {
        double sum = 0.0;
        for (int i = j; i < j + p; ++i) sum += params[idx(i)];
        U.push_back(sum / p);
    }
    U.insert(U.end(), idx(p + 1), params.back());
    return U;
}

// Parameters 0..1 in proportion to the distances between successive points;
// empty when the points all coincide.
std::vector<double> chordParameters(const std::vector<Vec3>& points) {
    std::vector<double> t{0.0};
    for (std::size_t i = 1; i < points.size(); ++i) {
        t.push_back(t.back() + (points[i] - points[i - 1]).length());
    }
    const double total = t.back();
    if (!(total > 0.0)) return {};
    for (double& v : t) v /= total;
    t.back() = 1.0;
    return t;
}

// Parameters shared by several rows of points: the mean of each row's own.
std::vector<double> sharedParameters(const std::vector<std::vector<Vec3>>& rows, const char* who) {
    std::vector<double> sum(rows.front().size(), 0.0);
    int used = 0;
    for (const std::vector<Vec3>& row : rows) {
        const std::vector<double> t = chordParameters(row);
        if (t.empty()) continue;
        for (std::size_t i = 0; i < t.size(); ++i) sum[i] += t[i];
        ++used;
    }
    if (used == 0) bad(std::string(who) + "the points all coincide");
    for (double& v : sum) v /= used;
    sum.back() = 1.0;
    for (std::size_t i = 1; i < sum.size(); ++i) {
        if (!(sum[i] > sum[i - 1])) bad(std::string(who) + "two successive sections coincide");
    }
    return sum;
}

Curve elevatedOnce(const Curve& c) {
    const int p = c.degree + 1;
    std::vector<double> U;
    for (const std::pair<double, int>& k : distinctKnots(c.knots)) {
        U.insert(U.end(), idx(k.second + 1), k.first);
    }
    const int n = static_cast<int>(U.size()) - p - 1;
    const std::vector<H4> old = lifted(c);
    // The curve already lies in the new spline space: its values at as many
    // well spread parameters fix the new control points.
    std::vector<double> params;
    std::vector<H4> Q;
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 1; j <= p; ++j) sum += U[idx(i + j)];
        params.push_back(sum / p);
        Q.push_back(pointH(c.degree, c.knots, old, params.back()));
    }
    std::vector<H4> Pw = interpolateH(p, U, params, Q);
    Pw.front() = old.front();
    Pw.back() = old.back();
    return lowered(p, Pw, U);
}

// Nodes and weights of Gauss-Legendre quadrature on -1..1.
struct Gauss {
    static constexpr int kCount = 16;
    double x[kCount];
    double w[kCount];
    Gauss() {
        for (int i = 0; i < kCount; ++i) {
            double t = std::cos(kPi * (i + 0.75) / (kCount + 0.5));
            double slope = 1.0;
            for (int pass = 0; pass < 100; ++pass) {
                double p0 = 1.0;
                double p1 = t;
                for (int k = 2; k <= kCount; ++k) {
                    const double p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                slope = kCount * (t * p1 - p0) / (t * t - 1.0);
                const double step = p1 / slope;
                t -= step;
                if (std::abs(step) < 1e-16) break;
            }
            x[i] = t;
            w[i] = 2.0 / ((1.0 - t * t) * slope * slope);
        }
    }
};

const Gauss& gauss() {
    static const Gauss g;
    return g;
}

template <typename F>
double gaussOver(const F& f, double a, double b) {
    const Gauss& g = gauss();
    const double mid = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    double sum = 0.0;
    for (int i = 0; i < Gauss::kCount; ++i) sum += g.w[i] * f(mid + half * g.x[i]);
    return sum * half;
}

// Integral of f over a..b: halves the stretch until the two halves add up
// to the whole. One 16-point rule is not enough for a long curve of high
// degree in a single stretch.
template <typename F>
double integrate(const F& f, double a, double b, double whole, int depth) {
    const double mid = 0.5 * (a + b);
    const double left = gaussOver(f, a, mid);
    const double right = gaussOver(f, mid, b);
    if (depth >= 12 || std::abs(left + right - whole) <= 1e-13 * std::abs(left + right)) {
        return left + right;
    }
    return integrate(f, a, mid, left, depth + 1) + integrate(f, mid, b, right, depth + 1);
}

double binomial(int n, int k) {
    double b = 1.0;
    for (int i = 1; i <= k; ++i) b = b * (n - k + i) / i;
    return b;
}

// Knots of an arc made of `pieces` quadratic pieces.
std::vector<double> arcKnots(int pieces) {
    std::vector<double> U{0.0, 0.0, 0.0};
    for (int k = 1; k < pieces; ++k) {
        U.push_back(static_cast<double>(k) / pieces);
        U.push_back(static_cast<double>(k) / pieces);
    }
    U.insert(U.end(), {1.0, 1.0, 1.0});
    return U;
}

int arcPieces(double sweep) {
    return std::max(1, static_cast<int>(std::ceil(sweep / (kPi / 2.0) - 1e-9)));
}

// ---------------------------------------------------------------- surfaces

H4 liftedAt(const Surface& s, int i, int j) { return lift(s.point(i, j), s.weight(i, j)); }

// Derivatives of the homogeneous surface: out[k][l] is d^(k+l) / du^k dv^l.
void derivativesH(const Surface& s, double u, double v, int nd, H4 out[3][3]) {
    u = clampTo(u, s.knotsU);
    v = clampTo(v, s.knotsV);
    const int su = findSpan(s.knotsU, s.degreeU, s.countU, u);
    const int sv = findSpan(s.knotsV, s.degreeV, s.countV, v);
    const std::vector<std::vector<double>> nu = dersBasis(su, u, s.degreeU, nd, s.knotsU);
    const std::vector<std::vector<double>> nv = dersBasis(sv, v, s.degreeV, nd, s.knotsV);
    for (int k = 0; k <= nd; ++k) {
        for (int l = 0; l <= nd - k; ++l) {
            H4 sum{};
            for (int i = 0; i <= s.degreeU; ++i) {
                const double a = nu[idx(k)][idx(i)];
                if (a == 0.0) continue;
                for (int j = 0; j <= s.degreeV; ++j) {
                    addScaled(sum, liftedAt(s, su - s.degreeU + i, sv - s.degreeV + j),
                              a * nv[idx(l)][idx(j)]);
                }
            }
            out[k][l] = sum;
        }
    }
}

// The control points along u at a fixed j, or along v at a fixed i, as a curve.
Curve rowCurve(const Surface& s, bool alongU, int index) {
    Curve c;
    c.degree = alongU ? s.degreeU : s.degreeV;
    c.knots = alongU ? s.knotsU : s.knotsV;
    const int n = alongU ? s.countU : s.countV;
    for (int k = 0; k < n; ++k) {
        c.points.push_back(alongU ? s.point(k, index) : s.point(index, k));
        c.weights.push_back(alongU ? s.weight(k, index) : s.weight(index, k));
    }
    return c;
}

// A surface from its rows of control points given as curves.
Surface fromRows(const std::vector<Curve>& rows, bool alongU, int otherDegree,
                 const std::vector<double>& otherKnots) {
    Surface out;
    const int along = count(rows.front().points);
    const int across = static_cast<int>(rows.size());
    out.degreeU = alongU ? rows.front().degree : otherDegree;
    out.degreeV = alongU ? otherDegree : rows.front().degree;
    out.knotsU = alongU ? rows.front().knots : otherKnots;
    out.knotsV = alongU ? otherKnots : rows.front().knots;
    out.countU = alongU ? along : across;
    out.countV = alongU ? across : along;
    out.points.resize(idx(out.countU * out.countV));
    out.weights.resize(out.points.size());
    for (int r = 0; r < across; ++r) {
        for (int k = 0; k < along; ++k) {
            const std::size_t at = alongU ? idx(k * out.countV + r) : idx(r * out.countV + k);
            out.points[at] = rows[idx(r)].points[idx(k)];
            out.weights[at] = rows[idx(r)].weights[idx(k)];
        }
    }
    return out;
}

// Applies a curve operation to every row of control points along one
// direction: a tensor-product surface changes the way its rows do.
template <typename Change>
Surface changedAlong(const Surface& s, bool alongU, const Change& change) {
    s.validate();
    std::vector<Curve> rows;
    const int across = alongU ? s.countV : s.countU;
    for (int r = 0; r < across; ++r) rows.push_back(change(rowCurve(s, alongU, r)));
    return fromRows(rows, alongU, alongU ? s.degreeV : s.degreeU, alongU ? s.knotsV : s.knotsU);
}

// Parameters at which to sample: every stretch between knots in equal parts.
std::vector<double> gridParameters(const std::vector<double>& U, int perSpan) {
    const std::vector<double> ends = breaks(U);
    std::vector<double> out{ends.front()};
    for (std::size_t k = 1; k < ends.size(); ++k) {
        for (int i = 1; i <= perSpan; ++i) {
            out.push_back(i == perSpan ? ends[k]
                                       : ends[k - 1] + (ends[k] - ends[k - 1]) * i / perSpan);
        }
    }
    return out;
}

}  // namespace

// ---------------------------------------------------------------- Curve

void Curve::validate() const {
    const std::string who = "nurbs curve: ";
    checkKnots(knots, degree, count(points), who);
    if (weights.size() != points.size()) bad(who + "there must be one weight for each control point");
    for (const double w : weights) {
        if (!(w > 0.0) || !std::isfinite(w)) bad(who + "the weights must be positive");
    }
}

bool Curve::rational() const {
    for (const double w : weights) {
        if (std::abs(w - weights.front()) > 1e-14 * weights.front()) return true;
    }
    return false;
}

bool Curve::closed() const {
    return (points.front() - points.back()).length() <= 1e-9 * sizeOf(points);
}

std::vector<Vec3> Curve::derivatives(double t, int order) const {
    order = std::max(order, 0);
    t = clampTo(t, knots);
    const int span = findSpan(knots, degree, count(points), t);
    const std::vector<std::vector<double>> N = dersBasis(span, t, degree, order, knots);
    std::vector<H4> A(idx(order + 1), H4{});
    for (int k = 0; k <= order; ++k) {
        for (int j = 0; j <= degree; ++j) {
            const std::size_t i = idx(span - degree + j);
            addScaled(A[idx(k)], lift(points[i], weights[i]), N[idx(k)][idx(j)]);
        }
    }
    std::vector<Vec3> out(idx(order + 1));
    for (int k = 0; k <= order; ++k) {
        Vec3 v = xyz(A[idx(k)]);
        for (int i = 1; i <= k; ++i) v = v - out[idx(k - i)] * (binomial(k, i) * A[idx(i)][3]);
        out[idx(k)] = v / A[0][3];
    }
    return out;
}

Vec3 Curve::at(double t) const { return derivatives(t, 0)[0]; }

Vec3 Curve::tangent(double t) const { return derivatives(t, 1)[1].normalized(); }

double Curve::curvature(double t) const {
    const std::vector<Vec3> d = derivatives(t, 2);
    const double speed = d[1].length();
    return speed > 0.0 ? cross(d[1], d[2]).length() / (speed * speed * speed) : 0.0;
}

double Curve::length() const { return length(first(), last()); }

double Curve::length(double from, double to) const {
    from = clampTo(from, knots);
    to = clampTo(to, knots);
    if (to < from) std::swap(from, to);
    std::vector<double> ends{from};
    for (const double k : breaks(knots)) {
        if (k > from && k < to) ends.push_back(k);
    }
    ends.push_back(to);
    const auto speed = [&](double t) { return derivatives(t, 1)[1].length(); };
    double total = 0.0;
    for (std::size_t k = 1; k < ends.size(); ++k) {
        total += integrate(speed, ends[k - 1], ends[k], gaussOver(speed, ends[k - 1], ends[k]), 0);
    }
    return total;
}

std::vector<Vec3> Curve::sample(int n) const {
    n = std::max(n, 1);
    std::vector<Vec3> out;
    for (int i = 0; i <= n; ++i) out.push_back(at(first() + (last() - first()) * i / n));
    return out;
}

double Curve::closestParameter(const Vec3& p) const {
    const std::vector<double> seeds = gridParameters(knots, 16);
    std::vector<double> far;
    for (const double t : seeds) far.push_back((at(t) - p).lengthSquared());
    double best = seeds.front();
    double bestDistance = far.front();
    for (std::size_t i = 0; i < seeds.size(); ++i) {
        // Only the dips among the samples are worth polishing.
        if ((i > 0 && far[i - 1] < far[i]) || (i + 1 < seeds.size() && far[i + 1] < far[i])) continue;
        double t = seeds[i];
        for (int pass = 0; pass < 50; ++pass) {
            const std::vector<Vec3> d = derivatives(t, 2);
            const Vec3 r = d[0] - p;
            const double slope = dot(d[1], r);
            double bend = dot(d[2], r) + dot(d[1], d[1]);
            if (!(bend > 0.0)) bend = dot(d[1], d[1]);
            if (!(bend > 0.0)) break;
            const double next = clampTo(t - slope / bend, knots);
            const bool done = std::abs(next - t) <= 1e-15 * std::max(1.0, std::abs(t));
            t = next;
            if (done) break;
        }
        const double distance = (at(t) - p).lengthSquared();
        if (distance < bestDistance) {
            bestDistance = distance;
            best = t;
        } else if (far[i] < bestDistance) {
            bestDistance = far[i];
            best = seeds[i];
        }
    }
    return best;
}

Curve Curve::withKnot(double t, int times) const {
    return refined(std::vector<double>(idx(std::max(times, 0)), t));
}

Curve Curve::refined(const std::vector<double>& newKnots) const {
    validate();
    std::vector<H4> Pw = lifted(*this);
    std::vector<double> U = knots;
    for (const double t : newKnots) {
        requireInside(knots, t, "inserting a knot");
        insertOnce(degree, U, Pw, t);
    }
    return lowered(degree, Pw, U);
}

Curve Curve::elevated(int times) const {
    validate();
    Curve c = *this;
    for (int i = 0; i < times; ++i) c = elevatedOnce(c);
    return c;
}

std::pair<Curve, Curve> Curve::split(double t) const {
    validate();
    requireInside(knots, t, "splitting");
    std::vector<H4> Pw = lifted(*this);
    std::vector<double> U = knots;
    const double tol = 1e-12 * std::max(1.0, last() - first());
    const auto present = [&] {
        return static_cast<int>(std::count_if(U.begin(), U.end(),
                                              [&](double u) { return std::abs(u - t) <= tol; }));
    };
    while (present() < degree) insertOnce(degree, U, Pw, t);
    int firstAt = 0;
    while (std::abs(U[idx(firstAt)] - t) > tol) ++firstAt;
    const double knot = U[idx(firstAt)];
    const int s = firstAt - 1;  // the knot sits at s + 1 .. s + degree
    std::vector<double> leftKnots(U.begin(), U.begin() + s + degree + 1);
    leftKnots.push_back(knot);
    std::vector<double> rightKnots{knot};
    rightKnots.insert(rightKnots.end(), U.begin() + s + 1, U.end());
    return {lowered(degree, std::vector<H4>(Pw.begin(), Pw.begin() + s + 1), leftKnots),
            lowered(degree, std::vector<H4>(Pw.begin() + s, Pw.end()), rightKnots)};
}

std::vector<Curve> Curve::bezierPieces() const {
    validate();
    std::vector<H4> Pw = lifted(*this);
    std::vector<double> U = knots;
    const std::vector<std::pair<double, int>> all = distinctKnots(knots);
    for (std::size_t k = 1; k + 1 < all.size(); ++k) {
        for (int i = all[k].second; i < degree; ++i) insertOnce(degree, U, Pw, all[k].first);
    }
    std::vector<Curve> pieces;
    for (std::size_t k = 0; k + 1 < all.size(); ++k) {
        std::vector<double> ends(idx(degree + 1), all[k].first);
        ends.insert(ends.end(), idx(degree + 1), all[k + 1].first);
        const auto from = Pw.begin() + static_cast<std::ptrdiff_t>(k) * degree;
        pieces.push_back(lowered(degree, std::vector<H4>(from, from + degree + 1), ends));
    }
    return pieces;
}

Curve Curve::reversed() const {
    validate();
    Curve c = *this;
    std::reverse(c.points.begin(), c.points.end());
    std::reverse(c.weights.begin(), c.weights.end());
    for (std::size_t i = 0; i < knots.size(); ++i) {
        c.knots[i] = first() + last() - knots[knots.size() - 1 - i];
    }
    // Exactly clamped again, whatever the rounding.
    for (int i = 0; i <= degree; ++i) {
        c.knots[idx(i)] = first();
        c.knots[c.knots.size() - 1 - idx(i)] = last();
    }
    return c;
}

Curve Curve::reparametrised(double newFirst, double newLast) const {
    validate();
    if (!(newLast > newFirst)) bad("nurbs: the new parameter range must run upwards");
    Curve c = *this;
    const std::vector<std::pair<double, int>> all = distinctKnots(knots);
    c.knots.clear();
    for (std::size_t k = 0; k < all.size(); ++k) {
        const double s = (all[k].first - first()) / (last() - first());
        const double value = k == 0 ? newFirst
                                    : k + 1 == all.size() ? newLast
                                                          : newFirst + (newLast - newFirst) * s;
        c.knots.insert(c.knots.end(), idx(all[k].second), value);
    }
    return c;
}

Curve Curve::transformed(const Mat4& m) const {
    Curve c = *this;
    for (Vec3& p : c.points) p = m.transformPoint(p);
    return c;
}

// ---------------------------------------------------------------- making curves

Curve makeCurve(int degree, std::vector<Vec3> points, std::vector<double> knots,
                std::vector<double> weights) {
    Curve c;
    c.degree = degree;
    c.points = std::move(points);
    c.knots = std::move(knots);
    c.weights = weights.empty() ? std::vector<double>(c.points.size(), 1.0) : std::move(weights);
    c.validate();
    return c;
}

Curve bezier(std::vector<Vec3> points, std::vector<double> weights) {
    if (points.size() < 2) bad("nurbs::bezier: two or more control points are needed");
    const int degree = count(points) - 1;
    std::vector<double> knots(idx(degree + 1), 0.0);
    knots.insert(knots.end(), idx(degree + 1), 1.0);
    return makeCurve(degree, std::move(points), std::move(knots), std::move(weights));
}

Curve uniform(int degree, std::vector<Vec3> points) {
    const int n = count(points);
    if (degree < 1 || n < degree + 1) {
        bad("nurbs::uniform: degree + 1 or more control points are needed");
    }
    std::vector<double> knots(idx(degree + 1), 0.0);
    for (int i = 1; i < n - degree; ++i) knots.push_back(static_cast<double>(i) / (n - degree));
    knots.insert(knots.end(), idx(degree + 1), 1.0);
    return makeCurve(degree, std::move(points), std::move(knots));
}

Curve line(const Vec3& from, const Vec3& to) { return bezier({from, to}); }

Curve arc(const Vec3& centre, const Vec3& x, const Vec3& y, double from, double to) {
    const double sweep = to - from;
    if (!(sweep > 0.0) || sweep > 2.0 * kPi * (1.0 + 1e-12)) {
        bad("nurbs::arc: the arc must turn through more than 0 and at most a full turn");
    }
    if (!(cross(x, y).length() > 1e-12 * x.length() * y.length()) || !(x.length() > 0.0)) {
        bad("nurbs::arc: the two axes must point different ways");
    }
    const int pieces = arcPieces(sweep);
    const double step = sweep / pieces;
    const double w = std::cos(step / 2.0);
    const auto on = [&](double a) { return centre + x * std::cos(a) + y * std::sin(a); };
    std::vector<Vec3> points{on(from)};
    std::vector<double> weights{1.0};
    for (int k = 0; k < pieces; ++k) {
        const double mid = from + (k + 0.5) * step;
        // Where the tangents at the two ends of the piece cross.
        points.push_back(centre + (x * std::cos(mid) + y * std::sin(mid)) / w);
        weights.push_back(w);
        points.push_back(on(from + (k + 1) * step));
        weights.push_back(1.0);
    }
    if (sweep >= 2.0 * kPi * (1.0 - 1e-12)) points.back() = points.front();
    return makeCurve(2, std::move(points), arcKnots(pieces), std::move(weights));
}

Curve circle(const Vec3& centre, const Vec3& normal, double radius) {
    if (!(radius > 0.0)) bad("nurbs::circle: the radius must be positive");
    if (!(normal.length() > 0.0)) bad("nurbs::circle: the normal has no length");
    const Vec3 n = normal.normalized();
    const Vec3 x = anySquareTo(n);
    return arc(centre, x * radius, cross(n, x) * radius, 0.0, 2.0 * kPi);
}

Curve interpolate(const std::vector<Vec3>& points, int degree) {
    const std::string who = "nurbs::interpolate: ";
    if (points.size() < 2) bad(who + "two or more points are needed");
    if (degree < 1) bad(who + "the degree must be 1 or more");
    const int p = std::min(degree, count(points) - 1);
    const std::vector<double> params = chordParameters(points);
    if (params.empty()) bad(who + "the points all coincide");
    for (std::size_t i = 1; i < params.size(); ++i) {
        if (!(params[i] > params[i - 1])) bad(who + "two successive points coincide");
    }
    const std::vector<double> U = averagedKnots(params, p);
    std::vector<H4> Q;
    for (const Vec3& q : points) Q.push_back(lift(q, 1.0));
    return lowered(p, interpolateH(p, U, params, Q), U);
}

Curve approximate(const std::vector<Vec3>& points, int degree, int controlCount) {
    const std::string who = "nurbs::approximate: ";
    const int m = count(points) - 1;
    const int n = controlCount - 1;
    if (degree < 1) bad(who + "the degree must be 1 or more");
    if (n < degree) bad(who + "degree + 1 or more control points are needed");
    if (n > m) bad(who + "there are more control points than points to fit");
    if (n == m) return interpolate(points, degree);
    const std::vector<double> params = chordParameters(points);
    if (params.empty()) bad(who + "the points all coincide");

    std::vector<double> U(idx(degree + 1), 0.0);
    const double d = static_cast<double>(m + 1) / (n - degree + 1);
    for (int j = 1; j <= n - degree; ++j) {
        const int i = static_cast<int>(j * d);
        const double a = j * d - i;
        U.push_back((1.0 - a) * params[idx(i - 1)] + a * params[idx(i)]);
    }
    U.insert(U.end(), idx(degree + 1), 1.0);

    // The ends are kept; the control points between them solve the normal
    // equations of the least-squares fit to the points between.
    const int unknowns = n - 1;
    std::vector<H4> Pw(idx(n + 1), H4{});
    Pw.front() = lift(points.front(), 1.0);
    Pw.back() = lift(points.back(), 1.0);
    if (unknowns > 0) {
        std::vector<double> A(idx(unknowns * unknowns), 0.0);
        std::vector<H4> b(idx(unknowns), H4{});
        std::vector<double> row(idx(n + 1));
        for (int k = 1; k < m; ++k) {
            basisRow(degree, U, n + 1, params[idx(k)], row.data());
            H4 r = lift(points[idx(k)], 1.0);
            addScaled(r, Pw.front(), -row[0]);
            addScaled(r, Pw.back(), -row[idx(n)]);
            for (int i = 0; i < unknowns; ++i) {
                if (row[idx(i + 1)] == 0.0) continue;
                addScaled(b[idx(i)], r, row[idx(i + 1)]);
                for (int j = 0; j < unknowns; ++j) {
                    A[idx(i * unknowns + j)] += row[idx(i + 1)] * row[idx(j + 1)];
                }
            }
        }
        solve(A, unknowns, b, "the points do not determine a curve with that many control points");
        for (int i = 0; i < unknowns; ++i) Pw[idx(i + 1)] = b[idx(i)];
    }
    // The fit is to positions only: the weight column is 1 throughout.
    for (H4& h : Pw) h[3] = 1.0;
    return lowered(degree, Pw, U);
}

Curve fromEdge(const brep::Body& body, int edge) {
    if (edge < 0 || idx(edge) >= body.edges.size()) bad("nurbs::fromEdge: there is no such edge");
    const brep::Edge& e = body.edges[idx(edge)];
    if (e.type == brep::CurveType::Line) {
        return line(body.vertices[idx(e.start)], body.vertices[idx(e.end)]);
    }
    if (e.type == brep::CurveType::Spline) {
        if (!e.spline) bad("nurbs::fromEdge: the spline edge has no curve");
        // The stretch of the curve the edge covers.
        Curve c = *e.spline;
        if (e.t1 < c.last() - 1e-12) c = c.split(e.t1).first;
        if (e.t0 > c.first() + 1e-12) c = c.split(e.t0).second;
        return c;
    }
    return arc(e.frame.origin, e.frame.x.normalized() * e.radius,
               e.frame.y().normalized() * e.radius, e.t0, e.t1);
}

std::vector<Curve> compatible(const std::vector<Curve>& curves) {
    if (curves.empty()) return {};
    int degree = 1;
    for (const Curve& c : curves) {
        c.validate();
        degree = std::max(degree, c.degree);
    }
    std::vector<Curve> out;
    for (const Curve& c : curves) {
        out.push_back(c.elevated(degree - c.degree).reparametrised(0.0, 1.0));
    }
    // Every knot as often as the curve that repeats it most.
    const double tol = 1e-10;
    std::vector<std::pair<double, int>> merged;
    for (const Curve& c : out) {
        for (const std::pair<double, int>& k : distinctKnots(c.knots)) {
            bool found = false;
            for (std::pair<double, int>& have : merged) {
                if (std::abs(have.first - k.first) <= tol) {
                    have.second = std::max(have.second, k.second);
                    found = true;
                }
            }
            if (!found) merged.push_back(k);
        }
    }
    std::sort(merged.begin(), merged.end());
    std::vector<double> knots;
    for (const std::pair<double, int>& k : merged) knots.insert(knots.end(), idx(k.second), k.first);
    for (Curve& c : out) {
        std::vector<double> missing;
        const std::vector<std::pair<double, int>> own = distinctKnots(c.knots);
        for (const std::pair<double, int>& k : merged) {
            int have = 0;
            for (const std::pair<double, int>& o : own) {
                if (std::abs(o.first - k.first) <= tol) have = o.second;
            }
            missing.insert(missing.end(), idx(std::max(0, k.second - have)), k.first);
        }
        c = c.refined(missing);
        if (c.knots.size() != knots.size()) cannot("nurbs::compatible: the knots cannot be merged");
        c.knots = knots;
    }
    return out;
}

// ---------------------------------------------------------------- Surface

double SurfacePoint::gaussianCurvature() const {
    const Vec3 n = normal();
    const double E = dot(du, du), F = dot(du, dv), G = dot(dv, dv);
    const double L = dot(duu, n), M = dot(duv, n), N = dot(dvv, n);
    const double metric = E * G - F * F;
    return metric > 0.0 ? (L * N - M * M) / metric : 0.0;
}

double SurfacePoint::meanCurvature() const {
    const Vec3 n = normal();
    const double E = dot(du, du), F = dot(du, dv), G = dot(dv, dv);
    const double L = dot(duu, n), M = dot(duv, n), N = dot(dvv, n);
    const double metric = E * G - F * F;
    return metric > 0.0 ? (E * N - 2.0 * F * M + G * L) / (2.0 * metric) : 0.0;
}

void Surface::validate() const {
    const std::string who = "nurbs surface: ";
    checkKnots(knotsU, degreeU, countU, who + "along u, ");
    checkKnots(knotsV, degreeV, countV, who + "along v, ");
    if (points.size() != idx(countU) * idx(countV)) {
        bad(who + "there must be countU * countV control points");
    }
    if (weights.size() != points.size()) bad(who + "there must be one weight for each control point");
    for (const double w : weights) {
        if (!(w > 0.0) || !std::isfinite(w)) bad(who + "the weights must be positive");
    }
}

bool Surface::rational() const {
    // Weights that are a product of one factor along u and one along v
    // still vary; only equal weights make a plain B-spline.
    for (const double w : weights) {
        if (std::abs(w - weights.front()) > 1e-14 * weights.front()) return true;
    }
    return false;
}

Vec3 Surface::at(double u, double v) const {
    H4 d[3][3];
    derivativesH(*this, u, v, 0, d);
    return xyz(d[0][0]) / d[0][0][3];
}

SurfacePoint Surface::evaluate(double u, double v) const {
    H4 d[3][3];
    derivativesH(*this, u, v, 2, d);
    const double w = d[0][0][3];
    SurfacePoint s;
    s.p = xyz(d[0][0]) / w;
    s.du = (xyz(d[1][0]) - s.p * d[1][0][3]) / w;
    s.dv = (xyz(d[0][1]) - s.p * d[0][1][3]) / w;
    s.duu = (xyz(d[2][0]) - s.du * (2.0 * d[1][0][3]) - s.p * d[2][0][3]) / w;
    s.dvv = (xyz(d[0][2]) - s.dv * (2.0 * d[0][1][3]) - s.p * d[0][2][3]) / w;
    s.duv = (xyz(d[1][1]) - s.dv * d[1][0][3] - s.du * d[0][1][3] - s.p * d[1][1][3]) / w;
    return s;
}

Vec3 Surface::normal(double u, double v) const {
    H4 d[3][3];
    derivativesH(*this, u, v, 1, d);
    const double w = d[0][0][3];
    const Vec3 p = xyz(d[0][0]) / w;
    return cross(xyz(d[1][0]) - p * d[1][0][3], xyz(d[0][1]) - p * d[0][1][3]).normalized();
}

double Surface::area() const {
    const std::vector<double> us = breaks(knotsU);
    const std::vector<double> vs = breaks(knotsV);
    const Gauss& g = gauss();
    // 16 by 16 points over a rectangle of parameters.
    const auto over = [&](double u0, double u1, double v0, double v1) {
        const double midU = 0.5 * (u0 + u1), halfU = 0.5 * (u1 - u0);
        const double midV = 0.5 * (v0 + v1), halfV = 0.5 * (v1 - v0);
        double sum = 0.0;
        for (int i = 0; i < Gauss::kCount; ++i) {
            for (int j = 0; j < Gauss::kCount; ++j) {
                H4 d[3][3];
                derivativesH(*this, midU + halfU * g.x[i], midV + halfV * g.x[j], 1, d);
                const double w = d[0][0][3];
                const Vec3 p = xyz(d[0][0]) / w;
                const Vec3 du = (xyz(d[1][0]) - p * d[1][0][3]) / w;
                const Vec3 dv = (xyz(d[0][1]) - p * d[0][1][3]) / w;
                sum += g.w[i] * g.w[j] * cross(du, dv).length();
            }
        }
        return sum * halfU * halfV;
    };
    // Quartered until the quarters add up to the whole.
    struct Refine {
        const decltype(over)& rule;
        double run(double u0, double u1, double v0, double v1, double whole, int depth) const {
            const double mu = 0.5 * (u0 + u1), mv = 0.5 * (v0 + v1);
            const double parts[4] = {rule(u0, mu, v0, mv), rule(mu, u1, v0, mv), rule(u0, mu, mv, v1),
                                     rule(mu, u1, mv, v1)};
            const double sum = parts[0] + parts[1] + parts[2] + parts[3];
            if (depth >= 5 || std::abs(sum - whole) <= 1e-12 * std::abs(sum)) return sum;
            return run(u0, mu, v0, mv, parts[0], depth + 1) + run(mu, u1, v0, mv, parts[1], depth + 1) +
                   run(u0, mu, mv, v1, parts[2], depth + 1) + run(mu, u1, mv, v1, parts[3], depth + 1);
        }
    };
    const Refine refine{over};
    double total = 0.0;
    for (std::size_t a = 1; a < us.size(); ++a) {
        for (std::size_t b = 1; b < vs.size(); ++b) {
            total += refine.run(us[a - 1], us[a], vs[b - 1], vs[b],
                                over(us[a - 1], us[a], vs[b - 1], vs[b]), 0);
        }
    }
    return total;
}

std::pair<double, double> Surface::closestParameters(const Vec3& p) const {
    const std::vector<double> us = gridParameters(knotsU, 8);
    const std::vector<double> vs = gridParameters(knotsV, 8);
    std::vector<double> far(us.size() * vs.size());
    for (std::size_t i = 0; i < us.size(); ++i) {
        for (std::size_t j = 0; j < vs.size(); ++j) {
            far[i * vs.size() + j] = (at(us[i], vs[j]) - p).lengthSquared();
        }
    }
    std::pair<double, double> best{us.front(), vs.front()};
    double bestDistance = far.front();
    for (std::size_t i = 0; i < us.size(); ++i) {
        for (std::size_t j = 0; j < vs.size(); ++j) {
            const double here = far[i * vs.size() + j];
            bool dip = true;
            for (int di = -1; di <= 1 && dip; ++di) {
                for (int dj = -1; dj <= 1 && dip; ++dj) {
                    const std::ptrdiff_t a = static_cast<std::ptrdiff_t>(i) + di;
                    const std::ptrdiff_t b = static_cast<std::ptrdiff_t>(j) + dj;
                    if (a < 0 || b < 0 || a >= static_cast<std::ptrdiff_t>(us.size()) ||
                        b >= static_cast<std::ptrdiff_t>(vs.size())) {
                        continue;
                    }
                    if (far[static_cast<std::size_t>(a) * vs.size() + static_cast<std::size_t>(b)] < here) {
                        dip = false;
                    }
                }
            }
            if (!dip) continue;
            double u = us[i];
            double v = vs[j];
            for (int pass = 0; pass < 50; ++pass) {
                const SurfacePoint s = evaluate(u, v);
                const Vec3 r = s.p - p;
                const double gu = dot(r, s.du);
                const double gv = dot(r, s.dv);
                double a = dot(s.du, s.du) + dot(r, s.duu);
                double b = dot(s.du, s.dv) + dot(r, s.duv);
                double c = dot(s.dv, s.dv) + dot(r, s.dvv);
                if (!(a > 0.0 && a * c - b * b > 0.0)) {
                    // Not a bowl here: fall back on the first-order model.
                    a = dot(s.du, s.du);
                    b = dot(s.du, s.dv);
                    c = dot(s.dv, s.dv);
                }
                const double det = a * c - b * b;
                if (!(det > 1e-300)) break;
                const double nextU = clampTo(u - (c * gu - b * gv) / det, knotsU);
                const double nextV = clampTo(v - (a * gv - b * gu) / det, knotsV);
                const bool done = std::abs(nextU - u) + std::abs(nextV - v) <=
                                  1e-15 * (1.0 + std::abs(u) + std::abs(v));
                u = nextU;
                v = nextV;
                if (done) break;
            }
            const double distance = (at(u, v) - p).lengthSquared();
            if (distance < bestDistance) {
                bestDistance = distance;
                best = {u, v};
            } else if (here < bestDistance) {
                bestDistance = here;
                best = {us[i], vs[j]};
            }
        }
    }
    return best;
}

Curve Surface::isoU(double u) const {
    validate();
    u = clampTo(u, knotsU);
    const int span = findSpan(knotsU, degreeU, countU, u);
    const std::vector<double> N = dersBasis(span, u, degreeU, 0, knotsU)[0];
    std::vector<H4> Pw;
    for (int j = 0; j < countV; ++j) {
        H4 sum{};
        for (int i = 0; i <= degreeU; ++i) addScaled(sum, liftedAt(*this, span - degreeU + i, j), N[idx(i)]);
        Pw.push_back(sum);
    }
    return lowered(degreeV, Pw, knotsV);
}

Curve Surface::isoV(double v) const {
    validate();
    v = clampTo(v, knotsV);
    const int span = findSpan(knotsV, degreeV, countV, v);
    const std::vector<double> N = dersBasis(span, v, degreeV, 0, knotsV)[0];
    std::vector<H4> Pw;
    for (int i = 0; i < countU; ++i) {
        H4 sum{};
        for (int j = 0; j <= degreeV; ++j) addScaled(sum, liftedAt(*this, i, span - degreeV + j), N[idx(j)]);
        Pw.push_back(sum);
    }
    return lowered(degreeU, Pw, knotsU);
}

Surface Surface::withKnotU(double u, int times) const {
    return changedAlong(*this, true, [&](const Curve& c) { return c.withKnot(u, times); });
}

Surface Surface::withKnotV(double v, int times) const {
    return changedAlong(*this, false, [&](const Curve& c) { return c.withKnot(v, times); });
}

Surface Surface::elevatedU(int times) const {
    return changedAlong(*this, true, [&](const Curve& c) { return c.elevated(times); });
}

Surface Surface::elevatedV(int times) const {
    return changedAlong(*this, false, [&](const Curve& c) { return c.elevated(times); });
}

Surface Surface::refinedU(const std::vector<double>& newKnots) const {
    return changedAlong(*this, true, [&](const Curve& c) { return c.refined(newKnots); });
}

Surface Surface::refinedV(const std::vector<double>& newKnots) const {
    return changedAlong(*this, false, [&](const Curve& c) { return c.refined(newKnots); });
}

// A knot leaves a surface only when it can leave every row of control
// points: one row that needs it throws, and the surface stays as it was.
Surface Surface::withoutKnotU(double u, int times, double tolerance) const {
    return changedAlong(*this, true,
                        [&](const Curve& c) { return c.withoutKnot(u, times, tolerance); });
}

Surface Surface::withoutKnotV(double v, int times, double tolerance) const {
    return changedAlong(*this, false,
                        [&](const Curve& c) { return c.withoutKnot(v, times, tolerance); });
}

Surface Surface::simplified(double tolerance) const {
    Surface s = *this;
    s.validate();
    for (const bool alongU : {true, false}) {
        for (const std::pair<double, int>& knot : distinctKnots(alongU ? knotsU : knotsV)) {
            const std::vector<double>& now = alongU ? s.knotsU : s.knotsV;
            if (knot.first <= now.front() || knot.first >= now.back()) continue;
            for (int k = 0; k < knot.second; ++k) {
                try {
                    s = alongU ? s.withoutKnotU(knot.first, 1, tolerance)
                               : s.withoutKnotV(knot.first, 1, tolerance);
                } catch (const std::runtime_error&) {
                    break;  // the surface needs it
                }
            }
        }
    }
    return s;
}

std::pair<Surface, Surface> Surface::splitU(double u) const {
    return {changedAlong(*this, true, [&](const Curve& c) { return c.split(u).first; }),
            changedAlong(*this, true, [&](const Curve& c) { return c.split(u).second; })};
}

std::pair<Surface, Surface> Surface::splitV(double v) const {
    return {changedAlong(*this, false, [&](const Curve& c) { return c.split(v).first; }),
            changedAlong(*this, false, [&](const Curve& c) { return c.split(v).second; })};
}

Surface Surface::patch(double u0, double u1, double v0, double v1) const {
    validate();
    const double slackU = 1e-12 * (lastU() - firstU());
    const double slackV = 1e-12 * (lastV() - firstV());
    if (!(u1 > u0 + slackU) || !(v1 > v0 + slackV) || u0 < firstU() - slackU ||
        u1 > lastU() + slackU || v0 < firstV() - slackV || v1 > lastV() + slackV) {
        bad("nurbs: a patch must cover a stretch of u and of v inside the surface");
    }
    Surface s = *this;
    if (u1 < lastU() - slackU) s = s.splitU(u1).first;
    if (u0 > firstU() + slackU) s = s.splitU(u0).second;
    if (v1 < lastV() - slackV) s = s.splitV(v1).first;
    if (v0 > firstV() + slackV) s = s.splitV(v0).second;
    return s;
}

int Surface::spansU() const { return static_cast<int>(distinctKnots(knotsU).size()) - 1; }
int Surface::spansV() const { return static_cast<int>(distinctKnots(knotsV).size()) - 1; }

std::vector<Surface> Surface::bezierPatches() const {
    validate();
    // Strips along u first: every row of control points cut at the knots of u.
    std::vector<std::vector<Curve>> rows;
    for (int j = 0; j < countV; ++j) rows.push_back(rowCurve(*this, true, j).bezierPieces());
    std::vector<Surface> patches;
    for (std::size_t i = 0; i < rows.front().size(); ++i) {
        std::vector<Curve> across;
        for (const std::vector<Curve>& row : rows) across.push_back(row[i]);
        const Surface strip = fromRows(across, true, degreeV, knotsV);
        std::vector<std::vector<Curve>> columns;
        for (int r = 0; r < strip.countU; ++r) {
            columns.push_back(rowCurve(strip, false, r).bezierPieces());
        }
        for (std::size_t j = 0; j < columns.front().size(); ++j) {
            std::vector<Curve> along;
            for (const std::vector<Curve>& column : columns) along.push_back(column[j]);
            patches.push_back(fromRows(along, false, strip.degreeU, strip.knotsU));
        }
    }
    return patches;
}

Surface Surface::reversedU() const {
    return changedAlong(*this, true, [](const Curve& c) { return c.reversed(); });
}

Surface Surface::reversedV() const {
    return changedAlong(*this, false, [](const Curve& c) { return c.reversed(); });
}

Surface Surface::reparametrised(double newFirstU, double newLastU, double newFirstV,
                                double newLastV) const {
    const Surface s = changedAlong(*this, true, [&](const Curve& c) {
        return c.reparametrised(newFirstU, newLastU);
    });
    return changedAlong(s, false, [&](const Curve& c) {
        return c.reparametrised(newFirstV, newLastV);
    });
}

Surface Surface::transposed() const {
    Surface s;
    s.degreeU = degreeV;
    s.degreeV = degreeU;
    s.countU = countV;
    s.countV = countU;
    s.knotsU = knotsV;
    s.knotsV = knotsU;
    s.points.resize(points.size());
    s.weights.resize(weights.size());
    for (int i = 0; i < countU; ++i) {
        for (int j = 0; j < countV; ++j) {
            s.points[idx(j * countU + i)] = point(i, j);
            s.weights[idx(j * countU + i)] = weight(i, j);
        }
    }
    return s;
}

Surface Surface::transformed(const Mat4& m) const {
    Surface s = *this;
    for (Vec3& p : s.points) p = m.transformPoint(p);
    return s;
}

TriMesh Surface::tessellate(int perSpanU, int perSpanV) const {
    validate();
    const std::vector<double> us = gridParameters(knotsU, std::max(perSpanU, 1));
    const std::vector<double> vs = gridParameters(knotsV, std::max(perSpanV, 1));
    const int nu = static_cast<int>(us.size()) - 1;
    const int nv = static_cast<int>(vs.size()) - 1;
    std::vector<Vec3> grid;
    for (const double u : us) {
        for (const double v : vs) grid.push_back(at(u, v));
    }
    const auto g = [&](int i, int j) -> const Vec3& { return grid[idx(i * (nv + 1) + j)]; };
    const double tol = 1e-9 * sizeOf(grid);

    // Sides of the patch that meet each other or shrink to a point.
    bool closedU = true, closedV = true;
    bool poleU0 = true, poleU1 = true, poleV0 = true, poleV1 = true;
    for (int j = 0; j <= nv; ++j) {
        closedU = closedU && (g(0, j) - g(nu, j)).length() <= tol;
        poleU0 = poleU0 && (g(0, j) - g(0, 0)).length() <= tol;
        poleU1 = poleU1 && (g(nu, j) - g(nu, 0)).length() <= tol;
    }
    for (int i = 0; i <= nu; ++i) {
        closedV = closedV && (g(i, 0) - g(i, nv)).length() <= tol;
        poleV0 = poleV0 && (g(i, 0) - g(0, 0)).length() <= tol;
        poleV1 = poleV1 && (g(i, nv) - g(0, nv)).length() <= tol;
    }
    const auto same = [&](int i, int j) {
        if (closedU && i == nu) i = 0;
        if (closedV && j == nv) j = 0;
        if ((i == 0 && poleU0) || (i == nu && poleU1)) j = 0;
        if ((j == 0 && poleV0) || (j == nv && poleV1)) i = 0;
        return i * (nv + 1) + j;
    };

    TriMesh mesh;
    std::vector<std::int64_t> vertexOf(grid.size(), -1);
    const auto vertex = [&](int i, int j) {
        const std::size_t at = idx(same(i, j));
        if (vertexOf[at] < 0) {
            vertexOf[at] = static_cast<std::int64_t>(mesh.vertices.size());
            mesh.vertices.push_back(grid[at]);
        }
        return static_cast<std::uint32_t>(vertexOf[at]);
    };
    const auto triangle = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) {
        if (a != b && b != c && a != c) mesh.triangles.push_back({a, b, c});
    };
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nv; ++j) {
            const std::uint32_t a = vertex(i, j);
            const std::uint32_t b = vertex(i + 1, j);
            const std::uint32_t c = vertex(i + 1, j + 1);
            const std::uint32_t d = vertex(i, j + 1);
            triangle(a, b, c);
            triangle(a, c, d);
        }
    }
    return mesh;
}

// ---------------------------------------------------------------- making surfaces

Surface makeSurface(int degreeU, int degreeV, int countU, int countV, std::vector<Vec3> points,
                    std::vector<double> knotsU, std::vector<double> knotsV,
                    std::vector<double> weights) {
    Surface s;
    s.degreeU = degreeU;
    s.degreeV = degreeV;
    s.countU = countU;
    s.countV = countV;
    s.points = std::move(points);
    s.knotsU = std::move(knotsU);
    s.knotsV = std::move(knotsV);
    s.weights = weights.empty() ? std::vector<double>(s.points.size(), 1.0) : std::move(weights);
    s.validate();
    return s;
}

namespace {

// Checks that a grid is rectangular, at least 2 by 2.
void checkGrid(const std::vector<std::vector<Vec3>>& grid, const char* who) {
    if (grid.size() < 2 || grid.front().size() < 2) {
        bad(std::string(who) + "the grid needs two or more points each way");
    }
    for (const std::vector<Vec3>& row : grid) {
        if (row.size() != grid.front().size()) {
            bad(std::string(who) + "every row of the grid must have as many points");
        }
    }
}

std::vector<double> bezierKnots(int degree) {
    std::vector<double> knots(idx(degree + 1), 0.0);
    knots.insert(knots.end(), idx(degree + 1), 1.0);
    return knots;
}

}  // namespace

Surface bezierPatch(const std::vector<std::vector<Vec3>>& grid) {
    checkGrid(grid, "nurbs::bezierPatch: ");
    std::vector<Vec3> points;
    for (const std::vector<Vec3>& row : grid) points.insert(points.end(), row.begin(), row.end());
    const int countU = static_cast<int>(grid.size());
    const int countV = count(grid.front());
    return makeSurface(countU - 1, countV - 1, countU, countV, std::move(points),
                       bezierKnots(countU - 1), bezierKnots(countV - 1));
}

Surface bilinear(const Vec3& p00, const Vec3& p10, const Vec3& p01, const Vec3& p11) {
    return bezierPatch({{p00, p01}, {p10, p11}});
}

Surface extrude(const Curve& curve, const Vec3& along) {
    curve.validate();
    if (!(along.length() > 0.0)) bad("nurbs::extrude: the vector has no length");
    Curve far = curve;
    for (Vec3& p : far.points) p = p + along;
    return fromRows({curve, far}, true, 1, bezierKnots(1));
}

Surface revolve(const Curve& curve, const Vec3& axisPoint, const Vec3& axisDirection, double angle) {
    curve.validate();
    if (!(axisDirection.length() > 0.0)) bad("nurbs::revolve: the axis has no direction");
    if (!(angle > 0.0) || angle > 2.0 * kPi * (1.0 + 1e-12)) {
        bad("nurbs::revolve: the angle must be more than 0 and at most a full turn");
    }
    const Vec3 axis = axisDirection.normalized();
    const int pieces = arcPieces(angle);
    const double step = angle / pieces;
    const double w = std::cos(step / 2.0);
    const bool full = angle >= 2.0 * kPi * (1.0 - 1e-12);
    // Each control point of the curve sweeps an arc about the axis.
    std::vector<Curve> arcs;
    for (std::size_t j = 0; j < curve.points.size(); ++j) {
        const Vec3& p = curve.points[j];
        const Vec3 foot = axisPoint + axis * dot(p - axisPoint, axis);
        const Vec3 x = p - foot;
        const Vec3 y = cross(axis, x);
        Curve a;
        a.degree = 2;
        a.knots = arcKnots(pieces);
        for (int i = 0; i <= 2 * pieces; ++i) {
            const double at = 0.5 * i * step;
            const double stretch = i % 2 == 1 ? 1.0 / w : 1.0;
            a.points.push_back(full && i == 2 * pieces
                                   ? p
                                   : foot + (x * std::cos(at) + y * std::sin(at)) * stretch);
            a.weights.push_back(curve.weights[j] * (i % 2 == 1 ? w : 1.0));
        }
        arcs.push_back(a);
    }
    return fromRows(arcs, true, curve.degree, curve.knots);
}

Surface ruled(const Curve& a, const Curve& b) {
    const std::vector<Curve> both = compatible({a, b});
    return fromRows(both, true, 1, bezierKnots(1));
}

Surface loft(const std::vector<Curve>& curves, int degree) {
    const std::string who = "nurbs::loft: ";
    if (curves.size() < 2) bad(who + "two or more curves are needed");
    if (degree < 1) bad(who + "the degree must be 1 or more");
    const std::vector<Curve> sections = compatible(curves);
    const int q = std::min(degree, static_cast<int>(sections.size()) - 1);
    const int n = count(sections.front().points);

    // One parameter for each section, from how far apart the sections'
    // control points are.
    std::vector<std::vector<Vec3>> tracks(idx(n));
    for (int i = 0; i < n; ++i) {
        for (const Curve& c : sections) tracks[idx(i)].push_back(c.points[idx(i)]);
    }
    const std::vector<double> params = sharedParameters(tracks, "nurbs::loft: ");
    const std::vector<double> knotsV = averagedKnots(params, q);

    // Across the sections, each row of control points is interpolated.
    std::vector<Curve> rows;
    for (int i = 0; i < n; ++i) {
        std::vector<H4> Q;
        for (const Curve& c : sections) Q.push_back(lift(c.points[idx(i)], c.weights[idx(i)]));
        rows.push_back(lowered(q, interpolateH(q, knotsV, params, Q), knotsV));
    }
    return fromRows(rows, false, sections.front().degree, sections.front().knots);
}

namespace {

// The surface through columns j0..j1 of a grid, with the parameters along u given.
Surface throughColumns(const std::vector<std::vector<Vec3>>& grid, int j0, int j1, int p, int degreeV,
                       const std::vector<double>& paramsU, const std::vector<double>& knotsU, const char* who) {
    const int nu = static_cast<int>(grid.size());
    const int nv = j1 - j0 + 1;
    const int q = std::min(degreeV, nv - 1);
    std::vector<std::vector<Vec3>> part(idx(nu));
    for (int i = 0; i < nu; ++i) part[idx(i)].assign(grid[idx(i)].begin() + j0, grid[idx(i)].begin() + j1 + 1);
    const std::vector<double> paramsV = sharedParameters(part, who);
    const std::vector<double> knotsV = averagedKnots(paramsV, q);

    // First along v through every row of points, then along u through the
    // control points that gave.
    std::vector<std::vector<H4>> along(idx(nu));
    for (int i = 0; i < nu; ++i) {
        std::vector<H4> Q;
        for (const Vec3& point : part[idx(i)]) Q.push_back(lift(point, 1.0));
        along[idx(i)] = interpolateH(q, knotsV, paramsV, Q);
        // The ends are the points themselves, to the last bit, so that
        // patches side by side share their edge exactly.
        along[idx(i)].front() = Q.front();
        along[idx(i)].back() = Q.back();
    }
    std::vector<Curve> rows;
    for (int j = 0; j < nv; ++j) {
        std::vector<H4> Q;
        for (int i = 0; i < nu; ++i) Q.push_back(along[idx(i)][idx(j)]);
        rows.push_back(lowered(p, interpolateH(p, knotsU, paramsU, Q), knotsU));
    }
    return fromRows(rows, true, q, knotsV);
}

}  // namespace

std::vector<Surface> interpolateCreased(const std::vector<std::vector<Vec3>>& grid, const std::vector<int>& creases,
                                        int degreeU, int degreeV) {
    const char* who = "nurbs::interpolateCreased: ";
    checkGrid(grid, who);
    if (degreeU < 1 || degreeV < 1) bad(std::string(who) + "the degrees must be 1 or more");
    const int nu = static_cast<int>(grid.size());
    const int nv = count(grid.front());
    for (std::size_t k = 0; k < creases.size(); ++k) {
        if (creases[k] <= (k == 0 ? 0 : creases[k - 1]) || creases[k] >= nv - 1) {
            bad(std::string(who) + "the creases must be inner columns of the grid, in rising order");
        }
    }
    const int p = std::min(degreeU, nu - 1);
    std::vector<std::vector<Vec3>> columns(idx(nv));
    for (int j = 0; j < nv; ++j) {
        for (int i = 0; i < nu; ++i) columns[idx(j)].push_back(grid[idx(i)][idx(j)]);
    }
    // One set of parameters along u for every patch: only then is the
    // column two patches share the same curve in both.
    const std::vector<double> paramsU = sharedParameters(columns, who);
    const std::vector<double> knotsU = averagedKnots(paramsU, p);
    std::vector<Surface> patches;
    int from = 0;
    for (std::size_t k = 0; k <= creases.size(); ++k) {
        const int to = k < creases.size() ? creases[k] : nv - 1;
        patches.push_back(throughColumns(grid, from, to, p, degreeV, paramsU, knotsU, who));
        from = to;
    }
    return patches;
}

Surface interpolate(const std::vector<std::vector<Vec3>>& grid, int degreeU, int degreeV) {
    return interpolateCreased(grid, {}, degreeU, degreeV).front();
}

Surface sphere(const Vec3& centre, double radius) {
    if (!(radius > 0.0)) bad("nurbs::sphere: the radius must be positive");
    const Vec3 z{0.0, 0.0, 1.0};
    const Curve meridian = arc(centre, Vec3{radius, 0.0, 0.0}, z * radius, -kPi / 2.0, kPi / 2.0);
    return revolve(meridian, centre, z);
}

Surface cylinder(const Vec3& base, const Vec3& axis, double radius, double height) {
    if (!(radius > 0.0) || !(height > 0.0)) {
        bad("nurbs::cylinder: the radius and the height must be positive");
    }
    if (!(axis.length() > 0.0)) bad("nurbs::cylinder: the axis has no direction");
    const Vec3 z = axis.normalized();
    const Vec3 out = anySquareTo(z) * radius;
    return revolve(line(base + out, base + out + z * height), base, z);
}

Surface torus(const Vec3& centre, const Vec3& axis, double majorRadius, double minorRadius) {
    if (!(minorRadius > 0.0) || !(majorRadius > minorRadius)) {
        bad("nurbs::torus: the radii must be positive, the major one the larger");
    }
    if (!(axis.length() > 0.0)) bad("nurbs::torus: the axis has no direction");
    const Vec3 z = axis.normalized();
    const Vec3 out = anySquareTo(z);
    const Curve tube =
        arc(centre + out * majorRadius, out * minorRadius, z * minorRadius, 0.0, 2.0 * kPi);
    return revolve(tube, centre, z);
}

Surface fromSurface(const brep::Surface& surface, double u0, double u1, double v0, double v1) {
    const std::string who = "nurbs::fromSurface: ";
    if (surface.type == brep::SurfaceType::Spline) {
        if (!surface.spline) bad(who + "the spline surface is empty");
        return *surface.spline;  // always taken whole
    }
    if (!(u1 > u0) || !(v1 > v0)) bad(who + "the patch must have u1 > u0 and v1 > v0");
    const Vec3& o = surface.frame.origin;
    const Vec3 x = surface.frame.x.normalized();
    const Vec3 z = surface.frame.z.normalized();
    const Vec3 y = cross(z, x);
    if (surface.type == brep::SurfaceType::Plane) {
        return bilinear(o + x * u0 + y * v0, o + x * u1 + y * v0, o + x * u0 + y * v1,
                        o + x * u1 + y * v1);
    }
    if (u1 - u0 > 2.0 * kPi * (1.0 + 1e-12)) bad(who + "the patch goes round more than once");
    // The curve the surface is swept from, at the angle u0.
    const Vec3 out = x * std::cos(u0) + y * std::sin(u0);
    Curve profile;
    switch (surface.type) {
        case brep::SurfaceType::Cylinder:
            profile = line(o + out * surface.radius + z * v0, o + out * surface.radius + z * v1);
            break;
        case brep::SurfaceType::Cone: {
            const double slope = std::tan(surface.semiAngle);
            profile = line(o + out * (surface.radius + v0 * slope) + z * v0,
                           o + out * (surface.radius + v1 * slope) + z * v1);
            break;
        }
        case brep::SurfaceType::Sphere:
            profile = arc(o, out * surface.radius, z * surface.radius, v0, v1);
            break;
        case brep::SurfaceType::Torus:
            profile = arc(o + out * surface.radius, out * surface.minorRadius,
                          z * surface.minorRadius, v0, v1);
            break;
        case brep::SurfaceType::Plane:
        case brep::SurfaceType::Spline:
            break;
    }
    return revolve(profile, o, z, u1 - u0);
}

Surface fromFace(const brep::Body& body, int face) {
    if (face < 0 || idx(face) >= body.faces.size()) bad("nurbs::fromFace: there is no such face");
    const brep::Face& f = body.faces[idx(face)];
    if (f.surface.type == brep::SurfaceType::Plane) {
        cannot("nurbs::fromFace: a flat face is bounded by its edges, not by a rectangle of "
               "parameters; convert its edges with fromEdge instead");
    }
    return fromSurface(f.surface, f.u0, f.u1, f.v0, f.v1);
}

// ---------------------------------------------------------------- knot removal

namespace {

double distanceH(const H4& a, const H4& b) {
    double sum = 0.0;
    for (std::size_t c = 0; c < 4; ++c) sum += (a[c] - b[c]) * (a[c] - b[c]);
    return std::sqrt(sum);
}

H4 blend(const H4& a, double s, const H4& b, double t) {
    H4 out{};
    addScaled(out, a, s);
    addScaled(out, b, t);
    return out;
}

// Takes the knot at index r (the last of its s copies) out once, when the
// control points allow it within the tolerance. Piegl and Tiller, A5.8.
bool removeOnce(int p, std::vector<double>& U, std::vector<H4>& Pw, int r, int s, double tol) {
    const double u = U[idx(r)];
    const int ord = p + 1;
    const int first = r - p;
    const int last = r - s;
    const int off = first - 1;
    std::vector<H4> temp(idx(last - off + 2));
    temp[0] = Pw[idx(off)];
    temp[idx(last + 1 - off)] = Pw[idx(last + 1)];
    int i = first, j = last, ii = 1, jj = last - off;
    while (j - i > 0) {
        const double alfi = (u - U[idx(i)]) / (U[idx(i + ord)] - U[idx(i)]);
        const double alfj = (u - U[idx(j)]) / (U[idx(j + ord)] - U[idx(j)]);
        temp[idx(ii)] = blend(Pw[idx(i)], 1.0 / alfi, temp[idx(ii - 1)], -(1.0 - alfi) / alfi);
        temp[idx(jj)] = blend(Pw[idx(j)], 1.0 / (1.0 - alfj), temp[idx(jj + 1)], -alfj / (1.0 - alfj));
        ++i, ++ii, --j, --jj;
    }
    if (j - i < 0) {
        if (distanceH(temp[idx(ii - 1)], temp[idx(jj + 1)]) > tol) return false;
    } else {
        const double alfi = (u - U[idx(i)]) / (U[idx(i + ord)] - U[idx(i)]);
        if (distanceH(Pw[idx(i)], blend(temp[idx(ii + 1)], alfi, temp[idx(ii - 1)], 1.0 - alfi)) > tol) {
            return false;
        }
    }
    for (i = first, j = last; j - i > 0; ++i, --j) {
        Pw[idx(i)] = temp[idx(i - off)];
        Pw[idx(j)] = temp[idx(j - off)];
    }
    Pw.erase(Pw.begin() + (2 * r - s - p) / 2);
    U.erase(U.begin() + r);
    return true;
}

// A tolerance on points as one on homogeneous points.
double removalTolerance(const Curve& c, double tolerance) {
    double least = c.weights.front();
    double reach = 0.0;
    for (const double w : c.weights) least = std::min(least, w);
    for (const Vec3& q : c.points) reach = std::max(reach, q.length());
    return tolerance * least / (1.0 + reach);
}

// Takes out up to `times` copies of the knot nearest t; returns how many went.
int removeKnot(int p, std::vector<double>& U, std::vector<H4>& Pw, double t, int times, double tol) {
    int removed = 0;
    while (removed < times) {
        const double near = 1e-12 * std::max(1.0, U.back() - U.front());
        int r = -1;
        int s = 0;
        for (int i = p + 1; i < static_cast<int>(Pw.size()); ++i) {
            if (std::abs(U[idx(i)] - t) <= near) {
                r = i;
                ++s;
            }
        }
        if (r < 0 || !removeOnce(p, U, Pw, r, s, tol)) break;
        ++removed;
    }
    return removed;
}

}  // namespace

Curve Curve::withoutKnot(double t, int times, double tolerance) const {
    validate();
    std::vector<H4> Pw = lifted(*this);
    std::vector<double> U = knots;
    if (removeKnot(degree, U, Pw, t, times, removalTolerance(*this, tolerance)) < times) {
        cannot("nurbs: the knot cannot be taken out: it is not there that often, or the curve "
               "needs it");
    }
    return lowered(degree, Pw, U);
}

Curve Curve::simplified(double tolerance) const {
    validate();
    std::vector<H4> Pw = lifted(*this);
    std::vector<double> U = knots;
    const double tol = removalTolerance(*this, tolerance);
    const std::vector<std::pair<double, int>> all = distinctKnots(knots);
    for (std::size_t k = 1; k + 1 < all.size(); ++k) {
        removeKnot(degree, U, Pw, all[k].first, all[k].second, tol);
    }
    return lowered(degree, Pw, U);
}

// ---------------------------------------------------------------- intersections

namespace {

constexpr int kMostPieces = 20000;

AABB boxOf(const std::vector<Vec3>& points) {
    AABB box;
    for (const Vec3& p : points) box.expand(p);
    return box;
}

bool apartBoxes(const AABB& a, const AABB& b, double gap) {
    return a.min.x > b.max.x + gap || b.min.x > a.max.x + gap || a.min.y > b.max.y + gap ||
           b.min.y > a.max.y + gap || a.min.z > b.max.z + gap || b.min.z > a.max.z + gap;
}

// Whether a piece of a curve can still be cut in two.
bool splittable(const Curve& c, double wholeRange) {
    return c.last() - c.first() > 1e-9 * wholeRange;
}

std::pair<Surface, Surface> splitSurface(const Surface& s, bool alongU, double t) {
    return {changedAlong(s, alongU, [&](const Curve& c) { return c.split(t).first; }),
            changedAlong(s, alongU, [&](const Curve& c) { return c.split(t).second; })};
}

// The longest row of the control net along one direction.
double netLength(const Surface& s, bool alongU) {
    double longest = 0.0;
    const int rows = alongU ? s.countV : s.countU;
    const int n = alongU ? s.countU : s.countV;
    for (int r = 0; r < rows; ++r) {
        double sum = 0.0;
        for (int k = 1; k < n; ++k) {
            sum += alongU ? (s.point(k, r) - s.point(k - 1, r)).length()
                          : (s.point(r, k) - s.point(r, k - 1)).length();
        }
        longest = std::max(longest, sum);
    }
    return longest;
}

[[noreturn]] void overlapping() {
    cannot("nurbs::intersect: the shapes run along each other instead of meeting at points");
}

struct CurvePair {
    const Curve* a;
    const Curve* b;
    double eps;
    double tol;
    int pieces = 0;
    std::vector<std::pair<double, double>> seeds;

    void descend(const Curve& x, const Curve& y) {
        const AABB bx = boxOf(x.points);
        const AABB by = boxOf(y.points);
        if (apartBoxes(bx, by, tol)) return;
        const double dx = bx.size().length();
        const double dy = by.size().length();
        const bool cutX = dx > eps && splittable(x, a->last() - a->first());
        const bool cutY = dy > eps && splittable(y, b->last() - b->first());
        if (!cutX && !cutY) {
            if (++pieces > kMostPieces) overlapping();
            seeds.push_back({0.5 * (x.first() + x.last()), 0.5 * (y.first() + y.last())});
        } else if (cutX && (!cutY || dx >= dy)) {
            const std::pair<Curve, Curve> halves = x.split(0.5 * (x.first() + x.last()));
            descend(halves.first, y);
            descend(halves.second, y);
        } else {
            const std::pair<Curve, Curve> halves = y.split(0.5 * (y.first() + y.last()));
            descend(x, halves.first);
            descend(x, halves.second);
        }
    }
};

// Solves the symmetric 3 by 3 system m x = r; false when it is singular.
bool solve3(const double m[3][3], const double r[3], double x[3]) {
    const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
                       m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
                       m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if (!(std::abs(det) > 1e-300)) return false;
    for (int c = 0; c < 3; ++c) {
        double k[3][3];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) k[i][j] = j == c ? r[i] : m[i][j];
        }
        x[c] = (k[0][0] * (k[1][1] * k[2][2] - k[1][2] * k[2][1]) -
                k[0][1] * (k[1][0] * k[2][2] - k[1][2] * k[2][0]) +
                k[0][2] * (k[1][0] * k[2][1] - k[1][1] * k[2][0])) / det;
    }
    return true;
}

// Whether two parameters of a curve name the same place: close together, or
// one at each end of a curve that closes on itself.
bool sameParameter(double s, double t, double first, double last, bool closed) {
    const double near = 1e-5 * (last - first);
    if (std::abs(s - t) <= near) return true;
    return closed && std::min(s, t) - first <= near && last - std::max(s, t) <= near;
}

}  // namespace

std::vector<CurveCurveHit> intersect(const Curve& a, const Curve& b) {
    a.validate();
    b.validate();
    std::vector<Vec3> all = a.points;
    all.insert(all.end(), b.points.begin(), b.points.end());
    const double scale = sizeOf(all);
    CurvePair search{&a, &b, 1e-3 * scale, 1e-8 * scale, 0, {}};
    search.descend(a, b);

    std::vector<CurveCurveHit> hits;
    for (const std::pair<double, double>& seed : search.seeds) {
        double s = seed.first;
        double t = seed.second;
        for (int pass = 0; pass < 40; ++pass) {
            const std::vector<Vec3> da = a.derivatives(s, 1);
            const std::vector<Vec3> db = b.derivatives(t, 1);
            const Vec3 r = da[0] - db[0];
            // Least squares for r + da' ds - db' dt = 0.
            const double m00 = dot(da[1], da[1]), m01 = -dot(da[1], db[1]), m11 = dot(db[1], db[1]);
            const double det = m00 * m11 - m01 * m01;
            double ds = 0.0, dt = 0.0;
            if (det > 1e-12 * m00 * m11) {
                const double r0 = -dot(r, da[1]), r1 = dot(r, db[1]);
                ds = (r0 * m11 - r1 * m01) / det;
                dt = (m00 * r1 - m01 * r0) / det;
            } else if (m00 > 0.0) {
                ds = -dot(r, da[1]) / m00;  // parallel there: slide along one
            }
            const double nextS = clampTo(s + ds, a.knots);
            const double nextT = clampTo(t + dt, b.knots);
            const bool done = std::abs(nextS - s) + std::abs(nextT - t) <=
                              1e-15 * (1.0 + std::abs(s) + std::abs(t));
            s = nextS;
            t = nextT;
            if (done) break;
        }
        const Vec3 pa = a.at(s);
        if ((pa - b.at(t)).length() > search.tol) continue;
        bool known = false;
        for (const CurveCurveHit& h : hits) {
            known = known || (sameParameter(h.a, s, a.first(), a.last(), a.closed()) &&
                              sameParameter(h.b, t, b.first(), b.last(), b.closed()));
        }
        if (!known) hits.push_back({s, t, pa});
    }
    std::sort(hits.begin(), hits.end(),
              [](const CurveCurveHit& x, const CurveCurveHit& y) { return x.a < y.a; });
    // Between two separate meetings the curves part; where they do not,
    // they share a stretch.
    for (std::size_t i = 1; i < hits.size(); ++i) {
        const Vec3 between = a.at(0.5 * (hits[i - 1].a + hits[i].a));
        if ((b.at(b.closestParameter(between)) - between).length() <= search.tol) overlapping();
    }
    return hits;
}

namespace {

struct CurveSurfacePair {
    const Curve* curve;
    const Surface* surface;
    double eps;
    double tol;
    int pieces = 0;
    std::vector<std::array<double, 3>> seeds;

    void descend(const Curve& c, const Surface& s) {
        const AABB bc = boxOf(c.points);
        const AABB bs = boxOf(s.points);
        if (apartBoxes(bc, bs, tol)) return;
        const double dc = bc.size().length();
        const double ds = bs.size().length();
        const bool cutC = dc > eps && splittable(c, curve->last() - curve->first());
        const bool canU = s.lastU() - s.firstU() > 1e-9 * (surface->lastU() - surface->firstU());
        const bool canV = s.lastV() - s.firstV() > 1e-9 * (surface->lastV() - surface->firstV());
        const bool cutS = ds > eps && (canU || canV);
        if (!cutC && !cutS) {
            if (++pieces > kMostPieces) overlapping();
            seeds.push_back({0.5 * (c.first() + c.last()), 0.5 * (s.firstU() + s.lastU()),
                             0.5 * (s.firstV() + s.lastV())});
        } else if (cutC && (!cutS || dc >= ds)) {
            const std::pair<Curve, Curve> halves = c.split(0.5 * (c.first() + c.last()));
            descend(halves.first, s);
            descend(halves.second, s);
        } else {
            const bool alongU = canU && (!canV || netLength(s, true) >= netLength(s, false));
            const double mid = alongU ? 0.5 * (s.firstU() + s.lastU()) : 0.5 * (s.firstV() + s.lastV());
            const std::pair<Surface, Surface> halves = splitSurface(s, alongU, mid);
            descend(c, halves.first);
            descend(c, halves.second);
        }
    }
};

}  // namespace

std::vector<CurveSurfaceHit> intersect(const Curve& curve, const Surface& surface) {
    curve.validate();
    surface.validate();
    std::vector<Vec3> all = curve.points;
    all.insert(all.end(), surface.points.begin(), surface.points.end());
    const double scale = sizeOf(all);
    CurveSurfacePair search{&curve, &surface, 1e-2 * scale, 1e-8 * scale, 0, {}};
    search.descend(curve, surface);

    std::vector<CurveSurfaceHit> hits;
    for (const std::array<double, 3>& seed : search.seeds) {
        double t = seed[0], u = seed[1], v = seed[2];
        for (int pass = 0; pass < 40; ++pass) {
            const std::vector<Vec3> dc = curve.derivatives(t, 1);
            const SurfacePoint sp = surface.evaluate(u, v);
            const Vec3 r = dc[0] - sp.p;
            const Vec3 columns[3] = {dc[1], -sp.du, -sp.dv};
            double m[3][3];
            double rhs[3];
            double trace = 0.0;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) m[i][j] = dot(columns[i], columns[j]);
                rhs[i] = -dot(columns[i], r);
                trace += m[i][i];
            }
            // A little damping keeps the step finite where the curve only
            // touches the surface.
            for (int i = 0; i < 3; ++i) m[i][i] += 1e-13 * trace;
            double step[3];
            if (!solve3(m, rhs, step)) break;
            const double nextT = clampTo(t + step[0], curve.knots);
            const double nextU = clampTo(u + step[1], surface.knotsU);
            const double nextV = clampTo(v + step[2], surface.knotsV);
            const bool done = std::abs(nextT - t) + std::abs(nextU - u) + std::abs(nextV - v) <=
                              1e-15 * (1.0 + std::abs(t) + std::abs(u) + std::abs(v));
            t = nextT;
            u = nextU;
            v = nextV;
            if (done) break;
        }
        const Vec3 p = curve.at(t);
        if ((p - surface.at(u, v)).length() > search.tol) continue;
        bool known = false;
        for (const CurveSurfaceHit& h : hits) {
            // The same place on the curve and in space; on the surface a
            // pole or a seam gives one point many parameters.
            known = known || (sameParameter(h.t, t, curve.first(), curve.last(), curve.closed()) &&
                              (h.point - p).length() <= 1e-6 * scale);
        }
        if (!known) hits.push_back({t, u, v, p});
    }
    std::sort(hits.begin(), hits.end(),
              [](const CurveSurfaceHit& x, const CurveSurfaceHit& y) { return x.t < y.t; });
    for (std::size_t i = 1; i < hits.size(); ++i) {
        const Vec3 between = curve.at(0.5 * (hits[i - 1].t + hits[i].t));
        const std::pair<double, double> uv = surface.closestParameters(between);
        if ((surface.at(uv.first, uv.second) - between).length() <= search.tol) overlapping();
    }
    return hits;
}

namespace {

struct CurvePlane {
    const Curve* curve;
    Vec3 point;
    Vec3 normal;
    double eps;
    double tol;
    int pieces = 0;
    std::vector<double> seeds;

    void descend(const Curve& c) {
        double least = 1e300, most = -1e300;
        for (const Vec3& p : c.points) {
            const double d = dot(p - point, normal);
            least = std::min(least, d);
            most = std::max(most, d);
        }
        if (least > tol || most < -tol) return;
        const double size = boxOf(c.points).size().length();
        if (size <= eps || !splittable(c, curve->last() - curve->first())) {
            if (++pieces > kMostPieces) {
                cannot("nurbs::intersectPlane: the curve runs along the plane instead of meeting "
                       "it at points");
            }
            seeds.push_back(0.5 * (c.first() + c.last()));
            return;
        }
        if (most - least <= tol) {
            cannot("nurbs::intersectPlane: the curve runs along the plane instead of meeting it "
                   "at points");
        }
        const std::pair<Curve, Curve> halves = c.split(0.5 * (c.first() + c.last()));
        descend(halves.first);
        descend(halves.second);
    }
};

}  // namespace

std::vector<double> intersectPlane(const Curve& curve, const Vec3& point, const Vec3& normal) {
    curve.validate();
    if (!(normal.length() > 0.0)) bad("nurbs::intersectPlane: the normal has no length");
    const double scale = sizeOf(curve.points);
    CurvePlane search{&curve, point, normal.normalized(), 1e-3 * scale, 1e-8 * scale, 0, {}};
    search.descend(curve);
    std::vector<double> hits;
    for (double t : search.seeds) {
        for (int pass = 0; pass < 60; ++pass) {
            const std::vector<Vec3> d = curve.derivatives(t, 1);
            const double slope = dot(d[1], search.normal);
            if (!(std::abs(slope) > 0.0)) break;
            const double next = clampTo(t - dot(d[0] - point, search.normal) / slope, curve.knots);
            const bool done = std::abs(next - t) <= 1e-15 * (1.0 + std::abs(t));
            t = next;
            if (done) break;
        }
        if (std::abs(dot(curve.at(t) - point, search.normal)) > search.tol) continue;
        bool known = false;
        for (const double h : hits) {
            known = known || sameParameter(h, t, curve.first(), curve.last(), false);
        }
        if (!known) hits.push_back(t);
    }
    std::sort(hits.begin(), hits.end());
    return hits;
}

// ---------------------------------------------------------------- plane sections

namespace {

struct OnSurface {
    double u = 0.0;
    double v = 0.0;
    Vec3 p;
};

// A surface and the plane that cuts it. The signed distance to the plane is
// a function of (u, v); the cut is where it is zero.
struct PlaneCut {
    const Surface* s;
    Vec3 point;
    Vec3 normal;
    double zero;       // a distance this small counts as on the plane
    double tolerance;  // how far a chord may stray from the curve

    double distance(double u, double v) const { return dot(s->at(u, v) - point, normal); }

    OnSurface at(double u, double v) const { return {u, v, s->at(u, v)}; }

    // The zero on the straight stretch of parameters between two places
    // whose distances have opposite signs (regula falsi, kept from stalling).
    OnSurface between(double u0, double v0, double f0, double u1, double v1, double f1) const {
        if (std::abs(f0) <= zero) return at(u0, v0);
        if (std::abs(f1) <= zero) return at(u1, v1);
        double a = 0.0, b = 1.0, fa = f0, fb = f1, t = 0.5;
        int kept = 0;
        for (int pass = 0; pass < 200; ++pass) {
            t = (a * fb - b * fa) / (fb - fa);
            if (!(t > a && t < b)) t = 0.5 * (a + b);
            const double ft = distance(u0 + (u1 - u0) * t, v0 + (v1 - v0) * t);
            if (std::abs(ft) <= zero || b - a <= 1e-15) break;
            if ((ft > 0.0) == (f1 > 0.0)) {
                b = t;
                fb = ft;
                if (kept == -1) fa *= 0.5;
                kept = -1;
            } else {
                a = t;
                fa = ft;
                if (kept == 1) fb *= 0.5;
                kept = 1;
            }
        }
        return at(u0 + (u1 - u0) * t, v0 + (v1 - v0) * t);
    }

    // Moves a place on the surface onto the plane, the short way.
    bool drop(OnSurface& m) const {
        for (int pass = 0; pass < 30; ++pass) {
            const SurfacePoint e = s->evaluate(m.u, m.v);
            const double d = dot(e.p - point, normal);
            if (std::abs(d) <= zero) {
                m.p = e.p;
                return true;
            }
            const double gu = dot(e.du, normal);
            const double gv = dot(e.dv, normal);
            const double g2 = gu * gu + gv * gv;
            if (!(g2 > 0.0)) return false;
            m.u = std::clamp(m.u - d * gu / g2, s->firstU(), s->lastU());
            m.v = std::clamp(m.v - d * gv / g2, s->firstV(), s->lastV());
        }
        return false;
    }

    // Points of the curve between two of its points, until the chords are
    // within the tolerance. Appends what lies strictly between a and b.
    void refine(const OnSurface& a, const OnSurface& b, int depth, std::vector<OnSurface>& out) const {
        const Vec3 chord = b.p - a.p;
        if (depth >= 16 || chord.length() <= tolerance) return;
        const double rangeU = s->lastU() - s->firstU();
        const double rangeV = s->lastV() - s->firstV();
        OnSurface m{0.5 * (a.u + b.u), 0.5 * (a.v + b.v), {}};
        const double midU = m.u, midV = m.v;
        if (!drop(m)) return;
        // Far from where it started, it fell onto another branch of the cut.
        if (std::hypot((m.u - midU) / rangeU, (m.v - midV) / rangeV) >
            std::hypot((b.u - a.u) / rangeU, (b.v - a.v) / rangeV)) {
            return;
        }
        const double along = std::clamp(dot(m.p - a.p, chord) / chord.lengthSquared(), 0.0, 1.0);
        if ((m.p - (a.p + chord * along)).length() <= tolerance) return;
        refine(a, m, depth + 1, out);
        out.push_back(m);
        refine(m, b, depth + 1, out);
    }
};

struct Piece {
    std::vector<OnSurface> points;
    bool closed = false;
};

// Pieces that end at the same point in space belong together: the cut went
// over a seam or through a pole. Both end points stay, one after the other:
// they are one place with two sets of parameters. `Pieces` is a vector of
// things with `points` (each with a place `p`) and `closed`.
// Takes out a point that follows itself: the same place with the same
// parameters. `alike` compares the parameters.
template <typename Pieces, typename Alike>
void dropRepeats(Pieces& pieces, double same, const Alike& alike) {
    for (auto& piece : pieces) {
        auto& points = piece.points;
        const auto twice = [&](const auto& a, const auto& b) {
            return (a.p - b.p).length() <= same && alike(a, b);
        };
        points.erase(std::unique(points.begin(), points.end(), twice), points.end());
        while (piece.closed && points.size() > 2 && twice(points.front(), points.back())) points.pop_back();
    }
}

template <typename Pieces>
void joinPieces(Pieces& pieces, double same) {
    const auto near = [&](const auto& a, const auto& b) { return (a.p - b.p).length() <= same; };
    for (bool again = true; again;) {
        again = false;
        for (std::size_t a = 0; a < pieces.size() && !again; ++a) {
            auto& A = pieces[a];
            if (A.closed) continue;
            if (A.points.size() > 2 && near(A.points.front(), A.points.back())) {
                A.closed = true;
                again = true;
                break;
            }
            for (std::size_t b = a + 1; b < pieces.size(); ++b) {
                auto& B = pieces[b];
                if (B.closed) continue;
                if (near(A.points.back(), B.points.back()) || near(A.points.front(), B.points.front())) {
                    std::reverse(B.points.begin(), B.points.end());
                }
                if (near(A.points.back(), B.points.front())) {
                    A.points.insert(A.points.end(), B.points.begin(), B.points.end());
                } else if (near(A.points.front(), B.points.back())) {
                    B.points.insert(B.points.end(), A.points.begin(), A.points.end());
                    A.points = std::move(B.points);
                } else {
                    continue;
                }
                pieces.erase(pieces.begin() + static_cast<std::ptrdiff_t>(b));
                again = true;
                break;
            }
        }
    }
}

}  // namespace

namespace {

// The smooth curve through the points of a cut. A point given twice (the
// two sides of a seam) is taken once.
Curve curveThrough(const std::vector<Vec3>& points, bool closed, int degree) {
    const double same = 1e-9 * sizeOf(points);
    std::vector<Vec3> through;
    for (const Vec3& p : points) {
        if (through.empty() || (p - through.back()).length() > same) through.push_back(p);
    }
    if (closed && through.size() > 1 && (through.front() - through.back()).length() > same) {
        through.push_back(through.front());
    }
    if (through.size() < 2) bad("nurbs: a curve needs at least two different points");
    return interpolate(through, std::min(degree, static_cast<int>(through.size()) - 1));
}

}  // namespace

double Section::length() const {
    double sum = 0.0;
    for (std::size_t i = 0; i + 1 < points.size(); ++i) sum += (points[i + 1] - points[i]).length();
    if (closed && points.size() > 1) sum += (points.front() - points.back()).length();
    return sum;
}

Curve Section::curve(int degree) const { return curveThrough(points, closed, degree); }

std::vector<Section> intersectPlane(const Surface& surface, const Vec3& point, const Vec3& normal,
                                    const SectionOptions& options) {
    surface.validate();
    if (!(normal.length() > 0.0)) bad("nurbs::intersectPlane: the normal has no length");
    if (options.cellsPerSpan < 1 || options.cellsPerSpan > 1024) {
        bad("nurbs::intersectPlane: cellsPerSpan must be between 1 and 1024");
    }
    if (options.tolerance < 0.0) bad("nurbs::intersectPlane: the tolerance cannot be negative");
    const double scale = sizeOf(surface.points);
    const PlaneCut cut{&surface, point, normal.normalized(), 1e-12 * scale,
                       options.tolerance > 0.0 ? options.tolerance : 1e-6 * scale};
    const double same = 1e-9 * scale;  // points this close are one point

    // The distance at the nodes of a grid over the parameters. A node on the
    // plane counts as above it, so that a cut through nodes is found once.
    const std::vector<double> us = gridParameters(surface.knotsU, options.cellsPerSpan);
    const std::vector<double> vs = gridParameters(surface.knotsV, options.cellsPerSpan);
    const int nu = static_cast<int>(us.size());
    const int nv = static_cast<int>(vs.size());
    std::vector<double> f(idx(nu * nv));
    const auto value = [&](int i, int j) -> double& { return f[idx(i + j * nu)]; };
    for (int j = 0; j < nv; ++j) {
        for (int i = 0; i < nu; ++i) {
            const double d = cut.distance(us[idx(i)], vs[idx(j)]);
            value(i, j) = std::abs(d) <= cut.zero ? 0.0 : d;
        }
    }
    const auto above = [&](int i, int j) { return value(i, j) >= 0.0; };

    // One crossing for each edge of the grid whose ends are on different
    // sides: edges along u first, then edges along v.
    const int alongU = (nu - 1) * nv;
    std::vector<int> onEdge(idx(alongU + nu * (nv - 1)), -1);
    std::vector<OnSurface> crossings;
    std::vector<std::array<int, 2>> next;  // the crossings a crossing is joined to
    const auto crossing = [&](bool horizontal, int i, int j) {
        int& known = onEdge[idx(horizontal ? i + j * (nu - 1) : alongU + i + j * nu)];
        if (known < 0) {
            const int i1 = horizontal ? i + 1 : i;
            const int j1 = horizontal ? j : j + 1;
            known = static_cast<int>(crossings.size());
            crossings.push_back(cut.between(us[idx(i)], vs[idx(j)], value(i, j), us[idx(i1)],
                                            vs[idx(j1)], value(i1, j1)));
            next.push_back({-1, -1});
        }
        return known;
    };
    const auto join = [&](int a, int b) {
        for (const std::pair<int, int> link : {std::pair<int, int>{a, b}, {b, a}}) {
            std::array<int, 2>& slots = next[idx(link.first)];
            (slots[0] < 0 ? slots[0] : slots[1]) = link.second;
        }
    };
    for (int j = 0; j + 1 < nv; ++j) {
        for (int i = 0; i + 1 < nu; ++i) {
            const bool c00 = above(i, j), c10 = above(i + 1, j);
            const bool c11 = above(i + 1, j + 1), c01 = above(i, j + 1);
            if (value(i, j) == 0.0 && value(i + 1, j) == 0.0 && value(i + 1, j + 1) == 0.0 &&
                value(i, j + 1) == 0.0 &&
                std::abs(cut.distance(0.5 * (us[idx(i)] + us[idx(i + 1)]),
                                      0.5 * (vs[idx(j)] + vs[idx(j + 1)]))) <= cut.zero) {
                cannot("nurbs::intersectPlane: the surface lies in the plane over a stretch "
                       "instead of crossing it along curves");
            }
            const int bottom = c00 != c10 ? crossing(true, i, j) : -1;
            const int right = c10 != c11 ? crossing(false, i + 1, j) : -1;
            const int top = c01 != c11 ? crossing(true, i, j + 1) : -1;
            const int left = c00 != c01 ? crossing(false, i, j) : -1;
            const int cuts = (bottom >= 0) + (right >= 0) + (top >= 0) + (left >= 0);
            if (cuts == 2) {
                int ends[2];
                int found = 0;
                for (const int e : {bottom, right, top, left}) {
                    if (e >= 0) ends[found++] = e;
                }
                join(ends[0], ends[1]);
            } else if (cuts == 4) {
                // Opposite corners alike: the middle says which pair is joined.
                const bool middle = cut.distance(0.5 * (us[idx(i)] + us[idx(i + 1)]),
                                                 0.5 * (vs[idx(j)] + vs[idx(j + 1)])) >= 0.0;
                if (middle == c00) {
                    join(bottom, right);
                    join(top, left);
                } else {
                    join(left, bottom);
                    join(right, top);
                }
            }
        }
    }

    // Walk the crossings: first from those with one neighbour (the cut runs
    // off the surface there), then round what is left (closed loops).
    std::vector<Piece> pieces;
    std::vector<char> used(crossings.size(), 0);
    const auto walk = [&](int start, bool closed) {
        Piece piece;
        piece.closed = closed;
        int before = -1;
        for (int at = start; at >= 0 && !used[idx(at)];) {
            used[idx(at)] = 1;
            piece.points.push_back(crossings[idx(at)]);
            const std::array<int, 2>& slots = next[idx(at)];
            const int onward = slots[0] != before ? slots[0] : slots[1];
            before = at;
            at = onward;
        }
        pieces.push_back(std::move(piece));
    };
    for (int c = 0; c < static_cast<int>(crossings.size()); ++c) {
        if (!used[idx(c)] && next[idx(c)][1] < 0) walk(c, false);
    }
    for (int c = 0; c < static_cast<int>(crossings.size()); ++c) {
        if (!used[idx(c)]) walk(c, true);
    }

    // Finer where the curve bends, and without points given twice (a cut
    // through a node of the grid, a row of nodes shrunk to a pole).
    const auto near = [&](const OnSurface& a, const OnSurface& b) {
        return (a.p - b.p).length() <= same;
    };
    for (Piece& piece : pieces) {
        std::vector<OnSurface> fine;
        const std::size_t n = piece.points.size();
        for (std::size_t k = 0; k < n; ++k) {
            const OnSurface& a = piece.points[k];
            if (fine.empty() || !near(fine.back(), a)) fine.push_back(a);
            if (k + 1 < n || piece.closed) cut.refine(a, piece.points[(k + 1) % n], 0, fine);
        }
        if (piece.closed && fine.size() > 1 && near(fine.front(), fine.back())) fine.pop_back();
        piece.points = std::move(fine);
    }
    pieces.erase(std::remove_if(pieces.begin(), pieces.end(),
                                [](const Piece& piece) { return piece.points.size() < 2; }),
                 pieces.end());

    joinPieces(pieces, same);
    const double likeU = 1e-9 * (surface.lastU() - surface.firstU());
    const double likeV = 1e-9 * (surface.lastV() - surface.firstV());
    dropRepeats(pieces, same, [&](const OnSurface& a, const OnSurface& b) {
        return std::abs(a.u - b.u) <= likeU && std::abs(a.v - b.v) <= likeV;
    });

    std::vector<Section> sections;
    for (Piece& piece : pieces) {
        // One direction for every curve: along (surface normal) x (plane normal).
        const std::size_t k = (piece.points.size() - 1) / 2;
        const OnSurface& here = piece.points[k];
        const OnSurface& there = piece.points[k + 1];
        const SurfacePoint e = surface.evaluate(0.5 * (here.u + there.u), 0.5 * (here.v + there.v));
        if (dot(there.p - here.p, cross(cross(e.du, e.dv), cut.normal)) < 0.0) {
            std::reverse(piece.points.begin(), piece.points.end());
        }
        Section section;
        section.closed = piece.closed;
        for (const OnSurface& q : piece.points) {
            section.points.push_back(q.p);
            section.uv.emplace_back(q.u, q.v);
        }
        sections.push_back(std::move(section));
    }
    return sections;
}

// ---------------------------------------------------------------- surface with surface

namespace {

struct OnBoth {
    double ua = 0.0, va = 0.0;  // on the first surface
    double ub = 0.0, vb = 0.0;  // on the second
    Vec3 p;
};

// Solves a 4 by 4 system in place; false when it has no single answer.
bool solve4(double m[4][5]) {
    for (int c = 0; c < 4; ++c) {
        int best = c;
        for (int r = c + 1; r < 4; ++r) {
            if (std::abs(m[r][c]) > std::abs(m[best][c])) best = r;
        }
        if (!(std::abs(m[best][c]) > 1e-300)) return false;
        for (int k = 0; k < 5; ++k) std::swap(m[c][k], m[best][k]);
        for (int r = 0; r < 4; ++r) {
            if (r == c) continue;
            const double factor = m[r][c] / m[c][c];
            for (int k = c; k < 5; ++k) m[r][k] -= factor * m[c][k];
        }
    }
    for (int c = 0; c < 4; ++c) m[c][4] /= m[c][c];
    return true;
}

struct SurfacePair {
    const Surface* a;
    const Surface* b;
    double zero;       // a gap this small counts as closed
    double tolerance;  // how far a chord may stray from the curve

    // The direction of the curve at a point of it (not of unit length; zero
    // where the surfaces touch).
    Vec3 along(const OnBoth& q) const {
        const SurfacePoint ea = a->evaluate(q.ua, q.va);
        const SurfacePoint eb = b->evaluate(q.ub, q.vb);
        return cross(cross(ea.du, ea.dv).normalized(), cross(eb.du, eb.dv).normalized());
    }

    // Moves a guess onto both surfaces, within the plane through `through`
    // square to the unit vector `across`: Newton's method in four unknowns.
    bool settle(OnBoth& m, const Vec3& through, const Vec3& across) const {
        for (int pass = 0; pass < 40; ++pass) {
            const SurfacePoint ea = a->evaluate(m.ua, m.va);
            const SurfacePoint eb = b->evaluate(m.ub, m.vb);
            const Vec3 gap = ea.p - eb.p;
            const double off = dot(ea.p - through, across);
            if (gap.length() <= zero && std::abs(off) <= zero) {
                m.p = ea.p;
                return true;
            }
            double sys[4][5] = {{ea.du.x, ea.dv.x, -eb.du.x, -eb.dv.x, -gap.x},
                                {ea.du.y, ea.dv.y, -eb.du.y, -eb.dv.y, -gap.y},
                                {ea.du.z, ea.dv.z, -eb.du.z, -eb.dv.z, -gap.z},
                                {dot(ea.du, across), dot(ea.dv, across), 0.0, 0.0, -off}};
            if (!solve4(sys)) return false;
            m.ua = std::clamp(m.ua + sys[0][4], a->firstU(), a->lastU());
            m.va = std::clamp(m.va + sys[1][4], a->firstV(), a->lastV());
            m.ub = std::clamp(m.ub + sys[2][4], b->firstU(), b->lastU());
            m.vb = std::clamp(m.vb + sys[3][4], b->firstV(), b->lastV());
        }
        // Rounding can keep the last digits from settling: close enough is
        // still on both surfaces for every use made of the point.
        const SurfacePoint ea = a->evaluate(m.ua, m.va);
        const SurfacePoint eb = b->evaluate(m.ub, m.vb);
        if ((ea.p - eb.p).length() <= 1e3 * zero && std::abs(dot(ea.p - through, across)) <= 1e3 * zero) {
            m.p = ea.p;
            return true;
        }
        return false;
    }

    // Points of the curve between two of its points, until the chords are
    // within the tolerance. Appends what lies strictly between p and q.
    void refine(const OnBoth& p, const OnBoth& q, int depth, std::vector<OnBoth>& out) const {
        const Vec3 chord = q.p - p.p;
        const double length = chord.length();
        if (depth >= 16 || length <= tolerance) return;
        // Half way; should no point be found there, a little to either side.
        for (const double share : {0.5, 0.4, 0.6}) {
            if (between(p, q, share, depth, out)) return;
        }
    }

    // One point of the curve at a share of the way from p to q, and on
    // from there. False when no point was found.
    bool between(const OnBoth& p, const OnBoth& q, double share, int depth, std::vector<OnBoth>& out) const {
        const Vec3 chord = q.p - p.p;
        const double length = chord.length();
        const Vec3 middle = p.p + chord * share;
        OnBoth m{p.ua + (q.ua - p.ua) * share, p.va + (q.va - p.va) * share, p.ub + (q.ub - p.ub) * share,
                 p.vb + (q.vb - p.vb) * share, {}};
        // A straight line between the parameters of the two points is what a
        // trimmed face takes for the curve: how far that strays from the
        // chord, sideways, on either surface. Where a surface is squeezed
        // (near a pole) it can be far although the chord itself is close.
        const auto astray = [&](const Vec3& on) {
            const Vec3 from = on - p.p;
            const Vec3 unit = chord / length;
            return (from - unit * dot(from, unit)).length();
        };
        double stray = 0.0;
        // Parameters far apart for points close in space: a seam or a pole
        // lies between them, and half way between the parameters is nowhere.
        const bool seamA = std::abs(q.ua - p.ua) > 0.5 * (a->lastU() - a->firstU()) ||
                           std::abs(q.va - p.va) > 0.5 * (a->lastV() - a->firstV());
        const bool seamB = std::abs(q.ub - p.ub) > 0.5 * (b->lastU() - b->firstU()) ||
                           std::abs(q.vb - p.vb) > 0.5 * (b->lastV() - b->firstV());
        if (seamA) {
            const std::pair<double, double> uv = a->closestParameters(middle);
            m.ua = uv.first;
            m.va = uv.second;
        } else {
            stray = std::max(stray, astray(a->at(m.ua, m.va)));
        }
        if (seamB) {
            const std::pair<double, double> uv = b->closestParameters(middle);
            m.ub = uv.first;
            m.vb = uv.second;
        } else {
            stray = std::max(stray, astray(b->at(m.ub, m.vb)));
        }
        // The same share of the way between the parameters must also be the
        // same place on both surfaces: a face cut part of the way along is
        // cut there on each by its own parameters, and a surface whose
        // parameter does not run evenly along a straight line (the wall of
        // a prism against a plane) would be cut somewhere else.
        if (!seamA && !seamB) {
            const Vec3 unit = chord / length;
            for (const double t : {0.25, 0.5, 0.75}) {
                const Vec3 onA = a->at(p.ua + (q.ua - p.ua) * t, p.va + (q.va - p.va) * t);
                const Vec3 onB = b->at(p.ub + (q.ub - p.ub) * t, p.vb + (q.vb - p.vb) * t);
                stray = std::max(stray, std::abs(dot(onA - onB, unit)));
            }
        }
        if (!settle(m, middle, chord / length)) return false;
        const double sag = (m.p - middle).length();
        if (sag > 0.5 * length) return true;  // it fell onto another branch
        if (sag <= tolerance && stray <= tolerance) return true;
        refine(p, m, depth + 1, out);
        out.push_back(m);
        refine(m, q, depth + 1, out);
        return true;
    }
};

struct BothPiece {
    std::vector<OnBoth> points;
    bool closed = false;
};

// Where to search along one direction of a surface: the two ends, and in
// every stretch between knots `cells` lines at uneven places, so that a
// curve through a knot line or through the middle of a symmetric shape does
// not run through the crossings of the lines.
std::vector<double> searchLines(const std::vector<double>& U, int cells) {
    const std::vector<double> stops = breaks(U);
    std::vector<double> lines{stops.front()};
    for (std::size_t k = 0; k + 1 < stops.size(); ++k) {
        for (int c = 0; c < cells; ++c) {
            lines.push_back(stops[k] + (stops[k + 1] - stops[k]) * (c + 0.381966) / cells);
        }
    }
    lines.push_back(stops.back());
    return lines;
}

int stretchOf(const std::vector<double>& lines, double t) {
    const int at = static_cast<int>(std::upper_bound(lines.begin(), lines.end(), t) - lines.begin()) - 1;
    return std::clamp(at, 0, static_cast<int>(lines.size()) - 2);
}

template <typename Points>
double polylineLength(const Points& points, bool closed) {
    double sum = 0.0;
    for (std::size_t i = 0; i + 1 < points.size(); ++i) sum += (points[i + 1] - points[i]).length();
    if (closed && points.size() > 1) sum += (points.front() - points.back()).length();
    return sum;
}

}  // namespace

double IntersectionCurve::length() const { return polylineLength(points, closed); }

Curve IntersectionCurve::curve(int degree) const { return curveThrough(points, closed, degree); }

namespace {

// How finely the search grid over a surface divides it, in space: the
// length of the control polygon along each direction, through the middle
// of the net, shared out over the search lines that way; the finer of the
// two. A loop is found when it is wider than that one way (round a
// cylinder, its lines along the axis catch any loop that goes round it).
double searchCell(const Surface& s, int cellsPerSpan) {
    const auto polygon = [&](bool alongU) {
        const int n = alongU ? s.countU : s.countV;
        const int m = alongU ? s.countV / 2 : s.countU / 2;
        double length = 0.0;
        for (int k = 1; k < n; ++k) {
            const Vec3& p = alongU ? s.point(k - 1, m) : s.point(m, k - 1);
            const Vec3& q = alongU ? s.point(k, m) : s.point(m, k);
            length += (q - p).length();
        }
        return length;
    };
    const double u = polygon(true) / static_cast<double>(searchLines(s.knotsU, cellsPerSpan).size() - 1);
    const double v = polygon(false) / static_cast<double>(searchLines(s.knotsV, cellsPerSpan).size() - 1);
    return std::min(u, v);
}

}  // namespace

std::vector<IntersectionCurve> intersectOnGrid(const Surface& a, const Surface& b, const SectionOptions& options);

std::vector<IntersectionCurve> intersect(const Surface& a, const Surface& b,
                                         const SectionOptions& options) {
    a.validate();
    b.validate();
    if (options.cellsPerSpan < 1 || options.cellsPerSpan > 1024) {
        bad("nurbs::intersect: cellsPerSpan must be between 1 and 1024");
    }
    if (options.tolerance < 0.0) bad("nurbs::intersect: the tolerance cannot be negative");
    // The search runs along a grid over one of the two surfaces, and a loop
    // smaller than its cells can be missed or come out garbled (a small hole
    // in a wide plate): the grid goes over the surface with the finer cells.
    if (searchCell(b, options.cellsPerSpan) < 0.7 * searchCell(a, options.cellsPerSpan)) {
        std::vector<IntersectionCurve> curves = intersectOnGrid(b, a, options);
        for (IntersectionCurve& curve : curves) {
            std::swap(curve.uvA, curve.uvB);
            // The other way round runs along (normal of b) x (normal of a).
            std::reverse(curve.points.begin(), curve.points.end());
            std::reverse(curve.uvA.begin(), curve.uvA.end());
            std::reverse(curve.uvB.begin(), curve.uvB.end());
        }
        return curves;
    }
    return intersectOnGrid(a, b, options);
}

std::vector<IntersectionCurve> intersectOnGrid(const Surface& a, const Surface& b, const SectionOptions& options) {
    if (options.cellsPerSpan < 1 || options.cellsPerSpan > 1024) {
        bad("nurbs::intersect: cellsPerSpan must be between 1 and 1024");
    }
    if (options.tolerance < 0.0) bad("nurbs::intersect: the tolerance cannot be negative");
    std::vector<Vec3> all = a.points;
    all.insert(all.end(), b.points.begin(), b.points.end());
    const double scale = sizeOf(all);
    const double same = 1e-9 * scale;
    const SurfacePair pair{&a, &b, 1e-12 * scale,
                           options.tolerance > 0.0 ? options.tolerance : 1e-6 * scale};
    if (apartBoxes(boxOf(a.points), boxOf(b.points), same)) return {};

    // The lines of a grid over the first surface, as curves in space, cut
    // the second surface in points of the curves looked for. Each point is
    // on a side of one or two cells of the grid.
    const std::vector<double> us = searchLines(a.knotsU, options.cellsPerSpan);
    const std::vector<double> vs = searchLines(a.knotsV, options.cellsPerSpan);
    const int nu = static_cast<int>(us.size());
    const int nv = static_cast<int>(vs.size());
    std::vector<OnBoth> found;
    std::vector<std::vector<int>> inCell(idx((nu - 1) * (nv - 1)));
    const auto put = [&](int i, int j, int which) {
        if (i >= 0 && i < nu - 1 && j >= 0 && j < nv - 1) inCell[idx(i + j * (nu - 1))].push_back(which);
    };
    const auto hitsOf = [&](const Curve& curve, const Surface& surface) {
        if (boxOf(curve.points).size().length() <= same) return std::vector<CurveSurfaceHit>();  // a pole
        try {
            return intersect(curve, surface);
        } catch (const std::runtime_error&) {
            cannot("nurbs::intersect: the surfaces lie on each other along a curve or over a "
                   "stretch instead of cutting through each other");
        }
    };
    for (int i = 0; i < nu; ++i) {
        for (const CurveSurfaceHit& h : hitsOf(a.isoU(us[idx(i)]), b)) {
            const int j = stretchOf(vs, h.t);
            found.push_back({us[idx(i)], h.t, h.u, h.v, h.point});
            put(i - 1, j, static_cast<int>(found.size()) - 1);
            put(i, j, static_cast<int>(found.size()) - 1);
        }
    }
    for (int j = 0; j < nv; ++j) {
        for (const CurveSurfaceHit& h : hitsOf(a.isoV(vs[idx(j)]), b)) {
            const int i = stretchOf(us, h.t);
            found.push_back({h.t, vs[idx(j)], h.u, h.v, h.point});
            put(i, j - 1, static_cast<int>(found.size()) - 1);
            put(i, j, static_cast<int>(found.size()) - 1);
        }
    }
    // Where a curve leaves the second surface it ends inside a cell: the
    // border of the second surface cuts the first one there.
    const std::size_t onLines = found.size();  // from here on: ends at the border of b
    for (int side = 0; side < 4; ++side) {
        const bool alongV = side < 2;  // the border at a fixed u runs along v
        const double fixed = side == 0 ? b.firstU() : side == 1 ? b.lastU() : side == 2 ? b.firstV() : b.lastV();
        for (const CurveSurfaceHit& h : hitsOf(alongV ? b.isoU(fixed) : b.isoV(fixed), a)) {
            found.push_back({h.u, h.v, alongV ? fixed : h.t, alongV ? h.t : fixed, h.point});
            put(stretchOf(us, h.u), stretchOf(vs, h.v), static_cast<int>(found.size()) - 1);
        }
    }

    // The same point found twice in a cell is one point: a curve that leaves
    // both surfaces at the same place is found by the border of each. Two
    // borders of the second surface at one point are a seam of it, which the
    // curve runs over without ending: those stay two points, joined to each
    // other, each with the parameters of its side.
    const auto atBorderOnly = [&](int k) { return static_cast<std::size_t>(k) >= onLines; };
    std::vector<int> standsFor(found.size());
    for (std::size_t k = 0; k < found.size(); ++k) standsFor[k] = static_cast<int>(k);
    std::vector<std::pair<int, int>> seams;
    for (std::vector<int>& cell : inCell) {
        for (std::size_t x = 0; x < cell.size(); ++x) {
            for (std::size_t y = x + 1; y < cell.size(); ++y) {
                const int p = standsFor[idx(cell[x])];
                const int q = standsFor[idx(cell[y])];
                if (p == q || (found[idx(p)].p - found[idx(q)].p).length() > same) continue;
                if (atBorderOnly(p) && atBorderOnly(q)) {
                    seams.emplace_back(p, q);
                    continue;
                }
                const int keep = atBorderOnly(p) ? q : p;  // the one on a line of the grid
                const int drop = keep == p ? q : p;
                for (int& other : standsFor) {
                    if (other == drop) other = keep;
                }
            }
        }
    }
    for (std::vector<int>& cell : inCell) {
        std::vector<int> distinct;
        for (const int k : cell) {
            const int p = standsFor[idx(k)];
            if (std::find(distinct.begin(), distinct.end(), p) == distinct.end()) distinct.push_back(p);
        }
        cell = std::move(distinct);
    }

    // Inside a cell the points are joined two and two: first in the cells
    // with just two, where there is no choice. With more than two, the pairs
    // whose connecting line runs best along the curve at both ends and has
    // curve half way along it; but never two points that the cell next door
    // has joined already, which would close a ring of two (a curve that dips
    // over a line of the grid and back is joined on the far side of the
    // line, and on the near side each point goes its own way).
    std::vector<Vec3> direction(found.size());
    std::vector<char> hasDirection(found.size(), 0);
    const auto directionAt = [&](int k) {
        if (!hasDirection[idx(k)]) {
            direction[idx(k)] = pair.along(found[idx(k)]).normalized();
            hasDirection[idx(k)] = 1;
        }
        return direction[idx(k)];
    };
    std::vector<std::array<int, 2>> next(found.size(), std::array<int, 2>{-1, -1});
    const auto join = [&](int p, int q) {
        for (const std::pair<int, int> link : {std::pair<int, int>{p, q}, {q, p}}) {
            std::array<int, 2>& slots = next[idx(link.first)];
            if (slots[0] < 0) {
                slots[0] = link.second;
            } else if (slots[1] < 0) {
                slots[1] = link.second;
            }
        }
    };
    const auto joined = [&](int p, int q) { return next[idx(p)][0] == q || next[idx(p)][1] == q; };
    for (const std::pair<int, int>& seam : seams) {
        const int p = standsFor[idx(seam.first)];
        const int q = standsFor[idx(seam.second)];
        if (p != q && !joined(p, q)) join(p, q);
    }
    // Parameters on the second surface far apart: its seam lies between.
    const auto overSeam = [&](const OnBoth& p, const OnBoth& q) {
        return std::abs(q.ub - p.ub) > 0.5 * (b.lastU() - b.firstU()) ||
               std::abs(q.vb - p.vb) > 0.5 * (b.lastV() - b.firstV());
    };
    for (const std::vector<int>& cell : inCell) {
        if (cell.size() == 2 && !joined(cell[0], cell[1])) join(cell[0], cell[1]);
    }
    for (std::size_t at = 0; at < inCell.size(); ++at) {
        const std::vector<int>& cell = inCell[at];
        const int ci = static_cast<int>(at) % (nu - 1);
        const int cj = static_cast<int>(at) / (nu - 1);
        const double slackU = 0.05 * (us[idx(ci + 1)] - us[idx(ci)]);
        const double slackV = 0.05 * (vs[idx(cj + 1)] - vs[idx(cj)]);
        if (cell.size() > 2) {
            struct Candidate {
                double cost;
                int p, q;
            };
            std::vector<Candidate> candidates;
            for (std::size_t x = 0; x < cell.size(); ++x) {
                for (std::size_t y = x + 1; y < cell.size(); ++y) {
                    if (joined(cell[x], cell[y])) continue;
                    const Vec3 d = found[idx(cell[y])].p - found[idx(cell[x])].p;
                    double cost = 0.0;
                    if (d.length() > same) {
                        const Vec3 unit = d.normalized();
                        cost = 2.0 - std::abs(dot(unit, directionAt(cell[x]))) -
                               std::abs(dot(unit, directionAt(cell[y])));
                        // Two points of one stretch of curve have curve half
                        // way between them, close to the straight line.
                        const OnBoth& p = found[idx(cell[x])];
                        const OnBoth& q = found[idx(cell[y])];
                        const Vec3 middle = (p.p + q.p) * 0.5;
                        OnBoth m{0.5 * (p.ua + q.ua), 0.5 * (p.va + q.va), 0.5 * (p.ub + q.ub),
                                 0.5 * (p.vb + q.vb), {}};
                        if (overSeam(p, q)) {
                            // Joined only when nothing better offers: where
                            // the seam was found, each side has its own point.
                            cost += 10.0;
                            const std::pair<double, double> uv = b.closestParameters(middle);
                            m.ub = uv.first;
                            m.vb = uv.second;
                        }
                        if (!pair.settle(m, middle, unit)) {
                            cost += 10.0;
                        } else {
                            cost += 4.0 * (m.p - middle).length() / d.length();
                            // ... and inside this cell: outside it, that is
                            // another stretch of the curve.
                            if (m.ua < us[idx(ci)] - slackU || m.ua > us[idx(ci + 1)] + slackU ||
                                m.va < vs[idx(cj)] - slackV || m.va > vs[idx(cj + 1)] + slackV) {
                                cost += 10.0;
                            }
                        }
                    }
                    candidates.push_back({cost, cell[x], cell[y]});
                }
            }
            std::sort(candidates.begin(), candidates.end(),
                      [](const Candidate& x, const Candidate& y) { return x.cost < y.cost; });
            std::vector<int> taken;
            for (const Candidate& c : candidates) {
                if (std::find(taken.begin(), taken.end(), c.p) != taken.end() ||
                    std::find(taken.begin(), taken.end(), c.q) != taken.end()) {
                    continue;
                }
                join(c.p, c.q);
                taken.push_back(c.p);
                taken.push_back(c.q);
            }
        }
    }

    // Walk the points: first from those with one neighbour (the curve ends
    // there), then round what is left (closed curves).
    std::vector<BothPiece> pieces;
    std::vector<char> used(found.size(), 0);
    const auto walk = [&](int start, bool closed) {
        BothPiece piece;
        piece.closed = closed;
        int before = -1;
        for (int at = start; at >= 0 && !used[idx(at)];) {
            used[idx(at)] = 1;
            piece.points.push_back(found[idx(at)]);
            const std::array<int, 2>& slots = next[idx(at)];
            const int onward = slots[0] != before ? slots[0] : slots[1];
            before = at;
            at = onward;
        }
        pieces.push_back(std::move(piece));
    };
    for (int k = 0; k < static_cast<int>(found.size()); ++k) {
        if (!used[idx(k)] && next[idx(k)][0] >= 0 && next[idx(k)][1] < 0) walk(k, false);
    }
    for (int k = 0; k < static_cast<int>(found.size()); ++k) {
        if (!used[idx(k)] && next[idx(k)][0] >= 0) walk(k, true);
    }

    const double likeUa = 1e-9 * (a.lastU() - a.firstU()), likeVa = 1e-9 * (a.lastV() - a.firstV());
    const double likeUb = 1e-9 * (b.lastU() - b.firstU()), likeVb = 1e-9 * (b.lastV() - b.firstV());
    const auto alike = [&](const OnBoth& p, const OnBoth& q) {
        return std::abs(p.ua - q.ua) <= likeUa && std::abs(p.va - q.va) <= likeVa &&
               std::abs(p.ub - q.ub) <= likeUb && std::abs(p.vb - q.vb) <= likeVb;
    };
    const auto near = [&](const OnBoth& p, const OnBoth& q) {
        return (p.p - q.p).length() <= same && alike(p, q);
    };
    for (BothPiece& piece : pieces) {
        std::vector<OnBoth> fine;
        const std::size_t n = piece.points.size();
        for (std::size_t k = 0; k < n; ++k) {
            const OnBoth& p = piece.points[k];
            if (fine.empty() || !near(fine.back(), p)) fine.push_back(p);
            if (k + 1 < n || piece.closed) pair.refine(p, piece.points[(k + 1) % n], 0, fine);
        }
        if (piece.closed && fine.size() > 1 && near(fine.front(), fine.back())) fine.pop_back();
        piece.points = std::move(fine);
    }
    pieces.erase(std::remove_if(pieces.begin(), pieces.end(),
                                [](const BothPiece& piece) { return piece.points.size() < 2; }),
                 pieces.end());
    joinPieces(pieces, same);
    dropRepeats(pieces, same, alike);

    // A curve cannot end in the middle of both surfaces. Where one seems to
    // (the walk lost it in a cell it turns sharply in), the nearest other
    // loose end within a cell or two is where it goes on: of another piece,
    // or its own other end.
    {
        const auto loose = [&](const OnBoth& q) {
            const auto within = [](double t, double low, double high) {
                const double edge = 1e-9 * (high - low);
                return t > low + edge && t < high - edge;
            };
            return within(q.ua, a.firstU(), a.lastU()) && within(q.va, a.firstV(), a.lastV()) &&
                   within(q.ub, b.firstU(), b.lastU()) && within(q.vb, b.firstV(), b.lastV());
        };
        const auto reach = [&](const OnBoth& q) {  // twice across the cell of the lattice it is in
            const std::size_t i = idx(stretchOf(us, q.ua)), j = idx(stretchOf(vs, q.va));
            const SurfacePoint e = a.evaluate(q.ua, q.va);
            return 2.0 * (e.du.length() * (us[i + 1] - us[i]) + e.dv.length() * (vs[j + 1] - vs[j]));
        };
        struct End {
            std::size_t piece;
            bool back;
        };
        for (bool again = true; again;) {
            again = false;
            std::vector<End> ends;
            for (std::size_t k = 0; k < pieces.size(); ++k) {
                if (pieces[k].closed || pieces[k].points.size() < 2) continue;
                if (loose(pieces[k].points.front())) ends.push_back({k, false});
                if (loose(pieces[k].points.back())) ends.push_back({k, true});
            }
            const auto at = [&](const End& end) -> const OnBoth& {
                return end.back ? pieces[end.piece].points.back() : pieces[end.piece].points.front();
            };
            double least = 1e300;
            std::size_t one = 0, other = 0;
            for (std::size_t i = 0; i < ends.size(); ++i) {
                for (std::size_t j = i + 1; j < ends.size(); ++j) {
                    if (ends[i].piece == ends[j].piece && pieces[ends[i].piece].points.size() < 3) continue;
                    const double gap = (at(ends[i]).p - at(ends[j]).p).length();
                    if (gap < least && gap <= std::min(reach(at(ends[i])), reach(at(ends[j])))) {
                        least = gap;
                        one = i;
                        other = j;
                    }
                }
            }
            if (!(least < 1e300)) break;
            again = true;
            std::vector<OnBoth> bridge;
            if (ends[one].piece == ends[other].piece) {
                BothPiece& piece = pieces[ends[one].piece];
                pair.refine(piece.points.back(), piece.points.front(), 0, bridge);
                piece.points.insert(piece.points.end(), bridge.begin(), bridge.end());
                piece.closed = true;
                continue;
            }
            // The first piece is made to end where the second begins.
            BothPiece& first = pieces[ends[one].piece];
            BothPiece& second = pieces[ends[other].piece];
            if (!ends[one].back) std::reverse(first.points.begin(), first.points.end());
            if (ends[other].back) std::reverse(second.points.begin(), second.points.end());
            pair.refine(first.points.back(), second.points.front(), 0, bridge);
            first.points.insert(first.points.end(), bridge.begin(), bridge.end());
            first.points.insert(first.points.end(), second.points.begin(), second.points.end());
            pieces.erase(pieces.begin() + static_cast<std::ptrdiff_t>(ends[other].piece));
        }
        joinPieces(pieces, same);
        dropRepeats(pieces, same, alike);
    }

    std::vector<IntersectionCurve> curves;
    for (BothPiece& piece : pieces) {
        // One direction for every curve: along (normal of a) x (normal of b).
        const std::size_t k = (piece.points.size() - 1) / 2;
        const Vec3 forward = pair.along(piece.points[k]) + pair.along(piece.points[k + 1]);
        if (dot(piece.points[k + 1].p - piece.points[k].p, forward) < 0.0) {
            std::reverse(piece.points.begin(), piece.points.end());
        }
        IntersectionCurve curve;
        curve.closed = piece.closed;
        for (const OnBoth& q : piece.points) {
            curve.points.push_back(q.p);
            curve.uvA.emplace_back(q.ua, q.va);
            curve.uvB.emplace_back(q.ub, q.vb);
        }
        curves.push_back(std::move(curve));
    }
    return curves;
}

// ---------------------------------------------------------------- unclamped knots

namespace {

// Makes the start of a spline clamped: its first knot of use, U[p], is
// repeated until the curve starts at a control point, and what lies before
// is dropped.
void clampStart(int p, std::vector<double>& U, std::vector<H4>& Pw) {
    const double a = U[idx(p)];
    for (;;) {
        int last = p;
        while (U[idx(last + 1)] == a) ++last;
        int copies = 0;
        for (const double u : U) copies += u == a ? 1 : 0;
        if (copies >= p) {
            // The knot sits at last - p + 1 .. last, at least.
            Pw.erase(Pw.begin(), Pw.begin() + (last - p));
            U.erase(U.begin(), U.begin() + (last - p + 1));
            U.insert(U.begin(), a);
            return;
        }
        std::vector<H4> Q(Pw.size() + 1);
        const int n = static_cast<int>(Pw.size());
        for (int i = 0; i <= n; ++i) {
            if (i <= last - p) {
                Q[idx(i)] = Pw[idx(i)];
            } else if (i > last) {
                Q[idx(i)] = Pw[idx(i - 1)];
            } else {
                const double s = (a - U[idx(i)]) / (U[idx(i + p)] - U[idx(i)]);
                H4 h{};
                addScaled(h, Pw[idx(i)], s);
                addScaled(h, Pw[idx(i - 1)], 1.0 - s);
                Q[idx(i)] = h;
            }
        }
        U.insert(U.begin() + last + 1, a);
        Pw = std::move(Q);
    }
}

// Whether the knots are clamped already (or too malformed to say, which
// validation then reports).
bool isClamped(const std::vector<double>& U, int p, int n) {
    if (p < 1 || n < p + 1 || U.size() != idx(n + p + 1)) return true;
    return U[idx(p)] == U[0] && U[idx(n)] == U.back();
}

void clampBoth(int p, std::vector<double>& U, std::vector<H4>& Pw, const std::string& who) {
    const int n = static_cast<int>(Pw.size());
    if (p < 1) bad(who + "the degree must be 1 or more");
    if (n < p + 1) bad(who + "degree + 1 or more control points are needed");
    if (U.size() != idx(n + p + 1)) {
        bad(who + std::to_string(n) + " control points of degree " + std::to_string(p) + " need " +
            std::to_string(n + p + 1) + " knots, not " + std::to_string(U.size()));
    }
    for (std::size_t i = 0; i < U.size(); ++i) {
        if (!std::isfinite(U[i])) bad(who + "a knot is not a number");
        if (i > 0 && U[i] < U[i - 1]) bad(who + "the knots must not decrease");
    }
    if (!(U[idx(n)] > U[idx(p)])) bad(who + "the knots span no range");
    clampStart(p, U, Pw);
    // The end is the start of the curve run backwards.
    const auto turnRound = [&] {
        std::reverse(Pw.begin(), Pw.end());
        std::reverse(U.begin(), U.end());
        for (double& u : U) u = -u;
    };
    turnRound();
    clampStart(p, U, Pw);
    turnRound();
}

}  // namespace

Curve fromUnclamped(int degree, std::vector<Vec3> points, std::vector<double> knots,
                    std::vector<double> weights) {
    const std::string who = "nurbs curve: ";
    if (isClamped(knots, degree, count(points))) {
        return makeCurve(degree, std::move(points), std::move(knots), std::move(weights));
    }
    if (weights.empty()) weights.assign(points.size(), 1.0);
    if (weights.size() != points.size()) bad(who + "there must be one weight for each control point");
    std::vector<H4> Pw;
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!(weights[i] > 0.0)) bad(who + "the weights must be positive");
        Pw.push_back(lift(points[i], weights[i]));
    }
    clampBoth(degree, knots, Pw, who);
    Curve c = lowered(degree, Pw, knots);
    c.validate();
    return c;
}

Surface fromUnclamped(int degreeU, int degreeV, int countU, int countV, std::vector<Vec3> points,
                      std::vector<double> knotsU, std::vector<double> knotsV,
                      std::vector<double> weights) {
    const std::string who = "nurbs surface: ";
    if (isClamped(knotsU, degreeU, countU) && isClamped(knotsV, degreeV, countV)) {
        return makeSurface(degreeU, degreeV, countU, countV, std::move(points), std::move(knotsU),
                           std::move(knotsV), std::move(weights));
    }
    if (countU < 1 || countV < 1 || points.size() != idx(countU) * idx(countV)) {
        bad(who + "there must be countU * countV control points");
    }
    if (weights.empty()) weights.assign(points.size(), 1.0);
    if (weights.size() != points.size()) bad(who + "there must be one weight for each control point");
    for (const double w : weights) {
        if (!(w > 0.0)) bad(who + "the weights must be positive");
    }
    // Along u for every row, then along v for every row of the result.
    std::vector<std::vector<H4>> rows(idx(countV));
    std::vector<double> clampedU;
    for (int j = 0; j < countV; ++j) {
        for (int i = 0; i < countU; ++i) {
            rows[idx(j)].push_back(lift(points[idx(i * countV + j)], weights[idx(i * countV + j)]));
        }
        clampedU = knotsU;
        clampBoth(degreeU, clampedU, rows[idx(j)], who + "along u, ");
    }
    const int newU = static_cast<int>(rows.front().size());
    std::vector<Curve> across;
    std::vector<double> clampedV;
    for (int i = 0; i < newU; ++i) {
        std::vector<H4> Pw;
        for (int j = 0; j < countV; ++j) Pw.push_back(rows[idx(j)][idx(i)]);
        clampedV = knotsV;
        clampBoth(degreeV, clampedV, Pw, who + "along v, ");
        across.push_back(lowered(degreeV, Pw, clampedV));
    }
    Surface s = fromRows(across, false, degreeU, clampedU);
    s.validate();
    return s;
}

}  // namespace cad::nurbs

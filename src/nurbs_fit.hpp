// Interpolation with B-splines at parameters of the caller's choosing:
// shared by the constructions that fit new curves and surfaces to old ones.
// Not part of the library's interface.

#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "cad/vec3.hpp"

namespace cad::nurbs::fit {

inline std::size_t idx(int i) { return static_cast<std::size_t>(i); }

// The knot span that holds u: the largest i with knots[i] <= u < knots[i + 1],
// kept inside the spans that have basis functions.
inline int spanOf(int count, int degree, double u, const std::vector<double>& knots) {
    if (u >= knots[idx(count)]) return count - 1;
    if (u <= knots[idx(degree)]) return degree;
    int low = degree, high = count;
    while (high - low > 1) {
        const int mid = (low + high) / 2;
        (u < knots[idx(mid)] ? high : low) = mid;
    }
    return low;
}

// The degree + 1 basis functions that are not zero at u (The NURBS Book, A2.2).
inline std::vector<double> basisAt(int span, double u, int degree, const std::vector<double>& knots) {
    std::vector<double> N(idx(degree + 1), 0.0), left(idx(degree + 1)), right(idx(degree + 1));
    N[0] = 1.0;
    for (int j = 1; j <= degree; ++j) {
        left[idx(j)] = u - knots[idx(span + 1 - j)];
        right[idx(j)] = knots[idx(span + j)] - u;
        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            const double temp = N[idx(r)] / (right[idx(r + 1)] + left[idx(j - r)]);
            N[idx(r)] = saved + right[idx(r + 1)] * temp;
            saved = left[idx(j - r)] * temp;
        }
        N[idx(j)] = saved;
    }
    return N;
}

// Knots for interpolating at the parameters (0..1, increasing): each inner
// knot the average of `degree` parameters, which keeps the system solvable.
inline std::vector<double> averagedKnots(const std::vector<double>& params, int degree) {
    const int n = static_cast<int>(params.size());
    std::vector<double> knots(idx(n + degree + 1), 0.0);
    for (int j = 1; j < n - degree; ++j) {
        double sum = 0.0;
        for (int i = j; i < j + degree; ++i) sum += params[idx(i)];
        knots[idx(j + degree)] = sum / degree;
    }
    for (int i = n; i <= n + degree; ++i) knots[idx(i)] = 1.0;
    return knots;
}

// Interpolation of many sets of values at the same parameters: the matrix
// is taken apart once.
class Interpolator {
public:
    Interpolator(const std::vector<double>& params, int degree)
        : Interpolator(params, degree, averagedKnots(params, degree)) {}
    // With knots of the caller's choosing: there must be params.size() +
    // degree + 1 of them, and a parameter inside the reach of every basis
    // function (as the averages of `degree` neighbouring knots are).
    Interpolator(const std::vector<double>& params, int degree, std::vector<double> knots)
        : degree_(degree), knots_(std::move(knots)), n_(static_cast<int>(params.size())) {
        a_.assign(idx(n_ * n_), 0.0);
        for (int r = 0; r < n_; ++r) {
            const int span = spanOf(n_, degree_, params[idx(r)], knots_);
            const std::vector<double> N = basisAt(span, params[idx(r)], degree_, knots_);
            for (int k = 0; k <= degree_; ++k) a_[idx(r * n_ + span - degree_ + k)] = N[idx(k)];
        }
        // Gaussian elimination with the rows swapped for the largest pivot.
        order_.resize(idx(n_));
        for (int i = 0; i < n_; ++i) order_[idx(i)] = i;
        for (int c = 0; c < n_; ++c) {
            int best = c;
            for (int r = c + 1; r < n_; ++r) {
                if (std::abs(a_[idx(r * n_ + c)]) > std::abs(a_[idx(best * n_ + c)])) best = r;
            }
            if (std::abs(a_[idx(best * n_ + c)]) < 1e-14) {
                throw std::runtime_error("nurbs: nothing can be interpolated at these parameters");
            }
            if (best != c) {
                for (int k = 0; k < n_; ++k) std::swap(a_[idx(c * n_ + k)], a_[idx(best * n_ + k)]);
                std::swap(order_[idx(c)], order_[idx(best)]);
            }
            for (int r = c + 1; r < n_; ++r) {
                const double f = a_[idx(r * n_ + c)] / a_[idx(c * n_ + c)];
                a_[idx(r * n_ + c)] = f;
                if (f == 0.0) continue;
                for (int k = c + 1; k < n_; ++k) a_[idx(r * n_ + k)] -= f * a_[idx(c * n_ + k)];
            }
        }
    }

    int degree() const { return degree_; }
    const std::vector<double>& knots() const { return knots_; }

    // The control points of the curve through the values.
    std::vector<Vec3> through(const std::vector<Vec3>& values) const {
        std::vector<Vec3> x(idx(n_));
        for (int i = 0; i < n_; ++i) x[idx(i)] = values[idx(order_[idx(i)])];
        for (int r = 1; r < n_; ++r) {
            for (int k = 0; k < r; ++k) x[idx(r)] = x[idx(r)] - x[idx(k)] * a_[idx(r * n_ + k)];
        }
        for (int r = n_ - 1; r >= 0; --r) {
            for (int k = r + 1; k < n_; ++k) x[idx(r)] = x[idx(r)] - x[idx(k)] * a_[idx(r * n_ + k)];
            x[idx(r)] = x[idx(r)] * (1.0 / a_[idx(r * n_ + r)]);
        }
        return x;
    }

private:
    int degree_;
    std::vector<double> knots_;
    int n_;
    std::vector<double> a_;
    std::vector<int> order_;
};

}  // namespace cad::nurbs::fit

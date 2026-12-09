#pragma once

#include <array>
#include <cmath>

#include "cad/vec3.hpp"

namespace cad {

// Affine transform, row-major, acting on column vectors: p' = M * p.
// (A * B) applies B first, then A.
struct Mat4 {
    std::array<double, 16> m{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};

    double& at(int row, int col) { return m[static_cast<std::size_t>(row * 4 + col)]; }
    double at(int row, int col) const { return m[static_cast<std::size_t>(row * 4 + col)]; }

    static Mat4 identity() { return {}; }

    static Mat4 translation(const Vec3& t) {
        Mat4 r;
        r.at(0, 3) = t.x;
        r.at(1, 3) = t.y;
        r.at(2, 3) = t.z;
        return r;
    }

    static Mat4 scaling(const Vec3& s) {
        Mat4 r;
        r.at(0, 0) = s.x;
        r.at(1, 1) = s.y;
        r.at(2, 2) = s.z;
        return r;
    }

    // Right-handed rotation of `angle` radians about `axis` through the origin.
    static Mat4 rotation(const Vec3& axis, double angle) {
        const Vec3 a = axis.normalized();
        const double c = std::cos(angle);
        const double s = std::sin(angle);
        const double t = 1.0 - c;
        Mat4 r;
        r.at(0, 0) = t * a.x * a.x + c;
        r.at(0, 1) = t * a.x * a.y - s * a.z;
        r.at(0, 2) = t * a.x * a.z + s * a.y;
        r.at(1, 0) = t * a.x * a.y + s * a.z;
        r.at(1, 1) = t * a.y * a.y + c;
        r.at(1, 2) = t * a.y * a.z - s * a.x;
        r.at(2, 0) = t * a.x * a.z - s * a.y;
        r.at(2, 1) = t * a.y * a.z + s * a.x;
        r.at(2, 2) = t * a.z * a.z + c;
        return r;
    }

    // Reflection across the plane dot(normal, p) == w (normal need not be unit).
    static Mat4 reflection(const Vec3& normal, double w = 0.0) {
        const double len = normal.length();
        const Vec3 n = normal / len;
        const double d = w / len;
        const double c[3] = {n.x, n.y, n.z};
        Mat4 r;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) r.at(i, j) = (i == j ? 1.0 : 0.0) - 2.0 * c[i] * c[j];
            r.at(i, 3) = 2.0 * d * c[i];
        }
        return r;
    }

    Mat4 operator*(const Mat4& o) const {
        Mat4 r;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                double sum = 0.0;
                for (int k = 0; k < 4; ++k) sum += at(i, k) * o.at(k, j);
                r.at(i, j) = sum;
            }
        }
        return r;
    }

    Vec3 transformPoint(const Vec3& p) const {
        return {at(0, 0) * p.x + at(0, 1) * p.y + at(0, 2) * p.z + at(0, 3),
                at(1, 0) * p.x + at(1, 1) * p.y + at(1, 2) * p.z + at(1, 3),
                at(2, 0) * p.x + at(2, 1) * p.y + at(2, 2) * p.z + at(2, 3)};
    }

    Vec3 transformVector(const Vec3& v) const {
        return {at(0, 0) * v.x + at(0, 1) * v.y + at(0, 2) * v.z,
                at(1, 0) * v.x + at(1, 1) * v.y + at(1, 2) * v.z,
                at(2, 0) * v.x + at(2, 1) * v.y + at(2, 2) * v.z};
    }

    // Determinant of the linear (upper-left 3x3) part; negative means mirroring.
    double linearDeterminant() const {
        return at(0, 0) * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1)) -
               at(0, 1) * (at(1, 0) * at(2, 2) - at(1, 2) * at(2, 0)) +
               at(0, 2) * (at(1, 0) * at(2, 1) - at(1, 1) * at(2, 0));
    }
};

}  // namespace cad

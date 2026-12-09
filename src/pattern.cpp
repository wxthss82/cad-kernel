#include "cad/pattern.hpp"

#include <cmath>
#include <stdexcept>

namespace cad {

Solid linearPattern(const Solid& solid, const Vec3& step, int count) {
    if (count < 1) throw std::invalid_argument("linearPattern: count must be at least 1");
    Solid result = solid;
    for (int i = 1; i < count; ++i) {
        result = result | solid.translated(step * static_cast<double>(i));
    }
    return result;
}

Solid circularPattern(const Solid& solid, const Vec3& axis, int count, double totalAngle) {
    if (count < 1) throw std::invalid_argument("circularPattern: count must be at least 1");
    if (!(axis.length() > 0.0)) throw std::invalid_argument("circularPattern: axis must be non-zero");
    const bool full = std::abs(std::abs(totalAngle) - 2.0 * kPi) < 1e-9;
    const double step = count == 1 ? 0.0 : totalAngle / (full ? count : count - 1);
    Solid result = solid;
    for (int i = 1; i < count; ++i) {
        result = result | solid.rotated(axis, step * i);
    }
    return result;
}

}  // namespace cad

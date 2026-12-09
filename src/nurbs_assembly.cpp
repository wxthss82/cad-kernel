// Assemblies: parts, each a shell, set down in one or more places.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/nurbs.hpp"

namespace cad::nurbs {

namespace {

[[noreturn]] void bad(const std::string& what) { throw std::invalid_argument(what); }

std::size_t idx(int i) { return static_cast<std::size_t>(i); }

}  // namespace

int Assembly::add(const std::string& partName, const Shell& shell, const Vec3& colour) {
    if (shell.faces.empty()) bad("nurbs::Assembly::add: the shell of part '" + partName + "' is empty");
    parts.push_back({partName, shell, colour});
    return static_cast<int>(parts.size()) - 1;
}

int Assembly::place(int part, const Mat4& placement, const std::string& instanceName) {
    if (part < 0 || part >= static_cast<int>(parts.size())) bad("nurbs::Assembly::place: there is no such part");
    if (!(std::abs(placement.linearDeterminant()) > 0.0)) {
        bad("nurbs::Assembly::place: the placement flattens space");
    }
    Instance instance;
    instance.part = part;
    instance.placement = placement;
    if (instanceName.empty()) {
        int already = 0;
        for (const Instance& other : instances) already += other.part == part;
        instance.name = parts[idx(part)].name + (already ? " " + std::to_string(already + 1) : std::string());
    } else {
        instance.name = instanceName;
    }
    instances.push_back(std::move(instance));
    return static_cast<int>(instances.size()) - 1;
}

Shell Assembly::placed(int instance) const {
    if (instance < 0 || instance >= static_cast<int>(instances.size())) {
        bad("nurbs::Assembly::placed: there is no such instance");
    }
    const Instance& which = instances[idx(instance)];
    if (which.part < 0 || which.part >= static_cast<int>(parts.size())) {
        bad("nurbs::Assembly::placed: instance '" + which.name + "' names no part");
    }
    return parts[idx(which.part)].shell.transformed(which.placement);
}

double Assembly::area() const {
    double sum = 0.0;
    for (int i = 0; i < static_cast<int>(instances.size()); ++i) sum += placed(i).area();
    return sum;
}

double Assembly::volume() const {
    // What a part holds grows with the placement as its determinant does.
    std::vector<double> ofPart(parts.size(), 0.0);
    std::vector<char> known(parts.size(), 0);
    double sum = 0.0;
    for (const Instance& instance : instances) {
        if (!known[idx(instance.part)]) {
            ofPart[idx(instance.part)] = parts[idx(instance.part)].shell.volume();
            known[idx(instance.part)] = 1;
        }
        sum += ofPart[idx(instance.part)] * std::abs(instance.placement.linearDeterminant());
    }
    return sum;
}

Vec3 Assembly::centroid() const {
    std::vector<double> volumes(parts.size(), 0.0);
    std::vector<Vec3> centres(parts.size());
    std::vector<char> known(parts.size(), 0);
    double all = 0.0;
    Vec3 first;
    for (const Instance& instance : instances) {
        const std::size_t p = idx(instance.part);
        if (!known[p]) {
            volumes[p] = parts[p].shell.volume();
            centres[p] = parts[p].shell.centroid();
            known[p] = 1;
        }
        // An affine map takes the centre of gravity along.
        const double volume = volumes[p] * std::abs(instance.placement.linearDeterminant());
        first = first + instance.placement.transformPoint(centres[p]) * volume;
        all += volume;
    }
    if (!(all > 0.0)) throw std::runtime_error("nurbs::Assembly::centroid: the assembly holds nothing");
    return first / all;
}

std::pair<Vec3, Vec3> Assembly::bounds() const {
    if (instances.empty()) bad("nurbs::Assembly::bounds: nothing is placed");
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (int i = 0; i < static_cast<int>(instances.size()); ++i) {
        const std::pair<Vec3, Vec3> box = placed(i).bounds();
        low = {std::min(low.x, box.first.x), std::min(low.y, box.first.y), std::min(low.z, box.first.z)};
        high = {std::max(high.x, box.second.x), std::max(high.y, box.second.y), std::max(high.z, box.second.z)};
    }
    return {low, high};
}

TriMesh Assembly::tessellate(int perSpanU, int perSpanV) const {
    TriMesh all;
    for (int i = 0; i < static_cast<int>(instances.size()); ++i) {
        const TriMesh mesh = placed(i).tessellate(perSpanU, perSpanV);
        const std::uint32_t base = static_cast<std::uint32_t>(all.vertices.size());
        all.vertices.insert(all.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (const auto& t : mesh.triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    return all;
}

double Assembly::interference(int one, int other) const {
    if (one == other) bad("nurbs::Assembly::interference: an instance against itself");
    const Shell a = placed(one), b = placed(other);
    const std::pair<Vec3, Vec3> boxA = a.bounds(), boxB = b.bounds();
    const double slack = std::max(a.tolerance, b.tolerance);
    if (boxA.first.x > boxB.second.x + slack || boxB.first.x > boxA.second.x + slack ||
        boxA.first.y > boxB.second.y + slack || boxB.first.y > boxA.second.y + slack ||
        boxA.first.z > boxB.second.z + slack || boxB.first.z > boxA.second.z + slack) {
        return 0.0;
    }
    const Shell both = common(a, b);
    return both.faces.empty() ? 0.0 : both.volume();
}

std::vector<Interference> Assembly::interferences(double least) const {
    std::vector<Interference> found;
    const int n = static_cast<int>(instances.size());
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            const double volume = interference(i, j);
            if (volume > least) found.push_back({i, j, volume});
        }
    }
    return found;
}

}  // namespace cad::nurbs

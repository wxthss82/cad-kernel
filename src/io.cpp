#include "cad/io.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace cad {
namespace {

std::ofstream openForWrite(const std::string& path, std::ios::openmode mode) {
    std::ofstream out(path, mode);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    return out;
}

void finish(std::ofstream& out, const std::string& path) {
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

Vec3 triangleNormal(const TriMesh& mesh, const std::array<std::uint32_t, 3>& t) {
    const Vec3& a = mesh.vertices[t[0]];
    const Vec3& b = mesh.vertices[t[1]];
    const Vec3& c = mesh.vertices[t[2]];
    return cross(b - a, c - a).normalized();
}

void putFloat(std::ofstream& out, double value) {
    // STL stores little-endian IEEE-754 floats; all supported hosts are
    // little-endian.
    const auto f = static_cast<float>(value);
    char bytes[sizeof(float)];
    std::memcpy(bytes, &f, sizeof(float));
    out.write(bytes, sizeof(float));
}

void putVec(std::ofstream& out, const Vec3& v) {
    putFloat(out, v.x);
    putFloat(out, v.y);
    putFloat(out, v.z);
}

}  // namespace

void writeStlBinary(const TriMesh& mesh, const std::string& path) {
    std::ofstream out = openForWrite(path, std::ios::binary | std::ios::trunc);
    char header[80] = {};
    std::strncpy(header, "cad kernel binary STL", sizeof(header) - 1);
    out.write(header, sizeof(header));

    const auto count = static_cast<std::uint32_t>(mesh.triangles.size());
    char countBytes[sizeof(count)];
    std::memcpy(countBytes, &count, sizeof(count));
    out.write(countBytes, sizeof(countBytes));

    const char attribute[2] = {0, 0};
    for (const auto& t : mesh.triangles) {
        putVec(out, triangleNormal(mesh, t));
        for (const std::uint32_t i : t) putVec(out, mesh.vertices[i]);
        out.write(attribute, sizeof(attribute));
    }
    finish(out, path);
}

void writeStlAscii(const TriMesh& mesh, const std::string& path, const std::string& name) {
    std::ofstream out = openForWrite(path, std::ios::trunc);
    out << std::setprecision(9);
    out << "solid " << name << "\n";
    for (const auto& t : mesh.triangles) {
        const Vec3 n = triangleNormal(mesh, t);
        out << "  facet normal " << n.x << " " << n.y << " " << n.z << "\n    outer loop\n";
        for (const std::uint32_t i : t) {
            const Vec3& v = mesh.vertices[i];
            out << "      vertex " << v.x << " " << v.y << " " << v.z << "\n";
        }
        out << "    endloop\n  endfacet\n";
    }
    out << "endsolid " << name << "\n";
    finish(out, path);
}

Solid readStl(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for reading: " + path);
    const std::string data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());

    std::vector<Polygon> polygons;

    // A binary file's size is fully determined by its triangle count, which
    // is a more reliable test than looking for a leading "solid".
    bool binary = false;
    std::uint32_t count = 0;
    if (data.size() >= 84) {
        std::memcpy(&count, data.data() + 80, sizeof(count));
        binary = data.size() == 84 + static_cast<std::size_t>(count) * 50;
    }

    if (binary) {
        polygons.reserve(count);
        const auto vec = [&](std::size_t offset) {
            float f[3];
            std::memcpy(f, data.data() + offset, sizeof(f));
            return Vec3{f[0], f[1], f[2]};
        };
        for (std::uint32_t i = 0; i < count; ++i) {
            const std::size_t base = 84 + static_cast<std::size_t>(i) * 50 + 12;  // skip normal
            polygons.emplace_back(std::vector<Vec3>{vec(base), vec(base + 12), vec(base + 24)});
        }
    } else {
        std::istringstream text(data);
        std::string token;
        std::vector<Vec3> tri;
        while (text >> token) {
            if (token != "vertex") continue;
            Vec3 v;
            if (!(text >> v.x >> v.y >> v.z)) {
                throw std::runtime_error("malformed vertex in STL file: " + path);
            }
            tri.push_back(v);
            if (tri.size() == 3) {
                polygons.emplace_back(std::move(tri));
                tri.clear();
            }
        }
        if (polygons.empty() || !tri.empty()) {
            throw std::runtime_error("not a valid STL file: " + path);
        }
    }
    return Solid(std::move(polygons));
}

void writeObj(const TriMesh& mesh, const std::string& path) {
    std::ofstream out = openForWrite(path, std::ios::trunc);
    out << std::setprecision(9);
    out << "# cad kernel OBJ export\n";
    for (const auto& v : mesh.vertices) out << "v " << v.x << " " << v.y << " " << v.z << "\n";
    for (const auto& t : mesh.triangles) {
        out << "f " << t[0] + 1 << " " << t[1] + 1 << " " << t[2] + 1 << "\n";
    }
    finish(out, path);
}

}  // namespace cad

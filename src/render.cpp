#include "cad/render.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

#include "parallel.hpp"

namespace cad {
namespace {

void putU32(std::vector<std::uint8_t>& out, std::uint32_t v) {
    out.push_back(static_cast<std::uint8_t>(v >> 24));
    out.push_back(static_cast<std::uint8_t>(v >> 16));
    out.push_back(static_cast<std::uint8_t>(v >> 8));
    out.push_back(static_cast<std::uint8_t>(v));
}

std::uint32_t crc32(const std::uint8_t* data, std::size_t size) {
    std::uint32_t crc = 0xFFFFFFFFu;
    for (std::size_t i = 0; i < size; ++i) {
        crc ^= data[i];
        for (int bit = 0; bit < 8; ++bit) crc = (crc >> 1) ^ (0xEDB88320u & (0u - (crc & 1u)));
    }
    return ~crc;
}

void putChunk(std::vector<std::uint8_t>& out, const char type[4],
              const std::vector<std::uint8_t>& data) {
    putU32(out, static_cast<std::uint32_t>(data.size()));
    const std::size_t start = out.size();
    out.insert(out.end(), type, type + 4);
    out.insert(out.end(), data.begin(), data.end());
    putU32(out, crc32(out.data() + start, out.size() - start));
}

Vec3 mix(const Vec3& a, const Vec3& b, double t) { return a + (b - a) * t; }

}  // namespace

void writePng(const Image& image, const std::string& path) {
    if (image.width <= 0 || image.height <= 0 ||
        image.rgb.size() != static_cast<std::size_t>(image.width) *
                                static_cast<std::size_t>(image.height) * 3) {
        throw std::runtime_error("writePng: image size does not match its pixel data");
    }

    // Scanlines, each preceded by filter type 0.
    const std::size_t stride = static_cast<std::size_t>(image.width) * 3;
    std::vector<std::uint8_t> raw;
    raw.reserve((stride + 1) * static_cast<std::size_t>(image.height));
    for (int y = 0; y < image.height; ++y) {
        raw.push_back(0);
        const auto row = image.rgb.begin() + static_cast<std::ptrdiff_t>(stride * static_cast<std::size_t>(y));
        raw.insert(raw.end(), row, row + static_cast<std::ptrdiff_t>(stride));
    }

    // zlib stream made of stored (uncompressed) deflate blocks.
    std::vector<std::uint8_t> zlib = {0x78, 0x01};
    std::uint32_t s1 = 1;
    std::uint32_t s2 = 0;
    for (std::size_t offset = 0; offset < raw.size();) {
        const std::size_t length = std::min<std::size_t>(65535, raw.size() - offset);
        const bool last = offset + length == raw.size();
        zlib.push_back(last ? 1 : 0);
        zlib.push_back(static_cast<std::uint8_t>(length & 0xFF));
        zlib.push_back(static_cast<std::uint8_t>(length >> 8));
        zlib.push_back(static_cast<std::uint8_t>(~length & 0xFF));
        zlib.push_back(static_cast<std::uint8_t>((~length >> 8) & 0xFF));
        for (std::size_t i = 0; i < length; ++i) {
            const std::uint8_t byte = raw[offset + i];
            zlib.push_back(byte);
            s1 = (s1 + byte) % 65521u;
            s2 = (s2 + s1) % 65521u;
        }
        offset += length;
    }
    putU32(zlib, (s2 << 16) | s1);  // Adler-32

    std::vector<std::uint8_t> png = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    std::vector<std::uint8_t> header;
    putU32(header, static_cast<std::uint32_t>(image.width));
    putU32(header, static_cast<std::uint32_t>(image.height));
    header.insert(header.end(), {8, 2, 0, 0, 0});  // 8-bit RGB, no interlace
    putChunk(png, "IHDR", header);
    putChunk(png, "IDAT", zlib);
    putChunk(png, "IEND", {});

    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    out.write(reinterpret_cast<const char*>(png.data()), static_cast<std::streamsize>(png.size()));
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

Image render(const sdf::Field& field, const RenderOptions& options) {
    if (options.width <= 0 || options.height <= 0 || options.samples <= 0) {
        throw std::invalid_argument("render: width, height and samples must be positive");
    }
    if (!field.bounds().valid) throw std::invalid_argument("render: the shape is empty");
    if (!field.bounded()) {
        throw std::invalid_argument(
            "render: the shape is unbounded; intersect it with something finite");
    }

    const AABB& bounds = field.bounds();
    const Vec3 center = (bounds.min + bounds.max) / 2.0;
    const double radius = std::max(bounds.size().length() / 2.0, 1e-9);

    // Camera looking at the centre of the model from the given direction.
    const double az = radians(options.azimuth);
    const double el = radians(options.elevation);
    const Vec3 toEye{std::cos(el) * std::cos(az), std::cos(el) * std::sin(az), std::sin(el)};
    const double halfFov = radians(15.0);
    const double distance = 1.08 * radius / std::sin(halfFov);
    const Vec3 eye = center + toEye * distance;
    const Vec3 forward = -toEye;
    Vec3 right = cross(forward, {0.0, 0.0, 1.0});
    if (right.length() < 1e-9) right = {1.0, 0.0, 0.0};  // looking straight up or down
    right = right.normalized();
    const Vec3 up = cross(right, forward);

    const double tanFov = std::tan(halfFov);
    const double aspect = static_cast<double>(options.width) / options.height;
    const double tNear = distance - radius * 1.05;
    const double tFar = distance + radius * 1.05;
    const double hitDistance = radius * 2e-4;
    const double normalStep = radius * 5e-4;

    // Lights are fixed to the camera so every view is lit the same way.
    const Vec3 keyLight = (toEye * 0.6 + up * 0.7 - right * 0.45).normalized();
    const Vec3 fillLight = (toEye * 0.5 + right * 0.8 - up * 0.2).normalized();

    const auto trace = [&](double u, double v) -> Vec3 {
        const Vec3 dir = (forward + right * (u * aspect * tanFov) + up * (v * tanFov)).normalized();
        const Vec3 background = mix({0.93, 0.94, 0.96}, {0.74, 0.78, 0.85}, 0.5 * (v + 1.0));
        double t = tNear;
        for (int step = 0; step < 400 && t < tFar; ++step) {
            const Vec3 p = eye + dir * t;
            const double d = field(p);
            if (d < hitDistance) {
                const Vec3 n = sdf::normalAt(field, p, normalStep);
                // Ambient occlusion: how much closer than expected the
                // surface is along the normal.
                double occlusion = 0.0;
                double weight = 1.0;
                for (int i = 1; i <= 4; ++i) {
                    const double h = radius * 0.03 * i;
                    occlusion += weight * std::max(h - field(p + n * h), 0.0) / h;
                    weight *= 0.6;
                }
                const double ao = std::clamp(1.0 - 0.45 * occlusion, 0.0, 1.0);
                const double key = std::max(dot(n, keyLight), 0.0);
                const double fill = std::max(dot(n, fillLight), 0.0);
                const double rim = std::pow(1.0 - std::max(dot(n, -dir), 0.0), 3.0);
                const double light = (0.22 + 0.68 * key + 0.22 * fill) * ao;
                return options.color * light + Vec3{1.0, 1.0, 1.0} * (0.10 * rim * ao);
            }
            t += d;
        }
        return background;
    };

    Image image;
    image.width = options.width;
    image.height = options.height;
    image.rgb.resize(static_cast<std::size_t>(options.width) *
                     static_cast<std::size_t>(options.height) * 3);
    const int n = options.samples;
    detail::parallelFor(static_cast<std::size_t>(options.height), [&](std::size_t y) {
        for (int x = 0; x < options.width; ++x) {
            Vec3 sum;
            for (int sy = 0; sy < n; ++sy) {
                for (int sx = 0; sx < n; ++sx) {
                    const double u = (x + (sx + 0.5) / n) / options.width * 2.0 - 1.0;
                    const double v = 1.0 - (static_cast<double>(y) + (sy + 0.5) / n) /
                                               options.height * 2.0;
                    sum += trace(u, v);
                }
            }
            const Vec3 c = sum / static_cast<double>(n * n);
            const auto toByte = [](double value) {
                const double gamma = std::pow(std::clamp(value, 0.0, 1.0), 1.0 / 2.2);
                return static_cast<std::uint8_t>(std::lround(gamma * 255.0));
            };
            const std::size_t at = (y * static_cast<std::size_t>(options.width) +
                                    static_cast<std::size_t>(x)) * 3;
            image.rgb[at] = toByte(c.x);
            image.rgb[at + 1] = toByte(c.y);
            image.rgb[at + 2] = toByte(c.z);
        }
    });
    return image;
}

}  // namespace cad

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "cad/sdf.hpp"
#include "cad/vec3.hpp"

namespace cad {

// 8-bit RGB image, rows top to bottom.
struct Image {
    int width = 0;
    int height = 0;
    std::vector<std::uint8_t> rgb;  // width * height * 3 bytes
};

// Writes an uncompressed PNG. Throws std::runtime_error on failure.
void writePng(const Image& image, const std::string& path);

struct RenderOptions {
    int width = 960;
    int height = 720;
    // Camera direction as seen from the model, in degrees; Z is up.
    double azimuth = 35.0;
    double elevation = 25.0;
    // Rays per pixel along each axis (2 means 4 rays per pixel).
    int samples = 2;
    Vec3 color{0.70, 0.73, 0.78};
};

// Renders a bounded field by sphere tracing, framed to fill the image.
// Throws std::invalid_argument for unbounded or empty shapes and bad sizes.
Image render(const sdf::Field& field, const RenderOptions& options = {});

}  // namespace cad

// Reads a STEP assembly as another CAD system wrote it (AP203, AP214 or
// AP242) into the kernel: every solid becomes a shell of exact trimmed
// NURBS faces, every occurrence an instance with its placement. Then shows
// what was read: counts, volume and bounds, pictures from four sides, a
// film going round it, and the assembly written again as STEP and as STL.
//
//   cad_step_import <in.step> <out directory> [name] [sag mm] [--y-up]
//
// --y-up: the file has y pointing up (as several CAD systems do); the
// assembly is turned so that z does, for the pictures and the files.
//
// Writes <name>.step, <name>.stl, <name>_*.png and <name>_showcase.mp4
// (the last when ffmpeg is on the path).

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <future>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "cad/io.hpp"
#include "cad/nurbs.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using namespace showcase;

namespace {

// The assembly put together: the parts, lowest first, come down one after
// another from above onto their places while the camera goes slowly round;
// then once more all the way round the whole. Writes <name>_assembly.mp4.
void makeAssemblyFilm(const std::string& directory, const std::string& name, const std::vector<Painted>& parts,
                      const Vec3& middle, double across, double seconds) {
    const int width = film.width, height = film.height, fps = 30;
    std::vector<std::size_t> order(parts.size());
    std::vector<double> bottom(parts.size(), 1e300);
    for (std::size_t i = 0; i < parts.size(); ++i) {
        order[i] = i;
        for (const Vec3& p : parts[i].mesh.vertices) bottom[i] = std::min(bottom[i], p.z);
    }
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return bottom[a] < bottom[b]; });
    const int building = static_cast<int>(std::lround(seconds * fps));
    const int round = 10 * fps;
    const double fall = 0.8 * fps;           // frames a part takes to come down
    const double drop = 0.35 * across;       // from how high
    const double start = (building - fall) / static_cast<double>(std::max<std::size_t>(parts.size(), 1));  // frames between parts
    const std::string path = directory + "/" + name + "_assembly.mp4";
    const std::string command = "ffmpeg -y -loglevel error -f rawvideo -pix_fmt rgb24 -s " + std::to_string(width) + "x" +
                                std::to_string(height) + " -r " + std::to_string(fps) +
                                " -i - -c:v libx264 -preset medium -crf 18 -pix_fmt yuv420p -movflags +faststart '" + path + "'";
    std::FILE* pipe = popen(command.c_str(), "w");
    if (!pipe) throw std::runtime_error("cannot start ffmpeg");
    const auto render = [&](int frame) {
        std::vector<const Painted*> shown;
        std::vector<Painted> moving;  // the parts on their way down, moved
        moving.reserve(order.size());
        double azimuth = 30.0 + 50.0 * frame / building, elevation = 24.0;
        if (frame >= building) {
            const double share = static_cast<double>(frame - building) / round;
            azimuth = 80.0 + 360.0 * share * share * (3.0 - 2.0 * share);
            elevation = 24.0 - 6.0 * std::sin(kPi * share);
        }
        for (std::size_t k = 0; k < order.size(); ++k) {
            const double t = (frame - k * start) / fall;  // 0 when it sets off, 1 when it is in place
            if (t <= 0.0) break;
            const Painted& part = parts[order[k]];
            if (t >= 1.0) {
                shown.push_back(&part);
                continue;
            }
            const double left = 1.0 - t;
            const double lift = drop * left * left;  // comes down slower and slower
            moving.push_back(part);
            for (Vec3& p : moving.back().mesh.vertices) p.z += lift;
            shown.push_back(&moving.back());
        }
        return pictureOf(shown, azimuth, elevation, width, height, &middle, across);
    };
    const int total = building + round;
    const int threads = static_cast<int>(std::clamp<unsigned>(std::thread::hardware_concurrency(), 1, 8));
    for (int first = 0; first < total; first += threads) {
        std::vector<std::future<Image>> batch;
        for (int k = first; k < std::min(total, first + threads); ++k) batch.push_back(std::async(std::launch::async, render, k));
        for (std::future<Image>& image : batch) {
            const Image done = image.get();
            if (std::fwrite(done.rgb.data(), 1, done.rgb.size(), pipe) != done.rgb.size()) {
                pclose(pipe);
                throw std::runtime_error("ffmpeg stopped taking frames");
            }
        }
    }
    if (pclose(pipe) != 0) throw std::runtime_error("ffmpeg failed");
    std::printf("[%6.1f s] wrote %s (%d frames)\n", showcase::seconds(), path.c_str(), total);
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args;
    bool yUp = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--y-up") {
            yUp = true;
        } else {
            args.push_back(argv[i]);
        }
    }
    if (args.size() < 2) {
        std::fprintf(stderr, "usage: %s <in.step> <out directory> [name] [sag mm] [--y-up]\n", argv[0]);
        return 2;
    }
    const std::string input = args[0], directory = args[1];
    const std::string name = args.size() > 2 ? args[2] : "assembly";
    const double sag = args.size() > 3 ? std::atof(args[3].c_str()) : 0.01;
    try {
        nurbs::StepImport in = nurbs::importStep(input, sag);
        if (yUp) {
            const Mat4 up = Mat4::rotation({1, 0, 0}, 0.5 * kPi);
            for (nurbs::Instance& instance : in.assembly.instances) instance.placement = up * instance.placement;
        }
        const nurbs::Assembly& assembly = in.assembly;
        std::printf("[%6.1f s] read '%s': %zu parts, %zu instances\n", seconds(), assembly.name.c_str(), assembly.parts.size(),
                    assembly.instances.size());
        std::printf("           solids %d (%d left out, %d not closed), faces %d (%d left out)\n", in.solids, in.solidsLeftOut,
                    in.openSolids, in.faces, in.facesLeftOut);
        for (const std::string& note : in.notes) std::printf("           note: %s\n", note.c_str());
        if (assembly.instances.empty()) {
            std::fprintf(stderr, "nothing was read\n");
            return 1;
        }

        // What the instances hold, and where they are: each instance on its
        // own, several at once.
        struct Measured {
            double area = 0.0, volume = 0.0;
            bool closed = false, drawn = false;
            std::string trouble;
            TriMesh mesh;
        };
        const std::size_t count = assembly.instances.size();
        std::vector<Measured> measured(count);
        std::atomic<std::size_t> next{0};
        const auto work = [&] {
            for (std::size_t i = next++; i < count; i = next++) {
                Measured& m = measured[i];
                try {
                    const nurbs::Shell shell = assembly.placed(static_cast<int>(i));
                    m.mesh = shell.tessellate(2, 2);
                    m.drawn = true;
                    m.area = shell.area();
                    m.closed = shell.closed();
                    if (m.closed) m.volume = std::abs(shell.volume());
                } catch (const std::exception& e) {
                    m.trouble = e.what();
                }
            }
        };
        std::vector<std::thread> threads;
        for (unsigned k = 0; k < std::max(1u, std::thread::hardware_concurrency()); ++k) threads.emplace_back(work);
        for (std::thread& t : threads) t.join();

        double volume = 0.0, area = 0.0;
        int open = 0;
        std::vector<Painted> painted;
        Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
        TriMesh all;
        for (std::size_t i = 0; i < count; ++i) {
            Measured& m = measured[i];
            const nurbs::Instance& instance = assembly.instances[i];
            if (!m.trouble.empty()) std::printf("           %s: %s\n", instance.name.c_str(), m.trouble.c_str());
            area += m.area;
            volume += m.volume;
            if (!m.closed) ++open;
            if (!m.drawn) continue;
            for (const Vec3& p : m.mesh.vertices) {
                low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
                high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
            }
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), m.mesh.vertices.begin(), m.mesh.vertices.end());
            for (const auto& t : m.mesh.triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
            painted.push_back({std::move(m.mesh), assembly.parts[static_cast<std::size_t>(instance.part)].colour});
        }
        std::printf("[%6.1f s] area %.0f mm2, volume %.0f mm3 (of the closed ones; %d not closed), %zu triangles\n", seconds(),
                    area, volume, open, all.triangles.size());
        std::printf("           bounds x %.1f..%.1f  y %.1f..%.1f  z %.1f..%.1f mm\n", low.x, high.x, low.y, high.y, low.z,
                    high.z);

        nurbs::writeStep(assembly, directory + "/" + name + ".step");
        std::printf("[%6.1f s] wrote %s/%s.step\n", seconds(), directory.c_str(), name.c_str());
        writeStlBinary(all, directory + "/" + name + ".stl");
        std::printf("[%6.1f s] wrote %s/%s.stl\n", seconds(), directory.c_str(), name.c_str());

        const Vec3 middle = (low + high) * 0.5;
        const double across = 1.1 * (high - low).length();
        writePng(picture(painted, 35, 28, 1800, 1200, &middle, across), directory + "/" + name + "_front.png");
        writePng(picture(painted, 215, 28, 1800, 1200, &middle, across), directory + "/" + name + "_back.png");
        writePng(picture(painted, 90, 12, 1800, 1200, &middle, across), directory + "/" + name + "_side.png");
        writePng(picture(painted, 0, 89, 1800, 1200, &middle, across), directory + "/" + name + "_top.png");
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            film.centre = middle;
            film.across = across;
            makeAssemblyFilm(directory, name, painted, middle, across, 40.0);
            makeShowcase(directory, name, painted, low.z, 16.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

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

// The parts, lowest first, each coming down from above onto its place.
void makeAssemblyFilm(const std::string& directory, const std::string& name, const std::vector<Painted>& parts,
                      const Vec3& middle, double across, double seconds) {
    std::vector<std::size_t> order(parts.size());
    std::vector<double> bottom(parts.size(), 1e300);
    for (std::size_t i = 0; i < parts.size(); ++i) {
        order[i] = i;
        for (const Vec3& p : parts[i].mesh.vertices) bottom[i] = std::min(bottom[i], p.z);
    }
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return bottom[a] < bottom[b]; });
    const std::vector<Vec3> from(parts.size(), Vec3{0.0, 0.0, 0.35 * across});
    showcase::makeAssemblyFilm(directory, name, parts, order, from, middle, across, seconds);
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

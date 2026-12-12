// An original servo gear motor, every part an exact B-Rep solid: a square
// motor (stator with its slots and windings, a rotor with buried magnets,
// shaft, two ball bearings, an encoder with a slotted code disc, a terminal
// box with a cable gland, tie rods), a two-stage planetary gearbox (an
// 18-tooth sun and three 21-tooth planets in a 60-tooth ring, then a
// 12-tooth sun and four 18-tooth planets in a 48-tooth ring, all with
// involute teeth set to mesh, carriers, pins), an output shaft on two
// bearings with a seal and a key, ribbed housings bolted together, feet,
// an eye bolt; some three hundred parts.
//
//   cad_gearmotor <out directory>
//
// Writes gearmotor.step (every part, exact), gearmotor.stl, pictures (the
// whole, cut open, taken apart, the gear train and the motor inside), a
// film of the parts coming together and a film going round it cut open.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <string>
#include <thread>
#include <vector>

#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/render.hpp"
#include "gearmotor.hpp"
#include "showcase.hpp"

using namespace cad;
using namespace showcase;

namespace {

using namespace gearmotor;

// Laid down: the axis along x, -x (the terminal box) up, on the ground,
// the middle of its length at x = 0.
brep::Body laidDown(const brep::Body& b) { return b.rotated(kY, kPi / 2.0).translated({-260.0, 0.0, 130.0}); }
Vec3 laidDown(const Vec3& v) { return {v.z, v.y, -v.x}; }

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <out directory>\n", argv[0]);
        return 2;
    }
    const std::string directory = argv[1];
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    try {
        build();

        std::size_t faces = 0;
        double volume = 0.0;
        int invalid = 0;
        for (const Part& p : parts) {
            faces += p.body.faces.size();
            const brep::Report report = p.body.validate();
            if (!report.ok()) {
                ++invalid;
                std::printf("  INVALID %s: %s\n", p.name.c_str(), report.problems.front().c_str());
            }
            volume += p.body.massProperties().volume;
        }
        std::printf("[%6.1f s] %zu parts, %zu faces, %d invalid, volume %.0f mm3\n", seconds(), parts.size(), faces, invalid, volume);

        // Whole, laid down.
        std::vector<brep::Body> whole;
        for (const Part& p : parts) {
            whole.push_back(laidDown(p.body));
            whole.back().name = p.name;
        }
        brep::writeStep(whole, directory + "/gearmotor.step");
        const std::vector<TriMesh> meshes = meshesOf(whole);
        std::vector<Painted> painted;
        TriMesh all;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            painted.push_back({meshes[i], parts[i].colour});
            const auto base = static_cast<std::uint32_t>(all.vertices.size());
            all.vertices.insert(all.vertices.end(), meshes[i].vertices.begin(), meshes[i].vertices.end());
            for (const auto& t : meshes[i].triangles) all.triangles.push_back({t[0] + base, t[1] + base, t[2] + base});
        }
        writeStlBinary(all, directory + "/gearmotor.stl");
        std::printf("[%6.1f s] wrote gearmotor.step and gearmotor.stl (%zu triangles)\n", seconds(), all.triangles.size());

        // Cut open: the quarter towards the camera and up taken away from
        // the housings, the fasteners there left out, the gears whole.
        const brep::Body quarter = brep::makeBox({400.0, 400.0, 700.0}, {-200.0, -200.0, 260.0});
        std::vector<brep::Body> opened;
        std::vector<std::size_t> openedFrom;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const Part& p = parts[i];
            brep::Body b = p.body;
            if (p.kind == kOpened) {
                b = step(p.name.c_str(), "cut away a quarter", b, [&](const brep::Body& x) { return x - quarter; });
            } else if (p.kind == kFastener) {
                const auto box = boundsOf(meshes[i]);  // laid down: up is -x before, near is -y
                const Vec3 c = (box.first + box.second) * 0.5;
                if (c.z > 130.0 && c.y < 0.0) continue;
            }
            if (b.faces.empty()) continue;
            opened.push_back(laidDown(b));
            openedFrom.push_back(i);
        }
        const std::vector<TriMesh> openedMeshes = meshesOf(opened);
        std::vector<Painted> cut;
        for (std::size_t i = 0; i < opened.size(); ++i) cut.push_back({openedMeshes[i], parts[openedFrom[i]].colour});
        std::printf("[%6.1f s] cut open: %zu parts\n", seconds(), cut.size());

        const auto box = boundsOf(all);
        const Vec3 middle = (box.first + box.second) * 0.5;
        const double across = 1.25 * (box.second.x - box.first.x);
        const Shadow shadow = castShadow(painted, 0.0);
        const Shadow cutShadow = castShadow(cut, 0.0);
        writePng(picture(painted, -55.0, 24.0, 2400, 1350, &middle, across, &shadow), directory + "/gearmotor.png");
        writePng(picture(painted, 125.0, 20.0, 2400, 1350, &middle, across, &shadow), directory + "/gearmotor_back.png");
        writePng(picture(cut, -70.0, 30.0, 2400, 1350, &middle, across, &cutShadow), directory + "/gearmotor_cutaway.png");
        writePng(picture(cut, -95.0, 12.0, 2400, 1350, &middle, 0.85 * across, &cutShadow), directory + "/gearmotor_cutaway_side.png");

        // Close-ups: the gear train and the motor inside.
        std::vector<Painted> train, inside;
        for (std::size_t i = 0; i < cut.size(); ++i) {
            const Part& p = parts[openedFrom[i]];
            if (p.kind == kFastener) continue;
            const auto has = [&](const char* word) { return p.name.find(word) != std::string::npos; };
            if (has("planet") || has("sun") || has("carrier") || has("ring gear") || has("output shaft")) train.push_back(cut[i]);
            const auto b = boundsOf(cut[i].mesh);
            if (0.5 * (b.first.x + b.second.x) < -30.0 && !has("foot")) inside.push_back(cut[i]);
        }
        writePng(picture(train, -60.0, 28.0, 2400, 1350), directory + "/gearmotor_gear_train.png");
        writePng(picture(inside, -70.0, 26.0, 2400, 1350), directory + "/gearmotor_motor_inside.png");

        // Taken apart: along the axis, spread out from the middle, each part
        // also moved its own way.
        std::vector<Painted> apart;
        std::vector<Vec3> away(parts.size());
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const auto b = boundsOf(meshes[i]);
            away[i] = Vec3{1.1 * 0.5 * (b.first.x + b.second.x), 0.0, 0.0} + laidDown(parts[i].extra) * 1.5;
            Painted moved = painted[i];
            for (Vec3& v : moved.mesh.vertices) v = v + away[i];
            apart.push_back(std::move(moved));
        }
        writePng(picture(apart, -60.0, 26.0, 2400, 1350), directory + "/gearmotor_exploded.png");
        std::printf("[%6.1f s] wrote the pictures\n", seconds());

        if (std::system("command -v ffmpeg > /dev/null 2>&1") == 0) {
            // The parts come in: the feet first, then from the back to the
            // output, each from where it lies taken apart and from above.
            std::vector<std::size_t> order(parts.size());
            std::vector<double> key(parts.size());
            for (std::size_t i = 0; i < parts.size(); ++i) {
                order[i] = i;
                const auto b = boundsOf(meshes[i]);
                key[i] = 0.5 * (b.first.x + b.second.x) + (parts[i].kind == kFastener ? 60.0 : 0.0);
                if (parts[i].name.find("foot") != std::string::npos && parts[i].kind != kFastener) key[i] = -1e9;
            }
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return key[a] < key[b]; });
            std::vector<Vec3> from(parts.size());
            for (std::size_t i = 0; i < parts.size(); ++i) from[i] = away[i] * 0.8 + Vec3{0.0, 0.0, 260.0};
            makeAssemblyFilm(directory, "gearmotor", painted, order, from, middle, 1.1 * across, 45.0, -80.0, -40.0, 22.0, &shadow);
            film.centre = middle;
            film.across = across;
            makeShowcase(directory, "gearmotor_cutaway", cut, 0.0, 20.0);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "failed: %s\n", e.what());
        return 1;
    }
    return 0;
}

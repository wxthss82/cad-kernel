// What the big assembly examples (cad_robot_cell, cad_genset) share: placing
// parts, laying profiles along an axis, the list of parts, meshing them on
// all cores, and keeping the main parts as each step leaves them for a film
// of the making.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <initializer_list>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "cad/brep.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

namespace assembly {

using namespace cad;
using namespace showcase;

namespace {

constexpr Vec3 kAxisX{1.0, 0.0, 0.0}, kAxisY{0.0, 1.0, 0.0};

// ---- the parts

struct Item {
    std::string name;
    brep::Body body;
    Vec3 colour;
    int group;  // the order the film brings them in
};

std::vector<Item> items;
int group = 0;

void add(const std::string& name, const brep::Body& body, const Vec3& colour) { items.push_back({name, body, colour, group}); }

// The parts in the order they go together (by group, then as added).
std::vector<std::size_t> assemblyOrder() {
    std::vector<std::size_t> order(items.size());
    for (std::size_t i = 0; i < items.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [](std::size_t a, std::size_t b) { return items[a].group < items[b].group; });
    return order;
}

// ---- placing

Mat4 T(const Vec3& t) { return Mat4::translation(t); }
Mat4 R(const Vec3& axis, double degrees) { return Mat4::rotation(axis, radians(degrees)); }
Mat4 S(double s) { return Mat4::scaling({s, s, s}); }

// The frame with its x, y, z along the given (square, unit) directions.
Mat4 basis(const Vec3& x, const Vec3& y, const Vec3& z, const Vec3& origin = {}) {
    Mat4 m = Mat4::identity();
    const Vec3 c[3] = {x, y, z};
    for (int k = 0; k < 3; ++k) {
        m.at(0, k) = c[k].x;
        m.at(1, k) = c[k].y;
        m.at(2, k) = c[k].z;
    }
    m.at(0, 3) = origin.x;
    m.at(1, 3) = origin.y;
    m.at(2, 3) = origin.z;
    return m;
}

// A body made along z, laid along a direction (its x turned towards `side`).
Mat4 along(const Vec3& origin, const Vec3& direction, const Vec3& side) {
    const Vec3 z = direction.normalized();
    const Vec3 x = (side - z * dot(side, z)).normalized();
    return basis(x, cross(z, x), z, origin);
}

// Profiles made into bodies along y: a profile point (a, b) is at x = a,
// z = b. Along x: a profile point (a, b) is at y = a, z = b.
brep::Body alongY(std::vector<Vec2> profile, double from, double to, const std::vector<std::vector<Vec2>>& holes = {}) {
    for (Vec2& p : profile) p.y = -p.y;
    std::vector<std::vector<Vec2>> h = holes;
    for (auto& hole : h) {
        for (Vec2& p : hole) p.y = -p.y;
    }
    return brep::extrude(profile, to - from, h).rotated(kAxisX, -kPi / 2.0).translated({0.0, from, 0.0});
}
brep::Body alongX(std::vector<Vec2> profile, double from, double to, const std::vector<std::vector<Vec2>>& holes = {}) {
    const auto turn = [](Vec2 p) { return Vec2{-p.y, p.x}; };
    for (Vec2& p : profile) p = turn(p);
    std::vector<std::vector<Vec2>> h = holes;
    for (auto& hole : h) {
        for (Vec2& p : hole) p = turn(p);
    }
    return brep::extrude(profile, to - from, h).rotated(kAxisY, kPi / 2.0).translated({from, 0.0, 0.0});
}
brep::Body cylinderAlongY(double r, double y0, double y1, double x, double z) {
    return brep::makeCylinder(r, y1 - y0).rotated(kAxisX, -kPi / 2.0).translated({x, y0, z});
}
brep::Body cylinderAlongX(double r, double x0, double x1, double y, double z) {
    return brep::makeCylinder(r, x1 - x0).rotated(kAxisY, kPi / 2.0).translated({x0, y, z});
}

// The convex outline round circles (centre, radius), as a polygon.
std::vector<Vec2> hull(const std::vector<std::pair<Vec2, double>>& circles, int steps = 72) {
    std::vector<Vec2> pts;
    for (const auto& [c, r] : circles) {
        for (int k = 0; k < steps; ++k) {
            const double a = 2.0 * kPi * k / steps;
            pts.push_back({c.x + r * std::cos(a), c.y + r * std::sin(a)});
        }
    }
    std::sort(pts.begin(), pts.end(), [](const Vec2& a, const Vec2& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    const auto turn = [](const Vec2& o, const Vec2& a, const Vec2& b) { return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x); };
    std::vector<Vec2> h(2 * pts.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        while (k >= 2 && turn(h[k - 2], h[k - 1], pts[i]) <= 1e-9) --k;
        h[k++] = pts[i];
    }
    for (std::size_t i = pts.size() - 1, t = k + 1; i-- > 0;) {
        while (k >= t && turn(h[k - 2], h[k - 1], pts[i]) <= 1e-9) --k;
        h[k++] = pts[i];
    }
    h.resize(k - 1);
    return h;
}
std::vector<Vec2> rectangle(double x0, double y0, double x1, double y1) { return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}; }

// Circular edges of a radius whose centre lies on a plane x = at.
std::vector<int> circlesAtX(const brep::Body& body, double radius, double at) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - radius) < 1e-6 && std::abs(edge.frame.origin.x - at) < 1e-6) {
            found.push_back(e);
        }
    }
    return found;
}

// How far (degrees) to turn a gear of `teeth` (teeth at 2 pi k / teeth) so
// that a tooth, or with `space` a gap, points along `angle` degrees.
double toothAt(double angle, int teeth, bool space) {
    const double pitch = 360.0 / teeth;
    return angle - pitch * std::round(angle / pitch) + (space ? 0.5 * pitch : 0.0);
}

// ---- meshing

std::pair<Vec3, Vec3> boundsOf(const TriMesh& mesh) {
    Vec3 low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
    for (const Vec3& p : mesh.vertices) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    return {low, high};
}

// Each body meshed, on all cores; one that cannot be meshed is said and
// left empty.
std::vector<TriMesh> meshesOf(const std::vector<std::pair<std::string, const brep::Body*>>& all) {
    std::vector<TriMesh> meshes(all.size());
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> workers;
    const unsigned threads = std::clamp<unsigned>(std::thread::hardware_concurrency(), 1, 8);
    for (unsigned t = 0; t < threads; ++t) {
        workers.emplace_back([&] {
            for (std::size_t i = next++; i < all.size(); i = next++) {
                for (const int n : {60, 48, 90}) {
                    try {
                        meshes[i] = all[i].second->tessellate(n).triangulate();
                        break;
                    } catch (const std::exception& e) {
                        std::printf("  cannot mesh %s at %d: %s\n", all[i].first.c_str(), n, e.what());
                    }
                }
            }
        });
    }
    for (std::thread& w : workers) w.join();
    return meshes;
}

// ---- the making, for the film: the main parts as each step leaves them

struct Hero {
    const char* name;   // as its steps call it
    const char* shown;  // in the captions
    const char* start;  // what it starts as
    Vec3 colour;
};
struct Stage {
    std::string what;  // empty for the start
    brep::Body body;
};

// Points the camera of the last scene of the film.
void aim(const Vec3& look, double width, double azimuth, double elevation) {
    Scene& scene = film.scenes.back();
    scene.aimed = true;
    scene.look = look;
    scene.across = width;
    scene.azimuth = azimuth;
    scene.elevation = elevation;
}

struct Making {
    std::vector<Hero> heroes;
    std::vector<std::pair<const char*, const char*>> steps;       // the steps' names, in the captions
    std::vector<std::pair<const char*, const char*>> highlights;  // (part, step) to slow down for; an empty step is the start
    std::vector<std::vector<Stage>> stages;

    // From now on, keeps the steps of the heroes.
    void watch() {
        stages.assign(heroes.size(), {});
        onStep = [this](const char* part, const char* what, const brep::Body& before, const brep::Body& after) {
            for (std::size_t h = 0; h < heroes.size(); ++h) {
                if (std::string(part) != heroes[h].name) continue;
                std::vector<Stage>& seen = stages[h];
                if (seen.empty()) seen.push_back({"", before});
                for (const Stage& st : seen) {
                    if (st.what == what) return;  // the second of a pair of parts
                }
                seen.push_back({what, after});
            }
        };
    }

    // The heroes growing step by step, as scenes of the film; a highlight
    // stays longer and closer, and says so.
    void record(double azimuth = -55.0, double elevation = 26.0) const {
        std::vector<std::pair<std::string, const brep::Body*>> bodies;
        for (const std::vector<Stage>& list : stages) {
            for (const Stage& st : list) bodies.push_back({st.what, &st.body});
        }
        const std::vector<TriMesh> meshes = meshesOf(bodies);
        std::size_t next = 0;
        char text[512];
        for (std::size_t h = 0; h < heroes.size(); ++h) {
            const Hero& hero = heroes[h];
            const std::size_t count = stages[h].size();
            for (std::size_t k = 0; k < count; ++k) {
                const Stage& st = stages[h][k];
                const TriMesh& mesh = meshes[next++];
                bool high = false;
                for (const auto& [part, what] : highlights) high = high || (st.what == what && std::string(hero.name) == part);
                std::string label = st.what;
                for (const auto& [english, chinese] : steps) {
                    if (st.what == english) label = chinese;
                }
                if (k == 0) {
                    std::snprintf(text, sizeof text, "%s%s · 起点:%s → %zu 个面", high ? "★ 高光 " : "", hero.shown, hero.start, st.body.faces.size());
                } else {
                    std::snprintf(text, sizeof text, "%s%s · 第 %zu/%zu 步:%s → %zu 个面", high ? "★ 高光 " : "", hero.shown, k, count - 1,
                                  label.c_str(), st.body.faces.size());
                }
                showcase::record(text, high ? 4.0 : 1.9, {Painted{mesh, hero.colour}});
                const auto [low, top] = boundsOf(mesh);
                const Vec3 size = top - low;
                const double width = std::max({1.45 * std::max(size.x, size.y), 1.45 * size.z * 16.0 / 9.0, 250.0});
                aim((low + top) * 0.5, high ? 0.8 * width : width, azimuth, elevation);
            }
        }
    }
};

// ---- for an outside renderer (tools/render_film.py): the parts sorted by
// what they look made of, from their names and colours.

std::string materialOf(const std::string& name, const Vec3& c) {
    const auto has = [&](std::initializer_list<const char*> words) {
        for (const char* w : words) {
            if (name.find(w) != std::string::npos) return true;
        }
        return false;
    };
    const double hi = std::max({c.x, c.y, c.z}), sat = hi - std::min({c.x, c.y, c.z});
    if (has({"glass", "window", "windscreen", "windshield"})) return "glass";
    if (has({"lamp", "lantern", "aviation light", "beacon", "floodlight"}) && !has({"pole", "arm", "base", "post", "mast", "bracket", "clamp"})) return "light";
    if (has({"tyre", "tire", "rubber", "fender cone", "air spring"})) return "rubber";
    if (has({"riverbed", "bank rock", "terrace", "armour rock", "wall panel"})) return "concrete";
    if (has({"sapphire"})) return "clear";
    if (has({"ruby"})) return "paint";
    if (has({"leather"})) return "rubber";
    if (has({"gold", "rhodium", "blued", "copper alloy"})) return "metal";
    if (sat < 0.06 && has({"pile", "pier", "plinth", "tower lift", "leg lift", "leg cap", "leg plinth", "leg door", "upper cross beam", "middle cross beam", "lower cross beam", "cross beam", "cap beam", "column lift", "pedestal", "quay", "ballast", "sleeper",
                           "median barrier", "concrete", "pavement", "slab", "apron", "leg cap", "foundation"})) {
        return "concrete";
    }
    if (sat < 0.10 && hi > 0.85) return "paint";
    if (sat < 0.10 && hi > 0.35) return "metal";
    if (sat < 0.10) return "dark";
    return "paint";
}

// When CAD_RENDER_EXPORT is set: writes <prefix>_<material>.ply for each
// material, binary, in metres, a colour on every vertex, and says which
// parts went where; then true, and the caller stops.
bool exportForRender(const std::vector<TriMesh>& meshes, const std::string& prefix) {
    if (std::getenv("CAD_RENDER_EXPORT") == nullptr) return false;
    std::map<std::string, std::vector<std::size_t>> byMaterial;
    for (std::size_t i = 0; i < items.size(); ++i) byMaterial[materialOf(items[i].name, items[i].colour)].push_back(i);
    for (const auto& [material, parts] : byMaterial) {
        std::size_t nv = 0, nt = 0;
        std::map<std::string, int> kinds;
        for (const std::size_t i : parts) {
            nv += meshes[i].vertices.size(), nt += meshes[i].triangles.size();
            std::string kind;
            for (const char ch : items[i].name) kind += (ch >= '0' && ch <= '9') ? '#' : ch;
            ++kinds[kind];
        }
        const std::string file = prefix + "_" + material + ".ply";
        std::FILE* f = std::fopen(file.c_str(), "wb");
        if (f == nullptr) throw std::runtime_error("cannot write " + file);
        std::fprintf(f, "ply\nformat binary_little_endian 1.0\nelement vertex %zu\nproperty float x\nproperty float y\nproperty float z\n"
                        "property uchar red\nproperty uchar green\nproperty uchar blue\nelement face %zu\nproperty list uchar uint vertex_indices\nend_header\n",
                     nv, nt);
        for (const std::size_t i : parts) {
            const Vec3 c = items[i].colour;
            const unsigned char rgb[3] = {static_cast<unsigned char>(std::clamp(c.x, 0.0, 1.0) * 255.0 + 0.5),
                                          static_cast<unsigned char>(std::clamp(c.y, 0.0, 1.0) * 255.0 + 0.5),
                                          static_cast<unsigned char>(std::clamp(c.z, 0.0, 1.0) * 255.0 + 0.5)};
            for (const Vec3& v : meshes[i].vertices) {
                const float p[3] = {static_cast<float>(v.x * 0.001), static_cast<float>(v.y * 0.001), static_cast<float>(v.z * 0.001)};
                std::fwrite(p, sizeof p, 1, f);
                std::fwrite(rgb, sizeof rgb, 1, f);
            }
        }
        std::uint32_t base = 0;
        for (const std::size_t i : parts) {
            for (const auto& t : meshes[i].triangles) {
                const unsigned char three = 3;
                const std::uint32_t idx[3] = {t[0] + base, t[1] + base, t[2] + base};
                std::fwrite(&three, 1, 1, f);
                std::fwrite(idx, sizeof idx, 1, f);
            }
            base += static_cast<std::uint32_t>(meshes[i].vertices.size());
        }
        std::fclose(f);
        std::printf("%-9s %8zu parts %10zu triangles  %s\n", material.c_str(), parts.size(), nt, file.c_str());
        std::vector<std::pair<int, std::string>> top;
        for (const auto& [k, n] : kinds) top.push_back({n, k});
        std::sort(top.rbegin(), top.rend());
        for (std::size_t k = 0; k < top.size() && k < 14; ++k) std::printf("    %6d  %s\n", top[k].first, top[k].second.c_str());
    }
    return true;
}

}  // namespace
}  // namespace assembly

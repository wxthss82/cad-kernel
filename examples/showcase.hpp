// What the example models share: profiles, carving with checks, pictures
// and the film of a build. Header only; each example is one file.
#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <future>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "cad/brep.hpp"
#include "cad/io.hpp"
#include "cad/nurbs.hpp"
#include "cad/render.hpp"

namespace showcase {

using namespace cad;
using nurbs::Curve;
using nurbs::Surface;

// A smooth curve through values at stations that never overshoots them
// (monotone cubic, after Fritsch and Carlson).
struct Profile {
    std::vector<double> x, y;

    double operator()(double at) const {
        const std::size_t n = x.size();
        if (at <= x.front()) return y.front();
        if (at >= x.back()) return y.back();
        std::vector<double> slope(n - 1), tangent(n);
        for (std::size_t i = 0; i + 1 < n; ++i) slope[i] = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        tangent[0] = slope[0];
        tangent[n - 1] = slope[n - 2];
        for (std::size_t i = 1; i + 1 < n; ++i) {
            if (slope[i - 1] * slope[i] <= 0.0) {
                tangent[i] = 0.0;
            } else {
                const double a = x[i] - x[i - 1], b = x[i + 1] - x[i];
                tangent[i] = (3.0 * (a + b)) / ((2.0 * b + a) / slope[i - 1] + (b + 2.0 * a) / slope[i]);
            }
        }
        std::size_t i = 0;
        while (at > x[i + 1]) ++i;
        const double h = x[i + 1] - x[i], t = (at - x[i]) / h;
        const double t2 = t * t, t3 = t2 * t;
        return (2 * t3 - 3 * t2 + 1) * y[i] + (t3 - 2 * t2 + t) * h * tangent[i] + (-2 * t3 + 3 * t2) * y[i + 1] +
               (t3 - t2) * h * tangent[i + 1];
    }
};

// `count` points evenly spaced along a line of many points, the ends included.
inline std::vector<Vec3> evenly(const std::vector<Vec3>& dense, int count) {
    std::vector<double> along{0.0};
    for (std::size_t i = 1; i < dense.size(); ++i) along.push_back(along.back() + (dense[i] - dense[i - 1]).length());
    std::vector<Vec3> out;
    std::size_t at = 0;
    for (int k = 0; k < count; ++k) {
        const double want = along.back() * k / (count - 1);
        while (at + 2 < dense.size() && along[at + 1] < want) ++at;
        const double t = (want - along[at]) / (along[at + 1] - along[at]);
        out.push_back(dense[at] + (dense[at + 1] - dense[at]) * std::clamp(t, 0.0, 1.0));
    }
    out.front() = dense.front();
    out.back() = dense.back();
    return out;
}

// A closed curve along a polygon with its corners rounded.
inline Curve rounded(const std::vector<Vec3>& corners, double radius) {
    const std::size_t n = corners.size();
    std::vector<Vec3> control{(corners[0] + corners[1]) * 0.5};
    for (std::size_t k = 1; k <= n; ++k) {
        const Vec3& before = corners[(k - 1) % n];
        const Vec3& here = corners[k % n];
        const Vec3& after = corners[(k + 1) % n];
        const double r = std::min({radius, 0.4 * (here - before).length(), 0.4 * (after - here).length()});
        control.push_back(here + (before - here).normalized() * r);
        control.push_back(here);
        control.push_back(here + (after - here).normalized() * r);
    }
    control.push_back(control.front());
    return nurbs::uniform(2, control);
}

inline nurbs::Shell box(const Vec3& o, const Vec3& d) {
    const Vec3 c[8] = {o, o + Vec3{d.x, 0, 0}, o + Vec3{0, d.y, 0}, o + Vec3{d.x, d.y, 0},
                       o + Vec3{0, 0, d.z}, o + Vec3{d.x, 0, d.z}, o + Vec3{0, d.y, d.z}, o + d};
    const int sides[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 4, 5}, {2, 3, 6, 7}, {0, 2, 4, 6}, {1, 3, 5, 7}};
    std::vector<nurbs::TrimmedSurface> plates;
    for (const auto& q : sides) plates.push_back(nurbs::trimmed(nurbs::bilinear(c[q[0]], c[q[1]], c[q[2]], c[q[3]])));
    return nurbs::sew(plates);
}

inline double seconds() {
    static const auto start = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

inline void say(const char* what, const nurbs::Shell& shell) {
    std::printf("[%6.1f s] %-22s %3zu faces, %s", seconds(), what, shell.faces.size(),
                shell.closed() ? "closed" : "OPEN");
    if (shell.closed() && !shell.faces.empty()) std::printf(", %.4f m3", shell.volume() * 1e-9);
    if (!shell.closed()) std::printf(" (%d edges unmatched)", shell.openEdges);
    std::printf("\n");
    std::fflush(stdout);
}

// Where a shell that should be closed is not: the stretches of edge that
// only one face has.
inline void showGaps(const char* what, const nurbs::Shell& shell) {
    if (shell.faces.empty() || shell.closed()) return;
    const nurbs::ShellTopology topology = shell.topology();
    std::vector<int> uses(topology.edges.size(), 0);
    std::vector<int> face(topology.edges.size(), 0);
    for (std::size_t f = 0; f < topology.faces.size(); ++f) {
        for (const nurbs::ShellLoop& loop : topology.faces[f]) {
            for (const std::pair<int, bool>& use : loop.edges) {
                ++uses[static_cast<std::size_t>(use.first)];
                face[static_cast<std::size_t>(use.first)] = static_cast<int>(f);
            }
        }
    }
    int shown = 0;
    for (std::size_t e = 0; e < topology.edges.size() && shown < 14; ++e) {
        if (uses[e] == 2) continue;
        const nurbs::ShellEdge& edge = topology.edges[e];
        double length = 0.0;
        for (std::size_t i = 1; i < edge.points.size(); ++i) length += (edge.points[i] - edge.points[i - 1]).length();
        const Vec3& a = edge.points.front();
        const Vec3& b = edge.points.back();
        std::fprintf(stderr, "   %s: edge used %d times (face %d, %zu points, %.2f long) from (%.1f %.1f %.1f) to (%.1f %.1f %.1f)\n",
                     what, uses[e], face[e], edge.points.size(), length, a.x, a.y, a.z, b.x, b.y, b.z);
        ++shown;
    }
}

// What a cutter holds of the body, taken out of the body: the piece keeps
// the body's outer surface, flush with what is left.
inline nurbs::Shell carve(nurbs::Shell& body, const nurbs::Shell& cutter, const char* name) {
    if (!cutter.closed()) throw std::runtime_error(std::string("the cutter for the ") + name + " is not closed");
    nurbs::Carved carved = nurbs::carve(body, cutter);
    nurbs::Shell& piece = carved.piece;
    nurbs::Shell& rest = carved.rest;
    if (piece.faces.empty() || !piece.closed() || !rest.closed()) {
        showGaps("piece", piece);
        showGaps("rest", rest);
        throw std::runtime_error(std::string("carving the ") + name + " did not give two closed solids: the piece has " +
                                 std::to_string(piece.faces.size()) + " faces and " + std::to_string(piece.openEdges) +
                                 " unmatched edges, the rest " + std::to_string(rest.faces.size()) + " faces and " +
                                 std::to_string(rest.openEdges));
    }
    body = std::move(rest);
    say(name, piece);
    return piece;
}

// ---- exact B-Rep parts, step by step

inline constexpr Vec3 kUp{0.0, 0.0, 1.0};

// Told of each step that is done (the part, the step, the body before and
// after it), for a film of the making; empty when no one is listening.
inline std::function<void(const char*, const char*, const brep::Body&, const brep::Body&)> onStep;

// One step of a part: done, or reported and left out (the part stays as it
// was before it).
inline brep::Body step(const char* part, const char* what, const brep::Body& before,
                const std::function<brep::Body(const brep::Body&)>& make) {
    try {
        brep::Body after = make(before);
        const brep::Report report = after.validate();
        if (!report.ok()) {
            std::printf("  %-18s %-34s INVALID (%s), left out\n", part, what, report.problems.front().c_str());
            return before;
        }
        std::printf("  %-18s %-34s %3zu faces, volume %10.1f mm3\n", part, what, after.faces.size(),
                    after.massProperties().volume);
        if (onStep) onStep(part, what, before, after);
        return after;
    } catch (const std::exception& e) {
        std::printf("  %-18s %-34s failed (%s), left out\n", part, what, e.what());
        return before;
    }
}

// Edges picked out by their kind and where they are.
inline std::vector<int> circlesAt(const brep::Body& body, double radius, double z) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type == brep::CurveType::Circle && std::abs(edge.radius - radius) < 1e-6 &&
            std::abs(edge.frame.origin.z - z) < 1e-6) {
            found.push_back(e);
        }
    }
    return found;
}
inline std::vector<int> uprightLines(const brep::Body& body) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 d = body.vertices[static_cast<std::size_t>(edge.end)] - body.vertices[static_cast<std::size_t>(edge.start)];
        if (std::abs(d.z) > 0.999 * d.length()) found.push_back(e);
    }
    return found;
}
inline std::vector<int> linesAt(const brep::Body& body, double z) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 a = body.vertices[static_cast<std::size_t>(edge.start)];
        const Vec3 b = body.vertices[static_cast<std::size_t>(edge.end)];
        if (std::abs(a.z - z) < 1e-6 && std::abs(b.z - z) < 1e-6) found.push_back(e);
    }
    return found;
}
inline std::vector<int> join(std::vector<int> a, const std::vector<int>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

// ---- pictures

struct Painted {
    TriMesh mesh;
    Vec3 colour;
};

// The meshes seen from a direction (degrees round from the nose towards
// the left side, and up), without perspective. Framed to fit them, or
// with `centre` in the middle and `across` mm from side to side.
// The shadow the parts cast on the ground (the plane z = ground) under a
// sun fixed in the world, as a soft grid of darkness from 0 to 1. Cast
// once for a model, it stays where it is while the camera goes round.
struct Shadow {
    double ground = 0.0, x0 = 0.0, y0 = 0.0, cell = 1.0;
    int nx = 0, ny = 0;
    std::vector<float> dark;

    double at(double x, double y) const {
        const double u = (x - x0) / cell, v = (y - y0) / cell;
        const int i = static_cast<int>(std::floor(u)), j = static_cast<int>(std::floor(v));
        if (i < 0 || j < 0 || i + 1 >= nx || j + 1 >= ny) return 0.0;
        const double fu = u - i, fv = v - j;
        const auto d = [&](int a, int b) { return static_cast<double>(dark[static_cast<std::size_t>(b) * nx + a]); };
        return (d(i, j) * (1 - fu) + d(i + 1, j) * fu) * (1 - fv) + (d(i, j + 1) * (1 - fu) + d(i + 1, j + 1) * fu) * fv;
    }
};

inline const Vec3 kSun = Vec3{-0.35, 0.45, 1.0}.normalized();

inline Shadow castShadow(const std::vector<Painted>& parts, double ground, int cellsAcross = 700) {
    Shadow shadow;
    shadow.ground = ground;
    const auto onGround = [&](const Vec3& p) {
        const Vec3 q = p - kSun * ((p.z - ground) / kSun.z);
        return std::pair<double, double>{q.x, q.y};
    };
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for (const Painted& part : parts) {
        for (const Vec3& p : part.mesh.vertices) {
            const auto [x, y] = onGround(p);
            x0 = std::min(x0, x);
            x1 = std::max(x1, x);
            y0 = std::min(y0, y);
            y1 = std::max(y1, y);
        }
    }
    if (!(x1 > x0)) return shadow;
    const double margin = 0.08 * std::max(x1 - x0, y1 - y0);
    shadow.cell = (std::max(x1 - x0, y1 - y0) + 2 * margin) / cellsAcross;
    shadow.x0 = x0 - margin;
    shadow.y0 = y0 - margin;
    shadow.nx = static_cast<int>((x1 - x0 + 2 * margin) / shadow.cell) + 2;
    shadow.ny = static_cast<int>((y1 - y0 + 2 * margin) / shadow.cell) + 2;
    std::vector<float> hit(static_cast<std::size_t>(shadow.nx) * shadow.ny, 0.0f);
    for (const Painted& part : parts) {
        for (const auto& t : part.mesh.triangles) {
            double px[3], py[3];
            for (int k = 0; k < 3; ++k) {
                const auto [x, y] = onGround(part.mesh.vertices[t[static_cast<std::size_t>(k)]]);
                px[k] = (x - shadow.x0) / shadow.cell;
                py[k] = (y - shadow.y0) / shadow.cell;
            }
            const double area = (px[1] - px[0]) * (py[2] - py[0]) - (px[2] - px[0]) * (py[1] - py[0]);
            if (std::abs(area) < 1e-12) continue;
            const int c0 = std::max(0, static_cast<int>(std::floor(std::min({px[0], px[1], px[2]}))));
            const int c1 = std::min(shadow.nx - 1, static_cast<int>(std::ceil(std::max({px[0], px[1], px[2]}))));
            const int r0 = std::max(0, static_cast<int>(std::floor(std::min({py[0], py[1], py[2]}))));
            const int r1 = std::min(shadow.ny - 1, static_cast<int>(std::ceil(std::max({py[0], py[1], py[2]}))));
            for (int r = r0; r <= r1; ++r) {
                for (int c = c0; c <= c1; ++c) {
                    const double x = c + 0.5, y = r + 0.5;
                    const double w0 = ((px[1] - x) * (py[2] - y) - (px[2] - x) * (py[1] - y)) / area;
                    const double w1 = ((px[2] - x) * (py[0] - y) - (px[0] - x) * (py[2] - y)) / area;
                    if (w0 < 0.0 || w1 < 0.0 || w0 + w1 > 1.0) continue;
                    hit[static_cast<std::size_t>(r) * shadow.nx + c] = 1.0f;
                }
            }
        }
    }
    // Soft edges: a few passes of a small blur.
    for (int pass = 0; pass < 3; ++pass) {
        std::vector<float> next(hit.size(), 0.0f);
        for (int r = 0; r < shadow.ny; ++r) {
            for (int c = 0; c < shadow.nx; ++c) {
                float sum = 0.0f;
                int n = 0;
                for (int dr = -2; dr <= 2; ++dr) {
                    for (int dc = -2; dc <= 2; ++dc) {
                        const int rr = r + dr, cc = c + dc;
                        if (rr < 0 || cc < 0 || rr >= shadow.ny || cc >= shadow.nx) continue;
                        sum += hit[static_cast<std::size_t>(rr) * shadow.nx + cc];
                        ++n;
                    }
                }
                next[static_cast<std::size_t>(r) * shadow.nx + c] = sum / static_cast<float>(n);
            }
        }
        hit = std::move(next);
    }
    shadow.dark = std::move(hit);
    return shadow;
}

inline const Painted& paintedOf(const Painted& part) { return part; }
inline const Painted& paintedOf(const Painted* part) { return *part; }

// The same for parts held elsewhere (a vector of pointers to them), so
// that a film need not copy them for every frame.
template <class Parts>
Image pictureOf(const Parts& parts, double azimuth, double elevation, int width, int height, const Vec3* centre = nullptr,
                double across = 0.0, const Shadow* shadow = nullptr) {
    const double a = azimuth * kPi / 180.0, e = elevation * kPi / 180.0;
    const Vec3 toEye{-std::cos(e) * std::cos(a), std::cos(e) * std::sin(a), std::sin(e)};
    const Vec3 right = cross(Vec3{0, 0, 1}, toEye).normalized();
    const Vec3 up = cross(toEye, right);
    const Vec3 light = (toEye + up * 0.7 + right * 0.4).normalized();
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for (const auto& held : parts) {
        const Painted& part = paintedOf(held);
        for (const Vec3& p : part.mesh.vertices) {
            x0 = std::min(x0, dot(p, right));
            x1 = std::max(x1, dot(p, right));
            y0 = std::min(y0, dot(p, up));
            y1 = std::max(y1, dot(p, up));
        }
    }
    const int fine = 2;  // samples per pixel each way
    const int W = width * fine, H = height * fine;
    const double scale = centre ? W / across : 0.92 * std::min(W / (x1 - x0), H / (y1 - y0));
    const double cx = centre ? dot(*centre, right) : 0.5 * (x0 + x1), cy = centre ? dot(*centre, up) : 0.5 * (y0 + y1);
    std::vector<double> depth(static_cast<std::size_t>(W) * H, -1e300);
    std::vector<Vec3> shade(static_cast<std::size_t>(W) * H, Vec3{1, 1, 1});
    std::vector<int> owner(static_cast<std::size_t>(W) * H, -1);  // which part is seen
    for (int row = 0; row < H; ++row) {  // a pale ground, darker towards the bottom
        const double t = static_cast<double>(row) / H;
        for (int col = 0; col < W; ++col) shade[static_cast<std::size_t>(row) * W + col] = Vec3{0.93, 0.94, 0.96} * (1.0 - 0.12 * t);
    }
    // The shadow on the ground, where the view looks down onto it: each
    // pixel's line of sight met with the ground.
    if (shadow && !shadow->dark.empty() && toEye.z > 0.02) {
        for (int row = 0; row < H; ++row) {
            for (int col = 0; col < W; ++col) {
                const double sx = (col + 0.5 - 0.5 * W) / scale + cx, sy = -(row + 0.5 - 0.5 * H) / scale + cy;
                const Vec3 onView = right * sx + up * sy;
                const Vec3 g = onView + toEye * ((shadow->ground - onView.z) / toEye.z);
                const double d = shadow->at(g.x, g.y);
                if (d > 0.0) shade[static_cast<std::size_t>(row) * W + col] = shade[static_cast<std::size_t>(row) * W + col] * (1.0 - 0.42 * d);
            }
        }
    }
    for (std::size_t which = 0; which < parts.size(); ++which) {
        const Painted& part = paintedOf(parts[which]);
        for (const auto& t : part.mesh.triangles) {
            const Vec3& A = part.mesh.vertices[t[0]];
            const Vec3& B = part.mesh.vertices[t[1]];
            const Vec3& C = part.mesh.vertices[t[2]];
            const Vec3 normal = cross(B - A, C - A).normalized();
            const double facing = dot(normal, toEye);
            const double lit = 0.30 + 0.62 * std::abs(dot(normal, light)) +
                               0.25 * std::pow(std::max(dot(normal, (light + toEye).normalized()), 0.0), 40.0);
            const Vec3 colour = part.colour * std::min(lit, 1.6) * (facing < 0.0 ? 0.55 : 1.0);
            double px[3], py[3], pz[3];
            const Vec3* corner[3] = {&A, &B, &C};
            for (int k = 0; k < 3; ++k) {
                px[k] = 0.5 * W + (dot(*corner[k], right) - cx) * scale;
                py[k] = 0.5 * H - (dot(*corner[k], up) - cy) * scale;
                pz[k] = dot(*corner[k], toEye);
            }
            const double area = (px[1] - px[0]) * (py[2] - py[0]) - (px[2] - px[0]) * (py[1] - py[0]);
            if (std::abs(area) < 1e-12) continue;
            const int c0 = std::max(0, static_cast<int>(std::floor(std::min({px[0], px[1], px[2]}))));
            const int c1 = std::min(W - 1, static_cast<int>(std::ceil(std::max({px[0], px[1], px[2]}))));
            const int r0 = std::max(0, static_cast<int>(std::floor(std::min({py[0], py[1], py[2]}))));
            const int r1 = std::min(H - 1, static_cast<int>(std::ceil(std::max({py[0], py[1], py[2]}))));
            for (int row = r0; row <= r1; ++row) {
                for (int col = c0; col <= c1; ++col) {
                    const double x = col + 0.5, y = row + 0.5;
                    const double w0 = ((px[1] - x) * (py[2] - y) - (px[2] - x) * (py[1] - y)) / area;
                    const double w1 = ((px[2] - x) * (py[0] - y) - (px[0] - x) * (py[2] - y)) / area;
                    const double w2 = 1.0 - w0 - w1;
                    if (w0 < 0.0 || w1 < 0.0 || w2 < 0.0) continue;
                    const double z = w0 * pz[0] + w1 * pz[1] + w2 * pz[2];
                    const std::size_t at = static_cast<std::size_t>(row) * W + col;
                    if (z > depth[at]) {
                        depth[at] = z;
                        shade[at] = colour;
                        owner[at] = static_cast<int>(which);
                    }
                }
            }
        }
    }
    // A dark line where one part ends and the next begins (the gaps between
    // panels) and where a part steps back sharply (the pockets of a rim
    // seen head on).
    // mm between neighbouring samples, for a model the size of a car; more for a larger one.
    const double step = 30.0 * std::max(1.0, (centre ? across : x1 - x0) / 5600.0);
    std::vector<char> seam(owner.size(), 0);
    for (int row = 0; row + 1 < H; ++row) {
        for (int col = 0; col + 1 < W; ++col) {
            const std::size_t at = static_cast<std::size_t>(row) * W + col;
            for (const std::size_t next : {at + 1, at + static_cast<std::size_t>(W)}) {
                if (owner[at] < 0 || owner[next] < 0) continue;
                if (owner[at] != owner[next] || std::abs(depth[at] - depth[next]) > step) seam[at] = seam[next] = 1;
            }
        }
    }
    for (std::size_t at = 0; at < seam.size(); ++at) {
        if (seam[at]) shade[at] = shade[at] * 0.35;
    }
    Image image;
    image.width = width;
    image.height = height;
    image.rgb.resize(static_cast<std::size_t>(width) * height * 3);
    for (int row = 0; row < height; ++row) {
        for (int col = 0; col < width; ++col) {
            Vec3 sum;
            for (int dy = 0; dy < fine; ++dy) {
                for (int dx = 0; dx < fine; ++dx) sum = sum + shade[static_cast<std::size_t>(row * fine + dy) * W + col * fine + dx];
            }
            sum = sum / static_cast<double>(fine * fine);
            const double channel[3] = {sum.x, sum.y, sum.z};
            for (int k = 0; k < 3; ++k) {
                image.rgb[(static_cast<std::size_t>(row) * width + col) * 3 + k] =
                    static_cast<std::uint8_t>(std::lround(255.0 * std::pow(std::clamp(channel[k], 0.0, 1.0), 1.0 / 2.2)));
            }
        }
    }
    return image;
}

// ---- the film of the build (--film)

inline Image picture(const std::vector<Painted>& parts, double azimuth, double elevation, int width, int height,
                     const Vec3* centre = nullptr, double across = 0.0, const Shadow* shadow = nullptr) {
    return pictureOf(parts, azimuth, elevation, width, height, centre, across, shadow);
}

struct Scene {
    std::string caption;  // a caption that starts with # is a title
    std::vector<Painted> parts;
    double seconds = 1.0;
    bool reveal = false;  // the parts come into sight one after the other
    // Where the camera turns to, when the scene says: the direction (as for
    // a picture), the point in the middle and how many mm across.
    bool aimed = false;
    double azimuth = 0.0, elevation = 24.0, across = 0.0;
    Vec3 look;
};
struct Film {
    bool on = false;
    Vec3 centre;          // what the camera looks at when no scene says otherwise
    double across = 1.0;  // and how many mm the picture spans then, side to side
    int width = 1280, height = 720;  // pixels
    std::vector<Scene> scenes;
    std::map<std::string, TriMesh> meshes;  // of the placed parts, by name
};
inline Film film;

const Vec3 kHighlight{0.96, 0.46, 0.10}, kLineColour{0.12, 0.36, 0.86}, kCreaseColour{0.86, 0.14, 0.10};

inline void record(const std::string& caption, double seconds, std::vector<Painted> parts, bool reveal = false) {
    if (!film.on) return;
    film.scenes.push_back({caption, std::move(parts), seconds, reveal});
    film.scenes.back().look = film.centre;
    film.scenes.back().across = film.across;
}

// A strip reaching `across` either way of a line of points: the line, as
// a picture can show it.
inline TriMesh ribbon(const std::vector<Vec3>& line, const Vec3& across) {
    TriMesh mesh;
    for (const Vec3& p : line) {
        mesh.vertices.push_back(p - across);
        mesh.vertices.push_back(p + across);
    }
    for (std::uint32_t i = 0; i + 1 < line.size(); ++i) {
        const std::uint32_t a = 2 * i;
        mesh.triangles.push_back({a, a + 1, a + 3});
        mesh.triangles.push_back({a, a + 3, a + 2});
    }
    return mesh;
}

inline std::vector<Vec3> mirroredLine(std::vector<Vec3> line) {
    for (Vec3& p : line) p.y = -p.y;
    return line;
}

// Turns the camera of the last scene towards what lies within a box: from
// its side (from the left when it is in the middle), closer the smaller
// it is.
inline void aimAt(const Vec3& low, const Vec3& high) {
    if (!film.on || film.scenes.empty()) return;
    Scene& scene = film.scenes.back();
    const double whole = film.across;
    const Vec3 middle = (low + high) * 0.5, centre = film.centre;
    const Vec3 off = middle - centre;
    const double side = std::abs(off.y) > 0.054 * whole ? off.y : 0.16 * whole;
    scene.aimed = true;
    scene.azimuth = std::atan2(side, -off.x) * 180.0 / kPi;
    scene.elevation = middle.z < centre.z + 0.027 * whole ? 14.0 : 26.0;
    const double size = (high - low).length();
    scene.across = std::clamp(2.0 * size + 0.43 * whole, 0.61 * whole, whole);
    const double pull = 1.0 - (scene.across - 0.61 * whole) / (0.39 * whole);  // towards the part as the view closes in
    scene.look = centre + (middle - centre) * (0.75 * pull);
}

// The scenes as a film: the camera goes slowly round the model while it is
// built, and once more all the way round the finished one, under the last
// caption. Writes <directory>/<name>_film.mp4 and <name>_film_captions.tsv.
inline void makeFilm(const std::string& directory, const std::string& name, const std::vector<Painted>& finished,
                     const std::string& lastCaption) {
    const int width = film.width, height = film.height, fps = 30;
    std::vector<Scene> scenes = std::move(film.scenes);
    scenes.push_back({lastCaption, finished, 9.0, false});
    scenes.back().look = film.centre;
    scenes.back().across = film.across;
    // The title stands over the finished car.
    for (Scene& scene : scenes) {
        if (scene.parts.empty() && !scene.caption.empty() && scene.caption.front() == '#') scene.parts = finished;
    }
    struct Frame {
        const Scene* scene;
        double local, azimuth, elevation, across;
        Vec3 look;
    };
    std::vector<Frame> frames;
    const std::string captionsPath = directory + "/" + name + "_film_captions.tsv";
    std::FILE* captions = std::fopen(captionsPath.c_str(), "w");
    if (!captions) throw std::runtime_error("cannot write " + captionsPath);
    // The camera eases towards where each scene wants it; where a scene
    // does not say, it keeps going slowly round.
    double t = 0.0, azimuth = 35.0, elevation = 24.0, across = film.across;
    Vec3 look = film.centre;
    const double ease = 1.0 - std::exp(-1.0 / (0.45 * fps));
    for (std::size_t k = 0; k < scenes.size(); ++k) {
        const Scene& scene = scenes[k];
        const bool last = k + 1 == scenes.size();
        const int n = static_cast<int>(std::lround(scene.seconds * fps));
        std::fprintf(captions, "%.3f\t%.3f\t%s\n", t, t + scene.seconds, scene.caption.c_str());
        const double from = azimuth;
        for (int i = 0; i < n; ++i) {
            const double local = static_cast<double>(i) / fps;
            if (last) {
                // Once all the way round the finished car, from where the camera is.
                const double share = static_cast<double>(i) / n;
                const double smooth = share * share * (3.0 - 2.0 * share);
                azimuth = from + 360.0 * smooth;
                elevation += (18.0 - elevation) * ease;
                across += (film.across - across) * ease;
                look = look + (film.centre - look) * ease;
            } else if (scene.aimed) {
                double target = scene.azimuth;
                while (target - azimuth > 180.0) target -= 360.0;
                while (target - azimuth < -180.0) target += 360.0;
                azimuth += (target - azimuth) * ease;
                elevation += (scene.elevation - elevation) * ease;
                across += (scene.across - across) * ease;
                look = look + (scene.look - look) * ease;
            } else {
                azimuth += 6.0 / fps;
                elevation += (24.0 - elevation) * ease;
                across += (film.across - across) * ease;
                look = look + (film.centre - look) * ease;
            }
            frames.push_back({&scene, local, azimuth, elevation, across, look});
        }
        t += scene.seconds;
    }
    std::fclose(captions);

    const std::string path = directory + "/" + name + "_film.mp4";
    const std::string command = "ffmpeg -y -loglevel error -f rawvideo -pix_fmt rgb24 -s " + std::to_string(width) + "x" +
                                std::to_string(height) + " -r " + std::to_string(fps) +
                                " -i - -c:v libx264 -preset medium -crf 18 -pix_fmt yuv420p '" + path + "'";
    std::FILE* pipe = popen(command.c_str(), "w");
    if (!pipe) throw std::runtime_error("cannot start ffmpeg");
    const auto render = [&](const Frame& frame) {
        const Scene& scene = *frame.scene;
        if (!scene.reveal) {
            return picture(scene.parts, frame.azimuth, frame.elevation, width, height, &frame.look, frame.across);
        }
        const double share = std::min(1.0, frame.local / (0.75 * scene.seconds));
        const std::size_t shown = static_cast<std::size_t>(std::ceil(share * static_cast<double>(scene.parts.size())));
        const std::vector<Painted> some(scene.parts.begin(), scene.parts.begin() + static_cast<std::ptrdiff_t>(shown));
        return picture(some, frame.azimuth, frame.elevation, width, height, &frame.look, frame.across);
    };
    const std::size_t threads = std::clamp<std::size_t>(std::thread::hardware_concurrency(), 1, 8);
    for (std::size_t start = 0; start < frames.size(); start += threads) {
        std::vector<std::future<Image>> batch;
        for (std::size_t k = start; k < std::min(frames.size(), start + threads); ++k) {
            batch.push_back(std::async(std::launch::async, render, frames[k]));
        }
        for (std::future<Image>& image : batch) {
            const Image done = image.get();
            if (std::fwrite(done.rgb.data(), 1, done.rgb.size(), pipe) != done.rgb.size()) {
                pclose(pipe);
                throw std::runtime_error("ffmpeg stopped taking frames");
            }
        }
    }
    if (pclose(pipe) != 0) throw std::runtime_error("ffmpeg failed");
    std::printf("[%6.1f s] wrote %s (%zu frames, %.1f s) and %s\n", seconds(), path.c_str(), frames.size(),
                static_cast<double>(frames.size()) / fps, captionsPath.c_str());
}

// The finished model on show: the camera goes once all the way round it,
// rising and falling and closing in a little, with its shadow on the
// ground. Writes <directory>/<name>_showcase.mp4.
inline void makeShowcase(const std::string& directory, const std::string& name, const std::vector<Painted>& parts,
                         double ground, double secondsLong = 16.0) {
    const int width = film.width, height = film.height, fps = 30;
    const Shadow shadow = castShadow(parts, ground);
    const int n = static_cast<int>(std::lround(secondsLong * fps));
    const std::string path = directory + "/" + name + "_showcase.mp4";
    const std::string command = "ffmpeg -y -loglevel error -f rawvideo -pix_fmt rgb24 -s " + std::to_string(width) + "x" +
                                std::to_string(height) + " -r " + std::to_string(fps) +
                                " -i - -c:v libx264 -preset slow -crf 17 -pix_fmt yuv420p -movflags +faststart '" + path + "'";
    std::FILE* pipe = popen(command.c_str(), "w");
    if (!pipe) throw std::runtime_error("cannot start ffmpeg");
    const auto render = [&](int i) {
        const double share = static_cast<double>(i) / n;
        const double smooth = share * share * (3.0 - 2.0 * share);
        const double azimuth = 30.0 + 360.0 * smooth;
        const double elevation = 18.0 + 12.0 * std::sin(2.0 * kPi * share);
        const double across = film.across * (0.88 + 0.12 * std::cos(2.0 * kPi * share));
        return picture(parts, azimuth, elevation, width, height, &film.centre, across, &shadow);
    };
    const int threads = static_cast<int>(std::clamp<unsigned>(std::thread::hardware_concurrency(), 1, 8));
    for (int start = 0; start < n; start += threads) {
        std::vector<std::future<Image>> batch;
        for (int k = start; k < std::min(n, start + threads); ++k) batch.push_back(std::async(std::launch::async, render, k));
        for (std::future<Image>& image : batch) {
            const Image done = image.get();
            if (std::fwrite(done.rgb.data(), 1, done.rgb.size(), pipe) != done.rgb.size()) {
                pclose(pipe);
                throw std::runtime_error("ffmpeg stopped taking frames");
            }
        }
    }
    if (pclose(pipe) != 0) throw std::runtime_error("ffmpeg failed");
    std::printf("[%6.1f s] wrote %s (%d frames)\n", seconds(), path.c_str(), n);
}

// The assembly put together: the parts, in `order`, one after another,
// each coming from its place moved by `from[i]` and slowing down as it
// arrives, while the camera goes slowly round (from azimuth `turnFrom` to
// `turnTo`); then once more all the way round the whole. Writes
// <directory>/<name>_assembly.mp4.
inline void makeAssemblyFilm(const std::string& directory, const std::string& name, const std::vector<Painted>& parts,
                             const std::vector<std::size_t>& order, const std::vector<Vec3>& from, const Vec3& middle,
                             double across, double secondsLong, double turnFrom = 30.0, double turnTo = 80.0,
                             double elevationDegrees = 24.0, const Shadow* shadow = nullptr) {
    const int width = film.width, height = film.height, fps = 30;
    const int building = static_cast<int>(std::lround(secondsLong * fps));
    const int round = 10 * fps;
    const double fall = 0.8 * fps;  // frames a part takes to arrive
    const double start = (building - fall) / static_cast<double>(std::max<std::size_t>(order.size(), 1));  // frames between parts
    const std::string path = directory + "/" + name + "_assembly.mp4";
    const std::string command = "ffmpeg -y -loglevel error -f rawvideo -pix_fmt rgb24 -s " + std::to_string(width) + "x" +
                                std::to_string(height) + " -r " + std::to_string(fps) +
                                " -i - -c:v libx264 -preset medium -crf 18 -pix_fmt yuv420p -movflags +faststart '" + path + "'";
    std::FILE* pipe = popen(command.c_str(), "w");
    if (!pipe) throw std::runtime_error("cannot start ffmpeg");
    const auto render = [&](int frame) {
        std::vector<const Painted*> shown;
        std::vector<Painted> moving;  // the parts on their way, moved
        moving.reserve(order.size());
        double azimuth = turnFrom + (turnTo - turnFrom) * frame / building, elevation = elevationDegrees;
        if (frame >= building) {
            const double share = static_cast<double>(frame - building) / round;
            azimuth = turnTo + 360.0 * share * share * (3.0 - 2.0 * share);
            elevation = elevationDegrees - 6.0 * std::sin(kPi * share);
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
            const Vec3 away = from[order[k]] * (left * left);  // slower and slower
            moving.push_back(part);
            for (Vec3& p : moving.back().mesh.vertices) p = p + away;
            shown.push_back(&moving.back());
        }
        return pictureOf(shown, azimuth, elevation, width, height, &middle, across, shadow);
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
    std::printf("[%6.1f s] wrote %s (%d frames)\n", seconds(), path.c_str(), total);
}

}  // namespace showcase

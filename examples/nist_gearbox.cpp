// A replica, built with this kernel, of a public test part: the gearbox
// housing of the NIST "PMI Complex Test Case 2" (CTC-02). NIST publishes
// its test models for use without restriction, at
// https://www.nist.gov/el/systems-integration-division-73400/mbe-pmi-validation-and-conformance-testing/download-free-cad
// (the geometry is in "AP203 geometry only/nist_ctc_02_asme1_rc.stp").
//
// The drawing gives few dimensions and says to take the rest from the
// model, so every size here was measured from NIST's STEP file: its
// faces (planes, cylinders, cones, ...) and cuts through it. This program
// does not read that file to build anything: it builds the housing from
// those numbers with drafted prisms, revolves, booleans and rounded edges,
// and then compares the result with the original, imported as a mesh.
//
// Coordinates as in the original: z = 0 is the open top, the floor is at
// z = -330, the part is symmetric about x = 0. mm.
//
//   cad_nist_gearbox directory [--reference ctc02.stl] [--film]
//
// writes nist_gearbox.step, nist_gearbox.stl, pictures and
// nist_gearbox_showcase.mp4. With --reference (the original as STL, e.g.
// exported by FreeCAD) it also measures how far each surface is from the
// other and draws the replica coloured by that distance. --film writes the
// building of it as nist_gearbox_film.mp4 with its caption times.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cad/io.hpp"
#include "cad/nurbs.hpp"
#include "cad/render.hpp"
#include "showcase.hpp"

using namespace cad;
using nurbs::Curve;
using nurbs::Shell;
using nurbs::Surface;

namespace {

using namespace showcase;

const Vec3 kX{1, 0, 0}, kY{0, 1, 0}, kZ{0, 0, 1};
const double kDraft = std::tan(2.0 * kPi / 180.0);  // the walls of the housing
const double kDraft3 = std::tan(3.0 * kPi / 180.0);  // the bosses, the pad and the lugs

const Vec3 kMetal{0.70, 0.73, 0.77}, kOriginal{0.60, 0.70, 0.86};

struct P2 {
    double x, y;
};

// A plane to draw outlines in: origin, and two square axes.
struct Frame {
    Vec3 origin, ex, ey;
    Vec3 at(const P2& p) const { return origin + ex * p.x + ey * p.y; }
};

// One rational quadratic Bezier piece: a straight line, or an exact arc.
struct Piece {
    Vec3 a, m, b;
    double w;
};

// The outline of a polygon with its corners rounded (radius 0: sharp), as
// pieces from the middle of its first edge round, and the indices of the
// pieces after which it turns sharply.
struct Pieces {
    std::vector<Piece> pieces;
    std::vector<std::size_t> sharpAfter;
};

Pieces outlinePieces(const std::vector<P2>& c, const std::vector<double>& r, const Frame& f) {
    const std::size_t n = c.size();
    std::vector<Vec3> S(n), E(n), H(n);
    std::vector<double> W(n, 1.0);
    std::vector<char> arc(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 prev = f.at(c[(i + n - 1) % n]), here = f.at(c[i]), next = f.at(c[(i + 1) % n]);
        const Vec3 d1 = (here - prev).normalized(), d2 = (next - here).normalized();
        const double phi = std::acos(std::clamp(dot(d1, d2), -1.0, 1.0));
        H[i] = here;
        if (r[i] > 0.0 && phi > 1e-9) {
            const double t = r[i] * std::tan(0.5 * phi);
            S[i] = here - d1 * t;
            E[i] = here + d2 * t;
            W[i] = std::cos(0.5 * phi);
            arc[i] = 1;
        } else {
            S[i] = E[i] = here;
        }
    }
    Pieces out;
    const auto line = [&](const Vec3& a, const Vec3& b) {
        if ((b - a).length() > 1e-9) out.pieces.push_back({a, (a + b) * 0.5, b, 1.0});
    };
    const Vec3 start = (E[0] + S[1 % n]) * 0.5;
    line(start, S[1 % n]);
    for (std::size_t k = 1; k <= n; ++k) {
        const std::size_t i = k % n;
        if (arc[i]) {
            out.pieces.push_back({S[i], H[i], E[i], W[i]});
        } else if (!out.pieces.empty()) {
            out.sharpAfter.push_back(out.pieces.size() - 1);
        }
        line(E[i], i == 0 ? start : S[(i + 1) % n]);
    }
    return out;
}

Curve curveOf(const std::vector<Piece>& pieces) {
    std::vector<Vec3> points{pieces.front().a};
    std::vector<double> weights{1.0}, knots{0, 0, 0};
    for (std::size_t k = 0; k < pieces.size(); ++k) {
        points.push_back(pieces[k].m);
        weights.push_back(pieces[k].w);
        points.push_back(pieces[k].b);
        weights.push_back(1.0);
        const double t = static_cast<double>(k + 1);
        knots.push_back(t);
        knots.push_back(t);
    }
    knots.push_back(static_cast<double>(pieces.size()));
    return nurbs::makeCurve(2, points, knots, weights);
}

// The runs of pieces between sharp turns (one run when there are none).
std::vector<std::vector<Piece>> runsOf(const Pieces& p) {
    if (p.sharpAfter.empty()) return {p.pieces};
    std::vector<std::vector<Piece>> runs;
    const std::size_t n = p.pieces.size(), first = (p.sharpAfter.front() + 1) % n;
    std::vector<Piece> run;
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t i = (first + k) % n;
        run.push_back(p.pieces[i]);
        if (std::find(p.sharpAfter.begin(), p.sharpAfter.end(), i) != p.sharpAfter.end()) {
            runs.push_back(run);
            run.clear();
        }
    }
    if (!run.empty()) runs.push_back(run);
    return runs;
}

double signedArea(const std::vector<P2>& c) {
    double a = 0.0;
    for (std::size_t i = 0; i < c.size(); ++i) {
        const P2& p = c[i];
        const P2& q = c[(i + 1) % c.size()];
        a += p.x * q.y - q.x * p.y;
    }
    return 0.5 * a;
}

// The polygon with every edge moved `inset` inwards (outwards when negative).
std::vector<P2> inset(const std::vector<P2>& c, double by) {
    const std::size_t n = c.size();
    const double s = signedArea(c) > 0.0 ? 1.0 : -1.0;
    std::vector<P2> point(n), dir(n);
    for (std::size_t i = 0; i < n; ++i) {
        const P2& a = c[i];
        const P2& b = c[(i + 1) % n];
        const double l = std::hypot(b.x - a.x, b.y - a.y);
        dir[i] = {(b.x - a.x) / l, (b.y - a.y) / l};
        point[i] = {a.x - s * dir[i].y * by, a.y + s * dir[i].x * by};
    }
    std::vector<P2> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t j = (i + n - 1) % n;  // the edge before corner i
        const double det = dir[j].x * (-dir[i].y) - dir[j].y * (-dir[i].x);
        const double dx = point[i].x - point[j].x, dy = point[i].y - point[j].y;
        const double t = (dx * (-dir[i].y) - dy * (-dir[i].x)) / det;
        out[i] = {point[j].x + dir[j].x * t, point[j].y + dir[j].y * t};
    }
    return out;
}

// Flat ends and walls sewn into a solid; the ends are outlined by points
// along the walls' edges, and which spacing joins up depends on the size,
// so a few are tried.
Shell closeUp(std::vector<nurbs::TrimmedSurface> walls, const Curve& one, const Curve& other, double size,
              const char* what) {
    for (const double sag : {1e-5, 3e-6, 3e-5, 1e-6, 1e-4}) {
        std::vector<nurbs::TrimmedSurface> faces = walls;
        for (const Curve* c : {&one, &other}) {
            std::vector<Vec3> ring = nurbs::polyline(*c, sag * size);
            ring.pop_back();
            faces.push_back(nurbs::flat(ring));
        }
        Shell shell = nurbs::sew(faces);
        if (shell.closed()) return shell;
    }
    throw std::runtime_error(std::string("the ") + what + " did not close");
}

// A prism whose walls lean: the polygon (corners rounded with the radii)
// drawn in the frame, swept along `along`, each edge moving `by` inwards on
// the way (outwards when negative). Corner radii stay as they are.
Shell drafted(const std::vector<P2>& corners, const std::vector<double>& radii, const Frame& f, const Vec3& along,
              double by, const char* what) {
    const Frame g{f.origin + along, f.ex, f.ey};
    const Pieces top = outlinePieces(corners, radii, f), bottom = outlinePieces(inset(corners, by), radii, g);
    if (top.pieces.size() != bottom.pieces.size()) throw std::runtime_error(std::string("the ") + what + " is too small");
    std::vector<nurbs::TrimmedSurface> walls;
    const std::vector<std::vector<Piece>> a = runsOf(top), b = runsOf(bottom);
    for (std::size_t k = 0; k < a.size(); ++k) walls.push_back(nurbs::trimmed(nurbs::ruled(curveOf(a[k]), curveOf(b[k]))));
    double size = along.length();
    for (const P2& p : corners) size = std::max(size, std::hypot(p.x, p.y));
    return closeUp(walls, curveOf(top.pieces), curveOf(bottom.pieces), size, what);
}

// A cone (or cylinder) between two circles about an axis.
Shell frustum(const Vec3& base, const Vec3& axis, double r0, double r1, double turn) {
    const Vec3 n = axis.normalized();
    Vec3 u = cross(n, std::abs(n.z) < 0.9 ? kZ : kX).normalized();
    const Vec3 v = cross(n, u);
    const Vec3 uu = u * std::cos(turn) + v * std::sin(turn), vv = cross(n, uu);
    const Curve a = nurbs::arc(base, uu * r0, vv * r0, 0.0, 2.0 * kPi);
    const Curve b = nurbs::arc(base + axis, uu * r1, vv * r1, 0.0, 2.0 * kPi);
    return closeUp({nurbs::trimmed(nurbs::ruled(a, b))}, a, b, std::max({r0, r1, axis.length()}), "frustum");
}

Shell cylinder(const Vec3& base, const Vec3& axis, double r, double turn = 0.37) { return frustum(base, axis, r, r, turn); }

// A drilled hole: a cylinder `depth` deep from `mouth` along `dir`, with
// the 118-degree point of the drill at its bottom. The cutter starts a
// little outside the mouth.
Shell drill(const Vec3& mouth, const Vec3& dir, double r, double depth, double turn = 0.37) {
    const Vec3 n = dir.normalized();
    Vec3 u = cross(n, std::abs(n.z) < 0.9 ? kZ : kX).normalized();
    const Vec3 v = cross(n, u);
    u = u * std::cos(turn) + v * std::sin(turn);
    const Vec3 top = mouth - n * 5.0, bottom = mouth + n * depth, tip = bottom + n * (r / std::tan(59.0 * kPi / 180.0));
    const Surface side = nurbs::revolve(nurbs::line(top + u * r, bottom + u * r), top, n);
    const Surface point = nurbs::revolve(nurbs::line(bottom + u * r, tip), top, n);
    const Surface cap = nurbs::revolve(nurbs::line(top, top + u * r), top, n);
    const Shell shell = nurbs::sew({nurbs::trimmed(side), nurbs::trimmed(point), nurbs::trimmed(cap)});
    if (!shell.closed()) throw std::runtime_error("a drilled hole did not close");
    return shell;
}

Shell box(const Vec3& lo, const Vec3& hi) { return showcase::box(lo, hi - lo); }

// A prism of a polygon in the plane y = const (corners given as x, z),
// pushed along y. Used for the slanted cuts under the lugs.
Shell slab(const std::vector<P2>& xz, double y0, double y1) {
    const Frame f{{0, y0, 0}, kX, kZ};
    return drafted(xz, std::vector<double>(xz.size(), 0.0), f, kY * (y1 - y0), 0.0, "slab");
}

// Many cutters as one shell, so that one boolean takes them all.
Shell together(const std::vector<Shell>& shells) {
    Shell all = shells.front();
    for (std::size_t k = 1; k < shells.size(); ++k) all = nurbs::unite(all, shells[k]);
    return all;
}

// Rounds an edge where it can; says so when it cannot, and goes on.
Shell tryRounding(const Shell& shell, const Vec3& near, double radius, const char* what, bool* done = nullptr) {
    try {
        Shell out = nurbs::rounded(shell, {near}, radius);
        if (!out.closed()) throw std::runtime_error("did not close");
        if (done) *done = true;
        return out;
    } catch (const std::exception& error) {
        std::printf("   (%s: not rounded: %s)\n", what, error.what());
        if (done) *done = false;
        return shell;
    }
}

// Takes a round cutter out of a shell. Where its seam (the line along it
// where its surface starts and ends) falls can trip the booleans, so if
// the result does not close the cutter is turned about its axis and
// tried again.
Shell cut(const Shell& body, const std::function<Shell(double)>& cutter, const char* what) {
    for (const double turn : {0.37, 2.9, 1.6, 4.4, 5.6, 1.1}) {
        try {
            Shell out = nurbs::subtract(body, cutter(turn));
            if (out.closed()) return out;
        } catch (const std::exception&) {
        }
    }
    throw std::runtime_error(std::string("cutting the ") + what + " did not give a closed solid");
}

Mat4 mirrorY() { return Mat4::reflection(kY, 390.0); }  // front to back: the two ends are alike

// ---- distances between two meshes, through a grid of buckets

struct Nearest {
    const TriMesh& mesh;
    double cell;
    std::unordered_map<long long, std::vector<std::uint32_t>> buckets;

    long long key(int i, int j, int k) const {
        return (static_cast<long long>(i + 4096) << 40) | (static_cast<long long>(j + 4096) << 20) | (k + 4096);
    }
    Nearest(const TriMesh& m, double c) : mesh(m), cell(c) {
        for (std::uint32_t t = 0; t < mesh.triangles.size(); ++t) {
            Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
            for (const std::uint32_t v : mesh.triangles[t]) {
                const Vec3& p = mesh.vertices[v];
                lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
            for (int i = static_cast<int>(std::floor(lo.x / cell)); i <= static_cast<int>(std::floor(hi.x / cell)); ++i)
                for (int j = static_cast<int>(std::floor(lo.y / cell)); j <= static_cast<int>(std::floor(hi.y / cell)); ++j)
                    for (int k = static_cast<int>(std::floor(lo.z / cell)); k <= static_cast<int>(std::floor(hi.z / cell)); ++k)
                        buckets[key(i, j, k)].push_back(t);
        }
    }
    static double toTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
        // Ericson, Real-Time Collision Detection, 5.1.5.
        const Vec3 ab = b - a, ac = c - a, ap = p - a;
        const double d1 = dot(ab, ap), d2 = dot(ac, ap);
        if (d1 <= 0 && d2 <= 0) return (p - a).length();
        const Vec3 bp = p - b;
        const double d3 = dot(ab, bp), d4 = dot(ac, bp);
        if (d3 >= 0 && d4 <= d3) return (p - b).length();
        const double vc = d1 * d4 - d3 * d2;
        if (vc <= 0 && d1 >= 0 && d3 <= 0) return (p - (a + ab * (d1 / (d1 - d3)))).length();
        const Vec3 cp = p - c;
        const double d5 = dot(ab, cp), d6 = dot(ac, cp);
        if (d6 >= 0 && d5 <= d6) return (p - c).length();
        const double vb = d5 * d2 - d1 * d6;
        if (vb <= 0 && d2 >= 0 && d6 <= 0) return (p - (a + ac * (d2 / (d2 - d6)))).length();
        const double va = d3 * d6 - d5 * d4;
        if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
            return (p - (b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6))))).length();
        const double denom = 1.0 / (va + vb + vc);
        return (p - (a + ab * (vb * denom) + ac * (vc * denom))).length();
    }
    // The distance to the mesh, or `far` if it is further than that.
    double distance(const Vec3& p, double far) const {
        const int reach = static_cast<int>(std::ceil(far / cell));
        const int ci = static_cast<int>(std::floor(p.x / cell)), cj = static_cast<int>(std::floor(p.y / cell)),
                  ck = static_cast<int>(std::floor(p.z / cell));
        double best = far;
        for (int i = ci - reach; i <= ci + reach; ++i)
            for (int j = cj - reach; j <= cj + reach; ++j)
                for (int k = ck - reach; k <= ck + reach; ++k) {
                    const auto found = buckets.find(key(i, j, k));
                    if (found == buckets.end()) continue;
                    for (const std::uint32_t t : found->second) {
                        const auto& tri = mesh.triangles[t];
                        best = std::min(best, toTriangle(p, mesh.vertices[tri[0]], mesh.vertices[tri[1]], mesh.vertices[tri[2]]));
                    }
                }
        return best;
    }
};

double meshVolume(const TriMesh& m) {
    double v = 0.0;
    for (const auto& t : m.triangles) v += dot(m.vertices[t[0]], cross(m.vertices[t[1]], m.vertices[t[2]])) / 6.0;
    return v;
}

// Points spread over a mesh: its vertices and the middles of its triangles.
std::vector<Vec3> samples(const TriMesh& m) {
    std::vector<Vec3> out = m.vertices;
    for (const auto& t : m.triangles) out.push_back((m.vertices[t[0]] + m.vertices[t[1]] + m.vertices[t[2]]) * (1.0 / 3.0));
    return out;
}

struct Spread {
    double mean = 0, p95 = 0, max = 0, within01 = 0, within05 = 0;
};

Spread spreadOf(std::vector<double> d) {
    Spread s;
    if (d.empty()) return s;
    double sum = 0;
    for (const double x : d) {
        sum += x;
        if (x <= 0.1) s.within01 += 1;
        if (x <= 0.5) s.within05 += 1;
    }
    s.mean = sum / d.size();
    s.within01 /= d.size();
    s.within05 /= d.size();
    std::sort(d.begin(), d.end());
    s.p95 = d[static_cast<std::size_t>(0.95 * (d.size() - 1))];
    s.max = d.back();
    return s;
}

int build(const std::string& directory, const std::string& referencePath) {
    const int cells = 4;
    const auto show = [&](const Shell& s) { return Painted{s.tessellate(cells, cells), kMetal}; };
    const auto tool = [&](const Shell& s) { return Painted{s.tessellate(cells, cells), kHighlight}; };
    const auto step = [&](const std::string& caption, const Shell& body, const std::vector<Shell>& tools, double secondsLong = 2.2) {
        if (!film.on) return;
        std::vector<Painted> parts{show(body)};
        for (const Shell& t : tools) parts.push_back(tool(t));
        record(caption, secondsLong, std::move(parts));
    };

    TriMesh reference;
    if (!referencePath.empty()) {
        reference = readStl(referencePath).triangulate();
        std::printf("reference %s: %zu triangles, volume %.0f mm3\n", referencePath.c_str(), reference.triangles.size(),
                    meshVolume(reference));
        if (film.on) {
            record("#NIST 公开测试零件 CTC-02：齿轮箱壳体，664 个面（导入的原模型）", 3.5, {{reference, kOriginal}});
            record("目标：只用量出来的尺寸，在自己的 CAD 内核里把它重新造出来", 3.0, {{reference, kOriginal}});
        }
    } else if (film.on) {
        record("#复原 NIST 公开测试零件 CTC-02：齿轮箱壳体", 3.0, {});
    }

    // ---- the outer body: the plan at the top, walls leaning in by 2 degrees, corners R25
    const std::vector<P2> plan{{250, 0}, {250, 400}, {175, 529.9}, {175, 780}, {-175, 780}, {-175, 529.9}, {-250, 400}, {-250, 0}};
    const std::vector<double> r25(plan.size(), 25.0);
    // Started 50 above the top (cut back to z = 0 later, round the lugs).
    Shell body = drafted(inset(plan, -50.0 * kDraft), r25, {{0, 0, 50}, kX, kY}, {0, 0, -380}, 380.0 * kDraft, "body");
    say("outer body", body);
    step("1  外壳：俯视轮廓（8 段直线、R25 圆角），四壁 2° 拔模，拉伸 380", body, {});
    body = tryRounding(body, {0, 330.0 * kDraft, -330}, 20.0, "bottom edge");
    say("bottom edge rounded", body);
    step("2  底边倒 R25 圆角（滚球）", body, {});

    // ---- the bosses at the two ends: cones of 3 degrees about the bore line
    const Shell bossFront = frustum({0, -40, -140}, {0, 60, 0}, 100.0, 100.0 + 60.0 * kDraft3, 0.6);
    const Shell bossBack = bossFront.transformed(mirrorY());
    body = nurbs::unite(nurbs::unite(body, bossFront), bossBack);
    say("end bosses", body);
    step("3  两端的轴承座凸台：3° 锥台，并到壳体上", body, {bossFront, bossBack});
    body = tryRounding(body, {0, 1.3, -37.9}, 10.0, "front boss");
    body = tryRounding(body, {0, 778.7, -37.9}, 10.0, "back boss");

    // ---- the bosses on the sides: elliptical (120 x 90), leaning 3 degrees
    {
        const auto sideBoss = [&](double s) {
            const Vec3 face{s * 265.0, 200.0, -185.0}, deep{s * 228.0, 200.0, -185.0};
            const double grow = 37.0 * kDraft3;
            const Curve a = nurbs::arc(face, kY * 120.0, kZ * 90.0, 0.37, 0.37 + 2.0 * kPi);
            const Curve b = nurbs::arc(deep, kY * (120.0 + grow), kZ * (90.0 + grow), 0.37, 0.37 + 2.0 * kPi);
            return closeUp({nurbs::trimmed(nurbs::ruled(a, b))}, a, b, 140.0, "side boss");
        };
        const Shell right = sideBoss(1.0), left = sideBoss(-1.0);
        body = nurbs::unite(nurbs::unite(body, right), left);
        say("side bosses", body);
        step("4  两侧的椭圆凸台（120×90），3° 拔模", body, {right, left});
        body = tryRounding(body, {246.8, 200, -91.5}, 10.0, "right boss");
        body = tryRounding(body, {-246.8, 200, -91.5}, 10.0, "left boss");
    }

    // ---- the lugs: ears with a notch, their sides leaning 3 degrees, their undersides 5 degrees
    std::vector<Shell> lugs;
    {
        const std::vector<P2> big{{235, 31.53}, {340, 50.04}, {340, 139.94}, {305, 146.11},
                                  {305, 253.89}, {340, 260.06}, {340, 349.96}, {235, 368.47}};
        const std::vector<double> bigR{0, 10, 10, 10, 10, 10, 10, 0};
        const std::vector<P2> small{{160, 555.43}, {265, 573.94}, {265, 690.06}, {160, 708.57}};
        const std::vector<double> smallR{0, 10, 10, 0};
        const auto lug = [&](const std::vector<P2>& outline, const std::vector<double>& radii, double y0, double y1,
                             double zAt, double xAt) {
            Shell l = drafted(outline, radii, {{0, 0, 40}, kX, kY}, {0, 0, -110}, 110.0 * kDraft3, "lug");
            // Under it, a plane rising outwards at 5 degrees: z = zAt at x = xAt.
            const double slope = std::tan(5.0 * kPi / 180.0);
            const auto zOf = [&](double x) { return zAt + slope * (x - xAt); };
            const Shell under = slab({{150, -150}, {420, -150}, {420, zOf(420)}, {150, zOf(150)}}, y0, y1);
            return nurbs::subtract(l, under);
        };
        // Each lug gets its holes (R11) and the spot faces under them (R30)
        // before it goes on.
        // In the original the flat tops of the spot faces (z = -41) run out
        // through the slanted underside at their outer edge. A second cut
        // like that into the same face does not close yet, and a top only
        // just inside leaves a sliver of wall the booleans weld wrongly, so
        // here they are 1.5 deeper (z = -39.5), clearly inside the lug.
        // (The holes themselves go through after the top is cut.)
        const auto bored = [&](Shell l, const std::vector<P2>& centres) {
            for (const P2& c : centres) {
                l = cut(l, [&](double turn) { return cylinder({c.x, c.y, -80}, {0, 0, 40.5}, 30.0, turn); }, "spot face");
            }
            return l;
        };
        const Shell bigRight = bored(lug(big, bigR, -20, 420, -43.5, 300), {{302, 97}, {302, 302}});
        const Shell smallRight = bored(lug(small, smallR, 520, 740, -43.1, 230), {{227, 635}});
        lugs = {bigRight, bigRight.mirrored(kX), smallRight, smallRight.mirrored(kX)};
        for (const Shell& l : lugs) body = nurbs::unite(body, l);
        say("lugs", body);
        step("5  四个安装耳：带缺口的耳片，侧面 3°、底面 5° 斜面，底面锪平 R30", body, lugs);
    }

    // ---- the pad under the floor, with its window
    {
        const std::vector<P2> pad{{135, 115}, {135, 364.9}, {82.4, 465}, {-82.4, 465}, {-135, 364.9}, {-135, 115}};
        const std::vector<P2> window{{90, 160}, {90, 353.9}, {55.29, 420}, {-55.29, 420}, {-90, 353.9}, {-90, 160}};
        const Shell block = drafted(pad, std::vector<double>(6, 0.0), {{0, 0, -360}, kX, kY}, {0, 0, 35}, -35.0 * kDraft3, "pad");
        // The window is cut as a pocket after the block is on: a ring put on
        // in one go would leave an island of the floor, which the booleans
        // cannot do yet. The pocket stops 0.5 short of the floor plane, so
        // that its end does not lie in it.
        const Shell hole = drafted(inset(window, -5.0 * kDraft3), std::vector<double>(6, 7.5), {{0, 0, -365}, kX, kY},
                                   {0, 0, 35.5}, 35.5 * kDraft3, "window");
        body = nurbs::unite(body, block);
        body = nurbs::subtract(body, hole);
        say("pad", body);
        const Shell ring = nurbs::subtract(block, hole);
        step("6  底部凸台：外形 3° 拔模，中间开窗口（R8 圆角）", body, {ring});
    }

    // ---- everything above the top goes, except the lugs
    {
        // Above z = 0 there is nothing beyond x = +-270 but the big lugs, so
        // the cutter ends there (making their inner faces), with a notch on
        // either side for the small lugs (whose inner faces are at x = +-195).
        // A cutter with holes right through it does not cut cleanly yet.
        Shell top = box({-270, -100, 0}, {270, 900, 100});
        top = nurbs::subtract(top, box({195, 540, -1}, {280, 725, 101}));
        top = nurbs::subtract(top, box({-280, 540, -1}, {-195, 725, 101}));
        body = nurbs::subtract(body, top);
        say("top cut", body);
        for (const double s : {1.0, -1.0}) {
            for (const P2& c : {P2{302, 97}, P2{302, 302}, P2{227, 635}}) {
                body = cut(body, [&](double turn) { return cylinder({s * c.x, c.y, -80}, {0, 0, 160}, 11.0, turn); }, "lug hole");
            }
        }
        say("lug holes", body);
        step("7  削平顶面 z = 0，只留下耳片高出 40；耳片钻通孔 R11", body, {});
    }

    // ---- the inside: the plan 40 in, walls leaning the same way, floor 40 thick, R25 inside
    {
        const std::vector<P2> inner = inset(plan, 40.0);
        Shell cavity = drafted(inset(inner, -10.0 * kDraft), r25, {{0, 0, 10}, kX, kY}, {0, 0, -300}, 300.0 * kDraft, "cavity");
        cavity = tryRounding(cavity, {0, 40.0 + 290.0 * kDraft, -290}, 24.5, "cavity floor");
        body = nurbs::subtract(body, cavity);
        say("hollowed", body);
        step("8  挖出内腔：轮廓内缩 40，同样 2° 拔模，底部 R25", body, {cavity}, 2.6);
    }

    // ---- the bores at the ends: counterbore R60, bore R20, steps R37.5 and R57.5 inside
    {
        struct Step {
            double y, length, r;
        };
        std::vector<Shell> both;
        for (const Step& st : {Step{-50, 18, 60.0}, Step{-45, 65, 20.0}, Step{17, 13, 37.5}, Step{25, 35, 57.5}}) {
            for (const bool back : {false, true}) {
                const auto make = [&](double turn) {
                    const Shell c = cylinder({0, st.y, -140}, {0, st.length, 0}, st.r, turn);
                    return back ? c.transformed(mirrorY()) : c;
                };
                both.push_back(make(0.37));
                body = cut(body, make, "end bore");
            }
        }
        say("end bores", body);
        step("9  两端的阶梯孔：沉孔 R60、通孔 R20、内侧台阶 R37.5 和 R57.5", body, both);
    }
    // ---- the bores at the sides: counterbore R50, bore R26, R57.5 inside
    {
        std::vector<Shell> both;
        for (const double s : {1.0, -1.0}) {
            for (const auto& [x, length, r] : {std::array<double, 3>{257, 20, 50.0}, std::array<double, 3>{220, 40, 26.0},
                                               std::array<double, 3>{180, 45, 57.5}}) {
                const auto make = [&, x = x, length = length, r = r](double turn) {
                    return cylinder({s * x, 200, -185}, {s * length, 0, 0}, r, turn);
                };
                both.push_back(make(0.37));
                body = cut(body, make, "side bore");
            }
        }
        say("side bores", body);
        step("10  两侧的阶梯孔：沉孔 R50、通孔 R26、内侧 R57.5", body, both);
    }

    // ---- the slot through the floor: 70 wide, R15 corners, a circle R60 in the middle
    {
        const Shell rect = drafted({{35, 196}, {35, 376}, {-35, 376}, {-35, 196}}, {15, 15, 15, 15}, {{0, 0, -340}, kX, kY},
                                   {0, 0, 60}, 0.0, "slot");
        const Shell slot = nurbs::unite(rect, cylinder({0, 286, -345}, {0, 0, 70}, 60.0, 0.3));
        body = nurbs::subtract(body, slot);
        say("floor slot", body);
        step("11  底板上的通孔：圆角长槽加 R60 圆", body, {slot});
    }

    // ---- the O-ring groove round the window: 8 wide, 8 deep
    {
        const std::vector<P2> outer{{109, 141}, {109, 358.57}, {66.77, 439}, {-66.77, 439}, {-109, 358.57}, {-109, 141}};
        const std::vector<P2> inner{{101, 149}, {101, 356.6}, {61.94, 431}, {-61.94, 431}, {-101, 356.6}, {-101, 149}};
        const Shell groove = nurbs::subtract(
            drafted(outer, std::vector<double>(6, 18.0), {{0, 0, -365}, kX, kY}, {0, 0, 13}, 0.0, "groove"),
            drafted(inner, std::vector<double>(6, 10.0), {{0, 0, -370}, kX, kY}, {0, 0, 30}, 0.0, "groove core"));
        body = nurbs::subtract(body, groove);
        say("groove", body);
        step("12  窗口外圈的密封槽：宽 8、深 8", body, {groove});
    }

    // ---- drilled holes: 30 round the top, 2 dowels, 22 under the pad, 10 on each side boss
    {
        std::vector<std::function<Shell(double)>> drills, plain;
        std::vector<Vec3> mouths;
        const auto add = [&](const Vec3& mouth, const Vec3& dir, double r, double depth) {
            drills.push_back([=](double turn) { return drill(mouth, dir, r, depth, turn); });
            plain.push_back([=](double turn) { return cylinder(mouth - dir * 5.0, dir * (depth + 5.0), r, turn); });
            mouths.push_back(mouth);
        };
        std::vector<P2> rim{{35, 20}, {110, 20}, {185, 20}, {230, 60}, {230, 135}, {230, 210}, {230, 285},
                            {230, 360}, {207, 435}, {169, 500}, {155, 560}, {155, 635}, {155, 710}, {110, 760}, {35, 760}};
        for (const P2& p : rim)
            for (const double s : {1.0, -1.0}) add({s * p.x, p.y, 0}, -kZ, 5.05, 30.0);
        add({216, 25, 0}, -kZ, 6.0, 25.0);
        add({-150, 755, 0}, -kZ, 6.0, 25.0);
        std::vector<P2> pad{{122, 128}, {122, 176}, {122, 224}, {122, 272}, {122, 320}, {122, 361.8},
                            {25, 128},  {74, 128},  {25, 452},  {74.64, 452}, {97.95, 407.6}};
        for (const P2& p : pad)
            for (const double s : {1.0, -1.0}) add({s * p.x, p.y, -360}, kZ, 4.19, 25.0);
        std::vector<P2> side{{112, -185}, {288, -185}, {126.83, -145}, {126.83, -225}, {273.17, -145},
                             {273.17, -225}, {171.1, -117}, {171.1, -253}, {228.9, -117}, {228.9, -253}};
        for (const P2& p : side)
            for (const double s : {1.0, -1.0}) add({s * 265.0, p.x, p.y}, kX * -s, 4.19, 25.0);
        std::printf("   %zu holes to drill\n", drills.size());
        if (film.on) {
            std::vector<Painted> parts{show(body)};
            for (const auto& h : drills) parts.push_back(tool(h(0.37)));
            record("13  钻孔：顶面 30 个、定位销 2 个、底部 22 个、两侧各 10 个（带 118° 钻尖）", 3.0, std::move(parts));
        }
        int k = 0;
        int flat = 0;
        for (std::size_t i = 0; i < drills.size(); ++i) {
            const auto& h = drills[i];
            try {
                body = cut(body, h, "drilled hole");
            } catch (const std::exception&) {
                // The point of the drill would not cut cleanly here: a flat bottom instead.
                std::printf("   hole at (%.1f %.1f %.1f): flat-bottomed\n", mouths[i].x, mouths[i].y, mouths[i].z);
                body = cut(body, plain[i], "drilled hole");
                ++flat;
            }
            if (++k % 16 == 0) say("drilled", body);
        }
        say("drilled", body);
        if (flat) std::printf("   %d holes with flat bottoms\n", flat);
    }

    // ---- what came out
    if (!body.closed()) throw std::runtime_error("the housing did not close");
    const double volume = body.volume();
    std::printf("\nreplica: %zu faces, volume %.0f mm3\n", body.faces.size(), volume);
    nurbs::writeStep(body, directory + "/nist_gearbox.step");
    const TriMesh mesh = body.tessellate(8, 8);
    writeStlBinary(mesh, directory + "/nist_gearbox.stl");
    const std::vector<Painted> painted{{mesh, kMetal}};
    const Vec3 middle{0, 390, -160};
    writePng(picture(painted, 35, 30, 1600, 1100, &middle, 1450), directory + "/nist_gearbox_top.png");
    writePng(picture(painted, 215, -35, 1600, 1100, &middle, 1450), directory + "/nist_gearbox_bottom.png");
    writePng(picture(painted, 120, 20, 1600, 1100, &middle, 1450), directory + "/nist_gearbox_side.png");
    std::printf("[%6.1f s] wrote nist_gearbox.step, .stl and pictures\n", seconds());

    std::vector<Painted> coloured;
    if (!reference.triangles.empty()) {
        const double refVolume = meshVolume(reference);
        std::printf("volume: replica %.0f, original %.0f (%+.3f %%)\n", volume, refVolume, 100.0 * (volume - refVolume) / refVolume);
        const Nearest toOriginal(reference, 6.0), toReplica(mesh, 6.0);
        const double far = 12.0;
        std::vector<double> there, back;
        for (const Vec3& p : samples(mesh)) there.push_back(toOriginal.distance(p, far));
        for (const Vec3& p : samples(reference)) back.push_back(toReplica.distance(p, far));
        for (const auto& [name, d] : {std::pair<const char*, std::vector<double>*>{"replica to original", &there},
                                     std::pair<const char*, std::vector<double>*>{"original to replica", &back}}) {
            const Spread s = spreadOf(*d);
            std::printf("%s: mean %.3f mm, 95%% within %.3f mm, max %.2f mm%s; within 0.1 mm %.1f %%, within 0.5 mm %.1f %%\n", name,
                        s.mean, s.p95, s.max, s.max >= far ? " (or more)" : "", 100 * s.within01, 100 * s.within05);
        }
        // The original, coloured by how far the replica is from each part of it:
        // what the replica misses shows up here.
        const double bands[] = {0.1, 0.5, 2.0, 5.0, 1e300};
        const Vec3 colours[] = {{0.30, 0.72, 0.40}, {0.62, 0.80, 0.32}, {0.95, 0.80, 0.25}, {0.95, 0.55, 0.20}, {0.88, 0.22, 0.20}};
        std::vector<TriMesh> parts(5);
        for (auto& p : parts) p.vertices = reference.vertices;
        std::vector<double> vertexGap(reference.vertices.size());
        for (std::size_t v = 0; v < reference.vertices.size(); ++v) vertexGap[v] = back[v];
        for (std::size_t t = 0; t < reference.triangles.size(); ++t) {
            const auto& tri = reference.triangles[t];
            const double g = std::max({vertexGap[tri[0]], vertexGap[tri[1]], vertexGap[tri[2]], back[reference.vertices.size() + t]});
            int band = 0;
            while (g > bands[band]) ++band;
            parts[static_cast<std::size_t>(band)].triangles.push_back(tri);
        }
        for (int b = 0; b < 5; ++b)
            if (!parts[static_cast<std::size_t>(b)].triangles.empty()) coloured.push_back({parts[static_cast<std::size_t>(b)], colours[b]});
        writePng(picture(coloured, 35, 30, 1600, 1100, &middle, 1450), directory + "/nist_gearbox_gaps_top.png");
        writePng(picture(coloured, 215, -35, 1600, 1100, &middle, 1450), directory + "/nist_gearbox_gaps_bottom.png");
        // Side by side: the original (blue) and the replica.
        std::vector<Painted> pair{{reference, kOriginal}};
        TriMesh moved = mesh;
        for (Vec3& p : moved.vertices) p.x += 800.0;
        pair.push_back({moved, kMetal});
        const Vec3 pairMiddle{400, 390, -160};
        writePng(picture(pair, 30, 28, 2000, 1000, &pairMiddle, 2300), directory + "/nist_gearbox_pair.png");
        std::printf("[%6.1f s] wrote the comparison pictures\n", seconds());
    }

    film.centre = middle;
    film.across = 1500.0;
    if (film.on) {
        if (!coloured.empty()) {
            record("对比：原模型按到复原件的距离着色——绿 <0.1 mm，黄绿 <0.5，黄 <2，橙 <5，红 ≥5", 5.0, coloured);
        }
        makeFilm(directory, "nist_gearbox", painted, "完成：复原件与 NIST 原模型对比见报告");
    }
    makeShowcase(directory, "nist_gearbox", painted, -360.0, 14.0);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string directory = "out", referencePath;
        film.centre = {0, 390, -160};
        film.across = 1500.0;
        for (int k = 1; k < argc; ++k) {
            const std::string a = argv[k];
            if (a == "--film") {
                film.on = true;
            } else if (a == "--reference" && k + 1 < argc) {
                referencePath = argv[++k];
            } else {
                directory = a;
            }
        }
        return build(directory, referencePath);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "nist_gearbox: %s\n", error.what());
        return 1;
    }
}

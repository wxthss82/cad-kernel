// Reading whole assemblies from STEP (AP203, AP214, AP242): the product
// tree with its placements, every solid as a shell of trimmed NURBS faces,
// and the colours. See importStep in cad/nurbs.hpp.
//
// A face of a file is a surface (plane, cylinder, cone, sphere, torus or
// B-spline) and loops of edges on it. Each edge is followed by points along
// its curve, the same points for both faces that share it; on the face the
// points are taken to the surface's own parameters (angle and height for a
// cylinder, and so on), where the loops are put together: unwound across the
// seam, run along the pole where they pass through one, and, for a band that
// goes all the way round, joined along the seam into one loop. The face then
// becomes the exact NURBS patch of its surface over the range the loops
// cover, trimmed by the loops; the faces of a solid are sewn into a shell.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cad/brep.hpp"
#include "cad/nurbs.hpp"
#include "parallel.hpp"
#include "step_records.hpp"

namespace cad::nurbs {
namespace {

using brep::detail::Record;
using brep::detail::Value;

constexpr double kTurn = 2.0 * kPi;

struct P2 {
    double a = 0.0, b = 0.0;
};

double area2(const std::vector<P2>& ring) {
    double s = 0.0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const P2& p = ring[i];
        const P2& q = ring[(i + 1) % ring.size()];
        s += p.a * q.b - q.a * p.b;
    }
    return 0.5 * s;
}

bool insideRing(const std::vector<P2>& ring, const P2& p) {
    bool in = false;
    for (std::size_t i = 0, j = ring.size() - 1; i < ring.size(); j = i++) {
        const P2& u = ring[i];
        const P2& w = ring[j];
        if ((u.b > p.b) != (w.b > p.b) && p.a < (w.a - u.a) * (p.b - u.b) / (w.b - u.b) + u.a) in = !in;
    }
    return in;
}

// The parameter of the NURBS arc (as nurbs::arc and nurbs::revolve make it:
// equal rational quadratic pieces of at most a quarter turn) at an angle
// from its start; the arc turns through `span`.
double arcParameter(double span, double angle) {
    const int pieces = std::max(1, static_cast<int>(std::ceil(span / (kPi / 2.0) - 1e-9)));
    const double step = span / pieces;
    angle = std::clamp(angle, 0.0, span);
    const int k = std::clamp(static_cast<int>(std::floor(angle / step)), 0, pieces - 1);
    const double local = angle - (k + 0.5) * step;  // from the middle of the piece
    const double s = std::tan(0.5 * local) / std::tan(0.25 * step);
    return (k + 0.5 * (std::clamp(s, -1.0, 1.0) + 1.0)) / pieces;
}

Mat4 frameMatrix(const brep::Frame& f) {
    const Vec3 cols[3] = {f.x, f.y(), f.z};
    Mat4 m;
    for (int c = 0; c < 3; ++c) {
        m.at(0, c) = cols[c].x;
        m.at(1, c) = cols[c].y;
        m.at(2, c) = cols[c].z;
    }
    m.at(0, 3) = f.origin.x;
    m.at(1, 3) = f.origin.y;
    m.at(2, 3) = f.origin.z;
    return m;
}

// The inverse of a turn and a move.
Mat4 rigidInverse(const Mat4& m) {
    Mat4 r;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) r.at(i, j) = m.at(j, i);
    }
    for (int i = 0; i < 3; ++i) {
        r.at(i, 3) = -(r.at(i, 0) * m.at(0, 3) + r.at(i, 1) * m.at(1, 3) + r.at(i, 2) * m.at(2, 3));
    }
    return r;
}

enum class Kind { Plane, Cylinder, Cone, Sphere, Torus, Spline };

// A surface of a file, with the map from points to its own parameters.
struct Carrier {
    Kind kind = Kind::Plane;
    brep::Frame frame;
    double radius = 0.0, minor = 0.0, semiAngle = 0.0;
    Surface spline;
    bool closedU = false, closedV = false;  // splines only
    // Splines that close up at an edge into one point, at v first or last.
    bool poleLow = false, poleHigh = false;
    Vec3 poleLowAt, poleHighAt;

    double periodA() const {
        if (kind == Kind::Spline) return closedU ? spline.lastU() - spline.firstU() : 0.0;
        return kind == Kind::Plane ? 0.0 : kTurn;
    }
    double periodB() const {
        if (kind == Kind::Spline) return closedV ? spline.lastV() - spline.firstV() : 0.0;
        return kind == Kind::Torus ? kTurn : 0.0;
    }

    // Parameters of a point on the surface; `singular` where the angle
    // means nothing (the poles of a sphere, the apex of a cone).
    // How far the points were from the surface, at most: the edges of a
    // file lie on their faces only to within its tolerance.
    mutable double off = 0.0;
    P2 param(const Vec3& p, bool& singular, double size) const {
        singular = false;
        const Vec3 q = p - frame.origin;
        const Vec3 y = frame.y();
        const double x0 = dot(q, frame.x), y0 = dot(q, y), z0 = dot(q, frame.z);
        switch (kind) {
            case Kind::Plane:
                off = std::max(off, std::abs(z0));
                return {x0, y0};
            case Kind::Cylinder:
                off = std::max(off, std::abs(std::hypot(x0, y0) - radius));
                return {std::atan2(y0, x0), z0};
            case Kind::Cone: {
                const double r = radius + z0 * std::tan(semiAngle);
                off = std::max(off, std::abs(std::hypot(x0, y0) - r) * std::cos(semiAngle));
                singular = std::abs(r) < 1e-7 * size;
                return {std::atan2(y0, x0), z0};
            }
            case Kind::Sphere: {
                const double h = std::hypot(x0, y0);
                off = std::max(off, std::abs(std::hypot(h, z0) - radius));
                singular = h < 1e-7 * std::max(radius, size);
                return {std::atan2(y0, x0), std::atan2(z0, h)};
            }
            case Kind::Torus: {
                const double h = std::hypot(x0, y0);
                off = std::max(off, std::abs(std::hypot(h - radius, z0) - minor));
                return {std::atan2(y0, x0), std::atan2(z0, h - radius)};
            }
            case Kind::Spline:
                if (poleLow && (p - poleLowAt).length() < 1e-7 * size) {
                    singular = true;
                    return {spline.firstU(), spline.firstV()};
                }
                if (poleHigh && (p - poleHighAt).length() < 1e-7 * size) {
                    singular = true;
                    return {spline.firstU(), spline.lastV()};
                }
                return onSpline(p, size);
        }
        return {};
    }
    // The parameters of a point on the spline: from those of the point
    // before (the points come along a loop), by Newton steps on the
    // distance; from a search of the whole surface when that does not land.
    mutable bool haveLast = false;
    mutable P2 last;
    P2 onSpline(const Vec3& p, double size) const {
        const double u0 = spline.firstU(), u1 = spline.lastU(), v0 = spline.firstV(), v1 = spline.lastV();
        if (haveLast) {
            double u = last.a, v = last.b;
            bool settled = false;
            for (int k = 0; k < 12 && !settled; ++k) {
                const SurfacePoint s = spline.evaluate(u, v);
                const Vec3 r = s.p - p;
                const double a11 = dot(s.du, s.du), a12 = dot(s.du, s.dv), a22 = dot(s.dv, s.dv);
                const double b1 = -dot(r, s.du), b2 = -dot(r, s.dv);
                const double det = a11 * a22 - a12 * a12;
                if (!(std::abs(det) > 1e-30)) break;
                const double du = (b1 * a22 - b2 * a12) / det, dv = (a11 * b2 - a12 * b1) / det;
                u = std::clamp(u + du, u0, u1);
                v = std::clamp(v + dv, v0, v1);
                settled = std::abs(du) < 1e-12 * (u1 - u0) && std::abs(dv) < 1e-12 * (v1 - v0);
            }
            // Settled near the point: the point is off the surface by as
            // much as the edges of the file are off their faces.
            const double miss = (spline.at(u, v) - p).length();
            if (miss < 1e-6 * size + 1e-9 || (settled && miss < 1e-3 * size)) {
                off = std::max(off, miss);
                last = {u, v};
                return last;
            }
        }
        const std::pair<double, double> uv = spline.closestParameters(p);
        last = {uv.first, uv.second};
        haveLast = true;
        off = std::max(off, (spline.at(uv.first, uv.second) - p).length());
        return last;
    }
    // Where the angle stops meaning anything on the side b runs to (the
    // pole above or below, the apex), if there is one.
    bool pole(bool above, double& b) const {
        if (kind == Kind::Sphere) {
            b = above ? 0.5 * kPi : -0.5 * kPi;
            return true;
        }
        if (kind == Kind::Spline && (above ? poleHigh : poleLow)) {
            b = above ? spline.lastV() : spline.firstV();
            return true;
        }
        if (kind == Kind::Cone && std::abs(std::tan(semiAngle)) > 1e-12) {
            b = -radius / std::tan(semiAngle);
            return true;
        }
        return false;
    }
};

struct Notes {
    std::mutex lock;
    std::vector<std::string> list;
    void add(const std::string& s) {
        std::lock_guard<std::mutex> g(lock);
        if (list.size() < 1000) list.push_back(s);
    }
};

class Reader {
public:
    Reader(const std::map<int, Record>& records, double sag) : records_(records), sag_(sag) {}

    StepImport run() {
        StepImport out;
        findUnits();
        findColours();
        findProducts();
        // The solids to build: each once, wherever it is used.
        std::vector<Use> uses;
        for (const int root : roots_) walk(root, Mat4::identity(), uses, 0);
        std::vector<int> solids;
        std::map<int, int> partOf;
        for (const Use& u : uses) {
            if (partOf.emplace(u.solid, static_cast<int>(solids.size())).second) solids.push_back(u.solid);
        }
        std::vector<Part> parts(solids.size());
        std::vector<int> faceCount(solids.size(), 0), leftOut(solids.size(), 0);
        detail::parallelFor(solids.size(), [&](std::size_t i) {
            try {
                parts[i] = buildSolid(solids[i], faceCount[i], leftOut[i]);
            } catch (const std::exception& e) {
                notes_.add("#" + std::to_string(solids[i]) + ": " + e.what());
            }
        });
        std::vector<char> built(solids.size(), 0);
        for (std::size_t i = 0; i < solids.size(); ++i) {
            built[i] = !parts[i].shell.faces.empty();
            out.faces += faceCount[i];
            out.facesLeftOut += leftOut[i];
            if (parts[i].shell.faces.empty()) {
                ++out.solidsLeftOut;
                continue;
            }
            ++out.solids;
            if (!parts[i].shell.closed()) ++out.openSolids;
        }
        // The parts in the order first met, named after their products.
        std::map<std::string, int> seen;
        std::vector<int> number(solids.size(), -1);
        for (const Use& u : uses) {
            const std::size_t i = static_cast<std::size_t>(partOf[u.solid]);
            if (!built[i]) continue;
            if (number[i] < 0) {
                Part& p = parts[i];
                std::string name = u.name.empty() ? "part" : u.name;
                const int n = ++seen[name];
                if (n > 1) name += " (" + std::to_string(n) + ")";
                p.name = name;
                out.assembly.parts.push_back(std::move(p));
                number[i] = static_cast<int>(out.assembly.parts.size()) - 1;
            }
            Instance inst;
            inst.part = number[i];
            inst.placement = u.placement;
            inst.name = out.assembly.parts[static_cast<std::size_t>(number[i])].name;
            out.assembly.instances.push_back(inst);
        }
        if (!rootName_.empty()) out.assembly.name = rootName_;
        out.notes = notes_.list;
        return out;
    }

private:
    struct Use {
        int solid = 0;
        Mat4 placement;
        std::string name;
    };
    struct Usage {
        int child = 0;
        Mat4 placement;
    };

    // ---- records

    const Record& rec(int id) const {
        const auto f = records_.find(id);
        if (f == records_.end()) brep::detail::fail("#" + std::to_string(id) + " is referenced but not defined");
        return f->second;
    }
    static const Record* part(const Record& r, const char* type) {
        if (r.type == type) return &r;
        for (const Record& p : r.parts) {
            if (p.type == type) return &p;
        }
        return nullptr;
    }
    static const Value* argOf(const Record& r, std::size_t i) { return i < r.args.size() ? &r.args[i] : nullptr; }
    int ref(int id, std::size_t i) const {
        const Value* v = argOf(rec(id), i);
        if (!v || v->kind != Value::Ref) {
            brep::detail::fail("#" + std::to_string(id) + ": parameter " + std::to_string(i + 1) + " must be a reference");
        }
        return v->ref;
    }
    double num(int id, std::size_t i) const {
        const Value* v = argOf(rec(id), i);
        if (!v || v->kind != Value::Number) {
            brep::detail::fail("#" + std::to_string(id) + ": parameter " + std::to_string(i + 1) + " must be a number");
        }
        return v->number;
    }
    bool flag(int id, std::size_t i) const {
        const Value* v = argOf(rec(id), i);
        return !(v && v->kind == Value::Enum && v->text == "F");
    }
    std::vector<int> refs(int id, std::size_t i) const {
        std::vector<int> out;
        const Value* v = argOf(rec(id), i);
        if (v && v->kind == Value::List) {
            for (const Value& x : v->items) {
                if (x.kind == Value::Ref) out.push_back(x.ref);
            }
        }
        return out;
    }
    std::string text(int id, std::size_t i) const {
        const Value* v = argOf(rec(id), i);
        return v && v->kind == Value::String ? v->text : std::string();
    }

    // ---- units: lengths come out in millimetres

    double unitFactor(int id, int depth = 0) const {
        if (depth > 8) return 1.0;
        const Record& r = rec(id);
        if (const Record* si = part(r, "SI_UNIT")) {
            std::string prefix;
            if (!si->args.empty() && si->args[0].kind == Value::Enum) prefix = si->args[0].text;
            if (prefix == "MILLI") return 1.0;
            if (prefix == "CENTI") return 10.0;
            if (prefix == "DECI") return 100.0;
            if (prefix == "MICRO") return 1e-3;
            if (prefix == "KILO") return 1e6;
            return 1000.0;
        }
        if (const Record* conv = part(r, "CONVERSION_BASED_UNIT")) {
            if (conv->args.size() >= 2 && conv->args[1].kind == Value::Ref) {
                const Record& m = rec(conv->args[1].ref);
                double value = 1.0;
                int unit = 0;
                if (!m.args.empty()) {
                    const Value& v = m.args[0];
                    if (v.kind == Value::Number) value = v.number;
                    if (v.kind == Value::Typed && !v.items.empty() && v.items[0].kind == Value::Number) value = v.items[0].number;
                }
                if (m.args.size() >= 2 && m.args[1].kind == Value::Ref) unit = m.args[1].ref;
                return value * (unit ? unitFactor(unit, depth + 1) : 1.0);
            }
        }
        return 1.0;
    }
    void findUnits() {
        for (const auto& [id, r] : records_) {
            const Record* g = part(r, "GLOBAL_UNIT_ASSIGNED_CONTEXT");
            if (!g || g->args.empty() || g->args[0].kind != Value::List) continue;
            for (const Value& u : g->args[0].items) {
                if (u.kind == Value::Ref && part(rec(u.ref), "LENGTH_UNIT")) {
                    contextScale_[id] = unitFactor(u.ref);
                    break;
                }
            }
        }
    }
    double scaleOf(int rep) const {
        const Value* v = argOf(rec(rep), 2);
        if (v && v->kind == Value::Ref) {
            const auto f = contextScale_.find(v->ref);
            if (f != contextScale_.end()) return f->second;
        }
        return contextScale_.empty() ? 1.0 : contextScale_.begin()->second;
    }

    // ---- colours

    bool colourIn(int id, Vec3& c, int depth) const {
        if (depth > 10) return false;
        const Record& r = rec(id);
        if (r.type == "COLOUR_RGB" && r.args.size() >= 4) {
            c = {r.args[1].number, r.args[2].number, r.args[3].number};
            return true;
        }
        if (r.type == "DRAUGHTING_PRE_DEFINED_COLOUR" && !r.args.empty()) {
            static const std::map<std::string, Vec3> named{
                {"red", {1, 0, 0}},     {"green", {0, 1, 0}}, {"blue", {0, 0, 1}},          {"yellow", {1, 1, 0}},
                {"magenta", {1, 0, 1}}, {"cyan", {0, 1, 1}},  {"black", {0.1, 0.1, 0.1}}, {"white", {1, 1, 1}}};
            const auto f = named.find(r.args[0].text);
            if (f == named.end()) return false;
            c = f->second;
            return true;
        }
        // Down through the styles; a curve style says nothing about faces.
        if (r.type == "CURVE_STYLE" || r.type == "POINT_STYLE") return false;
        const std::function<bool(const Value&)> look = [&](const Value& v) {
            if (v.kind == Value::Ref) return colourIn(v.ref, c, depth + 1);
            for (const Value& x : v.items) {
                if (look(x)) return true;
            }
            return false;
        };
        for (const Value& v : r.args) {
            if (look(v)) return true;
        }
        return false;
    }
    void findColours() {
        for (const auto& [id, r] : records_) {
            if (r.type != "STYLED_ITEM" && r.type != "OVER_RIDING_STYLED_ITEM") continue;
            if (r.args.size() < 3 || r.args[2].kind != Value::Ref || r.args[1].kind != Value::List) continue;
            Vec3 c;
            for (const Value& s : r.args[1].items) {
                if (s.kind == Value::Ref && colourIn(s.ref, c, 0)) {
                    colour_[r.args[2].ref] = c;
                    break;
                }
            }
        }
    }

    // ---- products and placements

    std::string productName(int pd) const {
        // PRODUCT_DEFINITION -> PRODUCT_DEFINITION_FORMATION -> PRODUCT
        try {
            const int product = ref(ref(pd, 2), 2);
            std::string name = text(product, 1);
            if (name.empty()) name = text(product, 0);
            return name;
        } catch (const std::exception&) {
            return {};
        }
    }
    void findProducts() {
        std::map<int, std::vector<int>> linked;  // representations in the same coordinates
        std::map<int, int> pdsOwner;              // PRODUCT_DEFINITION_SHAPE -> what it defines
        for (const auto& [id, r] : records_) {
            if (r.type == "PRODUCT_DEFINITION_SHAPE" && r.args.size() >= 3 && r.args[2].kind == Value::Ref) {
                pdsOwner[id] = r.args[2].ref;
            }
        }
        for (const auto& [id, r] : records_) {
            if (r.type == "SHAPE_DEFINITION_REPRESENTATION" && r.args.size() >= 2 && r.args[0].kind == Value::Ref &&
                r.args[1].kind == Value::Ref) {
                const auto f = pdsOwner.find(r.args[0].ref);
                if (f != pdsOwner.end()) shapesOf_[f->second].push_back(r.args[1].ref);
            }
            if (r.type == "SHAPE_REPRESENTATION_RELATIONSHIP" && r.args.size() >= 4 && r.args[2].kind == Value::Ref &&
                r.args[3].kind == Value::Ref) {
                linked[r.args[2].ref].push_back(r.args[3].ref);
                linked[r.args[3].ref].push_back(r.args[2].ref);
            }
        }
        for (auto& [pd, reps] : shapesOf_) {
            std::set<int> all(reps.begin(), reps.end());
            std::vector<int> todo(reps.begin(), reps.end());
            while (!todo.empty()) {
                const int r = todo.back();
                todo.pop_back();
                const auto f = linked.find(r);
                if (f == linked.end()) continue;
                for (const int o : f->second) {
                    if (all.insert(o).second) todo.push_back(o);
                }
            }
            reps.assign(all.begin(), all.end());
        }
        // The tree: NEXT_ASSEMBLY_USAGE_OCCURRENCE, placed by the
        // CONTEXT_DEPENDENT_SHAPE_REPRESENTATION that names it.
        std::map<int, Mat4> placementOf;
        for (const auto& [id, r] : records_) {
            if (r.type != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" || r.args.size() < 2) continue;
            if (r.args[0].kind != Value::Ref || r.args[1].kind != Value::Ref) continue;
            const auto owner = pdsOwner.find(r.args[1].ref);
            if (owner == pdsOwner.end()) continue;
            const Record& rel = rec(r.args[0].ref);
            const Record* rr = part(rel, "REPRESENTATION_RELATIONSHIP");
            const Record* rt = part(rel, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
            if (!rr || !rt || rr->args.size() < 4 || rt->args.empty() || rt->args[0].kind != Value::Ref) continue;
            const int rep1 = rr->args[2].ref, rep2 = rr->args[3].ref;
            const int t = rt->args[0].ref;
            if (rec(t).type != "ITEM_DEFINED_TRANSFORMATION") {
                notes_.add("#" + std::to_string(t) + ": placements of type " + rec(t).type + " are not read");
                continue;
            }
            const int usage = owner->second;
            if (rec(usage).type != "NEXT_ASSEMBLY_USAGE_OCCURRENCE") continue;
            const int child = ref(usage, 4);
            const Mat4 f1 = frameMatrix(axis(ref(t, 2), scaleOf(rep1)));
            const Mat4 f2 = frameMatrix(axis(ref(t, 3), scaleOf(rep2)));
            // Which of the two representations is the part put in.
            bool firstIsChild = true;
            const auto childReps = shapesOf_.find(child);
            if (childReps != shapesOf_.end()) {
                const auto& v = childReps->second;
                const bool has1 = std::find(v.begin(), v.end(), rep1) != v.end();
                const bool has2 = std::find(v.begin(), v.end(), rep2) != v.end();
                if (has2 && !has1) firstIsChild = false;
            }
            placementOf[usage] = firstIsChild ? f2 * rigidInverse(f1) : f1 * rigidInverse(f2);
        }
        std::set<int> children;
        for (const auto& [id, r] : records_) {
            if (r.type != "NEXT_ASSEMBLY_USAGE_OCCURRENCE" || r.args.size() < 5) continue;
            if (r.args[3].kind != Value::Ref || r.args[4].kind != Value::Ref) continue;
            const int parent = r.args[3].ref, child = r.args[4].ref;
            const auto f = placementOf.find(id);
            if (f == placementOf.end()) notes_.add("#" + std::to_string(id) + ": a part put in without a placement");
            usages_[parent].push_back({child, f == placementOf.end() ? Mat4::identity() : f->second});
            children.insert(child);
        }
        for (const auto& [id, r] : records_) {
            if (r.type == "PRODUCT_DEFINITION" && !children.count(id)) roots_.push_back(id);
        }
        if (roots_.size() == 1) rootName_ = productName(roots_.front());
    }

    void walk(int pd, const Mat4& at, std::vector<Use>& uses, int depth) {
        if (depth > 64) return;
        const std::string name = productName(pd);
        const auto shapes = shapesOf_.find(pd);
        if (shapes != shapesOf_.end()) {
            for (const int rep : shapes->second) solidsOf(rep, at, name, uses, 0);
        }
        const auto f = usages_.find(pd);
        if (f == usages_.end()) return;
        for (const Usage& u : f->second) walk(u.child, at * u.placement, uses, depth + 1);
    }
    // The solids among the items of a representation, and in those it maps in.
    void solidsOf(int rep, const Mat4& at, const std::string& name, std::vector<Use>& uses, int depth) {
        if (depth > 16) return;
        for (const int item : refs(rep, 1)) {
            const Record& r = rec(item);
            if (r.type == "MANIFOLD_SOLID_BREP" || r.type == "BREP_WITH_VOIDS" || r.type == "SHELL_BASED_SURFACE_MODEL") {
                if (!repOfSolid_.count(item)) repOfSolid_[item] = rep;
                uses.push_back({item, at, name});
            } else if (r.type == "MAPPED_ITEM") {
                const int source = ref(item, 1);
                const int mapped = ref(source, 1);
                const Mat4 from = frameMatrix(axis(ref(source, 0), scaleOf(mapped)));
                const Mat4 to = frameMatrix(axis(ref(item, 2), scaleOf(rep)));
                solidsOf(mapped, at * to * rigidInverse(from), name, uses, depth + 1);
            } else if (r.type == "FACETED_BREP") {
                notes_.add("#" + std::to_string(item) + ": faceted solids are not read");
            }
        }
    }

    // ---- geometry

    Vec3 coords(int id, double scale) const {
        const Value* v = argOf(rec(id), 1);
        Vec3 p;
        if (v && v->kind == Value::List) {
            double* out[3] = {&p.x, &p.y, &p.z};
            for (std::size_t i = 0; i < 3 && i < v->items.size(); ++i) *out[i] = v->items[i].number * scale;
        }
        return p;
    }
    Vec3 direction(int id) const {
        const Vec3 d = coords(id, 1.0);
        return d.length() > 0.0 ? d.normalized() : Vec3{0, 0, 1};
    }
    brep::Frame axis(int id, double scale) const {
        brep::Frame f;
        f.origin = coords(ref(id, 1), scale);
        const Value* z = argOf(rec(id), 2);
        const Value* x = argOf(rec(id), 3);
        if (z && z->kind == Value::Ref) f.z = direction(z->ref);
        Vec3 xd{1, 0, 0};
        if (x && x->kind == Value::Ref) xd = direction(x->ref);
        xd = xd - f.z * dot(xd, f.z);
        if (xd.length() < 1e-9) {
            xd = std::abs(f.z.x) < 0.9 ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
            xd = xd - f.z * dot(xd, f.z);
        }
        f.x = xd.normalized();
        return f;
    }

    struct SolidContext {
        double scale = 1.0;
        double size = 1.0;
        double sag = 0.01;  // for this solid: finer where its features are small
        double tolerance = 1e-3;  // what the faces are sewn with
        double off = 0.0;         // how far the edges are from the faces they bound, at most
        double shortest = 1e300;  // the shortest edge between two corners
        std::unordered_map<int, std::vector<Vec3>> edges;
    };

    // Points along an edge, from its start to its end, the chords within
    // the sag of the curve: the same points for both faces it bounds.
    const std::vector<Vec3>& edgePoints(SolidContext& c, int id) {
        const auto f = c.edges.find(id);
        if (f != c.edges.end()) return f->second;
        const Vec3 from = coords(ref(ref(id, 1), 1), c.scale), to = coords(ref(ref(id, 2), 1), c.scale);
        std::vector<Vec3> pts = curvePoints(c, ref(id, 3), from, to, flag(id, 4), 0);
        if (pts.size() < 2) pts = {from, to};
        pts.front() = from;
        pts.back() = to;
        return c.edges.emplace(id, std::move(pts)).first->second;
    }

    std::vector<Vec3> curvePoints(SolidContext& c, int curve, const Vec3& from, const Vec3& to, bool same, int depth) {
        if (depth > 8) return {from, to};
        const Record& r = rec(curve);
        const std::string& type = r.type;
        const bool closedEdge = (from - to).length() < 1e-9 * c.size;
        if (type == "SURFACE_CURVE" || type == "SEAM_CURVE" || type == "INTERSECTION_CURVE" || type == "TRIMMED_CURVE") {
            return curvePoints(c, ref(curve, 1), from, to, same, depth + 1);
        }
        if (type == "LINE") return {from, to};
        if (type == "POLYLINE") {
            std::vector<Vec3> pts;
            for (const int p : refs(curve, 1)) pts.push_back(coords(p, c.scale));
            if (!same) std::reverse(pts.begin(), pts.end());
            return pts;
        }
        if (type == "CIRCLE" || type == "ELLIPSE") {
            const brep::Frame f = axis(ref(curve, 1), c.scale);
            const double ra = num(curve, 2) * c.scale;
            const double rb = type == "ELLIPSE" ? num(curve, 3) * c.scale : ra;
            const Vec3 y = f.y();
            const auto angle = [&](const Vec3& p) {
                const Vec3 q = p - f.origin;
                return std::atan2(dot(q, y) / rb, dot(q, f.x) / ra);
            };
            const double t0 = angle(from);
            const double t1 = closedEdge ? t0 : angle(to);
            double span = same ? t1 - t0 : t0 - t1;
            while (span <= 1e-12) span += kTurn;
            if (closedEdge) span = kTurn;
            if (!same) span = -span;
            const double radius = std::max(ra, rb);
            const double step = radius > c.sag ? 2.0 * std::acos(std::max(-1.0, 1.0 - c.sag / radius)) : kPi / 2.0;
            const int n = std::clamp(static_cast<int>(std::ceil(std::abs(span) / std::max(step, 1e-6))), 2, 720);
            std::vector<Vec3> pts;
            for (int i = 0; i <= n; ++i) {
                const double t = t0 + span * i / n;
                pts.push_back(f.origin + f.x * (ra * std::cos(t)) + y * (rb * std::sin(t)));
            }
            return pts;
        }
        if (brep::detail::isSplineCurve(r)) {
            Curve k = brep::detail::splineCurve(records_, curve);
            if (c.scale != 1.0) k = k.transformed(Mat4::scaling({c.scale, c.scale, c.scale}));
            if (!same) k = k.reversed();
            double t0 = k.closestParameter(from), t1 = k.closestParameter(to);
            const bool closedCurve = k.closed();
            if (closedEdge && closedCurve) {
                t0 = k.first();
                t1 = k.last();
            } else if (closedCurve) {
                if ((k.at(k.first()) - from).length() < 1e-7 * c.size && t0 > t1) t0 = k.first();
                if ((k.at(k.last()) - to).length() < 1e-7 * c.size && t1 < t0) t1 = k.last();
            }
            std::vector<Vec3> pts;
            // Ends this close to the ends of the curve are its ends (the
            // kernel splits only further in).
            const double close = 1e-9 * std::max(1.0, k.last() - k.first());
            const auto run = [&](double a, double b) {
                if (!(b > a + close)) return;
                Curve piece = k;
                if (b < k.last() - close) piece = piece.split(b).first;
                if (a > piece.first() + close) piece = piece.split(a).second;
                std::vector<Vec3> more = polyline(piece, c.sag);
                if (!pts.empty() && !more.empty()) more.erase(more.begin());
                pts.insert(pts.end(), more.begin(), more.end());
            };
            if (t1 > t0) {
                run(t0, t1);
            } else if (closedCurve) {
                run(t0, k.last());
                run(k.first(), t1);
            } else {
                notes_.add("#" + std::to_string(curve) + ": an edge runs against its curve");
                return {from, to};
            }
            return pts;
        }
        notes_.add("#" + std::to_string(curve) + ": curves of type " + type + " are taken as straight");
        return {from, to};
    }

    bool carrier(int id, double scale, Carrier& s) {
        const Record& r = rec(id);
        if (brep::detail::isSplineSurface(r)) {
            s.kind = Kind::Spline;
            s.spline = brep::detail::splineSurface(records_, id);
            if (scale != 1.0) s.spline = s.spline.transformed(Mat4::scaling({scale, scale, scale}));
            const Surface& q = s.spline;
            double size = 0.0;
            for (const Vec3& p : q.points) size = std::max(size, (p - q.points.front()).length());
            const double tol = 1e-9 * size + 1e-12;
            s.closedU = s.closedV = true;
            for (int j = 0; j < q.countV; ++j) {
                if ((q.point(0, j) - q.point(q.countU - 1, j)).length() > tol) s.closedU = false;
            }
            for (int i = 0; i < q.countU; ++i) {
                if ((q.point(i, 0) - q.point(i, q.countV - 1)).length() > tol) s.closedV = false;
            }
            if (s.closedU && !s.closedV) {
                s.poleLow = s.poleHigh = true;
                s.poleLowAt = q.point(0, 0);
                s.poleHighAt = q.point(0, q.countV - 1);
                for (int i = 0; i < q.countU; ++i) {
                    if ((q.point(i, 0) - s.poleLowAt).length() > tol) s.poleLow = false;
                    if ((q.point(i, q.countV - 1) - s.poleHighAt).length() > tol) s.poleHigh = false;
                }
            }
            return true;
        }
        if (r.type == "PLANE") {
            s.kind = Kind::Plane;
        } else if (r.type == "CYLINDRICAL_SURFACE") {
            s.kind = Kind::Cylinder;
            s.radius = num(id, 2) * scale;
        } else if (r.type == "CONICAL_SURFACE") {
            s.kind = Kind::Cone;
            s.radius = num(id, 2) * scale;
            s.semiAngle = num(id, 3);
        } else if (r.type == "SPHERICAL_SURFACE") {
            s.kind = Kind::Sphere;
            s.radius = num(id, 2) * scale;
        } else if (r.type == "TOROIDAL_SURFACE" || r.type == "DEGENERATE_TOROIDAL_SURFACE") {
            s.kind = Kind::Torus;
            s.radius = num(id, 2) * scale;
            s.minor = num(id, 3) * scale;
        } else {
            notes_.add("#" + std::to_string(id) + ": surfaces of type " + r.type + " are not read");
            return false;
        }
        s.frame = axis(ref(id, 1), scale);
        return true;
    }

    // One face as trimmed patches (more than one only for a face of two
    // separate bands round a surface).
    bool buildFace(SolidContext& c, int face, std::vector<TrimmedSurface>& out) {
        Carrier s;
        if (!carrier(ref(face, 2), c.scale, s)) return false;
        const bool faceSame = flag(face, 3);
        // The loops as points, turned so that the face lies on their left
        // in the parameters of the surface.
        // A seam edge (one the loop goes along twice, there and back) lies
        // on both sides of the seam: which side each time is told by the
        // way it runs, so each run is marked.
        struct Points {
            std::vector<Vec3> p;
            std::vector<int> run;  // the run along a seam edge a point is on, or -1
        };
        std::vector<Points> loops;
        int runs = 0;
        for (const int bound : refs(face, 1)) {
            const int loop = ref(bound, 1);
            const std::string& type = rec(loop).type;
            if (type == "VERTEX_LOOP") continue;
            Points l;
            if (type == "POLY_LOOP") {
                for (const int p : refs(loop, 1)) {
                    l.p.push_back(coords(p, c.scale));
                    l.run.push_back(-1);
                }
            } else {
                std::map<int, int> uses;
                for (const int oe : refs(loop, 1)) ++uses[ref(oe, 3)];
                for (const int oe : refs(loop, 1)) {
                    const int e = ref(oe, 3);
                    std::vector<Vec3> pts = edgePoints(c, e);
                    if (!flag(oe, 4)) std::reverse(pts.begin(), pts.end());
                    const int run = uses[e] >= 2 && s.periodA() > 0.0 ? runs++ : -1;
                    if (!l.p.empty() && (l.p.back() - pts.front()).length() < 1e-9 * c.size) {
                        pts.erase(pts.begin());
                        if (run >= 0) l.run.back() = run;
                    }
                    l.p.insert(l.p.end(), pts.begin(), pts.end());
                    l.run.insert(l.run.end(), pts.size(), run);
                }
            }
            if (l.p.size() > 1 && (l.p.back() - l.p.front()).length() < 1e-9 * c.size) {
                if (l.run.front() < 0) l.run.front() = l.run.back();
                l.p.pop_back();
                l.run.pop_back();
            }
            if (l.p.size() < 2) continue;
            if (flag(bound, 2) != faceSame) {
                std::reverse(l.p.begin(), l.p.end());
                std::reverse(l.run.begin(), l.run.end());
            }
            loops.push_back(std::move(l));
        }
        if (loops.empty()) return false;
        // Straight stretches on a spline surface are not straight in its
        // parameters: more points along them.
        if (s.kind == Kind::Spline) {
            for (Points& lp : loops) {
                std::vector<Vec3>& l = lp.p;
                // From the stretch alone, so that the face on the other side
                // of it takes the same points.
                const double longest = std::max(c.size / 128.0, 1e-9);
                std::vector<Vec3> fine;
                std::vector<int> fineRun;
                for (std::size_t i = 0; i < l.size(); ++i) {
                    const Vec3& p = l[i];
                    const Vec3& q = l[(i + 1) % l.size()];
                    const int along = lp.run[(i + 1) % l.size()];  // the run the stretch belongs to
                    const int n = std::clamp(static_cast<int>(std::ceil((q - p).length() / longest)), 1, 32);
                    for (int k = 0; k < n; ++k) {
                        fine.push_back(p + (q - p) * (static_cast<double>(k) / n));
                        fineRun.push_back(k == 0 ? lp.run[i] : along);
                    }
                }
                l = std::move(fine);
                lp.run = std::move(fineRun);
            }
        }

        const double periodA = s.periodA();
        const double periodB = s.periodB();
        const auto nearest = [](double v, double to, double period) {
            return period > 0.0 ? v + period * std::round((to - v) / period) : v;
        };

        // Into the parameters, unwound; how many times each goes round.
        struct Ring {
            std::vector<P2> p;
            int windA = 0, windB = 0;
        };
        std::vector<Ring> rings;
        for (const Points& lp : loops) {
            const std::vector<Vec3>& l = lp.p;
            const std::size_t n = l.size();
            std::vector<P2> raw(n);
            std::vector<char> singular(n, 0);
            for (std::size_t i = 0; i < n; ++i) {
                bool sg = false;
                raw[i] = s.param(l[i], sg, c.size);
                singular[i] = sg;
            }
            // A run along a seam that keeps its angle is the seam itself;
            // others (round the other way on a torus) are left to themselves.
            std::vector<int> run = lp.run;
            {
                std::map<int, double> angle;
                std::set<int> notSeam;
                for (std::size_t i = 0; i < n; ++i) {
                    if (run[i] < 0 || singular[i]) continue;
                    const auto found = angle.find(run[i]);
                    if (found == angle.end()) {
                        angle[run[i]] = raw[i].a;
                    } else {
                        const double d = std::remainder(raw[i].a - found->second, periodA);
                        if (std::abs(d) > 1e-6) notSeam.insert(run[i]);
                    }
                }
                for (int& r : run) {
                    if (r >= 0 && notSeam.count(r)) r = -1;
                }
            }
            // Start off the seam, so that no run is cut in two.
            std::size_t first = n;
            for (std::size_t i = 0; i < n && first == n; ++i) {
                if (!singular[i] && run[i] < 0) first = i;
            }
            for (std::size_t i = 0; i < n && first == n; ++i) {
                if (!singular[i] && run[i] != run[(i + n - 1) % n]) first = i;
            }
            for (std::size_t i = 0; i < n && first == n; ++i) {
                if (!singular[i]) first = i;
            }
            if (first == n) continue;
            // Which side of the seam each run lies on: going up it (the face
            // on the left, at smaller angles) the far side, down it the near.
            std::map<int, double> rise;  // how far b goes along each run
            {
                std::map<int, double> lastB;
                for (std::size_t k = 0; k < n; ++k) {
                    const std::size_t i = (first + k) % n;
                    if (run[i] < 0 || singular[i]) continue;
                    const auto found = lastB.find(run[i]);
                    if (found == lastB.end()) {
                        lastB[run[i]] = raw[i].b;
                        rise[run[i]] = 0.0;
                    } else {
                        const double b = nearest(raw[i].b, found->second, periodB);
                        rise[run[i]] += b - found->second;
                        found->second = b;
                    }
                }
            }
            bool haveBase = false;
            double base = 0.0;  // the near side of the seam
            P2 prev = raw[first];
            std::vector<std::pair<P2, bool>> seq;
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t i = (first + k) % n;
                P2 q = raw[i];
                q.b = nearest(q.b, prev.b, periodB);
                if (!singular[i]) {
                    q.a = nearest(q.a, prev.a, periodA);
                    if (run[i] >= 0 && periodA > 0.0) {
                        const bool far = rise[run[i]] > 0.0;
                        if (!haveBase) {
                            base = far ? q.a - periodA : q.a;
                            haveBase = true;
                        }
                        q.a = nearest(q.a, far ? base + periodA : base, periodA);
                    }
                    prev = q;
                }
                seq.push_back({q, singular[i] != 0});
            }
            Ring ring;
            const P2 start = seq.front().first;
            // Back to the start through a pole, the angle may be anything:
            // no turn round the seam is made there.
            const bool closesThroughPole = seq.back().second;
            ring.windA = periodA > 0.0 && !closesThroughPole
                             ? static_cast<int>(std::lround((nearest(raw[first].a, prev.a, periodA) - start.a) / periodA))
                             : 0;
            ring.windB = periodB > 0.0 ? static_cast<int>(std::lround((nearest(raw[first].b, prev.b, periodB) - start.b) / periodB)) : 0;
            // Through a pole: along it, from the angle before to the angle after.
            for (std::size_t k = 0; k < seq.size(); ++k) {
                if (!seq[k].second) {
                    ring.p.push_back(seq[k].first);
                    continue;
                }
                const double before = ring.p.empty() ? start.a : ring.p.back().a;
                double after = start.a + ring.windA * periodA;
                for (std::size_t m = k + 1; m < seq.size(); ++m) {
                    if (!seq[m].second) {
                        after = seq[m].first.a;
                        break;
                    }
                }
                ring.p.push_back({before, seq[k].first.b});
                ring.p.push_back({after, seq[k].first.b});
            }
            rings.push_back(std::move(ring));
        }
        if (rings.empty()) return false;
        for (const Ring& r : rings) {
            if (r.windB != 0) {
                notes_.add("#" + std::to_string(face) + ": a face round a torus the short way is not read");
                return false;
            }
        }
        std::vector<const Ring*> round, plain;
        for (const Ring& r : rings) (r.windA != 0 ? round : plain).push_back(&r);

        std::vector<std::vector<P2>> outers, holes;
        if (!round.empty()) {
            // The seam goes where no loop that stays on one side is.
            std::vector<std::pair<double, double>> covered;
            for (const Ring* r : plain) {
                double lo = 1e300, hi = -1e300;
                for (const P2& p : r->p) {
                    lo = std::min(lo, p.a);
                    hi = std::max(hi, p.a);
                }
                const double shift = periodA * std::floor(lo / periodA);
                covered.push_back({lo - shift, hi - shift});
            }
            double a0 = round.front()->p.front().a;
            if (s.kind == Kind::Spline) {
                // The spline's own parameters: the seam where they start.
                a0 = s.spline.firstU();
            } else if (!covered.empty()) {
                std::sort(covered.begin(), covered.end());
                double best = -1.0, end = covered.front().second;
                for (std::size_t i = 1; i < covered.size(); ++i) {
                    if (covered[i].first > end && covered[i].first - end > best) {
                        best = covered[i].first - end;
                        a0 = 0.5 * (end + covered[i].first);
                    }
                    end = std::max(end, covered[i].second);
                }
                const double wrap = covered.front().first + periodA - end;
                if (wrap > best) a0 = end + 0.5 * wrap;
            }
            // Each loop that goes round, cut where it crosses the seam: a
            // line from a0 to a0 + a turn.
            struct Band {
                std::vector<P2> p;
                bool up;  // the face lies above it
                double level;
            };
            std::vector<Band> bands;
            for (const Ring* r : round) {
                const std::vector<P2>& q = r->p;
                const int w = r->windA;
                const std::size_t n = q.size();
                std::vector<P2> ext(q);
                for (std::size_t i = 0; i <= n; ++i) {
                    P2 p = q[i % n];
                    p.a += w * periodA;
                    ext.push_back(p);
                }
                std::size_t cut = n;
                double target = 0.0;
                for (std::size_t i = 0; i < n && cut == n; ++i) {
                    const P2& u = ext[i];
                    const P2& v = ext[i + 1];
                    const double lo = std::min(u.a, v.a), hi = std::max(u.a, v.a);
                    if (!(hi > lo)) continue;
                    const double t = a0 + std::ceil((lo - a0) / periodA) * periodA;
                    if (t >= lo && t <= hi) {
                        cut = i;
                        target = t;
                    }
                }
                if (cut == n) return false;
                const P2& u = ext[cut];
                const P2& v = ext[cut + 1];
                const P2 c0{target, u.b + (v.b - u.b) * (target - u.a) / (v.a - u.a)};
                std::vector<P2> path{c0};
                for (std::size_t i = cut + 1; i <= cut + n; ++i) path.push_back(ext[i]);
                path.push_back({c0.a + w * periodA, c0.b});
                for (P2& p : path) p.a -= target - a0;
                if (w < 0) {
                    for (P2& p : path) p.a += periodA;
                    std::reverse(path.begin(), path.end());
                }
                double level = 0.0;
                for (const P2& p : path) level += p.b;
                bands.push_back({path, w > 0, level / static_cast<double>(path.size())});
            }
            std::sort(bands.begin(), bands.end(), [](const Band& x, const Band& y) { return x.level < y.level; });
            std::vector<char> used(bands.size(), 0);
            for (std::size_t i = 0; i < bands.size(); ++i) {
                if (used[i] || !bands[i].up) continue;
                // The face lies above: up to the next band it lies below.
                std::size_t j = i + 1;
                while (j < bands.size() && (used[j] || bands[j].up)) ++j;
                std::vector<P2> ring = bands[i].p;
                used[i] = 1;
                if (j < bands.size()) {
                    used[j] = 1;
                    ring.insert(ring.end(), bands[j].p.rbegin(), bands[j].p.rend());
                } else {
                    double b = 0.0;
                    if (!s.pole(true, b)) return false;
                    ring.push_back({a0 + periodA, b});
                    ring.push_back({a0, b});
                }
                outers.push_back(std::move(ring));
            }
            for (std::size_t i = 0; i < bands.size(); ++i) {
                if (used[i]) continue;
                double b = 0.0;
                if (!s.pole(false, b)) return false;
                std::vector<P2> ring{{a0, b}, {a0 + periodA, b}};
                ring.insert(ring.end(), bands[i].p.rbegin(), bands[i].p.rend());
                outers.push_back(std::move(ring));
            }
            for (const Ring* r : plain) {
                std::vector<P2> q = r->p;
                double lo = 1e300;
                for (const P2& p : q) lo = std::min(lo, p.a);
                const double shift = periodA * std::floor((lo - a0) / periodA);
                for (P2& p : q) p.a -= shift;
                (area2(q) > 0.0 ? outers : holes).push_back(std::move(q));
            }
        } else {
            // All in one window, round the biggest loop.
            std::size_t big = 0;
            for (std::size_t i = 1; i < plain.size(); ++i) {
                if (std::abs(area2(plain[i]->p)) > std::abs(area2(plain[big]->p))) big = i;
            }
            const auto centre = [](const std::vector<P2>& q) {
                double lo = 1e300, hi = -1e300, blo = 1e300, bhi = -1e300;
                for (const P2& p : q) {
                    lo = std::min(lo, p.a);
                    hi = std::max(hi, p.a);
                    blo = std::min(blo, p.b);
                    bhi = std::max(bhi, p.b);
                }
                return P2{0.5 * (lo + hi), 0.5 * (blo + bhi)};
            };
            P2 c0 = centre(plain[big]->p);
            if (s.kind == Kind::Spline) {
                // Within the spline's own parameters.
                c0 = {0.5 * (s.spline.firstU() + s.spline.lastU()), 0.5 * (s.spline.firstV() + s.spline.lastV())};
            }
            for (const Ring* r : plain) {
                std::vector<P2> q = r->p;
                const P2 cq = centre(q);
                const double sa = periodA > 0.0 ? periodA * std::round((cq.a - c0.a) / periodA) : 0.0;
                const double sb = periodB > 0.0 ? periodB * std::round((cq.b - c0.b) / periodB) : 0.0;
                for (P2& p : q) {
                    p.a -= sa;
                    p.b -= sb;
                }
                (area2(q) > 0.0 ? outers : holes).push_back(std::move(q));
            }
            if (outers.empty()) {
                // Turned the wrong way in the file: the biggest is outside.
                std::size_t k = 0;
                for (std::size_t i = 1; i < holes.size(); ++i) {
                    if (std::abs(area2(holes[i])) > std::abs(area2(holes[k]))) k = i;
                }
                outers.push_back(holes[k]);
                holes.erase(holes.begin() + static_cast<std::ptrdiff_t>(k));
            }
        }
        if (outers.empty()) return false;

        // The patch over the range the loops cover.
        double amin = 1e300, amax = -1e300, bmin = 1e300, bmax = -1e300;
        for (const auto* group : {&outers, &holes}) {
            for (const std::vector<P2>& q : *group) {
                for (const P2& p : q) {
                    amin = std::min(amin, p.a);
                    amax = std::max(amax, p.a);
                    bmin = std::min(bmin, p.b);
                    bmax = std::max(bmax, p.b);
                }
            }
        }
        Surface surface;
        std::function<std::pair<double, double>(const P2&)> toUv;
        if (s.kind == Kind::Spline) {
            surface = s.spline;
            const double u0 = surface.firstU(), u1 = surface.lastU(), v0 = surface.firstV(), v1 = surface.lastV();
            toUv = [=](const P2& p) { return std::make_pair(std::clamp(p.a, u0, u1), std::clamp(p.b, v0, v1)); };
        } else {
            if (periodA > 0.0 && amax - amin > periodA) amax = amin + periodA;
            if (s.kind == Kind::Sphere) {
                bmin = std::max(bmin, -0.5 * kPi);
                bmax = std::min(bmax, 0.5 * kPi);
            }
            if (periodB > 0.0 && bmax - bmin > periodB) bmax = bmin + periodB;
            if (!(amax - amin > 1e-9)) amax = amin + 1e-9;
            if (!(bmax - bmin > 1e-9)) bmax = bmin + 1e-9;
            brep::Surface b;
            b.frame = s.frame;
            b.radius = s.radius;
            b.minorRadius = s.minor;
            b.semiAngle = s.semiAngle;
            switch (s.kind) {
                case Kind::Plane: b.type = brep::SurfaceType::Plane; break;
                case Kind::Cylinder: b.type = brep::SurfaceType::Cylinder; break;
                case Kind::Cone: b.type = brep::SurfaceType::Cone; break;
                case Kind::Sphere: b.type = brep::SurfaceType::Sphere; break;
                case Kind::Torus: b.type = brep::SurfaceType::Torus; break;
                case Kind::Spline: break;
            }
            surface = fromSurface(b, amin, amax, bmin, bmax);
            const double sa = amax - amin, sb = bmax - bmin;
            const Kind kind = s.kind;
            toUv = [=](const P2& p) {
                const double u = kind == Kind::Plane ? (p.a - amin) / sa : arcParameter(sa, p.a - amin);
                const double v = kind == Kind::Sphere || kind == Kind::Torus ? arcParameter(sb, p.b - bmin) : (p.b - bmin) / sb;
                return std::make_pair(std::clamp(u, 0.0, 1.0), std::clamp(v, 0.0, 1.0));
            };
        }
        const auto convert = [&](const std::vector<P2>& q) {
            UvPath path;
            for (const P2& p : q) {
                const std::pair<double, double> uv = toUv(p);
                if (path.empty() || std::abs(path.back().first - uv.first) + std::abs(path.back().second - uv.second) > 1e-13) {
                    path.push_back(uv);
                }
            }
            if (path.size() > 1 &&
                std::abs(path.back().first - path.front().first) + std::abs(path.back().second - path.front().second) < 1e-13) {
                path.pop_back();
            }
            return path;
        };
        // Each hole goes with the outer loop around it.
        std::vector<TrimmedSurface> pieces;
        std::vector<std::size_t> from;
        for (std::size_t k = 0; k < outers.size(); ++k) {
            TrimmedSurface t;
            t.surface = surface;
            t.outer = convert(outers[k]);
            if (t.outer.size() < 3) continue;
            pieces.push_back(std::move(t));
            from.push_back(k);
        }
        if (pieces.empty()) return false;
        for (const std::vector<P2>& h : holes) {
            std::size_t owner = 0;
            for (std::size_t k = 0; k < pieces.size(); ++k) {
                if (insideRing(outers[from[k]], h.front())) {
                    owner = k;
                    break;
                }
            }
            UvPath p = convert(h);
            if (p.size() >= 3) pieces[owner].holes.push_back(std::move(p));
        }

        for (TrimmedSurface& t : pieces) out.push_back(std::move(t));
        c.off = std::max(c.off, s.off);
        return true;
    }

    Part buildSolid(int solid, int& faces, int& leftOut) {
        SolidContext c;
        const auto repIt = repOfSolid_.find(solid);
        c.scale = repIt == repOfSolid_.end() ? 1.0 : scaleOf(repIt->second);
        // The shells: the outer one and any cavities.
        std::vector<int> shells;
        const Record& r = rec(solid);
        if (r.type == "MANIFOLD_SOLID_BREP") {
            shells.push_back(ref(solid, 1));
        } else if (r.type == "BREP_WITH_VOIDS") {
            shells.push_back(ref(solid, 1));
            for (const int v : refs(solid, 2)) shells.push_back(v);
        } else if (r.type == "SHELL_BASED_SURFACE_MODEL") {
            shells = refs(solid, 1);
        }
        std::vector<int> faceIds;
        for (int sh : shells) {
            if (rec(sh).type == "ORIENTED_CLOSED_SHELL" || rec(sh).type == "ORIENTED_OPEN_SHELL") sh = ref(sh, 2);
            for (const int f : refs(sh, 1)) faceIds.push_back(f);
        }
        // The size, for what counts as one point.
        // And the smallest features: the points along the edges must lie
        // well apart, compared with the tolerance the faces are sewn with.
        Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        double shortest = 1e300, tightest = 1e300;
        for (const int f : faceIds) {
            for (const int bound : refs(f, 1)) {
                const int loop = ref(bound, 1);
                if (rec(loop).type != "EDGE_LOOP") continue;
                for (const int oe : refs(loop, 1)) {
                    const int e = ref(oe, 3);
                    Vec3 ends[2];
                    for (const std::size_t k : {std::size_t{1}, std::size_t{2}}) {
                        const Vec3 p = coords(ref(ref(e, k), 1), c.scale);
                        ends[k - 1] = p;
                        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                    }
                    const double length = (ends[1] - ends[0]).length();
                    if (length > 0.0) shortest = std::min(shortest, length);
                    const int curve = ref(e, 3);
                    if (rec(curve).type == "CIRCLE") tightest = std::min(tightest, num(curve, 2) * c.scale);
                }
            }
        }
        c.size = hi.x >= lo.x ? std::max((hi - lo).length(), 1e-6) : 1.0;
        c.shortest = shortest;
        c.sag = std::max(std::min({sag_, tightest / 50.0, shortest / 20.0}), 1e-6 * c.size);
        c.tolerance = std::max(1e-7 * c.size, 2.5 * c.sag);
        std::vector<TrimmedSurface> pieces;
        std::map<std::string, std::pair<int, Vec3>> votes;
        for (const int f : faceIds) {
            ++faces;
            bool ok = false;
            try {
                ok = buildFace(c, f, pieces);
            } catch (const std::exception& e) {
                notes_.add("#" + std::to_string(f) + ": " + e.what());
            }
            if (!ok) ++leftOut;
            const auto col = colour_.find(f);
            if (col != colour_.end()) {
                char key[64];
                std::snprintf(key, sizeof key, "%.3f %.3f %.3f", col->second.x, col->second.y, col->second.z);
                auto& v = votes[key];
                ++v.first;
                v.second = col->second;
            }
        }
        Part p;
        if (pieces.empty()) return p;
        // Between the points taken along an edge, the faces on either side
        // of it go their own ways, by up to the sag each.
        // Wide enough for the edges that are off their faces, but never so
        // wide that the two ends of an edge would be taken for one point.
        // A file may have both: then the tolerance that leaves the fewest
        // edges open.
        const double wide = std::max(c.tolerance, 3.0 * c.off);
        const double narrow = std::min(wide, std::max(c.shortest / 3.0, 1e-8 * c.size));
        for (const double tolerance : {narrow, wide, 2.0 * wide}) {
            if (!p.shell.faces.empty() && (p.shell.closed() || tolerance <= p.shell.tolerance)) break;
            Shell tried = sew(pieces, tolerance, false);
            if (p.shell.faces.empty() || tried.openEdges < p.shell.openEdges) p.shell = std::move(tried);
        }
        const auto col = colour_.find(solid);
        if (col != colour_.end()) {
            p.colour = col->second;
        } else if (!votes.empty()) {
            p.colour = std::max_element(votes.begin(), votes.end(), [](const auto& x, const auto& y) {
                           return x.second.first < y.second.first;
                       })->second.second;
        }
        return p;
    }

    const std::map<int, Record>& records_;
    double sag_;
    std::map<int, double> contextScale_;
    std::unordered_map<int, Vec3> colour_;
    std::map<int, std::vector<int>> shapesOf_;
    std::map<int, std::vector<Usage>> usages_;
    std::map<int, int> repOfSolid_;
    std::vector<int> roots_;
    std::string rootName_;
    Notes notes_;
};

}  // namespace

StepImport importStepText(const std::string& text, double sag) {
    if (!(sag > 0.0)) throw std::invalid_argument("nurbs::importStep: the sag must be positive");
    const std::map<int, Record> records = brep::detail::Parser(text).parse();
    return Reader(records, sag).run();
}

StepImport importStep(const std::string& path, double sag) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for reading: " + path);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return importStepText(text, sag);
}

}  // namespace cad::nurbs

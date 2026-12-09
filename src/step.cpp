// STEP (ISO 10303-21) reading and writing for brep::Body.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <functional>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "cad/brep.hpp"
#include "cad/nurbs.hpp"

namespace cad::brep {
namespace {

// ---------------------------------------------------------------- writing

// STEP reals always carry a decimal point: "5.", "1.E-06".
std::string real(double v) {
    if (std::abs(v) < 1e-15) return "0.";
    // As few digits as give the same number back when read.
    char buffer[40];
    for (int digits = 15; digits <= 17; ++digits) {
        std::snprintf(buffer, sizeof(buffer), "%.*G", digits, v);
        if (std::strtod(buffer, nullptr) == v) break;
    }
    const std::string text = buffer;
    const std::size_t e = text.find('E');
    std::string mantissa = e == std::string::npos ? text : text.substr(0, e);
    if (mantissa.find('.') == std::string::npos) mantissa += '.';
    return e == std::string::npos ? mantissa : mantissa + text.substr(e);
}

std::string quoted(const std::string& text) {
    std::string out = "'";
    for (const char c : text) {
        if (c == '\'') {
            out += "''";
        } else if (c >= 32 && c < 127 && c != '\\') {
            out += c;
        }
    }
    return out + "'";
}

std::string ref(int id) { return "#" + std::to_string(id); }

std::string refList(const std::vector<int>& ids) {
    std::string out = "(";
    for (std::size_t i = 0; i < ids.size(); ++i) out += (i ? "," : "") + ref(ids[i]);
    return out + ")";
}

class Writer {
public:
    int add(const std::string& entity) {
        out_ << '#' << next_ << '=' << entity << ";\n";
        return next_++;
    }
    int point(const Vec3& p) {
        return add("CARTESIAN_POINT('',(" + real(p.x) + "," + real(p.y) + "," + real(p.z) + "))");
    }
    int direction(const Vec3& d) {
        return add("DIRECTION('',(" + real(d.x) + "," + real(d.y) + "," + real(d.z) + "))");
    }
    int axis2(const Frame& f) {
        const int o = point(f.origin);
        const int z = direction(f.z);
        const int x = direction(f.x);
        return add("AXIS2_PLACEMENT_3D(''," + ref(o) + "," + ref(z) + "," + ref(x) + ")");
    }

    int body(const Body& b) {
        std::vector<int> vertexIds;
        for (const Vec3& v : b.vertices) {
            vertexIds.push_back(add("VERTEX_POINT(''," + ref(point(v)) + ")"));
        }
        const auto vertexRef = [&](int v) { return ref(vertexIds[static_cast<std::size_t>(v)]); };

        std::vector<int> edgeIds;
        for (std::size_t index = 0; index < b.edges.size(); ++index) {
            const Edge& e = b.edges[index];
            int curve = 0;
            if (e.type == CurveType::Spline) {
                curve = this->curve(nurbs::fromEdge(b, static_cast<int>(index)));
            } else if (e.type == CurveType::Line) {
                const Vec3& a = b.vertices[static_cast<std::size_t>(e.start)];
                const Vec3 d = b.vertices[static_cast<std::size_t>(e.end)] - a;
                const int vec = add("VECTOR(''," + ref(direction(d.normalized())) + "," +
                                    real(d.length()) + ")");
                curve = add("LINE(''," + ref(point(a)) + "," + ref(vec) + ")");
            } else {
                curve = add("CIRCLE(''," + ref(axis2(e.frame)) + "," + real(e.radius) + ")");
            }
            edgeIds.push_back(add("EDGE_CURVE(''," + vertexRef(e.start) + "," + vertexRef(e.end) +
                                  "," + ref(curve) + ",.T.)"));
        }

        std::vector<int> faceIds;
        for (const Face& f : b.faces) {
            std::vector<int> bounds;
            for (const Loop& loop : f.loops) {
                int loopId = 0;
                if (loop.edges.empty()) {
                    loopId = add("VERTEX_LOOP(''," + vertexRef(loop.vertex) + ")");
                } else {
                    std::vector<int> oriented;
                    for (const OrientedEdge& oe : loop.edges) {
                        oriented.push_back(
                            add("ORIENTED_EDGE('',*,*," +
                                ref(edgeIds[static_cast<std::size_t>(oe.edge)]) +
                                (oe.forward ? ",.T.)" : ",.F.)")));
                    }
                    loopId = add("EDGE_LOOP(''," + refList(oriented) + ")");
                }
                bounds.push_back(
                    add(std::string(bounds.empty() ? "FACE_OUTER_BOUND" : "FACE_BOUND") + "(''," +
                        ref(loopId) + ",.T.)"));
            }
            Surface s = f.surface;
            if (s.type == SurfaceType::Cone && s.semiAngle < 0.0) {
                // STEP wants a positive semi-angle: the same cone, seen from
                // the other end of its axis. Other systems read a negative
                // angle as none at all.
                s.frame.z = -s.frame.z;
                s.semiAngle = -s.semiAngle;
            }
            const std::string placement =
                s.type == SurfaceType::Spline ? std::string() : ref(axis2(s.frame));
            int surface = 0;
            switch (s.type) {
                case SurfaceType::Spline:
                    if (!s.spline) throw std::invalid_argument("STEP: a spline face has no surface");
                    surface = this->surface(*s.spline);
                    break;
                case SurfaceType::Plane:
                    surface = add("PLANE(''," + placement + ")");
                    break;
                case SurfaceType::Cylinder:
                    surface =
                        add("CYLINDRICAL_SURFACE(''," + placement + "," + real(s.radius) + ")");
                    break;
                case SurfaceType::Cone:
                    surface = add("CONICAL_SURFACE(''," + placement + "," + real(s.radius) + "," +
                                  real(s.semiAngle) + ")");
                    break;
                case SurfaceType::Sphere:
                    surface = add("SPHERICAL_SURFACE(''," + placement + "," + real(s.radius) + ")");
                    break;
                case SurfaceType::Torus:
                    surface = add("TOROIDAL_SURFACE(''," + placement + "," + real(s.radius) + "," +
                                  real(s.minorRadius) + ")");
                    break;
            }
            faceIds.push_back(add("ADVANCED_FACE(" + quoted(f.name) + "," + refList(bounds) + "," +
                                  ref(surface) + (f.sameSense ? ",.T.)" : ",.F.)")));
        }
        const int shell = add("CLOSED_SHELL(''," + refList(faceIds) + ")");
        return add("MANIFOLD_SOLID_BREP(" + quoted(b.name) + "," + ref(shell) + ")");
    }

    // Each knot once with the number of times it is repeated, as STEP lists them.
    static std::string knotLists(const std::vector<double>& knots) {
        std::string counts = "(";
        std::string values = "(";
        for (std::size_t i = 0; i < knots.size();) {
            std::size_t j = i;
            while (j < knots.size() && knots[j] == knots[i]) ++j;
            counts += (i ? "," : "") + std::to_string(j - i);
            values += (i ? "," : "") + real(knots[i]);
            i = j;
        }
        return counts + ")," + values + ")";
    }
    static std::string reals(const double* values, std::size_t n) {
        std::string out = "(";
        for (std::size_t i = 0; i < n; ++i) out += (i ? "," : "") + real(values[i]);
        return out + ")";
    }

    int curve(const nurbs::Curve& c) {
        c.validate();
        std::vector<int> ids;
        for (const Vec3& p : c.points) ids.push_back(point(p));
        const std::string shape =
            std::to_string(c.degree) + "," + refList(ids) + ",.UNSPECIFIED.,.F.,.F.";
        const std::string knots = knotLists(c.knots) + ",.UNSPECIFIED.";
        if (!c.rational()) return add("B_SPLINE_CURVE_WITH_KNOTS(''," + shape + "," + knots + ")");
        return add("(BOUNDED_CURVE()B_SPLINE_CURVE(" + shape + ")B_SPLINE_CURVE_WITH_KNOTS(" + knots +
                   ")CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(" +
                   reals(c.weights.data(), c.weights.size()) + ")REPRESENTATION_ITEM(''))");
    }

    int surface(const nurbs::Surface& s) {
        s.validate();
        std::string net = "(";
        std::string weights = "(";
        for (int i = 0; i < s.countU; ++i) {
            std::vector<int> row;
            for (int j = 0; j < s.countV; ++j) row.push_back(point(s.point(i, j)));
            net += (i ? "," : "") + refList(row);
            weights += (i ? "," : "") +
                       reals(&s.weights[static_cast<std::size_t>(i * s.countV)],
                             static_cast<std::size_t>(s.countV));
        }
        // Closed one way when the first and the last line of control points
        // are the same, weights and all.
        double size = 0.0;
        for (const Vec3& p : s.points) size = std::max(size, (p - s.points.front()).length());
        bool closedU = true, closedV = true;
        for (int j = 0; j < s.countV; ++j) {
            closedU = closedU && (s.point(0, j) - s.point(s.countU - 1, j)).length() <= 1e-9 * size &&
                      std::abs(s.weight(0, j) - s.weight(s.countU - 1, j)) <= 1e-12;
        }
        for (int i = 0; i < s.countU; ++i) {
            closedV = closedV && (s.point(i, 0) - s.point(i, s.countV - 1)).length() <= 1e-9 * size &&
                      std::abs(s.weight(i, 0) - s.weight(i, s.countV - 1)) <= 1e-12;
        }
        const std::string shape = std::to_string(s.degreeU) + "," + std::to_string(s.degreeV) + "," +
                                  net + "),.UNSPECIFIED.," + (closedU ? ".T." : ".F.") + "," +
                                  (closedV ? ".T." : ".F.") + ",.F.";
        // Multiplicities of both directions come before the knots of both.
        const std::string ku = knotLists(s.knotsU);
        const std::string kv = knotLists(s.knotsV);
        const std::size_t cutU = ku.find("),(") + 1;
        const std::size_t cutV = kv.find("),(") + 1;
        const std::string knots = ku.substr(0, cutU) + "," + kv.substr(0, cutV) + "," +
                                  ku.substr(cutU + 1) + "," + kv.substr(cutV + 1) + ",.UNSPECIFIED.";
        if (!s.rational()) {
            return add("B_SPLINE_SURFACE_WITH_KNOTS(''," + shape + "," + knots + ")");
        }
        return add("(BOUNDED_SURFACE()B_SPLINE_SURFACE(" + shape + ")B_SPLINE_SURFACE_WITH_KNOTS(" +
                   knots + ")GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(" + weights +
                   "))REPRESENTATION_ITEM('')SURFACE())");
    }

    std::string text() const { return out_.str(); }

private:
    std::ostringstream out_;
    int next_ = 1;
};

// ---------------------------------------------------------------- parsing

struct Value {
    enum Kind { Null, Ref, Number, String, Enum, List, Typed } kind = Null;
    double number = 0.0;
    int ref = 0;
    std::string text;  // string contents, enum name or type name
    std::vector<Value> items;
};

struct Record {
    std::string type;  // empty for a complex (multi-type) entity
    std::vector<Value> args;
    std::vector<Record> parts;  // of a complex entity: each type with its own parameters
};

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error("STEP: " + message); }

class Parser {
public:
    explicit Parser(const std::string& text) : src_(text) {}

    std::map<int, Record> parse() {
        const std::size_t data = src_.find("DATA;");
        if (src_.find("ISO-10303-21") == std::string::npos || data == std::string::npos) {
            fail("not a STEP file (no ISO-10303-21 header or DATA section)");
        }
        pos_ = data + 5;
        std::map<int, Record> records;
        for (skip(); pos_ < src_.size(); skip()) {
            if (src_.compare(pos_, 6, "ENDSEC") == 0) return records;
            expect('#');
            const int id = integer();
            skip();
            expect('=');
            skip();
            Record record;
            if (peek() == '(') {
                // Complex entity: several typed parts in one instance, as
                // rational splines are written.
                ++pos_;
                for (skip(); peek() != ')'; skip()) {
                    Record part;
                    part.type = name();
                    skip();
                    part.args = list();
                    record.parts.push_back(std::move(part));
                }
                ++pos_;
            } else {
                record.type = name();
                skip();
                record.args = list();
            }
            skip();
            expect(';');
            records.emplace(id, std::move(record));
        }
        fail("the DATA section is not closed by ENDSEC");
    }

private:
    [[noreturn]] void error(const std::string& what) const {
        int line = 1;
        for (std::size_t i = 0; i < pos_ && i < src_.size(); ++i) line += src_[i] == '\n';
        fail("line " + std::to_string(line) + ": " + what);
    }
    char peek() const {
        if (pos_ >= src_.size()) error("unexpected end of file");
        return src_[pos_];
    }
    void expect(char c) {
        if (peek() != c) error(std::string("expected '") + c + "'");
        ++pos_;
    }
    void skip() {
        while (pos_ < src_.size()) {
            if (std::isspace(static_cast<unsigned char>(src_[pos_]))) {
                ++pos_;
            } else if (src_.compare(pos_, 2, "/*") == 0) {
                const std::size_t end = src_.find("*/", pos_ + 2);
                if (end == std::string::npos) error("unterminated comment");
                pos_ = end + 2;
            } else {
                break;
            }
        }
    }
    int integer() {
        const std::size_t start = pos_;
        while (pos_ < src_.size() && std::isdigit(static_cast<unsigned char>(src_[pos_]))) ++pos_;
        if (pos_ == start || pos_ - start > 9) error("expected an entity number");
        return std::atoi(src_.substr(start, pos_ - start).c_str());
    }
    std::string name() {
        const std::size_t start = pos_;
        while (pos_ < src_.size() &&
               (std::isalnum(static_cast<unsigned char>(src_[pos_])) || src_[pos_] == '_')) {
            ++pos_;
        }
        if (pos_ == start) error("expected an entity type");
        return src_.substr(start, pos_ - start);
    }
    std::vector<Value> list() {
        expect('(');
        std::vector<Value> items;
        skip();
        if (peek() == ')') {
            ++pos_;
            return items;
        }
        for (;;) {
            skip();
            items.push_back(value());
            skip();
            if (peek() == ',') {
                ++pos_;
                continue;
            }
            expect(')');
            return items;
        }
    }
    Value value() {
        Value v;
        const char c = peek();
        if (c == '#') {
            ++pos_;
            v.kind = Value::Ref;
            v.ref = integer();
        } else if (c == '$' || c == '*') {
            ++pos_;
        } else if (c == '\'') {
            v.kind = Value::String;
            for (++pos_;; ++pos_) {
                if (pos_ >= src_.size()) error("unterminated string");
                if (src_[pos_] == '\'') {
                    if (pos_ + 1 < src_.size() && src_[pos_ + 1] == '\'') {
                        ++pos_;  // doubled quote
                    } else {
                        break;
                    }
                }
                v.text += src_[pos_];
            }
            ++pos_;
        } else if (c == '.') {
            v.kind = Value::Enum;
            const std::size_t end = src_.find('.', pos_ + 1);
            if (end == std::string::npos) error("unterminated enumeration");
            v.text = src_.substr(pos_ + 1, end - pos_ - 1);
            pos_ = end + 1;
        } else if (c == '(') {
            v.kind = Value::List;
            v.items = list();
        } else if (std::isdigit(static_cast<unsigned char>(c)) || c == '-' || c == '+') {
            v.kind = Value::Number;
            const char* begin = src_.c_str() + pos_;
            char* end = nullptr;
            v.number = std::strtod(begin, &end);
            if (end == begin) error("malformed number");
            pos_ += static_cast<std::size_t>(end - begin);
        } else if (std::isalpha(static_cast<unsigned char>(c))) {
            v.kind = Value::Typed;
            v.text = name();
            skip();
            v.items = list();
        } else {
            error(std::string("unexpected character '") + c + "'");
        }
        return v;
    }

    const std::string& src_;
    std::size_t pos_ = 0;
};

// Turns parsed records into bodies.
// B-spline curves and surfaces, read by SplineReader below.
bool isSplineCurve(const Record& r);
bool isSplineSurface(const Record& r);
nurbs::Curve splineCurve(const std::map<int, Record>& records, int id);
nurbs::Surface splineSurface(const std::map<int, Record>& records, int id);

class Builder {
public:
    explicit Builder(const std::map<int, Record>& records) : records_(records) {}

    std::vector<Body> bodies() {
        std::vector<Body> out;
        for (const auto& entry : records_) {
            if (entry.second.type != "MANIFOLD_SOLID_BREP") continue;
            out.push_back(solid(entry.first));
        }
        if (out.empty()) fail("the file contains no MANIFOLD_SOLID_BREP");
        return out;
    }

private:
    [[noreturn]] void bad(int id, const std::string& what) const {
        const auto found = records_.find(id);
        const bool named = found != records_.end() && !found->second.type.empty();
        fail("#" + std::to_string(id) + (named ? " " + found->second.type : "") + ": " + what);
    }
    const Record& record(int id) const {
        const auto found = records_.find(id);
        if (found == records_.end()) {
            fail("#" + std::to_string(id) + " is referenced but not defined");
        }
        return found->second;
    }
    const Value& arg(int id, std::size_t i) const {
        const Record& r = record(id);
        if (i >= r.args.size()) bad(id, "too few parameters");
        return r.args[i];
    }
    std::string nth(std::size_t i) const { return "parameter " + std::to_string(i + 1); }
    int refArg(int id, std::size_t i) const {
        const Value& v = arg(id, i);
        if (v.kind != Value::Ref) bad(id, nth(i) + " must be a reference");
        return v.ref;
    }
    double numArg(int id, std::size_t i) const {
        const Value& v = arg(id, i);
        if (v.kind != Value::Number) bad(id, nth(i) + " must be a number");
        return v.number;
    }
    bool boolArg(int id, std::size_t i) const {
        const Value& v = arg(id, i);
        if (v.kind != Value::Enum || (v.text != "T" && v.text != "F")) {
            bad(id, nth(i) + " must be .T. or .F.");
        }
        return v.text == "T";
    }
    const std::vector<Value>& listArg(int id, std::size_t i) const {
        const Value& v = arg(id, i);
        if (v.kind != Value::List) bad(id, nth(i) + " must be a list");
        return v.items;
    }
    std::string stringArg(int id, std::size_t i) const {
        const Value& v = arg(id, i);
        return v.kind == Value::String ? v.text : std::string();
    }
    void expectType(int id, std::initializer_list<const char*> types) const {
        const std::string& type = record(id).type;
        for (const char* t : types) {
            if (type == t) return;
        }
        bad(id, std::string("expected ") + *types.begin());
    }

    Vec3 triple(int id) const {
        const std::vector<Value>& c = listArg(id, 1);
        Vec3 v;
        double* out[3] = {&v.x, &v.y, &v.z};
        for (std::size_t i = 0; i < 3 && i < c.size(); ++i) {
            if (c[i].kind != Value::Number) bad(id, "coordinates must be numbers");
            *out[i] = c[i].number;
        }
        return v;
    }
    Vec3 point(int id) const {
        expectType(id, {"CARTESIAN_POINT"});
        return triple(id);
    }
    Vec3 direction(int id) const {
        expectType(id, {"DIRECTION"});
        const Vec3 d = triple(id);
        if (!(d.length() > 0.0)) bad(id, "zero direction");
        return d.normalized();
    }
    Frame axis2(int id) const {
        expectType(id, {"AXIS2_PLACEMENT_3D"});
        Frame f;
        f.origin = point(refArg(id, 1));
        if (arg(id, 2).kind == Value::Ref) f.z = direction(arg(id, 2).ref);
        Vec3 x{1.0, 0.0, 0.0};
        if (arg(id, 3).kind == Value::Ref) x = direction(arg(id, 3).ref);
        // The reference direction only has to be roughly perpendicular.
        x = x - f.z * dot(x, f.z);
        if (x.length() < 1e-9) {
            x = std::abs(f.z.x) < 0.9 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
            x = x - f.z * dot(x, f.z);
        }
        f.x = x.normalized();
        return f;
    }

    Body solid(int id) {
        body_ = Body();
        vertexIndex_.clear();
        edgeIndex_.clear();
        body_.name = stringArg(id, 0);
        if (body_.name.empty()) body_.name = "part";
        const int shell = refArg(id, 1);
        expectType(shell, {"CLOSED_SHELL"});
        for (const Value& f : listArg(shell, 1)) {
            if (f.kind != Value::Ref) bad(shell, "faces must be references");
            body_.faces.push_back(face(f.ref));
        }
        try {
            body_.deriveDomains();
        } catch (const std::invalid_argument& e) {
            fail(e.what());
        }
        return body_;
    }

    Face face(int id) {
        expectType(id, {"ADVANCED_FACE", "FACE_SURFACE"});
        Face f;
        f.name = stringArg(id, 0);
        f.surface = surface(refArg(id, 2));
        f.sameSense = boolArg(id, 3);
        for (const Value& b : listArg(id, 1)) {
            if (b.kind != Value::Ref) bad(id, "bounds must be references");
            expectType(b.ref, {"FACE_OUTER_BOUND", "FACE_BOUND"});
            Loop l = loop(refArg(b.ref, 1));
            if (!boolArg(b.ref, 2)) {
                std::reverse(l.edges.begin(), l.edges.end());
                for (OrientedEdge& oe : l.edges) oe.forward = !oe.forward;
            }
            // The outer bound goes first, wherever the file lists it.
            if (record(b.ref).type == "FACE_OUTER_BOUND") {
                f.loops.insert(f.loops.begin(), std::move(l));
            } else {
                f.loops.push_back(std::move(l));
            }
        }
        return f;
    }

    Surface surface(int id) const {
        const std::string& type = record(id).type;
        Surface s;
        if (isSplineSurface(record(id))) {
            s.type = SurfaceType::Spline;
            s.spline = std::make_shared<nurbs::Surface>(splineSurface(records_, id));
            return s;
        }
        if (type == "PLANE") {
            s.type = SurfaceType::Plane;
        } else if (type == "CYLINDRICAL_SURFACE") {
            s.type = SurfaceType::Cylinder;
            s.radius = numArg(id, 2);
        } else if (type == "CONICAL_SURFACE") {
            s.type = SurfaceType::Cone;
            s.radius = numArg(id, 2);
            s.semiAngle = numArg(id, 3);
        } else if (type == "SPHERICAL_SURFACE") {
            s.type = SurfaceType::Sphere;
            s.radius = numArg(id, 2);
        } else if (type == "TOROIDAL_SURFACE") {
            s.type = SurfaceType::Torus;
            s.radius = numArg(id, 2);
            s.minorRadius = numArg(id, 3);
        } else {
            bad(id, "this kind of surface is not supported");
        }
        s.frame = axis2(refArg(id, 1));
        return s;
    }

    Loop loop(int id) {
        Loop l;
        if (record(id).type == "VERTEX_LOOP") {
            l.vertex = vertex(refArg(id, 1));
            return l;
        }
        expectType(id, {"EDGE_LOOP"});
        for (const Value& oe : listArg(id, 1)) {
            if (oe.kind != Value::Ref) bad(id, "edges must be references");
            expectType(oe.ref, {"ORIENTED_EDGE"});
            const int index = edge(refArg(oe.ref, 3));
            l.edges.push_back({index, boolArg(oe.ref, 4)});
        }
        return l;
    }

    int vertex(int id) {
        const auto found = vertexIndex_.find(id);
        if (found != vertexIndex_.end()) return found->second;
        expectType(id, {"VERTEX_POINT"});
        body_.vertices.push_back(point(refArg(id, 1)));
        const int index = static_cast<int>(body_.vertices.size()) - 1;
        vertexIndex_.emplace(id, index);
        return index;
    }

    int edge(int id) {
        const auto found = edgeIndex_.find(id);
        if (found != edgeIndex_.end()) return found->second;
        expectType(id, {"EDGE_CURVE"});
        Edge e;
        e.start = vertex(refArg(id, 1));
        e.end = vertex(refArg(id, 2));
        int curve = refArg(id, 3);
        // Some writers wrap the 3D curve together with its 2D images.
        while (record(curve).type == "SURFACE_CURVE" || record(curve).type == "SEAM_CURVE") {
            curve = refArg(curve, 1);
        }
        const std::string& type = record(curve).type;
        if (isSplineCurve(record(curve))) {
            nurbs::Curve c = splineCurve(records_, curve);
            if (!boolArg(id, 4)) c = c.reversed();
            e.type = CurveType::Spline;
            e.t0 = c.first();
            e.t1 = c.last();
            if (e.start != e.end) {
                // The edge may be a stretch of a longer curve.
                const Vec3& from = body_.vertices[static_cast<std::size_t>(e.start)];
                const Vec3& to = body_.vertices[static_cast<std::size_t>(e.end)];
                e.t0 = c.closestParameter(from);
                e.t1 = c.closestParameter(to);
                if (c.closed()) {
                    // The joint of a closed curve is at both ends of its range.
                    if ((c.at(c.first()) - from).length() < 1e-7 && e.t0 > e.t1) e.t0 = c.first();
                    if ((c.at(c.last()) - to).length() < 1e-7 && e.t1 < e.t0) e.t1 = c.last();
                }
                if (!(e.t1 > e.t0)) {
                    bad(curve, "the edge runs past the end of its curve, which is not supported");
                }
            }
            e.spline = std::make_shared<nurbs::Curve>(std::move(c));
        } else if (type == "CIRCLE") {
            e.type = CurveType::Circle;
            e.frame = axis2(refArg(curve, 1));
            e.radius = numArg(curve, 2);
            // An edge against the circle's direction is the same edge on
            // the circle turned over.
            if (!boolArg(id, 4)) e.frame.z = -e.frame.z;
            const auto angle = [&](int v) {
                const Vec3 q = body_.vertices[static_cast<std::size_t>(v)] - e.frame.origin;
                return std::atan2(dot(q, e.frame.y()), dot(q, e.frame.x));
            };
            e.t0 = angle(e.start);
            e.t1 = e.start == e.end ? e.t0 : angle(e.end);
            if (e.t1 <= e.t0 + 1e-12) e.t1 += 2.0 * kPi;
        } else if (type != "LINE") {
            bad(curve, "this kind of curve is not supported");
        }
        body_.edges.push_back(e);
        const int index = static_cast<int>(body_.edges.size()) - 1;
        edgeIndex_.emplace(id, index);
        return index;
    }

    const std::map<int, Record>& records_;
    Body body_;
    std::unordered_map<int, int> vertexIndex_;
    std::unordered_map<int, int> edgeIndex_;
};

}  // namespace

namespace {

// Gathers the B-spline curves and surfaces of a file.
class SplineReader {
public:
    explicit SplineReader(const std::map<int, Record>& records) : records_(records) {}

    static bool isCurve(const Record& r) {
        return r.type == "B_SPLINE_CURVE_WITH_KNOTS" || part(r, "B_SPLINE_CURVE_WITH_KNOTS");
    }
    static bool isSurface(const Record& r) {
        return r.type == "B_SPLINE_SURFACE_WITH_KNOTS" || part(r, "B_SPLINE_SURFACE_WITH_KNOTS");
    }

    nurbs::Curve curveAt(int id) {
        id_ = id;
        const Record& r = records_.at(id);
        try {
            // Written plainly: name, then the spline, then its knots.
            if (r.type == "B_SPLINE_CURVE_WITH_KNOTS") return curve(r.args, 1, r.args, 6, nullptr);
            const Record* knots = part(r, "B_SPLINE_CURVE_WITH_KNOTS");
            const Record* base = part(r, "B_SPLINE_CURVE");
            if (!knots || !base) problem("has no B_SPLINE_CURVE part");
            return curve(base->args, 0, knots->args, 0, part(r, "RATIONAL_B_SPLINE_CURVE"));
        } catch (const std::invalid_argument& error) {
            problem(std::string("cannot be used (") + error.what() + ")");
        }
    }

    nurbs::Surface surfaceAt(int id) {
        id_ = id;
        const Record& r = records_.at(id);
        try {
            if (r.type == "B_SPLINE_SURFACE_WITH_KNOTS") {
                return surface(r.args, 1, r.args, 8, nullptr);
            }
            const Record* knots = part(r, "B_SPLINE_SURFACE_WITH_KNOTS");
            const Record* base = part(r, "B_SPLINE_SURFACE");
            if (!knots || !base) problem("has no B_SPLINE_SURFACE part");
            return surface(base->args, 0, knots->args, 0, part(r, "RATIONAL_B_SPLINE_SURFACE"));
        } catch (const std::invalid_argument& error) {
            problem(std::string("cannot be used (") + error.what() + ")");
        }
    }

    nurbs::Geometry geometry() {
        nurbs::Geometry out;
        for (const auto& entry : records_) {
            if (isCurve(entry.second)) out.curves.push_back(curveAt(entry.first));
            if (isSurface(entry.second)) out.surfaces.push_back(surfaceAt(entry.first));
        }
        if (out.curves.empty() && out.surfaces.empty()) {
            fail("the file contains no B-spline curve or surface");
        }
        return out;
    }

private:
    [[noreturn]] void problem(const std::string& what) const {
        fail("#" + std::to_string(id_) + ": " + what);
    }
    static const Record* part(const Record& r, const char* type) {
        for (const Record& p : r.parts) {
            if (p.type == type) return &p;
        }
        return nullptr;
    }
    const Value& at(const std::vector<Value>& args, std::size_t i) const {
        if (i >= args.size()) problem("too few parameters");
        return args[i];
    }
    double number(const Value& v) const {
        if (v.kind != Value::Number) problem("a number is expected");
        return v.number;
    }
    const std::vector<Value>& items(const Value& v) const {
        if (v.kind != Value::List) problem("a list is expected");
        return v.items;
    }
    int whole(const Value& v) const {
        const double n = number(v);
        if (n < 0.0 || n > 1e6 || n != std::floor(n)) problem("a count is expected");
        return static_cast<int>(n);
    }
    Vec3 point(const Value& v) const {
        if (v.kind != Value::Ref) problem("a reference to a point is expected");
        const auto found = records_.find(v.ref);
        if (found == records_.end() || found->second.type != "CARTESIAN_POINT") {
            problem("#" + std::to_string(v.ref) + " is not a CARTESIAN_POINT");
        }
        const std::vector<Value>& c = items(at(found->second.args, 1));
        Vec3 p;
        double* out[3] = {&p.x, &p.y, &p.z};
        for (std::size_t i = 0; i < 3 && i < c.size(); ++i) *out[i] = number(c[i]);
        return p;
    }
    // Knots written once each with a count, spelled out.
    std::vector<double> knots(const Value& counts, const Value& values) const {
        const std::vector<Value>& n = items(counts);
        const std::vector<Value>& k = items(values);
        if (n.size() != k.size()) problem("as many knots as multiplicities are expected");
        std::vector<double> out;
        for (std::size_t i = 0; i < k.size(); ++i) {
            out.insert(out.end(), static_cast<std::size_t>(whole(n[i])), number(k[i]));
        }
        return out;
    }

    nurbs::Curve curve(const std::vector<Value>& base, std::size_t b, const std::vector<Value>& kn,
                       std::size_t k, const Record* rational) const {
        nurbs::Curve c;
        c.degree = whole(at(base, b));
        for (const Value& v : items(at(base, b + 1))) c.points.push_back(point(v));
        c.knots = knots(at(kn, k), at(kn, k + 1));
        if (rational) {
            for (const Value& v : items(at(rational->args, 0))) c.weights.push_back(number(v));
        } else {
            c.weights.assign(c.points.size(), 1.0);
        }
        return nurbs::fromUnclamped(c.degree, c.points, c.knots, c.weights);
    }

    nurbs::Surface surface(const std::vector<Value>& base, std::size_t b,
                           const std::vector<Value>& kn, std::size_t k,
                           const Record* rational) const {
        nurbs::Surface s;
        s.degreeU = whole(at(base, b));
        s.degreeV = whole(at(base, b + 1));
        const std::vector<Value>& rows = items(at(base, b + 2));
        s.countU = static_cast<int>(rows.size());
        for (const Value& row : rows) {
            const std::vector<Value>& along = items(row);
            if (s.countV == 0) s.countV = static_cast<int>(along.size());
            if (static_cast<int>(along.size()) != s.countV) {
                problem("every row of control points must be as long");
            }
            for (const Value& v : along) s.points.push_back(point(v));
        }
        s.knotsU = knots(at(kn, k), at(kn, k + 2));
        s.knotsV = knots(at(kn, k + 1), at(kn, k + 3));
        if (rational) {
            for (const Value& row : items(at(rational->args, 0))) {
                for (const Value& v : items(row)) s.weights.push_back(number(v));
            }
        } else {
            s.weights.assign(s.points.size(), 1.0);
        }
        return nurbs::fromUnclamped(s.degreeU, s.degreeV, s.countU, s.countV, s.points, s.knotsU,
                                    s.knotsV, s.weights);
    }

    const std::map<int, Record>& records_;
    int id_ = 0;
};

bool isSplineCurve(const Record& r) { return SplineReader::isCurve(r); }
bool isSplineSurface(const Record& r) { return SplineReader::isSurface(r); }
nurbs::Curve splineCurve(const std::map<int, Record>& records, int id) {
    return SplineReader(records).curveAt(id);
}
nurbs::Surface splineSurface(const std::map<int, Record>& records, int id) {
    return SplineReader(records).surfaceAt(id);
}

// The header and the end of a file round its data.
std::string fileAround(const std::string& title, const char* stamp, const char* description,
                       const std::string& data) {
    std::string out = "ISO-10303-21;\nHEADER;\n";
    out += std::string("FILE_DESCRIPTION(('") + description + "'),'2;1');\n";
    out += "FILE_NAME(" + title + ",'" + stamp + "',(''),(''),'cad kernel','cad kernel','');\n";
    out += "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\n";
    out += "ENDSEC;\nDATA;\n";
    out += data;
    out += "ENDSEC;\nEND-ISO-10303-21;\n";
    return out;
}

// A whole file: header, product structure and units around the items that
// `fill` writes, gathered in a representation of the given type.
std::string document(const std::string& name, const char* description, const char* kind,
                     const std::function<std::vector<int>(Writer&)>& fill) {
    char stamp[32] = "1970-01-01T00:00:00";
    const std::time_t now = std::time(nullptr);
    if (const std::tm* utc = std::gmtime(&now)) {
        std::strftime(stamp, sizeof(stamp), "%Y-%m-%dT%H:%M:%S", utc);
    }
    const std::string title = quoted(name);

    // Product structure and units, then the geometry.
    Writer w;
    const int app =
        w.add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
    w.add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000," +
          ref(app) + ")");
    const int productContext = w.add("PRODUCT_CONTEXT(''," + ref(app) + ",'mechanical')");
    const int product =
        w.add("PRODUCT(" + title + "," + title + ",'',(" + ref(productContext) + "))");
    w.add("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(" + ref(product) + "))");
    const int formation = w.add("PRODUCT_DEFINITION_FORMATION('',''," + ref(product) + ")");
    const int definitionContext =
        w.add("PRODUCT_DEFINITION_CONTEXT('part definition'," + ref(app) + ",'design')");
    const int definition = w.add("PRODUCT_DEFINITION('design',''," + ref(formation) + "," +
                                 ref(definitionContext) + ")");
    const int shape = w.add("PRODUCT_DEFINITION_SHAPE('',''," + ref(definition) + ")");
    const int length = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    const int angle = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    const int solidAngle = w.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    const int uncertainty = w.add("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06)," +
                                  ref(length) + ",'distance_accuracy_value','')");
    const int context =
        w.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" +
              ref(uncertainty) + "))GLOBAL_UNIT_ASSIGNED_CONTEXT((" + ref(length) + "," +
              ref(angle) + "," + ref(solidAngle) + "))REPRESENTATION_CONTEXT('',''))");

    const std::vector<int> items = fill(w);
    const int representation =
        w.add(std::string(kind) + "(''," + refList(items) + "," + ref(context) + ")");
    w.add("SHAPE_DEFINITION_REPRESENTATION(" + ref(shape) + "," + ref(representation) + ")");

    return fileAround(title, stamp, description, w.text());
}

}  // namespace

std::string stepText(const std::vector<Body>& bodies) {
    return document(bodies.empty() ? "part" : bodies.front().name, "B-Rep solid model",
                    "ADVANCED_BREP_SHAPE_REPRESENTATION", [&](Writer& w) {
        std::vector<int> items = {w.axis2(Frame{})};
        for (const Body& b : bodies) {
            const std::vector<Body> shells = b.shells();
            for (const Body& shell : shells) {
                // A shell that encloses negative volume is a cavity in another.
                if (shells.size() > 1 && !(shell.massProperties().volume > 0.0)) {
                    throw std::runtime_error("STEP: body '" + b.name +
                                             "' has a cavity inside, which cannot be written yet");
                }
                items.push_back(w.body(shell));
            }
        }
        return items;
    });
}

void writeStep(const std::vector<Body>& bodies, const std::string& path) {
    const std::string text = stepText(bodies);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    out << text;
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

void writeStep(const Body& body, const std::string& path) {
    writeStep(std::vector<Body>{body}, path);
}

std::vector<Body> parseStep(const std::string& text) {
    const std::map<int, Record> records = Parser(text).parse();
    return Builder(records).bodies();
}

std::vector<Body> readStep(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for reading: " + path);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return parseStep(text);
}

}  // namespace cad::brep

namespace cad::nurbs {

std::string stepText(const Geometry& geometry) {
    if (geometry.curves.empty() && geometry.surfaces.empty()) {
        throw std::invalid_argument("nurbs::stepText: there is nothing to write");
    }
    return brep::document("free-form geometry", "B-spline curves and surfaces",
                          "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
                          [&](brep::Writer& w) {
                              std::vector<int> elements;
                              for (const Curve& c : geometry.curves) elements.push_back(w.curve(c));
                              for (const Surface& s : geometry.surfaces) {
                                  elements.push_back(w.surface(s));
                              }
                              return std::vector<int>{
                                  w.add("GEOMETRIC_SET(''," + brep::refList(elements) + ")")};
                          });
}

namespace {

// A shell as items of a representation: a solid for each separate body
// when it is closed, a surface model when it is open.
std::vector<int> itemsOf(brep::Writer& w, const Shell& shell) {
    if (shell.faces.empty()) throw std::invalid_argument("nurbs::stepText: the shell is empty");
    const bool closed = shell.closed();
    // The faces of one part that hangs together, as STEP faces.
    const auto facesOf = [](brep::Writer& w, const Shell& part) {
        const ShellTopology topology = part.topology();
        std::vector<int> vertices;
        for (const Vec3& v : topology.vertices) {
            vertices.push_back(w.add("VERTEX_POINT(''," + brep::ref(w.point(v)) + ")"));
        }
        std::vector<int> edges;
        for (const ShellEdge& edge : topology.edges) {
            const int degree = std::min(3, static_cast<int>(edge.points.size()) - 1);
            const int curve = w.curve(interpolate(edge.points, degree));
            edges.push_back(w.add("EDGE_CURVE(''," + brep::ref(vertices[static_cast<std::size_t>(edge.start)]) +
                                  "," + brep::ref(vertices[static_cast<std::size_t>(edge.end)]) + "," +
                                  brep::ref(curve) + ",.T.)"));
        }
        std::vector<int> faces;
        for (std::size_t f = 0; f < part.faces.size(); ++f) {
            // The loops are listed the way the surface's own normal sees
            // them; a face turned over sees them the other way round.
            const char* sense = part.reversed[f] ? ",.F.)" : ",.T.)";
            std::vector<int> bounds;
            for (const ShellLoop& loop : topology.faces[f]) {
                if (loop.edges.empty()) continue;
                std::vector<int> oriented;
                for (const std::pair<int, bool>& use : loop.edges) {
                    oriented.push_back(w.add("ORIENTED_EDGE('',*,*," +
                                             brep::ref(edges[static_cast<std::size_t>(use.first)]) +
                                             (use.second ? ",.T.)" : ",.F.)")));
                }
                const int ring = w.add("EDGE_LOOP(''," + brep::refList(oriented) + ")");
                bounds.push_back(w.add(std::string(bounds.empty() ? "FACE_OUTER_BOUND" : "FACE_BOUND") +
                                       "(''," + brep::ref(ring) + sense));
            }
            faces.push_back(w.add("ADVANCED_FACE(''," + brep::refList(bounds) + "," +
                                  brep::ref(w.surface(part.faces[f].surface)) + sense));
        }
        return faces;
    };
    std::vector<int> items;
    {
        if (!closed) {
            const int skin = w.add("OPEN_SHELL(''," + brep::refList(facesOf(w, shell)) + ")");
            items.push_back(w.add("SHELL_BASED_SURFACE_MODEL('',(" + brep::ref(skin) + "))"));
            return items;
        }
        // Bodies, and the cavities of each: a cavity belongs to the
        // smallest body around it.
        std::vector<Shell> bodies, cavities;
        for (Shell& part : shell.parts()) (part.volume() > 0.0 ? bodies : cavities).push_back(std::move(part));
        if (bodies.empty()) throw std::invalid_argument("nurbs::stepText: the shell encloses nothing");
        std::vector<double> volumes;
        for (const Shell& body : bodies) volumes.push_back(body.volume());
        std::vector<std::vector<int>> voids(bodies.size());
        for (const Shell& cavity : cavities) {
            const TrimmedSurface& face = cavity.faces.front();
            const Vec3 on = face.surface.at(face.outer.front().first, face.outer.front().second);
            std::size_t owner = bodies.size();
            for (std::size_t k = 0; k < bodies.size(); ++k) {
                if (bodies[k].contains(on) && (owner == bodies.size() || volumes[k] < volumes[owner])) owner = k;
            }
            if (owner == bodies.size()) throw std::invalid_argument("nurbs::stepText: a cavity lies in no body");
            // Written facing out of its own hollow, then marked as turned.
            Shell hollow = cavity;
            for (char& flag : hollow.reversed) flag = static_cast<char>(!flag);
            const int skin = w.add("CLOSED_SHELL(''," + brep::refList(facesOf(w, hollow)) + ")");
            voids[owner].push_back(w.add("ORIENTED_CLOSED_SHELL('',*," + brep::ref(skin) + ",.F.)"));
        }
        for (std::size_t k = 0; k < bodies.size(); ++k) {
            const int skin = w.add("CLOSED_SHELL(''," + brep::refList(facesOf(w, bodies[k])) + ")");
            items.push_back(voids[k].empty()
                                ? w.add("MANIFOLD_SOLID_BREP(''," + brep::ref(skin) + ")")
                                : w.add("BREP_WITH_VOIDS(''," + brep::ref(skin) + "," + brep::refList(voids[k]) + ")"));
        }
    }
    return items;
}

}  // namespace

std::string stepText(const Shell& shell) {
    const bool closed = shell.closed();
    return brep::document("shell", closed ? "B-Rep solid model" : "B-Rep surface model",
                          closed ? "ADVANCED_BREP_SHAPE_REPRESENTATION"
                                 : "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
                          [&](brep::Writer& w) {
        std::vector<int> items = {w.axis2(brep::Frame{})};
        for (const int item : itemsOf(w, shell)) items.push_back(item);
        return items;
    });
}

std::string stepText(const Assembly& assembly) {
    if (assembly.instances.empty()) throw std::invalid_argument("nurbs::stepText: nothing is placed in the assembly");
    // What is written as a product: every part that is placed as it is, and
    // every instance that a placement cannot say (mirrored, scaled, sheared).
    struct Written {
        std::string name;
        Shell shell;
        Vec3 colour;
        int definition = 0, representation = 0, origin = 0;
    };
    struct Occurrence {
        std::string name;
        std::size_t product;
        brep::Frame frame;
    };
    std::vector<Written> products;
    std::vector<Occurrence> occurrences;
    std::vector<int> productOfPart(assembly.parts.size(), -1);
    for (const Instance& instance : assembly.instances) {
        if (instance.part < 0 || instance.part >= static_cast<int>(assembly.parts.size())) {
            throw std::invalid_argument("nurbs::stepText: instance '" + instance.name + "' names no part");
        }
        const Part& part = assembly.parts[static_cast<std::size_t>(instance.part)];
        const Mat4& m = instance.placement;
        const Vec3 x = m.transformVector({1, 0, 0}), y = m.transformVector({0, 1, 0}), z = m.transformVector({0, 0, 1});
        const bool rigid = std::abs(x.length() - 1.0) < 1e-9 && std::abs(y.length() - 1.0) < 1e-9 &&
                           std::abs(z.length() - 1.0) < 1e-9 && std::abs(dot(x, y)) < 1e-9 &&
                           std::abs(dot(y, z)) < 1e-9 && std::abs(dot(z, x)) < 1e-9 && m.linearDeterminant() > 0.0;
        if (!rigid) {
            products.push_back({instance.name, part.shell.transformed(m), part.colour});
            occurrences.push_back({instance.name, products.size() - 1, brep::Frame{}});
            continue;
        }
        int& known = productOfPart[static_cast<std::size_t>(instance.part)];
        if (known < 0) {
            products.push_back({part.name, part.shell, part.colour});
            known = static_cast<int>(products.size()) - 1;
        }
        brep::Frame frame;
        frame.origin = m.transformPoint({0, 0, 0});
        frame.z = z;
        frame.x = x;
        occurrences.push_back({instance.name, static_cast<std::size_t>(known), frame});
    }

    char stamp[32] = "1970-01-01T00:00:00";
    const std::time_t now = std::time(nullptr);
    if (const std::tm* utc = std::gmtime(&now)) std::strftime(stamp, sizeof(stamp), "%Y-%m-%dT%H:%M:%S", utc);

    brep::Writer w;
    const int app = w.add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
    w.add("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000," + brep::ref(app) + ")");
    const int productContext = w.add("PRODUCT_CONTEXT(''," + brep::ref(app) + ",'mechanical')");
    const int definitionContext = w.add("PRODUCT_DEFINITION_CONTEXT('part definition'," + brep::ref(app) + ",'design')");
    const int length = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    const int angle = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    const int solidAngle = w.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    const int uncertainty = w.add("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06)," + brep::ref(length) +
                                  ",'distance_accuracy_value','')");
    const int context =
        w.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((" + brep::ref(uncertainty) +
              "))GLOBAL_UNIT_ASSIGNED_CONTEXT((" + brep::ref(length) + "," + brep::ref(angle) + "," +
              brep::ref(solidAngle) + "))REPRESENTATION_CONTEXT('',''))");
    // A product with its definition and the shape that goes with it.
    const auto product = [&](const std::string& name, const char* category, int& definition) {
        const std::string title = brep::quoted(name);
        const int id = w.add("PRODUCT(" + title + "," + title + ",'',(" + brep::ref(productContext) + "))");
        w.add(std::string("PRODUCT_RELATED_PRODUCT_CATEGORY('") + category + "',$,(" + brep::ref(id) + "))");
        const int formation = w.add("PRODUCT_DEFINITION_FORMATION('',''," + brep::ref(id) + ")");
        definition = w.add("PRODUCT_DEFINITION('design',''," + brep::ref(formation) + "," +
                           brep::ref(definitionContext) + ")");
        return w.add("PRODUCT_DEFINITION_SHAPE('',''," + brep::ref(definition) + ")");
    };

    std::vector<int> styled;
    for (Written& one : products) {
        const int shape = product(one.name, "part", one.definition);
        one.origin = w.axis2(brep::Frame{});
        std::vector<int> items = {one.origin};
        const std::vector<int> bodies = itemsOf(w, one.shell);
        items.insert(items.end(), bodies.begin(), bodies.end());
        one.representation =
            w.add(std::string(one.shell.closed() ? "ADVANCED_BREP_SHAPE_REPRESENTATION" : "MANIFOLD_SURFACE_SHAPE_REPRESENTATION") +
                  "(''," + brep::refList(items) + "," + brep::ref(context) + ")");
        w.add("SHAPE_DEFINITION_REPRESENTATION(" + brep::ref(shape) + "," + brep::ref(one.representation) + ")");
        // Its colour, on every body of it.
        const auto channel = [](double v) { return brep::real(std::clamp(v, 0.0, 1.0)); };
        const int colour = w.add("COLOUR_RGB(''," + channel(one.colour.x) + "," + channel(one.colour.y) + "," +
                                 channel(one.colour.z) + ")");
        const int fill = w.add("FILL_AREA_STYLE_COLOUR(''," + brep::ref(colour) + ")");
        const int area = w.add("FILL_AREA_STYLE('',(" + brep::ref(fill) + "))");
        const int surface = w.add("SURFACE_STYLE_FILL_AREA(" + brep::ref(area) + ")");
        const int side = w.add("SURFACE_SIDE_STYLE('',(" + brep::ref(surface) + "))");
        const int usage = w.add("SURFACE_STYLE_USAGE(.BOTH.," + brep::ref(side) + ")");
        const int assignment = w.add("PRESENTATION_STYLE_ASSIGNMENT((" + brep::ref(usage) + "))");
        for (const int body : bodies) {
            styled.push_back(w.add("STYLED_ITEM('',(" + brep::ref(assignment) + ")," + brep::ref(body) + ")"));
        }
    }
    // The whole: a product whose shape is nothing but the places of its parts.
    int rootDefinition = 0;
    const int rootShape = product(assembly.name, "assembly", rootDefinition);
    std::vector<int> places = {w.axis2(brep::Frame{})};
    for (const Occurrence& occurrence : occurrences) places.push_back(w.axis2(occurrence.frame));
    const int rootRepresentation =
        w.add("SHAPE_REPRESENTATION(''," + brep::refList(places) + "," + brep::ref(context) + ")");
    w.add("SHAPE_DEFINITION_REPRESENTATION(" + brep::ref(rootShape) + "," + brep::ref(rootRepresentation) + ")");
    for (std::size_t k = 0; k < occurrences.size(); ++k) {
        const Written& one = products[occurrences[k].product];
        const std::string id = brep::quoted(std::to_string(k + 1));
        const int use = w.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE(" + id + "," + brep::quoted(occurrences[k].name) +
                              ",''," + brep::ref(rootDefinition) + "," + brep::ref(one.definition) + ",$)");
        const int useShape = w.add("PRODUCT_DEFINITION_SHAPE('',''," + brep::ref(use) + ")");
        const int moved = w.add("ITEM_DEFINED_TRANSFORMATION('',''," + brep::ref(one.origin) + "," +
                                brep::ref(places[k + 1]) + ")");
        const int relation =
            w.add("(REPRESENTATION_RELATIONSHIP('',''," + brep::ref(one.representation) + "," +
                  brep::ref(rootRepresentation) + ")REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(" +
                  brep::ref(moved) + ")SHAPE_REPRESENTATION_RELATIONSHIP())");
        w.add("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(" + brep::ref(relation) + "," + brep::ref(useShape) + ")");
    }
    if (!styled.empty()) {
        w.add("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(''," + brep::refList(styled) + "," +
              brep::ref(context) + ")");
    }
    return brep::fileAround(brep::quoted(assembly.name), stamp, "B-Rep assembly", w.text());
}

void writeStep(const Assembly& assembly, const std::string& path) {
    const std::string text = stepText(assembly);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    out << text;
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

void writeStep(const Shell& shell, const std::string& path) {
    const std::string text = stepText(shell);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    out << text;
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

void writeStep(const Geometry& geometry, const std::string& path) {
    const std::string text = stepText(geometry);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open file for writing: " + path);
    out << text;
    out.flush();
    if (!out) throw std::runtime_error("failed while writing file: " + path);
}

Geometry parseStep(const std::string& text) {
    const std::map<int, brep::Record> records = brep::Parser(text).parse();
    return brep::SplineReader(records).geometry();
}

Geometry readStep(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for reading: " + path);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return parseStep(text);
}

}  // namespace cad::nurbs

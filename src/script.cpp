#include "cad/script.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <optional>
#include <variant>

namespace cad::script {
namespace {

using Profile = std::vector<Vec2>;
using Value = std::variant<double, sdf::Field, Profile>;

struct Sexp {
    bool isList = false;
    std::string atom;
    std::vector<Sexp> items;
    int line = 1;
};

class Parser {
public:
    explicit Parser(const std::string& source) : src_(source) {}

    std::vector<Sexp> parseAll() {
        std::vector<Sexp> forms;
        for (skipBlank(); pos_ < src_.size(); skipBlank()) forms.push_back(parseOne());
        return forms;
    }

private:
    void skipBlank() {
        while (pos_ < src_.size()) {
            const char c = src_[pos_];
            if (c == '\n') {
                ++line_;
                ++pos_;
            } else if (c == ' ' || c == '\t' || c == '\r') {
                ++pos_;
            } else if (c == ';') {
                while (pos_ < src_.size() && src_[pos_] != '\n') ++pos_;
            } else {
                break;
            }
        }
    }

    Sexp parseOne() {
        Sexp node;
        node.line = line_;
        const char c = src_[pos_];
        if (c == ')') throw Error(line_, "unexpected ')'");
        if (c == '(') {
            node.isList = true;
            ++pos_;
            for (skipBlank();; skipBlank()) {
                if (pos_ >= src_.size()) throw Error(node.line, "missing ')' for this '('");
                if (src_[pos_] == ')') {
                    ++pos_;
                    return node;
                }
                node.items.push_back(parseOne());
            }
        }
        const std::size_t start = pos_;
        while (pos_ < src_.size() && !std::isspace(static_cast<unsigned char>(src_[pos_])) &&
               src_[pos_] != '(' && src_[pos_] != ')' && src_[pos_] != ';') {
            ++pos_;
        }
        node.atom = src_.substr(start, pos_ - start);
        return node;
    }

    const std::string& src_;
    std::size_t pos_ = 0;
    int line_ = 1;
};

std::optional<double> parseNumber(const std::string& text) {
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0') return std::nullopt;
    return value;
}

// Evaluated arguments of one operator call, with typed access and uniform
// error messages.
struct Args {
    const std::string& name;
    int line;
    std::vector<Value> values;

    [[noreturn]] void fail(const std::string& message) const {
        throw Error(line, "(" + name + " ...): " + message);
    }
    void expect(std::size_t count, const char* usage) const {
        if (values.size() != count) fail(std::string("expected (") + name + " " + usage + ")");
    }
    void atLeast(std::size_t count, const char* usage) const {
        if (values.size() < count) fail(std::string("expected (") + name + " " + usage + ")");
    }
    double num(std::size_t i) const {
        if (const double* v = std::get_if<double>(&values[i])) return *v;
        fail("argument " + std::to_string(i + 1) + " must be a number");
    }
    const sdf::Field& shape(std::size_t i) const {
        if (const sdf::Field* v = std::get_if<sdf::Field>(&values[i])) return *v;
        fail("argument " + std::to_string(i + 1) + " must be a shape");
    }
    const Profile& profile(std::size_t i) const {
        if (const Profile* v = std::get_if<Profile>(&values[i])) return *v;
        fail("argument " + std::to_string(i + 1) + " must be a profile, such as (polygon ...)");
    }
    Vec3 vec(std::size_t i) const { return {num(i), num(i + 1), num(i + 2)}; }
    int count(std::size_t i) const {
        const double v = num(i);
        if (v < 1.0 || v != std::floor(v) || v > 10000.0) {
            fail("argument " + std::to_string(i + 1) + " must be a whole number of copies");
        }
        return static_cast<int>(v);
    }
};

class Evaluator {
public:
    explicit Evaluator(const std::map<std::string, double>& overrides) : overrides_(overrides) {
        env_.emplace("pi", kPi);
    }

    Model run(const std::vector<Sexp>& forms) {
        std::optional<sdf::Field> shape;
        int lastLine = 1;
        for (const Sexp& form : forms) {
            lastLine = form.line;
            if (form.isList && !form.items.empty() && !form.items[0].isList &&
                form.items[0].atom == "define") {
                define(form);
                continue;
            }
            Value value = eval(form);
            const sdf::Field* field = std::get_if<sdf::Field>(&value);
            if (!field) throw Error(form.line, "a top-level expression must be a shape or a define");
            shape = shape ? sdf::unite(*shape, *field) : *field;
        }
        if (!shape) throw Error(lastLine, "the model defines no shape");
        return Model{*shape, parameters_};
    }

private:
    void define(const Sexp& form) {
        if (form.items.size() != 3 || form.items[1].isList) {
            throw Error(form.line, "expected (define name value)");
        }
        const std::string& name = form.items[1].atom;
        if (parseNumber(name)) throw Error(form.line, "cannot define a number: " + name);
        Value value = eval(form.items[2]);
        if (std::holds_alternative<double>(value)) {
            const auto over = overrides_.find(name);
            if (over != overrides_.end()) value = over->second;
            parameters_.emplace_back(name, std::get<double>(value));
        }
        env_.insert_or_assign(name, std::move(value));
    }

    Value eval(const Sexp& e) {
        if (!e.isList) {
            if (const auto number = parseNumber(e.atom)) return *number;
            const auto found = env_.find(e.atom);
            if (found == env_.end()) throw Error(e.line, "unknown name: " + e.atom);
            return found->second;
        }
        if (e.items.empty()) throw Error(e.line, "empty expression ()");
        if (e.items[0].isList) throw Error(e.line, "an expression must start with an operator name");
        const std::string& name = e.items[0].atom;
        if (name == "define") throw Error(e.line, "define is only allowed at the top level");

        Args a{name, e.line, {}};
        for (std::size_t i = 1; i < e.items.size(); ++i) a.values.push_back(eval(e.items[i]));
        try {
            return apply(name, a);
        } catch (const std::invalid_argument& error) {
            // Geometry code rejects bad sizes; report them against the file.
            a.fail(error.what());
        }
    }

    // Folds the shapes from argument `first` onwards with a binary operator.
    template <typename Op>
    static sdf::Field fold(const Args& a, std::size_t first, Op op) {
        sdf::Field result = a.shape(first);
        for (std::size_t i = first + 1; i < a.values.size(); ++i) result = op(result, a.shape(i));
        return result;
    }

    Value apply(const std::string& name, const Args& a) {
        const std::size_t n = a.values.size();

        // Arithmetic.
        if (name == "+" || name == "*" || name == "min" || name == "max") {
            a.atLeast(1, "number ...");
            double r = a.num(0);
            for (std::size_t i = 1; i < n; ++i) {
                const double v = a.num(i);
                r = name == "+" ? r + v : name == "*" ? r * v : name == "min" ? std::min(r, v)
                                                                               : std::max(r, v);
            }
            return r;
        }
        if (name == "-") {
            a.atLeast(1, "number ...");
            if (n == 1) return -a.num(0);
            double r = a.num(0);
            for (std::size_t i = 1; i < n; ++i) r -= a.num(i);
            return r;
        }
        if (name == "/") {
            a.atLeast(2, "number number ...");
            double r = a.num(0);
            for (std::size_t i = 1; i < n; ++i) {
                if (a.num(i) == 0.0) a.fail("division by zero");
                r /= a.num(i);
            }
            return r;
        }
        if (name == "abs" || name == "sqrt" || name == "sin" || name == "cos" || name == "tan") {
            a.expect(1, "number");
            const double v = a.num(0);
            if (name == "abs") return std::abs(v);
            if (name == "sqrt") {
                if (v < 0.0) a.fail("square root of a negative number");
                return std::sqrt(v);
            }
            if (name == "sin") return std::sin(radians(v));
            if (name == "cos") return std::cos(radians(v));
            return std::tan(radians(v));
        }

        // Primitives.
        if (name == "sphere") {
            a.expect(1, "radius");
            return sdf::sphere(a.num(0));
        }
        if (name == "box") {
            a.expect(3, "x y z");
            return sdf::box(a.vec(0));
        }
        if (name == "rounded-box") {
            a.expect(4, "x y z radius");
            return sdf::roundedBox(a.vec(0), a.num(3));
        }
        if (name == "cylinder") {
            a.expect(2, "radius height");
            return sdf::cylinder(a.num(0), a.num(1));
        }
        if (name == "cone") {
            a.expect(3, "base-radius top-radius height");
            return sdf::cone(a.num(0), a.num(1), a.num(2));
        }
        if (name == "capsule") {
            a.expect(7, "x1 y1 z1 x2 y2 z2 radius");
            return sdf::capsule(a.vec(0), a.vec(3), a.num(6));
        }
        if (name == "torus") {
            a.expect(2, "major-radius minor-radius");
            return sdf::torus(a.num(0), a.num(1));
        }
        if (name == "half-space") {
            a.expect(4, "nx ny nz w");
            return sdf::halfSpace(a.vec(0), a.num(3));
        }

        // Profiles and sweeps.
        if (name == "polygon") {
            if (n < 6 || n % 2 != 0) a.fail("expected (polygon x1 y1 x2 y2 x3 y3 ...)");
            Profile profile;
            for (std::size_t i = 0; i < n; i += 2) profile.push_back({a.num(i), a.num(i + 1)});
            return profile;
        }
        if (name == "extrude") {
            a.expect(2, "height profile");
            return sdf::extrude(a.profile(1), a.num(0));
        }
        if (name == "revolve") {
            a.expect(1, "profile");
            return sdf::revolve(a.profile(0));
        }

        // Booleans.
        if (name == "union") {
            a.atLeast(1, "shape ...");
            return fold(a, 0, sdf::unite);
        }
        if (name == "intersection") {
            a.atLeast(1, "shape ...");
            return fold(a, 0, sdf::intersect);
        }
        if (name == "difference") {
            a.atLeast(1, "shape ...");
            return fold(a, 0, sdf::subtract);
        }
        if (name == "smooth-union" || name == "smooth-intersection" ||
            name == "smooth-difference") {
            a.atLeast(2, "blend shape ...");
            const double k = a.num(0);
            if (name == "smooth-union") {
                return fold(a, 1, [k](const sdf::Field& x, const sdf::Field& y) {
                    return sdf::smoothUnite(x, y, k);
                });
            }
            if (name == "smooth-intersection") {
                return fold(a, 1, [k](const sdf::Field& x, const sdf::Field& y) {
                    return sdf::smoothIntersect(x, y, k);
                });
            }
            return fold(a, 1, [k](const sdf::Field& x, const sdf::Field& y) {
                return sdf::smoothSubtract(x, y, k);
            });
        }

        // Modifiers.
        if (name == "offset") {
            a.expect(2, "distance shape");
            return a.shape(1).offset(a.num(0));
        }
        if (name == "shell") {
            a.expect(2, "thickness shape");
            return a.shape(1).shell(a.num(0));
        }
        if (name == "translate") {
            a.expect(4, "x y z shape");
            return a.shape(3).translated(a.vec(0));
        }
        if (name == "rotate") {
            a.expect(5, "axis-x axis-y axis-z degrees shape");
            return a.shape(4).rotated(a.vec(0), radians(a.num(3)));
        }
        if (name == "scale") {
            a.expect(2, "factor shape");
            return a.shape(1).scaled(a.num(0));
        }
        if (name == "mirror") {
            a.expect(4, "nx ny nz shape");
            return a.shape(3).mirrored(a.vec(0));
        }
        if (name == "linear-pattern") {
            a.expect(5, "count dx dy dz shape");
            return sdf::linearPattern(a.shape(4), a.vec(1), a.count(0));
        }
        if (name == "circular-pattern") {
            a.expect(5, "count axis-x axis-y axis-z shape");
            return sdf::circularPattern(a.shape(4), a.vec(1), a.count(0));
        }

        throw Error(a.line, "unknown operator: " + name);
    }

    const std::map<std::string, double>& overrides_;
    std::map<std::string, Value> env_;
    std::vector<std::pair<std::string, double>> parameters_;
};

}  // namespace

Model evaluate(const std::string& source, const std::map<std::string, double>& overrides) {
    const std::vector<Sexp> forms = Parser(source).parseAll();
    return Evaluator(overrides).run(forms);
}

Model evaluateFile(const std::string& path, const std::map<std::string, double>& overrides) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for reading: " + path);
    const std::string source((std::istreambuf_iterator<char>(in)),
                             std::istreambuf_iterator<char>());
    return evaluate(source, overrides);
}

}  // namespace cad::script

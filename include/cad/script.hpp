#pragma once

// A small parametric modelling language. A model file is a list of
// s-expressions: definitions and shapes.
//
//   ; plate with a filleted boss and a bore
//   (define bore 6)
//   (define plate (rounded-box 60 40 10 2))
//   (difference
//     (smooth-union 4 plate (translate 0 0 5 (cylinder 12 20)))
//     (translate 0 0 -10 (cylinder bore 50)))
//
// Numbers:   literals, names, (+ - * / min max abs sqrt sin cos tan), pi.
//            Angles are in degrees.
// Shapes:    (sphere r) (box x y z) (rounded-box x y z r) (cylinder r h)
//            (cone r1 r2 h) (capsule x1 y1 z1 x2 y2 z2 r) (torus R r)
//            (half-space nx ny nz w)
//            (extrude h profile) (revolve profile)
// Profiles:  (polygon x1 y1 x2 y2 ...)
// Booleans:  (union a b ...) (intersection a b ...) (difference a b ...)
//            (smooth-union k a b ...) (smooth-intersection k a b ...)
//            (smooth-difference k a b ...)
// Modifiers: (offset d a) (shell t a)
//            (translate x y z a) (rotate ax ay az degrees a) (scale s a)
//            (mirror nx ny nz a)
//            (linear-pattern n dx dy dz a) (circular-pattern n ax ay az a)
//
// The model is the union of all top-level shapes.

#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/sdf.hpp"

namespace cad::script {

// Any problem in a model file, with the line it was found on.
class Error : public std::runtime_error {
public:
    Error(int line, const std::string& message)
        : std::runtime_error("line " + std::to_string(line) + ": " + message), line_(line) {}
    int line() const { return line_; }

private:
    int line_;
};

struct Model {
    sdf::Field shape;
    // Numeric definitions in file order, after overrides: the model's
    // parameters.
    std::vector<std::pair<std::string, double>> parameters;
};

// Evaluates model source. `overrides` replaces the value of numeric
// definitions with the same name. Throws Error.
Model evaluate(const std::string& source, const std::map<std::string, double>& overrides = {});

// Throws std::runtime_error when the file cannot be read, Error otherwise.
Model evaluateFile(const std::string& path, const std::map<std::string, double>& overrides = {});

}  // namespace cad::script

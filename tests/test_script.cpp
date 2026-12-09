// The model language and the example models.

#include <cmath>
#include <string>

#include "cad/cad.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

// Line of the error raised by `source`, or 0 when it evaluates.
int errorLine(const std::string& source) {
    try {
        script::evaluate(source);
    } catch (const script::Error& e) {
        return e.line();
    }
    return 0;
}

std::string errorText(const std::string& source) {
    try {
        script::evaluate(source);
    } catch (const script::Error& e) {
        return e.what();
    }
    return "";
}

bool contains(const std::string& text, const std::string& part) {
    return text.find(part) != std::string::npos;
}

TEST(script_shapes) {
    const script::Model ball = script::evaluate("(sphere 2)");
    CHECK_NEAR(ball.shape({5, 0, 0}), 3.0, 1e-12);
    CHECK(ball.parameters.empty());

    const script::Model moved = script::evaluate("(translate 1 2 3 (box 2 2 2))");
    CHECK_NEAR(moved.shape({1, 2, 3}), -1.0, 1e-12);

    const script::Model turned = script::evaluate("(rotate 0 1 0 90 (box 2 2 8))");
    CHECK_NEAR(turned.shape({4, 0, 0}), 0.0, 1e-12);

    // N-ary booleans, comments and line breaks.
    const script::Model drilled = script::evaluate(
        "; a plate with two holes\n"
        "(difference\n"
        "  (box 8 4 1)\n"
        "  (translate -2 0 -2 (cylinder 1 4))   ; left\n"
        "  (translate  2 0 -2 (cylinder 1 4)))  ; right\n");
    CHECK(drilled.shape({0, 0, 0}) < 0.0);
    CHECK(drilled.shape({2, 0, 0}) > 0.0);
    CHECK(drilled.shape({-2, 0, 0}) > 0.0);

    // Top-level shapes are united.
    const script::Model two = script::evaluate("(sphere 1) (translate 5 0 0 (sphere 1))");
    CHECK(two.shape({0, 0, 0}) < 0.0);
    CHECK(two.shape({5, 0, 0}) < 0.0);

    const script::Model swept = script::evaluate("(extrude 2 (polygon 0 0 3 0 3 1 1 1 1 3 0 3))");
    CHECK_NEAR(swept.shape({2, 2, 1}), 1.0, 1e-12);

    const script::Model ring = script::evaluate("(circular-pattern 4 0 0 1 (translate 3 0 0 (sphere 1)))");
    CHECK(ring.shape({0, 3, 0}) < 0.0);
    CHECK(ring.shape({-3, 0, 0}) < 0.0);
    CHECK(ring.shape({0, 0, 0}) > 0.0);
}

TEST(script_parameters) {
    const std::string source =
        "(define r 2)\n"
        "(define h (* r 3))\n"
        "(define body (cylinder r h))\n"
        "body\n";
    const script::Model model = script::evaluate(source);
    CHECK(model.parameters.size() == 2);  // shapes are not parameters
    CHECK(model.parameters[0].first == "r");
    CHECK_NEAR(model.parameters[1].second, 6.0, 1e-12);
    CHECK_NEAR(model.shape.bounds().max.z, 6.0, 1e-12);

    // An override flows into everything derived from it.
    const script::Model wide = script::evaluate(source, {{"r", 5.0}});
    CHECK_NEAR(wide.parameters[0].second, 5.0, 1e-12);
    CHECK_NEAR(wide.shape.bounds().max.x, 5.0, 1e-12);
    CHECK_NEAR(wide.shape.bounds().max.z, 15.0, 1e-12);

    // Arithmetic; angles are in degrees.
    const auto value = [](const std::string& expr) {
        return script::evaluate("(define v " + expr + ") (sphere 1)").parameters[0].second;
    };
    CHECK_NEAR(value("(+ 1 2 3)"), 6.0, 1e-12);
    CHECK_NEAR(value("(- 10 3 2)"), 5.0, 1e-12);
    CHECK_NEAR(value("(- 4)"), -4.0, 1e-12);
    CHECK_NEAR(value("(/ 9 2)"), 4.5, 1e-12);
    CHECK_NEAR(value("(max 1 (min 7 5) 3)"), 5.0, 1e-12);
    CHECK_NEAR(value("(sin 30)"), 0.5, 1e-12);
    CHECK_NEAR(value("(* 2 pi)"), 2.0 * kPi, 1e-12);
    CHECK_NEAR(value("(sqrt (abs -16))"), 4.0, 1e-12);
    CHECK_NEAR(value("1.5e1"), 15.0, 1e-12);
}

TEST(script_errors_name_the_line) {
    CHECK(errorLine("(sphere 1)") == 0);
    CHECK(errorLine("(sphere 1)\n(box 1 2)") == 2);          // wrong argument count
    CHECK(errorLine("\n\n(spere 1)") == 3);                  // unknown operator
    CHECK(errorLine("(sphere r)") == 1);                     // unknown name
    CHECK(errorLine("(union\n (sphere 1)\n (sphere -1))") == 3);  // bad size, from the kernel
    CHECK(errorLine("(sphere 1)\n(translate 0 0 0\n (sphere 1)") == 2);  // unclosed
    CHECK(errorLine("(sphere 1))") == 1);
    CHECK(errorLine("(define r 2)") == 1);                   // no shape at all
    CHECK(errorLine("(define r 2)\n(+ r 1)") == 2);          // a number is not a model
    CHECK(errorLine("(translate 1 2 (sphere 1) 3)") == 1);   // shape where a number goes
    CHECK(errorLine("(union (define x 1))") == 1);
    CHECK(errorLine("(define x (/ 1 0)) (sphere 1)") == 1);
    CHECK(errorLine("(polygon 0 0 1 0 1)") == 1);
    CHECK(errorLine("(linear-pattern 2.5 1 0 0 (sphere 1))") == 1);
    CHECK(errorLine("()") == 1);

    CHECK(contains(errorText("(box 1 2)"), "(box x y z)"));
    CHECK(contains(errorText("(translate 1 2 (sphere 1) 3)"), "argument 4 must be a shape"));
    CHECK(contains(errorText("(sphere (box 1 1 1))"), "argument 1 must be a number"));
    CHECK(contains(errorText("\n(sphere -1)"), "line 2"));
    CHECK(contains(errorText("(spere 1)"), "unknown operator: spere"));
    CHECK_THROWS(script::evaluateFile("/no/such/model.cad"));
}

TEST(example_models_are_solids) {
    const std::string dir = std::string(CAD_SOURCE_DIR) + "/examples/models/";
    sdf::MeshOptions options;
    options.resolution = 72;

    const script::Model bracket = script::evaluateFile(dir + "bracket.cad");
    const MeshReport bracketReport = inspect(sdf::mesh(bracket.shape, options));
    CHECK(bracketReport.isSolid());
    CHECK(bracketReport.components == 1);
    CHECK(bracketReport.genus == 2);  // two mounting holes

    // Without holes the genus drops; a bigger fillet adds material.
    const script::Model plain = script::evaluateFile(dir + "bracket.cad", {{"hole", 0.01}});
    CHECK(inspect(sdf::mesh(plain.shape, options)).genus == 0);
    const double small = massProperties(sdf::mesh(bracket.shape, options)).volume;
    const script::Model filleted = script::evaluateFile(dir + "bracket.cad", {{"fillet", 20.0}});
    CHECK(massProperties(sdf::mesh(filleted.shape, options)).volume > small);

    const script::Model knob = script::evaluateFile(dir + "knob.cad");
    const MeshReport knobReport = inspect(sdf::mesh(knob.shape, options));
    CHECK(knobReport.isSolid());
    CHECK(knobReport.components == 1);
    CHECK(knobReport.genus == 0);  // the bore is blind

    options.resolution = 128;
    const script::Model cup = script::evaluateFile(dir + "cup.cad");
    const MeshReport cupReport = inspect(sdf::mesh(cup.shape, options));
    CHECK(cupReport.isSolid());
    CHECK(cupReport.components == 1);
    CHECK(cupReport.genus == 1);  // the handle
}

}  // namespace

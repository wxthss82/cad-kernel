// cad_gui: the modelling window.
//
//   ./build/cad_gui
//
// A native program: SDL2 opens the window, OpenGL draws the model and Dear
// ImGui (third_party/imgui) draws the panels. The document is a list of
// bodies (exact B-Rep) and meshes; every operation of the kernel is one row
// of the table in gui_core.hpp, which gives it a name, the API it stands for
// and the values its form asks for. cad_web.cpp is the same thing in a browser.

#define SDL_MAIN_HANDLED
#include <SDL.h>
#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#else
#define GL_GLEXT_PROTOTYPES
#include <SDL_opengl.h>
#endif

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "backends/imgui_impl_opengl3.h"
#include "backends/imgui_impl_sdl2.h"
#include "cad/cad.hpp"
#include "gui_core.hpp"
#include "imgui.h"
#include "misc/cpp/imgui_stdlib.h"

namespace cadgui {

// What is drawn and listed for one object; made when first needed and shared
// by the copies of the document that undo keeps.
struct View {
    struct Edge {
        const char* type = "";
        bool sharp = false;
        std::vector<Vec3> points;
    };
    std::vector<std::vector<Vec3>> faces;  // three points a triangle; a mesh is one face
    std::vector<Edge> edges;
    bool ok = false;
    bool splines = false;
    brep::Report report;
    MeshReport mesh;
    bool hasMass = false;
    MassProperties mass;
    std::vector<std::string> problems;
};

}  // namespace cadgui

using namespace cad;
using namespace cadgui;

namespace {

const char* surfaceLabel(brep::SurfaceType type) {
    static const char* const kNames[] = {"平面", "圆柱面", "圆锥面", "球面", "环面", "NURBS"};
    return kNames[static_cast<int>(type)];
}

std::vector<Vec3> trianglesOf(const Solid& solid) {
    std::vector<Vec3> out;
    for (const Polygon& polygon : solid.polygons()) {
        for (std::size_t k = 1; k + 1 < polygon.vertices.size(); ++k) {
            out.push_back(polygon.vertices[0]);
            out.push_back(polygon.vertices[k]);
            out.push_back(polygon.vertices[k + 1]);
        }
    }
    return out;
}

std::shared_ptr<const View> makeView(const Item& item, int segments) {
    auto view = std::make_shared<View>();
    if (!item.exact) {
        view->faces.push_back(trianglesOf(item.mesh));
        view->mesh = inspect(item.mesh.triangulate());
        view->ok = view->mesh.isSolid();
        view->mass = item.mesh.massProperties();
        view->hasMass = true;
        return view;
    }
    const brep::Body& body = item.body;
    view->faces.resize(body.faces.size());
    try {
        const std::vector<Solid> faces = body.tessellateFaces(segments);
        for (std::size_t f = 0; f < faces.size() && f < view->faces.size(); ++f) {
            view->faces[f] = trianglesOf(faces[f]);
        }
    } catch (const std::exception& e) {
        view->problems.push_back(e.what());
    }
    std::vector<int> sharp;
    try {
        sharp = brep::sharpEdges(body);
    } catch (const std::exception&) {
        // an invalid body: shown without the marks
    }
    for (std::size_t e = 0; e < body.edges.size(); ++e) {
        const brep::Edge& edge = body.edges[e];
        View::Edge shown;
        shown.type = "直线";
        int steps = 1;
        double t0 = 0.0;
        double t1 = 1.0;
        if (edge.type == brep::CurveType::Circle) {
            shown.type = edge.start == edge.end ? "整圆" : "圆弧";
            t0 = edge.t0;
            t1 = edge.t1;
            steps = std::max(1, static_cast<int>(std::ceil(segments * (t1 - t0) / (2.0 * kPi))));
        } else if (edge.type == brep::CurveType::Spline && edge.spline) {
            shown.type = "样条";
            t0 = edge.t0;
            t1 = edge.t1;
            steps = 8 * std::max<int>(1, static_cast<int>(edge.spline->points.size()));
        }
        shown.sharp = std::find(sharp.begin(), sharp.end(), static_cast<int>(e)) != sharp.end();
        try {
            for (int k = 0; k <= steps; ++k) {
                shown.points.push_back(body.edgePoint(static_cast<int>(e), t0 + (t1 - t0) * k / steps));
            }
        } catch (const std::exception&) {
            shown.points.clear();
        }
        view->edges.push_back(std::move(shown));
    }
    view->report = body.validate();
    view->ok = view->report.ok();
    view->splines = brep::hasSplines(body);
    view->problems.insert(view->problems.begin(), view->report.problems.begin(),
                          view->report.problems.end());
    if (view->ok) {
        view->mass = body.massProperties();
        view->hasMass = true;
    }
    return view;
}

// ---------------------------------------------------------------- forms

// One value a form asks for, with what is typed into it at the moment.
struct FormParam {
    std::string name;
    std::string label;
    std::string type;
    int rows = 0;
    double num = 0.0;
    double vec[3] = {0.0, 0.0, 0.0};
    std::string text;
    bool flag = false;
    int item = 0;
};

struct FormOp {
    std::string id;
    std::string label;
    std::string api;
    std::string target;
    std::string hint;
    std::vector<FormParam> params;
};

struct FormGroup {
    std::string name;
    std::vector<FormOp> ops;
};

std::string textIn(const Json& object, const char* key) {
    const Json* v = object.find(key);
    return v && v->kind == Json::Str ? v->str : std::string();
}

std::vector<FormGroup> loadOperations() {
    const std::string table = kOperations;
    const Json all = JsonParser(table).parse();
    std::vector<FormGroup> groups;
    for (const Json& g : all.items) {
        FormGroup group;
        group.name = textIn(g, "group");
        const Json* ops = g.find("ops");
        for (const Json& o : ops ? ops->items : std::vector<Json>()) {
            FormOp op;
            op.id = textIn(o, "id");
            op.label = textIn(o, "label");
            op.api = textIn(o, "api");
            op.target = textIn(o, "target");
            op.hint = textIn(o, "hint");
            const Json* params = o.find("params");
            for (const Json& p : params ? params->items : std::vector<Json>()) {
                FormParam param;
                param.name = textIn(p, "name");
                param.label = textIn(p, "label");
                param.type = textIn(p, "type");
                if (const Json* rows = p.find("rows")) param.rows = static_cast<int>(rows->num);
                if (const Json* v = p.find("value")) {
                    param.num = v->num;
                    param.text = v->str;
                    param.flag = v->flag;
                    for (std::size_t k = 0; k < 3 && k < v->items.size(); ++k) {
                        param.vec[k] = v->items[k].num;
                    }
                }
                op.params.push_back(std::move(param));
            }
            group.ops.push_back(std::move(op));
        }
        groups.push_back(std::move(group));
    }
    return groups;
}

Json numberValue(double v) {
    Json j;
    j.kind = Json::Num;
    j.num = v;
    return j;
}

Json textValue(const std::string& text) {
    Json j;
    j.kind = Json::Str;
    j.str = text;
    return j;
}

// What the form holds, in the shape run() reads.
Json argumentsOf(const FormOp& op) {
    Json args;
    args.kind = Json::Obj;
    for (const FormParam& p : op.params) {
        Json v;
        if (p.type == "num" || p.type == "int") {
            v = numberValue(p.num);
        } else if (p.type == "item") {
            v = numberValue(p.item);
        } else if (p.type == "vec3") {
            v.kind = Json::Arr;
            for (const double x : p.vec) v.items.push_back(numberValue(x));
        } else if (p.type == "text" || p.type == "line") {
            v = textValue(p.text);
        } else if (p.type == "bool") {
            v.kind = Json::Bool;
            v.flag = p.flag;
        } else {
            continue;  // edges and faces are the selection
        }
        args.fields.emplace_back(p.name, std::move(v));
    }
    return args;
}

// ---------------------------------------------------------------- drawing

using Matrix = std::array<float, 16>;  // column-major

Matrix multiply(const Matrix& a, const Matrix& b) {
    Matrix out{};
    for (int c = 0; c < 4; ++c) {
        for (int r = 0; r < 4; ++r) {
            float sum = 0.0f;
            for (int k = 0; k < 4; ++k) sum += a[k * 4 + r] * b[c * 4 + k];
            out[c * 4 + r] = sum;
        }
    }
    return out;
}

// The eye circles a target; z is up.
struct Orbit {
    Vec3 target;
    double distance = 80.0;
    double yaw = -0.9;
    double pitch = 0.5;
};

struct EyeFrame {
    Vec3 eye;
    Vec3 back;  // from the target to the eye
    Vec3 right;
    Vec3 up;
};

EyeFrame frameOf(const Orbit& orbit) {
    const double cp = std::cos(orbit.pitch);
    EyeFrame f;
    f.back = {cp * std::cos(orbit.yaw), cp * std::sin(orbit.yaw), std::sin(orbit.pitch)};
    f.eye = orbit.target + f.back * orbit.distance;
    f.right = cross(Vec3{0.0, 0.0, 1.0}, f.back).normalized();
    f.up = cross(f.back, f.right);
    return f;
}

const double kHalfAngle = 0.35;  // half the vertical field of view

Matrix viewProjection(const Orbit& orbit, double aspect) {
    const EyeFrame e = frameOf(orbit);
    const auto f = [](double v) { return static_cast<float>(v); };
    const Matrix view = {f(e.right.x), f(e.up.x), f(e.back.x), 0.0f,
                         f(e.right.y), f(e.up.y), f(e.back.y), 0.0f,
                         f(e.right.z), f(e.up.z), f(e.back.z), 0.0f,
                         f(-dot(e.right, e.eye)), f(-dot(e.up, e.eye)), f(-dot(e.back, e.eye)), 1.0f};
    const double near = orbit.distance / 200.0;
    const double far = orbit.distance * 200.0;
    const double focal = 1.0 / std::tan(kHalfAngle);
    const Matrix projection = {f(focal / aspect), 0.0f, 0.0f, 0.0f,
                               0.0f, f(focal), 0.0f, 0.0f,
                               0.0f, 0.0f, f((far + near) / (near - far)), -1.0f,
                               0.0f, 0.0f, f(2.0 * far * near / (near - far)), 0.0f};
    return multiply(projection, view);
}

// The OpenGL side: shaded triangles and thin lines, nine floats a vertex
// (position, normal, colour).
class Painter {
public:
    void start() {
        const char* vertex = R"(#version 150
            in vec3 position; in vec3 normal; in vec3 color;
            uniform mat4 viewProj; uniform vec3 toEye; uniform float lit;
            out vec3 shade;
            void main() {
                float d = abs(dot(normalize(normal + vec3(1e-9)), toEye));
                shade = color * mix(1.0, 0.42 + 0.58 * d, lit);
                gl_Position = viewProj * vec4(position, 1.0);
            })";
        const char* fragment = R"(#version 150
            in vec3 shade; out vec4 pixel;
            void main() { pixel = vec4(shade, 1.0); })";
        program_ = glCreateProgram();
        glAttachShader(program_, compile(GL_VERTEX_SHADER, vertex));
        glAttachShader(program_, compile(GL_FRAGMENT_SHADER, fragment));
        glBindAttribLocation(program_, 0, "position");
        glBindAttribLocation(program_, 1, "normal");
        glBindAttribLocation(program_, 2, "color");
        glLinkProgram(program_);
        GLint linked = 0;
        glGetProgramiv(program_, GL_LINK_STATUS, &linked);
        if (!linked) throw std::runtime_error("the shader program does not link");
        glGenVertexArrays(2, vao_);
        glGenBuffers(2, vbo_);
        for (int k = 0; k < 2; ++k) {
            glBindVertexArray(vao_[k]);
            glBindBuffer(GL_ARRAY_BUFFER, vbo_[k]);
            for (GLuint a = 0; a < 3; ++a) {
                glEnableVertexAttribArray(a);
                glVertexAttribPointer(a, 3, GL_FLOAT, GL_FALSE, 9 * sizeof(float),
                                      reinterpret_cast<const void*>(a * 3 * sizeof(float)));
            }
        }
        glBindVertexArray(0);
    }

    void load(const std::vector<float>& triangles, const std::vector<float>& lines) {
        const std::vector<float>* data[2] = {&triangles, &lines};
        for (int k = 0; k < 2; ++k) {
            glBindBuffer(GL_ARRAY_BUFFER, vbo_[k]);
            glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(data[k]->size() * sizeof(float)),
                         data[k]->empty() ? nullptr : data[k]->data(), GL_STATIC_DRAW);
            count_[k] = static_cast<GLsizei>(data[k]->size() / 9);
        }
    }

    void draw(const Matrix& viewProj, const Vec3& toEye) {
        glUseProgram(program_);
        glUniformMatrix4fv(glGetUniformLocation(program_, "viewProj"), 1, GL_FALSE, viewProj.data());
        glUniform3f(glGetUniformLocation(program_, "toEye"), static_cast<float>(toEye.x),
                    static_cast<float>(toEye.y), static_cast<float>(toEye.z));
        const GLint lit = glGetUniformLocation(program_, "lit");
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);
        glDisable(GL_BLEND);
        glDisable(GL_CULL_FACE);
        glEnable(GL_POLYGON_OFFSET_FILL);
        glPolygonOffset(1.0f, 1.0f);
        glUniform1f(lit, 1.0f);
        glBindVertexArray(vao_[0]);
        glDrawArrays(GL_TRIANGLES, 0, count_[0]);
        glDisable(GL_POLYGON_OFFSET_FILL);
        glUniform1f(lit, 0.0f);
        glBindVertexArray(vao_[1]);
        glDrawArrays(GL_LINES, 0, count_[1]);
        glBindVertexArray(0);
        glDisable(GL_DEPTH_TEST);
    }

private:
    static GLuint compile(GLenum type, const char* source) {
        const GLuint shader = glCreateShader(type);
        glShaderSource(shader, 1, &source, nullptr);
        glCompileShader(shader);
        GLint ok = 0;
        glGetShaderiv(shader, GL_COMPILE_STATUS, &ok);
        if (!ok) {
            char log[1024] = "";
            glGetShaderInfoLog(shader, sizeof(log), nullptr, log);
            throw std::runtime_error(std::string("shader: ") + log);
        }
        return shader;
    }

    GLuint program_ = 0;
    GLuint vao_[2] = {0, 0};
    GLuint vbo_[2] = {0, 0};
    GLsizei count_[2] = {0, 0};
};

// ---------------------------------------------------------------- the window's state

struct ShownTriangle {
    Vec3 a, b, c;
    int item = 0;
    int face = -1;
};

struct ShownEdge {
    const std::vector<Vec3>* points = nullptr;
    int item = 0;
    int edge = 0;
};

struct Rect {
    float x = 0, y = 0, w = 1, h = 1;
    bool holds(const ImVec2& p) const { return p.x >= x && p.x < x + w && p.y >= y && p.y < y + h; }
};

std::string lowered(std::string s) {
    for (char& c : s) {
        if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
    }
    return s;
}

struct App {
    Doc doc;
    std::vector<Doc> undo;
    std::vector<Doc> redo;
    int active = 0;
    std::set<int> faces;
    std::set<int> edges;
    std::set<int> hidden;
    std::string message = "就绪：在右边选一个操作开始，例如“基本体 → 长方体”";
    bool failed = false;
    std::vector<FormGroup> groups = loadOperations();
    std::string search;
    std::string reveal;  // the operation whose form is opened once
    bool showEdges = true;
    bool showGrid = true;
    bool showWire = false;
    bool quit = false;

    Orbit orbit;
    Rect area;  // where the model is drawn, in window points
    Matrix viewProj{};
    std::vector<ShownTriangle> triangles;
    std::vector<ShownEdge> shownEdges;
    std::vector<float> triangleData;
    std::vector<float> lineData;
    bool stale = true;    // the lists above no longer match the document
    bool loaded = false;  // ... and have been handed to OpenGL
    int dragging = -1;
    bool panning = false;
    float moved = 0.0f;

    // ---- the document

    Item* current() { return doc.find(active); }

    void say(const std::string& text, bool error = false) {
        message = text;
        failed = error;
    }

    // Runs one operation on a copy of the document: a failure changes nothing.
    bool execute(const std::string& op, const Json& args) {
        Request r;
        r.op = op;
        r.item = active;
        r.edges.assign(edges.begin(), edges.end());
        r.faces.assign(faces.begin(), faces.end());
        r.args.args = &args;
        try {
            const bool wasEmpty = doc.items.empty();
            Doc next = doc;
            const Outcome out = run(next, r);
            if (!out.selects && op.rfind("export", 0) != 0) {
                undo.push_back(std::move(doc));
                if (undo.size() > 40) undo.erase(undo.begin());
                redo.clear();
                doc = std::move(next);
                faces.clear();  // the numbering may have changed
                edges.clear();
            }
            if (out.selects) {
                faces = std::set<int>(out.faces.begin(), out.faces.end());
                edges = std::set<int>(out.edges.begin(), out.edges.end());
            }
            if (out.active) active = out.active;
            settle();
            if (wasEmpty && !doc.items.empty()) fit();
            say(out.message.empty() ? "完成" : out.message);
            return true;
        } catch (const std::exception& e) {
            say(e.what(), true);
            return false;
        }
    }

    void stepBack(bool forward) {
        std::vector<Doc>& from = forward ? redo : undo;
        std::vector<Doc>& to = forward ? undo : redo;
        if (from.empty()) return say(forward ? "没有可重做的操作" : "没有可撤销的操作", true);
        to.push_back(std::move(doc));
        doc = std::move(from.back());
        from.pop_back();
        faces.clear();
        edges.clear();
        settle();
        say(forward ? "已重做" : "已撤销");
    }

    // After the document changed: a current object that exists, fresh lists.
    void settle() {
        if (!current()) active = doc.items.empty() ? 0 : doc.items.back().id;
        for (auto it = hidden.begin(); it != hidden.end();) {
            it = doc.find(*it) ? std::next(it) : hidden.erase(it);
        }
        stale = true;
    }

    void activate(int id) {
        if (active != id) {
            active = id;
            faces.clear();
            edges.clear();
        }
        stale = true;
    }

    static void pick(std::set<int>& set, int index, bool more) {
        if (more) {
            if (!set.erase(index)) set.insert(index);
            return;
        }
        const bool only = set.size() == 1 && set.count(index);
        set.clear();
        if (!only) set.insert(index);
    }

    void open(const std::string& path) {
        const std::string ext = lowered(std::filesystem::path(path).extension().string());
        Json args;
        args.kind = Json::Obj;
        args.fields.emplace_back("path", textValue(path));
        if (ext == ".step" || ext == ".stp") {
            execute("importStep", args);
        } else if (ext == ".stl") {
            execute("importStl", args);
        } else {
            say("只能读 .step / .stp / .stl 文件: " + path, true);
        }
    }

    // ---- what is drawn

    static void vertex(std::vector<float>& into, const Vec3& p, const Vec3& n, const float* c) {
        for (const double v : {p.x, p.y, p.z, n.x, n.y, n.z}) into.push_back(static_cast<float>(v));
        into.insert(into.end(), c, c + 3);
    }
    static void segment(std::vector<float>& into, const Vec3& p, const Vec3& q, const float* c) {
        vertex(into, p, Vec3{}, c);
        vertex(into, q, Vec3{}, c);
    }

    void bounds(Vec3& lo, Vec3& hi) const {
        lo = {1e300, 1e300, 1e300};
        hi = {-1e300, -1e300, -1e300};
        for (const ShownTriangle& t : triangles) {
            for (const Vec3* p : {&t.a, &t.b, &t.c}) {
                lo = {std::min(lo.x, p->x), std::min(lo.y, p->y), std::min(lo.z, p->z)};
                hi = {std::max(hi.x, p->x), std::max(hi.y, p->y), std::max(hi.z, p->z)};
            }
        }
        if (triangles.empty()) {
            lo = {-10.0, -10.0, -10.0};
            hi = {10.0, 10.0, 10.0};
        }
    }

    double gridSize() const {
        Vec3 lo, hi;
        bounds(lo, hi);
        const double reach =
            1.3 * std::max({std::abs(lo.x), std::abs(lo.y), std::abs(hi.x), std::abs(hi.y), 1.0});
        const double power = std::pow(10.0, std::floor(std::log10(reach)));
        return std::ceil(reach / power) * power;
    }

    void rebuild() {
        static const float kPalette[6][3] = {{0.56f, 0.68f, 0.86f}, {0.62f, 0.80f, 0.66f},
                                             {0.86f, 0.74f, 0.55f}, {0.74f, 0.66f, 0.86f},
                                             {0.56f, 0.80f, 0.82f}, {0.86f, 0.64f, 0.66f}};
        static const float kMesh[3] = {0.72f, 0.74f, 0.78f};
        static const float kPicked[3] = {0.98f, 0.60f, 0.10f};
        static const float kWire[3] = {0.35f, 0.40f, 0.48f};
        static const float kSharp[3] = {0.10f, 0.13f, 0.18f};
        static const float kSmooth[3] = {0.45f, 0.50f, 0.58f};
        static const float kGrid[3] = {0.70f, 0.74f, 0.80f};

        triangles.clear();
        shownEdges.clear();
        triangleData.clear();
        lineData.clear();
        for (std::size_t n = 0; n < doc.items.size(); ++n) {
            Item& item = doc.items[n];
            if (!item.view) item.view = makeView(item, doc.segments);
            if (hidden.count(item.id)) continue;
            const View& view = *item.view;
            const bool isActive = item.id == active;
            const float* base = item.exact ? kPalette[n % 6] : kMesh;
            float tint[3];
            for (int k = 0; k < 3; ++k) tint[k] = isActive ? base[k] : 0.55f * base[k] + 0.38f;
            for (std::size_t f = 0; f < view.faces.size(); ++f) {
                const int index = item.exact ? static_cast<int>(f) : -1;
                const float* color = isActive && item.exact && faces.count(index) ? kPicked : tint;
                const std::vector<Vec3>& points = view.faces[f];
                for (std::size_t i = 0; i + 2 < points.size(); i += 3) {
                    const Vec3& a = points[i];
                    const Vec3& b = points[i + 1];
                    const Vec3& c = points[i + 2];
                    const Vec3 normal = cross(b - a, c - a);
                    vertex(triangleData, a, normal, color);
                    vertex(triangleData, b, normal, color);
                    vertex(triangleData, c, normal, color);
                    triangles.push_back({a, b, c, item.id, index});
                    if (showWire) {
                        segment(lineData, a, b, kWire);
                        segment(lineData, b, c, kWire);
                        segment(lineData, c, a, kWire);
                    }
                }
            }
            if (!showEdges) continue;
            for (std::size_t e = 0; e < view.edges.size(); ++e) {
                const View::Edge& edge = view.edges[e];
                for (std::size_t i = 0; i + 1 < edge.points.size(); ++i) {
                    segment(lineData, edge.points[i], edge.points[i + 1], edge.sharp ? kSharp : kSmooth);
                }
                shownEdges.push_back({&edge.points, item.id, static_cast<int>(e)});
            }
        }
        if (showGrid) {
            const double size = gridSize();
            const double step = size / 10.0;
            for (int i = -10; i <= 10; ++i) {
                segment(lineData, {i * step, -size, 0.0}, {i * step, size, 0.0}, kGrid);
                segment(lineData, {-size, i * step, 0.0}, {size, i * step, 0.0}, kGrid);
            }
        }
        stale = false;
        loaded = false;
    }

    void fit() {
        if (stale) rebuild();
        Vec3 lo, hi;
        bounds(lo, hi);
        orbit.target = (lo + hi) * 0.5;
        orbit.distance = std::max(1e-3, (hi - lo).length()) * 1.5;
    }

    void look(double yaw, double pitch) {
        orbit.yaw = yaw;
        orbit.pitch = pitch;
    }

    // ---- picking

    bool project(const Vec3& p, ImVec2& out) const {
        const Matrix& m = viewProj;
        const double x = m[0] * p.x + m[4] * p.y + m[8] * p.z + m[12];
        const double y = m[1] * p.x + m[5] * p.y + m[9] * p.z + m[13];
        const double w = m[3] * p.x + m[7] * p.y + m[11] * p.z + m[15];
        if (w <= 1e-9) return false;
        out = ImVec2(area.x + static_cast<float>(x / w * 0.5 + 0.5) * area.w,
                     area.y + static_cast<float>(0.5 - y / w * 0.5) * area.h);
        return true;
    }

    // What is under a point of the window: an edge near it, else the face.
    bool hit(const ImVec2& at, int& item, int& face, int& edge) const {
        const EyeFrame e = frameOf(orbit);
        const double focal = 1.0 / std::tan(kHalfAngle);
        const double sx = ((at.x - area.x) / area.w * 2.0 - 1.0) * (area.w / area.h) / focal;
        const double sy = (1.0 - (at.y - area.y) / area.h * 2.0) / focal;
        const Vec3 dir = (e.right * sx + e.up * sy - e.back).normalized();

        const ShownTriangle* nearest = nullptr;
        double nearestAt = 1e300;
        for (const ShownTriangle& t : triangles) {
            const Vec3 e1 = t.b - t.a;
            const Vec3 e2 = t.c - t.a;
            const Vec3 p = cross(dir, e2);
            const double det = dot(e1, p);
            if (std::abs(det) < 1e-14) continue;
            const Vec3 s = e.eye - t.a;
            const double u = dot(s, p) / det;
            if (u < 0.0 || u > 1.0) continue;
            const Vec3 q = cross(s, e1);
            const double v = dot(dir, q) / det;
            if (v < 0.0 || u + v > 1.0) continue;
            const double d = dot(e2, q) / det;
            if (d > 0.0 && d < nearestAt) {
                nearestAt = d;
                nearest = &t;
            }
        }
        const ShownEdge* line = nullptr;
        double best = 7.0;  // points of the window
        for (const ShownEdge& shown : shownEdges) {
            const std::vector<Vec3>& points = *shown.points;
            for (std::size_t i = 0; i + 1 < points.size(); ++i) {
                ImVec2 a, b;
                if (!project(points[i], a) || !project(points[i + 1], b)) continue;
                const double dx = b.x - a.x;
                const double dy = b.y - a.y;
                const double len = dx * dx + dy * dy;
                const double k = len > 0.0
                    ? std::clamp(((at.x - a.x) * dx + (at.y - a.y) * dy) / len, 0.0, 1.0) : 0.0;
                const double distance = std::hypot(at.x - a.x - k * dx, at.y - a.y - k * dy);
                if (distance >= best) continue;
                const double depth = dot(lerp(points[i], points[i + 1], k) - e.eye, dir);
                if (depth > nearestAt + orbit.distance * 0.01) continue;  // behind what is seen
                best = distance;
                line = &shown;
            }
        }
        item = line ? line->item : nearest ? nearest->item : 0;
        edge = line ? line->edge : -1;
        face = !line && nearest ? nearest->face : -1;
        return line || nearest;
    }

    void click(const ImVec2& at, bool more) {
        int item = 0, face = -1, edge = -1;
        if (!hit(at, item, face, edge)) {
            if (!more) {
                faces.clear();
                edges.clear();
            }
        } else {
            if (item != active) activate(item);
            if (edge >= 0) {
                if (!more) faces.clear();
                pick(edges, edge, more);
            } else if (face >= 0) {
                if (!more) edges.clear();
                pick(faces, face, more);
            }
        }
        stale = true;
    }

    // ---- panels

    static const ImGuiWindowFlags kPanel = ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize |
                                           ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoTitleBar |
                                           ImGuiWindowFlags_NoSavedSettings |
                                           ImGuiWindowFlags_NoBringToFrontOnFocus;

    // A row of a list: the text on the left, a grey note on the right.
    static bool row(const char* text, const char* note, bool selected) {
        const float left = ImGui::GetCursorPosX();
        const float width = ImGui::GetContentRegionAvail().x;
        const bool clicked = ImGui::Selectable(text, selected, ImGuiSelectableFlags_AllowOverlap);
        ImGui::SameLine(left + width - ImGui::CalcTextSize(note).x - 4.0f);
        ImGui::TextDisabled("%s", note);
        return clicked;
    }

    void menu() {
        if (!ImGui::BeginMainMenuBar()) return;
        if (ImGui::BeginMenu("文件")) {
            ImGui::TextDisabled("读入: 把 .step / .stl 文件拖进窗口,");
            ImGui::TextDisabled("或用右边“文件”组里按路径读写的操作");
            ImGui::Separator();
            if (ImGui::MenuItem("退出")) quit = true;
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("编辑")) {
            if (ImGui::MenuItem("撤销", "Ctrl+Z", false, !undo.empty())) stepBack(false);
            if (ImGui::MenuItem("重做", "Ctrl+Shift+Z", false, !redo.empty())) stepBack(true);
            ImGui::Separator();
            if (ImGui::MenuItem("取消选择", "Esc")) {
                faces.clear();
                edges.clear();
                stale = true;
            }
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("视图")) {
            if (ImGui::MenuItem("适应窗口", "F")) fit();
            if (ImGui::MenuItem("轴测")) look(-0.9, 0.5);
            if (ImGui::MenuItem("前")) look(-kPi / 2.0, 0.0);
            if (ImGui::MenuItem("上")) look(-kPi / 2.0, 1.55);
            if (ImGui::MenuItem("右")) look(0.0, 0.0);
            ImGui::Separator();
            if (ImGui::MenuItem("显示棱", nullptr, &showEdges)) stale = true;
            if (ImGui::MenuItem("网格与坐标轴", nullptr, &showGrid)) stale = true;
            if (ImGui::MenuItem("三角形线框", nullptr, &showWire)) stale = true;
            ImGui::EndMenu();
        }
        ImGui::EndMainMenuBar();
    }

    void leftPanel(float x, float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(x, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::Begin("对象", nullptr, kPanel);
        const ImVec4 good(0.10f, 0.50f, 0.22f, 1.0f);
        const ImVec4 wrong(0.81f, 0.13f, 0.18f, 1.0f);
        const bool more = ImGui::GetIO().KeyShift || ImGui::GetIO().KeyCtrl || ImGui::GetIO().KeySuper;
        const float line = ImGui::GetTextLineHeightWithSpacing();

        ImGui::SeparatorText(("对象  " + std::to_string(doc.items.size())).c_str());
        ImGui::BeginChild("items", ImVec2(0, line * 6.0f), ImGuiChildFlags_Borders);
        if (doc.items.empty()) ImGui::TextDisabled("还没有对象: 在右边选一个操作创建");
        int toActivate = 0;
        for (const Item& item : doc.items) {
            ImGui::PushID(item.id);
            bool visible = !hidden.count(item.id);
            if (ImGui::Checkbox("##shown", &visible)) {
                if (visible) {
                    hidden.erase(item.id);
                } else {
                    hidden.insert(item.id);
                }
                stale = true;
            }
            ImGui::SetItemTooltip("显示 / 隐藏");
            ImGui::SameLine();
            const bool ok = item.view && item.view->ok;
            ImGui::TextColored(ok ? good : wrong, ok ? "●" : "×");
            ImGui::SetItemTooltip("%s", ok ? "合法的闭合体" : "不是合法的闭合体");
            ImGui::SameLine();
            const char* kind = !item.exact ? "网格" : item.view && item.view->splines ? "NURBS" : "B-Rep";
            if (row(item.name.c_str(), kind, item.id == active)) toActivate = item.id;
            ImGui::PopID();
        }
        ImGui::EndChild();
        if (toActivate) activate(toActivate);

        const Item* item = current();
        const View* view = item && item->view ? item->view.get() : nullptr;
        const bool exact = item && item->exact && view;
        char title[96];
        std::snprintf(title, sizeof(title), exact ? "面  %zu / %zu" : "面", faces.size(),
                      exact ? item->body.faces.size() : std::size_t{0});
        ImGui::SeparatorText(title);
        ImGui::BeginChild("faces", ImVec2(0, line * 8.0f), ImGuiChildFlags_Borders);
        if (!exact) ImGui::TextDisabled(item ? "网格没有带名称的面" : "—");
        for (std::size_t f = 0; exact && f < item->body.faces.size(); ++f) {
            const brep::Face& face = item->body.faces[f];
            char text[160];
            std::snprintf(text, sizeof(text), "#%zu  %s##f%zu", f,
                          face.name.empty() ? "(未命名)" : face.name.c_str(), f);
            if (row(text, surfaceLabel(face.surface.type), faces.count(static_cast<int>(f)) > 0)) {
                if (!more) edges.clear();
                pick(faces, static_cast<int>(f), more);
                stale = true;
            }
        }
        ImGui::EndChild();

        std::snprintf(title, sizeof(title), exact ? "棱  %zu / %zu" : "棱", edges.size(),
                      exact ? view->edges.size() : std::size_t{0});
        ImGui::SeparatorText(title);
        ImGui::BeginChild("edges", ImVec2(0, line * 8.0f), ImGuiChildFlags_Borders);
        if (!exact) ImGui::TextDisabled(item ? "网格没有棱" : "—");
        for (std::size_t e = 0; exact && e < view->edges.size(); ++e) {
            char text[96];
            std::snprintf(text, sizeof(text), "#%zu  %s##e%zu", e, view->edges[e].type, e);
            if (row(text, view->edges[e].sharp ? "尖棱" : "光滑", edges.count(static_cast<int>(e)) > 0)) {
                if (!more) faces.clear();
                pick(edges, static_cast<int>(e), more);
                stale = true;
            }
        }
        ImGui::EndChild();

        ImGui::SeparatorText("检查与质量属性");
        if (!view) {
            ImGui::TextWrapped("选中一个对象后, 这里显示拓扑检查 (validate) 和质量属性 (massProperties)。");
        } else if (ImGui::BeginTable("info", 2, ImGuiTableFlags_SizingFixedFit)) {
            const auto put = [](const char* key, const char* format, ...) IM_FMTARGS(3) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::TextDisabled("%s", key);
                ImGui::TableNextColumn();
                va_list args;
                va_start(args, format);
                ImGui::TextWrappedV(format, args);
                va_end(args);
            };
            ImGui::TableSetupColumn("key", ImGuiTableColumnFlags_WidthFixed);
            ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch);
            put("名称", "%s", item->name.c_str());
            if (item->exact) {
                const brep::Report& r = view->report;
                put("检查", "%s", view->ok ? "合法的闭合实体" : "不合法");
                put("拓扑", "%zu 面 · %zu 棱 · %zu 顶点 · %zu 环", r.faces, r.edges, r.vertices, r.loops);
                if (r.genus < 0) {
                    put("壳 / 亏格", "%zu / —", r.shells);
                } else {
                    put("壳 / 亏格", "%zu / %d", r.shells, r.genus);
                }
            } else {
                const MeshReport& r = view->mesh;
                if (view->ok) {
                    put("检查", "水密网格");
                } else {
                    put("检查", "有开口 (%zu 条边界边, %zu 条非流形边)", r.boundaryEdges, r.nonManifoldEdges);
                }
                put("三角形", "%zu", r.triangles);
                put("块 / 亏格", "%d / %d", r.components, r.genus);
            }
            if (view->hasMass) {
                const MassProperties& m = view->mass;
                put("体积", "%.9g", m.volume);
                put("表面积", "%.9g", m.surfaceArea);
                put("质心", "%.6g, %.6g, %.6g", m.centroid.x, m.centroid.y, m.centroid.z);
                put("惯量 xx yy zz", "%.7g, %.7g, %.7g", m.inertia.xx, m.inertia.yy, m.inertia.zz);
                put("惯量 xy xz yz", "%.7g, %.7g, %.7g", m.inertia.xy, m.inertia.xz, m.inertia.yz);
            }
            ImGui::EndTable();
            for (const std::string& problem : view->problems) {
                ImGui::PushStyleColor(ImGuiCol_Text, wrong);
                ImGui::TextWrapped("• %s", problem.c_str());
                ImGui::PopStyleColor();
            }
        }
        ImGui::End();
    }

    void form(FormOp& op) {
        const Item* item = current();
        const bool fits = op.target == "none" ||
                          (item && (op.target == "any" || (op.target == "body") == item->exact));
        if (op.target == "none") {
            ImGui::TextDisabled("新建对象, 不需要先选中");
        } else {
            ImGui::TextDisabled("作用于当前对象:");
            ImGui::SameLine();
            ImGui::TextUnformatted(item ? item->name.c_str() : "(未选)");
            if (!fits) {
                ImGui::TextDisabled("%s", !item ? "先选中一个对象"
                                          : op.target == "body" ? "需要精确实体 (B-Rep)" : "需要网格");
            }
        }
        for (FormParam& p : op.params) {
            ImGui::PushID(p.name.c_str());
            if (p.type != "bool") ImGui::TextDisabled("%s", p.label.c_str());
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (p.type == "num") {
                ImGui::InputDouble("##v", &p.num, 0.0, 0.0, "%.6g");
            } else if (p.type == "int") {
                int whole = static_cast<int>(std::lround(p.num));
                if (ImGui::InputInt("##v", &whole)) p.num = whole;
            } else if (p.type == "vec3") {
                ImGui::InputScalarN("##v", ImGuiDataType_Double, p.vec, 3, nullptr, nullptr, "%.6g");
            } else if (p.type == "text") {
                const int lines = 1 + static_cast<int>(std::count(p.text.begin(), p.text.end(), '\n'));
                const int rows = p.rows ? p.rows : std::clamp(lines, 2, 6);
                ImGui::InputTextMultiline("##v", &p.text,
                                          ImVec2(-FLT_MIN, ImGui::GetTextLineHeight() * (rows + 0.8f)));
            } else if (p.type == "line") {
                ImGui::InputText("##v", &p.text);
            } else if (p.type == "bool") {
                ImGui::Checkbox(p.label.c_str(), &p.flag);
            } else if (p.type == "item") {
                const bool wantsExact = op.target != "mesh";
                const Item* chosen = nullptr;
                for (const Item& other : doc.items) {
                    if (other.id == active || other.exact != wantsExact) continue;
                    if (!chosen || other.id == p.item) chosen = &other;
                }
                p.item = chosen ? chosen->id : 0;
                if (ImGui::BeginCombo("##v", chosen ? chosen->name.c_str()
                                                    : wantsExact ? "(没有别的实体)" : "(没有别的网格)")) {
                    for (const Item& other : doc.items) {
                        if (other.id == active || other.exact != wantsExact) continue;
                        if (ImGui::Selectable(other.name.c_str(), other.id == p.item)) p.item = other.id;
                    }
                    ImGui::EndCombo();
                }
            } else {
                const bool wantsEdges = p.type == "edges";
                const std::set<int>& chosen = wantsEdges ? edges : faces;
                std::string text;
                if (chosen.empty()) {
                    text = wantsEdges ? "未选: 在视图或左边列表里单击棱" : "未选: 在视图或左边列表里单击面";
                } else {
                    text = "已选 " + std::to_string(chosen.size()) + (wantsEdges ? " 条棱:" : " 个面:");
                    for (const int index : chosen) text += " #" + std::to_string(index);
                }
                ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.72f, 0.40f, 0.0f, 1.0f));
                ImGui::TextWrapped("%s", text.c_str());
                ImGui::PopStyleColor();
            }
            ImGui::PopID();
        }
        if (!op.hint.empty()) {
            ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
            ImGui::TextWrapped("%s", op.hint.c_str());
            ImGui::PopStyleColor();
        }
        ImGui::BeginDisabled(!fits);
        ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.12f, 0.44f, 0.92f, 1.0f));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.20f, 0.52f, 0.98f, 1.0f));
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 1.0f, 1.0f, 1.0f));
        if (ImGui::Button(("执行 " + op.label).c_str(), ImVec2(-FLT_MIN, 0))) {
            execute(op.id, argumentsOf(op));
        }
        ImGui::PopStyleColor(3);
        ImGui::EndDisabled();
        ImGui::Spacing();
    }

    void rightPanel(float x, float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(x, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::Begin("操作", nullptr, kPanel);
        ImGui::SetNextItemWidth(-FLT_MIN);
        ImGui::InputTextWithHint("##search", "搜索操作或 API 名称, 例如 圆角 / fillet", &search);
        const std::string wanted = lowered(search);
        for (std::size_t g = 0; g < groups.size(); ++g) {
            FormGroup& group = groups[g];
            const auto shown = [&](const FormOp& op) {
                return wanted.empty() || lowered(op.label).find(wanted) != std::string::npos ||
                       lowered(op.api).find(wanted) != std::string::npos;
            };
            const std::size_t matches = static_cast<std::size_t>(std::count_if(group.ops.begin(), group.ops.end(), shown));
            if (!matches) continue;
            bool holdsRevealed = false;
            for (const FormOp& op : group.ops) holdsRevealed = holdsRevealed || op.id == reveal;
            if (!wanted.empty() || holdsRevealed) ImGui::SetNextItemOpen(true);
            const std::string header = group.name + "  (" + std::to_string(group.ops.size()) + ")###g" + std::to_string(g);
            if (!ImGui::CollapsingHeader(header.c_str(), g == 0 ? ImGuiTreeNodeFlags_DefaultOpen : 0)) continue;
            for (FormOp& op : group.ops) {
                if (!shown(op)) continue;
                if (op.id == reveal) {
                    ImGui::SetNextItemOpen(true);
                    reveal.clear();
                }
                const float left = ImGui::GetCursorPosX();
                const float width = ImGui::GetContentRegionAvail().x;
                const bool open = ImGui::TreeNodeEx(op.id.c_str(), ImGuiTreeNodeFlags_SpanAvailWidth |
                                                    ImGuiTreeNodeFlags_AllowOverlap, "%s", op.label.c_str());
                ImGui::SameLine(left + width - ImGui::CalcTextSize(op.api.c_str()).x - 4.0f);
                ImGui::TextDisabled("%s", op.api.c_str());
                if (open) {
                    form(op);
                    ImGui::TreePop();
                }
            }
        }
        ImGui::End();
    }

    void statusBar(float y, float w, float h, std::size_t count) {
        ImGui::SetNextWindowPos(ImVec2(0, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(10.0f, 4.0f));
        ImGui::Begin("状态", nullptr, kPanel | ImGuiWindowFlags_NoScrollbar);
        const std::string note = std::to_string(count) + " 项操作";
        const float right = w - ImGui::CalcTextSize(note.c_str()).x - 12.0f;
        if (failed) ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.81f, 0.13f, 0.18f, 1.0f));
        ImGui::TextUnformatted(message.c_str());
        if (failed) ImGui::PopStyleColor();
        ImGui::SetItemTooltip("%s", message.c_str());
        ImGui::SameLine(right);
        ImGui::TextDisabled("%s", note.c_str());
        ImGui::End();
        ImGui::PopStyleVar();
    }

    // The mouse over the model: turn, move, zoom, pick.
    void steer() {
        const ImGuiIO& io = ImGui::GetIO();
        const bool inside = area.holds(io.MousePos) && !io.WantCaptureMouse;
        if (dragging < 0 && inside) {
            for (int button = 0; button < 3; ++button) {
                if (ImGui::IsMouseClicked(button)) {
                    dragging = button;
                    panning = button != 0 || io.KeyShift;
                    moved = 0.0f;
                }
            }
        }
        if (dragging >= 0) {
            if (ImGui::IsMouseDown(dragging)) {
                moved += std::abs(io.MouseDelta.x) + std::abs(io.MouseDelta.y);
                if (moved >= 4.0f && panning) {
                    const EyeFrame e = frameOf(orbit);
                    const double k = orbit.distance * 2.0 * std::tan(kHalfAngle) / std::max(1.0f, area.h);
                    orbit.target = orbit.target - e.right * (io.MouseDelta.x * k) + e.up * (io.MouseDelta.y * k);
                } else if (moved >= 4.0f) {
                    orbit.yaw -= io.MouseDelta.x * 0.008;
                    orbit.pitch = std::clamp(orbit.pitch + io.MouseDelta.y * 0.008, -1.55, 1.55);
                }
            } else {
                if (moved < 4.0f && dragging == 0) click(io.MousePos, io.KeyShift || io.KeyCtrl || io.KeySuper);
                dragging = -1;
            }
        }
        if (inside && io.MouseWheel != 0.0f) orbit.distance *= std::exp(-io.MouseWheel * 0.12);
        if (!io.WantTextInput) {
            if (ImGui::IsKeyPressed(ImGuiKey_Escape)) {
                faces.clear();
                edges.clear();
                stale = true;
            }
            if (ImGui::IsKeyPressed(ImGuiKey_F, false) && !io.KeyCtrl && !io.KeySuper) fit();
        }
        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z, ImGuiInputFlags_RouteGlobal)) {
            stepBack(true);
        } else if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_Z, ImGuiInputFlags_RouteGlobal)) {
            stepBack(false);
        }
    }

    // Drawn over the model: the axes, the chosen edges (thicker than OpenGL
    // lines can be) and a line of help.
    void overlay() {
        ImDrawList* draw = ImGui::GetBackgroundDrawList();
        draw->PushClipRect(ImVec2(area.x, area.y), ImVec2(area.x + area.w, area.y + area.h), true);
        const auto line = [&](const Vec3& p, const Vec3& q, ImU32 color, float thickness) {
            ImVec2 a, b;
            if (project(p, a) && project(q, b)) draw->AddLine(a, b, color, thickness);
        };
        if (showGrid) {
            const double reach = gridSize() * 0.5;
            line({}, {reach, 0.0, 0.0}, IM_COL32(217, 38, 38, 255), 1.5f);
            line({}, {0.0, reach, 0.0}, IM_COL32(38, 153, 38, 255), 1.5f);
            line({}, {0.0, 0.0, reach}, IM_COL32(38, 77, 230, 255), 1.5f);
        }
        const Item* item = current();
        if (item && item->exact && item->view && showEdges && !hidden.count(item->id)) {
            for (const int e : edges) {
                if (e < 0 || static_cast<std::size_t>(e) >= item->view->edges.size()) continue;
                const std::vector<Vec3>& points = item->view->edges[static_cast<std::size_t>(e)].points;
                for (std::size_t i = 0; i + 1 < points.size(); ++i) {
                    line(points[i], points[i + 1], IM_COL32(255, 60, 10, 255), 3.0f);
                }
            }
        }
        const char* help = "左键旋转 · 右键平移 · 滚轮缩放 · 单击选面/棱 · Shift 多选 · Esc 取消 · F 适应窗口";
        const ImVec2 size = ImGui::CalcTextSize(help);
        const ImVec2 at(area.x + 10.0f, area.y + area.h - size.y - 12.0f);
        draw->AddRectFilled(ImVec2(at.x - 6.0f, at.y - 3.0f), ImVec2(at.x + size.x + 6.0f, at.y + size.y + 3.0f),
                            IM_COL32(255, 255, 255, 180), 4.0f);
        draw->AddText(at, IM_COL32(75, 86, 102, 255), help);
        draw->PopClipRect();
    }

    // One frame of the panels; the model is drawn afterwards by paint().
    void frame() {
        const ImGuiIO& io = ImGui::GetIO();
        if (stale) rebuild();  // also makes what the lists show
        menu();
        const float top = ImGui::GetFrameHeight();
        const float bottom = ImGui::GetFrameHeight() + 6.0f;
        const float left = std::min(300.0f, io.DisplaySize.x * 0.3f);
        const float right = std::min(350.0f, io.DisplaySize.x * 0.3f);
        const float height = std::max(1.0f, io.DisplaySize.y - top - bottom);
        area = {left, top, std::max(1.0f, io.DisplaySize.x - left - right), height};
        std::size_t count = 0;
        for (const FormGroup& group : groups) count += group.ops.size();
        leftPanel(0.0f, top, left, height);
        rightPanel(io.DisplaySize.x - right, top, right, height);
        statusBar(top + height, io.DisplaySize.x, bottom, count);
        steer();
        if (stale) rebuild();
        viewProj = viewProjection(orbit, area.w / area.h);
        overlay();
    }

    void paint(Painter& painter, float scaleX, float scaleY, float windowHeight) {
        if (!loaded) {
            painter.load(triangleData, lineData);
            loaded = true;
        }
        const GLint x = static_cast<GLint>(area.x * scaleX);
        const GLint y = static_cast<GLint>((windowHeight - area.y - area.h) * scaleY);
        const GLsizei w = static_cast<GLsizei>(area.w * scaleX);
        const GLsizei h = static_cast<GLsizei>(area.h * scaleY);
        glViewport(x, y, w, h);
        glEnable(GL_SCISSOR_TEST);
        glScissor(x, y, w, h);
        glClearColor(0.86f, 0.89f, 0.93f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        const EyeFrame e = frameOf(orbit);
        painter.draw(viewProj, (e.back + e.up * 0.35 + e.right * 0.25).normalized());
        glDisable(GL_SCISSOR_TEST);
    }
};

// ---------------------------------------------------------------- checks without a person

// Runs every operation once with the values its form starts with, on a box
// (or a mesh box) where it needs something to work on; files are written to
// the temporary folder. Then picks a face and an edge the way a click does.
int selfTest() {
    const std::string scratch = std::filesystem::temp_directory_path().string();
    std::vector<FormGroup> groups = loadOperations();
    std::map<std::string, FormOp*> byId;
    for (FormGroup& group : groups) {
        for (FormOp& op : group.ops) byId[op.id] = &op;
    }
    int failures = 0;
    int count = 0;
    for (FormGroup& group : groups) {
        for (FormOp& op : group.ops) {
            App app;
            std::string result;
            const bool writes = op.id.rfind("export", 0) == 0;
            for (FormParam& p : op.params) {
                if (writes && p.name == "path") {
                    p.text = scratch + "/cad_gui_selftest" + std::filesystem::path(p.text).extension().string();
                }
            }
            if (op.target != "none" || writes) {
                const bool mesh = op.target == "mesh";
                for (FormParam& p : op.params) {
                    if (p.type != "item") continue;
                    app.execute(mesh ? "meshSphere" : "sphere", argumentsOf(*byId[mesh ? "meshSphere" : "sphere"]));
                    p.item = app.active;
                }
                app.execute(mesh ? "meshBox" : "box", argumentsOf(*byId[mesh ? "meshBox" : "box"]));
                app.edges = {0};
                app.faces = {op.id == "draft" ? 0 : 5};
            }
            const bool ok = app.execute(op.id, argumentsOf(op));
            app.rebuild();  // also checks that what was made can be shown
            ++count;
            if (!ok) ++failures;
            std::printf("%-16s %-34s %s %s\n", op.id.c_str(), op.api.c_str(), ok ? "ok   " : "ERROR",
                        app.message.c_str());
        }
    }
    std::printf("%d operations, %d refused\n", count, failures);

    App app;
    app.execute("box", argumentsOf(*byId["box"]));
    app.area = {300.0f, 20.0f, 800.0f, 600.0f};
    app.fit();
    app.viewProj = viewProjection(app.orbit, app.area.w / app.area.h);
    ImVec2 at;
    int item = 0, face = -1, edge = -1;
    app.project({3.0, 2.0, 5.0}, at);  // on the top of the box, away from its edges
    app.click(at, false);
    const bool faceOk = app.faces == std::set<int>{5} && app.edges.empty();
    app.rebuild();
    const Item& box = app.doc.items.front();
    int edgesOk = 0, edgesSeen = 0;
    for (std::size_t e = 0; e < box.view->edges.size(); ++e) {
        const std::vector<Vec3>& points = box.view->edges[e].points;
        app.project(lerp(points.front(), points.back(), 0.5), at);
        if (!app.hit(at, item, face, edge) || edge < 0) continue;  // hidden behind the box
        ++edgesSeen;
        if (edge == static_cast<int>(e)) ++edgesOk;
    }
    std::printf("picking: top face %s, %d of %d visible edges\n", faceOk ? "ok" : "WRONG", edgesOk, edgesSeen);
    if (!faceOk || edgesOk != edgesSeen || edgesSeen < 6) ++failures;
    return failures;
}

void saveShot(SDL_Window* window, const std::string& path) {
    int w = 0, h = 0;
    SDL_GL_GetDrawableSize(window, &w, &h);
    std::vector<std::uint8_t> pixels(static_cast<std::size_t>(w) * h * 3);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadBuffer(GL_BACK);
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
    Image image;
    image.width = w;
    image.height = h;
    image.rgb.resize(pixels.size());
    for (int row = 0; row < h; ++row) {
        std::memcpy(&image.rgb[static_cast<std::size_t>(row) * w * 3],
                    &pixels[static_cast<std::size_t>(h - 1 - row) * w * 3], static_cast<std::size_t>(w) * 3);
    }
    writePng(image, path);
}

// A font with Chinese in it, from where the systems keep theirs.
void loadFont() {
    static const char* const kFonts[] = {
        "/System/Library/Fonts/Hiragino Sans GB.ttc",
        "/System/Library/Fonts/PingFang.ttc",
        "/System/Library/Fonts/STHeiti Medium.ttc",
        "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
    };
    ImGuiIO& io = ImGui::GetIO();
    for (const char* path : kFonts) {
        if (std::filesystem::exists(path) && io.Fonts->AddFontFromFileTTF(path, 15.0f)) return;
    }
    std::fprintf(stderr, "cad_gui: no font with Chinese was found; the labels will not be readable\n");
    io.Fonts->AddFontDefault();
}

}  // namespace

int main(int argc, char** argv) {
    std::string shot;
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--selftest") {
            return selfTest() > 2 ? 1 : 0;  // two refuse their example values on purpose
        } else if (arg == "--shot" && i + 1 < argc) {
            shot = argv[++i];
        } else if (arg == "--help" || arg == "-h") {
            std::printf("usage: cad_gui [FILE.step|FILE.stl ...]\n"
                        "       cad_gui --selftest        run every operation once, without a window\n"
                        "       cad_gui --shot FILE.png   draw an example and save the window as a picture\n");
            return 0;
        } else {
            files.push_back(arg);
        }
    }

    SDL_SetMainReady();
    if (SDL_Init(SDL_INIT_VIDEO) != 0) {
        std::fprintf(stderr, "cad_gui: SDL: %s\n", SDL_GetError());
        return 1;
    }
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_FLAGS, SDL_GL_CONTEXT_FORWARD_COMPATIBLE_FLAG);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 2);
    SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
    SDL_GL_SetAttribute(SDL_GL_DEPTH_SIZE, 24);
    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLEBUFFERS, 1);
    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLESAMPLES, 4);
    SDL_SetHint(SDL_HINT_IME_SHOW_UI, "1");
    SDL_Window* window = SDL_CreateWindow("CAD 建模", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 1400, 880,
                                          SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI);
    SDL_GLContext context = window ? SDL_GL_CreateContext(window) : nullptr;
    if (!context) {
        std::fprintf(stderr, "cad_gui: no OpenGL 3.2 window: %s\n", SDL_GetError());
        return 1;
    }
    SDL_GL_MakeCurrent(window, context);
    SDL_GL_SetSwapInterval(1);
    SDL_EventState(SDL_DROPFILE, SDL_ENABLE);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;  // the layout is fixed: nothing to remember
    ImGui::StyleColorsLight();
    ImGuiStyle& style = ImGui::GetStyle();
    style.WindowRounding = 0.0f;
    style.FrameRounding = 4.0f;
    style.WindowBorderSize = 1.0f;
    style.ItemSpacing = ImVec2(8.0f, 5.0f);
    loadFont();
    ImGui_ImplSDL2_InitForOpenGL(window, context);
    ImGui_ImplOpenGL3_Init("#version 150");

    int status = 0;
    try {
        Painter painter;
        painter.start();
        App app;
        for (const std::string& file : files) app.open(file);
        if (!shot.empty()) {
            // An example for the picture: a plate with a hole, one edge rounded.
            const auto arguments = [](const char* text) { const std::string s = text; return JsonParser(s).parse(); };
            app.execute("box", arguments(R"({"size":[20,20,10],"center":[0,0,0]})"));
            app.execute("cylinder", arguments(R"({"radius":4,"height":30})"));
            app.execute("translate", arguments(R"({"by":[0,0,-15]})"));
            app.active = app.doc.items.front().id;
            app.execute("subtract", arguments(("{\"tool\":" + std::to_string(app.doc.items.back().id) + ",\"keep\":false}").c_str()));
            app.edges = {0};
            app.execute("fillet", arguments(R"({"radius":1.5})"));
            app.execute("splineRevolve", arguments(R"({"curve":"interpolate; 0,0,0; 2,0,0.5; 3,0,3; 1.5,0,6; 2,0,8","axisPoint":[0,0,0],"axisDirection":[0,0,1]})"));
            app.activate(app.doc.items.front().id);
            app.faces = {5};
            app.edges = {2, 3};
            app.reveal = "fillet";
            app.fit();
        }

        int quiet = 0;
        for (int frame = 0; !app.quit; ++frame) {
            // Nothing happening: sleep until something does.
            if (quiet > 4 && shot.empty()) SDL_WaitEventTimeout(nullptr, 250);
            SDL_Event event;
            ++quiet;
            while (SDL_PollEvent(&event)) {
                quiet = 0;
                ImGui_ImplSDL2_ProcessEvent(&event);
                if (event.type == SDL_QUIT) app.quit = true;
                if (event.type == SDL_WINDOWEVENT && event.window.event == SDL_WINDOWEVENT_CLOSE) app.quit = true;
                if (event.type == SDL_DROPFILE && event.drop.file) {
                    app.open(event.drop.file);
                    SDL_free(event.drop.file);
                }
            }
            ImGui_ImplOpenGL3_NewFrame();
            ImGui_ImplSDL2_NewFrame();
            ImGui::NewFrame();
            app.frame();
            ImGui::Render();

            int width = 0, height = 0;
            SDL_GL_GetDrawableSize(window, &width, &height);
            glViewport(0, 0, width, height);
            glClearColor(0.96f, 0.96f, 0.97f, 1.0f);
            glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
            app.paint(painter, io.DisplayFramebufferScale.x, io.DisplayFramebufferScale.y, io.DisplaySize.y);
            glViewport(0, 0, width, height);
            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
            if (!shot.empty() && frame == 5) {
                saveShot(window, shot);
                std::printf("cad_gui: wrote %s\n", shot.c_str());
                app.quit = true;
            }
            SDL_GL_SwapWindow(window);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "cad_gui: %s\n", e.what());
        status = 1;
    }

    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImGui::DestroyContext();
    SDL_GL_DeleteContext(context);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return status;
}

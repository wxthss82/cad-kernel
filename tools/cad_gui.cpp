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
#include <unordered_map>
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
    std::vector<std::vector<Vec3>> faces;    // three points a triangle; a mesh is one face
    std::vector<std::vector<Vec3>> normals;  // one at each point of faces, smoothed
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

struct PointHash {
    std::size_t operator()(const Vec3& p) const {
        const std::hash<double> h;
        return h(p.x) ^ (h(p.y) * 1000003u) ^ (h(p.z) * 998244353u);
    }
};

struct SamePoint {
    bool operator()(const Vec3& a, const Vec3& b) const { return a.x == b.x && a.y == b.y && a.z == b.z; }
};

// Normals at the corners of triangles (three points each): the triangles
// that meet at a point share their normals there unless they bend more
// sharply than the crease, so curved faces look smooth and edges stay sharp.
std::vector<Vec3> cornerNormals(const std::vector<Vec3>& points, double crease) {
    const std::size_t count = points.size() / 3;
    std::vector<Vec3> flat(count);
    std::unordered_map<Vec3, std::vector<std::size_t>, PointHash, SamePoint> at;
    at.reserve(points.size());
    for (std::size_t t = 0; t < count; ++t) {
        flat[t] = cross(points[3 * t + 1] - points[3 * t], points[3 * t + 2] - points[3 * t]);
        for (int k = 0; k < 3; ++k) at[points[3 * t + k]].push_back(t);
    }
    std::vector<Vec3> out(points.size());
    for (std::size_t t = 0; t < count; ++t) {
        const double length = flat[t].length();
        const Vec3 own = length > 0.0 ? flat[t] * (1.0 / length) : Vec3{};
        for (int k = 0; k < 3; ++k) {
            Vec3 sum{};
            for (const std::size_t o : at[points[3 * t + k]]) {
                const double lo = flat[o].length();
                if (lo > 0.0 && dot(flat[o], own) >= crease * lo) sum = sum + flat[o];
            }
            out[3 * t + k] = sum.length() > 0.0 ? sum : flat[t];
        }
    }
    return out;
}

std::shared_ptr<const View> makeView(const Item& item, int segments) {
    auto view = std::make_shared<View>();
    if (!item.exact) {
        view->faces.push_back(trianglesOf(item.mesh));
        view->normals.push_back(cornerNormals(view->faces.back(), 0.77));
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
    view->normals.resize(view->faces.size());
    for (std::size_t f = 0; f < view->faces.size(); ++f) view->normals[f] = cornerNormals(view->faces[f], 0.5);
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

// The OpenGL side: a gradient behind the model, shaded triangles lit per
// pixel, thin lines; nine floats a vertex (position, normal, colour).
class Painter {
public:
    void start() {
        const char* vertex = R"(#version 150
            in vec3 position; in vec3 normal; in vec3 color;
            uniform mat4 viewProj; uniform int mode;
            out vec3 vNormal; out vec3 vColor; out vec3 vPos;
            void main() {
                vNormal = normal;
                vColor = color;
                vPos = position;
                gl_Position = mode == 2 ? vec4(position.xy, 0.0, 1.0) : viewProj * vec4(position, 1.0);
            })";
        const char* fragment = R"(#version 150
            in vec3 vNormal; in vec3 vColor; in vec3 vPos; out vec4 pixel;
            uniform int mode; uniform vec3 eye; uniform vec3 keyDir; uniform vec3 fillDir;
            void main() {
                if (mode != 1) { pixel = vec4(vColor, 1.0); return; }
                vec3 n = normalize(vNormal + vec3(1e-12));
                vec3 v = normalize(eye - vPos);
                if (dot(n, v) < 0.0) n = -n;
                float key = max(dot(n, keyDir), 0.0);
                float fill = max(dot(n, fillDir), 0.0);
                float sky = 0.5 + 0.5 * n.z;
                vec3 ambient = mix(vec3(0.17, 0.18, 0.21), vec3(0.36, 0.39, 0.44), sky);
                vec3 h = normalize(keyDir + v);
                float spec = pow(max(dot(n, h), 0.0), 56.0) * 0.26;
                float rim = pow(1.0 - max(dot(n, v), 0.0), 3.0) * 0.20;
                vec3 c = vColor * (ambient + key * vec3(0.80, 0.77, 0.72) + fill * vec3(0.20, 0.24, 0.30))
                       + vec3(spec) + rim * vec3(0.45, 0.58, 0.85);
                pixel = vec4(c, 1.0);
            })";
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
        glGenVertexArrays(3, vao_);
        glGenBuffers(3, vbo_);
        for (int k = 0; k < 3; ++k) {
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

    void draw(const Matrix& viewProj, const Vec3& eye, const Vec3& key, const Vec3& fill, const float* top,
              const float* bottom) {
        glUseProgram(program_);
        const auto at = [&](const char* name) { return glGetUniformLocation(program_, name); };
        const auto put = [&](const char* name, const Vec3& v) {
            glUniform3f(at(name), static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z));
        };
        glUniformMatrix4fv(at("viewProj"), 1, GL_FALSE, viewProj.data());
        put("eye", eye);
        put("keyDir", key);
        put("fillDir", fill);
        const GLint mode = at("mode");

        // the background: a quad over the whole view, lighter at the top
        static const float kCorners[6][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, -1}, {1, 1}, {-1, 1}};
        std::vector<float> back;
        for (const auto& q : kCorners) {
            const float* c = q[1] > 0.0f ? top : bottom;
            back.insert(back.end(), {q[0], q[1], 0.0f, 0.0f, 0.0f, 0.0f, c[0], c[1], c[2]});
        }
        glBindBuffer(GL_ARRAY_BUFFER, vbo_[2]);
        glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(back.size() * sizeof(float)), back.data(),
                     GL_STREAM_DRAW);
        glDisable(GL_DEPTH_TEST);
        glDisable(GL_BLEND);
        glDisable(GL_CULL_FACE);
        glUniform1i(mode, 2);
        glBindVertexArray(vao_[2]);
        glDrawArrays(GL_TRIANGLES, 0, 6);

        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);
        glEnable(GL_POLYGON_OFFSET_FILL);
        glPolygonOffset(1.0f, 1.0f);
        glUniform1i(mode, 1);
        glBindVertexArray(vao_[0]);
        glDrawArrays(GL_TRIANGLES, 0, count_[0]);
        glDisable(GL_POLYGON_OFFSET_FILL);
        glUniform1i(mode, 0);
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
    GLuint vao_[3] = {0, 0, 0};
    GLuint vbo_[3] = {0, 0, 0};
    GLsizei count_[2] = {0, 0};
};

// ---------------------------------------------------------------- the look

ImVec4 rgba(int r, int g, int b, float a = 1.0f) { return ImVec4(r / 255.0f, g / 255.0f, b / 255.0f, a); }

ImU32 col32(const ImVec4& c, float alpha = 1.0f) {
    return ImGui::ColorConvertFloat4ToU32(ImVec4(c.x, c.y, c.z, c.w * alpha));
}

ImVec4 mix(const ImVec4& a, const ImVec4& b, float t) {
    return ImVec4(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t, a.w + (b.w - a.w) * t);
}

namespace ui {
const ImVec4 kText = rgba(230, 233, 238);
const ImVec4 kDim = rgba(139, 148, 163);
const ImVec4 kFaint = rgba(98, 106, 120);
const ImVec4 kBase = rgba(29, 32, 38);     // the panels
const ImVec4 kTools = rgba(34, 38, 45);    // the toolbar
const ImVec4 kCard = rgba(36, 40, 47);     // cards inside the panels
const ImVec4 kField = rgba(44, 49, 57);    // inputs
const ImVec4 kRaised = rgba(54, 60, 71);   // under the mouse
const ImVec4 kLine = rgba(50, 56, 66);     // borders
const ImVec4 kBar = rgba(23, 26, 31);      // menu and status bars
const ImVec4 kAccent = rgba(76, 141, 255);
const ImVec4 kAccentLight = rgba(150, 190, 255);
const ImVec4 kAmber = rgba(240, 160, 48);
const ImVec4 kGood = rgba(63, 191, 127);
const ImVec4 kBad = rgba(239, 91, 91);
const ImVec4 kNurbs = rgba(167, 139, 250);
const float kPif = 3.14159265f;
#if defined(__APPLE__)
const char* const kMod = "⌘";
#else
const char* const kMod = "Ctrl+";
#endif
}  // namespace ui

void applyTheme() {
    ImGuiStyle& s = ImGui::GetStyle();
    s.WindowPadding = ImVec2(12.0f, 10.0f);
    s.FramePadding = ImVec2(8.0f, 5.0f);
    s.CellPadding = ImVec2(6.0f, 3.0f);
    s.ItemSpacing = ImVec2(8.0f, 6.0f);
    s.ItemInnerSpacing = ImVec2(6.0f, 4.0f);
    s.IndentSpacing = 14.0f;
    s.ScrollbarSize = 10.0f;
    s.GrabMinSize = 10.0f;
    s.WindowRounding = 0.0f;
    s.ChildRounding = 8.0f;
    s.FrameRounding = 6.0f;
    s.PopupRounding = 8.0f;
    s.ScrollbarRounding = 6.0f;
    s.GrabRounding = 6.0f;
    s.TabRounding = 6.0f;
    s.WindowBorderSize = 0.0f;
    s.ChildBorderSize = 1.0f;
    s.PopupBorderSize = 1.0f;
    s.FrameBorderSize = 0.0f;
    s.SeparatorTextBorderSize = 1.0f;
    s.WindowMenuButtonPosition = ImGuiDir_None;
    ImVec4* c = s.Colors;
    c[ImGuiCol_Text] = ui::kText;
    c[ImGuiCol_TextDisabled] = ui::kDim;
    c[ImGuiCol_WindowBg] = ui::kBase;
    c[ImGuiCol_ChildBg] = ImVec4(0, 0, 0, 0);
    c[ImGuiCol_PopupBg] = rgba(38, 42, 50, 0.98f);
    c[ImGuiCol_Border] = ui::kLine;
    c[ImGuiCol_BorderShadow] = ImVec4(0, 0, 0, 0);
    c[ImGuiCol_FrameBg] = ui::kField;
    c[ImGuiCol_FrameBgHovered] = rgba(51, 57, 67);
    c[ImGuiCol_FrameBgActive] = rgba(58, 65, 77);
    c[ImGuiCol_TitleBg] = c[ImGuiCol_TitleBgActive] = c[ImGuiCol_TitleBgCollapsed] = ui::kBar;
    c[ImGuiCol_MenuBarBg] = ui::kBar;
    c[ImGuiCol_ScrollbarBg] = ImVec4(0, 0, 0, 0);
    c[ImGuiCol_ScrollbarGrab] = rgba(62, 68, 80);
    c[ImGuiCol_ScrollbarGrabHovered] = rgba(78, 86, 100);
    c[ImGuiCol_ScrollbarGrabActive] = rgba(92, 100, 116);
    c[ImGuiCol_CheckMark] = ui::kAccent;
    c[ImGuiCol_SliderGrab] = ui::kAccent;
    c[ImGuiCol_SliderGrabActive] = ui::kAccentLight;
    c[ImGuiCol_Button] = rgba(47, 53, 64);
    c[ImGuiCol_ButtonHovered] = rgba(58, 65, 78);
    c[ImGuiCol_ButtonActive] = rgba(69, 77, 92);
    c[ImGuiCol_Header] = rgba(76, 141, 255, 0.22f);
    c[ImGuiCol_HeaderHovered] = rgba(255, 255, 255, 0.06f);
    c[ImGuiCol_HeaderActive] = rgba(76, 141, 255, 0.32f);
    c[ImGuiCol_Separator] = ui::kLine;
    c[ImGuiCol_SeparatorHovered] = c[ImGuiCol_SeparatorActive] = ui::kAccent;
    c[ImGuiCol_ResizeGrip] = ImVec4(0, 0, 0, 0);
    c[ImGuiCol_ResizeGripHovered] = c[ImGuiCol_ResizeGripActive] = ui::kAccent;
    c[ImGuiCol_InputTextCursor] = ui::kText;
    c[ImGuiCol_TableHeaderBg] = ui::kCard;
    c[ImGuiCol_TableBorderStrong] = c[ImGuiCol_TableBorderLight] = ui::kLine;
    c[ImGuiCol_TableRowBg] = ImVec4(0, 0, 0, 0);
    c[ImGuiCol_TableRowBgAlt] = rgba(255, 255, 255, 0.025f);
    c[ImGuiCol_TextSelectedBg] = rgba(76, 141, 255, 0.35f);
    c[ImGuiCol_NavCursor] = ui::kAccent;
    c[ImGuiCol_ModalWindowDimBg] = rgba(0, 0, 0, 0.45f);
}

// ---------------------------------------------------------------- icons, drawn with lines

enum class Icon {
    None, Box, Cylinder, Sphere, Cone, Torus, Extrude, Revolve, Unite, Subtract, Intersect, Fillet, Chamfer,
    Shell, Draft, Offset, Move, Rotate, Copy, Delete, Import, Export, Undo, Redo, Fit, Iso, Front, Top, Right,
    Edges, Wire, Grid, Search, Eye, EyeOff, Close
};

ImU32 faded(ImU32 col, float k) {
    const ImU32 a = (col >> IM_COL32_A_SHIFT) & 0xFF;
    return (col & ~IM_COL32_A_MASK) | (static_cast<ImU32>(static_cast<float>(a) * k) << IM_COL32_A_SHIFT);
}

void arrowHead(ImDrawList* d, ImVec2 tip, ImVec2 dir, float size, ImU32 col) {
    const float len = std::sqrt(dir.x * dir.x + dir.y * dir.y);
    if (len <= 0.0f) return;
    const ImVec2 u(dir.x / len, dir.y / len);
    const ImVec2 n(-u.y, u.x);
    d->AddTriangleFilled(tip, ImVec2(tip.x - u.x * size + n.x * size * 0.6f, tip.y - u.y * size + n.y * size * 0.6f),
                         ImVec2(tip.x - u.x * size - n.x * size * 0.6f, tip.y - u.y * size - n.y * size * 0.6f), col);
}

// A cube seen from above one corner; face 1 fills the top, 2 the front, 3 the right.
void cube(ImDrawList* d, ImVec2 c, float s, ImU32 col, ImU32 fill, int face, float t) {
    const float k = 0.87f * s;
    const ImVec2 top(c.x, c.y - s), tr(c.x + k, c.y - s * 0.5f), br(c.x + k, c.y + s * 0.5f);
    const ImVec2 bottom(c.x, c.y + s), bl(c.x - k, c.y + s * 0.5f), tl(c.x - k, c.y - s * 0.5f);
    if (face == 1) {
        const ImVec2 p[4] = {top, tr, c, tl};
        d->AddConvexPolyFilled(p, 4, fill);
    } else if (face == 2) {
        const ImVec2 p[4] = {tl, c, bottom, bl};
        d->AddConvexPolyFilled(p, 4, fill);
    } else if (face == 3) {
        const ImVec2 p[4] = {c, tr, br, bottom};
        d->AddConvexPolyFilled(p, 4, fill);
    }
    const ImVec2 rim[6] = {top, tr, br, bottom, bl, tl};
    d->AddPolyline(rim, 6, col, ImDrawFlags_Closed, t);
    d->AddLine(c, bottom, col, t);
    d->AddLine(c, tr, col, t);
    d->AddLine(c, tl, col, t);
}

// An icon centred on c, about 2s across; back is the colour behind it.
void drawIcon(ImDrawList* d, Icon icon, ImVec2 c, float s, ImU32 col, ImU32 back) {
    const float t = 1.5f;
    const float pi = ui::kPif;
    const ImU32 soft = faded(col, 0.28f);
    const auto P = [&](float x, float y) { return ImVec2(c.x + x * s, c.y + y * s); };
    switch (icon) {
    case Icon::None:
        break;
    case Icon::Box:
        cube(d, c, s, col, soft, 1, t);
        break;
    case Icon::Cylinder: {
        const ImVec2 r(s * 0.78f, s * 0.3f);
        d->AddEllipseFilled(P(0, -0.62f), r, soft);
        d->AddEllipse(P(0, -0.62f), r, col, 0.0f, 0, t);
        d->PathEllipticalArcTo(P(0, 0.62f), r, 0.0f, 0.0f, pi);
        d->PathStroke(col, 0, t);
        d->AddLine(P(-0.78f, -0.62f), P(-0.78f, 0.62f), col, t);
        d->AddLine(P(0.78f, -0.62f), P(0.78f, 0.62f), col, t);
    } break;
    case Icon::Sphere:
        d->AddCircleFilled(c, s * 0.9f, soft);
        d->AddCircle(c, s * 0.9f, col, 0, t);
        d->AddEllipse(c, ImVec2(s * 0.9f, s * 0.32f), col, 0.0f, 0, 1.0f);
        d->AddEllipse(c, ImVec2(s * 0.34f, s * 0.9f), col, 0.0f, 0, 1.0f);
        break;
    case Icon::Cone: {
        const ImVec2 tri[3] = {P(0, -1.0f), P(0.8f, 0.62f), P(-0.8f, 0.62f)};
        d->AddConvexPolyFilled(tri, 3, soft);
        d->AddLine(tri[0], tri[1], col, t);
        d->AddLine(tri[0], tri[2], col, t);
        d->AddEllipse(P(0, 0.62f), ImVec2(s * 0.8f, s * 0.28f), col, 0.0f, 0, t);
    } break;
    case Icon::Torus:
        d->AddEllipseFilled(c, ImVec2(s, s * 0.58f), soft);
        d->AddEllipse(c, ImVec2(s, s * 0.58f), col, 0.0f, 0, t);
        d->AddEllipseFilled(P(0, -0.04f), ImVec2(s * 0.42f, s * 0.2f), back);
        d->AddEllipse(P(0, -0.04f), ImVec2(s * 0.42f, s * 0.2f), col, 0.0f, 0, t);
        break;
    case Icon::Extrude: {
        const ImVec2 p[4] = {P(-1.0f, 0.6f), P(0.35f, 0.6f), P(1.0f, 0.1f), P(-0.35f, 0.1f)};
        d->AddConvexPolyFilled(p, 4, soft);
        d->AddPolyline(p, 4, col, ImDrawFlags_Closed, t);
        d->AddLine(P(0, 0.35f), P(0, -0.6f), col, t);
        arrowHead(d, P(0, -1.0f), ImVec2(0, -1), s * 0.5f, col);
    } break;
    case Icon::Revolve: {
        d->AddLine(P(-0.62f, -1.0f), P(-0.62f, 1.0f), faded(col, 0.6f), 1.0f);
        const ImVec2 p[4] = {P(-0.62f, -0.85f), P(0.15f, -0.85f), P(0.35f, -0.15f), P(-0.62f, -0.15f)};
        d->AddConvexPolyFilled(p, 4, soft);
        d->AddPolyline(p, 4, col, 0, t);
        const ImVec2 centre = P(-0.62f, 0.35f);
        const ImVec2 r(s * 1.35f, s * 0.48f);
        d->PathEllipticalArcTo(centre, r, 0.0f, -0.35f * pi, 0.42f * pi);
        d->PathStroke(col, 0, t);
        const float a = 0.42f * pi;
        arrowHead(d, ImVec2(centre.x + r.x * std::cos(a), centre.y + r.y * std::sin(a)),
                  ImVec2(-r.x * std::sin(a), r.y * std::cos(a)), s * 0.45f, col);
    } break;
    case Icon::Unite:
        d->AddCircleFilled(P(-0.35f, 0), s * 0.62f, col);
        d->AddCircleFilled(P(0.35f, 0), s * 0.62f, col);
        break;
    case Icon::Subtract:
        d->AddCircleFilled(P(-0.35f, 0), s * 0.62f, col);
        d->AddCircleFilled(P(0.35f, 0), s * 0.62f, back);
        d->AddCircle(P(0.35f, 0), s * 0.62f, col, 0, 1.2f);
        break;
    case Icon::Intersect:
        d->AddCircle(P(-0.35f, 0), s * 0.62f, col, 0, 1.2f);
        d->AddCircle(P(0.35f, 0), s * 0.62f, col, 0, 1.2f);
        d->AddEllipseFilled(c, ImVec2(s * 0.26f, s * 0.5f), col);
        break;
    case Icon::Fillet: {
        const float r = 1.0f;
        d->PathLineTo(P(-0.8f, -0.9f));
        d->PathLineTo(P(-0.8f, 0.8f - r));
        d->PathArcTo(P(-0.8f + r, 0.8f - r), s * r, pi, pi * 0.5f);
        d->PathLineTo(P(0.9f, 0.8f));
        d->PathStroke(col, 0, t + 0.3f);
        d->AddLine(P(-0.8f, 0.8f - r), P(-0.8f, 0.8f), soft, 1.0f);
        d->AddLine(P(-0.8f, 0.8f), P(-0.8f + r, 0.8f), soft, 1.0f);
    } break;
    case Icon::Chamfer: {
        const ImVec2 p[4] = {P(-0.8f, -0.9f), P(-0.8f, -0.15f), P(0.15f, 0.8f), P(0.9f, 0.8f)};
        d->AddPolyline(p, 4, col, 0, t + 0.3f);
        d->AddLine(P(-0.8f, -0.15f), P(-0.8f, 0.8f), soft, 1.0f);
        d->AddLine(P(-0.8f, 0.8f), P(0.15f, 0.8f), soft, 1.0f);
    } break;
    case Icon::Shell: {
        d->AddRectFilled(P(-0.9f, -0.7f), P(0.9f, 0.8f), soft);
        d->AddRectFilled(P(-0.52f, -0.7f), P(0.52f, 0.42f), back);
        const ImVec2 outer[4] = {P(-0.9f, -0.7f), P(-0.9f, 0.8f), P(0.9f, 0.8f), P(0.9f, -0.7f)};
        const ImVec2 inner[4] = {P(-0.52f, -0.7f), P(-0.52f, 0.42f), P(0.52f, 0.42f), P(0.52f, -0.7f)};
        d->AddPolyline(outer, 4, col, 0, t);
        d->AddPolyline(inner, 4, col, 0, t);
        d->AddLine(P(-0.9f, -0.7f), P(-0.52f, -0.7f), col, t);
        d->AddLine(P(0.52f, -0.7f), P(0.9f, -0.7f), col, t);
    } break;
    case Icon::Draft: {
        const ImVec2 p[4] = {P(-0.5f, -0.8f), P(0.5f, -0.8f), P(0.9f, 0.8f), P(-0.9f, 0.8f)};
        d->AddConvexPolyFilled(p, 4, soft);
        d->AddPolyline(p, 4, col, ImDrawFlags_Closed, t);
        d->AddLine(P(0.5f, -0.8f), P(0.5f, 0.8f), faded(col, 0.55f), 1.0f);
    } break;
    case Icon::Offset:
        d->AddRect(P(-0.95f, -0.95f), P(0.95f, 0.95f), faded(col, 0.6f), s * 0.35f, 0, 1.0f);
        d->AddRectFilled(P(-0.5f, -0.5f), P(0.5f, 0.5f), soft, s * 0.15f);
        d->AddRect(P(-0.5f, -0.5f), P(0.5f, 0.5f), col, s * 0.15f, 0, t);
        break;
    case Icon::Move:
        d->AddLine(P(-0.6f, 0), P(0.6f, 0), col, t);
        d->AddLine(P(0, -0.6f), P(0, 0.6f), col, t);
        arrowHead(d, P(1.0f, 0), ImVec2(1, 0), s * 0.45f, col);
        arrowHead(d, P(-1.0f, 0), ImVec2(-1, 0), s * 0.45f, col);
        arrowHead(d, P(0, 1.0f), ImVec2(0, 1), s * 0.45f, col);
        arrowHead(d, P(0, -1.0f), ImVec2(0, -1), s * 0.45f, col);
        break;
    case Icon::Rotate: {
        const float a0 = 0.15f * pi;
        const float a1 = 1.7f * pi;
        d->PathArcTo(c, s * 0.75f, a0, a1);
        d->PathStroke(col, 0, t);
        arrowHead(d, ImVec2(c.x + s * 0.75f * std::cos(a1), c.y + s * 0.75f * std::sin(a1)),
                  ImVec2(-std::sin(a1), std::cos(a1)), s * 0.5f, col);
        d->AddCircleFilled(c, s * 0.14f, col);
    } break;
    case Icon::Copy:
        d->AddRect(P(-0.9f, -0.9f), P(0.35f, 0.35f), faded(col, 0.7f), s * 0.18f, 0, t);
        d->AddRectFilled(P(-0.35f, -0.35f), P(0.9f, 0.9f), back, s * 0.18f);
        d->AddRectFilled(P(-0.35f, -0.35f), P(0.9f, 0.9f), soft, s * 0.18f);
        d->AddRect(P(-0.35f, -0.35f), P(0.9f, 0.9f), col, s * 0.18f, 0, t);
        break;
    case Icon::Delete: {
        d->AddLine(P(-0.9f, -0.6f), P(0.9f, -0.6f), col, t);
        d->AddRect(P(-0.3f, -0.92f), P(0.3f, -0.6f), col, 1.0f, 0, t);
        const ImVec2 body[4] = {P(-0.65f, -0.6f), P(-0.5f, 0.95f), P(0.5f, 0.95f), P(0.65f, -0.6f)};
        d->AddPolyline(body, 4, col, 0, t);
        d->AddLine(P(-0.2f, -0.3f), P(-0.15f, 0.65f), faded(col, 0.7f), 1.0f);
        d->AddLine(P(0.2f, -0.3f), P(0.15f, 0.65f), faded(col, 0.7f), 1.0f);
    } break;
    case Icon::Import:
    case Icon::Export: {
        const ImVec2 tray[4] = {P(-0.9f, 0.25f), P(-0.9f, 0.9f), P(0.9f, 0.9f), P(0.9f, 0.25f)};
        d->AddPolyline(tray, 4, col, 0, t);
        if (icon == Icon::Import) {
            d->AddLine(P(0, -0.95f), P(0, 0.15f), col, t);
            arrowHead(d, P(0, 0.5f), ImVec2(0, 1), s * 0.5f, col);
        } else {
            d->AddLine(P(0, 0.5f), P(0, -0.5f), col, t);
            arrowHead(d, P(0, -0.95f), ImVec2(0, -1), s * 0.5f, col);
        }
    } break;
    case Icon::Undo:
    case Icon::Redo: {
        const float m = icon == Icon::Undo ? 1.0f : -1.0f;  // redo is undo mirrored
        d->PathLineTo(P(-0.45f * m, 0.75f));
        d->PathLineTo(P(0.15f * m, 0.75f));
        if (m > 0) {
            d->PathArcTo(P(0.15f, 0.12f), s * 0.63f, 0.5f * pi, -0.5f * pi);
        } else {
            d->PathArcTo(P(-0.15f, 0.12f), s * 0.63f, 0.5f * pi, 1.5f * pi);
        }
        d->PathLineTo(P(-0.5f * m, -0.51f));
        d->PathStroke(col, 0, t);
        arrowHead(d, P(-0.95f * m, -0.51f), ImVec2(-m, 0), s * 0.5f, col);
    } break;
    case Icon::Fit:
        for (const float sx : {-1.0f, 1.0f}) {
            for (const float sy : {-1.0f, 1.0f}) {
                d->AddLine(P(sx, sy), P(sx * 0.45f, sy), col, t);
                d->AddLine(P(sx, sy), P(sx, sy * 0.45f), col, t);
            }
        }
        d->AddRectFilled(P(-0.32f, -0.32f), P(0.32f, 0.32f), soft);
        d->AddRect(P(-0.32f, -0.32f), P(0.32f, 0.32f), col, 0.0f, 0, 1.0f);
        break;
    case Icon::Iso:
        cube(d, c, s, col, soft, 0, t);
        break;
    case Icon::Top:
        cube(d, c, s, col, faded(col, 0.55f), 1, t);
        break;
    case Icon::Front:
        cube(d, c, s, col, faded(col, 0.55f), 2, t);
        break;
    case Icon::Right:
        cube(d, c, s, col, faded(col, 0.55f), 3, t);
        break;
    case Icon::Edges:
        cube(d, c, s, col, soft, 0, t + 0.7f);
        break;
    case Icon::Wire:
        d->AddRect(P(-0.85f, -0.85f), P(0.85f, 0.85f), col, 0.0f, 0, t);
        d->AddLine(P(-0.85f, -0.85f), P(0.85f, 0.85f), col, 1.0f);
        d->AddLine(P(0, -0.85f), P(0.85f, 0), col, 1.0f);
        d->AddLine(P(-0.85f, 0), P(0, 0.85f), col, 1.0f);
        d->AddLine(P(0, -0.85f), P(0, 0.85f), faded(col, 0.6f), 1.0f);
        d->AddLine(P(-0.85f, 0), P(0.85f, 0), faded(col, 0.6f), 1.0f);
        break;
    case Icon::Grid: {
        const ImVec2 p[4] = {P(-0.55f, -0.6f), P(0.55f, -0.6f), P(1.0f, 0.8f), P(-1.0f, 0.8f)};
        d->AddPolyline(p, 4, col, ImDrawFlags_Closed, t);
        d->AddLine(P(-0.18f, -0.6f), P(-0.33f, 0.8f), col, 1.0f);
        d->AddLine(P(0.18f, -0.6f), P(0.33f, 0.8f), col, 1.0f);
        d->AddLine(P(-0.7f, -0.12f), P(0.7f, -0.12f), col, 1.0f);
        d->AddLine(P(-0.85f, 0.35f), P(0.85f, 0.35f), col, 1.0f);
    } break;
    case Icon::Search:
        d->AddCircle(P(-0.2f, -0.2f), s * 0.58f, col, 0, t);
        d->AddLine(P(0.22f, 0.22f), P(0.9f, 0.9f), col, t + 0.6f);
        break;
    case Icon::Eye:
    case Icon::EyeOff:
        d->PathArcTo(P(0, 0.75f), s * 1.25f, -0.79f * pi, -0.21f * pi);
        d->PathArcTo(P(0, -0.75f), s * 1.25f, 0.21f * pi, 0.79f * pi);
        d->PathStroke(col, ImDrawFlags_Closed, 1.3f);
        if (icon == Icon::Eye) {
            d->AddCircleFilled(c, s * 0.3f, col);
        } else {
            d->AddLine(P(-0.9f, 0.75f), P(0.9f, -0.75f), col, 1.4f);
        }
        break;
    case Icon::Close:
        d->AddLine(P(-0.6f, -0.6f), P(0.6f, 0.6f), col, t);
        d->AddLine(P(-0.6f, 0.6f), P(0.6f, -0.6f), col, t);
        break;
    }
}

// The toolbar: the operations used most, in the order one models.
struct Tool {
    const char* op;
    const char* label;
    Icon icon;
};

struct ToolGroup {
    const char* name;
    std::vector<Tool> tools;
};

const std::vector<ToolGroup>& toolGroups() {
    static const std::vector<ToolGroup> groups = {
        {"创建", {{"box", "长方体", Icon::Box}, {"cylinder", "圆柱", Icon::Cylinder}, {"sphere", "球", Icon::Sphere},
                  {"cone", "圆锥", Icon::Cone}, {"torus", "圆环", Icon::Torus}, {"extrude", "拉伸", Icon::Extrude},
                  {"revolve", "回转", Icon::Revolve}}},
        {"布尔", {{"unite", "合并", Icon::Unite}, {"subtract", "减去", Icon::Subtract},
                  {"intersect", "相交", Icon::Intersect}}},
        {"修改", {{"fillet", "圆角", Icon::Fillet}, {"chamfer", "倒角", Icon::Chamfer}, {"shell", "抽壳", Icon::Shell},
                  {"draft", "拔模", Icon::Draft}, {"offset", "偏移", Icon::Offset}}},
        {"变换", {{"translate", "移动", Icon::Move}, {"rotate", "旋转", Icon::Rotate}, {"copy", "复制", Icon::Copy},
                  {"delete", "删除", Icon::Delete}}},
        {"文件", {{"importStep", "导入", Icon::Import}, {"exportStep", "导出", Icon::Export}}},
    };
    return groups;
}

Icon iconOf(const std::string& op) {
    for (const ToolGroup& group : toolGroups()) {
        for (const Tool& tool : group.tools) {
            if (op == tool.op) return tool.icon;
        }
    }
    if (op == "importStl" || op == "sewStep") return Icon::Import;
    if (op == "exportStl" || op == "exportObj") return Icon::Export;
    if (op == "meshBox") return Icon::Box;
    if (op == "meshSphere") return Icon::Sphere;
    if (op == "meshCylinder") return Icon::Cylinder;
    if (op == "meshCone") return Icon::Cone;
    if (op == "meshTorus") return Icon::Torus;
    if (op == "meshUnite") return Icon::Unite;
    if (op == "meshSubtract") return Icon::Subtract;
    if (op == "meshIntersect") return Icon::Intersect;
    return Icon::None;
}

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

// A number for people: tiny leftovers of rounding shown as 0.
std::string number(double v, double scale = 1.0, int digits = 6) {
    if (!std::isfinite(v)) return "—";
    if (std::abs(v) < 1e-9 * std::max(1.0, std::abs(scale))) v = 0.0;
    char text[48];
    std::snprintf(text, sizeof(text), "%.*g", digits, v);
    return text;
}

std::string grouped(std::size_t n) {
    std::string digits = std::to_string(n);
    for (int i = static_cast<int>(digits.size()) - 3; i > 0; i -= 3) digits.insert(static_cast<std::size_t>(i), ",");
    return digits;
}

struct App {
    Doc doc;
    std::vector<Doc> undo;
    std::vector<Doc> redo;
    int active = 0;
    std::set<int> faces;
    std::set<int> edges;
    std::set<int> hidden;
    std::string message = std::string("就绪：点上方工具栏的工具开始建模，或按 ") + ui::kMod + "K 搜索全部操作";
    bool failed = false;
    std::vector<FormGroup> groups = loadOperations();
    std::string search;
    std::string tool;        // the operation whose form is open on the right
    bool focusTool = false;  // put the keyboard into its first field once
    bool showEdges = true;
    bool showGrid = true;
    bool showWire = false;
    bool quit = false;

    bool paletteOpen = false;
    bool paletteFocus = false;
    std::string paletteText;
    int paletteIndex = 0;

    std::string toast;
    bool toastError = false;
    float toastLeft = 0.0f;

    int hoverItem = 0;  // under the mouse in the view
    int hoverFace = -1;
    int hoverEdge = -1;
    int listFace = -1;  // under the mouse in the lists
    int listEdge = -1;
    int scrollFace = -1;  // a list row to bring into view once
    int scrollEdge = -1;
    int gizmoHover = -1;

    Orbit orbit;
    Orbit goal;
    bool animating = false;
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

    FormOp* findOp(const std::string& id) {
        for (FormGroup& group : groups) {
            for (FormOp& op : group.ops) {
                if (op.id == id) return &op;
            }
        }
        return nullptr;
    }

    std::size_t operationCount() const {
        std::size_t count = 0;
        for (const FormGroup& group : groups) count += group.ops.size();
        return count;
    }

    void say(const std::string& text, bool error = false) {
        message = text;
        failed = error;
        toast = text;
        toastError = error;
        toastLeft = error ? 5.0f : 2.6f;
    }

    // Something is moving: the window should keep drawing.
    bool busy() const { return animating || toastLeft > 0.0f; }

    void openTool(const std::string& id) {
        tool = id;
        focusTool = true;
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

    // An operation with the values its form holds now.
    bool runTool(const std::string& id) {
        FormOp* op = findOp(id);
        return op && execute(op->id, argumentsOf(*op));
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

    void clearSelection() {
        faces.clear();
        edges.clear();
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
        static const float kPalette[6][3] = {{0.55f, 0.67f, 0.84f}, {0.58f, 0.77f, 0.64f},
                                             {0.87f, 0.74f, 0.54f}, {0.72f, 0.65f, 0.88f},
                                             {0.50f, 0.77f, 0.80f}, {0.87f, 0.62f, 0.64f}};
        static const float kMesh[3] = {0.71f, 0.74f, 0.79f};
        static const float kPicked[3] = {1.0f, 0.63f, 0.18f};
        static const float kWire[3] = {0.13f, 0.15f, 0.18f};
        static const float kSharp[3] = {0.06f, 0.07f, 0.09f};
        static const float kSmooth[3] = {0.27f, 0.30f, 0.35f};
        static const float kMinor[3] = {0.205f, 0.228f, 0.262f};
        static const float kMajor[3] = {0.275f, 0.305f, 0.35f};
        static const float kAxis[3][3] = {{0.86f, 0.33f, 0.33f}, {0.40f, 0.76f, 0.40f}, {0.36f, 0.56f, 0.95f}};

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
            for (int k = 0; k < 3; ++k) tint[k] = isActive ? base[k] : 0.9f * (0.5f * base[k] + 0.26f);
            for (std::size_t f = 0; f < view.faces.size(); ++f) {
                const int index = item.exact ? static_cast<int>(f) : -1;
                const float* color = isActive && item.exact && faces.count(index) ? kPicked : tint;
                const std::vector<Vec3>& points = view.faces[f];
                const std::vector<Vec3>& normals = view.normals[f];
                for (std::size_t i = 0; i + 2 < points.size(); i += 3) {
                    const Vec3& a = points[i];
                    const Vec3& b = points[i + 1];
                    const Vec3& c = points[i + 2];
                    vertex(triangleData, a, normals[i], color);
                    vertex(triangleData, b, normals[i + 1], color);
                    vertex(triangleData, c, normals[i + 2], color);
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
            const double step = size / 20.0;
            for (int i = -20; i <= 20; ++i) {
                const float* c = i % 5 == 0 ? kMajor : kMinor;
                segment(lineData, {i * step, -size, 0.0}, {i * step, size, 0.0}, c);
                segment(lineData, {-size, i * step, 0.0}, {size, i * step, 0.0}, c);
            }
            // the axes, after the grid so that they win where they meet it
            segment(lineData, {}, {size, 0.0, 0.0}, kAxis[0]);
            segment(lineData, {}, {0.0, size, 0.0}, kAxis[1]);
            segment(lineData, {}, {0.0, 0.0, size * 0.5}, kAxis[2]);
        }
        stale = false;
        loaded = false;
    }

    // Frames everything that is shown: at once, or gliding there.
    void fit(bool glide = false) {
        if (stale) rebuild();
        Vec3 lo, hi;
        bounds(lo, hi);
        const Vec3 target = (lo + hi) * 0.5;
        const double distance = std::max(1e-3, (hi - lo).length()) * 1.5;
        if (glide) {
            if (!animating) goal = orbit;
            goal.target = target;
            goal.distance = distance;
            animating = true;
        } else {
            orbit.target = target;
            orbit.distance = distance;
            animating = false;
        }
    }

    void look(double yaw, double pitch) {
        if (!animating) goal = orbit;
        goal.yaw = yaw;
        goal.pitch = pitch;
        animating = true;
    }

    void animate(float dt) {
        if (!animating) return;
        const double k = 1.0 - std::exp(-static_cast<double>(dt) * 11.0);
        const double turn = std::remainder(goal.yaw - orbit.yaw, 2.0 * kPi);
        const double tilt = goal.pitch - orbit.pitch;
        const double zoom = std::log(goal.distance / orbit.distance);
        const Vec3 shift = goal.target - orbit.target;
        if (std::abs(turn) < 1e-4 && std::abs(tilt) < 1e-4 && std::abs(zoom) < 1e-4 &&
            shift.length() < orbit.distance * 1e-5) {
            orbit.yaw += turn;
            orbit.pitch = goal.pitch;
            orbit.distance = goal.distance;
            orbit.target = goal.target;
            animating = false;
            return;
        }
        orbit.yaw += turn * k;
        orbit.pitch += tilt * k;
        orbit.distance *= std::exp(zoom * k);
        orbit.target = orbit.target + shift * k;
    }

    // Zooms keeping the point under the mouse where it is.
    void zoomAt(const ImVec2& at, double factor) {
        animating = false;
        const EyeFrame e = frameOf(orbit);
        const double focal = 1.0 / std::tan(kHalfAngle);
        const double sx = ((at.x - area.x) / area.w * 2.0 - 1.0) * (area.w / area.h) / focal;
        const double sy = (1.0 - (at.y - area.y) / area.h * 2.0) / focal;
        const Vec3 under = orbit.target + (e.right * sx + e.up * sy) * orbit.distance;
        orbit.target = under + (orbit.target - under) * factor;
        orbit.distance *= factor;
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
                scrollEdge = edge;
            } else if (face >= 0) {
                if (!more) edges.clear();
                pick(faces, face, more);
                scrollFace = face;
            }
        }
        stale = true;
    }

    // ---- the navigation gizmo: the axes as the camera sees them

    struct Ball {
        ImVec2 at;
        double depth;
        int axis;  // 0..5: +x +y +z -x -y -z
    };
    static constexpr float kGizmoReach = 38.0f;

    ImVec2 gizmoCentre() const { return ImVec2(area.x + area.w - 66.0f, area.y + 66.0f); }

    std::vector<Ball> gizmoBalls() const {
        const EyeFrame e = frameOf(orbit);
        const ImVec2 c = gizmoCentre();
        std::vector<Ball> balls;
        for (int a = 0; a < 6; ++a) {
            Vec3 axis{};
            (a % 3 == 0 ? axis.x : a % 3 == 1 ? axis.y : axis.z) = a < 3 ? 1.0 : -1.0;
            balls.push_back({ImVec2(c.x + static_cast<float>(dot(axis, e.right)) * kGizmoReach,
                                    c.y - static_cast<float>(dot(axis, e.up)) * kGizmoReach),
                             dot(axis, e.back), a});
        }
        std::sort(balls.begin(), balls.end(), [](const Ball& p, const Ball& q) { return p.depth < q.depth; });
        return balls;
    }

    int gizmoAt(const ImVec2& p) const {
        int found = -1;
        double depth = -1e9;
        for (const Ball& b : gizmoBalls()) {
            const float r = b.axis < 3 ? 11.0f : 9.0f;
            if (std::hypot(p.x - b.at.x, p.y - b.at.y) <= r && b.depth > depth) {
                found = b.axis;
                depth = b.depth;
            }
        }
        return found;
    }

    void lookAlong(int axis) {
        switch (axis) {
        case 0: look(0.0, 0.0); break;
        case 1: look(kPi / 2.0, 0.0); break;
        case 2: look(orbit.yaw, 1.55); break;
        case 3: look(kPi, 0.0); break;
        case 4: look(-kPi / 2.0, 0.0); break;
        default: look(orbit.yaw, -1.55); break;
        }
    }

    // ---- small pieces of the panels

    static const ImGuiWindowFlags kPanel = ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize |
                                           ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoTitleBar |
                                           ImGuiWindowFlags_NoSavedSettings |
                                           ImGuiWindowFlags_NoBringToFrontOnFocus;
    static const ImGuiWindowFlags kFloating = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                                              ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_AlwaysAutoResize |
                                              ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav;

    // A row of a list: the text on the left, a grey note on the right.
    static bool row(const char* text, const char* note, bool selected) {
        const float left = ImGui::GetCursorPosX();
        const float width = ImGui::GetContentRegionAvail().x;
        const bool clicked = ImGui::Selectable(text, selected, ImGuiSelectableFlags_AllowOverlap);
        ImGui::SameLine(left + width - ImGui::CalcTextSize(note).x - 4.0f);
        ImGui::TextDisabled("%s", note);
        return clicked;
    }

    static void heading(const char* text, const std::string& note = "") {
        ImGui::Dummy(ImVec2(0.0f, 2.0f));
        ImGui::PushFont(nullptr, 12.5f);
        ImGui::TextColored(ui::kDim, "%s", text);
        if (!note.empty()) {
            ImGui::SameLine();
            ImGui::TextColored(ui::kFaint, "%s", note.c_str());
        }
        ImGui::PopFont();
    }

    // A small rounded label, drawn where the cursor is.
    static void chip(const char* text, const ImVec4& colour) {
        ImGui::PushFont(nullptr, 12.0f);
        const ImVec2 size = ImGui::CalcTextSize(text);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        ImDrawList* d = ImGui::GetWindowDrawList();
        d->AddRectFilled(p, ImVec2(p.x + size.x + 14.0f, p.y + size.y + 6.0f), col32(colour, 0.16f), 9.0f);
        d->AddText(ImVec2(p.x + 7.0f, p.y + 3.0f), col32(colour), text);
        ImGui::Dummy(ImVec2(size.x + 14.0f, size.y + 6.0f));
        ImGui::PopFont();
    }

    static void rightText(const std::string& text, const ImVec4& colour = ui::kText) {
        const float w = ImGui::CalcTextSize(text.c_str()).x;
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + std::max(0.0f, ImGui::GetContentRegionAvail().x - w));
        ImGui::TextColored(colour, "%s", text.c_str());
    }

    // A button with an icon and, if given, a label under it.
    bool toolButton(const char* id, const char* label, Icon icon, bool enabled, bool on, ImVec2 size,
                    const ImVec4& under, const char* tip, float iconSize = 9.0f) {
        ImGui::PushID(id);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const bool clicked = ImGui::InvisibleButton("##button", size);
        const bool hovered = ImGui::IsItemHovered();
        const bool held = ImGui::IsItemActive();
        ImDrawList* d = ImGui::GetWindowDrawList();
        ImVec4 back = under;
        if (on) {
            back = mix(under, ui::kAccent, 0.24f);
        } else if (enabled && held) {
            back = rgba(66, 74, 88);
        } else if (enabled && hovered) {
            back = ui::kRaised;
        }
        if (on || (enabled && (held || hovered))) {
            d->AddRectFilled(p, ImVec2(p.x + size.x, p.y + size.y), col32(back), 7.0f);
        }
        const ImU32 fg = col32(!enabled ? ui::kFaint : on ? ui::kAccentLight : ui::kText);
        const bool labelled = label && *label;
        drawIcon(d, icon, ImVec2(p.x + size.x * 0.5f, labelled ? p.y + 19.0f : p.y + size.y * 0.5f), iconSize, fg,
                 col32(back));
        if (labelled) {
            ImGui::PushFont(nullptr, 12.0f);
            const ImVec2 ts = ImGui::CalcTextSize(label);
            d->AddText(ImVec2(p.x + (size.x - ts.x) * 0.5f, p.y + size.y - ts.y - 6.0f), fg, label);
            ImGui::PopFont();
        }
        if (hovered && tip && *tip) {
            ImGui::BeginTooltip();
            ImGui::PushTextWrapPos(320.0f);
            ImGui::TextUnformatted(tip);
            ImGui::PopTextWrapPos();
            ImGui::EndTooltip();
        }
        ImGui::PopID();
        return clicked && enabled;
    }

    static void verticalRule(float height, float pad) {
        ImGui::SameLine(0.0f, pad);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        ImGui::GetWindowDrawList()->AddLine(ImVec2(p.x, p.y + height * 0.22f), ImVec2(p.x, p.y + height * 0.78f),
                                            col32(ui::kLine));
        ImGui::Dummy(ImVec2(1.0f, height));
        ImGui::SameLine(0.0f, pad);
    }

    std::string tipOf(const FormOp& op) const {
        std::string tip = op.label + "    " + op.api;
        if (!op.hint.empty()) tip += "\n" + op.hint;
        return tip;
    }

    bool usable(const FormOp& op) {
        const Item* item = current();
        return op.target == "none" || (item && (op.target == "any" || (op.target == "body") == item->exact));
    }

    // ---- the menu and the toolbar

    void menu() {
        if (!ImGui::BeginMainMenuBar()) return;
        const std::string mod = ui::kMod;
        if (ImGui::BeginMenu("文件")) {
            if (ImGui::MenuItem("导入 STEP…")) openTool("importStep");
            if (ImGui::MenuItem("导入 STL…")) openTool("importStl");
            ImGui::Separator();
            if (ImGui::MenuItem("导出 STEP…")) openTool("exportStep");
            if (ImGui::MenuItem("导出 STL…")) openTool("exportStl");
            if (ImGui::MenuItem("导出 OBJ…")) openTool("exportObj");
            ImGui::Separator();
            ImGui::TextDisabled("也可以把 .step / .stl 文件直接拖进窗口");
            ImGui::Separator();
            if (ImGui::MenuItem("退出")) quit = true;
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("编辑")) {
            if (ImGui::MenuItem("撤销", (mod + "Z").c_str(), false, !undo.empty())) stepBack(false);
            if (ImGui::MenuItem("重做", (mod + "Shift+Z").c_str(), false, !redo.empty())) stepBack(true);
            ImGui::Separator();
            if (ImGui::MenuItem("搜索命令…", (mod + "K").c_str())) openPalette();
            ImGui::Separator();
            if (ImGui::MenuItem("复制当前对象", nullptr, false, current() != nullptr)) runTool("copy");
            if (ImGui::MenuItem("删除当前对象", "Delete", false, current() != nullptr)) runTool("delete");
            if (ImGui::MenuItem("取消选择", "Esc")) clearSelection();
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("视图")) {
            if (ImGui::MenuItem("适应窗口", "F")) fit(true);
            if (ImGui::MenuItem("轴测", "0")) look(-0.9, 0.5);
            if (ImGui::MenuItem("前视", "1")) look(-kPi / 2.0, 0.0);
            if (ImGui::MenuItem("右视", "3")) look(0.0, 0.0);
            if (ImGui::MenuItem("俯视", "7")) look(-kPi / 2.0, 1.55);
            ImGui::Separator();
            if (ImGui::MenuItem("显示棱", "E", &showEdges)) stale = true;
            if (ImGui::MenuItem("三角形线框", "W", &showWire)) stale = true;
            if (ImGui::MenuItem("网格与坐标轴", "G", &showGrid)) stale = true;
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("帮助")) {
            static const char* const kKeys[][2] = {
                {"左键拖动", "旋转"},          {"右键 / Shift+左键拖动", "平移"},
                {"滚轮", "朝鼠标处缩放"},      {"单击", "选面或棱"},
                {"Shift / ⌘+单击", "多选"},    {"Esc", "取消选择，再按关闭工具"},
                {"回车", "执行打开的工具"},    {"F", "适应窗口"},
                {"0 / 1 / 3 / 7", "轴测 / 前 / 右 / 上"}, {"E / W / G", "棱 / 线框 / 网格"},
                {"Delete", "删除当前对象"},    {"双击对象", "重命名"},
            };
            if (ImGui::BeginTable("keys", 2, ImGuiTableFlags_SizingFixedFit)) {
                for (const auto& key : kKeys) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::TextColored(ui::kAccentLight, "%s", key[0]);
                    ImGui::TableNextColumn();
                    ImGui::TextUnformatted(key[1]);
                }
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::TextColored(ui::kAccentLight, "%sK", ui::kMod);
                ImGui::TableNextColumn();
                ImGui::TextUnformatted("搜索命令");
                ImGui::EndTable();
            }
            ImGui::EndMenu();
        }
        ImGui::EndMainMenuBar();
    }

    void toolbar(float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(0.0f, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, ui::kTools);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(10.0f, 4.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(2.0f, 0.0f));
        ImGui::Begin("##toolbar", nullptr, kPanel | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
        ImGui::GetWindowDrawList()->AddLine(ImVec2(0.0f, y + h - 1.0f), ImVec2(w, y + h - 1.0f), col32(ui::kLine));
        const float bh = h - 8.0f;
        bool first = true;
        ImGui::PushFont(nullptr, 12.0f);
        const auto widthOf = [](const char* label) { return std::max(46.0f, ImGui::CalcTextSize(label).x + 18.0f); };
        for (const ToolGroup& group : toolGroups()) {
            if (!first) verticalRule(bh, 7.0f);
            for (const Tool& t : group.tools) {
                FormOp* op = findOp(t.op);
                if (!op) continue;
                if (!first) ImGui::SameLine();
                first = false;
                const std::string tip = tipOf(*op);
                const float bw = widthOf(t.label);
                ImGui::PopFont();
                if (toolButton(t.op, t.label, t.icon, usable(*op), tool == t.op, ImVec2(bw, bh), ui::kTools,
                               tip.c_str())) {
                    openTool(t.op);
                }
                ImGui::PushFont(nullptr, 12.0f);
            }
        }
        verticalRule(bh, 7.0f);
        const float uw = widthOf("撤销");
        ImGui::PopFont();
        if (toolButton("undo", "撤销", Icon::Undo, !undo.empty(), false, ImVec2(uw, bh), ui::kTools,
                       (std::string("撤销  ") + ui::kMod + "Z").c_str())) {
            stepBack(false);
        }
        ImGui::SameLine();
        if (toolButton("redo", "重做", Icon::Redo, !redo.empty(), false, ImVec2(uw, bh), ui::kTools,
                       (std::string("重做  ") + ui::kMod + "Shift+Z").c_str())) {
            stepBack(true);
        }

        // the command search, at the right end when there is room
        const float pill = 230.0f;
        ImGui::SameLine();
        if (ImGui::GetCursorPosX() + pill + 12.0f < w) {
            ImGui::SameLine(w - pill - 12.0f);
            const ImVec2 p0 = ImGui::GetCursorScreenPos();
            const float ph = 32.0f;
            ImGui::SetCursorScreenPos(ImVec2(p0.x, p0.y + (bh - ph) * 0.5f));
            const ImVec2 p = ImGui::GetCursorScreenPos();
            if (ImGui::InvisibleButton("##palette", ImVec2(pill, ph))) openPalette();
            const bool hovered = ImGui::IsItemHovered();
            ImDrawList* d = ImGui::GetWindowDrawList();
            d->AddRectFilled(p, ImVec2(p.x + pill, p.y + ph), col32(hovered ? ui::kRaised : ui::kField), 8.0f);
            drawIcon(d, Icon::Search, ImVec2(p.x + 17.0f, p.y + ph * 0.5f), 6.5f, col32(ui::kDim), 0);
            ImGui::PushFont(nullptr, 13.5f);
            const float ty = p.y + (ph - ImGui::GetFontSize()) * 0.5f;
            d->AddText(ImVec2(p.x + 32.0f, ty), col32(ui::kDim), "搜索命令…");
            const std::string key = std::string(ui::kMod) + "K";
            const ImVec2 ks = ImGui::CalcTextSize(key.c_str());
            const ImVec2 k0(p.x + pill - ks.x - 20.0f, p.y + (ph - ks.y - 4.0f) * 0.5f);
            d->AddRectFilled(k0, ImVec2(k0.x + ks.x + 10.0f, k0.y + ks.y + 4.0f), col32(ui::kBase), 5.0f);
            d->AddText(ImVec2(k0.x + 5.0f, k0.y + 2.0f), col32(ui::kDim), key.c_str());
            ImGui::PopFont();
        }
        ImGui::End();
        ImGui::PopStyleVar(2);
        ImGui::PopStyleColor();
    }

    // ---- the left panel: the model

    void objectRow(const Item& item, int& toActivate, std::string& pendingOp, int& pendingItem) {
        ImGui::PushID(item.id);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const float w = ImGui::GetContentRegionAvail().x;
        const float rh = 30.0f;
        const bool isActive = item.id == active;
        const bool shown = !hidden.count(item.id);
        ImGui::SetNextItemAllowOverlap();
        if (ImGui::InvisibleButton("##row", ImVec2(w, rh))) toActivate = item.id;
        const bool hovered = ImGui::IsItemHovered();
        if (hovered && ImGui::IsMouseDoubleClicked(0)) {
            toActivate = item.id;
            openTool("rename");
        }
        if (ImGui::BeginPopupContextItem("menu")) {
            if (ImGui::MenuItem("设为当前对象")) toActivate = item.id;
            if (ImGui::MenuItem(shown ? "隐藏" : "显示")) {
                if (shown) {
                    hidden.insert(item.id);
                } else {
                    hidden.erase(item.id);
                }
                stale = true;
            }
            if (ImGui::MenuItem("只显示这个")) {
                hidden.clear();
                for (const Item& other : doc.items) {
                    if (other.id != item.id) hidden.insert(other.id);
                }
                stale = true;
            }
            ImGui::Separator();
            if (ImGui::MenuItem("重命名…")) {
                toActivate = item.id;
                openTool("rename");
            }
            if (ImGui::MenuItem("复制")) {
                pendingOp = "copy";
                pendingItem = item.id;
            }
            if (ImGui::MenuItem("删除")) {
                pendingOp = "delete";
                pendingItem = item.id;
            }
            ImGui::EndPopup();
        }
        ImDrawList* d = ImGui::GetWindowDrawList();
        if (isActive) {
            d->AddRectFilled(p, ImVec2(p.x + w, p.y + rh), col32(ui::kAccent, 0.18f), 6.0f);
            d->AddRectFilled(ImVec2(p.x, p.y + 6.0f), ImVec2(p.x + 3.0f, p.y + rh - 6.0f), col32(ui::kAccent), 2.0f);
        } else if (hovered) {
            d->AddRectFilled(p, ImVec2(p.x + w, p.y + rh), col32(rgba(255, 255, 255, 0.05f)), 6.0f);
        }
        // the eye
        ImGui::SetCursorScreenPos(ImVec2(p.x + 8.0f, p.y + 5.0f));
        if (ImGui::InvisibleButton("##eye", ImVec2(20.0f, 20.0f))) {
            if (shown) {
                hidden.insert(item.id);
            } else {
                hidden.erase(item.id);
            }
            stale = true;
        }
        const bool eyeHovered = ImGui::IsItemHovered();
        ImGui::SetItemTooltip("%s", shown ? "隐藏" : "显示");
        drawIcon(d, shown ? Icon::Eye : Icon::EyeOff, ImVec2(p.x + 18.0f, p.y + rh * 0.5f), 6.5f,
                 col32(eyeHovered ? ui::kText : shown ? ui::kDim : ui::kFaint), 0);
        // whether it is a valid solid
        const bool ok = item.view && item.view->ok;
        d->AddCircleFilled(ImVec2(p.x + 37.0f, p.y + rh * 0.5f), 3.5f, col32(ok ? ui::kGood : ui::kBad));
        // what kind it is
        const char* kind = !item.exact ? "网格" : item.view && item.view->splines ? "NURBS" : "B-Rep";
        const ImVec4 kindColour = !item.exact ? ui::kDim : item.view && item.view->splines ? ui::kNurbs : ui::kAccent;
        ImGui::PushFont(nullptr, 11.5f);
        const ImVec2 ks = ImGui::CalcTextSize(kind);
        const ImVec2 k0(p.x + w - ks.x - 20.0f, p.y + (rh - ks.y - 6.0f) * 0.5f);
        d->AddRectFilled(k0, ImVec2(k0.x + ks.x + 12.0f, k0.y + ks.y + 6.0f), col32(kindColour, 0.16f), 9.0f);
        d->AddText(ImVec2(k0.x + 6.0f, k0.y + 3.0f), col32(kindColour), kind);
        ImGui::PopFont();
        // the name
        d->PushClipRect(ImVec2(p.x + 46.0f, p.y), ImVec2(k0.x - 6.0f, p.y + rh), true);
        d->AddText(ImVec2(p.x + 48.0f, p.y + (rh - ImGui::GetFontSize()) * 0.5f),
                   col32(shown ? ui::kText : ui::kDim), item.name.c_str());
        d->PopClipRect();
        if (hovered && !eyeHovered) {
            ImGui::SetItemTooltip("%s · %s\n单击设为当前 · 双击重命名 · 右键更多",
                                  item.name.c_str(), ok ? "合法的闭合体" : "不是合法的闭合体");
        }
        ImGui::SetCursorScreenPos(p);
        ImGui::Dummy(ImVec2(w, rh));
        ImGui::PopID();
    }

    // A header of a section that folds, quieter than ImGui's own.
    static bool section(const std::string& title, bool open = true) {
        ImGui::PushStyleColor(ImGuiCol_Header, rgba(255, 255, 255, 0.035f));
        ImGui::PushStyleColor(ImGuiCol_HeaderHovered, rgba(255, 255, 255, 0.07f));
        ImGui::PushStyleColor(ImGuiCol_HeaderActive, rgba(255, 255, 255, 0.09f));
        const bool shown = ImGui::CollapsingHeader(title.c_str(), open ? ImGuiTreeNodeFlags_DefaultOpen : 0);
        ImGui::PopStyleColor(3);
        return shown;
    }

    void faceList(const Item& item, bool more, float height) {
        const int count = static_cast<int>(item.body.faces.size());
        if (!section("面    " + std::to_string(faces.size()) + " / " + std::to_string(count) + "###faces")) return;
        ImGui::BeginChild("faces", ImVec2(0.0f, height));
        ImGuiListClipper clip;
        clip.Begin(count);
        if (scrollFace >= 0 && scrollFace < count) clip.IncludeItemByIndex(scrollFace);
        while (clip.Step()) {
            for (int f = clip.DisplayStart; f < clip.DisplayEnd; ++f) {
                const brep::Face& face = item.body.faces[static_cast<std::size_t>(f)];
                char text[160];
                std::snprintf(text, sizeof(text), "#%d  %s##f%d", f, face.name.empty() ? "(未命名)" : face.name.c_str(), f);
                if (row(text, surfaceLabel(face.surface.type), faces.count(f) > 0)) {
                    if (!more) edges.clear();
                    pick(faces, f, more);
                    stale = true;
                }
                if (ImGui::IsItemHovered()) listFace = f;
                if (f == scrollFace) {
                    ImGui::SetScrollHereY(0.5f);
                    scrollFace = -1;
                }
            }
        }
        ImGui::EndChild();
    }

    void edgeList(const View& view, bool more, float height) {
        const int count = static_cast<int>(view.edges.size());
        if (!section("棱    " + std::to_string(edges.size()) + " / " + std::to_string(count) + "###edges")) return;
        ImGui::BeginChild("edges", ImVec2(0.0f, height));
        ImGuiListClipper clip;
        clip.Begin(count);
        if (scrollEdge >= 0 && scrollEdge < count) clip.IncludeItemByIndex(scrollEdge);
        while (clip.Step()) {
            for (int e = clip.DisplayStart; e < clip.DisplayEnd; ++e) {
                char text[96];
                std::snprintf(text, sizeof(text), "#%d  %s##e%d", e, view.edges[static_cast<std::size_t>(e)].type, e);
                if (row(text, view.edges[static_cast<std::size_t>(e)].sharp ? "尖棱" : "光滑", edges.count(e) > 0)) {
                    if (!more) faces.clear();
                    pick(edges, e, more);
                    stale = true;
                }
                if (ImGui::IsItemHovered()) listEdge = e;
                if (e == scrollEdge) {
                    ImGui::SetScrollHereY(0.5f);
                    scrollEdge = -1;
                }
            }
        }
        ImGui::EndChild();
    }

    void properties(const Item* item, const View* view) {
        if (!section("属性###props")) return;
        if (!view) {
            ImGui::PushStyleColor(ImGuiCol_Text, ui::kDim);
            ImGui::TextWrapped("选中一个对象后，这里显示拓扑检查和质量属性。");
            ImGui::PopStyleColor();
            return;
        }
        ImGui::PushStyleColor(ImGuiCol_ChildBg, ui::kCard);
        ImGui::BeginChild("card", ImVec2(0.0f, 0.0f),
                          ImGuiChildFlags_Borders | ImGuiChildFlags_AutoResizeY | ImGuiChildFlags_AlwaysUseWindowPadding);
        ImGui::PushFont(nullptr, 16.0f);
        ImGui::TextUnformatted(item->name.c_str());
        ImGui::PopFont();
        if (item->exact) {
            chip(view->ok ? "合法的闭合实体" : "不合法", view->ok ? ui::kGood : ui::kBad);
        } else {
            chip(view->ok ? "水密网格" : "有开口", view->ok ? ui::kGood : ui::kBad);
        }
        ImGui::Spacing();

        // the topology as small counts
        std::vector<std::string> counts;
        if (item->exact) {
            const brep::Report& r = view->report;
            counts = {std::to_string(r.faces) + " 面", std::to_string(r.edges) + " 棱",
                      std::to_string(r.vertices) + " 顶点", std::to_string(r.loops) + " 环",
                      std::to_string(r.shells) + " 壳"};
            if (r.genus >= 0) counts.push_back("亏格 " + std::to_string(r.genus));
        } else {
            const MeshReport& r = view->mesh;
            counts = {grouped(r.triangles) + " 三角形", std::to_string(r.components) + " 块",
                      "亏格 " + std::to_string(r.genus)};
            if (!view->ok) {
                counts.push_back(std::to_string(r.boundaryEdges) + " 边界边");
                counts.push_back(std::to_string(r.nonManifoldEdges) + " 非流形边");
            }
        }
        const float right = ImGui::GetCursorScreenPos().x + ImGui::GetContentRegionAvail().x;
        for (std::size_t k = 0; k < counts.size(); ++k) {
            ImGui::PushFont(nullptr, 12.0f);
            const float w = ImGui::CalcTextSize(counts[k].c_str()).x + 14.0f;
            ImGui::PopFont();
            if (k > 0) {
                ImGui::SameLine(0.0f, 4.0f);
                if (ImGui::GetCursorScreenPos().x + w > right) ImGui::NewLine();
            }
            chip(counts[k].c_str(), ui::kDim);
        }

        if (view->hasMass) {
            const MassProperties& m = view->mass;
            const double length = std::cbrt(std::max(std::abs(m.volume), 1e-30));
            const double inertia = std::max({std::abs(m.inertia.xx), std::abs(m.inertia.yy), std::abs(m.inertia.zz)});
            ImGui::Spacing();
            ImGui::PushFont(nullptr, 13.5f);
            if (ImGui::BeginTable("scalars", 2, ImGuiTableFlags_SizingStretchProp)) {
                ImGui::TableSetupColumn("key", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch);
                for (const auto& [key, value] : {std::pair<const char*, std::string>{"体积", number(m.volume)},
                                                 {"表面积", number(m.surfaceArea)}}) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::TextColored(ui::kDim, "%s", key);
                    ImGui::TableNextColumn();
                    rightText(value);
                }
                ImGui::EndTable();
            }
            ImGui::PushFont(nullptr, 12.5f);
            if (ImGui::BeginTable("vectors", 4, ImGuiTableFlags_SizingStretchSame)) {
                ImGui::TableSetupColumn("key", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                for (const char* axis : {"x", "y", "z"}) {
                    ImGui::TableNextColumn();
                    rightText(axis, ui::kFaint);
                }
                const auto put = [&](const char* key, double a, double b, double c, double scale) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::TextColored(ui::kDim, "%s", key);
                    bool over = ImGui::IsItemHovered();
                    for (const double v : {a, b, c}) {
                        ImGui::TableNextColumn();
                        // whole numbers when large, four digits when small: never e-notation in a narrow column
                        char cell[32];
                        const double shown = std::abs(v) < 1e-9 * std::max(1.0, std::abs(scale)) ? 0.0 : v;
                        std::snprintf(cell, sizeof(cell), std::abs(shown) >= 1000.0 ? "%.0f" : "%.4g", shown);
                        rightText(cell);
                        over = over || ImGui::IsItemHovered();
                    }
                    if (over) {
                        ImGui::SetTooltip("%s\nx  %s\ny  %s\nz  %s", key, number(a, scale).c_str(),
                                          number(b, scale).c_str(), number(c, scale).c_str());
                    }
                };
                put("质心", m.centroid.x, m.centroid.y, m.centroid.z, length);
                put("惯量", m.inertia.xx, m.inertia.yy, m.inertia.zz, inertia);
                put("惯积", m.inertia.yz, m.inertia.xz, m.inertia.xy, inertia);
                ImGui::EndTable();
            }
            ImGui::PopFont();
            ImGui::PopFont();
        }
        for (const std::string& problem : view->problems) {
            ImGui::PushStyleColor(ImGuiCol_Text, ui::kBad);
            ImGui::TextWrapped("• %s", problem.c_str());
            ImGui::PopStyleColor();
        }
        ImGui::EndChild();
        ImGui::PopStyleColor();
    }

    void leftPanel(float x, float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(x, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::Begin("##model", nullptr, kPanel);
        ImGui::GetWindowDrawList()->AddLine(ImVec2(x + w - 1.0f, y), ImVec2(x + w - 1.0f, y + h), col32(ui::kLine));
        const ImGuiIO& io = ImGui::GetIO();
        const bool more = io.KeyShift || io.KeyCtrl || io.KeySuper;

        heading("模型", std::to_string(doc.items.size()));
        const float listHeight = std::clamp(static_cast<float>(doc.items.size()) * 36.0f + 6.0f, 48.0f, h * 0.3f);
        ImGui::BeginChild("items", ImVec2(0.0f, listHeight));
        if (doc.items.empty()) {
            ImGui::PushStyleColor(ImGuiCol_Text, ui::kDim);
            ImGui::TextWrapped("还没有对象。点上方工具栏的“长方体”或“圆柱”开始。");
            ImGui::PopStyleColor();
        }
        int toActivate = 0;
        std::string pendingOp;
        int pendingItem = 0;
        for (const Item& item : doc.items) objectRow(item, toActivate, pendingOp, pendingItem);
        ImGui::EndChild();
        if (toActivate) activate(toActivate);
        if (!pendingOp.empty()) {
            activate(pendingItem);
            runTool(pendingOp);
        }

        const Item* item = current();
        const View* view = item && item->view ? item->view.get() : nullptr;
        if (item && item->exact && view) {
            const float line = ImGui::GetTextLineHeightWithSpacing();
            const auto heightOf = [&](std::size_t n) {
                return std::clamp(static_cast<float>(n), 1.0f, 7.0f) * line + 4.0f;
            };
            ImGui::Spacing();
            faceList(*item, more, heightOf(item->body.faces.size()));
            edgeList(*view, more, heightOf(view->edges.size()));
        }
        ImGui::Spacing();
        properties(item, view);
        ImGui::End();
    }

    // ---- the right panel: the open tool and every operation

    void form(FormOp& op) {
        const Item* item = current();
        const bool fits = usable(op);
        ImGui::PushFont(nullptr, 13.0f);
        if (op.target == "none") {
            ImGui::TextColored(ui::kDim, "新建对象，不需要先选中");
        } else {
            ImGui::TextColored(ui::kDim, "作用于");
            ImGui::SameLine();
            ImGui::TextColored(item ? ui::kText : ui::kBad, "%s", item ? item->name.c_str() : "（还没有对象）");
            if (!fits && item) {
                ImGui::TextColored(ui::kAmber, "%s", op.target == "body" ? "需要精确实体 (B-Rep)" : "需要网格");
            }
        }
        ImGui::PopFont();
        ImGui::Spacing();

        bool runNow = false;
        bool focus = focusTool;
        focusTool = false;
        for (FormParam& p : op.params) {
            ImGui::PushID(p.name.c_str());
            const bool typed = p.type == "num" || p.type == "int" || p.type == "vec3" || p.type == "line";
            if (p.type != "bool") {
                ImGui::PushFont(nullptr, 13.0f);
                ImGui::TextColored(ui::kDim, "%s", p.label.c_str());
                ImGui::PopFont();
            }
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (focus && typed) {
                ImGui::SetKeyboardFocusHere();
                focus = false;
            }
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
                // edges or faces: the selection
                const bool wantsEdges = p.type == "edges";
                const std::set<int>& chosen = wantsEdges ? edges : faces;
                std::string text;
                if (chosen.empty()) {
                    text = wantsEdges ? "还没选：在视图里单击棱，Shift 多选" : "还没选：在视图里单击面，Shift 多选";
                } else {
                    text = "已选 " + std::to_string(chosen.size()) + (wantsEdges ? " 条棱：" : " 个面：");
                    for (const int index : chosen) text += " #" + std::to_string(index);
                }
                const ImVec4 colour = chosen.empty() ? ui::kDim : ui::kAmber;
                ImGui::PushStyleColor(ImGuiCol_ChildBg, chosen.empty() ? ui::kField : mix(ui::kCard, ui::kAmber, 0.12f));
                ImGui::PushStyleColor(ImGuiCol_Border, chosen.empty() ? ui::kLine : mix(ui::kCard, ui::kAmber, 0.45f));
                ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(8.0f, 6.0f));
                ImGui::BeginChild("chosen", ImVec2(0.0f, 0.0f),
                                  ImGuiChildFlags_Borders | ImGuiChildFlags_AutoResizeY |
                                      ImGuiChildFlags_AlwaysUseWindowPadding);
                ImGui::PushStyleColor(ImGuiCol_Text, colour);
                ImGui::TextWrapped("%s", text.c_str());
                ImGui::PopStyleColor();
                ImGui::EndChild();
                ImGui::PopStyleVar();
                ImGui::PopStyleColor(2);
            }
            if (typed && ImGui::IsItemDeactivated() &&
                (ImGui::IsKeyPressed(ImGuiKey_Enter) || ImGui::IsKeyPressed(ImGuiKey_KeypadEnter))) {
                runNow = true;
            }
            ImGui::PopID();
        }
        if (!op.hint.empty()) {
            ImGui::PushFont(nullptr, 13.0f);
            ImGui::PushStyleColor(ImGuiCol_Text, ui::kDim);
            ImGui::TextWrapped("%s", op.hint.c_str());
            ImGui::PopStyleColor();
            ImGui::PopFont();
        }
        ImGui::Spacing();
        ImGui::BeginDisabled(!fits);
        ImGui::PushStyleColor(ImGuiCol_Button, ui::kAccent);
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, rgba(100, 158, 255));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive, rgba(58, 120, 230));
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 1.0f, 1.0f, 1.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 8.0f);
        if (ImGui::Button(("执行" + op.label).c_str(), ImVec2(-FLT_MIN, 34.0f))) runNow = true;
        ImGui::PopStyleVar();
        ImGui::PopStyleColor(4);
        ImGui::SetItemTooltip("在输入框里按回车也会执行");
        ImGui::EndDisabled();
        if (runNow && fits) execute(op.id, argumentsOf(op));
    }

    void toolCard(FormOp& op) {
        const float right = ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x;
        const Icon icon = iconOf(op.id);
        if (icon != Icon::None) {
            const ImVec2 p = ImGui::GetCursorScreenPos();
            ImDrawList* d = ImGui::GetWindowDrawList();
            const ImVec4 back = mix(ui::kCard, ui::kAccent, 0.2f);
            d->AddRectFilled(p, ImVec2(p.x + 38.0f, p.y + 38.0f), col32(back), 9.0f);
            drawIcon(d, icon, ImVec2(p.x + 19.0f, p.y + 19.0f), 10.0f, col32(ui::kAccentLight), col32(back));
            ImGui::Dummy(ImVec2(38.0f, 38.0f));
            ImGui::SameLine(0.0f, 10.0f);
        }
        ImGui::BeginGroup();
        ImGui::PushFont(nullptr, 17.0f);
        ImGui::TextUnformatted(op.label.c_str());
        ImGui::PopFont();
        ImGui::PushFont(nullptr, 12.5f);
        ImGui::TextColored(ui::kDim, "%s", op.api.c_str());
        ImGui::PopFont();
        ImGui::EndGroup();
        ImGui::SameLine(right - 24.0f);
        if (toolButton("close", "", Icon::Close, true, false, ImVec2(24.0f, 24.0f), ui::kCard, "关闭  Esc", 5.0f)) {
            tool.clear();
        }
        ImGui::Spacing();
        ImGui::Separator();
        ImGui::Spacing();
        form(op);
    }

    void rightPanel(float x, float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(x, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::Begin("##tools", nullptr, kPanel);
        ImGui::GetWindowDrawList()->AddLine(ImVec2(x, y), ImVec2(x, y + h), col32(ui::kLine));
        FormOp* op = tool.empty() ? nullptr : findOp(tool);
        ImGui::PushStyleColor(ImGuiCol_ChildBg, ui::kCard);
        ImGui::SetNextWindowSizeConstraints(ImVec2(0.0f, 0.0f), ImVec2(FLT_MAX, h * 0.62f));
        ImGui::BeginChild("tool", ImVec2(0.0f, 0.0f),
                          ImGuiChildFlags_Borders | ImGuiChildFlags_AutoResizeY | ImGuiChildFlags_AlwaysUseWindowPadding);
        if (op) {
            toolCard(*op);
        } else {
            ImGui::PushFont(nullptr, 16.0f);
            ImGui::TextUnformatted("选择一个工具");
            ImGui::PopFont();
            ImGui::PushStyleColor(ImGuiCol_Text, ui::kDim);
            ImGui::TextWrapped("点上方工具栏的图标，或在下面的操作库里选一项，它的参数会显示在这里。");
            ImGui::TextWrapped("按 %sK 可以按名称搜索全部 %zu 项操作。", ui::kMod, operationCount());
            ImGui::PopStyleColor();
        }
        ImGui::EndChild();
        ImGui::PopStyleColor();

        ImGui::Spacing();
        heading("操作库", std::to_string(operationCount()));
        ImGui::SetNextItemWidth(-FLT_MIN);
        ImGui::InputTextWithHint("##search", "搜索：圆角 / fillet / 阵列", &search);
        ImGui::BeginChild("library");
        const std::string wanted = lowered(search);
        for (std::size_t g = 0; g < groups.size(); ++g) {
            FormGroup& group = groups[g];
            const auto shown = [&](const FormOp& o) {
                return wanted.empty() || lowered(o.label).find(wanted) != std::string::npos ||
                       lowered(o.api).find(wanted) != std::string::npos;
            };
            const auto matches = std::count_if(group.ops.begin(), group.ops.end(), shown);
            if (!matches) continue;
            if (!wanted.empty()) ImGui::SetNextItemOpen(true);
            const std::string header =
                group.name + "    " + std::to_string(group.ops.size()) + "###g" + std::to_string(g);
            if (!section(header, g == 0)) continue;
            for (FormOp& o : group.ops) {
                if (!shown(o)) continue;
                ImGui::PushID(o.id.c_str());
                const float left = ImGui::GetCursorPosX();
                const float width = ImGui::GetContentRegionAvail().x;
                if (ImGui::Selectable(("   " + o.label).c_str(), o.id == tool, ImGuiSelectableFlags_AllowOverlap)) {
                    openTool(o.id);
                }
                if (ImGui::IsItemHovered() && !o.hint.empty()) {
                    ImGui::BeginTooltip();
                    ImGui::PushTextWrapPos(300.0f);
                    ImGui::TextUnformatted(o.hint.c_str());
                    ImGui::PopTextWrapPos();
                    ImGui::EndTooltip();
                }
                ImGui::PushFont(nullptr, 12.0f);
                ImGui::SameLine(left + width - ImGui::CalcTextSize(o.api.c_str()).x - 4.0f);
                ImGui::TextColored(ui::kFaint, "%s", o.api.c_str());
                ImGui::PopFont();
                ImGui::PopID();
            }
        }
        ImGui::EndChild();
        ImGui::End();
    }

    void statusBar(float y, float w, float h) {
        ImGui::SetNextWindowPos(ImVec2(0.0f, y));
        ImGui::SetNextWindowSize(ImVec2(w, h));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, ui::kBar);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        ImGui::Begin("##status", nullptr, kPanel | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
        ImDrawList* d = ImGui::GetWindowDrawList();
        d->AddLine(ImVec2(0.0f, y), ImVec2(w, y), col32(ui::kLine));
        ImGui::PushFont(nullptr, 13.0f);
        const float ty = y + (h - ImGui::GetFontSize()) * 0.5f;
        std::string selection;
        if (!edges.empty()) selection += "已选 " + std::to_string(edges.size()) + " 条棱";
        if (!faces.empty()) {
            selection += selection.empty() ? "已选 " : "、";
            selection += std::to_string(faces.size()) + " 个面";
        }
        const std::string counts = std::to_string(doc.items.size()) + " 个对象   ·   " + grouped(triangles.size()) +
                                   " 个三角形   ·   " + std::to_string(operationCount()) + " 项操作";
        const float countsW = ImGui::CalcTextSize(counts.c_str()).x;
        const float selectionW = selection.empty() ? 0.0f : ImGui::CalcTextSize(selection.c_str()).x + 28.0f;
        const float messageEnd = w - countsW - selectionW - 28.0f;
        d->AddCircleFilled(ImVec2(16.0f, y + h * 0.5f), 4.0f, col32(failed ? ui::kBad : ui::kGood));
        d->PushClipRect(ImVec2(26.0f, y), ImVec2(std::max(26.0f, messageEnd), y + h), true);
        d->AddText(ImVec2(28.0f, ty), col32(failed ? ui::kBad : ui::kText), message.c_str());
        d->PopClipRect();
        if (!selection.empty()) {
            d->AddText(ImVec2(w - countsW - selectionW - 4.0f, ty), col32(ui::kAmber), selection.c_str());
        }
        d->AddText(ImVec2(w - countsW - 14.0f, ty), col32(ui::kDim), counts.c_str());
        ImGui::SetCursorScreenPos(ImVec2(0.0f, y));
        ImGui::InvisibleButton("##message", ImVec2(std::max(1.0f, messageEnd), h));
        if (ImGui::IsItemHovered() && !message.empty()) {
            ImGui::BeginTooltip();
            ImGui::PushTextWrapPos(520.0f);
            ImGui::TextUnformatted(message.c_str());
            ImGui::PopTextWrapPos();
            ImGui::EndTooltip();
        }
        ImGui::PopFont();
        ImGui::End();
        ImGui::PopStyleVar();
        ImGui::PopStyleColor();
    }

    // ---- floating over the model

    void viewBar() {
        ImGui::SetNextWindowPos(ImVec2(area.x + 12.0f, area.y + 12.0f));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, rgba(30, 34, 40, 0.9f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 10.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(5.0f, 5.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(2.0f, 0.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1.0f);
        ImGui::Begin("##view", nullptr, kFloating);
        const ImVec2 size(30.0f, 30.0f);
        const ImVec4 under = rgba(30, 34, 40);
        const auto button = [&](const char* id, Icon icon, bool on, const char* tip) {
            return toolButton(id, "", icon, true, on, size, under, tip, 8.0f);
        };
        if (button("fit", Icon::Fit, false, "适应窗口  F")) fit(true);
        verticalRule(size.y, 4.0f);
        if (button("iso", Icon::Iso, false, "轴测  0")) look(-0.9, 0.5);
        ImGui::SameLine();
        if (button("front", Icon::Front, false, "前视  1")) look(-kPi / 2.0, 0.0);
        ImGui::SameLine();
        if (button("right", Icon::Right, false, "右视  3")) look(0.0, 0.0);
        ImGui::SameLine();
        if (button("top", Icon::Top, false, "俯视  7")) look(-kPi / 2.0, 1.55);
        verticalRule(size.y, 4.0f);
        if (button("edges", Icon::Edges, showEdges, "显示棱  E")) {
            showEdges = !showEdges;
            stale = true;
        }
        ImGui::SameLine();
        if (button("wire", Icon::Wire, showWire, "三角形线框  W")) {
            showWire = !showWire;
            stale = true;
        }
        ImGui::SameLine();
        if (button("grid", Icon::Grid, showGrid, "网格与坐标轴  G")) {
            showGrid = !showGrid;
            stale = true;
        }
        ImGui::End();
        ImGui::PopStyleVar(4);
        ImGui::PopStyleColor();
    }

    // With nothing to show: a way in.
    void welcome() {
        if (!doc.items.empty()) return;
        ImGui::SetNextWindowPos(ImVec2(area.x + area.w * 0.5f, area.y + area.h * 0.46f), ImGuiCond_Always,
                                ImVec2(0.5f, 0.5f));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, rgba(30, 34, 40, 0.94f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 14.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(26.0f, 22.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1.0f);
        ImGui::Begin("##welcome", nullptr, kFloating);
        ImGui::PushFont(nullptr, 22.0f);
        ImGui::TextUnformatted("开始建模");
        ImGui::PopFont();
        ImGui::TextColored(ui::kDim, "从一个基本体开始，或把 STEP / STL 文件拖进窗口");
        ImGui::Dummy(ImVec2(0.0f, 8.0f));
        const Tool starts[] = {{"box", "长方体", Icon::Box}, {"cylinder", "圆柱", Icon::Cylinder},
                               {"sphere", "球", Icon::Sphere}, {"torus", "圆环", Icon::Torus},
                               {"importStep", "导入 STEP", Icon::Import}};
        bool first = true;
        for (const Tool& t : starts) {
            if (!first) ImGui::SameLine(0.0f, 8.0f);
            first = false;
            const FormOp* op = findOp(t.op);
            if (!op) continue;
            if (toolButton(t.op, t.label, t.icon, true, false, ImVec2(78.0f, 70.0f), rgba(36, 40, 47),
                           tipOf(*op).c_str(), 12.0f)) {
                if (op->target == "none" && std::string(t.op) != "importStep") runTool(t.op);
                openTool(t.op);
            }
        }
        ImGui::Dummy(ImVec2(0.0f, 6.0f));
        ImGui::TextColored(ui::kFaint, "%sK 搜索全部 %zu 项操作 · 帮助菜单里有快捷键", ui::kMod, operationCount());
        ImGui::End();
        ImGui::PopStyleVar(3);
        ImGui::PopStyleColor();
    }

    void openPalette() {
        paletteOpen = true;
        paletteFocus = true;
        paletteText.clear();
        paletteIndex = 0;
    }

    // Every operation by name or API, from the keyboard.
    void palette() {
        if (!paletteOpen) return;
        const float width = std::min(600.0f, area.w - 40.0f);
        const ImVec2 at(area.x + (area.w - width) * 0.5f, area.y + 56.0f);
        ImGui::SetNextWindowPos(at);
        ImGui::SetNextWindowSize(ImVec2(width, 0.0f));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, rgba(33, 37, 44, 0.98f));
        ImGui::PushStyleColor(ImGuiCol_FrameBg, rgba(33, 37, 44, 0.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 12.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(10.0f, 10.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1.0f);
        ImGui::Begin("##palette", nullptr,
                     ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                         ImGuiWindowFlags_AlwaysAutoResize);
        const ImVec2 wp = ImGui::GetWindowPos();
        const ImVec2 ws = ImGui::GetWindowSize();
        ImDrawList* shadow = ImGui::GetBackgroundDrawList();
        for (int k = 1; k <= 4; ++k) {
            const float g = 4.0f * static_cast<float>(k);
            shadow->AddRectFilled(ImVec2(wp.x - g, wp.y - g + 6.0f), ImVec2(wp.x + ws.x + g, wp.y + ws.y + g + 6.0f),
                                  IM_COL32(0, 0, 0, 22), 12.0f + g);
        }

        const ImVec2 p = ImGui::GetCursorScreenPos();
        drawIcon(ImGui::GetWindowDrawList(), Icon::Search, ImVec2(p.x + 14.0f, p.y + 16.0f), 7.5f, col32(ui::kDim), 0);
        ImGui::SetCursorScreenPos(ImVec2(p.x + 30.0f, p.y));
        ImGui::PushFont(nullptr, 17.0f);
        ImGui::SetNextItemWidth(-FLT_MIN);
        if (paletteFocus) {
            ImGui::SetKeyboardFocusHere();
            paletteFocus = false;
        }
        if (ImGui::InputTextWithHint("##q", "输入命令名称或 API：圆角、fillet、cylinder…", &paletteText)) paletteIndex = 0;
        ImGui::PopFont();
        ImGui::Separator();

        // the operations that match, best first: those whose names start with what is typed
        const std::string wanted = lowered(paletteText);
        std::vector<std::pair<int, FormOp*>> found;
        for (FormGroup& group : groups) {
            for (FormOp& op : group.ops) {
                const std::string label = lowered(op.label);
                const std::string api = lowered(op.api);
                const std::string id = lowered(op.id);
                int score = -1;
                if (wanted.empty()) {
                    score = 0;
                } else if (label.rfind(wanted, 0) == 0 || id.rfind(wanted, 0) == 0) {
                    score = 3;
                } else if (label.find(wanted) != std::string::npos || id.find(wanted) != std::string::npos) {
                    score = 2;
                } else if (api.find(wanted) != std::string::npos || lowered(group.name).find(wanted) != std::string::npos) {
                    score = 1;
                }
                if (score >= 0) found.emplace_back(score, &op);
            }
        }
        std::stable_sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        if (found.size() > 10) found.resize(10);
        const int count = static_cast<int>(found.size());
        if (count > 0) {
            if (ImGui::IsKeyPressed(ImGuiKey_DownArrow)) paletteIndex = (paletteIndex + 1) % count;
            if (ImGui::IsKeyPressed(ImGuiKey_UpArrow)) paletteIndex = (paletteIndex + count - 1) % count;
            paletteIndex = std::clamp(paletteIndex, 0, count - 1);
        }
        const auto groupOf = [&](const FormOp* op) -> const std::string& {
            for (const FormGroup& group : groups) {
                for (const FormOp& o : group.ops) {
                    if (&o == op) return group.name;
                }
            }
            return search;
        };
        std::string chosen;
        for (int k = 0; k < count; ++k) {
            const FormOp& op = *found[static_cast<std::size_t>(k)].second;
            ImGui::PushID(k);
            const ImVec2 r = ImGui::GetCursorScreenPos();
            const float rw = ImGui::GetContentRegionAvail().x;
            const float rh = 36.0f;
            if (ImGui::InvisibleButton("##op", ImVec2(rw, rh))) chosen = op.id;
            if (ImGui::IsItemHovered() && ImGui::GetIO().MouseDelta.x * ImGui::GetIO().MouseDelta.y != 0.0f) {
                paletteIndex = k;
            }
            ImDrawList* d = ImGui::GetWindowDrawList();
            const bool lit = k == paletteIndex;
            if (lit) d->AddRectFilled(r, ImVec2(r.x + rw, r.y + rh), col32(ui::kAccent, 0.22f), 8.0f);
            const Icon icon = iconOf(op.id);
            const ImU32 fg = col32(lit ? ui::kAccentLight : ui::kDim);
            if (icon != Icon::None) drawIcon(d, icon, ImVec2(r.x + 18.0f, r.y + rh * 0.5f), 7.5f, fg, 0);
            d->AddText(ImVec2(r.x + 36.0f, r.y + (rh - ImGui::GetFontSize()) * 0.5f), col32(ui::kText), op.label.c_str());
            const float labelEnd = r.x + 48.0f + ImGui::CalcTextSize(op.label.c_str()).x;
            ImGui::PushFont(nullptr, 12.5f);
            d->AddText(ImVec2(labelEnd, r.y + (rh - ImGui::GetFontSize()) * 0.5f), col32(ui::kFaint),
                       groupOf(&op).c_str());
            const float aw = ImGui::CalcTextSize(op.api.c_str()).x;
            d->AddText(ImVec2(r.x + rw - aw - 12.0f, r.y + (rh - ImGui::GetFontSize()) * 0.5f), col32(ui::kDim),
                       op.api.c_str());
            ImGui::PopFont();
            ImGui::PopID();
        }
        if (count == 0) ImGui::TextColored(ui::kDim, "没有找到“%s”", paletteText.c_str());
        ImGui::PushFont(nullptr, 12.0f);
        ImGui::TextColored(ui::kFaint, "↑↓ 选择   回车 打开   Esc 关闭");
        ImGui::PopFont();

        if (count > 0 && (ImGui::IsKeyPressed(ImGuiKey_Enter) || ImGui::IsKeyPressed(ImGuiKey_KeypadEnter))) {
            chosen = found[static_cast<std::size_t>(paletteIndex)].second->id;
        }
        const bool outside = ImGui::IsMouseClicked(0) && !ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows);
        if (!chosen.empty()) {
            openTool(chosen);
            paletteOpen = false;
        } else if (ImGui::IsKeyPressed(ImGuiKey_Escape) || outside) {
            paletteOpen = false;
        }
        ImGui::End();
        ImGui::PopStyleVar(3);
        ImGui::PopStyleColor(2);
    }

    // The mouse over the model: turn, move, zoom, pick; and the keys.
    void steer() {
        ImGuiIO& io = ImGui::GetIO();
        const bool inside = area.holds(io.MousePos) && !io.WantCaptureMouse && !paletteOpen;
        gizmoHover = inside && dragging < 0 ? gizmoAt(io.MousePos) : -1;
        if (dragging < 0 && inside) {
            if (gizmoHover >= 0) {
                if (ImGui::IsMouseClicked(0)) lookAlong(gizmoHover);
            } else {
                for (int button = 0; button < 3; ++button) {
                    if (ImGui::IsMouseClicked(button)) {
                        dragging = button;
                        panning = button != 0 || io.KeyShift;
                        moved = 0.0f;
                    }
                }
            }
        }
        if (dragging >= 0) {
            if (ImGui::IsMouseDown(dragging)) {
                moved += std::abs(io.MouseDelta.x) + std::abs(io.MouseDelta.y);
                if (moved >= 4.0f) animating = false;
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
        if (inside && io.MouseWheel != 0.0f) zoomAt(io.MousePos, std::exp(-io.MouseWheel * 0.12));

        // what a click would pick, lit before it is clicked
        hoverItem = 0;
        hoverFace = -1;
        hoverEdge = -1;
        if (inside && dragging < 0 && gizmoHover < 0 && triangles.size() <= 600000) {
            int item = 0, face = -1, edge = -1;
            if (hit(io.MousePos, item, face, edge)) {
                hoverItem = item;
                hoverFace = face;
                hoverEdge = edge;
            }
        }
        if (hoverItem || gizmoHover >= 0) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);

        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_K, ImGuiInputFlags_RouteGlobal)) {
            if (paletteOpen) {
                paletteOpen = false;
            } else {
                openPalette();
            }
        }
        if (!io.WantTextInput && !paletteOpen) {
            if (ImGui::IsKeyPressed(ImGuiKey_Escape)) {
                if (!faces.empty() || !edges.empty()) {
                    clearSelection();
                } else {
                    tool.clear();
                }
            }
            const bool plain = !io.KeyCtrl && !io.KeySuper && !io.KeyAlt;
            if (plain) {
                if (ImGui::IsKeyPressed(ImGuiKey_F, false)) fit(true);
                if (ImGui::IsKeyPressed(ImGuiKey_0, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad0, false)) look(-0.9, 0.5);
                if (ImGui::IsKeyPressed(ImGuiKey_1, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad1, false)) look(-kPi / 2.0, 0.0);
                if (ImGui::IsKeyPressed(ImGuiKey_3, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad3, false)) look(0.0, 0.0);
                if (ImGui::IsKeyPressed(ImGuiKey_7, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad7, false)) look(-kPi / 2.0, 1.55);
                if (ImGui::IsKeyPressed(ImGuiKey_E, false)) {
                    showEdges = !showEdges;
                    stale = true;
                }
                if (ImGui::IsKeyPressed(ImGuiKey_W, false)) {
                    showWire = !showWire;
                    stale = true;
                }
                if (ImGui::IsKeyPressed(ImGuiKey_G, false)) {
                    showGrid = !showGrid;
                    stale = true;
                }
                if ((ImGui::IsKeyPressed(ImGuiKey_Delete, false) || ImGui::IsKeyPressed(ImGuiKey_Backspace, false)) &&
                    current()) {
                    runTool("delete");
                }
            }
        }
        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z, ImGuiInputFlags_RouteGlobal)) {
            stepBack(true);
        } else if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_Z, ImGuiInputFlags_RouteGlobal)) {
            stepBack(false);
        }
    }

    // Drawn over the model: what the mouse is over, the chosen edges (thicker
    // than OpenGL lines can be), the gizmo, a line of help and the last result.
    void overlay() {
        ImDrawList* draw = ImGui::GetBackgroundDrawList();
        draw->PushClipRect(ImVec2(area.x, area.y), ImVec2(area.x + area.w, area.y + area.h), true);
        const auto line = [&](const Vec3& p, const Vec3& q, ImU32 color, float thickness) {
            ImVec2 a, b;
            if (project(p, a) && project(q, b)) draw->AddLine(a, b, color, thickness);
        };
        const auto edgeOf = [&](const Item* it, int e) -> const std::vector<Vec3>* {
            if (!it || !it->exact || !it->view || hidden.count(it->id) || !showEdges) return nullptr;
            if (e < 0 || static_cast<std::size_t>(e) >= it->view->edges.size()) return nullptr;
            return &it->view->edges[static_cast<std::size_t>(e)].points;
        };
        const auto shadeFace = [&](const Item* it, int f, ImU32 colour) {
            if (!it || !it->view || hidden.count(it->id) || f < 0 || static_cast<std::size_t>(f) >= it->view->faces.size()) return;
            const std::vector<Vec3>& points = it->view->faces[static_cast<std::size_t>(f)];
            if (points.size() > 60000) return;
            const ImDrawListFlags flags = draw->Flags;
            draw->Flags &= ~ImDrawListFlags_AntiAliasedFill;
            for (std::size_t i = 0; i + 2 < points.size(); i += 3) {
                ImVec2 a, b, c;
                if (project(points[i], a) && project(points[i + 1], b) && project(points[i + 2], c)) {
                    draw->AddTriangleFilled(a, b, c, colour);
                }
            }
            draw->Flags = flags;
        };

        Item* item = current();
        Item* hovered = hoverItem ? doc.find(hoverItem) : nullptr;
        const ImU32 hoverFill = IM_COL32(255, 196, 110, 44);
        const ImU32 hoverLine = IM_COL32(255, 205, 130, 230);
        if (listFace >= 0) shadeFace(item, listFace, hoverFill);
        if (hovered && hoverFace >= 0 && !(hovered == item && faces.count(hoverFace))) shadeFace(hovered, hoverFace, hoverFill);
        for (const int e : edges) {
            if (const auto* points = edgeOf(item, e)) {
                for (std::size_t i = 0; i + 1 < points->size(); ++i) line((*points)[i], (*points)[i + 1], col32(ui::kAmber), 3.0f);
            }
        }
        for (const auto& [it, e] : {std::pair<Item*, int>{hovered, hoverEdge}, {item, listEdge}}) {
            if (const auto* points = edgeOf(it, e)) {
                for (std::size_t i = 0; i + 1 < points->size(); ++i) line((*points)[i], (*points)[i + 1], hoverLine, 2.5f);
            }
        }

        // the gizmo
        const ImVec2 c = gizmoCentre();
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        const bool near = std::hypot(mouse.x - c.x, mouse.y - c.y) < kGizmoReach + 18.0f;
        draw->AddCircleFilled(c, kGizmoReach + 15.0f, IM_COL32(255, 255, 255, near ? 18 : 9));
        static const ImU32 kAxisColour[3] = {IM_COL32(232, 88, 88, 255), IM_COL32(112, 192, 98, 255),
                                             IM_COL32(84, 142, 242, 255)};
        static const char* const kAxisName[3] = {"X", "Y", "Z"};
        ImGui::PushFont(nullptr, 11.5f);
        for (const Ball& b : gizmoBalls()) {
            const ImU32 colour = kAxisColour[b.axis % 3];
            const bool positive = b.axis < 3;
            const float r = positive ? 10.0f : 7.5f;
            if (positive) {
                draw->AddLine(c, b.at, colour, 2.0f);
                draw->AddCircleFilled(b.at, r, colour);
                const ImVec2 ts = ImGui::CalcTextSize(kAxisName[b.axis]);
                draw->AddText(ImVec2(b.at.x - ts.x * 0.5f, b.at.y - ts.y * 0.5f), IM_COL32(18, 20, 24, 255),
                              kAxisName[b.axis]);
            } else {
                draw->AddCircleFilled(b.at, r, faded(colour, 0.25f));
                draw->AddCircle(b.at, r, faded(colour, 0.8f), 0, 1.5f);
            }
            if (gizmoHover == b.axis) draw->AddCircle(b.at, r + 3.0f, IM_COL32(255, 255, 255, 220), 0, 1.5f);
        }
        ImGui::PopFont();

        // a line of help
        ImGui::PushFont(nullptr, 12.5f);
        const std::string help = std::string("左键旋转 · 右键平移 · 滚轮缩放 · 单击选择 · Shift 多选 · ") + ui::kMod + "K 命令";
        const ImVec2 hs = ImGui::CalcTextSize(help.c_str());
        draw->AddText(ImVec2(area.x + 14.0f, area.y + area.h - hs.y - 12.0f), IM_COL32(150, 160, 176, 170), help.c_str());
        ImGui::PopFont();

        // the last result, for a few seconds
        if (toastLeft > 0.0f && !toast.empty()) {
            const float alpha = std::min(1.0f, toastLeft / 0.35f);
            const float size = 14.0f;
            ImFont* font = ImGui::GetFont();
            const float wrap = std::min(520.0f, area.w - 100.0f);
            const ImVec2 ts = font->CalcTextSizeA(size, FLT_MAX, wrap, toast.c_str());
            const float pw = ts.x + 54.0f;
            const float ph = ts.y + 20.0f;
            const ImVec2 p0(area.x + (area.w - pw) * 0.5f, area.y + area.h - ph - 44.0f);
            const ImVec2 p1(p0.x + pw, p0.y + ph);
            draw->AddRectFilled(ImVec2(p0.x, p0.y + 4.0f), ImVec2(p1.x, p1.y + 4.0f), IM_COL32(0, 0, 0, static_cast<int>(70 * alpha)), 12.0f);
            draw->AddRectFilled(p0, p1, col32(rgba(38, 42, 50), 0.97f * alpha), 12.0f);
            draw->AddRect(p0, p1, col32(toastError ? ui::kBad : ui::kLine, 0.8f * alpha), 12.0f);
            const ImVec2 dot(p0.x + 21.0f, p0.y + ph * 0.5f);
            draw->AddCircleFilled(dot, 9.0f, col32(toastError ? ui::kBad : ui::kGood, alpha));
            const ImU32 mark = IM_COL32(255, 255, 255, static_cast<int>(255 * alpha));
            if (toastError) {
                draw->AddLine(ImVec2(dot.x, dot.y - 4.5f), ImVec2(dot.x, dot.y + 1.0f), mark, 2.0f);
                draw->AddCircleFilled(ImVec2(dot.x, dot.y + 4.0f), 1.2f, mark);
            } else {
                draw->AddLine(ImVec2(dot.x - 4.0f, dot.y), ImVec2(dot.x - 1.0f, dot.y + 3.0f), mark, 2.0f);
                draw->AddLine(ImVec2(dot.x - 1.0f, dot.y + 3.0f), ImVec2(dot.x + 4.5f, dot.y - 3.5f), mark, 2.0f);
            }
            draw->AddText(font, size, ImVec2(p0.x + 40.0f, p0.y + 10.0f), col32(ui::kText, alpha), toast.c_str(),
                          nullptr, wrap);
        }
        draw->PopClipRect();
    }

    // One frame of the panels; the model is drawn afterwards by paint().
    void frame() {
        const ImGuiIO& io = ImGui::GetIO();
        animate(io.DeltaTime);
        toastLeft = std::max(0.0f, toastLeft - io.DeltaTime);
        if (stale) rebuild();  // also makes what the lists show
        menu();
        const float top = ImGui::GetFrameHeight();
        const float bar = 62.0f;
        const float bottom = 28.0f;
        const float left = std::min(300.0f, io.DisplaySize.x * 0.26f);
        const float right = std::min(350.0f, io.DisplaySize.x * 0.3f);
        const float y0 = top + bar;
        const float height = std::max(1.0f, io.DisplaySize.y - y0 - bottom);
        area = {left, y0, std::max(1.0f, io.DisplaySize.x - left - right), height};
        listFace = -1;
        listEdge = -1;
        toolbar(top, io.DisplaySize.x, bar);
        leftPanel(0.0f, y0, left, height);
        rightPanel(io.DisplaySize.x - right, y0, right, height);
        statusBar(y0 + height, io.DisplaySize.x, bottom);
        viewBar();
        welcome();
        palette();
        viewProj = viewProjection(orbit, area.w / area.h);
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
        glClear(GL_DEPTH_BUFFER_BIT);
        static const float kTop[3] = {0.235f, 0.262f, 0.305f};
        static const float kBottom[3] = {0.102f, 0.112f, 0.132f};
        const EyeFrame e = frameOf(orbit);
        painter.draw(viewProj, e.eye, (e.back * 0.55 + e.up * 0.65 + e.right * 0.5).normalized(),
                     (e.back * 0.4 - e.right * 0.8 - e.up * 0.15).normalized(), kTop, kBottom);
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
    // symbols the Chinese fonts lack (the command key, arrows), taken from another font
    static const char* const kSymbols[] = {
        "/System/Library/Fonts/Apple Symbols.ttf",
        "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    };
    ImGuiIO& io = ImGui::GetIO();
    for (const char* path : kFonts) {
        if (std::filesystem::exists(path) && io.Fonts->AddFontFromFileTTF(path, 15.0f)) {
            for (const char* symbols : kSymbols) {
                if (!std::filesystem::exists(symbols)) continue;
                ImFontConfig merge;
                merge.MergeMode = true;
                io.Fonts->AddFontFromFileTTF(symbols, 15.0f, &merge);
                break;
            }
            return;
        }
    }
    std::fprintf(stderr, "cad_gui: no font with Chinese was found; the labels will not be readable\n");
    io.Fonts->AddFontDefault();
}

}  // namespace

int main(int argc, char** argv) {
    std::string shot;
    std::string state;  // for the picture: the example, "empty" or "palette"
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--selftest") {
            return selfTest() > 2 ? 1 : 0;  // two refuse their example values on purpose
        } else if (arg == "--shot" && i + 1 < argc) {
            shot = argv[++i];
        } else if (arg == "--state" && i + 1 < argc) {
            state = argv[++i];
        } else if (arg == "--help" || arg == "-h") {
            std::printf("usage: cad_gui [FILE.step|FILE.stl ...]\n"
                        "       cad_gui --selftest        run every operation once, without a window\n"
                        "       cad_gui --shot FILE.png   draw an example and save the window as a picture\n"
                        "               [--state empty|palette]  ... or the empty window, or the command search\n");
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
    SDL_Window* window = SDL_CreateWindow("CAD 建模", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 1440, 900,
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
    ImGui::StyleColorsDark();
    applyTheme();
    loadFont();
    ImGui_ImplSDL2_InitForOpenGL(window, context);
    ImGui_ImplOpenGL3_Init("#version 150");

    int status = 0;
    try {
        Painter painter;
        painter.start();
        App app;
        for (const std::string& file : files) app.open(file);
        if (!shot.empty() && state != "empty") {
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
            app.tool = "fillet";
            app.fit();
            if (state == "palette") {
                app.openPalette();
                app.paletteText = "fil";
                app.toastLeft = 0.0f;
            }
        }

        int quiet = 0;
        for (int frame = 0; !app.quit; ++frame) {
            // Nothing happening: sleep until something does.
            if (quiet > 4 && shot.empty() && !app.busy()) SDL_WaitEventTimeout(nullptr, 250);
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
            glClearColor(0.114f, 0.125f, 0.149f, 1.0f);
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

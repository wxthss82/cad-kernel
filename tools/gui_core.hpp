// The part the two front ends share: the document, the table of operations
// and the function that runs one of them. cad_gui.cpp (the window) and
// cad_web.cpp (the page in the browser) each include this once, so an
// operation added here appears in both.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/cad.hpp"

namespace cadgui {

using namespace cad;

// What a front end keeps to show an item; each front end defines its own.
struct View;

[[noreturn]] void bad(const std::string& what) { throw std::invalid_argument(what); }

// ---------------------------------------------------------------- JSON

struct Json {
    enum Kind { Null, Bool, Num, Str, Arr, Obj } kind = Null;
    bool flag = false;
    double num = 0.0;
    std::string str;
    std::vector<Json> items;
    std::vector<std::pair<std::string, Json>> fields;

    const Json* find(const std::string& key) const {
        for (const auto& f : fields) {
            if (f.first == key) return &f.second;
        }
        return nullptr;
    }
};

class JsonParser {
public:
    explicit JsonParser(const std::string& text) : s_(text) {}
    Json parse() {
        Json v = value();
        skip();
        if (i_ != s_.size()) bad("request: unexpected text after the JSON value");
        return v;
    }

private:
    void skip() {
        while (i_ < s_.size() && std::isspace(static_cast<unsigned char>(s_[i_]))) ++i_;
    }
    char peek() {
        skip();
        if (i_ >= s_.size()) bad("request: the JSON ends too early");
        return s_[i_];
    }
    Json value() {
        const char c = peek();
        Json v;
        if (c == '{') {
            v.kind = Json::Obj;
            ++i_;
            while (peek() != '}') {
                const std::string key = string();
                if (peek() != ':') bad("request: ':' expected");
                ++i_;
                v.fields.emplace_back(key, value());
                if (peek() == ',') ++i_;
            }
            ++i_;
        } else if (c == '[') {
            v.kind = Json::Arr;
            ++i_;
            while (peek() != ']') {
                v.items.push_back(value());
                if (peek() == ',') ++i_;
            }
            ++i_;
        } else if (c == '"') {
            v.kind = Json::Str;
            v.str = string();
        } else if (s_.compare(i_, 4, "true") == 0) {
            v.kind = Json::Bool;
            v.flag = true;
            i_ += 4;
        } else if (s_.compare(i_, 5, "false") == 0) {
            v.kind = Json::Bool;
            i_ += 5;
        } else if (s_.compare(i_, 4, "null") == 0) {
            i_ += 4;
        } else {
            char* end = nullptr;
            v.kind = Json::Num;
            v.num = std::strtod(s_.c_str() + i_, &end);
            if (end == s_.c_str() + i_) bad("request: a JSON value is expected");
            i_ = static_cast<std::size_t>(end - s_.c_str());
        }
        return v;
    }
    std::string string() {
        if (peek() != '"') bad("request: a string is expected");
        ++i_;
        std::string out;
        while (i_ < s_.size() && s_[i_] != '"') {
            char c = s_[i_++];
            if (c == '\\' && i_ < s_.size()) {
                c = s_[i_++];
                if (c == 'n') {
                    c = '\n';
                } else if (c == 't') {
                    c = '\t';
                } else if (c == 'r') {
                    c = '\r';
                } else if (c == 'u' && i_ + 4 <= s_.size()) {
                    // UTF-8 for the code point (the page sends text as is,
                    // so this only meets the odd control character).
                    const unsigned code =
                        static_cast<unsigned>(std::strtoul(s_.substr(i_, 4).c_str(), nullptr, 16));
                    i_ += 4;
                    if (code < 0x80) {
                        out += static_cast<char>(code);
                    } else if (code < 0x800) {
                        out += static_cast<char>(0xC0 | (code >> 6));
                        out += static_cast<char>(0x80 | (code & 0x3F));
                    } else {
                        out += static_cast<char>(0xE0 | (code >> 12));
                        out += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
                        out += static_cast<char>(0x80 | (code & 0x3F));
                    }
                    continue;
                }
            }
            out += c;
        }
        if (i_ >= s_.size()) bad("request: a string is not closed");
        ++i_;
        return out;
    }

    const std::string& s_;
    std::size_t i_ = 0;
};

// ---------------------------------------------------------------- arguments

struct Args {
    const Json* args = nullptr;

    const Json& at(const std::string& name) const {
        const Json* v = args ? args->find(name) : nullptr;
        if (!v) bad("the value '" + name + "' is missing");
        return *v;
    }
    static double toNumber(const Json& v, const std::string& name) {
        if (v.kind == Json::Num) return v.num;
        if (v.kind == Json::Str) {
            char* end = nullptr;
            const double x = std::strtod(v.str.c_str(), &end);
            if (end != v.str.c_str() && *end == '\0') return x;
        }
        bad("'" + name + "' must be a number");
    }
    double num(const std::string& name) const { return toNumber(at(name), name); }
    int whole(const std::string& name) const { return static_cast<int>(std::lround(num(name))); }
    double degrees(const std::string& name) const { return num(name) * kPi / 180.0; }
    bool flag(const std::string& name) const {
        const Json* v = args ? args->find(name) : nullptr;
        return v && v->kind == Json::Bool && v->flag;
    }
    std::string text(const std::string& name) const {
        const Json& v = at(name);
        if (v.kind != Json::Str) bad("'" + name + "' must be text");
        return v.str;
    }
    Vec3 vec(const std::string& name) const {
        const Json& v = at(name);
        if (v.kind != Json::Arr || v.items.size() != 3) bad("'" + name + "' must be three numbers");
        return {toNumber(v.items[0], name), toNumber(v.items[1], name), toNumber(v.items[2], name)};
    }
};

std::string trim(const std::string& s) {
    std::size_t a = 0;
    std::size_t b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::vector<std::string> split(const std::string& s, const char* separators) {
    std::vector<std::string> out;
    std::string piece;
    for (const char c : s) {
        if (std::strchr(separators, c)) {
            if (!trim(piece).empty()) out.push_back(trim(piece));
            piece.clear();
        } else {
            piece += c;
        }
    }
    if (!trim(piece).empty()) out.push_back(trim(piece));
    return out;
}

std::vector<double> numbers(const std::string& field) {
    std::vector<double> out;
    for (const std::string& token : split(field, ", \t")) {
        char* end = nullptr;
        out.push_back(std::strtod(token.c_str(), &end));
        if (end == token.c_str() || *end != '\0') bad("'" + token + "' is not a number");
    }
    return out;
}

Vec3 point3(const std::string& field) {
    const std::vector<double> n = numbers(field);
    if (n.size() != 3) bad("'" + field + "' must be three numbers: x, y, z");
    return {n[0], n[1], n[2]};
}

double one(const std::string& field) {
    const std::vector<double> n = numbers(field);
    if (n.size() != 1) bad("'" + field + "' must be one number");
    return n[0];
}

// "x,y; x,y; ..." or one point to a line.
std::vector<Vec2> points2(const std::string& text) {
    std::vector<Vec2> out;
    for (const std::string& field : split(text, ";\n")) {
        const std::vector<double> n = numbers(field);
        if (n.size() != 2) bad("'" + field + "' must be two numbers");
        out.push_back({n[0], n[1]});
    }
    return out;
}

std::vector<Vec3> points3(const std::string& text) {
    std::vector<Vec3> out;
    for (const std::string& field : split(text, ";\n")) out.push_back(point3(field));
    return out;
}

// One description to a line: a word, then values separated by ';'.
std::vector<std::vector<std::string>> descriptions(const std::string& text) {
    std::vector<std::vector<std::string>> out;
    for (const std::string& line : split(text, "\n")) {
        if (line[0] == '#') continue;
        out.push_back(split(line, ";"));
    }
    return out;
}

void need(const std::vector<std::string>& f, std::size_t count, const char* form) {
    if (f.size() != count) bad("'" + f[0] + "' is written: " + form);
}

nurbs::Curve curveOf(const std::vector<std::string>& f) {
    const std::string& kind = f[0];
    if (kind == "circle") {
        need(f, 4, "circle; centre; normal; radius");
        return nurbs::circle(point3(f[1]), point3(f[2]), one(f[3]));
    }
    if (kind == "line") {
        need(f, 3, "line; from; to");
        return nurbs::line(point3(f[1]), point3(f[2]));
    }
    if (kind == "arc") {
        need(f, 6, "arc; centre; x radius vector; y radius vector; from degrees; to degrees");
        return nurbs::arc(point3(f[1]), point3(f[2]), point3(f[3]), one(f[4]) * kPi / 180.0,
                          one(f[5]) * kPi / 180.0);
    }
    std::vector<Vec3> points;
    if (kind == "interpolate" || kind == "bezier") {
        for (std::size_t i = 1; i < f.size(); ++i) points.push_back(point3(f[i]));
        return kind == "bezier" ? nurbs::bezier(points)
                                : nurbs::interpolate(points, points.size() > 3 ? 3 : 2);
    }
    if (kind == "uniform") {
        if (f.size() < 3) bad("'uniform' is written: uniform; degree; point; point; ...");
        for (std::size_t i = 2; i < f.size(); ++i) points.push_back(point3(f[i]));
        return nurbs::uniform(static_cast<int>(one(f[1])), points);
    }
    bad("unknown curve '" + kind + "': use circle, line, arc, interpolate, bezier or uniform");
}

nurbs::Curve oneCurve(const std::string& text) {
    const auto all = descriptions(text);
    if (all.size() != 1) bad("exactly one curve is expected");
    return curveOf(all[0]);
}

nurbs::Surface surfaceOf(const std::vector<std::string>& f) {
    const std::string& kind = f[0];
    if (kind == "sphere") {
        need(f, 3, "sphere; centre; radius");
        return nurbs::sphere(point3(f[1]), one(f[2]));
    }
    if (kind == "torus") {
        need(f, 5, "torus; centre; axis; major radius; minor radius");
        return nurbs::torus(point3(f[1]), point3(f[2]), one(f[3]), one(f[4]));
    }
    if (kind == "cylinder") {
        need(f, 5, "cylinder; base; axis; radius; height");
        return nurbs::cylinder(point3(f[1]), point3(f[2]), one(f[3]), one(f[4]));
    }
    if (kind == "bilinear") {
        need(f, 5, "bilinear; p00; p10; p01; p11");
        return nurbs::bilinear(point3(f[1]), point3(f[2]), point3(f[3]), point3(f[4]));
    }
    bad("unknown surface '" + kind + "': use sphere, torus, cylinder or bilinear");
}

brep::Path pathOf(const Args& a) {
    brep::Path path(a.vec("start"), a.vec("direction"));
    for (const std::string& line : split(a.text("path"), "\n;")) {
        const std::vector<std::string> w = split(line, " \t");
        if (w[0] == "line" && w.size() == 2) {
            path.line(one(w[1]));
        } else if (w[0] == "arc" && w.size() == 4) {
            path.arc(one(w[1]), one(w[2]) * kPi / 180.0, point3(w[3]));
        } else {
            bad("a path piece is written 'line LENGTH' or 'arc RADIUS DEGREES tx,ty,tz': " + line);
        }
    }
    return path;
}

// ---------------------------------------------------------------- document

struct Item {
    int id = 0;
    std::string name;
    bool exact = true;  // a brep::Body; otherwise a polygon mesh
    brep::Body body;
    Solid mesh;
    // What the front end shows of it; emptied whenever the item changes.
    std::shared_ptr<const View> view;
};

struct Doc {
    std::vector<Item> items;
    int nextId = 1;
    int segments = 48;

    Item* find(int id) {
        for (Item& item : items) {
            if (item.id == id) return &item;
        }
        return nullptr;
    }
    std::string freeName(const std::string& base) const {
        for (int n = 1;; ++n) {
            const std::string name = base + std::to_string(n);
            bool taken = false;
            for (const Item& item : items) taken = taken || item.name == name;
            if (!taken) return name;
        }
    }
    int add(brep::Body body, const std::string& base) {
        Item item;
        item.id = nextId++;
        item.name = freeName(base);
        body.name = item.name;
        item.body = std::move(body);
        items.push_back(std::move(item));
        return items.back().id;
    }
    int add(Solid mesh, const std::string& base) {
        Item item;
        item.id = nextId++;
        item.name = freeName(base);
        item.exact = false;
        item.mesh = std::move(mesh);
        items.push_back(std::move(item));
        return items.back().id;
    }
    void remove(int id) {
        items.erase(std::remove_if(items.begin(), items.end(),
                                   [&](const Item& item) { return item.id == id; }),
                    items.end());
    }
};

// ---------------------------------------------------------------- operations

// The table the forms are built from. `target` says what the operation
// works on: nothing, the active body, the active mesh, or either. Parameter
// types: num, int, vec3, text (a box of several lines), line, bool, item
// (another object of the document), edges and faces (the current selection).
const char* const kOperations = R"JSON([
{"group":"基本体 (B-Rep)","ops":[
 {"id":"box","label":"长方体","api":"brep::makeBox","target":"none","params":[
   {"name":"size","label":"尺寸 x y z","type":"vec3","value":[20,20,10]},
   {"name":"center","label":"中心","type":"vec3","value":[0,0,0]}]},
 {"id":"cylinder","label":"圆柱","api":"brep::makeCylinder","target":"none","params":[
   {"name":"radius","label":"半径","type":"num","value":5},
   {"name":"height","label":"高度","type":"num","value":12}]},
 {"id":"cone","label":"圆锥 / 圆台","api":"brep::makeCone","target":"none","params":[
   {"name":"baseRadius","label":"底半径","type":"num","value":6},
   {"name":"topRadius","label":"顶半径 (0 为尖顶)","type":"num","value":3},
   {"name":"height","label":"高度","type":"num","value":10}]},
 {"id":"sphere","label":"球","api":"brep::makeSphere","target":"none","params":[
   {"name":"radius","label":"半径","type":"num","value":6}]},
 {"id":"torus","label":"圆环","api":"brep::makeTorus","target":"none","params":[
   {"name":"majorRadius","label":"大半径","type":"num","value":10},
   {"name":"minorRadius","label":"小半径","type":"num","value":3}]},
 {"id":"extrude","label":"拉伸轮廓","api":"brep::extrude","target":"none","params":[
   {"name":"profile","label":"轮廓点 x,y; …","type":"text","value":"0,0; 20,0; 20,10; 10,10; 10,20; 0,20"},
   {"name":"holes","label":"孔 (每行一个环，可空)","type":"text","value":"3,3; 7,3; 7,7; 3,7"},
   {"name":"height","label":"高度","type":"num","value":8}]},
 {"id":"revolve","label":"回转轮廓","api":"brep::revolve","target":"none","params":[
   {"name":"profile","label":"轮廓点 半径,z; …","type":"text","value":"4,0; 10,0; 10,5; 7,12; 4,12"}]},
 {"id":"polyhedron","label":"多面体","api":"brep::makePolyhedron","target":"none","params":[
   {"name":"points","label":"顶点 x,y,z; …","type":"text","value":"0,0,0; 12,0,0; 6,10,0; 6,4,10"},
   {"name":"faces","label":"面 (每行顶点号，从外面看逆时针)","type":"text","value":"0,2,1\n0,1,3\n1,2,3\n2,0,3"}]}]},
{"group":"放样与扫掠","ops":[
 {"id":"loft","label":"放样","api":"brep::loft","target":"none","params":[
   {"name":"sections","label":"截面 (每行一个)","type":"text",
    "value":"polygon; -10,-10,0; 10,-10,0; 10,10,0; -10,10,0\npolygon; -5,-5,15; 5,-5,15; 5,5,15; -5,5,15"}],
  "hint":"截面写法: polygon; 点; 点; … | circle; 圆心; 法向; 半径 | point; 点"},
 {"id":"sweep","label":"扫掠 (多边形截面)","api":"brep::sweep","target":"none","params":[
   {"name":"profile","label":"截面点 x,y; …","type":"text","value":"-2,-2; 2,-2; 2,2; -2,2"},
   {"name":"start","label":"起点","type":"vec3","value":[0,0,0]},
   {"name":"direction","label":"起始方向","type":"vec3","value":[0,0,1]},
   {"name":"path","label":"路径 (每行一段)","type":"text","value":"line 20\narc 10 90 1,0,0\nline 15"}],
  "hint":"路径写法: line 长度 | arc 半径 角度 弯心方向x,y,z"},
 {"id":"sweepCircle","label":"扫掠 (圆截面)","api":"brep::sweepCircle","target":"none","params":[
   {"name":"radius","label":"半径","type":"num","value":3},
   {"name":"start","label":"起点","type":"vec3","value":[0,0,0]},
   {"name":"direction","label":"起始方向","type":"vec3","value":[0,0,1]},
   {"name":"path","label":"路径 (每行一段)","type":"text","value":"line 20\narc 10 90 1,0,0\nline 15"}],
  "hint":"路径写法: line 长度 | arc 半径 角度 弯心方向x,y,z"}]},
{"group":"自由曲面实体 (NURBS)","ops":[
 {"id":"splineExtrude","label":"拉伸曲线","api":"brep::extrude(nurbs::Curve)","target":"none","params":[
   {"name":"curve","label":"闭合平面曲线","type":"text","value":"interpolate; 6,0,0; 3,4,0; -2,5,0; -6,1,0; -4,-4,0; 2,-5,0; 6,0,0"},
   {"name":"along","label":"拉伸向量","type":"vec3","value":[0,0,10]}],
  "hint":"曲线写法: circle; 圆心; 法向; 半径 | interpolate; 点; 点; … | line; 点; 点 | arc; 圆心; x向量; y向量; 起角; 止角 | bezier; 点; … | uniform; 次数; 点; …"},
 {"id":"splineRevolve","label":"回转曲线","api":"brep::revolve(nurbs::Curve)","target":"none","params":[
   {"name":"curve","label":"轮廓曲线","type":"text","value":"interpolate; 0,0,0; 2,0,0.5; 3,0,3; 1.5,0,6; 2,0,8"},
   {"name":"axisPoint","label":"轴上一点","type":"vec3","value":[0,0,0]},
   {"name":"axisDirection","label":"轴向","type":"vec3","value":[0,0,1]}],
  "hint":"曲线写法同“拉伸曲线”"},
 {"id":"skin","label":"蒙皮","api":"brep::skin","target":"none","params":[
   {"name":"curves","label":"闭合截面曲线 (每行一条)","type":"text",
    "value":"circle; 0,0,0; 0,0,1; 3\ncircle; 0,0,4; 0,0,1; 1.5\ncircle; 1,0,8; 0,0,1; 2.5"},
   {"name":"degree","label":"次数","type":"int","value":2}],
  "hint":"曲线写法同“拉伸曲线”"},
 {"id":"sew","label":"缝合曲面","api":"brep::sew","target":"none","params":[
   {"name":"surfaces","label":"曲面 (每行一张)","type":"text","rows":6,
    "value":"bilinear; 0,0,0; 8,0,0; 0,6,0; 8,6,0\nbilinear; 0,0,0; 8,0,0; 0,0,5; 8,0,5\nbilinear; 0,6,0; 8,6,0; 0,6,5; 8,6,5\nbilinear; 0,0,0; 0,6,0; 0,0,5; 0,6,5\nbilinear; 8,0,0; 8,6,0; 8,0,5; 8,6,5"},
   {"name":"cap","label":"平面开口自动封盖","type":"bool","value":true}],
  "hint":"曲面写法: sphere; 圆心; 半径 | torus; 圆心; 轴向; 大半径; 小半径 | cylinder; 底心; 轴向; 半径; 高 | bilinear; p00; p10; p01; p11"},
 {"id":"toSplines","label":"曲面换成 NURBS","api":"brep::toSplines","target":"body","params":[]}]},
{"group":"布尔运算","ops":[
 {"id":"unite","label":"并","api":"brep::unite","target":"body","params":[
   {"name":"tool","label":"另一个实体","type":"item"},{"name":"keep","label":"保留另一个实体","type":"bool","value":false}]},
 {"id":"subtract","label":"差","api":"brep::subtract","target":"body","params":[
   {"name":"tool","label":"减去的实体","type":"item"},{"name":"keep","label":"保留减去的实体","type":"bool","value":false}]},
 {"id":"intersect","label":"交","api":"brep::intersect","target":"body","params":[
   {"name":"tool","label":"另一个实体","type":"item"},{"name":"keep","label":"保留另一个实体","type":"bool","value":false}]}]},
{"group":"修改","ops":[
 {"id":"chamfer","label":"倒角","api":"brep::chamfer","target":"body","params":[
   {"name":"edges","label":"棱","type":"edges"},{"name":"distance","label":"距离","type":"num","value":1}]},
 {"id":"fillet","label":"圆角","api":"brep::fillet","target":"body","params":[
   {"name":"edges","label":"棱","type":"edges"},{"name":"radius","label":"半径","type":"num","value":1}]},
 {"id":"offset","label":"整体偏移","api":"brep::offset","target":"body","params":[
   {"name":"distance","label":"距离 (负为向内)","type":"num","value":1}]},
 {"id":"offsetFaces","label":"偏移选中的面","api":"brep::offsetFaces","target":"body","params":[
   {"name":"faces","label":"面","type":"faces"},{"name":"distance","label":"距离","type":"num","value":1}]},
 {"id":"shell","label":"抽壳","api":"brep::shell","target":"body","params":[
   {"name":"faces","label":"敞开的面","type":"faces"},{"name":"thickness","label":"壁厚","type":"num","value":1}]},
 {"id":"draft","label":"拔模","api":"brep::draft","target":"body","params":[
   {"name":"faces","label":"要拔模的面","type":"faces"},
   {"name":"pull","label":"脱模方向","type":"vec3","value":[0,0,1]},
   {"name":"neutral","label":"中性面上一点","type":"vec3","value":[0,0,0]},
   {"name":"angle","label":"角度 (度)","type":"num","value":4}]}]},
{"group":"变换与管理","ops":[
 {"id":"translate","label":"平移","api":"translated","target":"any","params":[
   {"name":"by","label":"位移","type":"vec3","value":[10,0,0]}]},
 {"id":"rotate","label":"旋转 (绕过原点的轴)","api":"rotated","target":"any","params":[
   {"name":"axis","label":"轴向","type":"vec3","value":[0,0,1]},
   {"name":"angle","label":"角度 (度)","type":"num","value":45}]},
 {"id":"copy","label":"复制","api":"copy","target":"any","params":[]},
 {"id":"rename","label":"重命名对象","api":"Body::name","target":"any","params":[
   {"name":"name","label":"新名称","type":"line","value":"part"}]},
 {"id":"renameFace","label":"重命名选中的面","api":"Face::name","target":"body","params":[
   {"name":"faces","label":"面","type":"faces"},{"name":"name","label":"新名称","type":"line","value":"top"}]},
 {"id":"splitShells","label":"按壳拆开","api":"Body::shells","target":"body","params":[]},
 {"id":"delete","label":"删除","api":"delete","target":"any","params":[]}]},
{"group":"选择","ops":[
 {"id":"sharpEdges","label":"选中全部尖棱","api":"brep::sharpEdges","target":"body","params":[]},
 {"id":"edgesOfFace","label":"选中某个面的棱","api":"brep::edgesOfFace","target":"body","params":[
   {"name":"name","label":"面的名称","type":"line","value":"top"}]},
 {"id":"facesNamed","label":"按名称选面","api":"brep::facesNamed","target":"body","params":[
   {"name":"name","label":"面的名称","type":"line","value":"side"}]},
 {"id":"facesFacing","label":"选朝向某方向的平面","api":"brep::facesFacing","target":"body","params":[
   {"name":"direction","label":"方向","type":"vec3","value":[0,0,1]}]},
 {"id":"facesAlong","label":"选沿某方向的侧面","api":"brep::facesAlong","target":"body","params":[
   {"name":"direction","label":"方向","type":"vec3","value":[0,0,1]}]}]},
{"group":"网格 (多边形内核)","ops":[
 {"id":"toMesh","label":"实体离散成网格","api":"Body::tessellate","target":"body","params":[
   {"name":"segments","label":"每圈段数","type":"int","value":48}]},
 {"id":"meshBox","label":"网格长方体","api":"makeBox","target":"none","params":[
   {"name":"size","label":"尺寸","type":"vec3","value":[20,20,10]},{"name":"center","label":"中心","type":"vec3","value":[0,0,0]}]},
 {"id":"meshSphere","label":"网格球","api":"makeSphere","target":"none","params":[
   {"name":"radius","label":"半径","type":"num","value":6},{"name":"slices","label":"经向段数","type":"int","value":32},
   {"name":"stacks","label":"纬向段数","type":"int","value":16}]},
 {"id":"meshCylinder","label":"网格圆柱","api":"makeCylinder","target":"none","params":[
   {"name":"radius","label":"半径","type":"num","value":5},{"name":"height","label":"高度","type":"num","value":12},
   {"name":"segments","label":"段数","type":"int","value":32}]},
 {"id":"meshCone","label":"网格圆锥","api":"makeCone","target":"none","params":[
   {"name":"baseRadius","label":"底半径","type":"num","value":6},{"name":"topRadius","label":"顶半径","type":"num","value":2},
   {"name":"height","label":"高度","type":"num","value":10},{"name":"segments","label":"段数","type":"int","value":32}]},
 {"id":"meshTorus","label":"网格圆环","api":"makeTorus","target":"none","params":[
   {"name":"majorRadius","label":"大半径","type":"num","value":10},{"name":"minorRadius","label":"小半径","type":"num","value":3}]},
 {"id":"meshExtrude","label":"拉伸 (可扭转、缩放)","api":"extrude","target":"none","params":[
   {"name":"profile","label":"轮廓点 x,y; …","type":"text","value":"-6,-6; 6,-6; 6,6; -6,6"},
   {"name":"height","label":"高度","type":"num","value":30},
   {"name":"twist","label":"扭转 (度)","type":"num","value":90},
   {"name":"scale","label":"顶部缩放","type":"num","value":0.6},
   {"name":"slices","label":"层数 (0 自动)","type":"int","value":0}]},
 {"id":"meshRevolve","label":"回转 (可不满一圈)","api":"revolve","target":"none","params":[
   {"name":"profile","label":"闭合轮廓 半径,z; …","type":"text","value":"4,0; 10,0; 10,5; 7,12; 4,12"},
   {"name":"segments","label":"每圈段数","type":"int","value":48},
   {"name":"angle","label":"角度 (度)","type":"num","value":270}]},
 {"id":"meshUnite","label":"网格并","api":"Solid::unite","target":"mesh","params":[
   {"name":"tool","label":"另一个网格","type":"item"},{"name":"keep","label":"保留另一个","type":"bool","value":false}]},
 {"id":"meshSubtract","label":"网格差","api":"Solid::subtract","target":"mesh","params":[
   {"name":"tool","label":"减去的网格","type":"item"},{"name":"keep","label":"保留减去的","type":"bool","value":false}]},
 {"id":"meshIntersect","label":"网格交","api":"Solid::intersect","target":"mesh","params":[
   {"name":"tool","label":"另一个网格","type":"item"},{"name":"keep","label":"保留另一个","type":"bool","value":false}]},
 {"id":"cut","label":"平面切割","api":"Solid::cut","target":"mesh","params":[
   {"name":"normal","label":"法向 (保留背面一侧)","type":"vec3","value":[0,1,0]},
   {"name":"w","label":"平面位置 n·p = w","type":"num","value":0}]},
 {"id":"scale","label":"缩放","api":"Solid::scaled","target":"mesh","params":[
   {"name":"by","label":"比例 x y z","type":"vec3","value":[1,1,2]}]},
 {"id":"mirror","label":"镜像","api":"Solid::mirrored","target":"mesh","params":[
   {"name":"normal","label":"镜面法向","type":"vec3","value":[1,0,0]},{"name":"w","label":"镜面位置","type":"num","value":0}]},
 {"id":"linearPattern","label":"直线阵列","api":"linearPattern","target":"mesh","params":[
   {"name":"step","label":"步距","type":"vec3","value":[15,0,0]},{"name":"count","label":"个数","type":"int","value":3}]},
 {"id":"circularPattern","label":"环形阵列","api":"circularPattern","target":"mesh","params":[
   {"name":"axis","label":"轴向","type":"vec3","value":[0,0,1]},{"name":"count","label":"个数","type":"int","value":6},
   {"name":"angle","label":"总角度 (度)","type":"num","value":360}]}]},
{"group":"距离场模型 (.cad 语言)","ops":[
 {"id":"script","label":"运行模型并取网格","api":"script::evaluate + sdf::mesh","target":"none","params":[
   {"name":"source","label":"模型源码","type":"text","rows":9,
    "value":"(define wall 2.5)\n(define body (revolve (polygon 0 0  24 0  32 62  0 62)))\n(intersection (shell wall body) (half-space 0 0 1 56))"},
   {"name":"resolution","label":"分辨率 (最长边的格数)","type":"int","value":64}]}]},
{"group":"文件","ops":[
 {"id":"importStep","label":"读入 STEP (路径)","api":"brep::readStep","target":"none","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/parts.step"}]},
 {"id":"sewStep","label":"读入 NURBS 曲面并缝合","api":"nurbs::readStep + brep::sew","target":"none","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/freeform.step"},
   {"name":"cap","label":"平面开口自动封盖","type":"bool","value":true}]},
 {"id":"importStl","label":"读入 STL (路径)","api":"readStl","target":"none","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/bottle.stl"}]},
 {"id":"exportStep","label":"写出 STEP (路径)","api":"brep::writeStep","target":"none","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/gui.step"},
   {"name":"all","label":"全部实体 (否则只写当前实体)","type":"bool","value":true}]},
 {"id":"exportStl","label":"写出 STL (路径)","api":"writeStlBinary","target":"any","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/gui.stl"}]},
 {"id":"exportObj","label":"写出 OBJ (路径)","api":"writeObj","target":"any","params":[
   {"name":"path","label":"文件路径","type":"line","value":"out/gui.obj"}]}]},
{"group":"显示","ops":[
 {"id":"setSegments","label":"曲面显示精度","api":"Body::tessellate(segments)","target":"none","params":[
   {"name":"segments","label":"每圈段数","type":"int","value":48}]}]}
])JSON";

struct Request {
    std::string op;
    int item = 0;
    std::vector<int> edges;
    std::vector<int> faces;
    Args args;
};

struct Outcome {
    std::string message;
    int active = 0;  // the object to make current, if any
    bool selects = false;
    std::vector<int> edges;
    std::vector<int> faces;
};

Item& current(Doc& doc, const Request& r) {
    Item* item = doc.find(r.item);
    if (!item) bad("先在左边选中一个对象");
    return *item;
}

Item& currentBody(Doc& doc, const Request& r) {
    Item& item = current(doc, r);
    if (!item.exact) bad("这项操作需要精确实体 (B-Rep)，当前对象是网格");
    return item;
}

Item& currentMesh(Doc& doc, const Request& r) {
    Item& item = current(doc, r);
    if (item.exact) bad("这项操作需要网格；先用“实体离散成网格”");
    return item;
}

Item& tool(Doc& doc, const Request& r, bool exact) {
    Item* item = doc.find(r.args.whole("tool"));
    if (!item) bad("没有选第二个对象");
    if (item->id == r.item) bad("第二个对象不能是当前对象自己");
    if (item->exact != exact) bad(exact ? "第二个对象必须是精确实体" : "第二个对象必须是网格");
    return *item;
}

void setBody(Item& item, brep::Body body) {
    body.name = item.name;
    item.body = std::move(body);
    item.view.reset();
}

void setMesh(Item& item, Solid mesh) {
    item.mesh = std::move(mesh);
    item.view.reset();
}

TriMesh trianglesOf(const Item& item, int segments) {
    return (item.exact ? item.body.tessellate(segments) : item.mesh).triangulate();
}

std::string counted(std::size_t n, const char* what) { return std::to_string(n) + " " + what; }

Outcome run(Doc& doc, const Request& r) {
    const Args& a = r.args;
    const std::string& op = r.op;
    Outcome out;
    const auto made = [&](brep::Body body, const std::string& base) {
        out.active = doc.add(std::move(body), base);
        out.message = "已创建 " + doc.find(out.active)->name;
    };
    const auto madeMesh = [&](Solid mesh, const std::string& base) {
        out.active = doc.add(std::move(mesh), base);
        out.message = "已创建 " + doc.find(out.active)->name;
    };

    // ---- exact primitives
    if (op == "box") {
        made(brep::makeBox(a.vec("size"), a.vec("center")), "box");
    } else if (op == "cylinder") {
        made(brep::makeCylinder(a.num("radius"), a.num("height")), "cylinder");
    } else if (op == "cone") {
        made(brep::makeCone(a.num("baseRadius"), a.num("topRadius"), a.num("height")), "cone");
    } else if (op == "sphere") {
        made(brep::makeSphere(a.num("radius")), "sphere");
    } else if (op == "torus") {
        made(brep::makeTorus(a.num("majorRadius"), a.num("minorRadius")), "torus");
    } else if (op == "extrude") {
        std::vector<std::vector<Vec2>> holes;
        for (const std::string& line : split(a.text("holes"), "\n")) holes.push_back(points2(line));
        made(brep::extrude(points2(a.text("profile")), a.num("height"), holes), "extrusion");
    } else if (op == "revolve") {
        made(brep::revolve(points2(a.text("profile"))), "revolution");
    } else if (op == "polyhedron") {
        std::vector<std::vector<int>> faces;
        for (const std::string& line : split(a.text("faces"), "\n;")) {
            faces.emplace_back();
            for (const double v : numbers(line)) faces.back().push_back(static_cast<int>(v));
        }
        made(brep::makePolyhedron(points3(a.text("points")), faces), "polyhedron");

        // ---- loft and sweep
    } else if (op == "loft") {
        std::vector<brep::Section> sections;
        for (const auto& f : descriptions(a.text("sections"))) {
            if (f[0] == "circle") {
                need(f, 4, "circle; centre; normal; radius");
                sections.push_back(brep::Section::circle(point3(f[1]), point3(f[2]), one(f[3])));
            } else if (f[0] == "point") {
                need(f, 2, "point; x,y,z");
                sections.push_back(brep::Section::point(point3(f[1])));
            } else if (f[0] == "polygon") {
                std::vector<Vec3> corners;
                for (std::size_t i = 1; i < f.size(); ++i) corners.push_back(point3(f[i]));
                sections.push_back(brep::Section::polygon(corners));
            } else {
                bad("unknown section '" + f[0] + "': use polygon, circle or point");
            }
        }
        made(brep::loft(sections), "loft");
    } else if (op == "sweep") {
        made(brep::sweep(points2(a.text("profile")), pathOf(a)), "sweep");
    } else if (op == "sweepCircle") {
        made(brep::sweepCircle(a.num("radius"), pathOf(a)), "pipe");

        // ---- free-form solids
    } else if (op == "splineExtrude") {
        made(brep::extrude(oneCurve(a.text("curve")), a.vec("along")), "extrusion");
    } else if (op == "splineRevolve") {
        made(brep::revolve(oneCurve(a.text("curve")), a.vec("axisPoint"), a.vec("axisDirection")),
             "revolution");
    } else if (op == "skin") {
        std::vector<nurbs::Curve> curves;
        for (const auto& f : descriptions(a.text("curves"))) curves.push_back(curveOf(f));
        made(brep::skin(curves, a.whole("degree")), "skin");
    } else if (op == "sew") {
        std::vector<nurbs::Surface> surfaces;
        for (const auto& f : descriptions(a.text("surfaces"))) surfaces.push_back(surfaceOf(f));
        made(brep::sew(surfaces, a.flag("cap")), "sewn");
    } else if (op == "toSplines") {
        Item& item = currentBody(doc, r);
        setBody(item, brep::toSplines(item.body));
        out.message = item.name + " 的曲面已换成 NURBS";

        // ---- booleans
    } else if (op == "unite" || op == "subtract" || op == "intersect") {
        Item& item = currentBody(doc, r);
        const Item& other = tool(doc, r, true);
        const int otherId = other.id;
        out.message = item.name + (op == "unite" ? " ∪ " : op == "subtract" ? " − " : " ∩ ") +
                      other.name;
        setBody(item, op == "unite"      ? brep::unite(item.body, other.body)
                      : op == "subtract" ? brep::subtract(item.body, other.body)
                                         : brep::intersect(item.body, other.body));
        if (!a.flag("keep")) doc.remove(otherId);

        // ---- modify
    } else if (op == "chamfer" || op == "fillet") {
        Item& item = currentBody(doc, r);
        if (r.edges.empty()) bad("先在视图或列表里选中要处理的棱");
        setBody(item, op == "chamfer" ? brep::chamfer(item.body, r.edges, a.num("distance"))
                                      : brep::fillet(item.body, r.edges, a.num("radius")));
        out.message = counted(r.edges.size(), op == "chamfer" ? "条棱已倒角" : "条棱已倒圆");
    } else if (op == "offset") {
        Item& item = currentBody(doc, r);
        setBody(item, brep::offset(item.body, a.num("distance")));
        out.message = item.name + " 已偏移";
    } else if (op == "offsetFaces") {
        Item& item = currentBody(doc, r);
        if (r.faces.empty()) bad("先选中要偏移的面");
        std::vector<double> distances(item.body.faces.size(), 0.0);
        for (const int f : r.faces) {
            if (f >= 0 && static_cast<std::size_t>(f) < distances.size()) {
                distances[static_cast<std::size_t>(f)] = a.num("distance");
            }
        }
        setBody(item, brep::offsetFaces(item.body, distances));
        out.message = counted(r.faces.size(), "个面已偏移");
    } else if (op == "shell") {
        Item& item = currentBody(doc, r);
        setBody(item, brep::shell(item.body, r.faces, a.num("thickness")));
        out.message = item.name + " 已抽壳，敞开 " + counted(r.faces.size(), "个面");
    } else if (op == "draft") {
        Item& item = currentBody(doc, r);
        if (r.faces.empty()) bad("先选中要拔模的面");
        setBody(item, brep::draft(item.body, r.faces, a.vec("pull"), a.vec("neutral"),
                                  a.degrees("angle")));
        out.message = counted(r.faces.size(), "个面已拔模");

        // ---- transform and manage
    } else if (op == "translate" || op == "rotate") {
        Item& item = current(doc, r);
        const Mat4 m = op == "translate" ? Mat4::translation(a.vec("by"))
                                         : Mat4::rotation(a.vec("axis"), a.degrees("angle"));
        if (item.exact) {
            setBody(item, item.body.transformed(m));
        } else {
            setMesh(item, item.mesh.transformed(m));
        }
        out.message = item.name + (op == "translate" ? " 已平移" : " 已旋转");
    } else if (op == "copy") {
        const Item item = current(doc, r);
        if (item.exact) {
            made(item.body, item.name + "_");
        } else {
            madeMesh(item.mesh, item.name + "_");
        }
    } else if (op == "rename") {
        Item& item = current(doc, r);
        const std::string name = trim(a.text("name"));
        if (name.empty()) bad("名称不能为空");
        item.name = name;
        item.body.name = name;
        item.view.reset();
        out.message = "已重命名为 " + name;
    } else if (op == "renameFace") {
        Item& item = currentBody(doc, r);
        if (r.faces.empty()) bad("先选中要命名的面");
        for (const int f : r.faces) {
            if (f >= 0 && static_cast<std::size_t>(f) < item.body.faces.size()) {
                item.body.faces[static_cast<std::size_t>(f)].name = trim(a.text("name"));
            }
        }
        item.view.reset();
        out.message = counted(r.faces.size(), "个面已命名为 ") + trim(a.text("name"));
    } else if (op == "splitShells") {
        const Item item = currentBody(doc, r);
        const std::vector<brep::Body> shells = item.body.shells();
        if (shells.size() < 2) bad("这个实体只有一个壳");
        for (const brep::Body& shell : shells) out.active = doc.add(shell, item.name + "_shell");
        doc.remove(item.id);
        out.message = "拆成了 " + counted(shells.size(), "个壳");
    } else if (op == "delete") {
        const std::string name = current(doc, r).name;
        doc.remove(r.item);
        out.message = "已删除 " + name;

        // ---- selections
    } else if (op == "sharpEdges" || op == "edgesOfFace") {
        const Item& item = currentBody(doc, r);
        out.selects = true;
        out.edges = op == "sharpEdges" ? brep::sharpEdges(item.body)
                                       : brep::edgesOfFace(item.body, trim(a.text("name")));
        out.message = "选中 " + counted(out.edges.size(), "条棱");
    } else if (op == "facesNamed" || op == "facesFacing" || op == "facesAlong") {
        const Item& item = currentBody(doc, r);
        out.selects = true;
        out.faces = op == "facesNamed"    ? brep::facesNamed(item.body, trim(a.text("name")))
                    : op == "facesFacing" ? brep::facesFacing(item.body, a.vec("direction"))
                                          : brep::facesAlong(item.body, a.vec("direction"));
        out.message = "选中 " + counted(out.faces.size(), "个面");

        // ---- meshes
    } else if (op == "toMesh") {
        const Item item = currentBody(doc, r);
        madeMesh(item.body.tessellate(a.whole("segments")), item.name + "_mesh");
    } else if (op == "meshBox") {
        madeMesh(makeBox(a.vec("size"), a.vec("center")), "meshbox");
    } else if (op == "meshSphere") {
        madeMesh(makeSphere(a.num("radius"), a.whole("slices"), a.whole("stacks")), "meshsphere");
    } else if (op == "meshCylinder") {
        madeMesh(makeCylinder(a.num("radius"), a.num("height"), a.whole("segments")),
                 "meshcylinder");
    } else if (op == "meshCone") {
        madeMesh(makeCone(a.num("baseRadius"), a.num("topRadius"), a.num("height"),
                          a.whole("segments")),
                 "meshcone");
    } else if (op == "meshTorus") {
        madeMesh(makeTorus(a.num("majorRadius"), a.num("minorRadius")), "meshtorus");
    } else if (op == "meshExtrude") {
        ExtrudeOptions options;
        options.twist = a.degrees("twist");
        options.scale = a.num("scale");
        options.slices = a.whole("slices");
        madeMesh(extrude(points2(a.text("profile")), a.num("height"), options), "twisted");
    } else if (op == "meshRevolve") {
        madeMesh(revolve(points2(a.text("profile")), a.whole("segments"), a.degrees("angle")),
                 "turned");
    } else if (op == "meshUnite" || op == "meshSubtract" || op == "meshIntersect") {
        Item& item = currentMesh(doc, r);
        const Item& other = tool(doc, r, false);
        const int otherId = other.id;
        out.message = item.name + " 与 " + other.name + " 的网格布尔运算完成";
        setMesh(item, op == "meshUnite"      ? item.mesh.unite(other.mesh)
                      : op == "meshSubtract" ? item.mesh.subtract(other.mesh)
                                             : item.mesh.intersect(other.mesh));
        if (!a.flag("keep")) doc.remove(otherId);
    } else if (op == "cut") {
        Item& item = currentMesh(doc, r);
        setMesh(item, item.mesh.cut(a.vec("normal"), a.num("w")));
        out.message = item.name + " 已切割";
    } else if (op == "scale") {
        Item& item = currentMesh(doc, r);
        setMesh(item, item.mesh.scaled(a.vec("by")));
        out.message = item.name + " 已缩放";
    } else if (op == "mirror") {
        Item& item = currentMesh(doc, r);
        setMesh(item, item.mesh.mirrored(a.vec("normal"), a.num("w")));
        out.message = item.name + " 已镜像";
    } else if (op == "linearPattern") {
        Item& item = currentMesh(doc, r);
        setMesh(item, linearPattern(item.mesh, a.vec("step"), a.whole("count")));
        out.message = item.name + " 已阵列";
    } else if (op == "circularPattern") {
        Item& item = currentMesh(doc, r);
        setMesh(item,
                circularPattern(item.mesh, a.vec("axis"), a.whole("count"), a.degrees("angle")));
        out.message = item.name + " 已阵列";

        // ---- distance fields
    } else if (op == "script") {
        const script::Model model = script::evaluate(a.text("source"));
        sdf::MeshOptions options;
        options.resolution = a.whole("resolution");
        options.maxCells = 4'000'000;
        madeMesh(toSolid(sdf::mesh(model.shape, options)), "model");

        // ---- files
    } else if (op == "importStep" || op == "uploadStep") {
        const std::vector<brep::Body> bodies =
            op == "importStep" ? brep::readStep(a.text("path")) : brep::parseStep(a.text("text"));
        for (const brep::Body& body : bodies) {
            out.active = doc.add(body, body.name.empty() ? "part" : body.name + "_");
        }
        out.message = "读入 " + counted(bodies.size(), "个实体");
    } else if (op == "sewStep") {
        const nurbs::Geometry geometry = nurbs::readStep(a.text("path"));
        if (geometry.surfaces.empty()) bad("文件里没有 B 样条曲面");
        made(brep::sew(geometry.surfaces, a.flag("cap")), "sewn");
    } else if (op == "importStl") {
        madeMesh(readStl(a.text("path")), "stl");
    } else if (op == "exportStep") {
        std::vector<brep::Body> bodies;
        for (const Item& item : doc.items) {
            if (item.exact && (a.flag("all") || item.id == r.item)) bodies.push_back(item.body);
        }
        if (bodies.empty()) bad("没有可写的精确实体");
        brep::writeStep(bodies, a.text("path"));
        out.message = counted(bodies.size(), "个实体已写入 ") + a.text("path");
    } else if (op == "exportStl" || op == "exportObj") {
        const TriMesh mesh = trianglesOf(current(doc, r), doc.segments);
        if (op == "exportStl") {
            writeStlBinary(mesh, a.text("path"));
        } else {
            writeObj(mesh, a.text("path"));
        }
        out.message = counted(mesh.triangles.size(), "个三角形已写入 ") + a.text("path");

        // ---- display
    } else if (op == "setSegments") {
        const int segments = a.whole("segments");
        if (segments < 6 || segments > 512) bad("段数要在 6 到 512 之间");
        doc.segments = segments;
        for (Item& item : doc.items) item.view.reset();
        out.message = "显示精度: 每圈 " + std::to_string(segments) + " 段";
    } else {
        bad("unknown operation '" + op + "'");
    }
    return out;
}

}  // namespace cadgui

// cad_web: the kernel behind a page in the browser.
//
//   ./build/cad_web            then open the address it prints (or --open)
//
// A small HTTP server on 127.0.0.1 keeps a document of bodies (exact B-Rep)
// and meshes, runs one kernel operation for each request and answers with
// the scene: triangles face by face, edges, names, the topology check and
// the mass properties. The page (tools/web/index.html) draws it and builds
// its forms from the table of operations in gui_core.hpp, the one cad_gui.cpp
// (the native window) uses too.

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cad/cad.hpp"
#include "gui_core.hpp"

namespace cadgui {

// An item as the page gets it: JSON, made when first asked for.
struct View {
    std::string json;
};

}  // namespace cadgui

using namespace cad;
using namespace cadgui;

namespace {

std::string quote(const std::string& text) {
    std::string out = "\"";
    for (const char c : text) {
        if (c == '"' || c == '\\') {
            out += '\\';
            out += c;
        } else if (c == '\n') {
            out += "\\n";
        } else if (c == '\r') {
            out += "\\r";
        } else if (c == '\t') {
            out += "\\t";
        } else if (static_cast<unsigned char>(c) < 0x20) {
            out += ' ';
        } else {
            out += c;
        }
    }
    return out + "\"";
}

std::string number(double v) {
    if (!std::isfinite(v)) return "null";
    char buffer[40];
    std::snprintf(buffer, sizeof(buffer), "%.9g", v);
    return buffer;
}

void put(std::string& out, const Vec3& p) {
    char buffer[100];
    std::snprintf(buffer, sizeof(buffer), "%.7g,%.7g,%.7g", p.x, p.y, p.z);
    out += buffer;
}

std::string triple(const Vec3& p) {
    return "[" + number(p.x) + "," + number(p.y) + "," + number(p.z) + "]";
}

const char* surfaceName(brep::SurfaceType type) {
    static const char* const kNames[] = {"plane", "cylinder", "cone", "sphere", "torus", "spline"};
    return kNames[static_cast<int>(type)];
}

void putTriangles(std::string& out, const Solid& solid) {
    bool first = true;
    for (const Polygon& polygon : solid.polygons()) {
        for (std::size_t k = 1; k + 1 < polygon.vertices.size(); ++k) {
            for (const std::size_t corner : {std::size_t{0}, k, k + 1}) {
                if (!first) out += ',';
                first = false;
                put(out, polygon.vertices[corner]);
            }
        }
    }
}

std::string massJson(const MassProperties& m) {
    return "{\"volume\":" + number(m.volume) + ",\"area\":" + number(m.surfaceArea) +
           ",\"centroid\":" + triple(m.centroid) + ",\"inertia\":[" + number(m.inertia.xx) + "," +
           number(m.inertia.yy) + "," + number(m.inertia.zz) + "," + number(m.inertia.xy) + "," +
           number(m.inertia.xz) + "," + number(m.inertia.yz) + "]}";
}

std::string itemJson(const Item& item, int segments) {
    std::string out = "{\"id\":" + std::to_string(item.id) + ",\"name\":" + quote(item.name) +
                      ",\"kind\":" + (item.exact ? "\"body\"" : "\"mesh\"");
    if (!item.exact) {
        out += ",\"tris\":[";
        putTriangles(out, item.mesh);
        out += "]";
        const MeshReport r = inspect(item.mesh.triangulate());
        out += ",\"report\":{\"ok\":" + std::string(r.isSolid() ? "true" : "false") +
               ",\"triangles\":" + std::to_string(r.triangles) + ",\"components\":" +
               std::to_string(r.components) + ",\"genus\":" + std::to_string(r.genus) +
               ",\"boundaryEdges\":" + std::to_string(r.boundaryEdges) + ",\"nonManifoldEdges\":" +
               std::to_string(r.nonManifoldEdges) + "}";
        out += ",\"mass\":" + massJson(item.mesh.massProperties());
        return out + "}";
    }

    const brep::Body& body = item.body;
    std::string problem;
    std::vector<Solid> faces;
    try {
        faces = body.tessellateFaces(segments);
    } catch (const std::exception& e) {
        problem = e.what();
    }
    out += ",\"faces\":[";
    for (std::size_t f = 0; f < body.faces.size(); ++f) {
        const brep::Face& face = body.faces[f];
        out += f ? ",{" : "{";
        out += "\"name\":" + quote(face.name) + ",\"type\":\"" + surfaceName(face.surface.type) +
               "\",\"tris\":[";
        if (f < faces.size()) putTriangles(out, faces[f]);
        out += "]}";
    }
    out += "],\"edges\":[";
    std::vector<int> sharp;
    try {
        sharp = brep::sharpEdges(body);
    } catch (const std::exception&) {
        // an invalid body: shown without the marks
    }
    for (std::size_t e = 0; e < body.edges.size(); ++e) {
        const brep::Edge& edge = body.edges[e];
        const char* type = "line";
        int steps = 1;
        double t0 = 0.0;
        double t1 = 1.0;
        if (edge.type == brep::CurveType::Circle) {
            type = edge.start == edge.end ? "circle" : "arc";
            t0 = edge.t0;
            t1 = edge.t1;
            steps = std::max(1, static_cast<int>(std::ceil(segments * (t1 - t0) / (2.0 * kPi))));
        } else if (edge.type == brep::CurveType::Spline && edge.spline) {
            type = "spline";
            t0 = edge.t0;
            t1 = edge.t1;
            steps = 8 * std::max<int>(1, static_cast<int>(edge.spline->points.size()));
        }
        out += e ? ",{" : "{";
        out += std::string("\"type\":\"") + type + "\",\"sharp\":" +
               (std::find(sharp.begin(), sharp.end(), static_cast<int>(e)) != sharp.end()
                    ? "true"
                    : "false") +
               ",\"pts\":[";
        for (int k = 0; k <= steps; ++k) {
            if (k) out += ',';
            put(out, body.edgePoint(static_cast<int>(e), t0 + (t1 - t0) * k / steps));
        }
        out += "]}";
    }
    out += "]";
    const brep::Report report = body.validate();
    out += ",\"report\":{\"ok\":" + std::string(report.ok() ? "true" : "false") +
           ",\"vertices\":" + std::to_string(report.vertices) + ",\"edges\":" +
           std::to_string(report.edges) + ",\"faces\":" + std::to_string(report.faces) +
           ",\"loops\":" + std::to_string(report.loops) + ",\"shells\":" +
           std::to_string(report.shells) + ",\"genus\":" + std::to_string(report.genus) +
           ",\"splines\":" + (brep::hasSplines(body) ? "true" : "false") + ",\"problems\":[";
    for (std::size_t i = 0; i < report.problems.size(); ++i) {
        out += (i ? "," : "") + quote(report.problems[i]);
    }
    if (!problem.empty()) out += (report.problems.empty() ? "" : ",") + quote(problem);
    out += "]}";
    if (report.ok()) out += ",\"mass\":" + massJson(body.massProperties());
    return out + "}";
}

std::string sceneJson(Doc& doc) {
    std::string out = "{\"segments\":" + std::to_string(doc.segments) + ",\"items\":[";
    for (std::size_t i = 0; i < doc.items.size(); ++i) {
        Item& item = doc.items[i];
        if (!item.view) item.view = std::make_shared<View>(View{itemJson(item, doc.segments)});
        out += (i ? "," : "") + item.view->json;
    }
    return out + "]}";
}

// ---------------------------------------------------------------- server

struct Http {
    std::string method;
    std::string path;
    std::map<std::string, std::string> query;
    std::map<std::string, std::string> headers;  // names in lower case
    std::string body;
};

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

bool readRequest(int fd, Http& request) {
    std::string data;
    char buffer[16384];
    std::size_t headerEnd = std::string::npos;
    while (headerEnd == std::string::npos) {
        const ssize_t n = ::recv(fd, buffer, sizeof(buffer), 0);
        if (n <= 0) return false;
        data.append(buffer, static_cast<std::size_t>(n));
        headerEnd = data.find("\r\n\r\n");
        if (data.size() > (1u << 20) && headerEnd == std::string::npos) return false;
    }
    std::istringstream head(data.substr(0, headerEnd));
    std::string target;
    std::string version;
    head >> request.method >> target >> version;
    std::string line;
    std::getline(head, line);
    while (std::getline(head, line)) {
        const std::size_t colon = line.find(':');
        if (colon == std::string::npos) continue;
        request.headers[lower(trim(line.substr(0, colon)))] = trim(line.substr(colon + 1));
    }
    const std::size_t mark = target.find('?');
    request.path = target.substr(0, mark);
    if (mark != std::string::npos) {
        for (const std::string& pair : split(target.substr(mark + 1), "&")) {
            const std::size_t eq = pair.find('=');
            if (eq != std::string::npos) request.query[pair.substr(0, eq)] = pair.substr(eq + 1);
        }
    }
    std::size_t length = 0;
    const auto found = request.headers.find("content-length");
    if (found != request.headers.end()) length = std::strtoul(found->second.c_str(), nullptr, 10);
    if (length > (256u << 20)) return false;
    request.body = data.substr(headerEnd + 4);
    while (request.body.size() < length) {
        const ssize_t n = ::recv(fd, buffer, sizeof(buffer), 0);
        if (n <= 0) return false;
        request.body.append(buffer, static_cast<std::size_t>(n));
    }
    return true;
}

void respond(int fd, const char* status, const char* type, const std::string& body,
             const std::string& extraHeaders = "") {
    const std::string out = std::string("HTTP/1.1 ") + status + "\r\nContent-Type: " + type +
                            "\r\nContent-Length: " + std::to_string(body.size()) +
                            "\r\nCache-Control: no-store\r\nConnection: close\r\n" + extraHeaders +
                            "\r\n" + body;
    std::size_t sent = 0;
    while (sent < out.size()) {
        const ssize_t n = ::send(fd, out.data() + sent, out.size() - sent, 0);
        if (n <= 0) return;
        sent += static_cast<std::size_t>(n);
    }
}

std::string readFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

class App {
public:
    App(std::string page, std::string token) : page_(std::move(page)), token_(std::move(token)) {}

    void handle(int fd, const Http& request) {
        // Only this machine's own page may drive the kernel: the address
        // must be local and every call must carry the token of this run.
        const auto host = request.headers.find("host");
        const std::string name = host == request.headers.end() ? "" : host->second;
        if (name.rfind("127.0.0.1", 0) != 0 && name.rfind("localhost", 0) != 0) {
            return respond(fd, "403 Forbidden", "text/plain", "local use only\n");
        }
        if (request.path == "/favicon.ico") return respond(fd, "204 No Content", "text/plain", "");
        if (request.path == "/") {
            try {
                return respond(fd, "200 OK", "text/html; charset=utf-8", readFile(page_));
            } catch (const std::exception& e) {
                return respond(fd, "500 Internal Server Error", "text/plain; charset=utf-8",
                               std::string(e.what()) + "\n(the page is given with --page FILE)\n");
            }
        }
        const auto header = request.headers.find("x-cad-token");
        const auto query = request.query.find("t");
        const bool allowed = (header != request.headers.end() && header->second == token_) ||
                             (query != request.query.end() && query->second == token_);
        if (!allowed) return respond(fd, "403 Forbidden", "text/plain", "missing token\n");

        const char* json = "application/json; charset=utf-8";
        try {
            if (request.path == "/api/ops") return respond(fd, "200 OK", json, kOperations);
            if (request.path == "/api/scene") {
                return respond(fd, "200 OK", json, answer("", Outcome{}));
            }
            if (request.path == "/api/op" && request.method == "POST") {
                return respond(fd, "200 OK", json, operate(request.body));
            }
            if (request.path == "/api/download") return download(fd, request);
        } catch (const std::exception& e) {
            return respond(fd, "200 OK", json,
                           "{\"ok\":false,\"error\":" + quote(e.what()) + "}");
        }
        respond(fd, "404 Not Found", "text/plain", "not found\n");
    }

private:
    std::string answer(const std::string& message, const Outcome& out) {
        std::string text = "{\"ok\":true,\"message\":" + quote(message) + ",\"active\":" +
                           std::to_string(out.active) + ",\"undo\":" +
                           std::to_string(undo_.size()) + ",\"redo\":" +
                           std::to_string(redo_.size());
        if (out.selects) {
            text += ",\"select\":{\"edges\":[";
            for (std::size_t i = 0; i < out.edges.size(); ++i) {
                text += (i ? "," : "") + std::to_string(out.edges[i]);
            }
            text += "],\"faces\":[";
            for (std::size_t i = 0; i < out.faces.size(); ++i) {
                text += (i ? "," : "") + std::to_string(out.faces[i]);
            }
            text += "]}";
        }
        return text + ",\"scene\":" + sceneJson(doc_) + "}";
    }

    std::string operate(const std::string& body) {
        const Json json = JsonParser(body).parse();
        Request r;
        if (const Json* v = json.find("op")) r.op = v->str;
        if (const Json* v = json.find("item")) r.item = static_cast<int>(v->num);
        for (const char* which : {"edges", "faces"}) {
            if (const Json* v = json.find(which)) {
                for (const Json& x : v->items) {
                    (which[0] == 'e' ? r.edges : r.faces).push_back(static_cast<int>(x.num));
                }
            }
        }
        r.args.args = json.find("args");

        Outcome out;
        if (r.op == "undo" || r.op == "redo") {
            std::vector<Doc>& from = r.op == "undo" ? undo_ : redo_;
            std::vector<Doc>& to = r.op == "undo" ? redo_ : undo_;
            if (from.empty()) bad(r.op == "undo" ? "没有可撤销的操作" : "没有可重做的操作");
            to.push_back(std::move(doc_));
            doc_ = std::move(from.back());
            from.pop_back();
            return answer(r.op == "undo" ? "已撤销" : "已重做", out);
        }
        // The operation runs on a copy: a failure leaves the document alone.
        Doc next = doc_;
        out = run(next, r);
        const bool changes = !out.selects && r.op.rfind("export", 0) != 0;
        if (changes) {
            undo_.push_back(std::move(doc_));
            if (undo_.size() > 40) undo_.erase(undo_.begin());
            redo_.clear();
            doc_ = std::move(next);
        }
        return answer(out.message, out);
    }

    void download(int fd, const Http& request) {
        const auto get = [&](const char* key) {
            const auto found = request.query.find(key);
            return found == request.query.end() ? std::string() : found->second;
        };
        const std::string kind = get("kind");
        const int id = std::atoi(get("item").c_str());
        std::string data;
        std::string file;
        if (kind == "step") {
            std::vector<brep::Body> bodies;
            for (const Item& item : doc_.items) {
                if (item.exact && (id == 0 || item.id == id)) bodies.push_back(item.body);
            }
            if (bodies.empty()) bad("没有可写的精确实体");
            data = brep::stepText(bodies);
            file = "model.step";
        } else if (kind == "stl" || kind == "obj") {
            Item* item = doc_.find(id);
            if (!item) bad("先在左边选中一个对象");
            const std::filesystem::path temp =
                std::filesystem::temp_directory_path() / ("cad_web_" + token_ + "." + kind);
            const TriMesh mesh = trianglesOf(*item, doc_.segments);
            if (kind == "stl") {
                writeStlBinary(mesh, temp.string());
            } else {
                writeObj(mesh, temp.string());
            }
            data = readFile(temp.string());
            std::filesystem::remove(temp);
            file = item->name + "." + kind;
        } else {
            bad("unknown kind of file");
        }
        std::string safe;
        for (const char c : file) {
            safe += std::isalnum(static_cast<unsigned char>(c)) || c == '.' || c == '_' ? c : '_';
        }
        respond(fd, "200 OK", "application/octet-stream", data,
                "Content-Disposition: attachment; filename=\"" + safe + "\"\r\n");
    }

    std::string page_;
    std::string token_;
    Doc doc_;
    std::vector<Doc> undo_;
    std::vector<Doc> redo_;
};

}  // namespace

int main(int argc, char** argv) {
    int port = 8765;
    bool open = false;
#ifdef CAD_WEB_PAGE
    std::string page = CAD_WEB_PAGE;
#else
    std::string page = "tools/gui/index.html";
#endif
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--port" && i + 1 < argc) {
            port = std::atoi(argv[++i]);
        } else if (arg == "--page" && i + 1 < argc) {
            page = argv[++i];
        } else if (arg == "--open") {
            open = true;
        } else {
            std::printf("usage: cad_web [--port N] [--page FILE] [--open]\n\n"
                        "Serves the modelling page on http://127.0.0.1:N (default 8765) and\n"
                        "prints the address to open. --open opens it in the default browser.\n"
                        "The page talks to this process only; stop it with Ctrl-C.\n");
            return arg == "--help" || arg == "-h" ? 0 : 2;
        }
    }

    std::signal(SIGPIPE, SIG_IGN);
    const int listener = ::socket(AF_INET, SOCK_STREAM, 0);
    if (listener < 0) {
        std::perror("cad_web: socket");
        return 1;
    }
    const int yes = 1;
    ::setsockopt(listener, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));
    sockaddr_in address{};
    address.sin_family = AF_INET;
    address.sin_addr.s_addr = htonl(INADDR_LOOPBACK);  // this machine only
    address.sin_port = htons(static_cast<uint16_t>(port));
    if (::bind(listener, reinterpret_cast<const sockaddr*>(&address), sizeof(address)) != 0 ||
        ::listen(listener, 16) != 0) {
        std::fprintf(stderr, "cad_web: cannot listen on 127.0.0.1:%d: %s\n", port,
                     std::strerror(errno));
        return 1;
    }

    std::random_device device;
    char token[33];
    std::snprintf(token, sizeof(token), "%08x%08x%08x%08x", device(), device(), device(), device());
    const std::string url =
        "http://127.0.0.1:" + std::to_string(port) + "/?t=" + std::string(token);
    std::printf("cad_web: open %s\n", url.c_str());
    std::fflush(stdout);
    if (open) {
#ifdef __APPLE__
        const std::string command = "open '" + url + "'";
#else
        const std::string command = "xdg-open '" + url + "'";
#endif
        if (std::system(command.c_str()) != 0) std::printf("cad_web: could not open a browser\n");
    }

    App app(page, token);
    for (;;) {
        const int fd = ::accept(listener, nullptr, nullptr);
        if (fd < 0) continue;
        Http request;
        if (readRequest(fd, request)) app.handle(fd, request);
        ::close(fd);
    }
}

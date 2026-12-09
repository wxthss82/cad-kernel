// cad: evaluate a model file, then inspect, mesh, export or render it.

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "cad/cad.hpp"

using namespace cad;

namespace {

const char* const kUsage =
    "usage: cad MODEL.cad [options]\n"
    "       cad PART.step [--union|--subtract|--intersect OTHER.step]...\n"
    "                     [--chamfer D | --fillet R]... [--edges LIST]\n"
    "                     [--shell T | --draft DEG]... [--faces LIST]\n"
    "                     [--pull X,Y,Z] [--neutral X,Y,Z] [--face-list]\n"
    "                     [--info] [--edge-list] [--mass] [-o FILE] [--segments N]\n"
    "       cad CURVES_AND_SURFACES.step [--info] [-o FILE] [--segments N] [--samples FILE]\n"
    "\n"
    "  -o FILE          write the mesh; .stl (binary) or .obj by extension\n"
    "                   (a STEP part can also be written back as .step)\n"
    "  --res N          cells along the longest side of the model (default 96)\n"
    "  --cell SIZE      cell size in model units; overrides --res\n"
    "  --info           print the parameters and bounding box\n"
    "  --mass           print volume, area, centroid, inertia and mesh topology\n"
    "  --render FILE    write a PNG picture of the model\n"
    "  --size WxH       picture size (default 960x720)\n"
    "  --view AZ EL     camera azimuth and elevation in degrees (default 35 25)\n"
    "  -D NAME=VALUE    override a numeric (define NAME ...) in the model\n"
    "  --segments N     STEP parts: facets per full turn when meshing (default 64)\n"
    "  --union FILE     STEP parts: add the solids of another STEP file\n"
    "  --subtract FILE  STEP parts: cut the solids of another STEP file away\n"
    "  --intersect FILE STEP parts: keep what is shared with another STEP file\n"
    "                   (these three are applied in the order given, exactly)\n"
    "  --chamfer D      STEP parts: bevel edges, set back D on both sides\n"
    "  --fillet R       STEP parts: round edges with radius R\n"
    "  --edges LIST     edges for the --chamfer or --fillet before it, as numbers\n"
    "                   from --edge-list separated by commas (default: every\n"
    "                   sharp edge); blends come after the booleans, in order\n"
    "  --shell T        STEP parts: hollow out, leaving walls T thick; the faces\n"
    "                   given with --faces are left open (default: none, which\n"
    "                   leaves a closed cavity)\n"
    "  --draft DEG      STEP parts: lean walls by DEG degrees for moulding, so\n"
    "                   that they taper along the pull direction; --faces picks\n"
    "                   the walls (default: all that run along the pull)\n"
    "  --faces LIST     faces for the --shell or --draft before it, as numbers\n"
    "                   from --face-list separated by commas\n"
    "  --pull X,Y,Z     pull direction of the --draft before it (default 0,0,1)\n"
    "  --neutral X,Y,Z  a point of its neutral plane, where the faces stay put\n"
    "                   (default: the lowest point of the part along the pull)\n"
    "  --face-list      STEP parts: print the faces with their numbers\n"
    "  --edge-list      STEP parts: print the edges with their numbers\n"
    "\n"
    "  --samples FILE   free-form STEP: write points and derivatives of every curve\n"
    "                   and surface as JSON, to compare with another CAD system\n"
    "                   (see tools/verify_freecad.py)\n"
    "\n"
    "With no options, prints --info. A .step or .stp file is read as exact\n"
    "B-Rep geometry: --info checks its topology and --mass integrates over the\n"
    "true surfaces. A STEP file with no solid in it but with B-spline curves or\n"
    "surfaces is read as free-form (NURBS) geometry: --info lists them, -o writes\n"
    "the surfaces as a mesh (.stl, .obj) or everything back as .step.\n";

// Compares the end of a file name, ignoring case.
bool endsWith(const std::string& text, const std::string& suffix) {
    if (text.size() < suffix.size()) return false;
    for (std::size_t i = 0; i < suffix.size(); ++i) {
        const char c = text[text.size() - suffix.size() + i];
        if (std::tolower(static_cast<unsigned char>(c)) != suffix[i]) return false;
    }
    return true;
}

bool isStepName(const std::string& path) {
    return endsWith(path, ".step") || endsWith(path, ".stp");
}

void printMass(const MassProperties& mp) {
    std::printf("volume    %.6g\narea      %.6g\ncentroid  %.6g %.6g %.6g\n", mp.volume,
                mp.surfaceArea, mp.centroid.x, mp.centroid.y, mp.centroid.z);
    std::printf("inertia   Ixx %.6g  Iyy %.6g  Izz %.6g  (about the centroid, unit density)\n",
                mp.inertia.xx, mp.inertia.yy, mp.inertia.zz);
}

struct UsageError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

double toNumber(const std::string& text, const std::string& what) {
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0') throw UsageError(what + ": not a number: " + text);
    return value;
}

double secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// A STEP part: exact geometry, so no distance field and no sampling grid.
struct StepOperation {
    char kind;  // 'u', 's' or 'i'
    std::string path;
};

// A change to one part: a chamfer, fillet, shell or draft.
struct StepBlend {
    char kind = 'c';  // 'c'hamfer, 'f'illet, 's'hell, 'd'raft
    double size = 0.0;
    bool chosen = false;  // --edges or --faces was given
    std::vector<int> edges;  // edge numbers, or face numbers for a shell or draft
    Vec3 pull{0.0, 0.0, 1.0};
    bool hasNeutral = false;
    Vec3 neutral;
};

void printFaces(const brep::Body& body) {
    static const char* const kNames[] = {"plane", "cylinder", "cone", "sphere", "torus", "spline"};
    for (std::size_t i = 0; i < body.faces.size(); ++i) {
        const brep::Face& face = body.faces[i];
        const brep::Surface& s = face.surface;
        if (s.type == brep::SurfaceType::Spline) {
            const nurbs::Surface& patch = *s.spline;
            std::printf("  face %-3zu %-8s '%s'  degree %d x %d, %d x %d control points%s\n", i,
                        "spline", face.name.c_str(), patch.degreeU, patch.degreeV, patch.countU,
                        patch.countV, patch.rational() ? ", rational" : "");
            continue;
        }
        const Vec3 z = s.type == brep::SurfaceType::Plane && !face.sameSense ? -s.frame.z : s.frame.z;
        std::printf("  face %-3zu %-8s '%s'  %s %g %g %g", i, kNames[static_cast<int>(s.type)],
                    face.name.c_str(), s.type == brep::SurfaceType::Plane ? "facing" : "axis", z.x,
                    z.y, z.z);
        if (s.type == brep::SurfaceType::Plane) {
            std::printf(", at %g along it\n", dot(s.frame.origin, z));
        } else {
            std::printf(" through %g %g %g, radius %g%s\n", s.frame.origin.x, s.frame.origin.y,
                        s.frame.origin.z, s.radius, face.sameSense ? "" : " (hollow)");
        }
    }
}

brep::Body applyChange(const brep::Body& body, const StepBlend& change) {
    switch (change.kind) {
        case 'c':
            return brep::chamfer(body, change.chosen ? change.edges : brep::sharpEdges(body),
                                 change.size);
        case 'f':
            return brep::fillet(body, change.chosen ? change.edges : brep::sharpEdges(body),
                                change.size);
        case 's':
            return brep::shell(body, change.edges, change.size);
        default: {
            Vec3 neutral = change.neutral;
            if (!change.hasNeutral) {
                const Vec3 pull = change.pull.normalized();
                double lowest = 0.0;
                for (std::size_t i = 0; i < body.vertices.size(); ++i) {
                    const double h = dot(body.vertices[i], pull);
                    if (i == 0 || h < lowest) lowest = h;
                }
                neutral = pull * lowest;
            }
            return brep::draft(body,
                               change.chosen ? change.edges : brep::facesAlong(body, change.pull),
                               change.pull, neutral, radians(change.size));
        }
    }
}

void printEdges(const brep::Body& body) {
    const std::vector<int> sharp = brep::sharpEdges(body);
    for (std::size_t i = 0; i < body.edges.size(); ++i) {
        const brep::Edge& e = body.edges[i];
        const Vec3& a = body.vertices[static_cast<std::size_t>(e.start)];
        const Vec3& b = body.vertices[static_cast<std::size_t>(e.end)];
        const bool isSharp = std::find(sharp.begin(), sharp.end(), static_cast<int>(i)) != sharp.end();
        if (e.type == brep::CurveType::Spline) {
            std::printf("  edge %-3zu spline  degree %d, %zu control points, %g %g %g  to  %g %g %g",
                        i, e.spline->degree, e.spline->points.size(), a.x, a.y, a.z, b.x, b.y, b.z);
        } else if (e.type == brep::CurveType::Line) {
            std::printf("  edge %-3zu line    %g %g %g  to  %g %g %g", i, a.x, a.y, a.z, b.x, b.y, b.z);
        } else {
            std::printf("  edge %-3zu %s  radius %g about %g %g %g, axis %g %g %g", i,
                        e.start == e.end ? "circle" : "arc   ", e.radius, e.frame.origin.x,
                        e.frame.origin.y, e.frame.origin.z, e.frame.z.x, e.frame.z.y, e.frame.z.z);
        }
        std::printf("%s\n", isSharp ? "" : "  (smooth)");
    }
}

brep::Body uniteAll(const std::vector<brep::Body>& bodies) {
    brep::Body all;
    for (const brep::Body& body : bodies) {
        const std::string name = all.name.empty() ? body.name : all.name;
        all = brep::unite(all, body);
        all.name = name;
    }
    return all;
}

// Points and derivatives of every curve and surface, as JSON.
void writeSamples(const nurbs::Geometry& g, const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot open file for writing: " + path);
    std::fprintf(f, "{\"curves\":[");
    for (std::size_t k = 0; k < g.curves.size(); ++k) {
        const nurbs::Curve& c = g.curves[k];
        std::fprintf(f, "%s\n{\"degree\":%d,\"poles\":%zu,\"rational\":%s,\"length\":%.17g,"
                        "\"samples\":[",
                     k ? "," : "", c.degree, c.points.size(), c.rational() ? "true" : "false",
                     c.length());
        for (int i = 0; i <= 40; ++i) {
            const double t = c.first() + (c.last() - c.first()) * i / 40;
            const std::vector<Vec3> d = c.derivatives(t, 1);
            std::fprintf(f, "%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]", i ? "," : "", t, d[0].x,
                         d[0].y, d[0].z, d[1].x, d[1].y, d[1].z);
        }
        std::fprintf(f, "]}");
    }
    std::fprintf(f, "],\n\"surfaces\":[");
    for (std::size_t k = 0; k < g.surfaces.size(); ++k) {
        const nurbs::Surface& s = g.surfaces[k];
        std::fprintf(f, "%s\n{\"degreeU\":%d,\"degreeV\":%d,\"polesU\":%d,\"polesV\":%d,"
                        "\"rational\":%s,\"area\":%.17g,\"samples\":[",
                     k ? "," : "", s.degreeU, s.degreeV, s.countU, s.countV,
                     s.rational() ? "true" : "false", s.area());
        for (int i = 0; i <= 12; ++i) {
            for (int j = 0; j <= 12; ++j) {
                const double u = s.firstU() + (s.lastU() - s.firstU()) * i / 12;
                const double v = s.firstV() + (s.lastV() - s.firstV()) * j / 12;
                const nurbs::SurfacePoint p = s.evaluate(u, v);
                std::fprintf(f, "%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]",
                             i + j ? "," : "", u, v, p.p.x, p.p.y, p.p.z, p.du.x, p.du.y, p.du.z,
                             p.dv.x, p.dv.y, p.dv.z);
            }
        }
        std::fprintf(f, "]}");
    }
    std::fprintf(f, "]}\n");
    if (std::fclose(f) != 0) throw std::runtime_error("failed while writing file: " + path);
}

// A STEP file of bare B-spline curves and surfaces.
int runFreeform(const std::string& path, const std::string& outPath, const std::string& samplesPath,
                bool info, int segments) {
    const nurbs::Geometry g = nurbs::readStep(path);
    if (info) {
        std::printf("free-form geometry: %zu curves, %zu surfaces\n", g.curves.size(),
                    g.surfaces.size());
        for (std::size_t k = 0; k < g.curves.size(); ++k) {
            const nurbs::Curve& c = g.curves[k];
            std::printf("  curve %zu: degree %d, %zu control points, %s%s, parameter %g to %g, "
                        "length %.9g\n",
                        k, c.degree, c.points.size(), c.rational() ? "rational" : "polynomial",
                        c.closed() ? ", closed" : "", c.first(), c.last(), c.length());
        }
        for (std::size_t k = 0; k < g.surfaces.size(); ++k) {
            const nurbs::Surface& s = g.surfaces[k];
            AABB box;
            for (const Vec3& p : s.points) box.expand(p);
            std::printf("  surface %zu: degree %d x %d, %d x %d control points, %s, area %.9g\n", k,
                        s.degreeU, s.degreeV, s.countU, s.countV,
                        s.rational() ? "rational" : "polynomial", s.area());
            std::printf("    control points span %g %g %g  to  %g %g %g\n", box.min.x, box.min.y,
                        box.min.z, box.max.x, box.max.y, box.max.z);
        }
    }
    if (!samplesPath.empty()) {
        writeSamples(g, samplesPath);
        std::printf("wrote %s\n", samplesPath.c_str());
    }
    if (endsWith(outPath, ".step") || endsWith(outPath, ".stp")) {
        nurbs::writeStep(g, outPath);
        std::printf("wrote %s\n", outPath.c_str());
    } else if (!outPath.empty()) {
        if (g.surfaces.empty()) throw std::runtime_error("the file has curves only: no surface to mesh");
        const int cells = std::max(2, segments / 6);
        TriMesh mesh;
        for (const nurbs::Surface& s : g.surfaces) {
            const TriMesh part = s.tessellate(cells, cells);
            const auto offset = static_cast<std::uint32_t>(mesh.vertices.size());
            mesh.vertices.insert(mesh.vertices.end(), part.vertices.begin(), part.vertices.end());
            for (const auto& t : part.triangles) {
                mesh.triangles.push_back({t[0] + offset, t[1] + offset, t[2] + offset});
            }
        }
        const MeshReport report = inspect(mesh);
        std::printf("mesh: %zu vertices, %zu triangles, %s\n", report.vertices, report.triangles,
                    report.isSolid() ? "closed" : "open (surfaces, not a solid)");
        if (endsWith(outPath, ".obj")) {
            writeObj(mesh, outPath);
        } else {
            writeStlBinary(mesh, outPath);
        }
        std::printf("wrote %s\n", outPath.c_str());
    }
    return 0;
}

int runStep(const std::string& path, const std::vector<StepOperation>& operations,
            const std::vector<StepBlend>& blends, bool edgeList, bool faceList,
            const std::string& outPath, const std::string& samplesPath, bool info, bool mass,
            int segments) {
    std::vector<brep::Body> bodies;
    try {
        bodies = brep::readStep(path);
    } catch (const std::runtime_error& error) {
        // No solid: perhaps bare curves and surfaces.
        if (std::string(error.what()).find("no MANIFOLD_SOLID_BREP") == std::string::npos) throw;
        nurbs::Geometry probe;
        try {
            probe = nurbs::readStep(path);
        } catch (const std::runtime_error&) {
            throw std::runtime_error("the file contains neither a solid nor a B-spline curve or surface");
        }
        if (!operations.empty() || !blends.empty() || edgeList || faceList || mass) {
            throw std::runtime_error("the file holds free-form curves and surfaces, not a solid: "
                                     "only --info, -o and --samples apply");
        }
        return runFreeform(path, outPath, samplesPath, info, segments);
    }
    if (!samplesPath.empty()) throw std::runtime_error("--samples works on free-form STEP files only");
    if (!operations.empty()) {
        brep::Body part = uniteAll(bodies);
        const std::string name = part.name;
        for (const StepOperation& op : operations) {
            const brep::Body tool = uniteAll(brep::readStep(op.path));
            part = op.kind == 'u'   ? brep::unite(part, tool)
                   : op.kind == 's' ? brep::subtract(part, tool)
                                    : brep::intersect(part, tool);
        }
        if (part.faces.empty()) throw std::runtime_error("the result is empty: nothing is left");
        part.name = name;
        bodies = {part};
    }
    for (const StepBlend& blend : blends) {
        if (blend.chosen && bodies.size() != 1) {
            throw std::runtime_error("--edges and --faces need a file with one solid; this one "
                                     "has " + std::to_string(bodies.size()));
        }
        for (brep::Body& body : bodies) body = applyChange(body, blend);
    }
    bool allValid = true;
    for (const brep::Body& body : bodies) {
        const brep::Report report = body.validate();
        allValid = allValid && report.ok();
        if (info || !report.ok()) {
            std::printf("solid '%s': %zu faces, %zu edges, %zu vertices, %zu loops", body.name.c_str(),
                        report.faces, report.edges, report.vertices, report.loops);
            if (report.ok()) {
                if (report.shells > 1) std::printf(", %zu separate shells", report.shells);
                std::printf(", genus %d: valid closed solid\n", report.genus);
            } else {
                std::printf(": NOT A VALID SOLID\n");
                for (const std::string& problem : report.problems) {
                    std::printf("  - %s\n", problem.c_str());
                }
            }
        }
        if (info) {
            static const char* const kNames[] = {"plane", "cylinder", "cone", "sphere", "torus", "spline"};
            int counts[6] = {};
            AABB box;
            for (const brep::Face& face : body.faces) ++counts[static_cast<int>(face.surface.type)];
            for (const Vec3& v : body.vertices) box.expand(v);
            std::printf("  surfaces:");
            for (int i = 0; i < 6; ++i) {
                if (counts[i] > 0) std::printf(" %d %s", counts[i], kNames[i]);
            }
            std::printf("\n");
            if (box.valid) {
                std::printf("  vertices span %g %g %g  to  %g %g %g\n", box.min.x, box.min.y,
                            box.min.z, box.max.x, box.max.y, box.max.z);
            }
        }
        if (faceList) printFaces(body);
        if (edgeList) printEdges(body);
        if (mass && report.ok()) {
            if (bodies.size() > 1 || !info) std::printf("solid '%s' (exact):\n", body.name.c_str());
            printMass(body.massProperties());
        }
    }
    if (!allValid) throw std::runtime_error("the file has a solid that is not valid");

    if (endsWith(outPath, ".step") || endsWith(outPath, ".stp")) {
        brep::writeStep(bodies, outPath);
        std::printf("wrote %s\n", outPath.c_str());
    } else if (!outPath.empty()) {
        TriMesh mesh;
        for (const brep::Body& body : bodies) {
            const TriMesh part = body.tessellate(segments).triangulate();
            const auto offset = static_cast<std::uint32_t>(mesh.vertices.size());
            mesh.vertices.insert(mesh.vertices.end(), part.vertices.begin(), part.vertices.end());
            for (const auto& t : part.triangles) {
                mesh.triangles.push_back({t[0] + offset, t[1] + offset, t[2] + offset});
            }
        }
        const MeshReport report = inspect(mesh);
        std::printf("mesh: %zu vertices, %zu triangles, %s\n", report.vertices, report.triangles,
                    report.isSolid() ? "watertight" : "NOT WATERTIGHT");
        if (endsWith(outPath, ".obj")) {
            writeObj(mesh, outPath);
        } else {
            writeStlBinary(mesh, outPath);
        }
        std::printf("wrote %s\n", outPath.c_str());
    }
    return 0;
}

int run(int argc, char** argv) {
    int segments = 64;
    std::string modelPath;
    std::string meshPath;
    std::string picturePath;
    std::string samplesPath;
    bool info = false;
    bool mass = false;
    sdf::MeshOptions meshOptions;
    meshOptions.resolution = 96;
    RenderOptions renderOptions;
    std::map<std::string, double> overrides;
    std::vector<StepOperation> operations;
    std::vector<StepBlend> blends;
    bool edgeList = false;
    bool faceList = false;
    const auto toVector = [](const std::string& text, const std::string& what) {
        const std::size_t first = text.find(',');
        const std::size_t second = first == std::string::npos ? first : text.find(',', first + 1);
        if (second == std::string::npos) throw UsageError(what + " expects X,Y,Z");
        return Vec3{toNumber(text.substr(0, first), what),
                    toNumber(text.substr(first + 1, second - first - 1), what),
                    toNumber(text.substr(second + 1), what)};
    };

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        const auto next = [&](const char* what) -> std::string {
            if (i + 1 >= argc) throw UsageError(arg + " needs " + what);
            return argv[++i];
        };
        if (arg == "-h" || arg == "--help") {
            std::fputs(kUsage, stdout);
            return 0;
        } else if (arg == "-o") {
            meshPath = next("a file name");
        } else if (arg == "--res") {
            meshOptions.resolution = static_cast<int>(toNumber(next("a number"), "--res"));
        } else if (arg == "--cell") {
            meshOptions.cellSize = toNumber(next("a number"), "--cell");
        } else if (arg == "--segments") {
            segments = static_cast<int>(toNumber(next("a number"), "--segments"));
            if (segments < 3) throw UsageError("--segments must be 3 or more");
        } else if (arg == "--union" || arg == "--subtract" || arg == "--intersect") {
            operations.push_back({arg[2], next("a STEP file")});
            if (!isStepName(operations.back().path)) {
                throw UsageError(arg + ": expects a .step or .stp file");
            }
        } else if (arg == "--chamfer" || arg == "--fillet") {
            StepBlend blend;
            blend.kind = arg == "--fillet" ? 'f' : 'c';
            blend.size = toNumber(next("a size"), arg);
            blends.push_back(blend);
        } else if (arg == "--shell" || arg == "--draft") {
            StepBlend blend;
            blend.kind = arg == "--shell" ? 's' : 'd';
            blend.size = toNumber(next(arg == "--shell" ? "a thickness" : "an angle"), arg);
            blends.push_back(blend);
        } else if (arg == "--edges" || arg == "--faces") {
            const bool forEdges = arg == "--edges";
            const bool fits = !blends.empty() &&
                              (blends.back().kind == 'c' || blends.back().kind == 'f') == forEdges;
            if (!fits) {
                throw UsageError(forEdges ? "--edges must follow a --chamfer or --fillet"
                                          : "--faces must follow a --shell or --draft");
            }
            std::string list = next("numbers");
            blends.back().chosen = true;
            for (std::size_t from = 0; from <= list.size();) {
                const std::size_t comma = std::min(list.find(',', from), list.size());
                const double number = toNumber(list.substr(from, comma - from), arg);
                if (number < 0 || number != std::floor(number)) {
                    throw UsageError(arg + " expects whole numbers separated by commas");
                }
                blends.back().edges.push_back(static_cast<int>(number));
                from = comma + 1;
            }
        } else if (arg == "--pull" || arg == "--neutral") {
            if (blends.empty() || blends.back().kind != 'd') {
                throw UsageError(arg + " must follow a --draft");
            }
            const Vec3 value = toVector(next("X,Y,Z"), arg);
            if (arg == "--pull") {
                if (!(value.length() > 0.0)) throw UsageError("--pull needs a direction");
                blends.back().pull = value;
            } else {
                blends.back().neutral = value;
                blends.back().hasNeutral = true;
            }
        } else if (arg == "--face-list") {
            faceList = true;
        } else if (arg == "--edge-list") {
            edgeList = true;
        } else if (arg == "--info") {
            info = true;
        } else if (arg == "--mass") {
            mass = true;
        } else if (arg == "--samples") {
            samplesPath = next("a file name");
        } else if (arg == "--render") {
            picturePath = next("a file name");
        } else if (arg == "--size") {
            const std::string size = next("WIDTHxHEIGHT");
            const std::size_t x = size.find('x');
            if (x == std::string::npos) throw UsageError("--size expects WIDTHxHEIGHT");
            renderOptions.width = static_cast<int>(toNumber(size.substr(0, x), "--size"));
            renderOptions.height = static_cast<int>(toNumber(size.substr(x + 1), "--size"));
        } else if (arg == "--view") {
            renderOptions.azimuth = toNumber(next("two angles"), "--view");
            renderOptions.elevation = toNumber(next("two angles"), "--view");
        } else if (arg == "-D") {
            const std::string def = next("NAME=VALUE");
            const std::size_t eq = def.find('=');
            if (eq == std::string::npos || eq == 0) throw UsageError("-D expects NAME=VALUE");
            overrides[def.substr(0, eq)] = toNumber(def.substr(eq + 1), "-D");
        } else if (!arg.empty() && arg[0] == '-') {
            throw UsageError("unknown option: " + arg);
        } else if (modelPath.empty()) {
            modelPath = arg;
        } else {
            throw UsageError("more than one model file given");
        }
    }
    if (modelPath.empty()) throw UsageError("no model file given");
    const bool stepIn = isStepName(modelPath);
    const bool stepOut = isStepName(meshPath);
    if (stepOut && !stepIn) {
        throw UsageError("-o: a .cad model is a distance field, with no faces or edges to put in "
                         "a STEP file; write .stl or .obj instead");
    }
    if (!meshPath.empty() && !stepOut && !endsWith(meshPath, ".stl") && !endsWith(meshPath, ".obj")) {
        throw UsageError(stepIn ? "-o: the file name must end in .stl, .obj or .step"
                                : "-o: the file name must end in .stl or .obj");
    }
    if (meshPath.empty() && picturePath.empty() && samplesPath.empty() && !mass && !edgeList &&
        !faceList) {
        info = true;
    }
    if (!samplesPath.empty() && !stepIn) throw UsageError("--samples works on STEP files only");

    if (stepIn) {
        if (!picturePath.empty()) throw UsageError("--render works on .cad models only");
        if (!overrides.empty()) throw UsageError("-D works on .cad models only");
        return runStep(modelPath, operations, blends, edgeList, faceList, meshPath, samplesPath, info,
                       mass, segments);
    }
    if (!blends.empty() || edgeList || faceList) {
        throw UsageError("--chamfer, --fillet, --shell, --draft and the lists work on STEP "
                         "parts; a .cad model has (shell ...) and (smooth-union ...) "
                         "instead");
    }
    if (!operations.empty()) {
        throw UsageError("--union, --subtract and --intersect work on STEP parts; a .cad model "
                         "has (union ...), (difference ...) and (intersection ...) instead");
    }

    const script::Model model = script::evaluateFile(modelPath, overrides);
    for (const auto& entry : overrides) {
        bool known = false;
        for (const auto& p : model.parameters) known = known || p.first == entry.first;
        if (!known) {
            std::fprintf(stderr, "warning: -D %s: the model has no such numeric define\n",
                         entry.first.c_str());
        }
    }

    if (info) {
        std::printf("parameters:\n");
        if (model.parameters.empty()) std::printf("  (none)\n");
        for (const auto& p : model.parameters) {
            std::printf("  %-12s %g\n", p.first.c_str(), p.second);
        }
        const AABB& b = model.shape.bounds();
        if (!b.valid) {
            std::printf("bounds: empty\n");
        } else if (!model.shape.bounded()) {
            std::printf("bounds: unbounded\n");
        } else {
            std::printf("bounds: %g %g %g  to  %g %g %g  (size %g x %g x %g)\n", b.min.x, b.min.y,
                        b.min.z, b.max.x, b.max.y, b.max.z, b.size().x, b.size().y, b.size().z);
        }
    }

    if (!meshPath.empty() || mass) {
        const auto start = std::chrono::steady_clock::now();
        const TriMesh mesh = sdf::mesh(model.shape, meshOptions);
        const double seconds = secondsSince(start);
        const MeshReport report = inspect(mesh);
        std::printf("mesh: %zu vertices, %zu triangles in %.2f s\n", report.vertices,
                    report.triangles, seconds);
        if (mass) {
            printMass(massProperties(mesh));
            std::printf("topology  %s, %d component(s), genus %d, Euler characteristic %ld\n",
                        report.isSolid() ? "solid" : "NOT A SOLID", report.components, report.genus,
                        report.eulerCharacteristic);
        }
        if (!meshPath.empty()) {
            if (mesh.triangles.empty()) {
                throw std::runtime_error("the model is empty: nothing to write");
            }
            if (endsWith(meshPath, ".obj")) {
                writeObj(mesh, meshPath);
            } else {
                writeStlBinary(mesh, meshPath);
            }
            std::printf("wrote %s\n", meshPath.c_str());
        }
    }

    if (!picturePath.empty()) {
        const auto start = std::chrono::steady_clock::now();
        writePng(render(model.shape, renderOptions), picturePath);
        std::printf("wrote %s (%dx%d) in %.2f s\n", picturePath.c_str(), renderOptions.width,
                    renderOptions.height, secondsSince(start));
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return run(argc, argv);
    } catch (const UsageError& e) {
        std::fprintf(stderr, "cad: %s\n\n%s", e.what(), kUsage);
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "cad: %s\n", e.what());
        return 1;
    }
}

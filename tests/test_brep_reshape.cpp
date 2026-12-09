// Tests for offsetting, shelling and drafting B-Rep bodies.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "cad/brep.hpp"
#include "cad/mesh.hpp"
#include "harness.hpp"

using namespace cad;

namespace {

#define CHECK_REL(actual, expected) \
    CHECK_NEAR(actual, expected, 1e-9 * std::max(1.0, std::abs(expected)))

// A valid solid of the expected topology that meshes watertight and, unless
// it has a cavity, survives a trip through STEP.
void checkSolid(const brep::Body& body, int genus, std::size_t shells = 1) {
    const brep::Report report = body.validate();
    for (const std::string& problem : report.problems) {
        std::printf("    problem: %s\n", problem.c_str());
    }
    CHECK(report.ok());
    CHECK(report.shells == shells);
    CHECK(report.genus == genus);
    if (!report.ok()) return;

    const MassProperties exact = body.massProperties();
    for (const int segments : {12, 48}) {
        const TriMesh mesh = body.tessellate(segments).triangulate();
        const MeshReport meshReport = inspect(mesh);
        CHECK(meshReport.isSolid());
        CHECK(meshReport.genus == genus);
        if (segments == 48) {
            CHECK_NEAR(massProperties(mesh).volume, exact.volume, 0.01 * exact.volume);
        }
    }
    if (shells != 1) {
        CHECK_THROWS(brep::stepText({body}));
        return;
    }
    const std::vector<brep::Body> back = brep::parseStep(brep::stepText({body}));
    CHECK(back.size() == 1);
    if (back.size() != 1) return;
    CHECK(back[0].validate().ok());
    CHECK(back[0].faces.size() == body.faces.size());
    CHECK_REL(back[0].massProperties().volume, exact.volume);
    CHECK_REL(back[0].massProperties().surfaceArea, exact.surfaceArea);
}

int facesOfType(const brep::Body& body, brep::SurfaceType type) {
    int count = 0;
    for (const brep::Face& face : body.faces) count += face.surface.type == type ? 1 : 0;
    return count;
}

brep::Body cube(double side) {
    return brep::makeBox({side, side, side}, {side / 2.0, side / 2.0, side / 2.0});
}

// The sharp straight edges along z.
std::vector<int> uprightEdges(const brep::Body& body) {
    std::vector<int> found;
    for (const int e : brep::sharpEdges(body)) {
        const brep::Edge& edge = body.edges[static_cast<std::size_t>(e)];
        if (edge.type != brep::CurveType::Line) continue;
        const Vec3 d = body.vertices[static_cast<std::size_t>(edge.end)] -
                       body.vertices[static_cast<std::size_t>(edge.start)];
        if (std::abs(d.z) > 0.999 * d.length()) found.push_back(e);
    }
    return found;
}

// Volume between two parallel sections of areas a and b whose sizes change
// evenly over a height (pyramids and cones).
double frustum(double a, double b, double height) {
    return height / 3.0 * (a + b + std::sqrt(a * b));
}

double spandrel(double r) { return r * r * (1.0 - kPi / 4.0); }

// A cube of side a with every edge and corner rounded to r.
double softCube(double a, double r) {
    return a * a * a - 12.0 * spandrel(r) * (a - 2.0 * r) - 8.0 * (r * r * r - kPi * r * r * r / 6.0);
}

// A plate with a boss on it and a bore through both.
brep::Body bossedPlate() {
    return (brep::makeBox({8.0, 8.0, 1.0}, {0.0, 0.0, 0.5}) | brep::makeCylinder(2.0, 3.0)) -
           brep::makeCylinder(1.0, 5.0).translated({0.0, 0.0, -1.0});
}

const Vec3 kUp{0.0, 0.0, 1.0};
const Vec3 kDown{0.0, 0.0, -1.0};

}  // namespace

TEST(brep_face_selection) {
    const brep::Body box = cube(4.0);
    CHECK(brep::facesNamed(box, "z+").size() == 1);
    CHECK(brep::facesNamed(box, "nothing").empty());
    CHECK(brep::facesFacing(box, kUp) == brep::facesNamed(box, "z+"));
    CHECK(brep::facesFacing(box, {1.0, 1.0, 0.0}).empty());
    CHECK(brep::facesAlong(box, kUp).size() == 4);

    // The wall of a cylinder runs along its axis; its ends face along it.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    CHECK(brep::facesAlong(shaft, kUp).size() == 1);
    CHECK(brep::facesAlong(shaft, {1.0, 0.0, 0.0}).size() == 2);
    CHECK(brep::facesFacing(shaft, kDown).size() == 1);
    CHECK(brep::facesAlong(brep::makeSphere(1.0), kUp).empty());
}

TEST(brep_offset_moves_faces) {
    const brep::Body box = cube(4.0);
    const brep::Body grown = brep::offset(box, 1.0);
    checkSolid(grown, 0);
    CHECK_REL(grown.massProperties().volume, 216.0);
    CHECK_NEAR((grown.massProperties().centroid - Vec3{2, 2, 2}).length(), 0.0, 1e-9);
    CHECK_REL(brep::offset(box, -1.0).massProperties().volume, 8.0);
    CHECK_REL(brep::offset(box, 0.0).massProperties().volume, 64.0);

    // One face at a time.
    std::vector<double> distances(box.faces.size(), 0.0);
    distances[static_cast<std::size_t>(brep::facesFacing(box, kUp)[0])] = 2.0;
    distances[static_cast<std::size_t>(brep::facesFacing(box, {1, 0, 0})[0])] = -1.0;
    const brep::Body pushed = brep::offsetFaces(box, distances);
    checkSolid(pushed, 0);
    CHECK_REL(pushed.massProperties().volume, 3.0 * 4.0 * 6.0);

    // Round bodies change radius.
    const brep::Body shaft = brep::offset(brep::makeCylinder(2.0, 3.0), 0.5);
    checkSolid(shaft, 0);
    CHECK_REL(shaft.massProperties().volume, kPi * 6.25 * 4.0);
    CHECK_REL(brep::offset(brep::makeSphere(2.0), 1.0).massProperties().volume, 36.0 * kPi);
    const brep::Body ring = brep::offset(brep::makeTorus(3.0, 1.0), 0.5);
    checkSolid(ring, 1);
    CHECK_REL(ring.massProperties().volume, 2.0 * kPi * kPi * 3.0 * 2.25);

    // A cone stays a cone of the same shape, smaller about its inscribed
    // sphere; the tip moves with it.
    const brep::Body cone = brep::makeCone(2.0, 0.0, 4.0);
    const brep::Body smaller = brep::offset(cone, -0.3);
    checkSolid(smaller, 0);
    const double inscribed = 8.0 / (2.0 + std::sqrt(20.0));
    const double ratio = 1.0 - 0.3 / inscribed;
    CHECK_REL(smaller.massProperties().volume, kPi * 16.0 / 3.0 * ratio * ratio * ratio);

    // There and back again.
    const brep::Body frustumBody = brep::makeCone(2.0, 1.0, 2.0);
    const brep::Body back = brep::offset(brep::offset(frustumBody, -0.2), 0.2);
    checkSolid(back, 0);
    CHECK_REL(back.massProperties().volume, frustumBody.massProperties().volume);
    CHECK_REL(back.massProperties().surfaceArea, frustumBody.massProperties().surfaceArea);

    // Fillets stay tangent: a rounded cube shrinks to a rounded cube.
    const brep::Body soft = brep::fillet(box, brep::sharpEdges(box), 1.0);
    const brep::Body softer = brep::offset(soft, -0.5);
    checkSolid(softer, 0);
    CHECK(softer.faces.size() == 26);
    CHECK_REL(softer.massProperties().volume, softCube(3.0, 0.5));
    CHECK(brep::sharpEdges(softer).empty());

    // A part with a hole: the hole widens as the part shrinks.
    const brep::Body plate =
        brep::makeBox({8.0, 8.0, 2.0}) - brep::makeCylinder(1.0, 4.0).translated({0, 0, -2});
    const brep::Body thinner = brep::offset(plate, -0.25);
    checkSolid(thinner, 1);
    CHECK_REL(thinner.massProperties().volume, (7.5 * 7.5 - kPi * 1.25 * 1.25) * 1.5);
}

TEST(brep_shell_hollows_out) {
    const brep::Body box = cube(4.0);
    const double t = 0.5;
    const std::vector<int> top = brep::facesFacing(box, kUp);

    // An open box.
    const brep::Body tub = brep::shell(box, top, t);
    checkSolid(tub, 0);
    CHECK_REL(tub.massProperties().volume, 64.0 - 3.0 * 3.0 * 3.5);
    CHECK(tub.faces.size() == 11);
    CHECK(brep::facesNamed(tub, "inside").size() == 5);

    // Open at both ends: a square tube.
    std::vector<int> ends = top;
    ends.push_back(brep::facesFacing(box, kDown)[0]);
    const brep::Body tube = brep::shell(box, ends, t);
    checkSolid(tube, 1);
    CHECK_REL(tube.massProperties().volume, 64.0 - 9.0 * 4.0);

    // Open nowhere: a cavity.
    const brep::Body hollow = brep::shell(box, {}, t);
    checkSolid(hollow, 0, 2);
    CHECK_REL(hollow.massProperties().volume, 64.0 - 27.0);

    // A cup and a pipe.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    const brep::Body cup = brep::shell(shaft, brep::facesFacing(shaft, kUp), t);
    checkSolid(cup, 0);
    CHECK_REL(cup.massProperties().volume, kPi * (4.0 * 3.0 - 2.25 * 2.5));
    CHECK(cup.faces.size() == 5);
    const brep::Body pipe = brep::shell(
        shaft, {brep::facesFacing(shaft, kUp)[0], brep::facesFacing(shaft, kDown)[0]}, t);
    checkSolid(pipe, 1);
    CHECK_REL(pipe.massProperties().volume, kPi * (4.0 - 2.25) * 3.0);

    // A hollow ball and a funnel.
    const brep::Body ball = brep::shell(brep::makeSphere(2.0), {}, t);
    checkSolid(ball, 0, 2);
    CHECK_REL(ball.massProperties().volume, 4.0 / 3.0 * kPi * (8.0 - 3.375));
    const brep::Body cone = brep::makeCone(1.0, 2.0, 2.0);
    const brep::Body funnel = brep::shell(cone, brep::facesFacing(cone, kUp), 0.2);
    checkSolid(funnel, 0);
    CHECK(facesOfType(funnel, brep::SurfaceType::Cone) == 2);
    CHECK(funnel.massProperties().volume < 0.5 * cone.massProperties().volume);

    // An angle section, open on top.
    const brep::Body angle = brep::extrude({{0, 0}, {6, 0}, {6, 2}, {2, 2}, {2, 6}, {0, 6}}, 4.0);
    const brep::Body trough = brep::shell(angle, brep::facesFacing(angle, kUp), t);
    checkSolid(trough, 0);
    CHECK_REL(trough.massProperties().volume, 80.0 - 9.0 * 3.5);

    // A block with rounded sides, open on top: the inside is rounded too.
    const brep::Body rounded = brep::fillet(box, uprightEdges(box), 1.0);
    const brep::Body tray = brep::shell(rounded, brep::facesFacing(rounded, kUp), t);
    checkSolid(tray, 0);
    CHECK_REL(tray.massProperties().volume,
              (16.0 - 4.0 * spandrel(1.0)) * 4.0 - (9.0 - 4.0 * spandrel(0.5)) * 3.5);

    // A cube rounded all over, hollow: an even wall everywhere.
    const brep::Body soft = brep::fillet(box, brep::sharpEdges(box), 1.0);
    const brep::Body egg = brep::shell(soft, {}, t);
    checkSolid(egg, 0, 2);
    CHECK_REL(egg.massProperties().volume, softCube(4.0, 1.0) - softCube(3.0, 0.5));

    // A plate with a boss and a bore, hollowed from below. Inside: the
    // plate less its walls, the boss less its wall and top, and around the
    // bore a tube of wall left standing.
    const brep::Body part = bossedPlate();
    const brep::Body cover = brep::shell(part, brep::facesFacing(part, kDown), 0.2);
    checkSolid(cover, 1);
    const double inside = 7.6 * 7.6 * 0.8 + kPi * 1.8 * 1.8 * 2.0 - kPi * 1.2 * 1.2 * 2.8;
    CHECK_REL(cover.massProperties().volume, part.massProperties().volume - inside);
}

TEST(brep_draft_leans_walls) {
    const brep::Body box = cube(4.0);
    const double angle = radians(10.0);
    const double t = std::tan(angle);
    const std::vector<int> walls = brep::facesAlong(box, kUp);

    // About the bottom: a pyramid frustum, the bottom as it was.
    const brep::Body tapered = brep::draft(box, walls, kUp, {0, 0, 0}, angle);
    checkSolid(tapered, 0);
    const double topSide = 4.0 - 8.0 * t;
    CHECK_REL(tapered.massProperties().volume, frustum(16.0, topSide * topSide, 4.0));
    CHECK(tapered.faces.size() == 6);
    // The walls now look up by the draft angle.
    int leaning = 0;
    for (const brep::Face& face : tapered.faces) {
        const Vec3 n = face.sameSense ? face.surface.frame.z : -face.surface.frame.z;
        if (std::abs(n.z - std::sin(angle)) < 1e-12) ++leaning;
    }
    CHECK(leaning == 4);

    // About the middle: wider below, narrower above.
    const brep::Body waisted = brep::draft(box, walls, kUp, {0, 0, 2}, angle);
    checkSolid(waisted, 0);
    const double low = 4.0 + 4.0 * t;
    const double high = 4.0 - 4.0 * t;
    CHECK_REL(waisted.massProperties().volume, frustum(low * low, high * high, 4.0));

    // The other way, and pulled the other way: both widen upwards.
    const brep::Body flared = brep::draft(box, walls, kUp, {0, 0, 0}, -angle);
    const double wide = 4.0 + 8.0 * t;
    CHECK_REL(flared.massProperties().volume, frustum(16.0, wide * wide, 4.0));
    CHECK_REL(brep::draft(box, walls, kDown, {0, 0, 0}, angle).massProperties().volume,
              flared.massProperties().volume);

    // One wall only: a wedge comes off.
    const brep::Body one = brep::draft(box, brep::facesFacing(box, {1, 0, 0}), kUp, {0, 0, 0}, angle);
    checkSolid(one, 0);
    CHECK_REL(one.massProperties().volume, 64.0 - 0.5 * 4.0 * 4.0 * t * 4.0);

    // A cylinder becomes a cone.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    const brep::Body plug = brep::draft(shaft, brep::facesAlong(shaft, kUp), kUp, {0, 0, 0}, angle);
    checkSolid(plug, 0);
    const double topRadius = 2.0 - 3.0 * t;
    CHECK_REL(plug.massProperties().volume, frustum(kPi * 4.0, kPi * topRadius * topRadius, 3.0));
    CHECK(facesOfType(plug, brep::SurfaceType::Cone) == 1);
    CHECK(facesOfType(plug, brep::SurfaceType::Cylinder) == 0);
    // Drafting back makes it a cylinder again.
    const brep::Body again = brep::draft(plug, brep::facesAlong(plug, kUp), kUp, {0, 0, 0}, -angle);
    checkSolid(again, 0);
    CHECK(facesOfType(again, brep::SurfaceType::Cylinder) == 1);
    CHECK_REL(again.massProperties().volume, kPi * 12.0);

    // A plate with a boss and a bore: outside walls close in, the bore opens.
    const brep::Body part = bossedPlate();
    const double s = std::tan(radians(5.0));
    const brep::Body moulded =
        brep::draft(part, brep::facesAlong(part, kUp), kUp, {0, 0, 0}, radians(5.0));
    checkSolid(moulded, 1);
    const auto disc = [](double r) { return kPi * r * r; };
    CHECK_REL(moulded.massProperties().volume,
              frustum(64.0, (8.0 - 2.0 * s) * (8.0 - 2.0 * s), 1.0) +
                  frustum(disc(2.0 - s), disc(2.0 - 3.0 * s), 2.0) -
                  frustum(disc(1.0), disc(1.0 + 3.0 * s), 3.0));
    CHECK(facesOfType(moulded, brep::SurfaceType::Cone) == 2);

    // Rounded sides stay tangent to the walls: cones between leaning planes.
    const brep::Body rounded = brep::fillet(box, uprightEdges(box), 1.0);
    const brep::Body bar = brep::draft(rounded, brep::facesAlong(rounded, kUp), kUp, {0, 0, 0}, angle);
    checkSolid(bar, 0);
    CHECK(facesOfType(bar, brep::SurfaceType::Cone) == 4);
    CHECK(brep::sharpEdges(bar).size() == 16);
    // Each section is a square of side 4 - 2tz with corners of radius 1 - tz.
    const double squares = (64.0 - std::pow(4.0 - 8.0 * t, 3.0)) / (6.0 * t);
    const double corners = (1.0 - std::pow(1.0 - 4.0 * t, 3.0)) / (3.0 * t);
    CHECK_REL(bar.massProperties().volume, squares - (4.0 - kPi) * corners);

    // Wherever the part stands.
    const Vec3 axis{1.0, 2.0, 3.0};
    const Vec3 shift{5.0, -3.0, 2.0};
    const brep::Body moved = part.rotated(axis, 0.7).translated(shift);
    const Vec3 pull = Mat4::rotation(axis, 0.7).transformPoint(kUp);
    const brep::Body movedMoulded =
        brep::draft(moved, brep::facesAlong(moved, pull), pull, shift, radians(5.0));
    checkSolid(movedMoulded, 1);
    CHECK_REL(movedMoulded.massProperties().volume, moulded.massProperties().volume);
}

TEST(brep_draft_and_shell_make_a_moulded_part) {
    // A tray as it would be moulded: round the upright corners, draft,
    // hollow out from the top.
    const brep::Body block = brep::makeBox({60.0, 40.0, 20.0}, {0.0, 0.0, 10.0});
    const brep::Body rounded = brep::fillet(block, uprightEdges(block), 6.0);
    // Pulled out downwards: the walls flare upwards about the bottom.
    const brep::Body drafted =
        brep::draft(rounded, brep::facesAlong(rounded, kUp), kDown, {0, 0, 0}, radians(4.0));
    checkSolid(drafted, 0);
    CHECK(drafted.massProperties().volume > rounded.massProperties().volume);

    const brep::Body tray = brep::shell(drafted, brep::facesFacing(drafted, kUp), 2.0);
    checkSolid(tray, 0);
    CHECK(tray.faces.size() == 19);
    CHECK(facesOfType(tray, brep::SurfaceType::Cone) == 8);
    CHECK(brep::facesNamed(tray, "inside").size() == 9);
    CHECK(tray.massProperties().volume < 0.35 * drafted.massProperties().volume);
    // The cavity is the drafted body with all but its top moved in by 2.
    std::vector<double> distances(drafted.faces.size(), -2.0);
    distances[static_cast<std::size_t>(brep::facesFacing(drafted, kUp)[0])] = 0.0;
    CHECK_REL(tray.massProperties().volume,
              drafted.massProperties().volume -
                  brep::offsetFaces(drafted, distances).massProperties().volume);
    // The floor is 2 thick.
    AABB insideBox;
    for (const int f : brep::facesNamed(tray, "inside")) {
        for (const brep::Loop& loop : tray.faces[static_cast<std::size_t>(f)].loops) {
            for (const brep::OrientedEdge& oe : loop.edges) {
                const brep::Edge& e = tray.edges[static_cast<std::size_t>(oe.edge)];
                insideBox.expand(tray.vertices[static_cast<std::size_t>(e.start)]);
            }
        }
    }
    CHECK_REL(insideBox.min.z, 2.0);
    CHECK_REL(insideBox.max.z, 20.0);
}

TEST(brep_reshape_refuses_bad_requests) {
    const brep::Body box = cube(4.0);
    const std::vector<int> top = brep::facesFacing(box, kUp);
    // Sizes and indices.
    CHECK_THROWS(brep::shell(box, top, 0.0));
    CHECK_THROWS(brep::shell(box, top, -1.0));
    CHECK_THROWS(brep::shell(box, {42}, 0.5));
    CHECK_THROWS(brep::draft(box, {-1}, kUp, {0, 0, 0}, 0.1));
    CHECK_THROWS(brep::draft(box, top, {0, 0, 0}, {0, 0, 0}, 0.1));
    CHECK_THROWS(brep::draft(box, brep::facesAlong(box, kUp), kUp, {0, 0, 0}, radians(89.0)));
    CHECK_THROWS(brep::offsetFaces(box, {1.0, 2.0}));
    // Nothing left inside, or of the body.
    CHECK_THROWS(brep::shell(box, top, 2.0));
    CHECK_THROWS(brep::offset(box, -2.0));
    CHECK_THROWS(brep::offset(brep::makeCylinder(2.0, 3.0), -2.0));
    CHECK_THROWS(brep::offset(brep::makeTorus(3.0, 1.0), 2.5));
    // The walls of a block lean in until they meet: no further.
    CHECK_THROWS(brep::draft(box, brep::facesAlong(box, kUp), kUp, {0, 0, 0}, radians(40.0)));
    // A face square to the pull has nowhere to lean.
    CHECK_THROWS(brep::draft(box, top, kUp, {0, 0, 0}, 0.1));
    // A zero angle changes nothing.
    CHECK_REL(brep::draft(box, top, kUp, {0, 0, 0}, 0.0).massProperties().volume, 64.0);

    // Round walls must be round about the pull; balls cannot be drafted.
    const brep::Body shaft = brep::makeCylinder(2.0, 3.0);
    CHECK_THROWS(brep::draft(shaft, brep::facesAlong(shaft, kUp), {1.0, 0.0, 0.0}, {0, 0, 0}, 0.1));
    const brep::Body ball = brep::makeSphere(2.0);
    CHECK_THROWS(brep::draft(ball, {0}, kUp, {0, 0, 0}, 0.1));
    // A flat wall leaning against an upright cylinder would meet it in an
    // ellipse: the wall cannot be drafted without the round corners.
    const brep::Body rounded = brep::fillet(box, uprightEdges(box), 1.0);
    const std::vector<int> oneWall = brep::facesFacing(rounded, {1, 0, 0});
    CHECK(oneWall.size() == 1);
    CHECK_THROWS(brep::draft(rounded, oneWall, kUp, {0, 0, 0}, 0.1));
    try {
        brep::draft(rounded, oneWall, kUp, {0, 0, 0}, 0.1);
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("brep::draft") != std::string::npos);
    }

    // An open face that is tangent to its neighbours cannot be opened.
    const brep::Body soft = brep::fillet(box, brep::sharpEdges(box), 1.0);
    CHECK_THROWS(brep::shell(soft, brep::facesFacing(soft, kUp), 0.5));
    // A wall thicker than a fillet's radius leaves no room for the fillet.
    CHECK_THROWS(brep::shell(soft, {}, 1.5));
}

# Checks a free-form (NURBS) STEP file written by this kernel against FreeCAD.
#
# FreeCAD (OpenCASCADE) reads the file on its own; every B-spline curve and
# surface it finds is then compared with what this kernel says about the same
# file: degree, number of control points, rational or not, points and first
# derivatives at the same parameters, length and area.
#
#   ./build/cad out/freeform.step --samples /tmp/samples.json
#   CAD_STEP=$PWD/out/freeform.step CAD_SAMPLES=/tmp/samples.json \
#       /Applications/FreeCAD.app/Contents/Resources/bin/freecadcmd tools/verify_freecad.py
#
# Prints one line for each curve and surface and ends with "RESULT: ALL MATCH"
# or "RESULT: MISMATCH".

import json
import math
import os

import FreeCAD
import Part
import numpy as np

step_path = os.environ["CAD_STEP"]
ours = json.load(open(os.environ["CAD_SAMPLES"]))

shape = Part.Shape()
shape.read(step_path)
print("FreeCAD %s read %s" % (".".join(FreeCAD.Version()[:3]), step_path))
print("  shape type %s, valid %s" % (shape.ShapeType, shape.isValid()))

all_ok = True


def verdict(good):
    global all_ok
    all_ok = all_ok and good
    return "ok" if good else "MISMATCH"


# Free curves are the edges that bound no face.
on_faces = set()
for face in shape.Faces:
    for edge in face.Edges:
        on_faces.add(edge.hashCode())
free = [edge for edge in shape.Edges if edge.hashCode() not in on_faces]
print("  %d free curves (ours %d), %d surfaces (ours %d)  %s"
      % (len(free), len(ours["curves"]), len(shape.Faces), len(ours["surfaces"]),
         verdict(len(free) == len(ours["curves"]) and len(shape.Faces) == len(ours["surfaces"]))))

for k, (edge, o) in enumerate(zip(free, ours["curves"])):
    curve = edge.Curve
    kind = type(curve).__name__
    same = kind == "BSplineCurve"
    apart = slope = 0.0
    if same:
        for s in o["samples"]:
            p = curve.value(s[0])
            d = curve.getD1(s[0])[1]
            apart = max(apart, math.dist((p.x, p.y, p.z), s[1:4]))
            slope = max(slope, math.dist((d.x, d.y, d.z), s[4:7]))
        same = (curve.Degree == o["degree"] and curve.NbPoles == o["poles"]
                and curve.isRational() == o["rational"])
    rel = abs(edge.Length - o["length"]) / o["length"]
    print("  curve %d: %s degree %d, %d poles, rational %s | points differ by %.2e, derivatives "
          "by %.2e, length %.9f vs ours %.9f (rel %.1e)  %s"
          % (k, kind, o["degree"], o["poles"], o["rational"], apart, slope, edge.Length, o["length"],
             rel, verdict(same and apart < 1e-9 and slope < 1e-8 and rel < 1e-6)))

# FreeCAD's own Face.Area is only good to about 1e-3 on rational patches, so
# the area is integrated here from FreeCAD's derivatives: Gauss-Legendre on
# every stretch between knots, quartered until the quarters add up. This is
# the rule the kernel uses, so what the comparison tests is the surface and
# its derivatives, not the rule; a patch with a crease or a flat corner can
# stop at the depth limit, good to about 1e-7.
nodes, node_weights = np.polynomial.legendre.leggauss(16)


def area_of(surface):
    def rule(u0, u1, v0, v1):
        total = 0.0
        for x, wx in zip(nodes, node_weights):
            for y, wy in zip(nodes, node_weights):
                u = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * x
                v = 0.5 * (v0 + v1) + 0.5 * (v1 - v0) * y
                total += wx * wy * surface.getDN(u, v, 1, 0).cross(surface.getDN(u, v, 0, 1)).Length
        return total * 0.25 * (u1 - u0) * (v1 - v0)

    def refine(u0, u1, v0, v1, whole, depth):
        mu, mv = 0.5 * (u0 + u1), 0.5 * (v0 + v1)
        cells = [(u0, mu, v0, mv), (mu, u1, v0, mv), (u0, mu, mv, v1), (mu, u1, mv, v1)]
        parts = [rule(*cell) for cell in cells]
        if depth >= 5 or abs(sum(parts) - whole) <= 1e-12 * abs(sum(parts)):
            return sum(parts)
        return sum(refine(*cell, part, depth + 1) for cell, part in zip(cells, parts))

    us, vs = surface.getUKnots(), surface.getVKnots()
    return sum(refine(a0, a1, b0, b1, rule(a0, a1, b0, b1), 0)
               for a0, a1 in zip(us[:-1], us[1:]) for b0, b1 in zip(vs[:-1], vs[1:]))


for k, (face, o) in enumerate(zip(shape.Faces, ours["surfaces"])):
    surface = face.Surface
    kind = type(surface).__name__
    same = kind == "BSplineSurface"
    apart = slope = 0.0
    area = float("nan")
    if same:
        for q in o["samples"]:
            p = surface.value(q[0], q[1])
            du = surface.getDN(q[0], q[1], 1, 0)
            dv = surface.getDN(q[0], q[1], 0, 1)
            apart = max(apart, math.dist((p.x, p.y, p.z), q[2:5]))
            slope = max(slope, math.dist((du.x, du.y, du.z), q[5:8]),
                        math.dist((dv.x, dv.y, dv.z), q[8:11]))
        same = (surface.UDegree == o["degreeU"] and surface.VDegree == o["degreeV"]
                and surface.NbUPoles == o["polesU"] and surface.NbVPoles == o["polesV"]
                and (surface.isURational() or surface.isVRational()) == o["rational"])
        area = area_of(surface)
    rel = abs(area - o["area"]) / o["area"]
    print("  surface %d: %s degree %dx%d, %dx%d poles, rational %s | points differ by %.2e, "
          "derivatives by %.2e, area %.9f vs ours %.9f (rel %.1e; Face.Area says %.6f)  %s"
          % (k, kind, o["degreeU"], o["degreeV"], o["polesU"], o["polesV"], o["rational"], apart,
             slope, area, o["area"], rel, face.Area,
             verdict(same and apart < 1e-9 and slope < 1e-8 and rel < 1e-7)))

print("RESULT:", "ALL MATCH" if all_ok else "MISMATCH")

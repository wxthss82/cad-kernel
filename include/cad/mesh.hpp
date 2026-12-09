#pragma once

#include <cstddef>

#include "cad/solid.hpp"

namespace cad {

// What a triangle mesh is, topologically. A mesh describes a solid only when
// isSolid() holds: every edge is shared by exactly two triangles that agree
// on which side is out.
struct MeshReport {
    std::size_t vertices = 0;  // vertices actually used by a triangle
    std::size_t edges = 0;
    std::size_t triangles = 0;
    std::size_t boundaryEdges = 0;      // used by one triangle: a hole
    std::size_t nonManifoldEdges = 0;   // used by three or more
    std::size_t inconsistentEdges = 0;  // two triangles wound the same way
    int components = 0;                 // connected pieces
    long eulerCharacteristic = 0;       // V - E + F
    int genus = -1;                     // total number of handles; -1 unless solid

    bool isSolid() const {
        return triangles > 0 && boundaryEdges == 0 && nonManifoldEdges == 0 &&
               inconsistentEdges == 0;
    }
};

MeshReport inspect(const TriMesh& mesh);

// The mesh as a polygon solid, ready for booleans, cuts and export.
Solid toSolid(const TriMesh& mesh);

MassProperties massProperties(const TriMesh& mesh);

}  // namespace cad

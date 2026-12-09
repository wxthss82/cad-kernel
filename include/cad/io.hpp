#pragma once

#include <string>

#include "cad/solid.hpp"

namespace cad {

// All writers throw std::runtime_error when the file cannot be written.
void writeStlBinary(const TriMesh& mesh, const std::string& path);
void writeStlAscii(const TriMesh& mesh, const std::string& path,
                   const std::string& name = "solid");
void writeObj(const TriMesh& mesh, const std::string& path);

// Reads a binary or ASCII STL file as a solid. The triangles are taken as
// they are: the file must describe a closed surface with outward-facing
// triangles for booleans and mass properties to be meaningful.
// Throws std::runtime_error when the file cannot be read or parsed.
Solid readStl(const std::string& path);

}  // namespace cad

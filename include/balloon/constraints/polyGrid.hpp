#pragma once
// Copied from OptiFlightC/include/mms/constraints/polyGrid.hpp (namespace MMS → OB).
#include "balloon/utils/mathUtils.hpp"
#include <vector>
#include "balloon/io/inputData.hpp"
using OB::Vec3;

 
// ─────────────────────────────────────────────────────────────────────────────
//  PolyGrid — preprocessing class
//  Computes convex-hull half-spaces for a collection of NFZ or GEO polyhedra.
//  Call once before the solver; reuse every constraint evaluation.
// ─────────────────────────────────────────────────────────────────────────────
 
struct halfSpace {
    double nx, ny, nz;   // outward unit normal
    double d;            // offset: plane equation  n·x = d  (inside: n·x <= d)
};
 
// One entry per polyhedron, each entry is the set of its half-spaces
using polyHalfSpaces = std::vector<std::vector<halfSpace>>;
 
class polyGrid {
public:
 
    // InputData for NFZ/GEO: outer vector = polyhedra, inner = vertices
    explicit polyGrid(const std::vector<OB::VolumeDef>& polhyedra);
 
    // Read-only access for the Poly namespace
    const polyHalfSpaces& getHalfSpaces() const { return halfspaces_; }
    int numPolyhedra() const { return static_cast<int>(halfspaces_.size()); }
 
private:
    polyHalfSpaces halfspaces_;
 
    // Compute convex-hull half-spaces for a single polyhedron (qhull wrapper)
    // Normals are guaranteed to point OUTWARD (same convention as MATLAB polyhedronVertexs)
    static std::vector<halfSpace> computeHalfSpaces(const std::vector<OB::Vec3>& vertices);
};
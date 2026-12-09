#include "balloon/constraints/polyGrid.hpp"
 
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <numeric>
 
#include "libqhull_r/qhull_ra.h"
 
using OB::Vec3;
 
// ─────────────────────────────────────────────────────────────────────────────
//  PolyGrid constructor
// ─────────────────────────────────────────────────────────────────────────────
 
polyGrid::polyGrid(const std::vector<OB::VolumeDef>& polyhedra) {
    halfspaces_.reserve(polyhedra.size());
    
    for (const auto& vol : polyhedra) {
       
        if (!vol.vertices_ned.empty()) {
            halfspaces_.push_back(computeHalfSpaces(vol.vertices_ned));
        }
    }
}
 
// ─────────────────────────────────────────────────────────────────────────────
//  computeHalfSpaces
//
//  Convention (same as MATLAB code):
//    n · x  <=  d   →  point is INSIDE the polyhedron
//    n · x  >   d   →  point is OUTSIDE
//
//  i.e.  signed_distance = n·x - d
//        > 0  →  outside
//        <= 0 →  inside
// ─────────────────────────────────────────────────────────────────────────────
 
std::vector<halfSpace> polyGrid::computeHalfSpaces(const std::vector<Vec3>& vertices) {
 
    if (vertices.size() < 4)
        throw std::runtime_error("polyGrid: need at least 4 vertices for a 3-D convex hull");
 
    const int dim = 3;
    const int n   = static_cast<int>(vertices.size());
 
    // Flat array for qhull [x0,y0,z0, x1,y1,z1, ...]
    std::vector<double> coords(n * dim);
    for (int i = 0; i < n; ++i) {
        coords[i*dim + 0] = vertices[i].x;
        coords[i*dim + 1] = vertices[i].y;
        coords[i*dim + 2] = vertices[i].z;
    }
 
    // Centroid calculation used to orient normals outward later
    double cx = 0, cy = 0, cz = 0;
    for (const auto& v : vertices) { cx += v.x; cy += v.y; cz += v.z; }
    cx /= n; cy /= n; cz /= n;
 
    // Run qhull
    qhT qh;
    qh_zero(&qh, stderr);
    char flags[] = "qhull Qt";
 
    int exitcode = qh_new_qhull(&qh,
                                 dim, n,
                                 coords.data(),
                                 false,      // ismalloc
                                 flags, // options: Qt = triangulated output
                                 nullptr,    // outfile (stdout suppressed)
                                 stderr);    // errfile
 
    if (exitcode != 0) {
        qh_freeqhull(&qh, !qh_ALL);
        throw std::runtime_error("polyGrid: qhull failed (exitcode=" + std::to_string(exitcode) + ")");
    }
 
    std::vector<halfSpace> result;
    result.reserve(qh.num_facets);
 
    facetT* facet;
    FORALLfacet_(qh.facet_list) {
        if (facet->upperdelaunay) continue; // skip infinite facets
 
        double nx = facet->normal[0];
        double ny = facet->normal[1];
        double nz = facet->normal[2];
        double  d = -facet->offset; // qhull stores: n·x + offset = 0  →  d = -offset
 
        // Ensure normal points OUTWARD (away from centroid)
        // n · (centroid - p1) < 0 means normal already points away from centroid
        double dot = nx*cx + ny*cy + nz*cz - d;
        if (dot > 0.0) {   // normal points inward → flip
            nx = -nx; ny = -ny; nz = -nz; d = -d;
        }
 
        result.push_back({nx, ny, nz, d});
    }
 
    qh_freeqhull(&qh, !qh_ALL);
    return result;
}
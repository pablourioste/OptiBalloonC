#pragma once
// Copied from OptiFlightC/include/mms/constraints/polyUtils.hpp (namespace MMS → OB).
// Signed distances to convex polyhedra (half-spaces from polyGrid / Qhull).
 
#include <array>
#include <vector>
#include "balloon/constraints/polyGrid.hpp"
#include "balloon/io/inputData.hpp" // Requerido para OB::VolumeDef
 
namespace poly {
 
    // ── Hard constraints and soft costs of NFZ / GEO volumes (with strictness) ──

    void addConstraintsNFZ(const polyGrid& grid,
                           const std::vector<OB::VolumeDef>& nfz_defs,
                           const std::vector<double>& x,
                           const std::vector<double>& y,
                           const std::vector<double>& z,
                           double epsilon,
                           double scale,
                           std::vector<double>& g);
 
    void addConstraintsGEO(const polyGrid& grid,
                           const std::vector<OB::VolumeDef>& geo_defs,
                           const std::vector<double>& x,
                           const std::vector<double>& y,
                           const std::vector<double>& z,
                           double epsilon,
                           double scale,
                           std::vector<double>& g);

    double evalCostCoverage(const polyGrid& grid,
                            const std::vector<OB::VolumeDef>& geo_defs,
                            const std::vector<double>& x,
                            const std::vector<double>& y,
                            const std::vector<double>& z,
                            double max_weight,
                            double D_ref,
                            double d_influence);

    double evalCostAvoidance(const polyGrid& grid,
                             const std::vector<OB::VolumeDef>& nfz_defs,
                             const std::vector<double>& x,
                             const std::vector<double>& y,
                             const std::vector<double>& z,
                             double max_weight,
                             double D_ref,
                             double d_influence);


    void evalGradAvoidance(const polyGrid& grid,
                       const std::vector<OB::VolumeDef>& nfz_defs,
                       const std::vector<double>& x, // en metros
                       const std::vector<double>& y, // en metros
                       const std::vector<double>& z, // en metros
                       double max_weight, 
                       double d_influence,
                       std::vector<double>& grad_x,  // Acumuladores dimensionales
                       std::vector<double>& grad_y,
                       std::vector<double>& grad_z);

    void evalGradCoverage(const polyGrid& grid,
                      const std::vector<OB::VolumeDef>& geo_defs,
                      const std::vector<double>& x, // en metros
                      const std::vector<double>& y, // en metros
                      const std::vector<double>& z, // en metros
                      double max_weight, 
                      double d_influence,
                      std::vector<double>& grad_x,  // Acumuladores dimensionales temporales
                      std::vector<double>& grad_y,
                      std::vector<double>& grad_z);

    // Second derivatives of the soft costs w.r.t. REAL positions (metres).
    // Per node i, accumulates the lower triangle of the 3×3 block in
    // hess[i] = {xx, yx, yy, zx, zy, zz}. Inside the influence band the cost of
    // a zone is factor·v², v = n_active·p − d ∓ margin, so the block is
    // 2·factor·n nᵀ; outside the band (or saturated) it is zero.
    void evalHessAvoidance(const polyGrid& grid,
                           const std::vector<OB::VolumeDef>& nfz_defs,
                           const std::vector<double>& x,
                           const std::vector<double>& y,
                           const std::vector<double>& z,
                           double max_weight,
                           double d_influence,
                           std::vector<std::array<double, 6>>& hess);

    void evalHessCoverage(const polyGrid& grid,
                          const std::vector<OB::VolumeDef>& geo_defs,
                          const std::vector<double>& x,
                          const std::vector<double>& y,
                          const std::vector<double>& z,
                          double max_weight,
                          double d_influence,
                          std::vector<std::array<double, 6>>& hess);

    // True when some zone in defs is soft (0 < strictness < 1) with a positive
    // weight, i.e. the corresponding soft cost can be non-zero.
    bool hasSoftZones(const std::vector<OB::VolumeDef>& defs, double max_weight);

} // namespace poly
#include "balloon/constraints/polyUtils.hpp"
#include <algorithm>
#include <limits>

namespace poly {

// ─────────────────────────────────────────────────────────────────────────────
//  Helper: Linear weight calculation for Soft Constraints
//    strictness = 0.00 -> weight = 0.0
//    strictness = 0.99 -> weight = max_weight
// ─────────────────────────────────────────────────────────────────────────────
inline double calculateSoftWeight(double strictness, double max_weight) {
    if (strictness <= 0.0) return 0.0;
    if (strictness >= 1.0) return 0.0; // Hard constraints do not contribute to soft cost
    
    // Simple linear mapping from [0.0, 0.99] to [0.0, max_weight]
    return (strictness / 0.99) * max_weight;
}

// ─────────────────────────────────────────────────────────────────────────────
//  1. NFZ Hard Constraints
//  Only appends to g if strictness == 1.0
// ─────────────────────────────────────────────────────────────────────────────
void addConstraintsNFZ(const polyGrid& grid,
                       const std::vector<OB::VolumeDef>& nfz_defs,
                       const std::vector<double>& x,
                       const std::vector<double>& y,
                       const std::vector<double>& z,
                       double epsilon,
                       double scale,
                       std::vector<double>& g) {
 
    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
 
    // Iterate by index to match the geometric polyhedron with its JSON definitions
    for (size_t j = 0; j < hss.size(); ++j) {
        if (nfz_defs[j].strictness < 1.0) {
            continue; // Skip soft constraints (they go to the cost function)
        }

        const auto& hs = hss[j];
        for (int i = 0; i < N; ++i) {               
            double inside_measure = -std::numeric_limits<double>::infinity();
            for (const auto& h : hs) {              
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                inside_measure = std::max(inside_measure, sd);
            }
            // Logic is completely untouched: matches your exact original formulation
            g.push_back((epsilon - inside_measure) / scale);
        }
    }
}
 
// ─────────────────────────────────────────────────────────────────────────────
//  2. GEO Hard Constraints
//  Only appends to g if strictness == 1.0
// ─────────────────────────────────────────────────────────────────────────────
void addConstraintsGEO(const polyGrid& grid,
                       const std::vector<OB::VolumeDef>& geo_defs,
                       const std::vector<double>& x,
                       const std::vector<double>& y,
                       const std::vector<double>& z,
                       double epsilon,
                       double scale,
                       std::vector<double>& g) {
 
    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
 
    for (size_t j = 0; j < hss.size(); ++j) {
        if (geo_defs[j].strictness < 1.0) {
            continue; // Skip soft constraints (they go to the cost function)
        }

        const auto& hs = hss[j];
        for (const auto& h : hs) {                  
            for (int i = 0; i < N; ++i) {           
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                // Logic is completely untouched: matches your exact original formulation
                g.push_back((sd + epsilon) / scale);
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  3. AVOIDANCE COST (Soft Constraints for NFZ)
//  Only calculates cost if 0.0 < strictness < 1.0
// ─────────────────────────────────────────────────────────────────────────────
double evalCostAvoidance(const polyGrid& grid,
                         const std::vector<OB::VolumeDef>& nfz_defs,
                         const std::vector<double>& x,
                         const std::vector<double>& y,
                         const std::vector<double>& z,
                         double max_weight, 
                         double D_ref,
                         double d_influence) {

    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
    double total_cost = 0.0;
    
    const double d_margin = 200; 
    const double d_inf_sq = d_influence * d_influence;

    for (size_t j = 0; j < hss.size(); ++j) {
        double strictness = nfz_defs[j].strictness;
        
        if (strictness <= 0.0 || strictness >= 1.0) {
            continue; // Skip if 0 (disabled) or 1 (hard constraint handled via bounds)
        }
        
        double current_weight = calculateSoftWeight(strictness, max_weight);
        double cost_sum = 0.0;
        const auto& hs = hss[j];

        for (int i = 0; i < N; ++i) {               
            double inside_measure = -std::numeric_limits<double>::infinity();
            for (const auto& h : hs) {              
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                inside_measure = std::max(inside_measure, sd);
            }
            double v = inside_measure - d_margin;
            if (v < 0.0) {
                if (-v < d_influence) {
                    cost_sum += v * v;
                } else {
                    cost_sum += d_inf_sq;
                }
            }
        }
        
        total_cost += (current_weight * cost_sum) / (d_inf_sq * N);
    }
    
    return total_cost;
}

// ─────────────────────────────────────────────────────────────────────────────
//  4. COVERAGE ZONE COST (Soft Constraints for GEO)
//  Only calculates cost if 0.0 < strictness < 1.0
// ─────────────────────────────────────────────────────────────────────────────
double evalCostCoverage(const polyGrid& grid,
                        const std::vector<OB::VolumeDef>& geo_defs,
                        const std::vector<double>& x,
                        const std::vector<double>& y,
                        const std::vector<double>& z,
                        double max_weight, 
                        double D_ref,
                        double d_influence) {

    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
    double total_cost = 0.0;
    
    const double d_margin = 200; 
    const double d_inf_sq = d_influence * d_influence;

    for (size_t j = 0; j < hss.size(); ++j) {
        double strictness = geo_defs[j].strictness;
        
        if (strictness <= 0.0 || strictness >= 1.0) {
            continue; // Skip if 0 (disabled) or 1 (hard constraint handled via bounds)
        }

        double current_weight = calculateSoftWeight(strictness, max_weight);
        double cost_sum = 0.0;
        const auto& hs = hss[j];

        for (int i = 0; i < N; ++i) {               
            double inside_measure = -std::numeric_limits<double>::infinity();
            for (const auto& h : hs) {              
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                inside_measure = std::max(inside_measure, sd);
            }
            double v = inside_measure + d_margin;
            if (v > 0.0) {
                if (v < d_influence) {
                    cost_sum += v * v; 
                } else {
                    cost_sum += d_inf_sq;
                }
            }
        }
        
        total_cost += (current_weight * cost_sum) / (d_inf_sq * N);
    }
    
    return total_cost;
}

void evalGradAvoidance(const polyGrid& grid,
                       const std::vector<OB::VolumeDef>& nfz_defs,
                       const std::vector<double>& x, // en metros
                       const std::vector<double>& y, // en metros
                       const std::vector<double>& z, // en metros
                       double max_weight, 
                       double d_influence,
                       std::vector<double>& grad_x,  // Acumuladores dimensionales
                       std::vector<double>& grad_y,
                       std::vector<double>& grad_z) {

    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
    const double d_margin = 200; 
    const double d_inf_sq = d_influence * d_influence;

    for (size_t j = 0; j < hss.size(); ++j) {
        double strictness = nfz_defs[j].strictness;
        if (strictness <= 0.0 || strictness >= 1.0) continue; 
        
        double current_weight = calculateSoftWeight(strictness, max_weight);
        const auto& hs = hss[j];
        const double factor = current_weight / (d_inf_sq * N);

        for (int i = 0; i < N; ++i) {               
            double inside_measure = -std::numeric_limits<double>::infinity();
            const auto* active_h = &hs[0];

            for (const auto& h : hs) {              
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                if (sd > inside_measure) {
                    inside_measure = sd;
                    active_h = &h;
                }
            }

            double v = inside_measure - d_margin;
            if (v < 0.0 && -v < d_influence) {
                double common_deriv = 2.0 * v * factor;

                // Acumulación dimensional pura
                grad_x[i] += common_deriv * active_h->nx;
                grad_y[i] += common_deriv * active_h->ny;
                grad_z[i] += common_deriv * active_h->nz;
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────

void evalGradCoverage(const polyGrid& grid,
                      const std::vector<OB::VolumeDef>& geo_defs,
                      const std::vector<double>& x, // en metros
                      const std::vector<double>& y, // en metros
                      const std::vector<double>& z, // en metros
                      double max_weight, 
                      double d_influence,
                      std::vector<double>& grad_x,  // Acumuladores dimensionales temporales
                      std::vector<double>& grad_y,
                      std::vector<double>& grad_z) {

    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
    const double d_margin = 200; 
    const double d_inf_sq = d_influence * d_influence;

    for (size_t j = 0; j < hss.size(); ++j) {
        double strictness = geo_defs[j].strictness;
        if (strictness <= 0.0 || strictness >= 1.0) continue; 

        double current_weight = calculateSoftWeight(strictness, max_weight);
        const auto& hs = hss[j];
        const double factor = current_weight / (d_inf_sq * N);

        for (int i = 0; i < N; ++i) {               
            double inside_measure = -std::numeric_limits<double>::infinity();
            const auto* active_h = &hs[0];

            for (const auto& h : hs) {              
                double sd = h.nx*x[i] + h.ny*y[i] + h.nz*z[i] - h.d;
                if (sd > inside_measure) {
                    inside_measure = sd;
                    active_h = &h;
                }
            }

            double v = inside_measure + d_margin;
            if (v > 0.0 && v < d_influence) {
                // Coste local: v^2 -> Derivada local respecto a v: 2 * v
                // Multiplicado por el peso de la zona y promediado por N a través de 'factor'
                double common_deriv = 2.0 * v * factor;

                // Acumulación de derivadas parciales en metros reales
                grad_x[i] += common_deriv * active_h->nx;
                grad_y[i] += common_deriv * active_h->ny;
                grad_z[i] += common_deriv * active_h->nz;
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  5. HESSIANS of the soft costs (same active face / band logic as the gradients)
// ─────────────────────────────────────────────────────────────────────────────
namespace {
// sign = −1 → avoidance (v = sd − margin, active for −d_inf < v < 0)
// sign = +1 → coverage  (v = sd + margin, active for 0 < v < d_inf)
void evalHessSoftZones(const polyGrid& grid, const std::vector<OB::VolumeDef>& defs,
                       const std::vector<double>& x, const std::vector<double>& y,
                       const std::vector<double>& z, double max_weight, double d_influence,
                       double sign, std::vector<std::array<double, 6>>& hess) {
    const int N = static_cast<int>(x.size());
    const auto& hss = grid.getHalfSpaces();
    const double d_margin = 200;
    const double d_inf_sq = d_influence * d_influence;

    for (size_t j = 0; j < hss.size(); ++j) {
        const double strictness = defs[j].strictness;
        if (strictness <= 0.0 || strictness >= 1.0) continue;

        const double factor = calculateSoftWeight(strictness, max_weight) / (d_inf_sq * N);
        const auto& hs = hss[j];

        for (int i = 0; i < N; ++i) {
            double inside_measure = -std::numeric_limits<double>::infinity();
            const auto* h = &hs[0];
            for (const auto& hh : hs) {
                const double sd = hh.nx * x[i] + hh.ny * y[i] + hh.nz * z[i] - hh.d;
                if (sd > inside_measure) { inside_measure = sd; h = &hh; }
            }
            const double v = inside_measure + sign * d_margin;
            const double a = sign * v;                 // distance into the band, > 0 when active
            if (!(a > 0.0 && a < d_influence)) continue;

            const double c = 2.0 * factor;             // ∂²(factor·v²)/∂v²
            auto& H = hess[i];
            H[0] += c * h->nx * h->nx;
            H[1] += c * h->ny * h->nx;
            H[2] += c * h->ny * h->ny;
            H[3] += c * h->nz * h->nx;
            H[4] += c * h->nz * h->ny;
            H[5] += c * h->nz * h->nz;
        }
    }
}
} // namespace

void evalHessAvoidance(const polyGrid& grid, const std::vector<OB::VolumeDef>& nfz_defs,
                       const std::vector<double>& x, const std::vector<double>& y,
                       const std::vector<double>& z, double max_weight, double d_influence,
                       std::vector<std::array<double, 6>>& hess) {
    evalHessSoftZones(grid, nfz_defs, x, y, z, max_weight, d_influence, -1.0, hess);
}

void evalHessCoverage(const polyGrid& grid, const std::vector<OB::VolumeDef>& geo_defs,
                      const std::vector<double>& x, const std::vector<double>& y,
                      const std::vector<double>& z, double max_weight, double d_influence,
                      std::vector<std::array<double, 6>>& hess) {
    evalHessSoftZones(grid, geo_defs, x, y, z, max_weight, d_influence, +1.0, hess);
}

bool hasSoftZones(const std::vector<OB::VolumeDef>& defs, double max_weight) {
    for (const auto& d : defs)
        if (calculateSoftWeight(d.strictness, max_weight) > 0.0) return true;
    return false;
}

} // namespace poly
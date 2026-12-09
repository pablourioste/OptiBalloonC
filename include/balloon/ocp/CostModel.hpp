#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  CostModel — blended energy/time objective of the balloon OCP
//  (adapted from OptiFlightC/include/mms/ocp/CostModel.hpp: J_fuel → J_energy)
//
//      J = α · J_energy/J_energy_ref + (1−α) · tf/tf_ref
//        + Σ_groups β_g · Σ_terms P_term          (smoothness / magnitude)
//        + J_soft                                 (soft NFZ / GEO / waypoints)
//
//  with, in SCALED variables (same convention as OptiFlightC):
//      J_energy = E_{N−1} − E_0          — LINEAR in the decision vector: the
//                 non-linearity Ė = P(v_z) lives inside DynamicsBlock, whose
//                 exact Hessian CppAD computes; the cost needs no Hessian entry.
//      smooth   = w · Σ (x_{i+1} − x_i)² / dt_nom
//      magn.    = w · Σ (½(x_i + x_{i+1}))² · dt_nom
//
//  value(), gradient(), hessian() and breakdown() are generated from the SAME
//  term list, so adding a penalty is one line and the gradient cannot drift.
// ─────────────────────────────────────────────────────────────────────────────
#include <array>
#include <string>
#include <vector>

#include "balloon/ocp/Blocks.hpp"
#include "balloon/ocp/VarSpace.hpp"
#include "balloon/ocp/TimeGrid.hpp"
#include "balloon/constraints/polyGrid.hpp"
#include "balloon/io/inputData.hpp"

namespace OB::ocp {

// Soft domain terms: coverage (soft GEO), avoidance (soft NFZ) and soft
// intermediate waypoints. Wraps poly:: / waypoint:: evaluators and applies the
// chain rule to scaled variables in one place.
class DomainSoftCost {
public:
    struct Weights { double coverage = 0, avoidance = 0, intermediates = 0; };

    DomainSoftCost(const VarSpace& vs, int N, PositionCols p, int s_base, const OB::InputData& in,
                   const polyGrid* geo, const polyGrid* nfz, Weights w,
                   double D_ref, double d_influence, double wp_scale)
        : vs_(vs), N_(N), p_(p), s_(s_base), in_(in), geo_(geo), nfz_(nfz), w_(w),
          D_ref_(D_ref), d_inf_(d_influence), wp_scale_(wp_scale) {}

    double value(const double* xs) const;
    void   addGradient(const double* xs, std::vector<double>& grad) const;
    // σ·∇²J_soft in scaled variables (lower triangle), two-pass HessWriter
    // protocol (xs == nullptr in the structure pass). Soft zones: 3×3 block per
    // node; soft waypoints (free s): node pairs of every candidate interval
    // plus the (s, node) and (s, s) couplings of the interpolation.
    void   hessian(const double* xs, double sigma, HessWriter& H) const;

private:
    const VarSpace&       vs_;
    int                   N_;
    PositionCols          p_;
    int                   s_;
    const OB::InputData& in_;
    const polyGrid*       geo_;
    const polyGrid*       nfz_;
    Weights               w_;
    double                D_ref_, d_inf_, wp_scale_;
};

class CostModel {
public:
    enum Group { Control = 0, State = 1 };

    struct Term {
        std::string label;
        int    base;
        double weight;
        Group  group;
        bool   magnitude;   // false: smoothness Δx², true: magnitude x̄²
    };

    struct Breakdown {
        double J_time_term = 0, J_energy_term = 0, J_energy_norm = 0, J_soft = 0, J_total = 0;
        std::array<double, 2> group{0.0, 0.0};      // β-weighted P_control, P_state
        std::vector<double>   term;                 // β-weighted, same order as terms()
    };

    // E_col: first column of the accumulated-energy state block (N entries).
    CostModel(int N, int tf_col, int E_col, double alpha, double dt_nominal);

    CostModel& smoothness(std::string label, int base, double w, Group g) { terms_.push_back({std::move(label), base, w, g, false}); return *this; }
    CostModel& magnitude (std::string label, int base, double w, Group g) { terms_.push_back({std::move(label), base, w, g, true});  return *this; }
    void setGroupWeight(Group g, double beta_w) { beta_[g] = beta_w; }
    void setSoftCost(const DomainSoftCost* soft) { soft_ = soft; }
    // Multi-phase time mesh: time = Σ tf_p. Default: one phase on tf_col.
    void setTimeGrid(TimeGrid grid) { grid_ = std::move(grid); }

    // Normalise J_energy and tf at x0 so both equal 1 there.
    void calibrate(const std::vector<double>& x0s, double energy_ref_fallback);
    // Deterministic mission-level normalisation (independent of x0 and N),
    // both references in SCALED units (divide the physical ones by the scales).
    void calibrateFixed(double tf_ref, double energy_ref);
    // Un-weighted penalty sums per group at xs.
    std::array<double, 2> rawGroupPenalties(const std::vector<double>& xs) const;

    double              value(const std::vector<double>& xs) const;
    std::vector<double> gradient(const std::vector<double>& xs) const;
    // σ·∇²J in scaled variables (lower triangle) for the exact Hessian of the
    // Lagrangian. Time and energy terms are LINEAR (no entries); the penalties
    // are quadratic (constant entries); the soft domain cost adds its own.
    void hessian(const double* xs, double sigma, HessWriter& H) const;
    Breakdown           breakdown(const std::vector<double>& xs) const;
    // "label=value;label=value;..." for the β-weighted penalty terms of b.
    std::string         termSummary(const Breakdown& b) const;

    const std::vector<Term>& terms() const { return terms_; }
    double energyRef() const { return J_energy_ref_; }
    double tfRef()     const { return tf_ref_; }
    double alpha()     const { return alpha_; }
    double groupWeight(Group g) const { return beta_[g]; }

private:
    double energy(const std::vector<double>& xs) const;      // E_{N−1} − E_0 (scaled)
    double termValue(const Term& t, const std::vector<double>& xs) const;

    int                   N_, tf_, E_;
    double                alpha_, dt_nom_;
    TimeGrid              grid_;
    double                J_energy_ref_ = 1.0, tf_ref_ = 1.0;
    std::array<double, 2> beta_{0.0, 0.0};
    std::vector<Term>     terms_;
    const DomainSoftCost* soft_ = nullptr;
};

} // namespace OB::ocp

#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Reusable constraint blocks (copied from OptiFlightC/include/mms/ocp/Blocks.hpp)
//
//  Each block is parameterised by COLUMNS of the decision vector (from
//  VarSpace) instead of by a use-case-specific Idx struct.
//
//  OptiBalloonC keeps TrajCol, PositionCols, PinBlock, DynamicsBlock, NfzBlock,
//  GeoBlock and WpPosBlock verbatim. Removed (no meaning for a balloon):
//  HeadingBlock, WpAttBlock, WpSpeedBlock (no attitude / airspeed) and DemBlock
//  (terrain is kilometres below the stratospheric envelope).
//
//  Residuals are always divided by an explicit g_scale; Jacobians use
//  d g / d x_s = (d g / d x_real) · vs.scale(col) / g_scale, written once.
// ─────────────────────────────────────────────────────────────────────────────
#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "balloon/ocp/ConstraintSet.hpp"
#include "balloon/ocp/VarSpace.hpp"
#include "balloon/ocp/TimeGrid.hpp"
#include "balloon/constraints/polyGrid.hpp"
#include "balloon/io/inputData.hpp"

namespace OB::ocp {

// A per-node trajectory channel that is either a decision-variable block
// (base >= 0) or a constant (e.g. z = z_ct in UC5, theta = 0 for UF-05).
struct TrajCol {
    int    base  = -1;
    double value = 0.0;

    static TrajCol var(int b)      { return {b, 0.0}; }
    static TrajCol fixed(double v) { return {-1, v}; }
    bool isVar() const { return base >= 0; }
};

// Real-valued N-vector of a channel (constant channels are broadcast).
std::vector<double> realTraj(const VarSpace& vs, const double* xs, const TrajCol& c, int N);

// ── Boundary conditions ──────────────────────────────────────────────────────
// g = (x_real[col] − target) / g_scale = 0.  Covers initial state, final
// position/attitude and the (optional) final-mass constraint.
class PinBlock : public ConstraintBlock {
public:
    PinBlock(std::string name, const VarSpace& vs) : name_(std::move(name)), vs_(vs) {}
    PinBlock& pin(int col, double target, double g_scale) {
        pins_.push_back({col, target, g_scale});
        return *this;
    }

    std::string name() const override { return name_; }
    int  rows() const override { return static_cast<int>(pins_.size()); }
    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override;
    void eval(const double* xs, std::vector<double>& g) const override;
    void jacobian(const double* xs, int row0, JacWriter& J) const override;

private:
    struct Pin { int col; double target; double g_scale; };
    std::string      name_;
    const VarSpace&  vs_;
    std::vector<Pin> pins_;
};

// ── Trapezoidal collocation defects ─────────────────────────────────────────
// Residual of step k: (z_{k+1} − pred(z_k, z_{k+1}, u_k, u_{k+1}, dt)) / scale(z).
// Jacobian comes from the CppAD tape (DynJacBalloon), whose layout is
// [tf | z_k | u_k | z_{k+1} | u_{k+1}] — identical to the OptiFlightC tapes.
class DynamicsBlock : public ConstraintBlock {
public:
    using Predict = std::function<std::vector<double>(
        const std::vector<double>& zk, const std::vector<double>& zk1,
        const std::vector<double>& uk, const std::vector<double>& uk1, double dt)>;
    // Writes the dense nz × (1 + 2(nz+nu)) row-major Jacobian of step k w.r.t. the
    // scaled vars into `jac` (DynJacBalloon::jacobianInto). The buffer is owned by
    // the block, zeroed once per call and reused for every step (Module 2); the
    // tape writes only its structural entries, the others stay 0.
    // tf_in is the SCALED tf to feed the tape (column 0): the tapes compute
    // dt = tf·tf_ref/(N − 1), so for a phase it is tf_p·TimeGrid::tapeFactor(k).
    using TapeJacobian = std::function<void(const double* xs, int step, double tf_in, double* jac)>;

    // Single phase: dt = tf / (N − 1).
    DynamicsBlock(const VarSpace& vs, int N, int tf_col,
                  std::vector<int> z_cols, std::vector<int> u_cols,
                  Predict predict, TapeJacobian tape_jac)
        : DynamicsBlock(vs, TimeGrid::single(tf_col, N), std::move(z_cols), std::move(u_cols),
                        std::move(predict), std::move(tape_jac)) {}

    // Multi-phase: dt of step k = tf of its phase / steps of the phase.
    DynamicsBlock(const VarSpace& vs, TimeGrid grid,
                  std::vector<int> z_cols, std::vector<int> u_cols,
                  Predict predict, TapeJacobian tape_jac)
        : vs_(vs), N_(grid.N()), grid_(std::move(grid)), zc_(std::move(z_cols)), uc_(std::move(u_cols)),
          predict_(std::move(predict)), tape_(std::move(tape_jac)) {}

    std::string name() const override { return "Dynamics"; }
    int  rows() const override { return (N_ - 1) * static_cast<int>(zc_.size()); }
    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override;
    void eval(const double* xs, std::vector<double>& g) const override;
    void jacobian(const double* xs, int row0, JacWriter& J) const override;
    void hessian(const double* xs, const double* lambda, HessWriter& H) const override;
    // Second derivatives of the defects: n_c × n_c Hessian of Σ_i w_i·r_i
    // (w = multipliers of the step) w.r.t. the tape inputs, written into `hes`
    // (DynJacBalloon::hessianInto; at least the pattern pairs are written), and its
    // lower-triangle pattern in tape indices. Without it the block contributes no Hessian.
    using TapeHessian = std::function<void(const double* xs, int step, double tf_in,
                                           const double* w, double* hes)>;
    void setJacobianPattern(std::vector<std::pair<int, int>> pattern) {
        jpat_ = std::move(pattern);
    }
    void setHessian(TapeHessian h, std::vector<std::pair<int, int>> pattern) {
        hess_ = std::move(h);
        hpat_ = std::move(pattern);
    }

private:
    TapeHessian      hess_;
    std::vector<std::pair<int, int>> jpat_, hpat_;
    int tapeCol(int j, int step) const;

    const VarSpace&  vs_;
    int              N_;
    TimeGrid         grid_;
    std::vector<int> zc_, uc_;
    Predict          predict_;
    TapeJacobian     tape_;
};

// ── Domain constraints ──────────────────────────────────────────────────────
struct PositionCols {
    int     x = -1, y = -1;
    TrajCol z;           // TrajCol::var(idx.z) in OptiBalloonC
};

// Hard no-fly zones  (ε − max_f sd_f) / g_scale ≤ 0  (one row per node per hard NFZ)
class NfzBlock : public ConstraintBlock {
public:
    NfzBlock(const VarSpace& vs, int N, PositionCols p, const polyGrid& grid,
             const std::vector<OB::VolumeDef>& defs, double eps, double g_scale);

    std::string name() const override { return "NFZ"; }
    int  rows() const override { return rows_; }
    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override;
    void eval(const double* xs, std::vector<double>& g) const override;
    void jacobian(const double* xs, int row0, JacWriter& J) const override;

private:
    const VarSpace&                    vs_;
    int                                N_, rows_ = 0;
    PositionCols                       p_;
    const polyGrid&                    grid_;
    const std::vector<OB::VolumeDef>& defs_;
    double                             eps_, gs_;
};

// Hard geofences  (sd_f + ε) / g_scale ≤ 0  (one row per node per face per hard GEO)
class GeoBlock : public ConstraintBlock {
public:
    GeoBlock(const VarSpace& vs, int N, PositionCols p, const polyGrid& grid,
             const std::vector<OB::VolumeDef>& defs, double eps, double g_scale);

    std::string name() const override { return "GEO"; }
    int  rows() const override { return rows_; }
    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override;
    void eval(const double* xs, std::vector<double>& g) const override;
    void jacobian(const double* xs, int row0, JacWriter& J) const override;

private:
    const VarSpace&                    vs_;
    int                                N_, rows_ = 0;
    PositionCols                       p_;
    const polyGrid&                    grid_;
    const std::vector<OB::VolumeDef>& defs_;
    double                             eps_, gs_;
};

// ── Intermediate waypoints (hard, strictness == 1) ──────────────────────────
// Selects the trajectory point with the arc-length selector
// s_i ∈ [0,1] (column s_base + i):  k = s(N−1), k1 = floor(k), λ = k − k1.
class WpPosBlock : public ConstraintBlock {
public:
    WpPosBlock(const VarSpace& vs, int N, const OB::Intermediate& wp,
               PositionCols p, int s_base, double g_scale);

    std::string name() const override { return "WP-pos"; }
    int  rows() const override { return rows_; }
    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override;
    void eval(const double* xs, std::vector<double>& g) const override;
    void jacobian(const double* xs, int row0, JacWriter& J) const override;
    // Node of each s-variable whose s is fixed (multi-phase hard waypoint), −1 if free.
    void setFixedNodes(std::vector<int> nodes) { fixed_ = std::move(nodes); }

private:
    std::vector<int>           fixed_;
    const VarSpace&            vs_;
    int                        N_, rows_ = 0;
    const OB::Intermediate&   wp_;
    PositionCols               p_;
    int                        s_;
    double                     gs_;
};

} // namespace OB::ocp

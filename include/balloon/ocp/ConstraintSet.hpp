#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  ConstraintSet — ordered collection of constraint blocks
//
//  Root cause of most Jacobian bugs found in the UC5/UC7 review: for every
//  constraint family the residual g(x), its bounds and its Jacobian lived in
//  three different places (often three different files), each one repeating
//  the scale factors by hand. A ConstraintBlock owns all three, so:
//    * row bookkeeping (row0 / current_row / dynamics_row_start) disappears —
//      the set assigns each block its first row;
//    * the scale used in eval() and in jacobian() is the same member variable;
//    * Check::jacobian() (finite differences, see checkJacobian below) can
//      validate every block independently and report it by name.
// ─────────────────────────────────────────────────────────────────────────────
#include <functional>
#include <utility>
#include <memory>
#include <string>
#include <vector>

#include "balloon/ocp/VarSpace.hpp"

namespace OB::ocp {

// IPOPT evaluates the Jacobian in two passes: first the sparsity structure
// (values == nullptr, x == nullptr), then the values (row/col == nullptr).
// JacWriter hides that protocol: a block calls add(row, col, value) once per
// non-zero and the writer stores whichever half IPOPT asked for. Values must
// only be COMPUTED when values() is true (x is nullptr in the structure pass).
class JacWriter {
public:
    JacWriter(bool value_mode, int* row, int* col, double* val)
        : value_mode_(value_mode), row_(row), col_(col), val_(val) {}

    bool values() const { return value_mode_; }

    // Counting mode: JacWriter(false, nullptr, nullptr, nullptr) only counts
    // the non-zeros (lets the solver size its arrays exactly instead of
    // allocating an n*m scratch buffer as solver.cpp does today).
    void add(int r, int c, double v = 0.0) {
        if (value_mode_)  val_[k_] = v;
        else if (row_)  { row_[k_] = r; col_[k_] = c; }
        ++k_;
    }

    int count() const { return k_; }

private:
    bool    value_mode_;
    int*    row_;
    int*    col_;
    double* val_;
    int     k_ = 0;
};

// Lower triangle of the Hessian of the Lagrangian, same two-pass protocol:
//   structure pass: HessWriter(&pattern) records every (row, col) in call order;
//   value pass:     HessWriter(&slot, values) accumulates each value into the
//                   unique entry slot[k] of the k-th call.
// Entries are normalised to row ≥ col, duplicates are merged by the owner of
// the slot table (LagrangianHessian), so blocks may emit a pair more than once.
class HessWriter {
public:
    explicit HessWriter(std::vector<std::pair<int, int>>* pattern) : pattern_(pattern) {}
    HessWriter(const std::vector<int>* slot, double* values) : slot_(slot), val_(values) {}

    bool values() const { return val_ != nullptr; }

    void add(int r, int c, double v = 0.0) {
        if (r < c) std::swap(r, c);
        if (val_) val_[(*slot_)[k_]] += v;
        else      pattern_->push_back({r, c});
        ++k_;
    }

private:
    std::vector<std::pair<int, int>>* pattern_ = nullptr;
    const std::vector<int>*           slot_    = nullptr;
    double*                           val_     = nullptr;
    int                               k_       = 0;
};

class ConstraintBlock {
public:
    virtual ~ConstraintBlock() = default;

    virtual std::string name() const = 0;
    virtual int  rows() const = 0;

    // Append rows() lower/upper bounds.
    virtual void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const = 0;

    // Append rows() residuals evaluated at the scaled point xs.
    virtual void eval(const double* xs, std::vector<double>& g) const = 0;

    // Emit the non-zeros of rows [row0, row0 + rows()). The number and order of
    // add() calls MUST NOT depend on xs (IPOPT keeps the structure fixed).
    // xs is nullptr when !J.values().
    virtual void jacobian(const double* xs, int row0, JacWriter& J) const = 0;

    // Σ_i λ_i ∇²g_i over the block rows (λ points to the block's first row),
    // w.r.t. the scaled variables. Same rule as jacobian(): the add() calls must
    // not depend on xs (nullptr in the structure pass, as is λ). The default
    // emits nothing, which is exact for blocks that are linear in the variables.
    virtual void hessian(const double* /*xs*/, const double* /*lambda*/, HessWriter& /*H*/) const {}
};

class ConstraintSet {
public:
    // Constructs a block in place and returns a reference to it.
    template <class Block, class... Args>
    Block& add(Args&&... args) {
        auto p = std::make_unique<Block>(std::forward<Args>(args)...);
        Block& ref = *p;
        blocks_.push_back(std::move(p));
        return ref;
    }

    int rows() const;
    int nonZeros() const;

    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const;
    std::vector<double> eval(const std::vector<double>& xs) const;
    void jacobian(bool value_mode, int* row, int* col, double* values, const double* xs) const;
    // Σ λ_i ∇²g_i of every block (λ: one multiplier per row, nullptr in the structure pass).
    void hessian(const double* xs, const double* lambda, HessWriter& H) const;

    // Adapters with the exact signatures expected by solve_problem().
    std::function<std::vector<double>(const std::vector<double>&)> evalFn() const;
    std::function<void(bool, int*, int*, double*, const double*)> jacobianFn() const;

    // "DEM[12]", "Dynamics[431]" … — usable as label_fn in Check::constraints.
    std::string labelOf(int row) const;

    // Prints the row range of every block (debug aid for row mismatches).
    void printLayout() const;

    // Compares the analytic Jacobian against central finite differences of
    // eval() at xs, block by block. Returns the number of mismatching entries.
    // This is the check that would have caught the waypoint-psi, waypoint-theta
    // and stall-floor Jacobian errors listed in the review.
    int checkJacobian(const std::vector<double>& xs, double h = 1e-6,
                      double rel_tol = 1e-4, bool verbose = false) const;

private:
    std::vector<std::unique_ptr<ConstraintBlock>> blocks_;
};

} // namespace OB::ocp

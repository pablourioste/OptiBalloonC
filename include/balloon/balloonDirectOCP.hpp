#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  BalloonOCP — the balloon trajectory optimal-control problem (direct collocation)
//
//  Parallel to the base optimiser's UC-OP-UF-07 (src/use_cases/usecase7/useCase7direct_UF.cpp).
//  The constructor DECLARES the problem with the OB::ocp layer — variables and
//  scales (VarSpace), bounds, initial guess, cost (CostModel), constraint blocks
//  (ConstraintSet) and exact Hessian (LagrangianHessian) — and solve() hands it
//  to IPOPT. The object is kept alive after solving so tests and tools can
//  re-evaluate anything (checkJacobian, LagrangianHessian::check, breakdown, …).
//
//  Decision vector (scaled by VarSpace, IPOPT sees x_s = x_real / scale):
//      [ tf | tf_2…tf_P | v_z(N) | x(N) | y(N) | z(N) | E(N) | s(nwp) ]
//
//  The class holds references between its members (blocks → VarSpace, soft cost
//  → InputData…): it is neither copyable nor movable.
// ─────────────────────────────────────────────────────────────────────────────
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "balloon/constraints/polyGrid.hpp"
#include "balloon/io/inputData.hpp"
#include "balloon/io/outputWriter.hpp"
#include "balloon/io/settings.hpp"
#include "balloon/models/balloonModel.hpp"
#include "balloon/models/dynJacBalloon.hpp"
#include "balloon/models/initialGuess.hpp"
#include "balloon/ocp/ConstraintSet.hpp"
#include "balloon/ocp/CostModel.hpp"
#include "balloon/ocp/Hessian.hpp"
#include "balloon/ocp/TimeGrid.hpp"
#include "balloon/ocp/VarSpace.hpp"
#include "balloon/solver.hpp"

namespace OB {

struct OcpOptions {
    int  N_override = 0;                           // > 0 replaces input N / settings default
    std::optional<std::string> hessian_override;   // "exact" | "limited-memory"
    bool verbose = true;
};

class BalloonOCP {
public:
    BalloonOCP(const BalloonModel& balloon, const InputData& in, const Settings& settings,
               const OcpOptions& opt = {});
    BalloonOCP(const BalloonOCP&) = delete;
    BalloonOCP& operator=(const BalloonOCP&) = delete;

    // Column layout of the decision vector (first column of each block).
    struct Idx { int tf = -1, tfx = -1, vz = -1, x = -1, y = -1, z = -1, E = -1, s = -1; };

    // ── Problem data (all vectors in SCALED units, as IPOPT sees them) ──────
    const ocp::VarSpace&      vs()    const { return vs_; }
    const ocp::ConstraintSet& cs()    const { return cs_; }
    const ocp::CostModel&     cost()  const { return *cost_; }
    const ocp::TimeGrid&      grid()  const { return grid_; }
    const ocp::LagrangianHessian& lagrangian() const { return *lag_; }
    const Idx&                idx()   const { return idx_; }
    int N() const { return N_; }
    const std::vector<double>& x0() const { return x0_; }
    const std::vector<double>& lb() const { return lb_; }
    const std::vector<double>& ub() const { return ub_; }
    const std::vector<double>& gl() const { return gl_; }
    const std::vector<double>& gu() const { return gu_; }
    const InitialGuess&        guess() const { return guess_; }
    bool exactHessian() const { return exact_hessian_; }

    // Runs IPOPT from x0(). Returns the scaled solution (x0 on hard failure).
    std::vector<double> solve(SolverOutcome& out);

    // Physical node table and run summary of a scaled point (solution or x0).
    std::vector<TrajectoryNode> trajectory(const std::vector<double>& xs) const;
    RunSummary summarize(const std::vector<double>& xs, const SolverOutcome& out) const;

private:
    const BalloonModel& b_;
    const InputData&    in_;
    const Settings&     set_;
    bool                verbose_;
    bool                exact_hessian_ = true;

    int  N_ = 0;
    Idx  idx_;
    ocp::VarSpace  vs_;
    ocp::TimeGrid  grid_;
    InitialGuess   guess_;
    std::vector<double> x0_, lb_, ub_, gl_, gu_;
    double L_ref_ = 1.0;

    std::optional<polyGrid>                 nfz_grid_, geo_grid_;
    DynJacBalloon                           dyn_jac_;
    ocp::ConstraintSet                      cs_;
    std::optional<ocp::CostModel>           cost_;
    std::optional<ocp::DomainSoftCost>      soft_;
    std::optional<ocp::LagrangianHessian>   lag_;
};

// One complete run (what main() does): build, optional checks, solve, summarize.
struct BalloonRun {
    SolverOutcome               outcome;
    RunSummary                  summary;
    std::vector<TrajectoryNode> nodes;
};
BalloonRun balloonDirectOCP(const BalloonModel& balloon, const InputData& in, const Settings& settings,
                            const OcpOptions& opt = {});

} // namespace OB

#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  TimeGrid — piecewise-uniform time mesh (multi-phase collocation)
//
//  The N nodes are split into phases at fixed nodes (the hard intermediate
//  waypoints). Phase p spans nodes [node0[p], node0[p+1]] and has its own
//  duration tf_p (a decision variable, column cols[p]), so
//
//      dt_k = tf_p / steps(p)      for every step k of phase p.
//
//  dt is constant inside a phase and free between phases; the waypoint times
//  stay free through the tf_p. With one phase (no hard waypoints) this is the
//  former single-tf mesh, dt = tf / (N − 1).
//
//  All phase durations share the scale of tf, so scaled quantities can be
//  summed directly (total time = Σ tf_p).
// ─────────────────────────────────────────────────────────────────────────────
#include <stdexcept>
#include <vector>

namespace OB::ocp {

class TimeGrid {
public:
    TimeGrid() = default;

    // cols: tf column of each phase; node0: first node of each phase plus N − 1.
    TimeGrid(int N, std::vector<int> cols, std::vector<int> node0)
        : N_(N), cols_(std::move(cols)), node0_(std::move(node0)) {
        if (cols_.empty() || node0_.size() != cols_.size() + 1 ||
            node0_.front() != 0 || node0_.back() != N_ - 1)
            throw std::invalid_argument("TimeGrid: inconsistent phases");
        step_phase_.resize(N_ - 1);
        for (int p = 0; p < phases(); ++p) {
            if (steps(p) < 1) throw std::invalid_argument("TimeGrid: empty phase");
            for (int k = node0_[p]; k < node0_[p + 1]; ++k) step_phase_[k] = p;
        }
    }
    static TimeGrid single(int tf_col, int N) { return TimeGrid(N, {tf_col}, {0, N - 1}); }

    int N() const { return N_; }
    int phases() const { return static_cast<int>(cols_.size()); }
    int col(int phase) const { return cols_[phase]; }
    int firstNode(int phase) const { return node0_[phase]; }
    int steps(int phase) const { return node0_[phase + 1] - node0_[phase]; }
    int phaseOfStep(int k) const { return step_phase_[k]; }
    int colOfStep(int k) const { return cols_[step_phase_[k]]; }

    // dt of step k in the units of x (scaled or real: the scale is common).
    double dt(const double* x, int k) const {
        const int p = step_phase_[k];
        return x[cols_[p]] / steps(p);
    }
    double total(const double* x) const {
        double T = 0.0;
        for (int c : cols_) T += x[c];
        return T;
    }
    // A tape built for a single tf with N nodes computes dt = tf/(N − 1); feeding
    // it tf_p·tapeFactor(k) gives the phase dt, and d/dtf_p = d/dtf_in · tapeFactor.
    double tapeFactor(int k) const { return static_cast<double>(N_ - 1) / steps(step_phase_[k]); }

    // Node times from REAL phase durations (x in real units).
    std::vector<double> nodeTimes(const double* x_real) const {
        std::vector<double> t(N_, 0.0);
        for (int k = 0; k < N_ - 1; ++k) t[k + 1] = t[k] + dt(x_real, k);
        return t;
    }

private:
    int              N_ = 0;
    std::vector<int> cols_, node0_, step_phase_;
};

} // namespace OB::ocp

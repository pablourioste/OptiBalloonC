#pragma once
// ============================================================================
// runLog.hpp — run-time console organisation + timing + solver profiling
//
//   1. Verbosity   OB::runlog::verbose()   default TRUE  (library / tests keep
//                  their full output); src/main.cpp switches to compact unless
//                  `--verbose` or MMS_VERBOSE=1 is given.
//   2. Stage timer OB::runlog::StageScope  RAII wall-clock per pipeline block
//                  (HybridAstar, ID, UF, FC) → printTimingSummary() at the end.
//   3. Profiling   MMS_SOLVER_PROFILE=1     per-IPOPT-callback and per-block
//                  timings (Module 0 of EXTENSIONS/9.solver_performance.md).
//                  When unset, nothing is measured and nothing is printed.
//
// Header-only (C++17 inline functions / statics); no state leaks between TUs.
// ============================================================================
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace OB::runlog {

// ── 1. Verbosity ────────────────────────────────────────────────────────────
inline bool& verboseFlag() { static bool v = true; return v; }
inline bool  verbose()     { return verboseFlag(); }
inline void  setVerbose(bool v) { verboseFlag() = v; }

inline bool envFlag(const char* name) {
    const char* e = std::getenv(name);
    return e && std::string(e) == "1";
}

// While alive (compact mode only) captures std::cout; on destruction prints the
// "Summary:" / "Components wrong" lines of the Check:: helpers on ONE line.
// In verbose mode it is a no-op, so the full check output is unchanged.
class CheckCapture {
public:
    explicit CheckCapture(std::string tag = "checks") : tag_(std::move(tag)), active_(!verbose()) {
        if (active_) old_ = std::cout.rdbuf(buf_.rdbuf());
    }
    ~CheckCapture() {
        if (!active_) return;
        std::cout.rdbuf(old_);
        std::istringstream in(buf_.str());
        std::string line, joined;
        while (std::getline(in, line)) {
            if (line.find("Summary:") == std::string::npos &&
                line.find("Components wrong") == std::string::npos) continue;
            const auto b = line.find_first_not_of(' ');
            if (b == std::string::npos) continue;
            line = line.substr(b);
            if (line.rfind("Summary: ", 0) == 0) line = line.substr(9);
            if (!joined.empty()) joined += "  |  ";
            joined += line;
        }
        if (!joined.empty()) std::cout << "  [" << tag_ << "] " << joined << "\n";
    }
    CheckCapture(const CheckCapture&) = delete;
    CheckCapture& operator=(const CheckCapture&) = delete;
private:
    std::string tag_;
    bool active_;
    std::ostringstream buf_;
    std::streambuf* old_ = nullptr;
};

// ── 2. Pipeline stage timing ────────────────────────────────────────────────
struct StageTime { std::string name; double seconds; double solver_s = 0.0; int iters = 0; int solves = 0; };

inline std::vector<StageTime>& stages() { static std::vector<StageTime> s; return s; }
inline StageTime& stageRef(const std::string& name) {
    for (auto& s : stages()) if (s.name == name) return s;
    stages().push_back({name, 0.0});
    return stages().back();
}
inline void addStage(const std::string& name, double seconds) { stageRef(name).seconds += seconds; }
// Name of the StageScope currently running (empty if none); IPOPT solves attach to it.
inline std::string& currentStage() { static std::string s; return s; }
inline void noteSolve(double solver_s, int iters) {
    if (currentStage().empty()) return;
    auto& s = stageRef(currentStage());
    s.solver_s += solver_s; s.iters += iters; ++s.solves;
}
inline void clearStages() { stages().clear(); }

class StageScope {
public:
    explicit StageScope(std::string name)
        : name_(std::move(name)), prev_(currentStage()), t0_(std::chrono::steady_clock::now()) {
        currentStage() = name_;
    }
    ~StageScope() {
        currentStage() = prev_;
        addStage(name_, std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - t0_).count());
    }
    StageScope(const StageScope&) = delete;
    StageScope& operator=(const StageScope&) = delete;
private:
    std::string name_, prev_;
    std::chrono::steady_clock::time_point t0_;
};

inline void printTimingSummary(double total_s) {
    double accounted = 0.0;
    for (const auto& s : stages()) accounted += s.seconds;
    const double other = total_s - accounted;
    std::ostringstream o;
    o << "\n====================================================\n"
      << "                  TIMING PER BLOCK\n"
      << "====================================================\n"
      << std::fixed << std::setprecision(3);
    for (const auto& s : stages()) {
        o << "  " << std::left << std::setw(26) << s.name << std::right
          << std::setw(10) << s.seconds << " s  "
          << std::setw(5) << std::setprecision(1) << (total_s > 0 ? 100.0 * s.seconds / total_s : 0.0)
          << " %\n" << std::setprecision(3);
        if (s.solves > 0)
            o << "      of which IPOPT" << std::setw(10) << s.solver_s << " s  ("
              << s.iters << " iterations, " << std::setprecision(1)
              << (s.iters > 0 ? 1000.0 * s.solver_s / s.iters : 0.0) << " ms/iter)\n"
              << std::setprecision(3);
    }
    o << "  " << std::left << std::setw(26) << "Other (I/O, checks, export)" << std::right
      << std::setw(10) << (other > 0 ? other : 0.0) << " s  "
      << std::setw(5) << std::setprecision(1) << (total_s > 0 && other > 0 ? 100.0 * other / total_s : 0.0)
      << " %\n" << std::setprecision(3)
      << "  ----------------------------------------------\n"
      << "  " << std::left << std::setw(26) << "Total" << std::right
      << std::setw(10) << total_s << " s\n"
      << "====================================================\n";
    std::cout << o.str();
}

// ── 3. Solver profiling (Module 0) ──────────────────────────────────────────
inline bool profileEnabled() { static const bool e = envFlag("MMS_SOLVER_PROFILE"); return e; }

using Clock = std::chrono::steady_clock;
inline double msSince(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// Per-IPOPT-callback accumulator (one per solve).
struct CallbackProf {
    enum Id { F, GRAD, G, JAC, HESS, COUNT };
    double ms[COUNT]    = {0, 0, 0, 0, 0};
    long   calls[COUNT] = {0, 0, 0, 0, 0};
    double evalTotalMs() const { double t = 0; for (double m : ms) t += m; return t; }
};

// RAII: measures only when profiling is on, otherwise zero overhead.
class CallbackScope {
public:
    CallbackScope(CallbackProf* p, CallbackProf::Id id)
        : p_(profileEnabled() ? p : nullptr), id_(id) { if (p_) t0_ = Clock::now(); }
    ~CallbackScope() { if (p_) { p_->ms[id_] += msSince(t0_); ++p_->calls[id_]; } }
    CallbackScope(const CallbackScope&) = delete;
    CallbackScope& operator=(const CallbackScope&) = delete;
private:
    CallbackProf* p_;
    CallbackProf::Id id_;
    Clock::time_point t0_{};
};

// Per-ConstraintBlock accumulator (global, reset by solve_problem each solve).
struct BlockProf {
    std::string name;
    double ms[3]    = {0, 0, 0};   // 0 = eval, 1 = jacobian, 2 = hessian
    long   calls[3] = {0, 0, 0};
};
inline std::vector<BlockProf>& blockProf() { static std::vector<BlockProf> v; return v; }
inline void resetBlockProf() { blockProf().clear(); }

class BlockScope {
public:
    BlockScope(int kind, const std::string& name)
        : on_(profileEnabled() && !name.empty()), kind_(kind) {
        if (on_) { name_ = name; t0_ = Clock::now(); }
    }
    ~BlockScope() {
        if (!on_) return;
        const double ms = msSince(t0_);
        for (auto& b : blockProf())
            if (b.name == name_) { b.ms[kind_] += ms; ++b.calls[kind_]; return; }
        BlockProf nb; nb.name = name_; nb.ms[kind_] = ms; nb.calls[kind_] = 1;
        blockProf().push_back(nb);
    }
    BlockScope(const BlockScope&) = delete;
    BlockScope& operator=(const BlockScope&) = delete;
private:
    bool on_;
    int  kind_;
    std::string name_;
    Clock::time_point t0_{};
};

} // namespace OB::runlog

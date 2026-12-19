#pragma once
 
#include <vector>
#include "balloon/io/inputData.hpp"  // OB::Intermediate
 
// ─────────────────────────────────────────────────────────────────────────────
//  Waypoint namespace — intermediate waypoint constraints
//
//  For each waypoint i, a continuous selector variable s_wp[i] in [0,1]
//  selects the optimal point along the trajectory via linear interpolation:
//
//    k_float = s_wp[i] * (N-1)
//    k1 = floor(k_float),  k2 = k1 + 1
//    lambda = k_float - k1
//    x_interp = (1-lambda)*x[k1] + lambda*x[k2]
//
//  Equality constraints (g = 0):
//    (x_interp - wp_x) / scale_pos = 0
//    (y_interp - wp_y) / scale_pos = 0
//    (z_interp - wp_z) / scale_pos = 0
//    (z row only when the waypoint gives an altitude)
//
//  Number of constraints: nwp * 2 or nwp * 3 (OptiBalloonC: position only,
//  the attitude/speed rows of the base optimiser were removed).
//
//  The s_wp variables must be appended to the NLP decision vector BEFORE
//  calling the solver. Use addSVarsToX0, addSVarsBounds accordingly.
// ─────────────────────────────────────────────────────────────────────────────
 
namespace waypoint {

    inline double calculateSoftWeight(double strictness, double max_weight) {
        if (strictness <= 0.0) return 0.0;
        if (strictness >= 1.0) return 0.0;
        return (strictness / 0.99) * max_weight;
    }
 
    // ── Decision-variable helpers ────────────────────────────────────────────
    // Number of s_wp variables (= number of intermediate waypoints)
    int numSVars(const OB::Intermediate& wp);
 
    // Append initial guess for s_wp to x0 (uniformly spaced in [0,1])
    void addSVarsToX0(const OB::Intermediate& wp,
                      std::vector<double>& x0);
 
    // Append bounds for s_wp: lb=0, ub=1 for each
    void addSVarsBounds(const OB::Intermediate& wp,
                        std::vector<double>& lb,
                        std::vector<double>& ub);
 
    // Append scale = 1.0 for each s_wp (already in [0,1])
    void addSVarsScale(const OB::Intermediate& wp,
                       std::vector<double>& scale);
 
    // ── Constraint evaluation ────────────────────────────────────────────────
 
    // Append position constraints (x, y, z) for all waypoints
    // s_wp_begin: pointer to the first s_wp variable in the unscaled x vector
    void addConstraintsPos(const OB::Intermediate& wp,
                           const std::vector<double>& x_ned,   // trajectory x  [N]
                           const std::vector<double>& y_ned,   // trajectory y  [N]
                           const std::vector<double>& z_ned,   // trajectory z  [N]
                           const double* s_wp,                 // s variables   [nwp]
                           int N,
                           double scale_pos,
                           std::vector<double>& g);
 
    // ── Bound helpers ────────────────────────────────────────────────────────
 
    // Equality bounds (g_l = g_u = 0) for position constraints
    void addBoundsPos(const OB::Intermediate& wp,
                      std::vector<double>& g_l,
                      std::vector<double>& g_u);
 
    double evalCostIntermediates(const OB::Intermediate& wp,
                             const std::vector<double>& x_ned,
                             const std::vector<double>& y_ned,
                             const std::vector<double>& z_ned,
                             const double* s_wp,
                             int N,
                             double scale_pos,
                             double max_weight);

    void evalGradIntermediates(const OB::Intermediate& wp,
                           const std::vector<double>& x_ned,
                           const std::vector<double>& y_ned,
                           const std::vector<double>& z_ned,
                           const double* s_wp,
                           int N,
                           double scale_pos,
                           double max_weight,
                           std::vector<double>& grad_x,
                           std::vector<double>& grad_y,
                           std::vector<double>& grad_z,
                           double* grad_s);
 
}
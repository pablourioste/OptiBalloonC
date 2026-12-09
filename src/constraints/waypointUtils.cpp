// Copied from OptiFlightC/src/models/constraints/waypointUtils.cpp (namespace MMS → OB).
// OptiBalloonC keeps only the POSITION rows: a balloon has no attitude or airspeed
// to pin at a waypoint, so addConstraintsAtt/Speed and their bounds were removed.
#include "balloon/constraints/waypointUtils.hpp"
#include <cmath>
#include <algorithm>
 
namespace waypoint {

// ─────────────────────────────────────────────────────────────────────────────
//  Internal helper: interpolate a trajectory variable at s in [0,1]
// ─────────────────────────────────────────────────────────────────────────────

 
 
static double interp(const std::vector<double>& traj, double s, int N) {
    double k_float = s * (N - 1);
    int k1 = static_cast<int>(std::floor(k_float));
    k1 = std::max(0, std::min(N - 2, k1));
    int k2 = k1 + 1;
    double lambda = k_float - k1;
    return (1.0 - lambda) * traj[k1] + lambda * traj[k2];
}
 
// ─────────────────────────────────────────────────────────────────────────────
//  Decision-variable helpers
// ─────────────────────────────────────────────────────────────────────────────
 
int numSVars(const OB::Intermediate& wp) {
    return static_cast<int>(wp.coords_ned.size());
}
 
void addSVarsToX0(const OB::Intermediate& wp, std::vector<double>& x0) {
    int nwp = numSVars(wp);
    for (int i = 0; i < nwp; ++i) {
        double s_guess;
        if (i < (int)wp.s_warmstart.size()) {
            // Use arc-length fraction computed by warmstartInverseDynamics.
            s_guess = std::clamp(wp.s_warmstart[i], 0.0, 1.0);
        } else {
            // Fallback: uniform spacing (no warmstart available).
            s_guess = static_cast<double>(i + 1) / static_cast<double>(nwp + 1);
        }
        x0.push_back(s_guess);
    }
}
 
void addSVarsBounds(const OB::Intermediate& wp,
                    std::vector<double>& lb,
                    std::vector<double>& ub) {
    int nwp = numSVars(wp);
    for (int i = 0; i < nwp; ++i) {
        lb.push_back(0.0);
        ub.push_back(1.0);
    }
}
 
void addSVarsScale(const OB::Intermediate& wp,
                   std::vector<double>& scale) {
    int nwp = numSVars(wp);
    for (int i = 0; i < nwp; ++i)
        scale.push_back(1.0); // already in [0,1]
}
 
// ─────────────────────────────────────────────────────────────────────────────
//  Position constraints & bounds (Simetría Total)
// ─────────────────────────────────────────────────────────────────────────────
 
void addConstraintsPos(const OB::Intermediate& wp,
                       const std::vector<double>& x_ned,
                       const std::vector<double>& y_ned,
                       const std::vector<double>& z_ned,
                       const double* s_wp,
                       int N,
                       double scale_pos,
                       std::vector<double>& g) {
 
    int nwp = numSVars(wp);
    for (int i = 0; i < nwp; ++i) {
        if (wp.strictness[i] != 1.0) continue;

        double s = s_wp[i];
        double x_interp = interp(x_ned, s, N);
        double y_interp = interp(y_ned, s, N);
        
        const auto& coord = wp.coords_ned[i];
        g.push_back((x_interp - coord.x) / scale_pos);
        g.push_back((y_interp - coord.y) / scale_pos);

        if (coord.z.has_value()) {
            double z_interp = interp(z_ned, s, N);
            g.push_back((z_interp - coord.z.value()) / scale_pos);
        }
    }
}

void addBoundsPos(const OB::Intermediate& wp,
                  std::vector<double>& g_l,
                  std::vector<double>& g_u) {
    
    int nwp = numSVars(wp);
    for (int i = 0; i < nwp; ++i) {
        if (wp.strictness[i] != 1.0) continue;

        const auto& coord = wp.coords_ned[i];
        g_l.push_back(0.0); g_u.push_back(0.0); // x
        g_l.push_back(0.0); g_u.push_back(0.0); // y
        if (coord.z.has_value()) {
            g_l.push_back(0.0); g_u.push_back(0.0); // z
        }
    }
}
 
double evalCostIntermediates(const OB::Intermediate& wp,
                             const std::vector<double>& x_ned,
                             const std::vector<double>& y_ned,
                             const std::vector<double>& z_ned,
                             const double* s_wp,
                             int N,
                             double scale_pos,
                             double max_weight) {
    double total_cost = 0.0;
    int nwp = numSVars(wp);

    for (int i = 0; i < nwp; ++i) {
        // CORRECCIÓN: Si es una restricción dura, no genera coste blando.
        if (wp.strictness[i] == 1.0) continue;
        
        double weight = calculateSoftWeight(wp.strictness[i], max_weight);
        if (weight <= 0.0) continue;

        double s = s_wp[i];
        double x_interp = interp(x_ned, s, N);
        double y_interp = interp(y_ned, s, N);
        
        const auto& coord = wp.coords_ned[i];

        double ex = (x_interp - coord.x) / scale_pos;
        double ey = (y_interp - coord.y) / scale_pos;
        
        double wp_cost = (ex * ex) + (ey * ey);

        if (coord.z.has_value()) {
            double z_interp = interp(z_ned, s, N);
            double ez = (z_interp - coord.z.value()) / scale_pos;
            wp_cost += (ez * ez);
        }

        total_cost += weight * wp_cost;
    }

    return total_cost;
}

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
                           double* grad_s) {
    
    int nwp = numSVars(wp);

    for (int i = 0; i < nwp; ++i) {
        double strc = wp.strictness[i];
        if (strc <= 0.0 || strc >= 1.0) continue;

        double weight = calculateSoftWeight(strc, max_weight);
        double s = s_wp[i];
        
        // Parámetros de interpolación lineal
        double k_float = s * (N - 1);
        int k1 = static_cast<int>(std::floor(k_float));
        k1 = std::max(0, std::min(N - 2, k1));
        int k2 = k1 + 1;
        double lambda = k_float - k1;

        double x1 = x_ned[k1], x2 = x_ned[k2];
        double y1 = y_ned[k1], y2 = y_ned[k2];

        double x_interp = (1.0 - lambda) * x1 + lambda * x2;
        double y_interp = (1.0 - lambda) * y1 + lambda * y2;

        const auto& coord = wp.coords_ned[i];

        double ex = (x_interp - coord.x) / scale_pos;
        double ey = (y_interp - coord.y) / scale_pos;

        double dC_dx_interp = weight * 2.0 * ex / scale_pos;
        double dC_dy_interp = weight * 2.0 * ey / scale_pos;

        // 1) Acumulación dimensional pura en los nodos de la trayectoria
        grad_x[k1] += dC_dx_interp * (1.0 - lambda);
        grad_x[k2] += dC_dx_interp * lambda;

        grad_y[k1] += dC_dy_interp * (1.0 - lambda);
        grad_y[k2] += dC_dy_interp * lambda;

        // 2) Gradiente con respecto a la variable s_i (Adimensionalizado con scale_pos)
        double dx_interp_ds = ((x2 - x1)) * (N - 1);
        double dy_interp_ds = ((y2 - y1) ) * (N - 1);
        double dC_ds = (dC_dx_interp * dx_interp_ds) + (dC_dy_interp * dy_interp_ds);

        // Componente Z (si aplica)
        if (coord.z.has_value()) {
            double z1 = z_ned[k1], z2 = z_ned[k2];
            double z_interp = (1.0 - lambda) * z1 + lambda * z2;
            double ez = (z_interp - coord.z.value()) / scale_pos;

            double dC_dz_interp = weight * 2.0 * ez / scale_pos;

            grad_z[k1] += dC_dz_interp * (1.0 - lambda);
            grad_z[k2] += dC_dz_interp * lambda;

            // Adimensionalizado también aquí para Z
            double dz_interp_ds = ((z2 - z1)) * (N - 1);
            dC_ds += dC_dz_interp * dz_interp_ds;
        }

        // 3) Guardamos el gradiente definitivo de la variable s_i
        grad_s[i] += dC_ds;
    }
}
 
}
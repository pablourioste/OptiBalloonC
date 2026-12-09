// DomainSoftCost: copied verbatim from OptiFlightC/src/ocp/CostModel.cpp.
// CostModel: J_fuel (bilinear T·V) replaced by the linear J_energy = E_{N−1} − E_0.
#include "balloon/ocp/CostModel.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

#include "balloon/constraints/polyUtils.hpp"
#include "balloon/constraints/waypointUtils.hpp"

namespace OB::ocp {

// ── DomainSoftCost ───────────────────────────────────────────────────────────
double DomainSoftCost::value(const double* xs) const {
    const auto x = vs_.realBlock(xs, p_.x, N_);
    const auto y = vs_.realBlock(xs, p_.y, N_);
    const auto z = realTraj(vs_, xs, p_.z, N_);

    double J = 0.0;
    if (geo_) J += poly::evalCostCoverage (*geo_, in_.GEO,  x, y, z, w_.coverage,  D_ref_, d_inf_);
    if (nfz_) J += poly::evalCostAvoidance(*nfz_, in_.NFZs, x, y, z, w_.avoidance, D_ref_, d_inf_);

    const int nwp = waypoint::numSVars(in_.intermediate);
    if (nwp > 0) {
        const auto s = vs_.realBlock(xs, s_, nwp);
        J += waypoint::evalCostIntermediates(in_.intermediate, x, y, z, s.data(), N_,
                                             wp_scale_, w_.intermediates);
    }
    return J;
}

void DomainSoftCost::addGradient(const double* xs, std::vector<double>& grad) const {
    const auto x = vs_.realBlock(xs, p_.x, N_);
    const auto y = vs_.realBlock(xs, p_.y, N_);
    const auto z = realTraj(vs_, xs, p_.z, N_);

    // Gradients w.r.t. REAL positions (metres) …
    std::vector<double> gx(N_, 0.0), gy(N_, 0.0), gz(N_, 0.0);
    if (geo_) poly::evalGradCoverage (*geo_, in_.GEO,  x, y, z, w_.coverage,  d_inf_, gx, gy, gz);
    if (nfz_) poly::evalGradAvoidance(*nfz_, in_.NFZs, x, y, z, w_.avoidance, d_inf_, gx, gy, gz);

    const int nwp = waypoint::numSVars(in_.intermediate);
    std::vector<double> gs(nwp, 0.0);
    if (nwp > 0) {
        const auto s = vs_.realBlock(xs, s_, nwp);
        waypoint::evalGradIntermediates(in_.intermediate, x, y, z, s.data(), N_, wp_scale_,
                                        w_.intermediates, gx, gy, gz, gs.data());
    }

    // … chained to SCALED variables: ∂J/∂x_s = ∂J/∂x_real · scale.
    for (int i = 0; i < N_; ++i) {
        grad[p_.x + i] += gx[i] * vs_.scale(p_.x + i);
        grad[p_.y + i] += gy[i] * vs_.scale(p_.y + i);
        if (p_.z.isVar()) grad[p_.z.base + i] += gz[i] * vs_.scale(p_.z.base + i);
    }
    for (int i = 0; i < nwp; ++i) grad[s_ + i] += gs[i] * vs_.scale(s_ + i);
}

void DomainSoftCost::hessian(const double* xs, double sigma, HessWriter& H) const {
    const bool val = H.values();
    const bool zvar = p_.z.isVar();

    // ── Soft NFZ / GEO: per node, 2·factor·n nᵀ on (x_i, y_i, z_i) ─────────────
    const bool soft_geo = geo_ && poly::hasSoftZones(in_.GEO,  w_.coverage);
    const bool soft_nfz = nfz_ && poly::hasSoftZones(in_.NFZs, w_.avoidance);
    if (soft_geo || soft_nfz) {
        std::vector<std::array<double, 6>> hn(N_, std::array<double, 6>{});
        if (val) {
            const auto x = vs_.realBlock(xs, p_.x, N_);
            const auto y = vs_.realBlock(xs, p_.y, N_);
            const auto z = realTraj(vs_, xs, p_.z, N_);
            if (soft_geo) poly::evalHessCoverage (*geo_, in_.GEO,  x, y, z, w_.coverage,  d_inf_, hn);
            if (soft_nfz) poly::evalHessAvoidance(*nfz_, in_.NFZs, x, y, z, w_.avoidance, d_inf_, hn);
        }
        for (int i = 0; i < N_; ++i) {
            const int cx = p_.x + i, cy = p_.y + i;
            const double sx = vs_.scale(cx), sy = vs_.scale(cy);
            const auto& h = hn[i];
            H.add(cx, cx, sigma * h[0] * sx * sx);
            H.add(cy, cx, sigma * h[1] * sy * sx);
            H.add(cy, cy, sigma * h[2] * sy * sy);
            if (zvar) {
                const int cz = p_.z.base + i;
                const double sz = vs_.scale(cz);
                H.add(cz, cx, sigma * h[3] * sz * sx);
                H.add(cz, cy, sigma * h[4] * sz * sy);
                H.add(cz, cz, sigma * h[5] * sz * sz);
            }
        }
    }

    // ── Soft waypoints: C = w·Σ_c ((p_c(s) − ref_c)/L)²,
    //    p_c(s) = (1−λ)·a + λ·b,  a = p_c[k1], b = p_c[k2],  λ = s(N−1) − k1.
    //    ∂²C/∂u∂v = 2w/L² · (∂p/∂u·∂p/∂v + (p − ref)·∂²p/∂u∂v),
    //    ∂p/∂a = 1−λ, ∂p/∂b = λ, ∂p/∂s = (b−a)(N−1), ∂²p/∂s∂a = −(N−1), ∂²p/∂s∂b = N−1.
    //    k1 depends on s, so the structure covers every interval of the trajectory.
    const auto& wp = in_.intermediate;
    const int nwp = waypoint::numSVars(wp);
    const double K = N_ - 1.0;
    for (int i = 0; i < nwp; ++i) {
        const double weight = waypoint::calculateSoftWeight(wp.strictness[i], w_.intermediates);
        if (weight <= 0.0) continue;
        const int cs = s_ + i;
        const double ss = vs_.scale(cs);
        const double c = val ? sigma * 2.0 * weight / (wp_scale_ * wp_scale_) : 0.0;

        int k1 = 0, k2 = 1;
        double lam = 0.0;
        if (val) {
            const double kf = vs_.real(xs, cs) * K;
            k1 = std::max(0, std::min(N_ - 2, static_cast<int>(std::floor(kf))));
            k2 = k1 + 1;
            lam = kf - k1;
        }

        const auto& coord = wp.coords_ned[i];
        std::vector<std::pair<int, double>> comps = {{p_.x, coord.x}, {p_.y, coord.y}};
        if (coord.z.has_value() && zvar) comps.push_back({p_.z.base, coord.z.value()});

        double h_ss = 0.0;
        for (const auto& [base, ref] : comps) {
            double da = 0.0, db = 0.0, e = 0.0, dps = 0.0;
            if (val) {
                const double a = vs_.real(xs, base + k1), b = vs_.real(xs, base + k2);
                e   = (1.0 - lam) * a + lam * b - ref;
                dps = (b - a) * K;
                da  = 1.0 - lam;
                db  = lam;
                h_ss += c * dps * dps;
            }
            for (int j = 0; j < N_; ++j) {
                const int cj = base + j;
                const double sj = vs_.scale(cj);
                double v_jj = 0.0, v_sj = 0.0, v_next = 0.0;
                if (val) {
                    const double dj = j == k1 ? da : (j == k2 ? db : 0.0);
                    const double d2 = j == k1 ? -K : (j == k2 ? K : 0.0);
                    v_jj = c * dj * dj * sj * sj;
                    v_sj = c * (dps * dj + e * d2) * ss * sj;
                    if (j == k1) v_next = c * da * db * vs_.scale(base + k2) * sj;
                }
                H.add(cj, cj, v_jj);
                if (j + 1 < N_) H.add(cj + 1, cj, v_next);
                H.add(cs, cj, v_sj);
            }
        }
        H.add(cs, cs, h_ss * ss * ss);
    }
}

// ── CostModel ────────────────────────────────────────────────────────────────
CostModel::CostModel(int N, int tf_col, int E_col, double alpha, double dt_nominal)
    : N_(N), tf_(tf_col), E_(E_col), alpha_(alpha), dt_nom_(dt_nominal),
      grid_(TimeGrid::single(tf_col, N)) {}

double CostModel::energy(const std::vector<double>& xs) const {
    return xs[E_ + N_ - 1] - xs[E_];
}

double CostModel::termValue(const Term& t, const std::vector<double>& xs) const {
    double P = 0.0;
    for (int i = 0; i < N_ - 1; ++i) {
        const double a = xs[t.base + i], b = xs[t.base + i + 1];
        if (t.magnitude) { const double avg = 0.5 * (a + b); P += t.weight * avg * avg * dt_nom_; }
        else             { const double d = b - a;           P += t.weight * d * d / dt_nom_; }
    }
    return P;
}

void CostModel::calibrate(const std::vector<double>& x0s, double energy_ref_fallback) {
    J_energy_ref_ = energy(x0s);
    if (!(J_energy_ref_ > 1e-12)) J_energy_ref_ = energy_ref_fallback;
    const double T = grid_.total(x0s.data());
    tf_ref_ = (T > 1e-9) ? T : 1.0;
}

void CostModel::calibrateFixed(double tf_ref, double energy_ref) {
    tf_ref_       = (tf_ref     > 1e-9)  ? tf_ref     : 1.0;
    J_energy_ref_ = (energy_ref > 1e-12) ? energy_ref : 1.0;
}

std::array<double, 2> CostModel::rawGroupPenalties(const std::vector<double>& xs) const {
    std::array<double, 2> P{0.0, 0.0};
    for (const auto& t : terms_) P[t.group] += termValue(t, xs);
    return P;
}

double CostModel::value(const std::vector<double>& xs) const {
    double J = alpha_ * energy(xs) / J_energy_ref_ + (1.0 - alpha_) * grid_.total(xs.data()) / tf_ref_;
    for (const auto& t : terms_) J += beta_[t.group] * termValue(t, xs);
    if (soft_) J += soft_->value(xs.data());
    return J;
}

std::vector<double> CostModel::gradient(const std::vector<double>& xs) const {
    std::vector<double> grad(xs.size(), 0.0);

    // Time: Σ tf_p (one column per phase).   Energy: E_{N−1} − E_0.
    for (int p = 0; p < grid_.phases(); ++p) grad[grid_.col(p)] += (1.0 - alpha_) / tf_ref_;
    grad[E_ + N_ - 1] += alpha_ / J_energy_ref_;
    grad[E_]          -= alpha_ / J_energy_ref_;

    // Penalty terms
    for (const auto& t : terms_) {
        const double b = beta_[t.group] * t.weight;
        for (int i = 0; i < N_ - 1; ++i) {
            const double xa = xs[t.base + i], xb = xs[t.base + i + 1];
            if (t.magnitude) {
                const double g = b * dt_nom_ * 0.5 * (xa + xb);   // ∂(x̄²)/∂x_i = x̄
                grad[t.base + i]     += g;
                grad[t.base + i + 1] += g;
            } else {
                const double g = b * 2.0 * (xb - xa) / dt_nom_;
                grad[t.base + i]     -= g;
                grad[t.base + i + 1] += g;
            }
        }
    }

    if (soft_) soft_->addGradient(xs.data(), grad);
    return grad;
}

void CostModel::hessian(const double* xs, double sigma, HessWriter& H) const {
    const bool val = H.values();

    // Penalty terms: β·w·Σ(x_{i+1}−x_i)²/dt_nom  and  β·w·dt_nom·Σ x̄_i²
    for (const auto& t : terms_) {
        const double b    = val ? sigma * beta_[t.group] * t.weight : 0.0;
        const double diag = t.magnitude ? 0.5 * b * dt_nom_ : 2.0 * b / dt_nom_;
        const double off  = t.magnitude ? diag : -diag;
        for (int i = 0; i < N_ - 1; ++i) {
            H.add(t.base + i,     t.base + i,     diag);
            H.add(t.base + i + 1, t.base + i + 1, diag);
            H.add(t.base + i + 1, t.base + i,     off);
        }
    }

    // Soft domain cost (coverage / avoidance / soft waypoints).
    if (soft_) soft_->hessian(xs, sigma, H);

    // Time and energy terms are linear: no second derivatives.
}

CostModel::Breakdown CostModel::breakdown(const std::vector<double>& xs) const {
    Breakdown b;
    b.J_energy_norm = energy(xs) / J_energy_ref_;
    b.J_energy_term = alpha_ * b.J_energy_norm;
    b.J_time_term   = (1.0 - alpha_) * grid_.total(xs.data()) / tf_ref_;
    for (const auto& t : terms_) {
        const double v = beta_[t.group] * termValue(t, xs);
        b.term.push_back(v);
        b.group[t.group] += v;
    }
    b.J_soft  = soft_ ? soft_->value(xs.data()) : 0.0;
    b.J_total = b.J_time_term + b.J_energy_term + b.group[0] + b.group[1] + b.J_soft;
    return b;
}

std::string CostModel::termSummary(const Breakdown& b) const {
    std::ostringstream oss;
    oss.precision(6);
    for (size_t i = 0; i < terms_.size() && i < b.term.size(); ++i)
        oss << (i ? ";" : "") << terms_[i].label << '=' << b.term[i];
    return oss.str();
}

} // namespace OB::ocp

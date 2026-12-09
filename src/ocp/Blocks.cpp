#include "balloon/ocp/Blocks.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "balloon/constraints/polyUtils.hpp"
#include "balloon/constraints/waypointUtils.hpp"

namespace OB::ocp {

namespace {

constexpr double kInf    = 1e19;

// Same bracket as waypoint::interp (waypointUtils.cpp).
void bracket(double s, int N, int& k1, int& k2, double& lam) {
    const double kf = s * (N - 1);
    k1  = std::max(0, std::min(N - 2, static_cast<int>(std::floor(kf))));
    k2  = k1 + 1;
    lam = kf - k1;
}

void pushBounds(std::vector<double>& g_l, std::vector<double>& g_u, int n, double lo, double hi) {
    g_l.insert(g_l.end(), n, lo);
    g_u.insert(g_u.end(), n, hi);
}

// s = node/(N − 1) can land on either side of the node in floating point, so
// the interpolation weights live on {node−1, node, node+1}.
std::vector<int> nodeNeighbourhood(int node, int N) {
    std::vector<int> nb;
    for (int j = node - 1; j <= node + 1; ++j) if (j >= 0 && j < N) nb.push_back(j);
    return nb;
}
double interpWeight(int j, int k1, int k2, double lam) {
    return j == k1 ? 1.0 - lam : (j == k2 ? lam : 0.0);
}

// One waypoint row that depends on a single interpolated channel:
//   g = (interp(c, s) − ref) / g_scale
// Emits 3 entries on {node−1, node, node+1} when fixed_node >= 0, or N entries
// when s is free (k1/k2 move with s), plus 1 entry on s.
// Constant channels emit nothing (the row is constant).
void emitInterpRow(JacWriter& J, const VarSpace& vs, int N, int row, const TrajCol& c,
                   int s_col, double g_scale, const double* xs, int k1, int k2, double lam,
                   int fixed_node = -1) {
    if (!c.isVar()) return;
    if (fixed_node >= 0) {
        for (int j : nodeNeighbourhood(fixed_node, N)) {
            const double v = J.values()
                ? interpWeight(j, k1, k2, lam) * vs.scale(c.base + j) / g_scale : 0.0;
            J.add(row, c.base + j, v);
        }
    } else {
        for (int j = 0; j < N; ++j) {
            double v = 0.0;
            if (J.values()) {
                if (j == k1)      v = (1.0 - lam) * vs.scale(c.base + j) / g_scale;
                else if (j == k2) v = lam         * vs.scale(c.base + j) / g_scale;
            }
            J.add(row, c.base + j, v);
        }
    }
    double ds = 0.0;
    if (J.values())
        ds = (vs.real(xs, c.base + k2) - vs.real(xs, c.base + k1)) * (N - 1) / g_scale
             * vs.scale(s_col);
    J.add(row, s_col, ds);
}

} // namespace

std::vector<double> realTraj(const VarSpace& vs, const double* xs, const TrajCol& c, int N) {
    if (!c.isVar()) return std::vector<double>(N, c.value);
    return vs.realBlock(xs, c.base, N);
}

// ── PinBlock ─────────────────────────────────────────────────────────────────
void PinBlock::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    pushBounds(g_l, g_u, rows(), 0.0, 0.0);
}
void PinBlock::eval(const double* xs, std::vector<double>& g) const {
    for (const auto& p : pins_) g.push_back((vs_.real(xs, p.col) - p.target) / p.g_scale);
}
void PinBlock::jacobian(const double*, int row0, JacWriter& J) const {
    for (int i = 0; i < rows(); ++i)
        J.add(row0 + i, pins_[i].col, vs_.scale(pins_[i].col) / pins_[i].g_scale);
}

// ── DynamicsBlock ────────────────────────────────────────────────────────────
void DynamicsBlock::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    pushBounds(g_l, g_u, rows(), 0.0, 0.0);
}

void DynamicsBlock::eval(const double* xs, std::vector<double>& g) const {
    const int nz = static_cast<int>(zc_.size()), nu = static_cast<int>(uc_.size());
    std::vector<double> zk(nz), zk1(nz), uk(nu), uk1(nu);
    for (int k = 0; k < N_ - 1; ++k) {
        const double dt = vs_.real(xs, grid_.colOfStep(k)) / grid_.steps(grid_.phaseOfStep(k));
        for (int i = 0; i < nz; ++i) { zk[i] = vs_.real(xs, zc_[i] + k); zk1[i] = vs_.real(xs, zc_[i] + k + 1); }
        for (int i = 0; i < nu; ++i) { uk[i] = vs_.real(xs, uc_[i] + k); uk1[i] = vs_.real(xs, uc_[i] + k + 1); }
        const std::vector<double> pred = predict_(zk, zk1, uk, uk1, dt);
        for (int i = 0; i < nz; ++i) g.push_back((zk1[i] - pred[i]) / vs_.scale(zc_[i] + k + 1));
    }
}

int DynamicsBlock::tapeCol(int j, int step) const {
    const int nz = static_cast<int>(zc_.size()), nu = static_cast<int>(uc_.size());
    if (j == 0)                return grid_.colOfStep(step);
    j -= 1;
    if (j < nz)                return zc_[j] + step;
    j -= nz;
    if (j < nu)                return uc_[j] + step;
    j -= nu;
    if (j < nz)                return zc_[j] + step + 1;
    return uc_[j - nz] + step + 1;
}

void DynamicsBlock::jacobian(const double* xs, int row0, JacWriter& J) const {
    const int nz = static_cast<int>(zc_.size()), nu = static_cast<int>(uc_.size());
    const int nc = 1 + 2 * (nz + nu);
    // One buffer for every step (Module 2); the tape rewrites its structural
    // entries each step and leaves the others at 0.
    std::vector<double> jac(J.values() ? static_cast<size_t>(nz) * nc : 0, 0.0);
    for (int step = 0; step < N_ - 1; ++step) {
        const double f = grid_.tapeFactor(step);   // tf_in = tf_p·f  ⇒  d/dtf_p = f·d/dtf_in
        if (J.values()) {
            tape_(xs, step, xs[grid_.colOfStep(step)] * f, jac.data());
            for (int i = 0; i < nz; ++i) jac[i * nc] *= f;
        }
        if (!jpat_.empty()) {
            for (const auto& [i, j] : jpat_)
                J.add(row0 + step * nz + i, tapeCol(j, step), J.values() ? jac[i * nc + j] : 0.0);
        } else {
            for (int i = 0; i < nz; ++i)
                for (int j = 0; j < nc; ++j)
                    J.add(row0 + step * nz + i, tapeCol(j, step), J.values() ? jac[i * nc + j] : 0.0);
        }
    }
}

void DynamicsBlock::hessian(const double* xs, const double* lambda, HessWriter& H) const {
    if (!hess_) return;
    const int nz = static_cast<int>(zc_.size()), nu = static_cast<int>(uc_.size());
    const int nc = 1 + 2 * (nz + nu);
    std::vector<double> h(H.values() ? static_cast<size_t>(nc) * nc : 0, 0.0);   // reused (Module 2)
    for (int step = 0; step < N_ - 1; ++step) {
        // tape input 0 is tf_in = f·tf_p  ⇒  ∂²/∂tf_p² = f²·H00,  ∂²/∂tf_p∂y = f·H0y
        const double f = grid_.tapeFactor(step);
        if (H.values()) hess_(xs, step, xs[grid_.colOfStep(step)] * f, lambda + step * nz, h.data());
        for (const auto& [a, b] : hpat_) {
            double v = 0.0;
            if (H.values()) {
                v = h[a * nc + b];
                if (a == 0) v *= f;
                if (b == 0) v *= f;
            }
            H.add(tapeCol(a, step), tapeCol(b, step), v);
        }
    }
}

// ── NfzBlock ─────────────────────────────────────────────────────────────────
NfzBlock::NfzBlock(const VarSpace& vs, int N, PositionCols p, const polyGrid& grid,
                   const std::vector<OB::VolumeDef>& defs, double eps, double g_scale)
    : vs_(vs), N_(N), p_(p), grid_(grid), defs_(defs), eps_(eps), gs_(g_scale) {
    for (size_t j = 0; j < grid_.getHalfSpaces().size(); ++j)
        if (defs_[j].strictness >= 1.0) rows_ += N_;
}
void NfzBlock::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    pushBounds(g_l, g_u, rows(), -kInf, 0.0);
}
void NfzBlock::eval(const double* xs, std::vector<double>& g) const {
    poly::addConstraintsNFZ(grid_, defs_, vs_.realBlock(xs, p_.x, N_), vs_.realBlock(xs, p_.y, N_),
                            realTraj(vs_, xs, p_.z, N_), eps_, gs_, g);
}
void NfzBlock::jacobian(const double* xs, int row0, JacWriter& J) const {
    const auto& hss = grid_.getHalfSpaces();
    std::vector<double> z;
    if (J.values()) z = realTraj(vs_, xs, p_.z, N_);
    for (size_t j = 0; j < hss.size(); ++j) {
        if (defs_[j].strictness < 1.0) continue;
        for (int i = 0; i < N_; ++i, ++row0) {
            // g = (ε − max_f sd_f)/g_scale → derivative of the active face only.
            const halfSpace* ah = &hss[j][0];
            if (J.values()) {
                const double xr = vs_.real(xs, p_.x + i), yr = vs_.real(xs, p_.y + i);
                double best = -std::numeric_limits<double>::infinity();
                for (const auto& h : hss[j]) {
                    const double sd = h.nx * xr + h.ny * yr + h.nz * z[i] - h.d;
                    if (sd > best) { best = sd; ah = &h; }
                }
            }
            J.add(row0, p_.x + i, -ah->nx * vs_.scale(p_.x + i) / gs_);
            J.add(row0, p_.y + i, -ah->ny * vs_.scale(p_.y + i) / gs_);
            if (p_.z.isVar()) J.add(row0, p_.z.base + i, -ah->nz * vs_.scale(p_.z.base + i) / gs_);
        }
    }
}

// ── GeoBlock ─────────────────────────────────────────────────────────────────
GeoBlock::GeoBlock(const VarSpace& vs, int N, PositionCols p, const polyGrid& grid,
                   const std::vector<OB::VolumeDef>& defs, double eps, double g_scale)
    : vs_(vs), N_(N), p_(p), grid_(grid), defs_(defs), eps_(eps), gs_(g_scale) {
    const auto& hss = grid_.getHalfSpaces();
    for (size_t j = 0; j < hss.size(); ++j)
        if (defs_[j].strictness >= 1.0) rows_ += static_cast<int>(hss[j].size()) * N_;
}
void GeoBlock::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    pushBounds(g_l, g_u, rows(), -kInf, 0.0);
}
void GeoBlock::eval(const double* xs, std::vector<double>& g) const {
    poly::addConstraintsGEO(grid_, defs_, vs_.realBlock(xs, p_.x, N_), vs_.realBlock(xs, p_.y, N_),
                            realTraj(vs_, xs, p_.z, N_), eps_, gs_, g);
}
void GeoBlock::jacobian(const double*, int row0, JacWriter& J) const {
    const auto& hss = grid_.getHalfSpaces();
    for (size_t j = 0; j < hss.size(); ++j) {
        if (defs_[j].strictness < 1.0) continue;
        for (const auto& h : hss[j])
            for (int i = 0; i < N_; ++i, ++row0) {
                J.add(row0, p_.x + i, h.nx * vs_.scale(p_.x + i) / gs_);
                J.add(row0, p_.y + i, h.ny * vs_.scale(p_.y + i) / gs_);
                if (p_.z.isVar()) J.add(row0, p_.z.base + i, h.nz * vs_.scale(p_.z.base + i) / gs_);
            }
    }
}

// ── WpPosBlock ───────────────────────────────────────────────────────────────
WpPosBlock::WpPosBlock(const VarSpace& vs, int N, const OB::Intermediate& wp,
                       PositionCols p, int s_base, double g_scale)
    : vs_(vs), N_(N), wp_(wp), p_(p), s_(s_base), gs_(g_scale) {
    for (size_t i = 0; i < wp_.coords_ned.size(); ++i)
        if (wp_.strictness[i] == 1.0) rows_ += 2 + (wp_.coords_ned[i].z.has_value() ? 1 : 0);
}
void WpPosBlock::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    waypoint::addBoundsPos(wp_, g_l, g_u);
}
void WpPosBlock::eval(const double* xs, std::vector<double>& g) const {
    const auto s = vs_.realBlock(xs, s_, waypoint::numSVars(wp_));
    waypoint::addConstraintsPos(wp_, vs_.realBlock(xs, p_.x, N_), vs_.realBlock(xs, p_.y, N_),
                                realTraj(vs_, xs, p_.z, N_), s.data(), N_, gs_, g);
}
void WpPosBlock::jacobian(const double* xs, int row0, JacWriter& J) const {
    for (int i = 0; i < waypoint::numSVars(wp_); ++i) {
        if (wp_.strictness[i] != 1.0) continue;
        const int node = i < static_cast<int>(fixed_.size()) ? fixed_[i] : -1;
        int k1 = 0, k2 = 1; double lam = 0.0;
        if (J.values()) bracket(vs_.real(xs, s_ + i), N_, k1, k2, lam);
        emitInterpRow(J, vs_, N_, row0++, TrajCol::var(p_.x), s_ + i, gs_, xs, k1, k2, lam, node);
        emitInterpRow(J, vs_, N_, row0++, TrajCol::var(p_.y), s_ + i, gs_, xs, k1, k2, lam, node);
        if (wp_.coords_ned[i].z.has_value())
            emitInterpRow(J, vs_, N_, row0++, p_.z, s_ + i, gs_, xs, k1, k2, lam, node);
    }
}

} // namespace OB::ocp

#include "riemann/hllc_solver.h"
#include "riemann/riemann_common.h"
#include "core/variables.h"
#include <cmath>

// CHECK: RIEMANN_HLLC
RiemannResult HLLCSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false; res.iterations = 0; res.guessp_branch = "hllc";
    
    double S_L, S_R;
    hll_speeds(W_L, W_R, gamma, speed_type_, S_L, S_R);
    
    // (20.4) скорость контактного разрыва
    double m_L = W_L.rho * (S_L - W_L.u);
    double m_R = W_R.rho * (S_R - W_R.u);
    double den = m_L - m_R;
    if (std::abs(den) < 1e-14) den = (den >= 0 ? 1e-14 : -1e-14);
    double S_star = (W_R.p - W_L.p + m_L * W_L.u - m_R * W_R.u) / den;
    
    // (20.5) состояния Q*L, Q*R
    auto compute_Q_star = [&](const PrimitiveVars& W_K, double S_K, double S_s) {
        ConservativeVars Q_K = toConservative(W_K, gamma);
        ConservativeVars Q_s;
        double factor = W_K.rho * (S_K - W_K.u) / (S_K - S_s);
        Q_s.rho = factor;
        Q_s.rho_u = factor * S_s;
        Q_s.E = factor * (Q_K.E / W_K.rho + (S_s - W_K.u) * (S_s + W_K.p / (W_K.rho * (S_K - W_K.u))));
        return Q_s;
    };
    
    ConservativeVars Q_star_L = compute_Q_star(W_L, S_L, S_star);
    ConservativeVars Q_star_R = compute_Q_star(W_R, S_R, S_star);
    
    ConservativeVars F_L = computeFlux(W_L, gamma);
    ConservativeVars F_R = computeFlux(W_R, gamma);
    
    // (20.6) поток
    ConservativeVars F;
    if (S_L >= 0.0) {
        F = F_L;
    } else if (S_star >= 0.0) {
        F.rho   = F_L.rho   + S_L * (Q_star_L.rho   - toConservative(W_L, gamma).rho);
        F.rho_u = F_L.rho_u + S_L * (Q_star_L.rho_u - toConservative(W_L, gamma).rho_u);
        F.E     = F_L.E     + S_L * (Q_star_L.E     - toConservative(W_L, gamma).E);
    } else if (S_R >= 0.0) {
        F.rho   = F_R.rho   + S_R * (Q_star_R.rho   - toConservative(W_R, gamma).rho);
        F.rho_u = F_R.rho_u + S_R * (Q_star_R.rho_u - toConservative(W_R, gamma).rho_u);
        F.E     = F_R.E     + S_R * (Q_star_R.E     - toConservative(W_R, gamma).E);
    } else {
        F = F_R;
    }
    
    res.flux = F;
    res.flux_ready = true;
    return res;
}
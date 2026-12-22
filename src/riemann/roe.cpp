#include "riemann/roe_solver.h"
#include "riemann/hll_solver.h"
#include "riemann/riemann_common.h"
#include "core/variables.h"
#include <cmath>

// CHECK: ENTROPY_FIX
static double entropy_fixed_abs(double lam_tilde, double delta_k) {
    if (std::fabs(lam_tilde) < delta_k)
        return (lam_tilde * lam_tilde + delta_k * delta_k) / (2.0 * delta_k);
    return std::fabs(lam_tilde);
}
static double delta_k(double lam_tilde, double lam_L_k, double lam_R_k) {
    // Поправка нужна только если волна расширяется (разрежение)
    if (lam_R_k <= lam_L_k) return 0.0;
    return std::max(0.0, std::max(lam_tilde - lam_L_k, lam_R_k - lam_tilde));
}

// CHECK: RIEMANN_ROE
RiemannResult RoeSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false; res.iterations = 0; res.guessp_branch = "roe";
    res.p_star = 0.0; res.u_star = 0.0;

    auto avg = roe_averages(W_L, W_R, gamma);
    double dr = W_R.rho - W_L.rho, du = W_R.u - W_L.u, dp = W_R.p - W_L.p;
    double al1 = (dp - avg.rho_tilde * avg.a_tilde * du) / (2.0 * avg.a_tilde * avg.a_tilde);
    double al2 = dr - dp / (avg.a_tilde * avg.a_tilde);
    double al3 = (dp + avg.rho_tilde * avg.a_tilde * du) / (2.0 * avg.a_tilde * avg.a_tilde);

    double rho_star = W_L.rho + al1;
    if (rho_star <= 0.0 && fallback_to_hll_) {
        HLLSolver hll;
        return hll.solve(W_L, W_R, gamma);
    }

    double l1 = avg.u_tilde - avg.a_tilde, l2 = avg.u_tilde, l3 = avg.u_tilde + avg.a_tilde;
    double aL = soundSpeed(W_L.rho, W_L.p, gamma), aR = soundSpeed(W_R.rho, W_R.p, gamma);
    double m1, m2, m3;
    if (entropy_fix_) {
        double d1 = delta_k(l1, W_L.u - aL, W_R.u - aR);
        double d3 = delta_k(l3, W_L.u + aL, W_R.u + aR);
        m1 = entropy_fixed_abs(l1, d1);
        m2 = std::fabs(l2);
        m3 = entropy_fixed_abs(l3, d3);
    } else {
        m1 = std::fabs(l1); m2 = std::fabs(l2); m3 = std::fabs(l3);
    }

    ConservativeVars FL = computeFlux(W_L, gamma), FR = computeFlux(W_R, gamma);
    ConservativeVars F;
    F.rho   = 0.5*(FL.rho+FR.rho)     - 0.5*(m1*al1 + m2*al2 + m3*al3);
    F.rho_u = 0.5*(FL.rho_u+FR.rho_u) - 0.5*(m1*al1*(avg.u_tilde-avg.a_tilde) + m2*al2*avg.u_tilde + m3*al3*(avg.u_tilde+avg.a_tilde));
    F.E     = 0.5*(FL.E+FR.E)         - 0.5*(m1*al1*(avg.H_tilde-avg.u_tilde*avg.a_tilde) + m2*al2*(0.5*avg.u_tilde*avg.u_tilde) + m3*al3*(avg.H_tilde+avg.u_tilde*avg.a_tilde));
    res.flux = F;
    res.flux_ready = true;
    return res;
}
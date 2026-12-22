#include "riemann/hll_solver.h"
#include "riemann/riemann_common.h"
#include "core/variables.h"
#include <cmath>

// CHECK: RIEMANN_HLL
RiemannResult HLLSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false; res.iterations = 0; res.guessp_branch = "hll";
    res.p_star = 0.0; res.u_star = 0.0;

    double S_L, S_R;
    hll_speeds(W_L, W_R, gamma, speed_type_, S_L, S_R);

    ConservativeVars Q_L = toConservative(W_L, gamma);
    ConservativeVars Q_R = toConservative(W_R, gamma);
    ConservativeVars F_L = computeFlux(W_L, gamma);
    ConservativeVars F_R = computeFlux(W_R, gamma);

    ConservativeVars F;
    if (S_L >= 0.0) {
        F = F_L;
    } else if (S_R <= 0.0) {
        F = F_R;
    } else {
        double den = S_R - S_L;
        F.rho   = (S_R * F_L.rho   - S_L * F_R.rho   + S_L * S_R * (Q_R.rho   - Q_L.rho))   / den;
        F.rho_u = (S_R * F_L.rho_u - S_L * F_R.rho_u + S_L * S_R * (Q_R.rho_u - Q_L.rho_u)) / den;
        F.E     = (S_R * F_L.E     - S_L * F_R.E     + S_L * S_R * (Q_R.E     - Q_L.E))     / den;
    }
    res.flux = F;
    res.flux_ready = true;
    return res;
}
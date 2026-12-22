#include "riemann/osher_solver.h"
#include "riemann/riemann_common.h"
#include "riemann/hll_solver.h"
#include "core/variables.h"
#include <cmath>

// CHECK: RIEMANN_OSHER
RiemannResult OsherSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false; res.iterations = 0; res.guessp_branch = "osher";
    res.p_star = 0.0; res.u_star = 0.0;

    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    double z = (gamma - 1.0) / (2.0 * gamma);

    double num, den, p_star;
    if (order_ == OsherOrder::P) {
        num = a_L + a_R - (gamma - 1.0) / 2.0 * (W_R.u - W_L.u);
        den = a_L / std::pow(W_L.p, z) + a_R / std::pow(W_R.p, z);
    } else {
        num = a_L + a_R + (gamma - 1.0) / 2.0 * (W_R.u - W_L.u);
        den = a_L / std::pow(W_L.p, z) + a_R / std::pow(W_R.p, z);
    }
    if (num <= 0.0 || den <= 0.0) {
        // порядок O при столкновении потоков может дать num<0 — fallback на HLL
        HLLSolver hll;
        return hll.solve(W_L, W_R, gamma);
    }
    p_star = std::pow(num / den, 1.0 / z);

    double a_A = a_L * std::pow(p_star / W_L.p, z);
    double u_star = W_L.u + 2.0 / (gamma - 1.0) * (a_L - a_A);
    double rho_A = W_L.rho * std::pow(p_star / W_L.p, 1.0 / gamma);

    ConservativeVars F_L = computeFlux(W_L, gamma);
    ConservativeVars F = F_L;

    // Дуга 1 (u-a): по знакам lam_L1=u_L-a_L и lam_A1=u_star-a_A
    double lam_L1 = W_L.u - a_L, lam_A1 = u_star - a_A;
    if (lam_L1 < 0 && lam_A1 < 0) {
        ConservativeVars F_A = computeFlux({rho_A, u_star, p_star}, gamma);
        F.rho += F_A.rho - F_L.rho; F.rho_u += F_A.rho_u - F_L.rho_u; F.E += F_A.E - F_L.E;
    } else if (lam_L1 < 0 && lam_A1 > 0) {
        double u_SL = (gamma - 1.0)/(gamma + 1.0)*W_L.u + 2.0*a_L/(gamma + 1.0);
        double a_SL = u_SL;
        double rho_SL = W_L.rho * std::pow(a_SL/a_L, 2.0/(gamma - 1.0));
        double p_SL = W_L.p * std::pow(rho_SL/W_L.rho, gamma);
        ConservativeVars F_SL = computeFlux({rho_SL, u_SL, p_SL}, gamma);
        F.rho += F_SL.rho - F_L.rho; F.rho_u += F_SL.rho_u - F_L.rho_u; F.E += F_SL.E - F_L.E;
    }

    // Дуга 2 (u=u_star): если u_star<0 добавить F_B - F_A
    double a_B = a_R * std::pow(p_star / W_R.p, z);
    double u_B = u_star;
    double rho_B = W_R.rho * std::pow(p_star / W_R.p, 1.0 / gamma);
    if (u_star < 0) {
        ConservativeVars F_A = computeFlux({rho_A, u_star, p_star}, gamma);
        ConservativeVars F_B = computeFlux({rho_B, u_star, p_star}, gamma);
        F.rho += F_B.rho - F_A.rho; F.rho_u += F_B.rho_u - F_A.rho_u; F.E += F_B.E - F_A.E;
    }

    // Дуга 3 (u+a): по знакам lam_B3=u_star+a_B и lam_R3=u_R+a_R
    double lam_B3 = u_star + a_B, lam_R3 = W_R.u + a_R;
    ConservativeVars F_R = computeFlux(W_R, gamma);
    ConservativeVars F_B2 = computeFlux({rho_B, u_star, p_star}, gamma);
    if (lam_B3 < 0 && lam_R3 < 0) {
        F.rho += F_R.rho - F_B2.rho; F.rho_u += F_R.rho_u - F_B2.rho_u; F.E += F_R.E - F_B2.E;
    } else if (lam_B3 < 0 && lam_R3 > 0) {
        double u_SR = (gamma - 1.0)/(gamma + 1.0)*W_R.u - 2.0*a_R/(gamma + 1.0);
        double a_SR = -u_SR;
        double rho_SR = W_R.rho * std::pow(a_SR/a_R, 2.0/(gamma - 1.0));
        double p_SR = W_R.p * std::pow(rho_SR/W_R.rho, gamma);
        ConservativeVars F_SR = computeFlux({rho_SR, u_SR, p_SR}, gamma);
        F.rho += F_R.rho - F_SR.rho; F.rho_u += F_R.rho_u - F_SR.rho_u; F.E += F_R.E - F_SR.E;
    }

    res.flux = F;
    res.flux_ready = true;
    return res;
}
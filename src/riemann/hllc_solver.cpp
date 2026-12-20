#include "riemann/hllc_solver.h"
#include "core/eos.h"
#include "core/variables.h"
#include <cmath>
#include <algorithm>

static const double TINY = 1e-12;

double HLLCSolver::approx_pressure(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) {
    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    double num = W_L.p * W_R.rho * a_R + W_R.p * W_L.rho * a_L
               + (W_L.u - W_R.u) * W_L.rho * a_L * W_R.rho * a_R;
    double den = W_L.rho * a_L + W_R.rho * a_R;
    double p = num / den;
    if (!std::isfinite(p)) p = std::max(W_L.p, W_R.p);
    return std::max(p, TINY);
}

RiemannResult HLLCSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false; res.iterations = 0; res.guessp_branch = "hllc";

    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    double p_hat = approx_pressure(W_L, W_R, gamma);
    res.initial_guess_p = p_hat;

    if (!std::isfinite(p_hat) || p_hat < TINY) {
        res.p_star = std::max(W_L.p, W_R.p); res.u_star = 0.5*(W_L.u + W_R.u);
        res.rho_star_L = W_L.rho; res.rho_star_R = W_R.rho;
        res.left_wave.type = WaveType::Shock;
        res.right_wave.type = WaveType::Shock;
        res.left_wave.speed_head = res.left_wave.speed_tail = res.u_star;
        res.right_wave.speed_head = res.right_wave.speed_tail = res.u_star;
        return res;
    }

    double qL = 1.0, qR = 1.0;
    if (p_hat > W_L.p) qL = std::sqrt(1.0 + (gamma+1.0)/(2.0*gamma) * (p_hat/W_L.p - 1.0));
    if (p_hat > W_R.p) qR = std::sqrt(1.0 + (gamma+1.0)/(2.0*gamma) * (p_hat/W_R.p - 1.0));
    double S_L = W_L.u - a_L * qL;
    double S_R = W_R.u + a_R * qR;

    double mL = W_L.rho * (S_L - W_L.u);
    double mR = W_R.rho * (S_R - W_R.u);
    double den = mL - mR;
    if (std::abs(den) < TINY) den = (den >= 0 ? TINY : -TINY);
    double S_star = (W_R.p - W_L.p + mL * W_L.u - mR * W_R.u) / den;

    res.p_star = p_hat;
    res.u_star = S_star;
    double denL = S_L - S_star;
    if (std::abs(denL) < TINY) denL = (denL >= 0 ? TINY : -TINY);
    res.rho_star_L = std::max(W_L.rho * (S_L - W_L.u) / denL, TINY);

    double denR = S_R - S_star;
    if (std::abs(denR) < TINY) denR = (denR >= 0 ? TINY : -TINY);
    res.rho_star_R = std::max(W_R.rho * (S_R - W_R.u) / denR, TINY);

    // ГЛАВНЫЙ ФИКС: правильный тип волны
    bool left_shock  = (p_hat > W_L.p);
    bool right_shock = (p_hat > W_R.p);

    res.left_wave.type  = left_shock  ? WaveType::Shock : WaveType::Rarefaction;
    res.right_wave.type = right_shock ? WaveType::Shock : WaveType::Rarefaction;

    if (left_shock) {
        res.left_wave.speed_head = S_L;
        res.left_wave.speed_tail = S_L;
    } else {
        res.left_wave.speed_head = W_L.u - a_L;
        double a_star_L = soundSpeed(res.rho_star_L, p_hat, gamma);
        res.left_wave.speed_tail = S_star - a_star_L;
    }

    if (right_shock) {
        res.right_wave.speed_head = S_R;
        res.right_wave.speed_tail = S_R;
    } else {
        double a_star_R = soundSpeed(res.rho_star_R, p_hat, gamma);
        res.right_wave.speed_head = S_star + a_star_R;
        res.right_wave.speed_tail = W_R.u + a_R;
    }

    return res;
}
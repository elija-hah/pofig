#pragma once
#include "core/variables.h"
#include "core/eos.h"
#include <cmath>
#include <algorithm>

// Оценка p* по линейному приближению (15.18 / ветка linear в GUESSP)
inline double pressure_estimate(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) {
    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    double num = W_L.p * W_R.rho * a_R + W_R.p * W_L.rho * a_L
               + (W_L.u - W_R.u) * W_L.rho * a_L * W_R.rho * a_R;
    double den = W_L.rho * a_L + W_R.rho * a_R;
    double p = num / den;
    return std::isfinite(p) ? std::max(p, 1e-12) : std::max(W_L.p, W_R.p);
}

// Средние Роу (17.8)
struct RoeAverages {
    double u_tilde, H_tilde, a_tilde, rho_tilde;
};

inline RoeAverages roe_averages(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) {
    double sL = std::sqrt(W_L.rho), sR = std::sqrt(W_R.rho);
    double H_L = specificEnthalpy(W_L.rho, W_L.u, W_L.p, gamma);
    double H_R = specificEnthalpy(W_R.rho, W_R.u, W_R.p, gamma);
    RoeAverages r;
    r.u_tilde = (sL * W_L.u + sR * W_R.u) / (sL + sR);
    r.H_tilde = (sL * H_L + sR * H_R) / (sL + sR);
    r.rho_tilde = sL * sR;
    double a2 = (gamma - 1.0) * (r.H_tilde - 0.5 * r.u_tilde * r.u_tilde);
    r.a_tilde = std::sqrt(std::max(a2, 1e-14));
    return r;
}

// Оценки скоростей волн для HLL/HLLC
enum class HLLSpeedType { Davis, Einfeldt, Toro };

inline void hll_speeds(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma,
                       HLLSpeedType type, double& S_L, double& S_R) {
    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    
    if (type == HLLSpeedType::Davis) {
        // (19.4)
        S_L = std::min(W_L.u - a_L, W_R.u - a_R);
        S_R = std::max(W_L.u + a_L, W_R.u + a_R);
    } else if (type == HLLSpeedType::Einfeldt) {
        // (19.5) HLLE
        auto avg = roe_averages(W_L, W_R, gamma);
        S_L = std::min(W_L.u - a_L, avg.u_tilde - avg.a_tilde);
        S_R = std::max(W_R.u + a_R, avg.u_tilde + avg.a_tilde);
    } else {
        // (19.6) Toro
        double p_hat = pressure_estimate(W_L, W_R, gamma);
        double qL = (p_hat <= W_L.p) ? 1.0 : std::sqrt(1.0 + (gamma+1.0)/(2.0*gamma) * (p_hat/W_L.p - 1.0));
        double qR = (p_hat <= W_R.p) ? 1.0 : std::sqrt(1.0 + (gamma+1.0)/(2.0*gamma) * (p_hat/W_R.p - 1.0));
        S_L = W_L.u - a_L * qL;
        S_R = W_R.u + a_R * qR;
    }
}
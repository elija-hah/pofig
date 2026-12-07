#pragma once
#include <cmath>
#include "core/variables.h"

inline double soundSpeed(double rho, double p, double gamma) {
    return std::sqrt(gamma * p / rho);
}

inline double internalEnergy(double rho, double p, double gamma) {
    return p / ((gamma - 1.0) * rho);
}

inline double pressure(double rho, double e, double gamma) {
    return (gamma - 1.0) * rho * e;
}

// Удельная энтальпия: H = e + p/ρ + u²/2
inline double specificEnthalpy(double rho, double u, double p, double gamma) {
    double e = internalEnergy(rho, p, gamma);
    return e + p / rho + 0.5 * u * u;
}

// Физический поток F(W) для уравнений Эйлера
// F(W) = (ρu, ρu² + p, u(E + p))
inline ConservativeVars computeFlux(const PrimitiveVars& W, double gamma) {
    double H = specificEnthalpy(W.rho, W.u, W.p, gamma);
    
    ConservativeVars F;
    F.rho   = W.rho * W.u;                // ρu
    F.rho_u = W.rho * W.u * W.u + W.p;    // ρu² + p
    F.E     = W.rho * W.u * H;            // u(E + p) = ρuH
    return F;
}
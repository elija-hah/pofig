#pragma once
#include <cmath>

inline double soundSpeed(double rho, double p, double gamma) {
    return std::sqrt(gamma * p / rho);
}
inline double internalEnergy(double rho, double p, double gamma) {
    return p / ((gamma - 1.0) * rho);
}
inline double pressure(double rho, double e, double gamma) {
    return (gamma - 1.0) * rho * e;
}
#include "core/variables.h"

ConservativeVars toConservative(const PrimitiveVars& W, double gamma) {
    double e = W.p / ((gamma - 1.0) * W.rho);
    double E = W.rho * (0.5 * W.u * W.u + e);
    
    return {W.rho, W.rho * W.u, E};
}

PrimitiveVars toPrimitive(const ConservativeVars& U, double gamma) {
    double rho = U.rho;
    double u   = U.rho_u / rho;
    double e   = U.E / rho - 0.5 * u * u;
    double p   = (gamma - 1.0) * rho * e;
    
    return {rho, u, p};
}
#pragma once

struct PrimitiveVars {
    double rho, u, p;
};

struct ConservativeVars {
    double rho, rho_u, E;
};

ConservativeVars toConservative(const PrimitiveVars& W, double gamma);
PrimitiveVars    toPrimitive  (const ConservativeVars& U, double gamma);
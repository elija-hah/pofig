#pragma once
#include "riemann/iriemann_solver.h"

class HLLCSolver : public IRiemannSolver {
public:
    std::string name() const override { return "HLLC"; }
    
    RiemannResult solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, 
                        double gamma) const override;
    
    // Приближённое давление p_hat по формуле (15.18) — линейное приближение
    static double approx_pressure(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma);
};
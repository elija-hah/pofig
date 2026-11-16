#pragma once
#include "iriemann_solver.h"

class ExactRiemannSolver : public IRiemannSolver {
public:
    RiemannResult solve(const PrimitiveVars& W_L,
                        const PrimitiveVars& W_R,
                        double gamma) const override;
    std::string name() const override { return "exact"; }

private:
    static double fK(double p, double rho_K, double p_K, double gamma);
    static double dfK(double p, double rho_K, double p_K, double gamma);
    static double guessp(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma, std::string& branch);
    static double rhoStar(double p_star, double rho_K, double p_K, double gamma);
    static bool   checkVacuum(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma);
};
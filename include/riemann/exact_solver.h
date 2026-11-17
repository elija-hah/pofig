#pragma once
#include <vector>
#include <string>
#include "core/variables.h"
#include "iriemann_solver.h"

struct PUPoint {
    double p;
    double u_left;   // u_L - f_L(p)
    double u_right;  // u_R + f_R(p)
};

class ExactRiemannSolver : public IRiemannSolver {
public:
    RiemannResult solve(const PrimitiveVars& W_L,
                        const PrimitiveVars& W_R,
                        double gamma) const override;
    
    std::string name() const override { return "exact"; }

    // Метод для генерации точек кривых p-u
    std::vector<PUPoint> computePU(const PrimitiveVars& W_L,
                                   const PrimitiveVars& W_R,
                                   double gamma,
                                   const RiemannResult& res,
                                   int n = 500) const;

private:
    static double fK(double p, double rho_K, double p_K, double gamma);
    static double dfK(double p, double rho_K, double p_K, double gamma);
    static double guessp(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma, std::string& branch);
    static double rhoStar(double p_star, double rho_K, double p_K, double gamma);
    static bool   checkVacuum(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma);
};
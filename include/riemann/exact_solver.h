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
    ExactRiemannSolver() = default;

    // Сеттеры параметров метода Ньютона
    void setMaxIterations(int max_iter) { max_iterations_ = max_iter; }
    void setTolerance(double tol) { tolerance_ = tol; }

    // Геттеры (для отладки/отчёта)
    int getMaxIterations() const { return max_iterations_; }
    double getTolerance() const { return tolerance_; }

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
    void setNewtonParams(int max_iter, double tol) override {
        setMaxIterations(max_iter);
        setTolerance(tol);
    }

private:
    // Параметры метода Ньютона (значения по умолчанию)
    int max_iterations_ = 1000;
    double tolerance_ = 1e-6;

    static double fK(double p, double rho_K, double p_K, double gamma);
    static double dfK(double p, double rho_K, double p_K, double gamma);
    static double guessp(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma, std::string& branch);
    static double rhoStar(double p_star, double rho_K, double p_K, double gamma);
    static bool   checkVacuum(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma);
};
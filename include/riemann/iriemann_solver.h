#pragma once
#include "riemann_result.h"

class IRiemannSolver {
public:
    virtual ~IRiemannSolver() = default;
    virtual RiemannResult solve(const PrimitiveVars& W_L,
                                const PrimitiveVars& W_R,
                                double gamma) const = 0;
    virtual std::string name() const = 0;
    virtual void setNewtonParams(int max_iter, double tol) { (void)max_iter; (void)tol; }
};
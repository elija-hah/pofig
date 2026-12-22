#pragma once
#include "riemann/iriemann_solver.h"

class RoeSolver : public IRiemannSolver {
public:
    void setEntropyFix(bool f) { entropy_fix_ = f; }
    void setFallbackToHLL(bool f) { fallback_to_hll_ = f; }
    std::string name() const override { return "roe"; }
    RiemannResult solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const override;
private:
    bool entropy_fix_ = true;
    bool fallback_to_hll_ = false;  // ← по умолчанию выкл
};
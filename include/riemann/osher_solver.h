#pragma once
#include "riemann/iriemann_solver.h"

enum class OsherOrder { P, O };

class OsherSolver : public IRiemannSolver {
public:
    void setOrder(OsherOrder o) { order_ = o; }
    std::string name() const override { return "osher"; }
    RiemannResult solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const override;
private:
    OsherOrder order_ = OsherOrder::P;
};
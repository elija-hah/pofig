#pragma once
#include "riemann/iriemann_solver.h"
#include "riemann/riemann_common.h" 

class HLLSolver : public IRiemannSolver {
public:
    void setSpeedType(HLLSpeedType t) { speed_type_ = t; }
    std::string name() const override { return "hll"; }
    RiemannResult solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const override;
private:
    HLLSpeedType speed_type_ = HLLSpeedType::Einfeldt;
};
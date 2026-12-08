#pragma once
#include "scheme/ischeme.h"

class GodunovKolganRodionovScheme : public IScheme {
public:
    std::string name() const override { return "godunov_kolgan_rodionov"; }

    void initialize(int n_cells, double gamma, double x_min, double x_max) override;
    void setInitialData(const std::vector<PrimitiveVars>& cells) override;
    SchemeStepResult step(double dt, const IRiemannSolver& riemann_solver) override;
    std::vector<PrimitiveVars> getSolution() const override;
    std::vector<ConservativeVars> getConservativeSolution() const override;
    void resetStatistics() override;
    int getTotalPositivityFixes() const override { return total_positivity_fixes_; }
    int getTotalRiemannCalls() const override { return total_riemann_calls_; }
    int getTotalFluxCalls() const override { return total_flux_calls_; }
    void setBoundaryType(const std::string& type) override { boundary_type_ = type; }

private:
    int n_cells_ = 0;
    double gamma_ = 1.4;
    double dx_ = 1.0;
    std::vector<PrimitiveVars> cells_;
    std::vector<PrimitiveVars> cells_half_;
    int total_positivity_fixes_ = 0;
    int total_riemann_calls_ = 0;
    int total_flux_calls_ = 0;
    std::string boundary_type_ = "free_exit";

    void applyBoundaryConditions();
};
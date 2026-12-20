#pragma once
#include "scheme/ischeme.h"
#include <vector>
#include <string>

class WENO5Scheme : public IScheme {
public:
    WENO5Scheme() = default;

    std::string name() const override { return "weno5"; }
    void initialize(int n_cells, double gamma, double x_min, double x_max) override;
    void setInitialData(const std::vector<PrimitiveVars>& cells) override;
    SchemeStepResult step(double dt, const IRiemannSolver& riemann_solver) override;
    std::vector<PrimitiveVars> getSolution() const override;
    std::vector<ConservativeVars> getConservativeSolution() const override;
    void resetStatistics() override;
    void setBoundaryType(const std::string& type) override { boundary_type_ = type; }
    int getTotalPositivityFixes() const override { return total_fixes_; }
    int getTotalRiemannCalls()    const override { return total_riemann_; }
    int getTotalFluxCalls()       const override { return total_flux_; }
    double getReconTime()   const override { return recon_time_; }
    double getRiemannTime() const override { return riemann_time_; }

    const std::vector<double>& getWeights0() const { return weights0_; }
    const std::vector<double>& getWeights1() const { return weights1_; }
    const std::vector<double>& getWeights2() const { return weights2_; }

private:
    void applyBoundary();
    void computeFluxes(const std::vector<PrimitiveVars>& cells,
                       const IRiemannSolver& solver, SchemeStepResult& res);

    int n_ = 0; double gamma_ = 1.4, dx_ = 0;
    std::string boundary_type_ = "free_exit";
    std::vector<PrimitiveVars> cells_;
    std::vector<ConservativeVars> U0_, U1_, U2_;
    std::vector<ConservativeVars> fluxes_;
    std::vector<double> weights0_, weights1_, weights2_;  // веса w0,w1,w2 левого состояния
    int total_fixes_ = 0, total_riemann_ = 0, total_flux_ = 0;
    double recon_time_ = 0, riemann_time_ = 0;
};
#pragma once
#include "scheme/ischeme.h"
#include "scheme/reconstruction_eno3.h"
#include <vector>
#include <string>

class ENO3Scheme : public IScheme {
public:
    ENO3Scheme() = default;
    void setReconVars(ReconVars v) { recon_vars_ = v; }

    std::string name() const override { return "eno3"; }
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

    const std::vector<int>& getTemplatesLeft()  const { return tmpl_left_; }
    const std::vector<int>& getTemplatesRight() const { return tmpl_right_; }

private:
    void applyBoundary();
    // L(U) = -(1/dx)(F_{i+1/2}-F_{i-1/2}) для всех ячеек; заполняет fluxes
    void computeFluxes(const std::vector<PrimitiveVars>& cells,
                       const IRiemannSolver& solver, SchemeStepResult& res);

    int n_ = 0; double gamma_ = 1.4, dx_ = 0;
    std::string boundary_type_ = "free_exit";
    ReconVars recon_vars_ = ReconVars::Characteristic;
    std::vector<PrimitiveVars> cells_;          // примитивные, размер n+6
    std::vector<ConservativeVars> U0_, U1_, U2_; // консервативные стадии
    std::vector<ConservativeVars> fluxes_;      // размер n+1
    std::vector<int> tmpl_left_, tmpl_right_;
    int total_fixes_ = 0, total_riemann_ = 0, total_flux_ = 0;
    double recon_time_ = 0, riemann_time_ = 0;
};
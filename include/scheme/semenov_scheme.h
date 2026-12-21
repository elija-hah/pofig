#pragma once
#include "scheme/ischeme.h"
#include <vector>
class SemenovScheme : public IScheme {
public:
    std::string name() const override { return "semenov"; }
    void setReconMode(const std::string& m){ recon_mode_=m; }
    void initialize(int n,double gamma,double x_min,double x_max) override;
    void setInitialData(const std::vector<PrimitiveVars>& cells) override;
    SchemeStepResult step(double dt,const IRiemannSolver& solver) override;
    std::vector<PrimitiveVars> getSolution() const override;
    std::vector<ConservativeVars> getConservativeSolution() const override;
    void resetStatistics() override;
    void setBoundaryType(const std::string& t) override { boundary_type_=t; }
    int getTotalPositivityFixes() const override { return fixes_; }
    int getTotalRiemannCalls() const override { return rcalls_; }
    int getTotalFluxCalls() const override { return fcalls_; }
private:
    void applyBoundary();
    int n_=0; double gamma_=1.4, dx_=1.0;
    std::string boundary_type_="free_exit", recon_mode_="semenov_mm";
    std::vector<PrimitiveVars> cells_;
    int fixes_=0, rcalls_=0, fcalls_=0;
};
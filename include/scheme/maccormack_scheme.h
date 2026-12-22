#pragma once
#include "scheme/ischeme.h"
#include <vector>
#include <string>

class MaccormackScheme : public IScheme {
public:
    std::string name() const override { return "maccormack"; }
    void setKappa(double k){ kappa_=k; }
    void setAlternate(bool a){ alternate_=a; }

    void initialize(int n,double gamma,double x_min,double x_max) override;
    void setInitialData(const std::vector<PrimitiveVars>& cells) override;
    SchemeStepResult step(double dt,const IRiemannSolver& solver) override;
    std::vector<PrimitiveVars> getSolution() const override;
    std::vector<ConservativeVars> getConservativeSolution() const override;
    void resetStatistics() override;
    void setBoundaryType(const std::string& t) override { boundary_type_=t; }
    int getTotalPositivityFixes() const override { return fixes_; }
    int getTotalRiemannCalls() const override { return 0; }   // Риман не решается
    int getTotalFluxCalls() const override { return fcalls_; }

private:
    void applyBoundary();
    int n_=0; double gamma_=1.4, dx_=1.0, kappa_=0.0;
    bool alternate_=false;
    std::string boundary_type_="free_exit";
    std::vector<PrimitiveVars> cells_;
    int fixes_=0, fcalls_=0;
    int step_count_=0;
};

// вызывается один раз из scheme_runner
void check_maccormack_step();
void check_maccormack_visc();
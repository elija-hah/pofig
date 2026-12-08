#pragma once
#include "scheme/ischeme.h"

class GodunovScheme : public IScheme {
public:
    std::string name() const override { return "godunov"; }
    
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
    int n_cells_;
    double gamma_;
    double dx_;
    
    // Массив ячеек: [фикт2][фикт1][0][1]...[n-1][фикт1][фикт2]
    // Индексы: 0,1 — левые фиктивные, 2..n+1 — основные, n+2,n+3 — правые фиктивные
    // Размер массива: n_cells + 4
    std::vector<PrimitiveVars> cells_;
    std::string boundary_type_ = "free_exit";
    
    // Статистика
    int total_positivity_fixes_ = 0;
    int total_riemann_calls_ = 0;
    int total_flux_calls_ = 0;
    
    // Применить граничные условия (свободный выход)
    void applyBoundaryConditions();
};
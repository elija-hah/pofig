#pragma once
#include "scheme/ischeme.h"

class CrossScheme : public IScheme {
public:
    std::string name() const override { return "cross"; }
    
    void initialize(int n_cells, double gamma, double x_min, double x_max) override;
    void setInitialData(const std::vector<PrimitiveVars>& cells) override;
    SchemeStepResult step(double dt, const IRiemannSolver& riemann_solver) override;
    
    std::vector<PrimitiveVars> getSolution() const override;
    std::vector<ConservativeVars> getConservativeSolution() const override;
    
    void resetStatistics() override;
    
    int getTotalPositivityFixes() const override { return total_positivity_fixes_; }
    int getTotalRiemannCalls() const override { return 0; }
    int getTotalFluxCalls() const override { return 0; }
    
    void setBoundaryType(const std::string& type) override { boundary_type_ = type; }
    
    void setAlphas(double a1, double a2, double a3, double a4, double a5);

private:
    int n_cells_;
    double gamma_;
    double dx_;
    double x_min_;
    
    // Параметры схемы (веса) — на будущее для неявной версии
    double alpha1_ = 0.5;
    double alpha2_ = 0.5;
    double alpha3_ = 0.5;
    double alpha4_ = 0.5;
    double alpha5_ = 0.5;
    
    // Лагранжева сетка
    std::vector<double> x_;    // координаты узлов (движутся)
    std::vector<double> u_;    // скорость на узлах
    std::vector<double> V_;    // удельный объем в центрах
    std::vector<double> P_;    // давление в центрах
    std::vector<double> eps_;  // удельная внутренняя энергия в центрах
    
    std::string boundary_type_ = "free_exit";
    int total_positivity_fixes_ = 0;
    
    // Явный шаг с искусственной вязкостью Неймана-Рихтмайера
    void explicitStep(double tau);
};
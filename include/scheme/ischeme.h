#pragma once
#include <string>
#include <vector>
#include "core/variables.h"
#include "riemann/iriemann_solver.h"

// Результат одного шага схемы
struct SchemeStepResult {
    int positivity_fixes;      // число замен п. 1.5
    int riemann_calls;         // число решений задачи Римана
    int flux_calls;            // число вычислений потока F(W)
    double dt_used;            // фактически использованный шаг по времени
};

// Интерфейс разностной схемы
class IScheme {
public:
    virtual ~IScheme() = default;

    virtual std::string name() const = 0;
    virtual void initialize(int n_cells, double gamma, double x_min, double x_max) = 0;
    virtual void setInitialData(const std::vector<PrimitiveVars>& cells) = 0;
    virtual SchemeStepResult step(double dt, const IRiemannSolver& riemann_solver) = 0;

    virtual std::vector<PrimitiveVars> getSolution() const = 0;
    virtual std::vector<ConservativeVars> getConservativeSolution() const = 0;

    virtual void resetStatistics() = 0;
    virtual void setBoundaryType(const std::string& type) { (void)type; }
    virtual int getTotalPositivityFixes() const = 0;
    virtual int getTotalRiemannCalls() const = 0;
    virtual int getTotalFluxCalls() const = 0;
    virtual double getReconTime()   const { return 0.0; }
    virtual double getRiemannTime() const { return 0.0; }
};
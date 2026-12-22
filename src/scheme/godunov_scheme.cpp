#include "scheme/godunov_scheme.h"
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include <algorithm>
#include <cmath>

void GodunovScheme::initialize(int n_cells, double gamma, double x_min, double x_max) {
    n_cells_ = n_cells;
    gamma_ = gamma;
    dx_ = (x_max - x_min) / n_cells;
    
    // Размер массива: n_cells + 4 (2 фиктивные слева, n основных, 2 фиктивные справа)
    cells_.resize(n_cells + 4);
}

void GodunovScheme::setInitialData(const std::vector<PrimitiveVars>& cells) {
    // cells — массив размера n_cells (без фиктивных)
    // Копируем в основные ячейки (индексы 2..n+1)
    for (int i = 0; i < n_cells_; ++i) {
        cells_[i + 2] = cells[i];
    }
    applyBoundaryConditions();
}

// CHECK: GODUNOV_STEP
SchemeStepResult GodunovScheme::step(double dt, const IRiemannSolver& riemann_solver) {
    SchemeStepResult result;
    result.positivity_fixes = 0;
    result.riemann_calls = 0;
    result.flux_calls = 0;
    result.dt_used = dt;
    
    // Вычисляем потоки на всех гранях (от i=1 до i=n+1, всего n+1 грань)
    // Грань i+1/2 находится между ячейками i и i+1
    // В нашей индексации: грань между cells[i+1] и cells[i+2] для i=0..n
    std::vector<ConservativeVars> fluxes(n_cells_ + 1);
    
    for (int i = 0; i <= n_cells_; ++i) {
        // Ячейки слева и справа от грани i+1/2
        const PrimitiveVars& W_L = cells_[i + 1];      // ячейка i (индекс i+1 в массиве)
        const PrimitiveVars& W_R = cells_[i + 2];      // ячейка i+1 (индекс i+2 в массиве)
        
        // Решаем задачу Римана
        RiemannResult res = riemann_solver.solve(W_L, W_R, gamma_);
        result.riemann_calls++;
        
        // Вычисляем поток Годунова
        fluxes[i] = riemannFlux(W_L, W_R, res, gamma_);
        result.flux_calls++;
    }
    
    // Консервативное обновление (формула 15.4)
    // Q_i^{n+1} = Q_i^n - (dt/dx) * (F_{i+1/2} - F_{i-1/2})
    for (int i = 0; i < n_cells_; ++i) {
        int cell_idx = i + 2;  // индекс основной ячейки в массиве
        
        // Текущие консервативные переменные
        ConservativeVars U_old = toConservative(cells_[cell_idx], gamma_);
        
        // Потоки: F_{i+1/2} = fluxes[i+1], F_{i-1/2} = fluxes[i]
        ConservativeVars U_new;
        U_new.rho   = U_old.rho   - (dt / dx_) * (fluxes[i + 1].rho   - fluxes[i].rho);
        U_new.rho_u = U_old.rho_u - (dt / dx_) * (fluxes[i + 1].rho_u - fluxes[i].rho_u);
        U_new.E     = U_old.E     - (dt / dx_) * (fluxes[i + 1].E     - fluxes[i].E);
        
        // Преобразуем обратно в примитивные для проверки положительности
        PrimitiveVars W_new = toPrimitive(U_new, gamma_);
        
        // Контроль положительности (п. 1.5)
        if (W_new.rho <= 0.0 || W_new.p <= 0.0 || 
            !std::isfinite(W_new.rho) || !std::isfinite(W_new.u) || !std::isfinite(W_new.p)) {
            // Замена: оставляем старое значение
            W_new = cells_[cell_idx];
            result.positivity_fixes++;
        }
        
        cells_[cell_idx] = W_new;
    }
    
    // Применяем граничные условия
    applyBoundaryConditions();
    
    // Обновляем суммарную статистику
    total_positivity_fixes_ += result.positivity_fixes;
    total_riemann_calls_ += result.riemann_calls;
    total_flux_calls_ += result.flux_calls;
    
    return result;
}

std::vector<PrimitiveVars> GodunovScheme::getSolution() const {
    // Возвращаем только основные ячейки (индексы 2..n+1)
    return std::vector<PrimitiveVars>(cells_.begin() + 2, cells_.begin() + n_cells_ + 2);
}

std::vector<ConservativeVars> GodunovScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> result(n_cells_);
    for (int i = 0; i < n_cells_; ++i) {
        result[i] = toConservative(cells_[i + 2], gamma_);
    }
    return result;
}

void GodunovScheme::resetStatistics() {
    total_positivity_fixes_ = 0;
    total_riemann_calls_ = 0;
    total_flux_calls_ = 0;
}

void GodunovScheme::applyBoundaryConditions() {
    if (boundary_type_ == "periodic") {
        cells_[0] = cells_[n_cells_];
        cells_[1] = cells_[n_cells_ + 1];
        cells_[n_cells_ + 2] = cells_[2];
        cells_[n_cells_ + 3] = cells_[3];
    } else {
        cells_[0] = cells_[2];
        cells_[1] = cells_[2];
        cells_[n_cells_ + 2] = cells_[n_cells_ + 1];
        cells_[n_cells_ + 3] = cells_[n_cells_ + 1];
    }
}
#include "scheme/godunov_kolgan_scheme.h"
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include "scheme/reconstruction.h"
#include <algorithm>
#include <cmath>

void GodunovKolganScheme::initialize(int n_cells, double gamma, double x_min, double x_max) {
    n_cells_ = n_cells;
    gamma_ = gamma;
    dx_ = (x_max - x_min) / n_cells;
    cells_.resize(n_cells + 4);  // 2 фиктивные слева, n основных, 2 фиктивные справа
}

void GodunovKolganScheme::setInitialData(const std::vector<PrimitiveVars>& cells) {
    for (int i = 0; i < n_cells_; ++i) {
        cells_[i + 2] = cells[i];
    }
    applyBoundaryConditions();
}

SchemeStepResult GodunovKolganScheme::step(double dt, const IRiemannSolver& riemann_solver) {
    SchemeStepResult result;
    result.positivity_fixes = 0;
    result.riemann_calls = 0;
    result.flux_calls = 0;
    result.dt_used = dt;
    
    // Шаг 1: Реконструкция на всех гранях
    // Для каждой грани i+1/2 (i=0..n) вычисляем W^L и W^R
    std::vector<PrimitiveVars> W_left(n_cells_ + 1);
    std::vector<PrimitiveVars> W_right(n_cells_ + 1);
    
    for (int i = 0; i <= n_cells_; ++i) {
        // Приращения для ячеек i и i+1 (в индексации массива: i+1 и i+2)
        Increments inc_i = computeIncrements(cells_, i + 1);
        Increments inc_ip1 = computeIncrements(cells_, i + 2);
        
        // Реконструкция на грани i+1/2
        reconstruct(cells_, i + 1, inc_i, inc_ip1, W_left[i], W_right[i]);
        
        // Проверка положительности (п. 1.5)
        if (W_left[i].rho <= 0 || W_left[i].p <= 0) {
            W_left[i] = cells_[i + 1];  // берём значение без приращения
            result.positivity_fixes++;
        }
        if (W_right[i].rho <= 0 || W_right[i].p <= 0) {
            W_right[i] = cells_[i + 2];  // берём значение без приращения
            result.positivity_fixes++;
        }
    }
    
    // Шаг 2: Вычисляем потоки на всех гранях через задачу Римана
    std::vector<ConservativeVars> fluxes(n_cells_ + 1);
    for (int i = 0; i <= n_cells_; ++i) {
        RiemannResult res = riemann_solver.solve(W_left[i], W_right[i], gamma_);
        result.riemann_calls++;
        
        fluxes[i] = riemannFlux(W_left[i], W_right[i], res, gamma_);
        result.flux_calls++;
    }
    
    // Шаг 3: Консервативное обновление (формула 15.4)
    for (int i = 0; i < n_cells_; ++i) {
        int cell_idx = i + 2;
        
        ConservativeVars U_old = toConservative(cells_[cell_idx], gamma_);
        ConservativeVars U_new;
        
        U_new.rho   = U_old.rho   - (dt / dx_) * (fluxes[i + 1].rho   - fluxes[i].rho);
        U_new.rho_u = U_old.rho_u - (dt / dx_) * (fluxes[i + 1].rho_u - fluxes[i].rho_u);
        U_new.E     = U_old.E     - (dt / dx_) * (fluxes[i + 1].E     - fluxes[i].E);
        
        PrimitiveVars W_new = toPrimitive(U_new, gamma_);
        
        // Контроль положительности
        if (W_new.rho <= 0.0 || W_new.p <= 0.0 || 
            !std::isfinite(W_new.rho) || !std::isfinite(W_new.u) || !std::isfinite(W_new.p)) {
            W_new = cells_[cell_idx];
            result.positivity_fixes++;
        }
        
        cells_[cell_idx] = W_new;
    }
    
    applyBoundaryConditions();
    
    total_positivity_fixes_ += result.positivity_fixes;
    total_riemann_calls_ += result.riemann_calls;
    total_flux_calls_ += result.flux_calls;
    
    return result;
}

std::vector<PrimitiveVars> GodunovKolganScheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin() + 2, cells_.begin() + n_cells_ + 2);
}

std::vector<ConservativeVars> GodunovKolganScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> result(n_cells_);
    for (int i = 0; i < n_cells_; ++i) {
        result[i] = toConservative(cells_[i + 2], gamma_);
    }
    return result;
}

void GodunovKolganScheme::resetStatistics() {
    total_positivity_fixes_ = 0;
    total_riemann_calls_ = 0;
    total_flux_calls_ = 0;
}

void GodunovKolganScheme::applyBoundaryConditions() {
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
#include "scheme/cross_scheme.h"
#include "core/variables.h"
#include "core/eos.h"
#include <cmath>
#include <algorithm>
#include <iostream>

void CrossScheme::initialize(int n_cells, double gamma, double x_min, double x_max) {
    n_cells_ = n_cells;
    gamma_ = gamma;
    dx_ = (x_max - x_min) / n_cells;
    x_min_ = x_min;
    
    // Лагранжева сетка: n_cells+1 узел, n_cells ячеек
    x_.assign(n_cells + 1, 0.0);
    u_.assign(n_cells + 1, 0.0);
    V_.assign(n_cells, 1.0);
    P_.assign(n_cells, 1.0);
    eps_.assign(n_cells, 1.0 / (gamma - 1.0));
    
    // Начальные координаты узлов
    for (int i = 0; i <= n_cells; ++i) {
        x_[i] = x_min + i * dx_;
    }
}

void CrossScheme::setInitialData(const std::vector<PrimitiveVars>& cells) {
    for (int j = 0; j < n_cells_; ++j) {
        V_[j] = 1.0 / cells[j].rho;
        P_[j] = cells[j].p;
        eps_[j] = cells[j].p / ((gamma_ - 1.0) * cells[j].rho);
    }
    
    // Скорость на узлах: интерполяция из центров
    u_[0] = cells[0].u;
    u_[n_cells_] = cells[n_cells_ - 1].u;
    for (int i = 1; i < n_cells_; ++i) {
        u_[i] = 0.5 * (cells[i - 1].u + cells[i].u);
    }
}

void CrossScheme::setAlphas(double a1, double a2, double a3, double a4, double a5) {
    alpha1_ = a1;
    alpha2_ = a2;
    alpha3_ = a3;
    alpha4_ = a4;
    alpha5_ = a5;
}

void CrossScheme::explicitStep(double tau) {
    // Сохраняем старое состояние
    std::vector<double> u_n = u_;
    std::vector<double> x_n = x_;
    std::vector<double> V_n = V_;
    std::vector<double> P_n = P_;
    std::vector<double> eps_n = eps_;
    
    // 1. Вычисляем искусственную вязкость Неймана-Рихтмайера (q)
    // Она включается только при сжатии (du < 0), т.е. на ударных волнах
    const double C_q = 1.5; // Стандартный коэффициент (обычно 1.5 - 2.0)
    std::vector<double> q_n(n_cells_, 0.0);
    for (int j = 0; j < n_cells_; ++j) {
        double du = u_n[j + 1] - u_n[j];
        if (du < 0.0) { // Сжатие
            double rho = 1.0 / V_n[j];
            q_n[j] = C_q * C_q * rho * du * du;
        }
    }
    
    // Эффективное давление для потоков
    std::vector<double> P_eff_n(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        P_eff_n[j] = P_n[j] + q_n[j];
    }

    // 2. u^{n+1} из градиента эффективного давления
    std::vector<double> u_new(n_cells_ + 1, 0.0);
    for (int i = 1; i < n_cells_; ++i) {
        double dP_eff = P_eff_n[i] - P_eff_n[i - 1];
        double h_avg = 0.5 * ((x_n[i] - x_n[i - 1]) + (x_n[i + 1] - x_n[i]));
        u_new[i] = u_n[i] - (tau / h_avg) * dP_eff;
    }
    // Граничные условия для скорости (свободный выход)
    u_new[0] = u_n[0];
    u_new[n_cells_] = u_n[n_cells_];
    
    // 3. x^{n+1} — координаты узлов
    std::vector<double> x_new(n_cells_ + 1);
    for (int i = 0; i <= n_cells_; ++i) {
        x_new[i] = x_n[i] + tau * u_new[i];
    }
    
    // 4. V^{n+1} — удельный объем через изменение размеров ячеек
    std::vector<double> V_new(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        double h_n = x_n[j + 1] - x_n[j];
        double h_np1 = x_new[j + 1] - x_new[j];
        V_new[j] = V_n[j] * (h_np1 / h_n);
        
        if (V_new[j] <= 0.0) {
            V_new[j] = V_n[j];
            total_positivity_fixes_++;
        }
    }
    
    // 5. eps^{n+1} — уравнение энергии с эффективным давлением
    std::vector<double> eps_new(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        double du = u_new[j + 1] - u_new[j];
        double h_n = x_n[j + 1] - x_n[j];
        // Используем P_eff для диссипации энергии на ударной волне
        eps_new[j] = eps_n[j] - (tau / h_n) * P_eff_n[j] * du;
        
        if (eps_new[j] <= 0.0) {
            eps_new[j] = eps_n[j] * 0.5;
            total_positivity_fixes_++;
        }
    }
    
    // 6. P^{n+1} из уравнения состояния: P = (gamma-1) * eps / V
    // (Обратите внимание: здесь P без q, так как q - это численный, а не физический член)
    std::vector<double> P_new(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        P_new[j] = (gamma_ - 1.0) * eps_new[j] / V_new[j];
        
        if (P_new[j] <= 0.0) {
            P_new[j] = P_n[j] * 0.5;
            total_positivity_fixes_++;
        }
    }
    
    // Обновляем состояние
    u_ = u_new;
    x_ = x_new;
    V_ = V_new;
    P_ = P_new;
    eps_ = eps_new;
}

SchemeStepResult CrossScheme::step(double dt, const IRiemannSolver& /*riemann_solver*/) {
    SchemeStepResult result;
    result.positivity_fixes = 0;
    result.riemann_calls = 0;
    result.flux_calls = 0;
    result.dt_used = dt;
    
    int old_fixes = total_positivity_fixes_;
    explicitStep(dt);
    result.positivity_fixes = total_positivity_fixes_ - old_fixes;
    
    // Проверка решения на NaN
    for (int j = 0; j < n_cells_; ++j) {
        if (std::isnan(V_[j]) || std::isnan(P_[j]) || std::isnan(eps_[j]) || std::isnan(u_[j])) {
            result.positivity_fixes = -1;  // сигнал краха
            std::cerr << "\n[cross_scheme] NaN detected at cell " << j << "\n";
            break;
        }
    }
    
    return result;
}

std::vector<PrimitiveVars> CrossScheme::getSolution() const {
    std::vector<PrimitiveVars> cells(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        cells[j].rho = 1.0 / V_[j];
        cells[j].u = 0.5 * (u_[j] + u_[j + 1]);
        cells[j].p = P_[j];
    }
    return cells;
}

std::vector<ConservativeVars> CrossScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> result(n_cells_);
    for (int j = 0; j < n_cells_; ++j) {
        double rho = 1.0 / V_[j];
        double u = 0.5 * (u_[j] + u_[j + 1]);
        double e = eps_[j];
        double E = rho * (0.5 * u * u + e);
        result[j] = {rho, rho * u, E};
    }
    return result;
}

void CrossScheme::resetStatistics() {
    total_positivity_fixes_ = 0;
}
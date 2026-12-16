#pragma once

#include <string>
#include <vector>
#include <map>
#include <cmath>

#include "core/variables.h"

// Конфиг ОДНОГО прогона: физика + параметры схемы.
// Не содержит путей к файлам и списка метрик — это уровень выше (task_runner).
struct RunConfig {
    std::string scheme_name;          // "godunov" | "godunov_kolgan" | "godunov_kolgan_rodionov"
    std::string initial_type;         // "riemann" | "smooth"
    double x_min = 0.0;
    double x_max = 1.0;
    double x0 = 0.5;
    double gamma = 1.4;
    double tout = 0.25;
    int    n_cells = 200;
    double cfl = 0.45;
    PrimitiveVars W_L = {1.0, 0.0, 1.0};
    PrimitiveVars W_R = {0.125, 0.0, 0.1};
    double rho_amp = 0.0;
    double u_const = 0.0;
    double p_const = 0.0;
    std::string boundary = "free_exit";   // "free_exit" | "periodic"
    int    newton_max_iter = 1000;
    double newton_tol = 1e-6;
    int    snapshot_every = 0;            // 0 = не писать эволюцию
    int    exact_quadrature = 16;         // точек квадратуры для усреднения точного решения
};

// Результат ОДНОГО прогона. Ничего не знает о файлах.
struct RunResult {
    bool   crashed = false;
    double crash_time = 0.0;
    int    crash_step = 0;

    double l1 = std::nan("");
    double tv_plus = std::nan("");
    double tv_num = std::nan("");
    double tv_exact = std::nan("");

    int positivity_fixes = 0;
    int riemann_calls = 0;
    int flux_calls = 0;
    int steps = 0;
    double time_s = 0.0;

    // Финальное численное решение (примитивные переменные, по ячейкам)
    std::vector<PrimitiveVars> solution;

    // Усреднённое по ячейкам точное решение (плотность) — для L1 и TV+
    std::vector<double> exact_averaged;

    // Снапшоты эволюции во времени (для части 6)
    struct Snapshot {
        int    step;
        double t;
        double tv;
        double rho_max;
        double rho_min;
        int    fixes_total;
    };
    std::vector<Snapshot> evolution;

    // Преобразование в map для удобной записи в CSV/JSON
    std::map<std::string, double> asMetrics() const;
};

// Единственная точка входа: прогнать схему по конфигу и вернуть результат.
// Точное решение считается внутри (через ExactRiemannSolver или аналитически для гладкого теста).
RunResult runOne(const RunConfig& cfg);
#include "runner/scheme_runner.h"

#include "scheme/scheme_factory.h"
#include "scheme/time_step.h"
#include "scheme/metrics.h"
#include "riemann/exact_solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>

// ============================================================================
// Генерация начальных данных
// ============================================================================

namespace {

std::vector<PrimitiveVars> generateInitialData(const RunConfig& cfg) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    std::vector<PrimitiveVars> cells(cfg.n_cells);
    const double PI = 3.14159265358979323846;

    if (cfg.initial_type == "smooth") {
        // Энтропийная волна: rho = 1 + amp * sin(2*pi*x), u = u_const, p = p_const
        // Начальные средние по ячейке считаются аналитически (интеграл sin по ячейке).
        for (int i = 0; i < cfg.n_cells; ++i) {
            const double x_left  = cfg.x_min + i * dx;
            const double x_right = x_left + dx;
            const double avg_sin = (std::cos(2.0 * PI * x_left)
                                  - std::cos(2.0 * PI * x_right))
                                 / (2.0 * PI * dx);
            cells[i].rho = 1.0 + cfg.rho_amp * avg_sin;
            cells[i].u   = cfg.u_const;
            cells[i].p   = cfg.p_const;
        }
    } else {
        // Задача Римана: разрыв в точке x0
        for (int i = 0; i < cfg.n_cells; ++i) {
            const double x = cfg.x_min + (i + 0.5) * dx;
            cells[i] = (x < cfg.x0) ? cfg.W_L : cfg.W_R;
        }
    }
    return cells;
}

} // namespace

// ============================================================================
// Основной прогон
// ============================================================================

RunResult runOne(const RunConfig& cfg) {
    RunResult out;
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;

    // Создаём схему и точный решатель
    auto scheme = createScheme(cfg.scheme_name);
    ExactRiemannSolver riemann_solver;
    riemann_solver.setMaxIterations(cfg.newton_max_iter);
    riemann_solver.setTolerance(cfg.newton_tol);

    // Инициализация схемы
    scheme->initialize(cfg.n_cells, cfg.gamma, cfg.x_min, cfg.x_max);
    scheme->setBoundaryType(cfg.boundary);   // ВАЖНО: без этого периодика не работает
    scheme->setInitialData(generateInitialData(cfg));

    // Цикл по времени
    double t = 0.0;
    int step = 0;
    const auto t_start = std::chrono::high_resolution_clock::now();

    while (t < cfg.tout) {
        // Шаг по времени по условию Куранта
        double dt = computeTimeStep(scheme->getSolution(), cfg.gamma, cfg.cfl, dx);
        if (t + dt > cfg.tout) {
            dt = cfg.tout - t;   // последний шаг укорачивается
        }

        scheme->step(dt, riemann_solver);
        t += dt;
        ++step;

        // Проверка положительности
        if (!checkPositivity(scheme->getSolution())) {
            out.crashed = true;
            out.crash_time = t;
            out.crash_step = step;
            break;
        }

        // Снапшот для части 6 (эволюция TV и амплитуды)
        if (cfg.snapshot_every > 0 && step % cfg.snapshot_every == 0) {
            auto sol = scheme->getSolution();
            RunResult::Snapshot s;
            s.step = step;
            s.t = t;
            s.tv = computeTV(sol);
            s.rho_max = sol[0].rho;
            s.rho_min = sol[0].rho;
            for (const auto& w : sol) {
                s.rho_max = std::max(s.rho_max, w.rho);
                s.rho_min = std::min(s.rho_min, w.rho);
            }
            s.fixes_total = scheme->getTotalPositivityFixes();
            out.evolution.push_back(s);
        }
    }

    const auto t_end = std::chrono::high_resolution_clock::now();
    out.time_s = std::chrono::duration<double>(t_end - t_start).count();
    out.steps = step;
    out.positivity_fixes = scheme->getTotalPositivityFixes();
    out.riemann_calls = scheme->getTotalRiemannCalls();
    out.flux_calls    = scheme->getTotalFluxCalls();
    out.solution      = scheme->getSolution();

    // Вычисление метрик (только если расчёт не разрушился)
    if (!out.crashed) {
        // Точное решение, усреднённое по ячейкам (квадратура)
        if (cfg.initial_type == "smooth") {
            out.exact_averaged = computeExactAveragedSmooth(
                cfg.n_cells, dx, cfg.x_min,
                cfg.rho_amp, cfg.u_const, cfg.tout);
        } else {
            out.exact_averaged = computeExactAveraged(
                riemann_solver, cfg.W_L, cfg.W_R, cfg.gamma, cfg.x0, cfg.tout,
                cfg.x_min, cfg.n_cells, dx, cfg.exact_quadrature);
        }

        // L1-ошибка по плотности (сравнение с усреднённым точным решением)
        out.l1 = computeL1FromAveraged(out.solution, out.exact_averaged);

        // Полная вариация и TV+
        out.tv_num   = computeTV(out.solution);
        out.tv_exact = computeTVFromAveraged(out.exact_averaged);
        out.tv_plus  = out.tv_num - out.tv_exact;
    }

    return out;
}

// ============================================================================
// Преобразование результатов в map (для записи в CSV/JSON)
// ============================================================================

std::map<std::string, double> RunResult::asMetrics() const {
    return {
        {"crashed",          crashed ? 1.0 : 0.0},
        {"crash_time",       crash_time},
        {"crash_step",       static_cast<double>(crash_step)},
        {"l1",               l1},
        {"tv_plus",          tv_plus},
        {"tv_num",           tv_num},
        {"tv_exact",         tv_exact},
        {"positivity_fixes", static_cast<double>(positivity_fixes)},
        {"riemann_calls",    static_cast<double>(riemann_calls)},
        {"flux_calls",       static_cast<double>(flux_calls)},
        {"steps",            static_cast<double>(steps)},
        {"time_s",           time_s}
    };
}
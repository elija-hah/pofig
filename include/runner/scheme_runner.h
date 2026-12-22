#pragma once

#include <string>
#include <vector>
#include <map>
#include <cmath>

#include "core/variables.h"
#include "scheme/maccormack_scalar.h"

// Конфиг ОДНОГО прогона: физика + параметры схемы.
struct RunConfig {
    std::string scheme_name;          // "godunov" | "godunov_kolgan" | "godunov_kolgan_rodionov" | "eno3"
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

    // НОВОЕ для ENO-3:
    std::string riemann_solver = "exact";      // "exact" | "hllc"
    std::string recon_vars = "characteristic"; // "characteristic" | "conservative" | "primitive"
    //для WENO
    std::string dt_mode = "cfl";  // "cfl" | "dx53"
    // для Мак-Кормака:
    double macc_kappa = 0.0;
    bool   macc_alternate = false;
    std::string recon_mode = "minmod";   // godunov|minmod|vanleer|semenov_s0|semenov_mm|semenov_vl|semenov_sim
    double adv_a = 1.0;                  // скорость переноса (скалярные тесты)
    std::string profile = "sin";         // sin|step|sin_step
    
    int    cfl_startup_steps = 0;
    double cfl_startup = 0.2;
};

// Результат ОДНОГО прогона. Ничего не знает о файлах.
struct RunResult {
    bool   crashed = false;
    double crash_time = 0.0;
    int    crash_step = 0;
    std::string error;                  // НОВОЕ: текст ошибки (пусто если нет)

    double l1 = std::nan("");
    double linf = std::nan("");
    double tv_plus = std::nan("");
    double tv_num = std::nan("");
    double tv_exact = std::nan("");

    int positivity_fixes = 0;
    int riemann_calls = 0;
    int flux_calls = 0;
    int steps = 0;
    double time_s = 0.0;

    // НОВОЕ для ENO-3:
    double recon_time = 0.0;
    double riemann_time = 0.0;
    std::vector<int> tmpl_left;         // номер шаблона ENO-3 на каждой грани (левое состояние)
    std::vector<int> tmpl_right;        // номер шаблона ENO-3 на каждой грани (правое состояние)

    std::vector<double> weights0;  // веса w0 левого состояния (WENO-5)
    std::vector<double> weights1;  // w1 (зарезервировано)
    std::vector<double> weights2;  // w2 (зарезервировано)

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
    std::vector<double> slopes;          // предельные наклоны (скалярные)
    int passes = 0;
    std::vector<double> u_scalar;        // скалярное решение
    double tv_growth = std::nan("");
    double mass0 = 0.0, mass1 = 0.0;
    double mom0  = 0.0, mom1  = 0.0;
    double energy0 = 0.0, energy1 = 0.0;

    double l1_sin2 = std::nan("");   // adv_sin2 (маска x>0.4), только для initial_type=="adv"
    double linf_sin2 = std::nan("");

    // Преобразование в map для удобной записи в CSV/JSON
    std::map<std::string, double> asMetrics() const;
};

// Единственная точка входа: прогнать схему по конфигу и вернуть результат.
RunResult runOne(const RunConfig& cfg);
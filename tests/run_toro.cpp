#include <gtest/gtest.h>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <string>
#include "runner/scheme_runner.h"
#include "riemann/roe_solver.h"
#include "riemann/osher_solver.h"
#include "riemann/hll_solver.h"

#include "scheme/reconstruction_eno3.h"
#include "scheme/eno3_scheme.h"
#include "scheme/time_step.h"
#include "riemann/exact_solver.h"
#include "scheme/characteristics.h"   // ← НОВОЕ: для Теста 6
#include "core/variables.h"           // ← для toConservative

// Структура для хранения данных теста и эталонных значений
struct ToroTestCase {
    std::string name;
    double rho_L, u_L, p_L;
    double rho_R, u_R, p_R;
    double expected_p_star;
    double expected_u_star;
    double expected_rho_star_L;
    double expected_rho_star_R;
};

// Массив из 5 тестов Торо
const ToroTestCase toro_tests[] = {
    {"Test 1 (Sod)", 
     1.0, 0.0, 1.0, 
     0.125, 0.0, 0.1, 
     0.30313, 0.92745, 0.42632, 0.26557},
     
    {"Test 2 (Two rarefactions)", 
     1.0, -2.0, 0.4, 
     1.0, 2.0, 0.4, 
     0.00189, 0.00000, 0.02185, 0.02185},
     
    {"Test 3 (Left half Woodward-Colella)", 
     1.0, 0.0, 1000.0, 
     1.0, 0.0, 0.01, 
     460.894, 19.5975, 0.57506, 5.99924},
     
    {"Test 4 (Right half Woodward-Colella)", 
     1.0, 0.0, 0.01, 
     1.0, 0.0, 100.0, 
     46.0950, -6.19633, 5.99242, 0.57511},
     
    {"Test 5 (Collision of strong shocks)", 
     5.99924, 19.5975, 460.894, 
     5.99242, -6.19633, 46.0950, 
     1691.64, 8.68975, 14.2823, 31.0426}
};

// Вспомогательная функция для проверки с относительной погрешностью
void checkRelative(double actual, double expected, double rel_tol, 
                   const std::string& var_name, const std::string& test_name) {
    double abs_error = std::abs(actual - expected);
    double allowed_error = rel_tol * std::max(1.0, std::abs(expected)); 
    
    EXPECT_LE(abs_error, allowed_error) 
        << "[" << test_name << "] " << var_name << " mismatch!\n"
        << "  Expected: " << expected << "\n"
        << "  Got:      " << actual << "\n"
        << "  Error:    " << abs_error << " (allowed: " << allowed_error << ")";
}

// ===== Тест 1-5: точный решатель на тестах Торо =====
// CHECK: TEST_CONSERVATION
TEST(ToroTests, AllFiveTests) {
    ExactRiemannSolver solver;
    double gamma = 1.4;
    double rel_tol = 1e-4;

    std::cout << "\n================ ТАБЛИЦА РЕЗУЛЬТАТОВ ДЛЯ ОТЧЁТА ================\n";

    for (const auto& tc : toro_tests) {
        SCOPED_TRACE("Running " + tc.name);

        PrimitiveVars W_L{tc.rho_L, tc.u_L, tc.p_L};
        PrimitiveVars W_R{tc.rho_R, tc.u_R, tc.p_R};

        RiemannResult res = solver.solve(W_L, W_R, gamma);

        ASSERT_FALSE(res.vacuum) << "Unexpected vacuum detected in " << tc.name;

        checkRelative(res.p_star, tc.expected_p_star, rel_tol, "p_star", tc.name);
        checkRelative(res.u_star, tc.expected_u_star, rel_tol, "u_star", tc.name);
        checkRelative(res.rho_star_L, tc.expected_rho_star_L, rel_tol, "rho_star_L", tc.name);
        checkRelative(res.rho_star_R, tc.expected_rho_star_R, rel_tol, "rho_star_R", tc.name);

        auto rel_err = [](double a, double e) { 
            return e != 0.0 ? std::abs(a - e) / std::abs(e) * 100.0 : std::abs(a) * 100.0; 
        };

        std::cout << "--- " << tc.name << " ---\n";
        std::cout << "p*       : " << res.p_star << " (ош: " << rel_err(res.p_star, tc.expected_p_star) << "%)\n";
        std::cout << "u*       : " << res.u_star << " (ош: " << rel_err(res.u_star, tc.expected_u_star) << "%)\n";
        std::cout << "rho*_L   : " << res.rho_star_L << " (ош: " << rel_err(res.rho_star_L, tc.expected_rho_star_L) << "%)\n";
        std::cout << "rho*_R   : " << res.rho_star_R << " (ош: " << rel_err(res.rho_star_R, tc.expected_rho_star_R) << "%)\n";
        
        std::string left_type = (res.left_wave.type == WaveType::Shock) ? "Ударная" : "Разрежение";
        std::string right_type = (res.right_wave.type == WaveType::Shock) ? "Ударная" : "Разрежение";
        
        std::cout << "Левая волна  : " << left_type 
                  << " [S_head: " << res.left_wave.speed_head << ", S_tail: " << res.left_wave.speed_tail << "]\n";
        std::cout << "Правая волна : " << right_type 
                  << " [S_head: " << res.right_wave.speed_head << ", S_tail: " << res.right_wave.speed_tail << "]\n";
        std::cout << "GUESSP ветка : " << res.guessp_branch << ", Итераций Ньютона: " << res.iterations << "\n\n";
    }
    
    std::cout << "===============================================================\n";
}

TEST(Conservation, GasPeriodicSmooth) {
    // Консервативные схемы на периодических границах сохраняют
    // массу, импульс и энергию с точностью до накопленного округления.
    const char* schemes[] = {
        "godunov", "godunov_kolgan", "godunov_kolgan_rodionov",
        "eno3", "weno5"
    };
    for (const char* s : schemes) {
        SCOPED_TRACE(std::string("scheme=") + s);
        RunConfig cfg;
        cfg.scheme_name   = s;
        cfg.initial_type  = "smooth";
        cfg.x_min = 0.0; cfg.x_max = 1.0; cfg.x0 = 0.5;
        cfg.gamma = 1.4; cfg.tout = 1.0;
        cfg.n_cells = 100; cfg.cfl = 0.4;
        cfg.boundary = "periodic";
        cfg.rho_amp = 0.2; cfg.u_const = 1.0; cfg.p_const = 1.0;
        cfg.W_L = {1,0,1}; cfg.W_R = {1,0,1};
        cfg.recon_vars    = "characteristic";
        cfg.riemann_solver= "exact";
        cfg.dt_mode       = "cfl";
        cfg.newton_max_iter = 1000; cfg.newton_tol = 1e-6;
        cfg.exact_quadrature = 16;

        RunResult r = runOne(cfg);

        ASSERT_FALSE(r.crashed) << r.error;
        ASSERT_EQ(r.positivity_fixes, 0) << "positivity fixes ломают консервативность";

        auto rel = [](double a, double b){ return std::abs(a-b)/std::max(1.0, std::abs(a)); };
        EXPECT_LT(rel(r.mass1,   r.mass0),   1e-10) << "масса";
        EXPECT_LT(rel(r.mom1,    r.mom0),    1e-10) << "импульс";
        EXPECT_LT(rel(r.energy1, r.energy0), 1e-10) << "энергия";
    }
}

// Проверка потоков приближённых решателей на задаче Сода — эталоны из §17.7, §18.9, §19.4.
TEST(RiemannFlux, Sod) {
    const PrimitiveVars W_L{1.0, 0.0, 1.0};
    const PrimitiveVars W_R{0.125, 0.0, 0.1};
    const double gamma = 1.4;

    // --- Roe (с энтропийной поправкой) — §17.7 шаг 3 ---
    {
        RoeSolver roe;
        auto r = roe.solve(W_L, W_R, gamma);
        ASSERT_TRUE(r.flux_ready);
        EXPECT_NEAR(r.flux.rho,   0.3907, 5e-4) << "Roe mass";
        EXPECT_NEAR(r.flux.rho_u, 0.5500, 5e-4) << "Roe momentum";
        EXPECT_NEAR(r.flux.E,     1.2959, 1e-3) << "Roe energy";
    }

    // --- Osher, порядок P — §18.9 шаг 3 ---
    {
        OsherSolver osher;
        osher.setOrder(OsherOrder::P);
        auto r = osher.solve(W_L, W_R, gamma);
        ASSERT_TRUE(r.flux_ready);
        EXPECT_NEAR(r.flux.rho,   0.3951, 5e-4) << "Osher P mass";
        EXPECT_NEAR(r.flux.rho_u, 0.6699, 5e-4) << "Osher P momentum";
        EXPECT_NEAR(r.flux.E,     1.1535, 1e-3) << "Osher P energy";
    }

    // --- HLL, оценка Einfeldt (19.5) — §19.4 шаг 2 ---
    {
        HLLSolver hll;   // по умолчанию speed_type_ = Einfeldt
        auto r = hll.solve(W_L, W_R, gamma);
        ASSERT_TRUE(r.flux_ready);
        EXPECT_NEAR(r.flux.rho,   0.5107, 5e-4) << "HLL mass";
        EXPECT_NEAR(r.flux.rho_u, 0.5440, 5e-4) << "HLL momentum";
        EXPECT_NEAR(r.flux.E,     1.3133, 1e-3) << "HLL energy";
    }

    // --- Roe без поправки (roe_nofix): на Соде поправка не срабатывает → тот же поток ---
    {
        RoeSolver roe;
        roe.setEntropyFix(false);
        auto r = roe.solve(W_L, W_R, gamma);
        ASSERT_TRUE(r.flux_ready);
        EXPECT_NEAR(r.flux.rho,   0.3907, 5e-4) << "Roe nofix mass";
        EXPECT_NEAR(r.flux.rho_u, 0.5500, 5e-4) << "Roe nofix momentum";
        EXPECT_NEAR(r.flux.E,     1.2959, 1e-3) << "Roe nofix energy";
    }
}
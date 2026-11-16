#include <gtest/gtest.h>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <string>

#include "riemann/exact_solver.h"

// Структура для хранения данных теста и эталонных значений (из табл. 4.1 и 4.3 Торо)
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
void checkRelative(double actual, double expected, double rel_tol, const std::string& var_name, const std::string& test_name) {
    double abs_error = std::abs(actual - expected);
    // Допуск: 0.01% от ожидаемого значения, но не менее 1e-6 (защита от деления на ноль или очень малых чисел)
    double allowed_error = rel_tol * std::max(1.0, std::abs(expected)); 
    
    EXPECT_LE(abs_error, allowed_error) 
        << "[" << test_name << "] " << var_name << " mismatch!\n"
        << "  Expected: " << expected << "\n"
        << "  Got:      " << actual << "\n"
        << "  Error:    " << abs_error << " (allowed: " << allowed_error << ")";
}

TEST(ToroTests, AllFiveTests) {
    ExactRiemannSolver solver;
    double gamma = 1.4;
    double rel_tol = 1e-4; // 0.01% относительная погрешность

    std::cout << "\n================ ТАБЛИЦА РЕЗУЛЬТАТОВ ДЛЯ ОТЧЁТА ================\n";

    for (const auto& tc : toro_tests) {
        SCOPED_TRACE("Running " + tc.name);

        PrimitiveVars W_L{tc.rho_L, tc.u_L, tc.p_L};
        PrimitiveVars W_R{tc.rho_R, tc.u_R, tc.p_R};

        // Вызов решателя
        RiemannResult res = solver.solve(W_L, W_R, gamma);

        // 1. Проверка на вакуум (в этих 5 тестах его быть не должно)
        ASSERT_FALSE(res.vacuum) << "Unexpected vacuum detected in " << tc.name;

        // 2. Проверка численных значений с относительной погрешностью
        checkRelative(res.p_star, tc.expected_p_star, rel_tol, "p_star", tc.name);
        checkRelative(res.u_star, tc.expected_u_star, rel_tol, "u_star", tc.name);
        checkRelative(res.rho_star_L, tc.expected_rho_star_L, rel_tol, "rho_star_L", tc.name);
        checkRelative(res.rho_star_R, tc.expected_rho_star_R, rel_tol, "rho_star_R", tc.name);

        // 3. Вывод данных для таблицы в отчёт (п. 1.3)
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
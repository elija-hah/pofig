#include "runner/scheme_runner.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>

using json = nlohmann::json;

// ./run_schemes config/tests/toro1.json godunov_kolgan 400 0.45
int main(int argc, char* argv[]) {
    if (argc < 5) {
        std::cerr << "Использование: ./run_schemes <test.json> <scheme> <N> <CFL>\n";
        return 1;
    }

    std::ifstream f(argv[1]);
    if (!f) {
        std::cerr << "Не удалось открыть: " << argv[1] << "\n";
        return 1;
    }
    json t = json::parse(f);

    RunConfig c;
    c.scheme_name = argv[2];
    c.n_cells     = std::atoi(argv[3]);
    c.cfl         = std::atof(argv[4]);

    c.initial_type = t.value("initial_type", "riemann");
    c.x_min  = t["domain"][0];
    c.x_max  = t["domain"][1];
    c.x0     = t.value("x0", 0.5);
    c.gamma  = t.value("gamma", 1.4);
    c.tout   = t["tout"];
    c.boundary = t.value("boundary", "free_exit");
    c.newton_max_iter = t.value("newton_max_iter", 1000);
    c.newton_tol      = t.value("newton_tol", 1e-6);

    if (c.initial_type == "smooth") {
        c.rho_amp = t.value("rho_amp", 0.2);
        c.u_const = t.value("u_const", 1.0);
        c.p_const = t.value("p_const", 1.0);
        c.W_L = {1.0, 0.0, 1.0};
        c.W_R = {1.0, 0.0, 1.0};
    } else {
        c.W_L = {t["W_L"]["rho"], t["W_L"]["u"], t["W_L"]["p"]};
        c.W_R = {t["W_R"]["rho"], t["W_R"]["u"], t["W_R"]["p"]};
    }

    RunResult r = runOne(c);

    std::cout << "Схема: " << c.scheme_name
              << "  N=" << c.n_cells
              << "  CFL=" << c.cfl << "\n";
    std::cout << "  шагов:        " << r.steps << "\n";
    std::cout << "  время, с:     " << r.time_s << "\n";
    std::cout << "  замен полож.: " << r.positivity_fixes << "\n";
    std::cout << "  Риман вызовов:" << r.riemann_calls << "\n";
    std::cout << "  поток вызовов:" << r.flux_calls << "\n";
    if (r.crashed) {
        std::cout << "  РАЗРУШЕНИЕ при t=" << r.crash_time
                  << " (шаг " << r.crash_step << ")\n";
    } else {
        std::cout << "  L1:           " << r.l1 << "\n";
        std::cout << "  TV+:          " << r.tv_plus << "\n";
    }

    // Опционально: dump решения в solution.csv рядом с текущей директорией
    if (argc >= 6) {
        std::ofstream out(argv[5]);
        double dx = (c.x_max - c.x_min) / c.n_cells;
        out << "x,rho,u,p\n";
        for (int i = 0; i < c.n_cells; ++i) {
            double x = c.x_min + (i + 0.5) * dx;
            out << x << "," << r.solution[i].rho << ","
                << r.solution[i].u << "," << r.solution[i].p << "\n";
        }
        std::cout << "  записано: " << argv[5] << "\n";
    }

    return 0;
}
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <filesystem>
#include <chrono>
#include <nlohmann/json.hpp>
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/exact_solver.h"
#include "scheme/ischeme.h"
#include "scheme/scheme_factory.h"
#include "scheme/time_step.h"
#include "scheme/metrics.h"

using json = nlohmann::json;

struct SchemeConfig {
    std::string name;
    std::string scheme;
    std::string initial_type;  // "riemann" или "smooth"
    double x_min, x_max;
    double x0;
    double gamma;
    double tout;
    int n_cells;
    double cfl;
    PrimitiveVars W_L;
    PrimitiveVars W_R;
    // Для гладкого теста
    double rho_amp;
    double u_const;
    double p_const;
    std::string boundary;
    int newton_max_iter;
    double newton_tol;
    
};

SchemeConfig readSchemeConfig(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось открыть файл: " + filename);
    }
    json config;
    file >> config;

    SchemeConfig cfg;
    cfg.name    = config.value("name", "unknown");
    cfg.scheme  = config.value("scheme", "godunov");
    cfg.x_min   = config["domain"][0];
    cfg.x_max   = config["domain"][1];
    cfg.gamma   = config.value("gamma", 1.4);
    cfg.tout    = config.value("tout", 0.25);
    cfg.n_cells = config["n_cells"];
    cfg.cfl     = config["cfl"];

    // Тип начальных условий
    cfg.initial_type = config.value("initial_type", "riemann");

    if (cfg.initial_type == "smooth") {
        // Гладкий тест: энтропийная волна
        cfg.x0 = 0.0;  // не используется
        cfg.rho_amp  = config.value("rho_amp", 0.2);
        cfg.u_const  = config.value("u_const", 1.0);
        cfg.p_const  = config.value("p_const", 1.0);
        cfg.boundary = config.value("boundary", "periodic");
        cfg.W_L = {1.0, 0.0, 1.0};  // заглушки
        cfg.W_R = {1.0, 0.0, 1.0};
    } else {
        // Задача Римана (ступенчатые НУ)
        cfg.x0 = config.value("x0", 0.5);
        cfg.W_L = {
            config["W_L"]["rho"],
            config["W_L"]["u"],
            config["W_L"]["p"]
        };
        cfg.W_R = {
            config["W_R"]["rho"],
            config["W_R"]["u"],
            config["W_R"]["p"]
        };
        cfg.rho_amp = 0.0;
        cfg.u_const = 0.0;
        cfg.p_const = 0.0;
        cfg.boundary = "free_exit";
    }

    cfg.newton_max_iter = config.value("newton_max_iter", 1000);
    cfg.newton_tol      = config.value("newton_tol", 1e-6);
    return cfg;
}

// Начальные данные
std::vector<PrimitiveVars> generateInitialData(const SchemeConfig& cfg) {
    double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    std::vector<PrimitiveVars> cells(cfg.n_cells);
    const double PI = 3.14159265358979323846;

    if (cfg.initial_type == "smooth") {
        // Энтропийная волна: rho = 1 + amp*sin(2*pi*x), u=1, p=1
        // Точное среднее по ячейке для sin(2*pi*x):
        // avg = (cos(2*pi*x_left) - cos(2*pi*x_right)) / (2*pi*dx)
        for (int i = 0; i < cfg.n_cells; ++i) {
            double x_left  = cfg.x_min + i * dx;
            double x_right = x_left + dx;
            double avg_sin = (std::cos(2.0 * PI * x_left)
                            - std::cos(2.0 * PI * x_right))
                            / (2.0 * PI * dx);
            cells[i].rho = 1.0 + cfg.rho_amp * avg_sin;
            cells[i].u   = cfg.u_const;
            cells[i].p   = cfg.p_const;
        }
    } else {
        // Ступенчатый профиль (задача Римана)
        for (int i = 0; i < cfg.n_cells; ++i) {
            double x = cfg.x_min + (i + 0.5) * dx;
            cells[i] = (x < cfg.x0) ? cfg.W_L : cfg.W_R;
        }
    }
    return cells;
}

void runScheme(const std::string& config_file) {
    std::cout << "Запуск схемы: " << config_file << "\n";
    SchemeConfig cfg = readSchemeConfig(config_file);
    double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;

    auto scheme = createScheme(cfg.scheme);
    
    ExactRiemannSolver riemann_solver;
    riemann_solver.setMaxIterations(cfg.newton_max_iter);
    riemann_solver.setTolerance(cfg.newton_tol);

    scheme->initialize(cfg.n_cells, cfg.gamma, cfg.x_min, cfg.x_max);
    scheme->setBoundaryType(cfg.boundary);

    // Устанавливаем тип граничных условий (если метод есть)
    // (работает только если ischeme.h и схемы были пропатчены)
    // scheme->setBoundaryType(cfg.boundary);  // раскомментируйте после патча схем

    scheme->setInitialData(generateInitialData(cfg));

    std::cout << "  Схема: " << scheme->name() << "\n";
    std::cout << "  Тип НУ: " << cfg.initial_type << "\n";
    std::cout << "  N = " << cfg.n_cells << ", CFL = " << cfg.cfl << "\n";
    std::cout << "  dx = " << dx << "\n";

    double t = 0.0;
    int step_count = 0;
    auto start_time = std::chrono::high_resolution_clock::now();

    while (t < cfg.tout) {
        double dt = computeTimeStep(scheme->getSolution(), cfg.gamma, cfg.cfl, dx);
        if (t + dt > cfg.tout) dt = cfg.tout - t;

        auto result = scheme->step(dt, riemann_solver);

        if (!checkPositivity(scheme->getSolution())) {
            std::cerr << "  РАЗРУШЕНИЕ РАСЧЁТА при t = " << t
                      << " (шаг " << step_count << ")\n";
            return;
        }
        t += dt;
        step_count++;
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(end_time - start_time).count();

    std::cout << "  Время счёта: " << elapsed << " с\n";
    std::cout << "  Число шагов: " << step_count << "\n";
    std::cout << "  Замен положительности: "
              << scheme->getTotalPositivityFixes() << "\n";
    std::cout << "  Решений задачи Римана: "
              << scheme->getTotalRiemannCalls() << "\n";
    std::cout << "  Вычислений потока: "
              << scheme->getTotalFluxCalls() << "\n";

    // L1 ошибка
    double error = 0.0;
    if (cfg.initial_type == "smooth") {
        const double PI = 3.14159265358979323846;
        auto sol = scheme->getSolution();
        for (int i = 0; i < cfg.n_cells; ++i) {
            double x_left  = cfg.x_min + i * dx;
            double x_right = x_left + dx;
            double phase_left  = 2.0 * PI * (x_left  - cfg.u_const * cfg.tout);
            double phase_right = 2.0 * PI * (x_right - cfg.u_const * cfg.tout);
            double avg_sin = (std::cos(phase_left) - std::cos(phase_right)) / (2.0 * PI * dx);
            double rho_exact = 1.0 + cfg.rho_amp * avg_sin;
            error += std::abs(sol[i].rho - rho_exact);
        }
        error /= cfg.n_cells;
    } else {
        error = computeL1Error(scheme->getSolution(), riemann_solver,
            cfg.W_L, cfg.W_R, cfg.gamma, cfg.x0, cfg.tout, 16);
    }
    std::cout << "  Ошибка L1: " << error << "\n";

    // Запись CSV
    std::string output_dir = "output/data/schemes/";
    std::filesystem::create_directories(output_dir);
    std::string csv_file = output_dir + cfg.name + "_" + cfg.scheme + ".csv";
    std::ofstream out(csv_file);
    if (!out.is_open()) {
        throw std::runtime_error("Не удалось создать файл: " + csv_file);
    }
    out << "x,rho,u,p\n";
    auto solution = scheme->getSolution();
    for (int i = 0; i < cfg.n_cells; ++i) {
        double x = cfg.x_min + (i + 0.5) * dx;
        out << x << "," << solution[i].rho << ","
            << solution[i].u << "," << solution[i].p << "\n";
    }
    std::cout << "  Записан: " << csv_file << "\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 1) {
            runScheme(argv[1]);
        } else {
            std::cout << "Использование: ./run_schemes <config.json>\n";
            return 1;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}
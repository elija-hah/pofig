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
    double x_min, x_max;
    double x0;
    double gamma;
    double tout;
    int n_cells;
    double cfl;
    PrimitiveVars W_L;
    PrimitiveVars W_R;
};

SchemeConfig readSchemeConfig(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось открыть файл: " + filename);
    }

    json config;
    file >> config;

    SchemeConfig cfg;
    cfg.name    = config["name"];
    cfg.scheme  = config["scheme"];
    cfg.x_min   = config["domain"][0];
    cfg.x_max   = config["domain"][1];
    cfg.x0      = config["x0"];
    cfg.gamma   = config["gamma"];
    cfg.tout    = config["tout"];
    cfg.n_cells = config["n_cells"];
    cfg.cfl     = config["cfl"];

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

    return cfg;
}

// Начальные данные: ступенчатый профиль
std::vector<PrimitiveVars> generateInitialData(const SchemeConfig& cfg) {
    double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    std::vector<PrimitiveVars> cells(cfg.n_cells);
    
    for (int i = 0; i < cfg.n_cells; ++i) {
        double x = cfg.x_min + (i + 0.5) * dx;  // центр ячейки
        cells[i] = (x < cfg.x0) ? cfg.W_L : cfg.W_R;
    }
    
    return cells;
}

void runScheme(const std::string& config_file) {
    std::cout << "Запуск схемы: " << config_file << "\n";
    
    SchemeConfig cfg = readSchemeConfig(config_file);
    double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    
    // Создаём схему и решатель
    auto scheme = createScheme(cfg.scheme);
    ExactRiemannSolver riemann_solver;
    
    // Инициализация
    scheme->initialize(cfg.n_cells, cfg.gamma, cfg.x_min, cfg.x_max);
    scheme->setInitialData(generateInitialData(cfg));
    
    std::cout << "  Схема: " << scheme->name() << "\n";
    std::cout << "  N = " << cfg.n_cells << ", CFL = " << cfg.cfl << "\n";
    std::cout << "  dx = " << dx << "\n";
    
    // Интегрирование по времени
    double t = 0.0;
    int step_count = 0;
    auto start_time = std::chrono::high_resolution_clock::now();
    
    while (t < cfg.tout) {
        // Вычисляем шаг по времени
        double dt = computeTimeStep(scheme->getSolution(), cfg.gamma, cfg.cfl, dx);
        
        // Укорачиваем последний шаг
        if (t + dt > cfg.tout) {
            dt = cfg.tout - t;
        }
        
        // Выполняем шаг
        auto result = scheme->step(dt, riemann_solver);
        
        // Проверяем разрушение
        if (!checkPositivity(scheme->getSolution())) {
            std::cerr << "  РАЗРУШЕНИЕ РАСЧЁТА при t = " << t 
                      << " (шаг " << step_count << ")\n";
            std::cerr << "  Замен положительности: " 
                      << scheme->getTotalPositivityFixes() << "\n";
            return;
        }
        
        t += dt;
        step_count++;
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(end_time - start_time).count();
    
    // Вывод статистики
    std::cout << "  Время счёта: " << elapsed << " с\n";
    std::cout << "  Число шагов: " << step_count << "\n";
    std::cout << "  Замен положительности: " << scheme->getTotalPositivityFixes() << "\n";
    std::cout << "  Решений задачи Римана: " << scheme->getTotalRiemannCalls() << "\n";
    std::cout << "  Вычислений потока: " << scheme->getTotalFluxCalls() << "\n";
    
    // Вычисляем ошибку L1
    double error = computeL1Error(scheme->getSolution(), riemann_solver,
                                   cfg.W_L, cfg.W_R, cfg.gamma, cfg.x0, cfg.tout, 16);
    std::cout << "  Ошибка L1: " << error << "\n";
    
    // Записываем решение в CSV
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
    
    std::cout << "  Записан: " << csv_file << "\n\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 1) {
            runScheme(argv[1]);
        } else {
            std::cout << "Использование: ./run_schemes <config.json>\n";
            std::cout << "Пример: ./run_schemes config/test1.json\n";
            return 1;
        }
        
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}
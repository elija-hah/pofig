#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <filesystem>

#include <nlohmann/json.hpp>

#include "core/variables.h"
#include "core/eos.h"
#include "riemann/exact_solver.h"
#include "riemann/wave_sampling.h"
#include "riemann/solver_factory.h"

using json = nlohmann::json;

struct TestConfig {
    std::string name;
    std::string solver;
    double x_min, x_max;
    double x0;
    double gamma;
    double tout;
    int n_samples;
    PrimitiveVars W_L;
    PrimitiveVars W_R;
};

TestConfig readConfig(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось открыть файл: " + filename);
    }

    json config;
    file >> config;

    TestConfig cfg;
    cfg.name = config["name"];
    cfg.solver = config["solver"];
    cfg.x_min = config["domain"][0];
    cfg.x_max = config["domain"][1];
    cfg.x0 = config["x0"];
    cfg.gamma = config["gamma"];
    cfg.tout = config["tout"];
    cfg.n_samples = config["n_samples"];

    auto solver = createSolver(cfg.solver);  
    RiemannResult res = solver->solve(cfg.W_L, cfg.W_R, cfg.gamma);
    std::cout << "  Решатель: " << solver->name() << "\n";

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

void writeCSV(const std::string& filename,
              const std::vector<double>& x_vals,
              const std::vector<PrimitiveVars>& solutions,
              double gamma) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось создать файл: " + filename);
    }

    file << "x,rho,u,p,e,a,s\n";

    for (size_t i = 0; i < x_vals.size(); ++i) {
        const auto& W = solutions[i];
        double e = internalEnergy(W.rho, W.p, gamma);
        double a = soundSpeed(W.rho, W.p, gamma);
        double s = W.p / std::pow(W.rho, gamma);

        file << x_vals[i] << ","
             << W.rho << ","
             << W.u << ","
             << W.p << ","
             << e << ","
             << a << ","
             << s << "\n";
    }
}

void writeWavesCSV(const std::string& filename,
                   const RiemannResult& res,
                   double x0, double tout) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось создать файл: " + filename);
    }

    file << "wave_type,side,speed_head,speed_tail,position_head,position_tail\n";

    auto writeWave = [&](const WaveInfo& wave, const std::string& side) {
        std::string type = (wave.type == WaveType::Shock) ? "shock" : "rarefaction";
        double pos_head = x0 + wave.speed_head * tout;
        double pos_tail = x0 + wave.speed_tail * tout;
        file << type << "," << side << ","
             << wave.speed_head << "," << wave.speed_tail << ","
             << pos_head << "," << pos_tail << "\n";
    };

    writeWave(res.left_wave, "left");
    writeWave(res.right_wave, "right");
}

void processTest(const std::string& config_file) {
    std::cout << "Обработка: " << config_file << "\n";

    TestConfig cfg = readConfig(config_file);

    ExactRiemannSolver solver;
    RiemannResult res = solver.solve(cfg.W_L, cfg.W_R, cfg.gamma);

    if (res.vacuum) {
        std::cout << "  Обнаружен вакуум! Пропуск.\n";
        return;
    }

    std::cout << "  p* = " << res.p_star << ", u* = " << res.u_star << "\n";
    std::cout << "  Итераций: " << res.iterations << ", GUESSP: " << res.guessp_branch << "\n";

    // Вычисляем диапазон S из domain и t_out
    double S_min = (cfg.x_min - cfg.x0) / cfg.tout;
    double S_max = (cfg.x_max - cfg.x0) / cfg.tout;

    std::cout << "  S ∈ [" << S_min << ", " << S_max << "]\n";

    std::vector<double> x_vals(cfg.n_samples);
    std::vector<PrimitiveVars> solutions(cfg.n_samples);

    double dS = (S_max - S_min) / (cfg.n_samples - 1);

    for (int i = 0; i < cfg.n_samples; ++i) {
        double S = S_min + i * dS;
        x_vals[i] = cfg.x0 + S * cfg.tout;  // x = x0 + S*t

        solutions[i] = sampleSolution(S, cfg.W_L, cfg.W_R, res, cfg.gamma);
    }

    std::string output_dir = "output/";
    std::filesystem::create_directories(output_dir);

    std::string csv_file = output_dir + cfg.name + ".csv";
    writeCSV(csv_file, x_vals, solutions, cfg.gamma);
    std::cout << "  Записан: " << csv_file << "\n";

    std::string waves_file = output_dir + cfg.name + "_waves.csv";
    writeWavesCSV(waves_file, res, cfg.x0, cfg.tout);
    std::cout << "  Записан: " << waves_file << "\n\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 1) {
            processTest(argv[1]);
        } else {
            std::cout << "Запуск всех тестов Торо...\n\n";
            for (int i = 1; i <= 5; ++i) {
                std::string config_file = "config/test" + std::to_string(i) + ".json";
                processTest(config_file);
            }
        }

        std::cout << "Готово! CSV-файлы записаны в папку output/\n";
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}
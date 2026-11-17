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
    int xt_nx;
    int xt_nt;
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
    cfg.name      = config["name"];
    cfg.solver    = config["solver"];
    cfg.x_min     = config["domain"][0];
    cfg.x_max     = config["domain"][1];
    cfg.x0        = config["x0"];
    cfg.gamma     = config["gamma"];
    cfg.tout      = config["tout"];
    cfg.n_samples = config["n_samples"];
    cfg.xt_nx     = config.value("xt_nx", 200);
    cfg.xt_nt     = config.value("xt_nt", 100);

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

    // Контактный разрыв со скоростью u*
    double pos_contact = x0 + res.u_star * tout;
    file << "contact,center,"
         << res.u_star << "," << res.u_star << ","
         << pos_contact << "," << pos_contact << "\n";
}

void generateXTData(const TestConfig& cfg, const RiemannResult& res) {
    int nx = cfg.xt_nx;
    int nt = cfg.xt_nt;

    std::string xt_dir = "output/data/xt/";
    std::filesystem::create_directories(xt_dir);

    std::string filename = xt_dir + cfg.name + "_xt.csv";
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось создать файл: " + filename);
    }

    file << "x,t,rho,u,p,e,a,s\n";

    double dx = (cfg.x_max - cfg.x_min) / (nx - 1);
    double dt = cfg.tout / (nt - 1);

    for (int j = 0; j < nt; ++j) {
        double t = j * dt;
        if (t < 1e-10) t = 1e-10;

        for (int i = 0; i < nx; ++i) {
            double x = cfg.x_min + i * dx;
            double S = (x - cfg.x0) / t;

            PrimitiveVars W = sampleSolution(S, cfg.W_L, cfg.W_R, res, cfg.gamma);
            double e = internalEnergy(W.rho, W.p, cfg.gamma);
            double a = soundSpeed(W.rho, W.p, cfg.gamma);
            double s = W.p / std::pow(W.rho, cfg.gamma);

            file << x << "," << t << ","
                 << W.rho << "," << W.u << "," << W.p << ","
                 << e << "," << a << "," << s << "\n";
        }
    }

    std::cout << "  Записан x-t данные: " << filename << " (" << nx << "x" << nt << ")\n";
}

void generatePUData(const TestConfig& cfg,
                    const RiemannResult& res,
                    const ExactRiemannSolver& solver) {
    std::string pu_dir = "output/data/pu/";
    std::filesystem::create_directories(pu_dir);

    // Получаем массив точек от решателя
    auto curve = solver.computePU(cfg.W_L, cfg.W_R, cfg.gamma, res);

    // 1. Сохраняем кривые
    std::string curves_file = pu_dir + cfg.name + "_pu_curves.csv";
    {
        std::ofstream f(curves_file);
        if (!f.is_open()) throw std::runtime_error("Не удалось создать " + curves_file);
        
        f << "p,u_left,u_right,left_type,right_type\n";
        for (const auto& pt : curve) {
            // Определяем тип волны для раскраски в Python
            std::string lt = (pt.p > cfg.W_L.p) ? "shock" : "rarefaction";
            std::string rt = (pt.p > cfg.W_R.p) ? "shock" : "rarefaction";
            f << pt.p << "," << pt.u_left << "," << pt.u_right
              << "," << lt << "," << rt << "\n";
        }
    }

    // 2. Сохраняем характерные точки для маркеров на графике
    std::string points_file = pu_dir + cfg.name + "_pu_points.csv";
    {
        std::ofstream f(points_file);
        if (!f.is_open()) throw std::runtime_error("Не удалось создать " + points_file);
        
        f << "name,p,u\n";
        f << "W_L,"    << cfg.W_L.p  << "," << cfg.W_L.u  << "\n";
        f << "W_R,"    << cfg.W_R.p  << "," << cfg.W_R.u  << "\n";
        f << "W_star," << res.p_star << "," << res.u_star << "\n";
    }

    std::cout << "  Записан p-u данные: " << curves_file << "\n";
}

void processTest(const std::string& config_file) {
    std::cout << "Обработка: " << config_file << "\n";

    TestConfig cfg = readConfig(config_file);

    auto solver = createSolver(cfg.solver);
    RiemannResult res = solver->solve(cfg.W_L, cfg.W_R, cfg.gamma);
    std::cout << "  Решатель: " << solver->name() << "\n";

    if (res.vacuum) {
        std::cout << "  Обнаружен вакуум! Пропуск.\n";
        return;
    }

    std::cout << "  p* = " << res.p_star << ", u* = " << res.u_star << "\n";
    std::cout << "  Итераций: " << res.iterations << ", GUESSP: " << res.guessp_branch << "\n";

    double S_min = (cfg.x_min - cfg.x0) / cfg.tout;
    double S_max = (cfg.x_max - cfg.x0) / cfg.tout;
    std::cout << "  S ∈ [" << S_min << ", " << S_max << "]\n";

    std::vector<double> x_vals(cfg.n_samples);
    std::vector<PrimitiveVars> solutions(cfg.n_samples);
    double dS = (S_max - S_min) / (cfg.n_samples - 1);

    for (int i = 0; i < cfg.n_samples; ++i) {
        double S = S_min + i * dS;
        x_vals[i] = cfg.x0 + S * cfg.tout;
        solutions[i] = sampleSolution(S, cfg.W_L, cfg.W_R, res, cfg.gamma);
    }

    // 1. x-t данные
    generateXTData(cfg, res);

    // 2. Распределения (1D срез при t_out)
    std::string dist_dir = "output/data/distributions/";
    std::filesystem::create_directories(dist_dir);

    std::string csv_file = dist_dir + cfg.name + ".csv";
    writeCSV(csv_file, x_vals, solutions, cfg.gamma);
    std::cout << "  Записан: " << csv_file << "\n";

    std::string waves_file = dist_dir + cfg.name + "_waves.csv";
    writeWavesCSV(waves_file, res, cfg.x0, cfg.tout);
    std::cout << "  Записан: " << waves_file << "\n";

    // 3. p-u данные — только для точного решателя
    if (cfg.solver == "exact") {
        ExactRiemannSolver exact_solver;
        generatePUData(cfg, res, exact_solver);
    }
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

        std::cout << "Готово! Данные записаны в папку output/data/\n";
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}
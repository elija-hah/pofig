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
    int newton_max_iter;
    double newton_tol;
};

TestConfig readConfig(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Не удалось открыть файл: " + filename);
    }

    json config;
    file >> config;

    TestConfig cfg;
    cfg.name   = config.value("name", "unknown");
    cfg.solver = config.value("solver", "exact");   // НОВОЕ: дефолт "exact"
    cfg.x_min  = config["domain"][0];
    cfg.x_max  = config["domain"][1];
    cfg.x0     = config.value("x0", 0.5);
    cfg.gamma  = config.value("gamma", 1.4);
    cfg.tout   = config["tout"];

    // НОВОЕ: поля prac15 теперь опциональны (в новых тестах их нет)
    cfg.n_samples = config.value("n_samples", 1000);
    cfg.xt_nx     = config.value("xt_nx", 200);
    cfg.xt_nt     = config.value("xt_nt", 100);

    // НОВОЕ: поддержка поля initial_type (для гладких тестов — заглушка,
    // main.cpp работает только с задачей Римана, как и раньше)
    std::string initial_type = config.value("initial_type", "riemann");
    if (initial_type != "riemann") {
        std::cerr << "  Предупреждение: main.cpp поддерживает только initial_type=\"riemann\". "
                  << "Для гладких тестов используйте run_task.\n";
    }

    cfg.W_L = {
        config.value("W_L", json{{"rho",1.0},{"u",0.0},{"p",1.0}})["rho"].get<double>(),
        config.value("W_L", json{{"rho",1.0},{"u",0.0},{"p",1.0}})["u"].get<double>(),
        config.value("W_L", json{{"rho",1.0},{"u",0.0},{"p",1.0}})["p"].get<double>()
    };
    cfg.W_R = {
        config.value("W_R", json{{"rho",0.125},{"u",0.0},{"p",0.1}})["rho"].get<double>(),
        config.value("W_R", json{{"rho",0.125},{"u",0.0},{"p",0.1}})["u"].get<double>(),
        config.value("W_R", json{{"rho",0.125},{"u",0.0},{"p",0.1}})["p"].get<double>()
    };

    cfg.newton_max_iter = config.value("newton_max_iter", 1000);
    cfg.newton_tol      = config.value("newton_tol", 1e-6);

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

void generateXTData(const std::string& filename,
                 const TestConfig& cfg, const RiemannResult& res) {
    int nx = cfg.xt_nx;
    int nt = cfg.xt_nt;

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

void generatePUData(const std::string& dir,
                    const TestConfig& cfg,
                    const RiemannResult& res,
                    const ExactRiemannSolver& solver) {
    auto curve = solver.computePU(cfg.W_L, cfg.W_R, cfg.gamma, res);

    std::string curves_file = dir + "curves.csv";
    std::string points_file = dir + "points.csv";
    {
        std::ofstream f(curves_file);
        if (!f.is_open()) throw std::runtime_error("Не удалось создать " + curves_file);
        
        f << "p,u_left,u_right,left_type,right_type\n";
        for (const auto& pt : curve) {
            std::string lt = (pt.p > cfg.W_L.p) ? "shock" : "rarefaction";
            std::string rt = (pt.p > cfg.W_R.p) ? "shock" : "rarefaction";
            f << pt.p << "," << pt.u_left << "," << pt.u_right
              << "," << lt << "," << rt << "\n";
        }
    }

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

    std::ifstream file(config_file);
    json config;
    file >> config;
    // НОВОЕ: дефолт output_dir для новых конфигов (без поля output_dir)
    std::string output_dir = config.value("output_dir", "output/data/distributions/" + cfg.name + "/");

    std::filesystem::create_directories(output_dir);

    auto solver = createSolver(cfg.solver);

    if (auto* exact = dynamic_cast<ExactRiemannSolver*>(solver.get())) {
        exact->setMaxIterations(cfg.newton_max_iter);
        exact->setTolerance(cfg.newton_tol);
        std::cout << "  Параметры Ньютона: max_iter=" << cfg.newton_max_iter
                  << ", tol=" << cfg.newton_tol << "\n";
    }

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
    std::string xt_file = output_dir + "/xt.csv";
    generateXTData(xt_file, cfg, res);

    // 2. Распределения
    std::string csv_file = output_dir + "/distribution.csv";
    writeCSV(csv_file, x_vals, solutions, cfg.gamma);
    std::cout << "  Записан: " << csv_file << "\n";

    std::string waves_file = output_dir + "/waves.csv";
    writeWavesCSV(waves_file, res, cfg.x0, cfg.tout);
    std::cout << "  Записан: " << waves_file << "\n";

    // 3. p-u данные — только для точного решателя
    if (auto* exact = dynamic_cast<ExactRiemannSolver*>(solver.get())) {
        generatePUData(output_dir + "/", cfg, res, *exact);
    }
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 1) {
            processTest(argv[1]);
        } else {
            std::cout << "Запуск всех тестов Торо...\n\n";
            // НОВОЕ: пути к новым конфигам в config/tests/
            for (int i = 1; i <= 5; ++i) {
                std::string config_file = "config/tests/toro" + std::to_string(i) + ".json";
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
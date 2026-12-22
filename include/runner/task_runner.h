#pragma once
#include <string>
#include <vector>
#include <map>
#include <nlohmann/json.hpp>

struct TaskConfig {
    std::string task;
    std::string output_dir;
    std::string metrics_csv = "metrics.csv";
    std::string output_mode = "flat_csv";   // "per_test" | "flat_csv"
    std::vector<std::string> tests, schemes;
    std::vector<int> N;
    std::vector<double> CFL;
    std::map<std::string, std::vector<double>> cfl_by_scheme;
    std::map<std::string, std::vector<double>> cfl_by_test;
    std::string save_solutions = "none";    // "none" | "all" | "on_crash"
    bool save_exact = false;                // per_test: писать exact.csv в папку теста
    int  exact_quadrature = 16;
    std::string recon_vars = "characteristic";
    std::string riemann_solver = "exact";
    std::vector<std::string> riemann_solvers = {"exact"};
    struct Run { std::string test, scheme, recon_mode; int N; double CFL; int snapshot_every;double macc_kappa = 1.0;};
    std::vector<Run> runs;
    std::string dt_mode = "cfl";
    std::vector<std::string> recon_mode = {"minmod"};
    std::vector<double> macc_kappa = {1.0};   // <-- было double, стал список
    bool macc_alternate = false;
    int    cfl_startup_steps = 0;
    double cfl_startup = 0.2;
};


TaskConfig readTaskConfig(const std::string& file);
int runTask(const TaskConfig& task, const std::string& config_root);
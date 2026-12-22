#include "runner/task_runner.h"
#include "runner/scheme_runner.h"
#include "core/eos.h"
#include "riemann/exact_solver.h"
#include "riemann/wave_sampling.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>

namespace fs = std::filesystem;
using json = nlohmann::json;

static std::string csv_quote(const std::string& s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string r = "\"";
    for (char c : s) { if (c == '"') r += "\"\""; else r += c; }
    r += "\"";
    return r;
}

static std::string fmt_cfl(double c) {
    char b[32];
    std::snprintf(b, sizeof(b), "%g", c);
    return b;
}

// save_solutions: "none" | "all" | "on_crash" | "N=<a,b,c>" (список N для сохранения)
static bool shouldSave(const TaskConfig& task, int n, bool crashed) {
    const std::string& s = task.save_solutions;
    if (s == "all") return true;
    if (s == "on_crash") return crashed;
    if (s == "none") return false;
    if (s.rfind("N=", 0) == 0) {
        std::stringstream ss(s.substr(2));
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            try { if (std::stoi(tok) == n) return true; } catch (...) {}
        }
    }
    return false;
}

static json loadTest(const std::string& root, const std::string& name) {
    std::ifstream f(root + "/tests/" + name + ".json");
    if (!f) throw std::runtime_error("Нет теста: " + name);
    return json::parse(f);
}

static RunConfig buildRunConfig(const json& t, const std::string& scheme,
                                int N, double cfl, int quad) {
    RunConfig c;
    c.scheme_name  = scheme;
    c.initial_type = t.value("initial_type", "riemann");
    c.x_min = t["domain"][0]; c.x_max = t["domain"][1];
    c.x0 = t.value("x0", 0.5);
    c.gamma = t.value("gamma", 1.4);
    c.tout = t["tout"];
    c.n_cells = N; c.cfl = cfl;
    c.boundary = t.value("boundary", "free_exit");
    c.exact_quadrature = quad;
    c.riemann_solver = t.value("riemann_solver","exact"); 
    c.recon_vars = t.value("recon_vars","characteristic");
    if (c.initial_type == "smooth") {
        c.rho_amp = t.value("rho_amp", 0.2);
        c.u_const = t.value("u_const", 1.0);
        c.p_const = t.value("p_const", 1.0);
        c.W_L = {1,0,1}; c.W_R = {1,0,1};
    } else if (c.initial_type == "recon_sin") {
        c.adv_a   = t.value("adv_a", 1.0);
        c.profile = t.value("profile", "sin");
        c.x0      = t.value("x0", 0.5);
        c.W_L = {1,0,1}; c.W_R = {1,0,1};
    } else if (c.initial_type == "adv" || c.initial_type == "adv_step" || c.initial_type == "adv_sin2") {
        c.initial_type = "adv";   // ← нормализация: профиль строится по "adv"
        c.adv_a   = t.value("adv_a", 1.0);
        c.profile = t.value("profile", "sin");
        c.x0      = t.value("x0", 0.5);
        c.W_L = {1,0,1}; c.W_R = {1,0,1};
    }
     else if (c.initial_type == "lin_sine" || c.initial_type == "hopf") {  // <-- НОВОЕ
        c.W_L = {1,0,1}; c.W_R = {1,0,1};  // заглушка, в скалярной ветке не используется
    } else {
        if (!t.contains("W_L") || !t.contains("W_R"))
            throw std::runtime_error("test '" + t.value("name","?") +
                "': нет W_L/W_R и неизвестный initial_type=" + c.initial_type);
        c.W_L = {t["W_L"]["rho"], t["W_L"]["u"], t["W_L"]["p"]};
        c.W_R = {t["W_R"]["rho"], t["W_R"]["u"], t["W_R"]["p"]};
    }

    c.newton_max_iter = t.value("newton_max_iter", 1000);
    c.newton_tol      = t.value("newton_tol", 1e-6);
    c.dt_mode = t.value("dt_mode", "cfl");
    c.adv_a      = t.value("adv_a",1.0);
    c.profile    = t.value("profile","sin");
    c.macc_alternate= t.value("macc_alternate", false);
    return c;
}

static void writeSolutionCSV(const std::string& path, const RunResult& r, const RunConfig& c) {
    double dx = (c.x_max - c.x_min) / c.n_cells;
    if (r.solution.empty()) {                 // скалярная ветка: пишем u
        if (r.u_scalar.empty()) return;
        std::ofstream out(path);
        out << "x,u\n";
        for (int i = 0; i < c.n_cells; ++i)
            out << c.x_min + (i + 0.5) * dx << "," << r.u_scalar[i] << "\n";
        return;
    }
    std::ofstream out(path);
    out << "x,rho,u,p,e\n";
    for (int i = 0; i < c.n_cells; ++i) {
        double x = c.x_min + (i + 0.5) * dx;
        out << x << "," << r.solution[i].rho << "," << r.solution[i].u << ","
            << r.solution[i].p << ","
            << internalEnergy(r.solution[i].rho, r.solution[i].p, c.gamma) << "\n";
    }
}

static void writeTemplatesCSV(const std::string& path, const RunResult& r, const RunConfig& c) {
    if (r.tmpl_left.empty()) return;
    std::ofstream tf(path);
    double dx = (c.x_max - c.x_min) / c.n_cells;
    tf << "x,tmpl_left,tmpl_right\n";
    for (int m = 0; m < (int)r.tmpl_left.size(); ++m) {
        tf << c.x_min + m * dx << "," << r.tmpl_left[m] << "," << r.tmpl_right[m] << "\n";
    }
}

static void writeWeightsCSV(const std::string& path, const RunResult& r, const RunConfig& c) {
    if (r.weights0.empty()) return;
    std::ofstream wf(path);
    double dx = (c.x_max - c.x_min) / c.n_cells;
    wf << "x,w0,w1,w2\n";
    for (int m = 0; m < (int)r.weights0.size(); ++m) {
        double w1 = (m < (int)r.weights1.size()) ? r.weights1[m] : 0.0;
        double w2 = (m < (int)r.weights2.size()) ? r.weights2[m] : 0.0;
        wf << c.x_min + m * dx << "," << r.weights0[m] << "," << w1 << "," << w2 << "\n";
    }
}

static void writeSlopesCSV(const std::string& path, const RunResult& r, const RunConfig& c) {
    if (r.slopes.empty() && r.u_scalar.empty()) return;
    std::ofstream sf(path);
    double dx = (c.x_max - c.x_min) / c.n_cells;
    sf << "x,u,s\n";
    for (int i = 0; i < c.n_cells; ++i) {
        double x = c.x_min + (i + 0.5) * dx;
        double u = (i < (int)r.u_scalar.size()) ? r.u_scalar[i] : 0.0;
        double s = (i < (int)r.slopes.size()) ? r.slopes[i] : 0.0;
        sf << x << "," << u << "," << s << "\n";
    }
}

static void writeExactCSV(const std::string& path, const RunConfig& c, int n_samples) {
    ExactRiemannSolver solver;
    solver.setMaxIterations(c.newton_max_iter);
    solver.setTolerance(c.newton_tol);
    RiemannResult res = solver.solve(c.W_L, c.W_R, c.gamma);
    double Smin = (c.x_min - c.x0) / c.tout;
    double Smax = (c.x_max - c.x0) / c.tout;
    double dS = (Smax - Smin) / (n_samples - 1);
    std::ofstream out(path);
    out << "x,rho,u,p,e,a,s\n";
    for (int i = 0; i < n_samples; ++i) {
        double S = Smin + i * dS, x = c.x0 + S * c.tout;
        PrimitiveVars W = sampleSolution(S, c.W_L, c.W_R, res, c.gamma);
        out << x << "," << W.rho << "," << W.u << "," << W.p << ","
            << internalEnergy(W.rho, W.p, c.gamma) << ","
            << soundSpeed(W.rho, W.p, c.gamma) << ","
            << W.p / std::pow(W.rho, c.gamma) << "\n";
    }
}

static void writeEvolutionCSV(const std::string& path, const RunResult& r) {
    std::ofstream evo(path);
    evo << "step,t,tv,rho_max,rho_min,fixes\n";
    for (auto& s : r.evolution)
        evo << s.step << "," << s.t << "," << s.tv << "," << s.rho_max
            << "," << s.rho_min << "," << s.fixes_total << "\n";
}

static json metricsJson(const RunResult& r) {
    return {
        {"crashed", r.crashed}, {"crash_time", r.crash_time}, {"crash_step", r.crash_step},
        {"l1", r.l1}, {"tv_plus", r.tv_plus}, {"tv_num", r.tv_num}, {"tv_exact", r.tv_exact},
        {"positivity_fixes", r.positivity_fixes}, {"riemann_calls", r.riemann_calls},
        {"flux_calls", r.flux_calls}, {"steps", r.steps}, {"time_s", r.time_s}
    };
}
// CHECK: INPUT_OPTIONS
static void applyInputOptions(TaskConfig& t, const json& j) {
    if (j.contains("cfl_by_scheme"))
        for (auto& [k, v] : j["cfl_by_scheme"].items())
            t.cfl_by_scheme[k] = v.get<std::vector<double>>();
    if (j.contains("cfl_by_test"))
        for (auto& [k, v] : j["cfl_by_test"].items())
            t.cfl_by_test[k] = v.get<std::vector<double>>();
    if (j.contains("macc_kappa")) {
        if (j["macc_kappa"].is_number()) t.macc_kappa = { j["macc_kappa"].get<double>() };
        else t.macc_kappa = j["macc_kappa"].get<std::vector<double>>();
    } else t.macc_kappa = {1.0};
    t.recon_vars = j.value("recon_vars", "characteristic");
    if (j.contains("recon_mode")) {
        if (j["recon_mode"].is_string()) t.recon_mode = { j["recon_mode"].get<std::string>() };
        else t.recon_mode = j["recon_mode"].get<std::vector<std::string>>();
    } else t.recon_mode = {"minmod"};
    t.macc_alternate   = j.value("macc_alternate", false);
    t.save_solutions   = j.value("save_solutions", "none");
    t.save_exact       = j.value("save_exact", false);
    t.exact_quadrature = j.value("exact_quadrature", 16);
    t.dt_mode          = j.value("dt_mode", "cfl");
    t.cfl_startup_steps = j.value("cfl_startup_steps", 0);
    t.cfl_startup       = j.value("cfl_startup", 0.2);
    t.riemann_solver   = j.value("riemann_solver", "exact");
    if (j.contains("riemann_solvers"))
        t.riemann_solvers = j["riemann_solvers"].get<std::vector<std::string>>();
    else
        t.riemann_solvers = { t.riemann_solver };
}

// CHECK: INPUT_PARSE
TaskConfig readTaskConfig(const std::string& file) {
    std::ifstream f(file);
    if (!f) throw std::runtime_error("Не удалось открыть: " + file);
    json j; f >> j;
    TaskConfig t;
    t.task        = j.value("task", "task");
    t.output_dir  = j["output_dir"];
    t.metrics_csv = j.value("metrics_csv", "metrics.csv");
    t.output_mode = j.value("output_mode", "flat_csv");
    t.tests   = j.value("tests",   std::vector<std::string>{});
    t.schemes = j.value("schemes", std::vector<std::string>{});
    t.N       = j.value("N",       std::vector<int>{});
    t.CFL     = j.value("CFL",     std::vector<double>{});
    if (j.contains("runs"))
        for (auto& r : j["runs"])
            t.runs.push_back({r["test"], r["scheme"], r.value("recon_mode","minmod"),
                              r["N"], r["CFL"], r.value("snapshot_every",0),
                              r.value("macc_kappa",1.0)});
    applyInputOptions(t, j);
    return t;
}

int runTask(const TaskConfig& task, const std::string& config_root) {
    fs::create_directories(task.output_dir);

    std::ofstream csv;
    if (task.output_mode == "flat_csv") {
        csv.open(task.output_dir + "/" + task.metrics_csv);
        csv << "test,scheme,recon_mode,N,CFL,macc_kappa,crashed,l1,linf,tv_growth,passes,tv_plus,tv_exact,positivity_fixes,"
            "riemann_calls,flux_calls,steps,time_s,recon_time,riemann_time,error,flux,t_end\n";
    }

    struct Job { std::string test, scheme, recon_mode, rsolver; int N; double CFL; int snap; double kappa; };
    std::vector<Job> jobs;
    if (!task.runs.empty()) {
        for (auto& r : task.runs) jobs.push_back({r.test, r.scheme, r.recon_mode, 
            task.riemann_solver, r.N, r.CFL, r.snapshot_every, r.macc_kappa});
    } else {
        for (auto& rs : task.riemann_solvers)
            for (auto& t : task.tests) for (auto& s : task.schemes)
                for (auto& rm : task.recon_mode)
                    for (auto& k : task.macc_kappa) {
                        std::vector<double> cfls;
                        if (task.cfl_by_test.count(t))      cfls = task.cfl_by_test.at(t);
                        else if (task.cfl_by_scheme.count(s)) cfls = task.cfl_by_scheme.at(s);
                        else                                 cfls = task.CFL;
                        for (int N : task.N) for (double c : cfls) 
                            jobs.push_back({t, s, rm, rs, N, c, 0, k});  // ← добавлен rs
                    }
    }

    std::map<std::string, json> cache;
    auto getTest = [&](const std::string& n) -> json& {
        return cache.emplace(n, loadTest(config_root, n)).first->second;
    };

    std::map<std::string, json> per_test_metrics;
    std::set<std::string> exact_done;

    for (size_t k = 0; k < jobs.size(); ++k) {
        auto& j = jobs[k];
        RunConfig rc = buildRunConfig(getTest(j.test), j.scheme, j.N, j.CFL, task.exact_quadrature);
        rc.recon_vars = task.recon_vars;
        rc.riemann_solver = j.rsolver;
        rc.snapshot_every = j.snap;
        rc.dt_mode = task.dt_mode;   // <-- НОВОЕ
        rc.cfl_startup_steps = task.cfl_startup_steps;
        rc.cfl_startup       = task.cfl_startup;
        rc.recon_mode = j.recon_mode;
        rc.macc_kappa = j.kappa;
        rc.macc_alternate = task.macc_alternate;
        std::cout << "[" << (k + 1) << "/" << jobs.size() << "] " << j.test << " "
                  << j.scheme << " N=" << j.N << " CFL=" << j.CFL << std::flush;

        RunResult r = runOne(rc);
        std::cout << "  l1=" << r.l1 << (r.crashed ? "  CRASH" : "") << "\n";

        if (task.save_exact && !exact_done.count(j.test) && rc.initial_type != "smooth") {
            std::string edir;
            if (task.output_mode == "per_test")
                edir = task.output_dir + "/" + j.test + "/data";
            else
                edir = task.output_dir + "/" + j.test;
            fs::create_directories(edir);
            writeExactCSV(edir + "/exact.csv", rc, 1000);
            exact_done.insert(j.test);
        }

        if (task.output_mode == "flat_csv") {
            bool uses_solver = (j.scheme=="godunov" || j.scheme=="godunov_kolgan" ||
                                j.scheme=="godunov_kolgan_rodionov" || j.scheme=="semenov" ||
                                j.scheme=="eno3" || j.scheme=="weno5");
            std::string flux = uses_solver ? rc.riemann_solver : "none";
            auto writeRow = [&](const std::string& test_name, double l1v, double linfv) {
                csv << test_name << "," << j.scheme << "," << j.recon_mode << "," << j.N << ","
                    << j.CFL << "," << j.kappa << ","
                    << (r.crashed ? 1 : 0) << "," << l1v << "," << linfv << "," << r.tv_growth << ","
                    << r.passes << "," << r.tv_plus << "," << r.tv_exact
                    << "," << r.positivity_fixes << "," << r.riemann_calls << ","
                    << r.flux_calls << "," << r.steps << "," << r.time_s << ","
                    << r.recon_time << "," << r.riemann_time << ","
                    << csv_quote(r.error) << "," << flux << "," << rc.tout << "\n";
            };
            
            if (j.test == "adv") {
                writeRow("adv_step",  r.l1,     r.linf);
                writeRow("adv_sin2",  r.l1_sin2, r.linf_sin2);
            } else {
                writeRow(j.test, r.l1, r.linf);
            }
        } else {
            per_test_metrics[j.test][j.scheme] = metricsJson(r);
        }

        bool save = shouldSave(task, j.N, r.crashed);
        if (save) {
            std::string dir;
            if (task.output_mode == "per_test")
                dir = task.output_dir + "/" + j.test + "/data";
            else
                dir = task.output_dir + "/" + j.test + "/" + j.scheme
                    + "/N" + std::to_string(j.N) + "_CFL" + fmt_cfl(j.CFL)
                    + (std::fabs(j.kappa-1.0)>1e-9 ? "_k"+fmt_cfl(j.kappa) : "");
            fs::create_directories(dir);
            if (task.output_mode == "per_test")
                writeSolutionCSV(dir + "/" + j.scheme + ".csv", r, rc);
            else
                writeSolutionCSV(dir + "/solution.csv", r, rc);
            if (!r.evolution.empty()) writeEvolutionCSV(dir + "/evolution.csv", r);
            writeTemplatesCSV(dir + "/templates.csv", r, rc);
            writeWeightsCSV(dir + "/weights.csv", r, rc);
            writeSlopesCSV(dir + "/slopes.csv", r, rc);
        }
    }

    if (task.output_mode == "per_test") {
        for (auto& [test_name, m] : per_test_metrics) {
            std::string dir = task.output_dir + "/" + test_name + "/data";
            fs::create_directories(dir);
            std::ofstream mj(dir + "/metrics.json"); mj << m.dump(2) << "\n";
            std::ofstream md(dir + "/metadata.json");
            md << json{{"task", task.task}, {"test", test_name},
                       {"N", task.N}, {"CFL", task.CFL},
                       {"schemes", task.schemes}}.dump(2) << "\n";
        }
    }

    std::cout << "Готово: " << task.output_dir << "\n";
    return 0;
}
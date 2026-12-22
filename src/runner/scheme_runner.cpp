#include "runner/scheme_runner.h"

#include "riemann/exact_solver.h"
#include "riemann/solver_factory.h"
#include "riemann/hllc_solver.h"

#include "scheme/scheme_factory.h"
#include "scheme/time_step.h"
#include "scheme/metrics.h"
#include "scheme/eno3_scheme.h"
#include "scheme/weno5_scheme.h"
#include "scheme/advection_scheme.h"
#include "scheme/semenov_scheme.h"
#include "scheme/reconstruction_semenov.h"
#include "scheme/maccormack_scheme.h"
#include "scheme/maccormack_scalar.h"
#include "scheme/linear_advection.h"
#include "scheme/reconstruction_weno5.h"


#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>

// ============================================================================
// Генерация начальных данных
// ============================================================================

namespace {

std::vector<PrimitiveVars> generateInitialData(const RunConfig& cfg) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    std::vector<PrimitiveVars> cells(cfg.n_cells);
    const double PI = 3.14159265358979323846;

    if (cfg.initial_type == "smooth") {
        // Энтропийная волна: rho = 1 + amp * sin(2*pi*x), u = u_const, p = p_const
        // Начальные средние по ячейке считаются аналитически (интеграл sin по ячейке).
        for (int i = 0; i < cfg.n_cells; ++i) {
            const double x_left  = cfg.x_min + i * dx;
            const double x_right = x_left + dx;
            const double avg_sin = (std::cos(2.0 * PI * x_left)
                                  - std::cos(2.0 * PI * x_right))
                                 / (2.0 * PI * dx);
            cells[i].rho = 1.0 + cfg.rho_amp * avg_sin;
            cells[i].u   = cfg.u_const;
            cells[i].p   = cfg.p_const;
        }
    } else {
        // Задача Римана: разрыв в точке x0
        for (int i = 0; i < cfg.n_cells; ++i) {
            const double x = cfg.x_min + (i + 0.5) * dx;
            cells[i] = (x < cfg.x0) ? cfg.W_L : cfg.W_R;
        }
    }
    return cells;
}

}

// ============================================================================
// Ветка 1: advection (только recon_sin)
// ============================================================================

static std::string map_recon_to_scheme(const std::string& mode) {
    if (mode == "godunov")     return "upwind";
    if (mode == "minmod")      return "tvd_minmod";
    if (mode == "vanleer")     return "tvd_vanleer";
    if (mode == "semenov_s0")  return "upwind";
    if (mode == "semenov_mm")  return "tvd_minmod";
    if (mode == "semenov_vl")  return "tvd_vanleer";
    if (mode == "semenov_sim") return "tvd_minmod";
    return "upwind"; // fallback
}

static void runLinearAdvection(const RunConfig& cfg, RunResult& out);

static void runAdvectionReconSin(const RunConfig& cfg, RunResult& out) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    const double PI = 3.14159265358979323846;

    std::vector<double> u0(cfg.n_cells);
    for (int i = 0; i < cfg.n_cells; ++i) {
        double xl = cfg.x_min + i * dx, xr = xl + dx;
        if (cfg.profile == "step") {
            double lo = 0.1, hi = 0.35;
            double ov = std::max(0.0, std::min(hi, xr) - std::max(lo, xl));
            u0[i] = ov / dx;
        } else {
            double pl = 2 * PI * xl, pr = 2 * PI * xr;
            u0[i] = (std::cos(pl) - std::cos(pr)) / (2 * PI * dx);
        }
    }

    AdvectionScheme adv;
    adv.initialize(cfg.n_cells, cfg.adv_a, cfg.x_min, cfg.x_max);
    adv.setBoundaryType(cfg.boundary);
    adv.setReconMode(cfg.recon_mode);
    adv.setInitialData(u0);

    auto t0 = std::chrono::high_resolution_clock::now();

    if (cfg.initial_type == "recon_sin") {
        SlopeStart st = SlopeStart::Minmod;
        SlopeMode  md = SlopeMode::Sequential;
        bool no_limit = false;

        if (cfg.recon_mode == "godunov")   { st = SlopeStart::Zero;     no_limit = true; }
        else if (cfg.recon_mode == "minmod")   { st = SlopeStart::Minmod;   no_limit = true; }
        else if (cfg.recon_mode == "vanleer")  { st = SlopeStart::VanLeer;  no_limit = true; }
        else if (cfg.recon_mode == "third")    { st = SlopeStart::ThirdOrder; no_limit = true; }
        else if (cfg.recon_mode == "semenov_s0")  { st = SlopeStart::Zero; }
        else if (cfg.recon_mode == "semenov_mm")  { st = SlopeStart::Minmod; }
        else if (cfg.recon_mode == "semenov_vl")  { st = SlopeStart::VanLeer; }
        else if (cfg.recon_mode == "semenov_sim") { st = SlopeStart::Minmod; md = SlopeMode::Simultaneous; }

        SemenovSlopes r;
        if (no_limit) {
            r.s = initial_slopes_pub(u0, st, true);
            r.passes = 0;
        } else {
            r = semenov_slopes(u0, st, md, true);
        }

        double emax = 0;
        const int N_POINTS = 100;
        for (int i = 0; i < cfg.n_cells; ++i) {
            int im = (i - 1 + cfg.n_cells) % cfg.n_cells, ip = (i + 1) % cfg.n_cells;
            double dL = u0[i] - u0[im], dR = u0[ip] - u0[i];
            if (dL * dR <= 0) continue;

            double x_left = cfg.x_min + i * dx;
            double x_right = x_left + dx;
            double x_i = (x_left + x_right) / 2.0;

            for (int k = 0; k <= N_POINTS; ++k) {
                double x = x_left + k * (x_right - x_left) / N_POINTS;
                double p = u0[i] + r.s[i] * (x - x_i) / dx;
                double u = std::sin(2 * PI * x);
                emax = std::max(emax, std::fabs(p - u));
            }
        }
        out.l1 = emax;
        out.linf = emax;
        out.slopes = r.s;
        out.passes = r.passes;
        out.u_scalar = u0;
        out.time_s = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        out.steps = 0;
    } else if (cfg.initial_type == "adv" || cfg.initial_type == "adv_step" || cfg.initial_type == "adv_sin2") {
        // adv-тесты: AdvectionScheme с предельной реконструкцией Семёнова
        const double PI = 3.14159265358979323846;
        const double a = cfg.adv_a;
        const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;

        auto u0f = [&](double x) {
            double y = std::fmod(x - cfg.x_min, 1.0);
            if (y < 0) y += 1.0;
            if (y > 0.1 && y < 0.3) return 1.0;
            if (y >= 0.45 && y <= 0.95) {
                double s = std::sin(PI * (y - 0.45) / 0.5);
                return s * s;
            }
            return 0.0;
        };

        std::vector<double> u0(cfg.n_cells);
        for (int i = 0; i < cfg.n_cells; ++i)
            u0[i] = cellAverage(u0f, cfg.x_min + i * dx, cfg.x_min + (i + 1) * dx, 200);

        AdvectionScheme adv;
        adv.initialize(cfg.n_cells, a, cfg.x_min, cfg.x_max);
        adv.setBoundaryType(cfg.boundary);
        adv.setReconMode(cfg.recon_mode);
        adv.setInitialData(u0);

        auto t0 = std::chrono::high_resolution_clock::now();
        double dt = cfg.cfl * dx / std::fabs(a), t = 0.0;
        int st = 0;
        double tv_prev = computeTVScalar(u0), tvg = 0.0;

        while (t < cfg.tout - 1e-12) {
            if (t + dt > cfg.tout) dt = cfg.tout - t;
            adv.step(dt);
            t += dt;
            ++st;
            double tv = computeTVScalar(adv.getSolution());
            tvg = std::max(tvg, tv - tv_prev);
            tv_prev = tv;
        }

        out.u_scalar = adv.getSolution();
        out.tv_growth = tvg;
        out.steps = st;

        auto uex = [&](double x) { return u0f(x - a * cfg.tout); };
        std::vector<double> e(cfg.n_cells);
        for (int i = 0; i < cfg.n_cells; ++i)
            e[i] = cellAverage(uex, cfg.x_min + i * dx, cfg.x_min + (i + 1) * dx, 200);

        std::vector<char> m1(cfg.n_cells), m2(cfg.n_cells);
        for (int i = 0; i < cfg.n_cells; ++i) {
            double xc = cfg.x_min + (i + 0.5) * dx;
            m1[i] = (xc < 0.4);
            m2[i] = (xc > 0.4);
        }
        out.l1 = computeL1Masked(out.u_scalar, e, m1, dx);
        out.linf = computeLinfMasked(out.u_scalar, e, m1);
        out.l1_sin2 = computeL1Masked(out.u_scalar, e, m2, dx);
        out.linf_sin2 = computeLinfMasked(out.u_scalar, e, m2);

        out.time_s = std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - t0).count();
        return;
    } else {
        out.crashed = true;
        out.error = "advection: неизвестный initial_type=" + cfg.initial_type;
    }
}

// ============================================================================
// Ветка 2: линейные схемы переноса (раздел 2)
// ============================================================================

static void runLinearAdvection(const RunConfig& cfg, RunResult& out) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    const double PI = 3.14159265358979323846;
    const double a = cfg.adv_a;

    auto u0f = [&](double x) {
        double y = std::fmod(x - cfg.x_min, 1.0);
        if (y < 0) y += 1.0;
        if (cfg.initial_type == "lin_sine") return std::sin(2 * PI * y);
        if (cfg.initial_type == "adv") {
            if (y > 0.1 && y < 0.3) return 1.0;
            if (y >= 0.45 && y <= 0.95) {
                double s = std::sin(PI * (y - 0.45) / 0.5);
                return s * s;
            }
            return 0.0;
        }
        return 0.0;
    };

    std::vector<double> u0(cfg.n_cells);
    for (int i = 0; i < cfg.n_cells; ++i)
        u0[i] = cellAverage(u0f, cfg.x_min + i * dx, cfg.x_min + (i + 1) * dx, 200);

    LinearAdvectionScheme sch;
    sch.initialize(cfg.n_cells, a, cfg.x_min, cfg.x_max);
    sch.setScheme(cfg.scheme_name);
    sch.setBoundaryType(cfg.boundary);
    sch.setInitialData(u0);

    auto t0 = std::chrono::high_resolution_clock::now();
    double dt = cfg.cfl * dx / std::fabs(a), t = 0.0;
    int st = 0;
    double tv_prev = computeTVScalar(u0), tvg = 0.0;

    while (t < cfg.tout - 1e-12) {
        if (t + dt > cfg.tout) dt = cfg.tout - t;
        sch.step(dt);
        t += dt;
        ++st;
        double tv = computeTVScalar(sch.getSolution());
        tvg = std::max(tvg, tv - tv_prev);
        tv_prev = tv;
    }

    out.u_scalar = sch.getSolution();
    out.tv_growth = tvg;
    out.steps = st;

    auto uex = [&](double x) { return u0f(x - a * cfg.tout); };
    std::vector<double> e(cfg.n_cells);
    for (int i = 0; i < cfg.n_cells; ++i)
        e[i] = cellAverage(uex, cfg.x_min + i * dx, cfg.x_min + (i + 1) * dx, 200);

    if (cfg.initial_type == "adv") {
        std::vector<char> m1(cfg.n_cells), m2(cfg.n_cells);
        for (int i = 0; i < cfg.n_cells; ++i) {
            double xc = cfg.x_min + (i + 0.5) * dx;
            m1[i] = (xc < 0.4);
            m2[i] = (xc > 0.4);
        }
        out.l1 = computeL1Masked(out.u_scalar, e, m1, dx);
        out.linf = computeLinfMasked(out.u_scalar, e, m1);
        out.l1_sin2 = computeL1Masked(out.u_scalar, e, m2, dx);
        out.linf_sin2 = computeLinfMasked(out.u_scalar, e, m2);
    } else {
        out.l1 = computeL1Masked(out.u_scalar, e, std::vector<char>(cfg.n_cells, 1), dx);
        out.linf = computeLinfMasked(out.u_scalar, e, std::vector<char>(cfg.n_cells, 1));
    }

    out.time_s = std::chrono::duration<double>(
        std::chrono::high_resolution_clock::now() - t0).count();
}

// ============================================================================
// Ветка 3: скалярный Мак-Кормак (lin_sine, hopf)
// ============================================================================

static void runMaccormackScalar(const RunConfig& cfg, RunResult& out) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;
    const double PI = 3.14159265358979323846;

    std::vector<double> u0(cfg.n_cells);
    if (cfg.initial_type == "lin_sine") {
        for (int i = 0; i < cfg.n_cells; ++i) {
            double xl = cfg.x_min + i * dx, xr = xl + dx;
            double pl = 2 * PI * xl, pr = 2 * PI * xr;
            u0[i] = (std::cos(pl) - std::cos(pr)) / (2 * PI * dx);
        }
    } else if (cfg.initial_type == "hopf") {
        for (int i = 0; i < cfg.n_cells; ++i) {
            double x = cfg.x_min + (i + 0.5) * dx;
            u0[i] = 0.5 + 0.25 * std::sin(2 * PI * x);
        }
    }

    MaccormackScalar mc;
    mc.initialize(cfg.n_cells, 1.0, cfg.x_min, cfg.x_max);
    mc.setBoundaryType(cfg.boundary);
    mc.setFluxType(cfg.initial_type == "hopf" ? "hopf" : "linear");
    mc.setInitialData(u0);

    auto t0 = std::chrono::high_resolution_clock::now();
    double C = cfg.cfl, dt = C * dx / 1.0, tout = cfg.tout;
    double t = 0;
    int st = 0;

    while (t < tout - 1e-12) {
        mc.step(dt);
        t += dt;
        ++st;
    }

    out.u_scalar = mc.getSolution();

    std::vector<double> e(cfg.n_cells);
    if (cfg.initial_type == "lin_sine") {
        for (int i = 0; i < cfg.n_cells; ++i) {
            double xl = cfg.x_min + i * dx, xr = xl + dx;
            double pl = 2 * PI * (xl - tout), pr = 2 * PI * (xr - tout);
            e[i] = (std::cos(pl) - std::cos(pr)) / (2 * PI * dx);
        }
    } else if (cfg.initial_type == "hopf") {
        for (int i = 0; i < cfg.n_cells; ++i) {
            double x = cfg.x_min + (i + 0.5) * dx;
            double u = 0.5 + 0.25 * std::sin(2 * PI * x);
            for (int it = 0; it < 20; ++it) {
                double x0 = x - u * tout;
                double u0 = 0.5 + 0.25 * std::sin(2 * PI * x0);
                double du0 = 0.25 * 2 * PI * std::cos(2 * PI * x0);
                double f = u - u0;
                double df = 1 + tout * du0;
                if (std::fabs(df) < 1e-12) break;
                double du = f / df;
                u -= du;
                if (std::fabs(du) < 1e-10) break;
            }
            e[i] = u;
        }
    }

    double err = 0;
    for (int i = 0; i < cfg.n_cells; ++i) err += std::fabs(out.u_scalar[i] - e[i]);
    out.l1 = err / cfg.n_cells;
    out.linf = computeLinfScalar(out.u_scalar, e);
    out.steps = st;
    out.time_s = std::chrono::duration<double>(
        std::chrono::high_resolution_clock::now() - t0).count();
}

// ============================================================================
// Ветка 4: газовая динамика
// ============================================================================

static void runGas(const RunConfig& cfg, RunResult& out) {
    const double dx = (cfg.x_max - cfg.x_min) / cfg.n_cells;

    auto scheme = createScheme(cfg.scheme_name);
    if (cfg.scheme_name == "semenov") {
        if (auto* s = dynamic_cast<SemenovScheme*>(scheme.get()))
            s->setReconMode(cfg.recon_mode);
    }
    if (cfg.scheme_name == "maccormack") {
        if (auto* m = dynamic_cast<MaccormackScheme*>(scheme.get())) {
            m->setKappa(cfg.macc_kappa);
            m->setAlternate(cfg.macc_alternate);
        }
    }
    if (cfg.scheme_name == "eno3") {
        if (auto* e = dynamic_cast<ENO3Scheme*>(scheme.get()))
            e->setReconVars(parse_recon_vars(cfg.recon_vars));
    }

    // Решатель через фабрику (п.4.6)
    auto rsolver = createSolver(cfg.riemann_solver);
    rsolver->setNewtonParams(cfg.newton_max_iter, cfg.newton_tol);

    // Точный решатель для метрик
    ExactRiemannSolver exact_for_metrics;
    exact_for_metrics.setMaxIterations(cfg.newton_max_iter);
    exact_for_metrics.setTolerance(cfg.newton_tol);

    scheme->initialize(cfg.n_cells, cfg.gamma, cfg.x_min, cfg.x_max);
    scheme->setBoundaryType(cfg.boundary);
    scheme->setInitialData(generateInitialData(cfg));

    {
        auto U0 = scheme->getConservativeSolution();
        for (const auto& c : U0) {
            out.mass0 += c.rho;
            out.mom0 += c.rho_u;
            out.energy0 += c.E;
        }
        out.mass0 *= dx;
        out.mom0 *= dx;
        out.energy0 *= dx;
    }

    double t = 0.0;
    int step = 0;
    const auto t_start = std::chrono::high_resolution_clock::now();

    // cfl_startup: первые N шагов с меньшим CFL
    double cfl_current = cfg.cfl;
    int startup_steps = cfg.cfl_startup_steps;
    double cfl_startup = cfg.cfl_startup;

    try {
        while (t < cfg.tout) {
            double dt;
            if (step < startup_steps) {
                dt = computeTimeStep(scheme->getSolution(), cfg.gamma, cfl_startup, dx);
            } else {
                dt = computeTimeStep(scheme->getSolution(), cfg.gamma, cfl_current, dx);
            }

            if (!(dt > 0.0) || !std::isfinite(dt)) {
                out.crashed = true;
                out.crash_time = t;
                out.crash_step = step;
                out.error = "bad_dt";
                std::cerr << "\n[bad_dt] step=" << step << " t=" << t << " dt=" << dt << "\n";
                break;
            }

            if (t + dt > cfg.tout) dt = cfg.tout - t;
            if (dt <= 0.0) break;

            scheme->step(dt, *rsolver);
            t += dt;
            ++step;

            if (step > 200000) {
                out.crashed = true;
                out.error = "max_steps";
                out.crash_step = step;
                break;
            }

            if (!checkPositivity(scheme->getSolution())) {
                out.crashed = true;
                out.crash_time = t;
                out.crash_step = step;
                out.error = "positivity_violation";
                break;
            }

            if (cfg.snapshot_every > 0 && step % cfg.snapshot_every == 0) {
                auto sol = scheme->getSolution();
                RunResult::Snapshot s;
                s.step = step;
                s.t = t;
                s.tv = computeTV(sol);
                s.rho_max = s.rho_min = sol[0].rho;
                for (const auto& w : sol) {
                    s.rho_max = std::max(s.rho_max, w.rho);
                    s.rho_min = std::min(s.rho_min, w.rho);
                }
                s.fixes_total = scheme->getTotalPositivityFixes();
                out.evolution.push_back(s);
            }
        }
    } catch (const std::exception& e) {
        out.crashed = true;
        out.crash_time = t;
        out.crash_step = step;
        out.error = std::string("step: ") + e.what();
    }

    const auto t_end = std::chrono::high_resolution_clock::now();
    out.time_s = std::chrono::duration<double>(t_end - t_start).count();
    out.steps = step;
    out.positivity_fixes = scheme->getTotalPositivityFixes();
    out.riemann_calls = scheme->getTotalRiemannCalls();
    out.flux_calls = scheme->getTotalFluxCalls();
    out.recon_time = scheme->getReconTime();
    out.riemann_time = scheme->getRiemannTime();
    out.solution = scheme->getSolution();

    {
        auto U1 = scheme->getConservativeSolution();
        for (const auto& c : U1) {
            out.mass1 += c.rho;
            out.mom1 += c.rho_u;
            out.energy1 += c.E;
        }
        out.mass1 *= dx;
        out.mom1 *= dx;
        out.energy1 *= dx;
    }

    if (auto* e = dynamic_cast<ENO3Scheme*>(scheme.get())) {
        out.tmpl_left = e->getTemplatesLeft();
        out.tmpl_right = e->getTemplatesRight();
    }
    if (auto* w = dynamic_cast<WENO5Scheme*>(scheme.get())) {
        out.weights0 = w->getWeights0();
        out.weights1 = w->getWeights1();
        out.weights2 = w->getWeights2();
    }

    if (out.crashed) return;

    try {
        if (cfg.initial_type == "smooth") {
            out.exact_averaged = computeExactAveragedSmooth(
                cfg.n_cells, dx, cfg.x_min, cfg.rho_amp, cfg.u_const, cfg.tout);
        } else {
            out.exact_averaged = computeExactAveraged(
                exact_for_metrics, cfg.W_L, cfg.W_R, cfg.gamma, cfg.x0, cfg.tout,
                cfg.x_min, cfg.n_cells, dx, cfg.exact_quadrature);
        }
        out.l1 = computeL1FromAveraged(out.solution, out.exact_averaged);
        out.linf = computeLinfFromAveraged(out.solution, out.exact_averaged);
        out.tv_num = computeTV(out.solution);
        out.tv_exact = computeTVFromAveraged(out.exact_averaged);
        out.tv_plus = out.tv_num - out.tv_exact;
    } catch (const std::exception& e) {
        out.error = std::string("metrics: ") + e.what();
    }
}

// ============================================================================
// Основной прогон
// ============================================================================

RunResult runOne(const RunConfig& cfg) {
    RunResult out;

    static bool checked_semenov = false;
    if (!checked_semenov) { check_semenov_limit(); checked_semenov = true; }

    static bool checked_macc = false;
    if (!checked_macc) { check_maccormack_step(); check_maccormack_visc(); checked_macc = true; }

    static bool checked_weno = false;
    if (!checked_weno) { check_weno5_weights(); checked_weno = true; }

    if (cfg.scheme_name == "advection") {
        runAdvectionReconSin(cfg, out);
        return out;
    }
    if (LinearAdvectionScheme::isLinear(cfg.scheme_name)) {
        runLinearAdvection(cfg, out);
        return out;
    }
    if (cfg.scheme_name == "maccormack_scalar") {
        runMaccormackScalar(cfg, out);
        return out;
    }

    runGas(cfg, out);
    return out;
}

// ============================================================================
// Преобразование результатов в map
// ============================================================================

std::map<std::string, double> RunResult::asMetrics() const {
    return {
        {"crashed",          crashed ? 1.0 : 0.0},
        {"crash_time",       crash_time},
        {"crash_step",       static_cast<double>(crash_step)},
        {"l1",               l1},
        {"tv_plus",          tv_plus},
        {"tv_num",           tv_num},
        {"tv_exact",         tv_exact},
        {"positivity_fixes", static_cast<double>(positivity_fixes)},
        {"riemann_calls",    static_cast<double>(riemann_calls)},
        {"flux_calls",       static_cast<double>(flux_calls)},
        {"steps",            static_cast<double>(steps)},
        {"time_s",           time_s}
    };
}
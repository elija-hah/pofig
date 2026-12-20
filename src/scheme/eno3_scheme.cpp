#include "scheme/eno3_scheme.h"
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include <chrono>
#include <cmath>

// Нумерация массива cells_ (размер n+6):
//   фиктивные слева : 0, 1, 2
//   основные        : 3 .. n+2
//   фиктивные справа: n+3, n+4, n+5
// Грань m (0..n) лежит между массив-ячейками (m+2) и (m+3).

static constexpr double EPS_RHO = 1e-12;
static constexpr double EPS_P   = 1e-12;

void ENO3Scheme::initialize(int n, double gamma, double xmin, double xmax) {
    n_ = n; gamma_ = gamma; dx_ = (xmax - xmin) / n;
    cells_.assign(n + 6, {1.0, 0.0, 1.0});
    U0_.resize(n + 6); U1_.resize(n + 6); U2_.resize(n + 6);
    fluxes_.assign(n + 1, {0, 0, 0});
    tmpl_left_.assign(n + 1, 1); tmpl_right_.assign(n + 1, 1);
}

void ENO3Scheme::setInitialData(const std::vector<PrimitiveVars>& c) {
    for (int i = 0; i < n_; ++i) cells_[i + 3] = c[i];
    applyBoundary();
}

void ENO3Scheme::applyBoundary() {
    if (boundary_type_ == "periodic") {
        cells_[0]     = cells_[n_];
        cells_[1]     = cells_[n_ + 1];
        cells_[2]     = cells_[n_ + 2];
        cells_[n_ + 3] = cells_[3];
        cells_[n_ + 4] = cells_[4];
        cells_[n_ + 5] = cells_[5];
    } else {
        cells_[0] = cells_[1] = cells_[2] = cells_[3];
        cells_[n_ + 3] = cells_[n_ + 4] = cells_[n_ + 5] = cells_[n_ + 2];
    }
}

static PrimitiveVars limit_positive(const PrimitiveVars& Wrec,
                                    const PrimitiveVars& Wavg, double gamma) {
    if (!(Wavg.rho > 0 && Wavg.p > 0 && std::isfinite(Wavg.p))) return Wavg;
    if (!(std::isfinite(Wrec.rho) && std::isfinite(Wrec.u) && std::isfinite(Wrec.p)))
        return Wavg;
    ConservativeVars Ur = toConservative(Wrec, gamma);
    ConservativeVars Ua = toConservative(Wavg, gamma);
    const double rho_min = std::max(EPS_RHO, 1e-8 * Ua.rho);
    const double p_min   = std::max(EPS_P,   1e-8 * Wavg.p);
    auto p_of = [&](double t) {
        ConservativeVars U{Ua.rho+t*(Ur.rho-Ua.rho), Ua.rho_u+t*(Ur.rho_u-Ua.rho_u),
                           Ua.E+t*(Ur.E-Ua.E)};
        return toPrimitive(U, gamma).p;
    };
    double th = 1.0;
    if (Ur.rho < rho_min)
        th = std::min(th, (Ua.rho-rho_min)/std::max(1e-300, Ua.rho-Ur.rho));
    if (p_of(th) < p_min) {
        double lo=0.0, hi=th;
        for (int it=0; it<16; ++it){ double mid=0.5*(lo+hi); (p_of(mid)>=p_min)?lo=mid:hi=mid; }
        th = lo;
    }
    ConservativeVars U{Ua.rho+th*(Ur.rho-Ua.rho), Ua.rho_u+th*(Ur.rho_u-Ua.rho_u),
                       Ua.E+th*(Ur.E-Ua.E)};
    PrimitiveVars W = toPrimitive(U, gamma);
    return (W.rho>0 && W.p>0 && std::isfinite(W.p)) ? W : Wavg;
}

void ENO3Scheme::computeFluxes(const std::vector<PrimitiveVars>& cells,
                               const IRiemannSolver& solver, SchemeStepResult& res) {
    for (int m = 0; m <= n_; ++m) {
        auto t0 = std::chrono::high_resolution_clock::now();
        ENO3Face f = reconstruct_eno3(cells, m + 2, gamma_, recon_vars_);
        auto t1 = std::chrono::high_resolution_clock::now();
        recon_time_ += std::chrono::duration<double>(t1 - t0).count();

        // Страховка: если реконструкция дала nan/inf/отрицательное — откат к среднему ячейки
        if (!(f.W_left.rho > 0 && f.W_left.p > 0 && std::isfinite(f.W_left.p))) {
            f.W_left = limit_positive(f.W_left, cells[m + 2], gamma_); res.positivity_fixes++;
        }
        if (!(f.W_right.rho > 0 && f.W_right.p > 0 && std::isfinite(f.W_right.p))) {
            f.W_right = limit_positive(f.W_right, cells[m + 3], gamma_); res.positivity_fixes++;
        }
        tmpl_left_[m] = f.tmpl_left; tmpl_right_[m] = f.tmpl_right;

        auto t2 = std::chrono::high_resolution_clock::now();
        RiemannResult r = solver.solve(f.W_left, f.W_right, gamma_);
        res.riemann_calls++;
        fluxes_[m] = riemannFlux(f.W_left, f.W_right, r, gamma_);
        res.flux_calls++;
        riemann_time_ += std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - t2).count();
    }
}

// commit: конвертация консервативных стадий в примитивные, страховка от nan
static void commit(std::vector<ConservativeVars>& U,
                   std::vector<PrimitiveVars>& cells, double gamma,
                   int n, int& fixes) {
    for (int i = 0; i < n; ++i) {
        int c = i + 3;
        PrimitiveVars Wnew = toPrimitive(U[c], gamma);
        if (!(Wnew.rho > EPS_RHO && Wnew.p > EPS_P && std::isfinite(Wnew.p))) {
            cells[c] = cells[c];   // оставляем старое значение
            U[c]     = toConservative(cells[c], gamma);
            fixes++;
        } else {
            cells[c] = Wnew;
            U[c]     = toConservative(Wnew, gamma);
        }
    }
}

SchemeStepResult ENO3Scheme::step(double dt, const IRiemannSolver& solver) {
    SchemeStepResult res;
    res.positivity_fixes = res.riemann_calls = res.flux_calls = 0;
    res.dt_used = dt;
    const double k = dt / dx_;

    for (int i = 0; i < n_ + 6; ++i) U0_[i] = toConservative(cells_[i], gamma_);

    auto euler = [&](const std::vector<ConservativeVars>& Uin,
                     std::vector<ConservativeVars>& Uout) {
        computeFluxes(cells_, solver, res);
        for (int i = 0; i < n_; ++i) {
            int c = i + 3;
            Uout[c].rho   = Uin[c].rho   - k * (fluxes_[i + 1].rho   - fluxes_[i].rho);
            Uout[c].rho_u = Uin[c].rho_u - k * (fluxes_[i + 1].rho_u - fluxes_[i].rho_u);
            Uout[c].E     = Uin[c].E     - k * (fluxes_[i + 1].E     - fluxes_[i].E);
        }
    };

    // стадия 1: u(1) = u^n + dt L(u^n)
    euler(U0_, U1_);
    commit(U1_, cells_, gamma_, n_, res.positivity_fixes);
    applyBoundary();

    // стадия 2: u(2) = 3/4 u^n + 1/4 (u(1) + dt L(u(1)))
    computeFluxes(cells_, solver, res);
    for (int i = 0; i < n_; ++i) {
        int c = i + 3;
        U2_[c].rho   = 0.75 * U0_[c].rho   + 0.25 * (U1_[c].rho   - k * (fluxes_[i+1].rho   - fluxes_[i].rho));
        U2_[c].rho_u = 0.75 * U0_[c].rho_u + 0.25 * (U1_[c].rho_u - k * (fluxes_[i+1].rho_u - fluxes_[i].rho_u));
        U2_[c].E     = 0.75 * U0_[c].E     + 0.25 * (U1_[c].E     - k * (fluxes_[i+1].E     - fluxes_[i].E));
    }
    commit(U2_, cells_, gamma_, n_, res.positivity_fixes);
    applyBoundary();

    // стадия 3: u^{n+1} = 1/3 u^n + 2/3 (u(2) + dt L(u(2)))
    computeFluxes(cells_, solver, res);
    for (int i = 0; i < n_; ++i) {
        int c = i + 3;
        U0_[c].rho   = (1.0/3.0) * U0_[c].rho   + (2.0/3.0) * (U2_[c].rho   - k * (fluxes_[i+1].rho   - fluxes_[i].rho));
        U0_[c].rho_u = (1.0/3.0) * U0_[c].rho_u + (2.0/3.0) * (U2_[c].rho_u - k * (fluxes_[i+1].rho_u - fluxes_[i].rho_u));
        U0_[c].E     = (1.0/3.0) * U0_[c].E     + (2.0/3.0) * (U2_[c].E     - k * (fluxes_[i+1].E     - fluxes_[i].E));
    }
    commit(U0_, cells_, gamma_, n_, res.positivity_fixes);
    applyBoundary();

    total_fixes_ += res.positivity_fixes;
    total_riemann_ += res.riemann_calls;
    total_flux_ += res.flux_calls;
    return res;
}

std::vector<PrimitiveVars> ENO3Scheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin() + 3, cells_.begin() + n_ + 3);
}

std::vector<ConservativeVars> ENO3Scheme::getConservativeSolution() const {
    std::vector<ConservativeVars> r(n_);
    for (int i = 0; i < n_; ++i) r[i] = toConservative(cells_[i + 3], gamma_);
    return r;
}

void ENO3Scheme::resetStatistics() {
    total_fixes_ = total_riemann_ = total_flux_ = 0;
    recon_time_ = riemann_time_ = 0;
}
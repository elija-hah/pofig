#include "scheme/weno5_scheme.h"
#include "scheme/reconstruction_weno5.h"
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include <chrono>
#include <cmath>

static constexpr double EPS_RHO = 1e-12;
static constexpr double EPS_P   = 1e-12;

void WENO5Scheme::initialize(int n, double gamma, double xmin, double xmax) {
    n_ = n; gamma_ = gamma; dx_ = (xmax - xmin) / n;
    cells_.assign(n + 6, {1.0, 0.0, 1.0});
    U0_.resize(n + 6); U1_.resize(n + 6); U2_.resize(n + 6);
    fluxes_.assign(n + 1, {0, 0, 0});
    weights0_.assign(n + 1, 0.0);
    weights1_.assign(n + 1, 0.0);
    weights2_.assign(n + 1, 0.0);
}

void WENO5Scheme::setInitialData(const std::vector<PrimitiveVars>& c) {
    for (int i = 0; i < n_; ++i) cells_[i + 3] = c[i];
    applyBoundary();
}

void WENO5Scheme::applyBoundary() {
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

void WENO5Scheme::computeFluxes(const std::vector<PrimitiveVars>& cells,
                                const IRiemannSolver& solver, SchemeStepResult& res) {
    for (int m = 0; m <= n_; ++m) {
        auto t0 = std::chrono::high_resolution_clock::now();
        WENO5Face f = reconstruct_weno5(cells, m + 2, gamma_);
        auto t1 = std::chrono::high_resolution_clock::now();
        recon_time_ += std::chrono::duration<double>(t1 - t0).count();

        // Страховка (вторая линия обороны после поправки §22.7 в реконструкции)
        if (!(f.W_left.rho > 0 && f.W_left.p > 0 && std::isfinite(f.W_left.p))) {
            f.W_left = cells[m + 2]; res.positivity_fixes++;
        }
        if (!(f.W_right.rho > 0 && f.W_right.p > 0 && std::isfinite(f.W_right.p))) {
            f.W_right = cells[m + 3]; res.positivity_fixes++;
        }
        weights0_[m] = f.w0;
        weights1_[m] = f.w1;
        weights2_[m] = f.w2;

        auto t2 = std::chrono::high_resolution_clock::now();
        RiemannResult r = solver.solve(f.W_left, f.W_right, gamma_);
        res.riemann_calls++;
        fluxes_[m] = riemannFlux(f.W_left, f.W_right, r, gamma_);
        res.flux_calls++;
        riemann_time_ += std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - t2).count();
    }
}

static void commit(std::vector<ConservativeVars>& U,
                   std::vector<PrimitiveVars>& cells, double gamma,
                   int n, int& fixes) {
    for (int i = 0; i < n; ++i) {
        int c = i + 3;
        PrimitiveVars Wnew = toPrimitive(U[c], gamma);
        if (!(Wnew.rho > EPS_RHO && Wnew.p > EPS_P && std::isfinite(Wnew.p))) {
            cells[c] = cells[c];
            U[c]     = toConservative(cells[c], gamma);
            fixes++;
        } else {
            cells[c] = Wnew;
            U[c]     = toConservative(Wnew, gamma);
        }
    }
}

SchemeStepResult WENO5Scheme::step(double dt, const IRiemannSolver& solver) {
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

    // Стадия 1: u(1) = u^n + dt L(u^n)
    euler(U0_, U1_);
    commit(U1_, cells_, gamma_, n_, res.positivity_fixes);
    applyBoundary();

    // Стадия 2: u(2) = 3/4 u^n + 1/4 (u(1) + dt L(u(1)))
    computeFluxes(cells_, solver, res);
    for (int i = 0; i < n_; ++i) {
        int c = i + 3;
        U2_[c].rho   = 0.75 * U0_[c].rho   + 0.25 * (U1_[c].rho   - k * (fluxes_[i+1].rho   - fluxes_[i].rho));
        U2_[c].rho_u = 0.75 * U0_[c].rho_u + 0.25 * (U1_[c].rho_u - k * (fluxes_[i+1].rho_u - fluxes_[i].rho_u));
        U2_[c].E     = 0.75 * U0_[c].E     + 0.25 * (U1_[c].E     - k * (fluxes_[i+1].E     - fluxes_[i].E));
    }
    commit(U2_, cells_, gamma_, n_, res.positivity_fixes);
    applyBoundary();

    // Стадия 3: u^{n+1} = 1/3 u^n + 2/3 (u(2) + dt L(u(2)))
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

std::vector<PrimitiveVars> WENO5Scheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin() + 3, cells_.begin() + n_ + 3);
}

std::vector<ConservativeVars> WENO5Scheme::getConservativeSolution() const {
    std::vector<ConservativeVars> r(n_);
    for (int i = 0; i < n_; ++i) r[i] = toConservative(cells_[i + 3], gamma_);
    return r;
}

void WENO5Scheme::resetStatistics() {
    total_fixes_ = total_riemann_ = total_flux_ = 0;
    recon_time_ = riemann_time_ = 0;
}
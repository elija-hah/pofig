#include "scheme/godunov_kolgan_rodionov_scheme.h"
#include "core/variables.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include "scheme/reconstruction.h"
#include <algorithm>
#include <cmath>

void GodunovKolganRodionovScheme::initialize(int n_cells, double gamma, double x_min, double x_max) {
    n_cells_ = n_cells;
    gamma_ = gamma;
    dx_ = (x_max - x_min) / n_cells;
    cells_.resize(n_cells + 4);
    cells_half_.resize(n_cells + 4);
}

void GodunovKolganRodionovScheme::setInitialData(const std::vector<PrimitiveVars>& cells) {
    for (int i = 0; i < n_cells_; ++i) {
        cells_[i + 2] = cells[i];
    }
    applyBoundaryConditions();
}

SchemeStepResult GodunovKolganRodionovScheme::step(double dt, const IRiemannSolver& riemann_solver) {
    SchemeStepResult result;
    result.positivity_fixes = 0;
    result.riemann_calls = 0;
    result.flux_calls = 0;
    result.dt_used = dt;

    const int n = n_cells_;
    const int M = n + 1;            // число граней m = 1..n+1

    // ===== ЭТАП 1: приращения и реконструкция на слое n =====
    std::vector<Increments> inc(M + 2);          // inc[m], m = 1..n+2
    for (int m = 1; m <= n + 2; ++m)
        inc[m] = computeIncrements(cells_, m);

    std::vector<PrimitiveVars> Wl_n(M + 1), Wr_n(M + 1);   // индексы m=1..n+1
    for (int m = 1; m <= n + 1; ++m) {
        PrimitiveVars L, R;
        reconstruct(cells_, m, inc[m], inc[m + 1], L, R);
        if (L.rho <= 0.0 || L.p <= 0.0 || !std::isfinite(L.rho) || !std::isfinite(L.p))
            { L = cells_[m];     result.positivity_fixes++; }
        if (R.rho <= 0.0 || R.p <= 0.0 || !std::isfinite(R.rho) || !std::isfinite(R.p))
            { R = cells_[m + 1]; result.positivity_fixes++; }
        Wl_n[m] = L; Wr_n[m] = R;
    }

    // CHECK: GKR_PREDICTOR

    // ===== ЭТАП 2: предиктор (15а.15), потоки F(W) без задачи Римана =====
    std::vector<PrimitiveVars> Wt(cells_.size());
    for (int c = 2; c <= n + 1; ++c) {            // основная ячейка c
        ConservativeVars U_old = toConservative(cells_[c], gamma_);
        ConservativeVars F_right = computeFlux(Wl_n[c],     gamma_);   // грань m=c
        ConservativeVars F_left  = computeFlux(Wr_n[c - 1], gamma_);   // грань m=c-1
        ConservativeVars Ut;
        Ut.rho   = U_old.rho   - (dt / dx_) * (F_right.rho   - F_left.rho);
        Ut.rho_u = U_old.rho_u - (dt / dx_) * (F_right.rho_u - F_left.rho_u);
        Ut.E     = U_old.E     - (dt / dx_) * (F_right.E     - F_left.E);
        PrimitiveVars W = toPrimitive(Ut, gamma_);
        if (W.rho <= 0.0 || W.p <= 0.0 || !std::isfinite(W.rho) || !std::isfinite(W.p))
            { W = cells_[c]; result.positivity_fixes++; }
        Wt[c] = W;
    }
    if (boundary_type_ == "periodic") {
        Wt[0] = Wt[n_cells_];
        Wt[1] = Wt[n_cells_ + 1];
        Wt[n + 2] = Wt[2];
        Wt[n + 3] = Wt[3];
    } else {
        Wt[0] = Wt[1] = Wt[2];
        Wt[n + 2] = Wt[n + 3] = Wt[n + 1];
    }

    // ===== ЭТАП 3: промежуточные значения (15а.16) =====
    for (size_t i = 0; i < cells_.size(); ++i) {
        cells_half_[i].rho = 0.5 * (cells_[i].rho + Wt[i].rho);
        cells_half_[i].u   = 0.5 * (cells_[i].u   + Wt[i].u);
        cells_half_[i].p   = 0.5 * (cells_[i].p   + Wt[i].p);
    }

    // ===== ЭТАП 4: корректор (15а.17) + потоки Годунова =====
    std::vector<PrimitiveVars> Wl_h(M + 1), Wr_h(M + 1);
    for (int m = 1; m <= n + 1; ++m) {
        PrimitiveVars L, R;
        reconstruct(cells_half_, m, inc[m], inc[m + 1], L, R);   // те же inc слоя n
        if (L.rho <= 0.0 || L.p <= 0.0 || !std::isfinite(L.rho) || !std::isfinite(L.p))
            { L = cells_half_[m];     result.positivity_fixes++; }
        if (R.rho <= 0.0 || R.p <= 0.0 || !std::isfinite(R.rho) || !std::isfinite(R.p))
            { R = cells_half_[m + 1]; result.positivity_fixes++; }
        Wl_h[m] = L; Wr_h[m] = R;
    }

    std::vector<ConservativeVars> F(M + 1);
    for (int m = 1; m <= n + 1; ++m) {
        RiemannResult res = riemann_solver.solve(Wl_h[m], Wr_h[m], gamma_);
        result.riemann_calls++;
        F[m] = riemannFlux(Wl_h[m], Wr_h[m], res, gamma_);
        result.flux_calls++;
    }

    // ===== ЭТАП 5: консервативный шаг (15.4) =====
    for (int c = 2; c <= n + 1; ++c) {
        ConservativeVars U_old = toConservative(cells_[c], gamma_);
        ConservativeVars U_new;
        U_new.rho   = U_old.rho   - (dt / dx_) * (F[c].rho   - F[c - 1].rho);
        U_new.rho_u = U_old.rho_u - (dt / dx_) * (F[c].rho_u - F[c - 1].rho_u);
        U_new.E     = U_old.E     - (dt / dx_) * (F[c].E     - F[c - 1].E);
        PrimitiveVars W = toPrimitive(U_new, gamma_);
        if (W.rho <= 0.0 || W.p <= 0.0 || !std::isfinite(W.rho) || !std::isfinite(W.p))
            { W = cells_[c]; result.positivity_fixes++; }
        cells_[c] = W;
    }

    applyBoundaryConditions();

    total_positivity_fixes_ += result.positivity_fixes;
    total_riemann_calls_    += result.riemann_calls;
    total_flux_calls_       += result.flux_calls;
    return result;
}

std::vector<PrimitiveVars> GodunovKolganRodionovScheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin() + 2, cells_.begin() + n_cells_ + 2);
}

std::vector<ConservativeVars> GodunovKolganRodionovScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> result(n_cells_);
    for (int i = 0; i < n_cells_; ++i) {
        result[i] = toConservative(cells_[i + 2], gamma_);
    }
    return result;
}

void GodunovKolganRodionovScheme::resetStatistics() {
    total_positivity_fixes_ = 0;
    total_riemann_calls_ = 0;
    total_flux_calls_ = 0;
}

void GodunovKolganRodionovScheme::applyBoundaryConditions() {
    if (boundary_type_ == "periodic") {
        cells_[0] = cells_[n_cells_];
        cells_[1] = cells_[n_cells_ + 1];
        cells_[n_cells_ + 2] = cells_[2];
        cells_[n_cells_ + 3] = cells_[3];
    } else {
        cells_[0] = cells_[2];
        cells_[1] = cells_[2];
        cells_[n_cells_ + 2] = cells_[n_cells_ + 1];
        cells_[n_cells_ + 3] = cells_[n_cells_ + 1];
    }
}
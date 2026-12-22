#include "scheme/linear_advection.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

void LinearAdvectionScheme::initialize(int n, double a, double xmin, double xmax) {
    n_ = n; a_ = a; dx_ = (xmax - xmin) / n; u_.assign(n, 0.0);
}
void LinearAdvectionScheme::setScheme(const std::string& name) {
    if (!isLinear(name)) throw std::runtime_error("Неизвестная линейная схема: " + name);
    scheme_ = name;
}
bool LinearAdvectionScheme::isLinear(const std::string& name) {
    return name == "upwind" || name == "lax_friedrichs" || name == "lax_wendroff"
        || name == "beam_warming" || name == "tvd_minmod" || name == "tvd_vanleer"
        || name == "tvd_superbee" || name == "tvd_mc";
}

// ============================================================================
// Ограничители φ(θ) — §10 (формулы после теоремы 3)
// ============================================================================
static double phi_minmod(double th)   { return std::max(0.0, std::min(1.0, th)); }
static double phi_vanleer(double th)  { return (th + std::fabs(th)) / (1.0 + std::fabs(th)); }
static double phi_superbee(double th) { return std::max({0.0, std::min(2.0*th,1.0), std::min(th,2.0)}); }
static double phi_mc(double th)       { return std::max(0.0, std::min(std::min(2.0*th,(1.0+th)/2.0), 2.0)); }

// CHECK: TVD_LIMITER
static double limiter_phi(const std::string& scheme, double theta) {
    if (scheme == "tvd_minmod")   return phi_minmod(theta);
    if (scheme == "tvd_vanleer")  return phi_vanleer(theta);
    if (scheme == "tvd_superbee") return phi_superbee(theta);
    if (scheme == "tvd_mc")       return phi_mc(theta);
    return 0.0;
}

// ============================================================================
// Потоки через грань i+1/2 (a>0; r=a*dt/dx). Формулы — §5, §10.
// ============================================================================
// CHECK: LIN_UPWIND
static double flux_upwind(double a, double ui) {
    return a * ui;
}
// CHECK: LIN_LF
static double flux_lax_friedrichs(double a, double dx, double dt, double ui, double uip) {
    return 0.5 * a * (ui + uip) - 0.5 * (dx / dt) * (uip - ui);
}
// CHECK: LIN_LW
static double flux_lax_wendroff(double a, double r, double ui, double uip) {
    return a * (0.5 * (1.0 + r) * ui + 0.5 * (1.0 - r) * uip);
}
// CHECK: LIN_BW
static double flux_beam_warming(double a, double r, double ui, double uim) {
    return a * (ui + 0.5 * (1.0 - r) * (ui - uim));
}
static double flux_tvd(double a, double r, const std::string& scheme,
                       double uim, double ui, double uip) {
    double dR = uip - ui;
    if (std::fabs(dR) < 1e-14) return a * ui;
    double theta = (ui - uim) / dR;
    return a * ui + 0.5 * a * (1.0 - r) * limiter_phi(scheme, theta) * dR;
}

void LinearAdvectionScheme::step(double dt) {
    const int N = n_;
    const double r = a_ * dt / dx_;
    const bool per = periodic();
    auto idx = [&](int i) { return per ? ((i % N + N) % N) : std::min(std::max(i,0), N-1); };

    std::vector<double> F(N);
    for (int i = 0; i < N; ++i) {
        double uim = u_[idx(i-1)], ui = u_[i], uip = u_[idx(i+1)];
        if      (scheme_ == "upwind")         F[i] = flux_upwind(a_, ui);
        else if (scheme_ == "lax_friedrichs") F[i] = flux_lax_friedrichs(a_, dx_, dt, ui, uip);
        else if (scheme_ == "lax_wendroff")   F[i] = flux_lax_wendroff(a_, r, ui, uip);
        else if (scheme_ == "beam_warming")   F[i] = flux_beam_warming(a_, r, ui, uim);
        else                                  F[i] = flux_tvd(a_, r, scheme_, uim, ui, uip);
    }
    std::vector<double> un(N);
    for (int i = 0; i < N; ++i)
        un[i] = u_[i] - (dt / dx_) * (F[i] - F[idx(i-1)]);
    u_ = std::move(un);
}
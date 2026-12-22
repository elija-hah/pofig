#include "scheme/metrics.h"
#include "riemann/wave_sampling.h"
#include <cmath>
#include <vector>
#include <functional>

std::vector<double> computeExactAveraged(
    const ExactRiemannSolver& exact_solver,
    const PrimitiveVars& W_L, const PrimitiveVars& W_R,
    double gamma, double x0, double tout,
    double x_min, int n_cells, double dx,
    int quadrature_points) {

    RiemannResult res = exact_solver.solve(W_L, W_R, gamma);
    std::vector<double> rho_avg(n_cells, 0.0);

    for (int i = 0; i < n_cells; ++i) {
        double x_left  = x_min + i * dx;          // БЫЛО: i*dx (только при x_min=0)
        double x_right = x_left + dx;
        double sub_dx  = (x_right - x_left) / quadrature_points;
        double sum = 0.0;
        for (int q = 0; q < quadrature_points; ++q) {
            double x_q = x_left + (q + 0.5) * sub_dx;
            double S   = (x_q - x0) / tout;
            sum += sampleSolution(S, W_L, W_R, res, gamma).rho;
        }
        rho_avg[i] = sum / quadrature_points;
    }
    return rho_avg;
}

std::vector<double> computeExactAveragedSmooth(
    int n_cells, double dx, double x_min,
    double amp, double u_const, double tout) {
    const double PI = 3.14159265358979323846;
    std::vector<double> rho_avg(n_cells);
    for (int i = 0; i < n_cells; ++i) {
        double x_left  = x_min + i * dx;          // БЫЛО: i*dx
        double x_right = x_left + dx;
        double pl = 2.0 * PI * (x_left  - u_const * tout);
        double pr = 2.0 * PI * (x_right - u_const * tout);
        double avg_sin = (std::cos(pl) - std::cos(pr)) / (2.0 * PI * dx);
        rho_avg[i] = 1.0 + amp * avg_sin;
    }
    return rho_avg;
}

// === НОВОЕ: L1 от усреднённого решения (использует уже посчитанную квадратуру) ===
double computeL1FromAveraged(const std::vector<PrimitiveVars>& numerical,
                             const std::vector<double>& exact_averaged) {
    int N = (int)numerical.size();
    if (N == 0 || (int)exact_averaged.size() != N) return 0.0;
    double err = 0.0;
    for (int i = 0; i < N; ++i)
        err += std::abs(numerical[i].rho - exact_averaged[i]);
    return err / N;
}

double computeTV(const std::vector<PrimitiveVars>& solution) {
    double tv = 0.0;
    for (size_t i = 1; i < solution.size(); ++i)
        tv += std::abs(solution[i].rho - solution[i-1].rho);
    return tv;
}

double computeTVFromAveraged(const std::vector<double>& rho_avg) {
    double tv = 0.0;
    for (size_t i = 1; i < rho_avg.size(); ++i)
        tv += std::abs(rho_avg[i] - rho_avg[i-1]);
    return tv;
}

double computeTVPlus(const std::vector<PrimitiveVars>& numerical,
                     const std::vector<double>& exact_averaged) {
    size_t N = numerical.size();
    if (N == 0 || exact_averaged.size() != N) return 0.0;
    double tv_num = 0.0, tv_exact = 0.0;
    for (size_t i = 1; i < N; ++i) {
        tv_num   += std::abs(numerical[i].rho - numerical[i-1].rho);
        tv_exact += std::abs(exact_averaged[i] - exact_averaged[i-1]);
    }
    return tv_num - tv_exact;
}

bool checkPositivity(const std::vector<PrimitiveVars>& solution) {
    for (const auto& W : solution) {
        if (!std::isfinite(W.rho) || !std::isfinite(W.u) || !std::isfinite(W.p)) return false;
        if (W.rho <= 0.0 || W.p <= 0.0) return false;
    }
    return true;
}

bool hasMetric(const std::vector<std::string>& metrics, const std::string& name) {
    for (const auto& m : metrics) if (m == name) return true;
    return false;
}

double computeLinfFromAveraged(const std::vector<PrimitiveVars>& numerical,
                               const std::vector<double>& exact_averaged) {
    if (numerical.empty() || numerical.size() != exact_averaged.size()) return 0.0;
    double e = 0.0;
    for (size_t i = 0; i < numerical.size(); ++i)
        e = std::max(e, std::abs(numerical[i].rho - exact_averaged[i]));
    return e;
}

double computeLinfScalar(const std::vector<double>& numerical,
                         const std::vector<double>& exact) {
    if (numerical.empty() || numerical.size() != exact.size()) return 0.0;
    double e = 0.0;
    for (size_t i = 0; i < numerical.size(); ++i)
        e = std::max(e, std::abs(numerical[i] - exact[i]));
    return e;
}

double cellAverage(const std::function<double(double)>& f, double xl, double xr, int nq) {
    double h = (xr - xl) / nq, s = 0.0;
    for (int q = 0; q < nq; ++q) s += f(xl + (q + 0.5) * h);
    return s / nq;
}

double computeL1Masked(const std::vector<double>& u, const std::vector<double>& e,
                       const std::vector<char>& mask, double dx) {
    double s = 0.0;
    for (size_t i = 0; i < u.size(); ++i) if (mask[i]) s += std::fabs(u[i] - e[i]);
    return s * dx;
}
double computeLinfMasked(const std::vector<double>& u, const std::vector<double>& e,
                         const std::vector<char>& mask) {
    double s = 0.0;
    for (size_t i = 0; i < u.size(); ++i) if (mask[i]) s = std::max(s, std::fabs(u[i] - e[i]));
    return s;
}
double computeTVScalar(const std::vector<double>& u) {
    int N = (int)u.size(); if (N < 2) return 0.0;
    double tv = 0.0;
    for (int i = 0; i < N; ++i) tv += std::fabs(u[(i + 1) % N] - u[i]);
    return tv;
}
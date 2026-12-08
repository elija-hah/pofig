#include "scheme/metrics.h"
#include "riemann/wave_sampling.h"
#include <cmath>
#include <vector>

// Вспомогательная функция: среднее точного решения по плотности в каждой ячейке.
// Область [0,1], N ячеек, dx = 1/N. Квадратура — середины подотрезков (rule midpoint),
// quadrature_points >= 16 по требованию п. 1.6.
// Формула: rho_bar_i = (1/dx) * int_{x_{i-1/2}}^{x_{i+1/2}} rho_tochn(x, tout) dx
static std::vector<double> computeExactAveragedImpl(
    const ExactRiemannSolver& exact_solver,
    const PrimitiveVars& W_L, const PrimitiveVars& W_R,
    double gamma, double x0, double tout,
    int n_cells, double dx,
    int quadrature_points) {

    // Решаем задачу Римана один раз — точное решение самоподобно и не зависит от x,t отдельно
    RiemannResult res = exact_solver.solve(W_L, W_R, gamma);

    std::vector<double> rho_avg(n_cells, 0.0);

    for (int i = 0; i < n_cells; ++i) {
        double x_left  = i * dx;          // x_{i-1/2}
        double x_right = (i + 1) * dx;    // x_{i+1/2}
        double sub_dx  = (x_right - x_left) / quadrature_points;

        double sum = 0.0;
        for (int q = 0; q < quadrature_points; ++q) {
            double x_q = x_left + (q + 0.5) * sub_dx;   // середина подотрезка
            double S   = (x_q - x0) / tout;             // самоподобная переменная
            PrimitiveVars W = sampleSolution(S, W_L, W_R, res, gamma);
            sum += W.rho;
        }
        // (1/dx) * int rho dx ≈ (1/dx) * sum(rho_q * sub_dx) = sum(rho_q) / quadrature_points
        rho_avg[i] = sum / quadrature_points;
    }

    return rho_avg;
}

// Публичная обёртка для computeExactAveraged (см. metrics.h)
std::vector<double> computeExactAveraged(
    const ExactRiemannSolver& exact_solver,
    const PrimitiveVars& W_L, const PrimitiveVars& W_R,
    double gamma, double x0, double tout,
    int n_cells, double dx,
    int quadrature_points) {
    return computeExactAveragedImpl(exact_solver, W_L, W_R, gamma, x0, tout,
                                    n_cells, dx, quadrature_points);
}

// П. 1.6: eps_N = (1/N) * sum_{i=1}^{N} | rho_i - rho_bar_i |
double computeL1Error(const std::vector<PrimitiveVars>& numerical,
                      const ExactRiemannSolver& exact_solver,
                      const PrimitiveVars& W_L, const PrimitiveVars& W_R,
                      double gamma, double x0, double tout,
                      int quadrature_points) {
    int N = static_cast<int>(numerical.size());
    if (N == 0) return 0.0;
    double dx = 1.0 / N;   // область [0,1]

    std::vector<double> rho_avg = computeExactAveragedImpl(
        exact_solver, W_L, W_R, gamma, x0, tout, N, dx, quadrature_points);

    double err = 0.0;
    for (int i = 0; i < N; ++i) {
        err += std::abs(numerical[i].rho - rho_avg[i]);
    }
    return err / N;
}

// Полная вариация плотности: TV(rho) = sum_{i=2}^{N} |rho_i - rho_{i-1}|
// (в 0-индексации это сумма по i=1..N-1)
double computeTV(const std::vector<PrimitiveVars>& solution) {
    double tv = 0.0;
    for (size_t i = 1; i < solution.size(); ++i) {
        tv += std::abs(solution[i].rho - solution[i - 1].rho);
    }
    return tv;
}

// П. 1.7: TV+ = sum |rho_i - rho_{i-1}| - sum |rho_bar_i - rho_bar_{i-1}|
// Может быть отрицательным (размазанный пик имеет меньшую вариацию).
double computeTVPlus(const std::vector<PrimitiveVars>& numerical,
                     const std::vector<double>& exact_averaged) {
    size_t N = numerical.size();
    if (N == 0 || exact_averaged.size() != N) return 0.0;

    double tv_num = 0.0, tv_exact = 0.0;
    for (size_t i = 1; i < N; ++i) {
        tv_num   += std::abs(numerical[i].rho - numerical[i - 1].rho);
        tv_exact += std::abs(exact_averaged[i] - exact_averaged[i - 1]);
    }
    return tv_num - tv_exact;
}

// П. 1.5 / 1.1: проверка положительности и числовости.
// Возвращает false, если в какой-то ячейке rho<=0, p<=0 или NaN/Inf.
bool checkPositivity(const std::vector<PrimitiveVars>& solution) {
    for (const auto& W : solution) {
        if (!std::isfinite(W.rho) || !std::isfinite(W.u) || !std::isfinite(W.p))
            return false;
        if (W.rho <= 0.0 || W.p <= 0.0)
            return false;
    }
    return true;
}

double computeL1ErrorSmooth(const std::vector<PrimitiveVars>& numerical, double amp, double u_const, double tout) {
    int N = static_cast<int>(numerical.size());
    if (N == 0) return 0.0;
    double dx = 1.0 / N;
    double err = 0.0;
    const double PI = 3.14159265358979323846;
    for (int i = 0; i < N; ++i) {
        double x_center = (i + 0.5) * dx;
        // Точное решение: rho(x,t) = 1 + amp*sin(2*pi*(x - u*t))
        double rho_exact = 1.0 + amp * std::sin(2.0 * PI * (x_center - u_const * tout));
        err += std::abs(numerical[i].rho - rho_exact);
    }
    return err / N;
}
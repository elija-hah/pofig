#include "scheme/reconstruction_weno5.h"
#include "scheme/characteristics.h"
#include "core/variables.h"
#include "core/eos.h"
#include <cmath>
#include <algorithm>
#include <iostream>

// comps[0..5] = u_{m-2}..u_{m+3}; грань x_{m+1/2} между comps[2] и comps[3].

// Значение на ПРАВОЙ грани ячейки m (левое состояние W^L), шаблон t (21.3)
static double value_right_face(const std::vector<double>& c, int t) {
    switch (t) {
        case 0: return (1.0/3.0)*c[0] - (7.0/6.0)*c[1] + (11.0/6.0)*c[2];
        case 1: return -(1.0/6.0)*c[1] + (5.0/6.0)*c[2] + (1.0/3.0)*c[3];
        default:return (1.0/3.0)*c[2] + (5.0/6.0)*c[3] - (1.0/6.0)*c[4];
    }
}
// Значение на ЛЕВОЙ грани ячейки m+1 (правое состояние W^R), зеркало (21.3)
static double value_left_face(const std::vector<double>& c, int t) {
    switch (t) {
        case 0: return (1.0/3.0)*c[5] - (7.0/6.0)*c[4] + (11.0/6.0)*c[3];
        case 1: return -(1.0/6.0)*c[4] + (5.0/6.0)*c[3] + (1.0/3.0)*c[2];
        default:return (1.0/3.0)*c[3] + (5.0/6.0)*c[2] - (1.0/6.0)*c[1];
    }
}

// Показатель гладкости β_r (Jiang-Shu, формулы 22.5)
// comps — массив из 5 элементов (c[0..4] для левого, rev[0..4] для правого)
static double beta0(const std::vector<double>& c) {   // stencil c[0],c[1],c[2]
    double d2 = c[0] - 2.0*c[1] + c[2];
    double d1 = c[0] - 4.0*c[1] + 3.0*c[2];
    return (13.0/12.0)*d2*d2 + (1.0/4.0)*d1*d1;
}
static double beta1(const std::vector<double>& c) {   // stencil c[1],c[2],c[3]
    double d2 = c[1] - 2.0*c[2] + c[3];
    double d1 = c[1] - c[3];
    return (13.0/12.0)*d2*d2 + (1.0/4.0)*d1*d1;
}
static double beta2(const std::vector<double>& c) {   // stencil c[2],c[3],c[4]
    double d2 = c[2] - 2.0*c[3] + c[4];
    double d1 = 3.0*c[2] - 4.0*c[3] + c[4];
    return (13.0/12.0)*d2*d2 + (1.0/4.0)*d1*d1;
}

// Нелинейные веса ω_r (§22.4)
static void compute_weights(const double beta[3], double omega[3]) {
    const double d[3] = {0.1, 0.6, 0.3};
    const double eps = 1e-6;
    double alpha[3];
    double sum_alpha = 0.0;
    for (int r = 0; r < 3; ++r) {
        alpha[r] = d[r] / ((eps + beta[r]) * (eps + beta[r]));
        sum_alpha += alpha[r];
    }
    for (int r = 0; r < 3; ++r) omega[r] = alpha[r] / sum_alpha;
}

// Поправка §22.7: сжатие к среднему с подбором θ
static PrimitiveVars limit_positive(const PrimitiveVars& Wrec,
                                    const PrimitiveVars& Wavg, double gamma) {
    if (!(Wavg.rho > 0 && Wavg.p > 0 && std::isfinite(Wavg.p))) return Wavg;
    if (!(std::isfinite(Wrec.rho) && std::isfinite(Wrec.u) && std::isfinite(Wrec.p)))
        return Wavg;
    ConservativeVars Ur = toConservative(Wrec, gamma);
    ConservativeVars Ua = toConservative(Wavg, gamma);
    const double rho_min = 1e-12;
    const double p_min = 1e-12;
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

// CHECK: WENO5_WEIGHTS — тест на данных §22.5
static void check_weno5_weights() {
    // Данные из §22.5: 1.00, 1.20, 1.30, 1.35, 0.10
    std::vector<double> c = {1.00, 1.20, 1.30, 1.35, 0.10};
    double beta[3] = {beta0(c), beta1(c), beta2(c)};
    double omega[3];
    compute_weights(beta, omega);
    
    // Ожидаемые значения из §22.5
    double beta_ref[3] = {0.013333, 0.008333, 2.320833};
    double omega_ref[3] = {0.0611, 0.9389, 6.05e-6};
    double u_ref[3] = {1.3167, 1.3333, 1.5417};
    double result_ref = 1.3323;
    
    // Вычислить u^(r)
    double u[3];
    for (int r = 0; r < 3; ++r) u[r] = value_right_face(c, r);
    double result = omega[0]*u[0] + omega[1]*u[1] + omega[2]*u[2];
    
    // Проверка
    bool ok = true;
    for (int r = 0; r < 3; ++r) {
        if (std::fabs(beta[r] - beta_ref[r]) > 1e-4) ok = false;
        if (std::fabs(omega[r] - omega_ref[r]) / std::max(omega_ref[r], 1e-10) > 0.01) ok = false;
    }
    if (std::fabs(result - result_ref) > 1e-3) ok = false;
    
    if (!ok) {
        std::cerr << "[CHECK: WENO5_WEIGHTS] FAILED\n";
        std::cerr << "  beta = (" << beta[0] << ", " << beta[1] << ", " << beta[2] << ")\n";
        std::cerr << "  omega = (" << omega[0] << ", " << omega[1] << ", " << omega[2] << ")\n";
        std::cerr << "  result = " << result << "\n";
    } else {
        std::cerr << "[CHECK: WENO5_WEIGHTS] PASSED\n";
    }
}

WENO5Face reconstruct_weno5(const std::vector<PrimitiveVars>& cells, int m,
                            double gamma, bool check_weights) {
    if (check_weights) check_weno5_weights();
    
    WENO5Face out;
    const int n = (int)cells.size();
    auto safe = [&](int idx){ return std::min(std::max(idx, 0), n-1); };

    const PrimitiveVars Wf = {
        0.5*(cells[m].rho + cells[m+1].rho),
        0.5*(cells[m].u   + cells[m+1].u),
        0.5*(cells[m].p   + cells[m+1].p)
    };

    std::vector<std::vector<double>> comps(3, std::vector<double>(6));

    // Характеристические переменные
    for (int j = 0; j < 6; ++j) {
        ConservativeVars U = toConservative(cells[safe(m - 2 + j)], gamma);
        auto w = to_characteristic(U, Wf, gamma);
        comps[0][j] = w[0]; comps[1][j] = w[1]; comps[2][j] = w[2];
    }

    // Для каждой компоненты w_k вычислить β_r и ω_r
    double vL[3], vR[3];
    double w0_sum = 0, w1_sum = 0, w2_sum = 0;
    
    for (int k = 0; k < 3; ++k) {
        // Левое состояние: comps[k][0..4]
        std::vector<double> cL(comps[k].begin(), comps[k].begin() + 5);
        double betaL[3] = {beta0(cL), beta1(cL), beta2(cL)};
        double omegaL[3];
        compute_weights(betaL, omegaL);
        
        // Три кандидата u^(r) для левого
        double uL[3];
        for (int r = 0; r < 3; ++r) uL[r] = value_right_face(comps[k], r);
        vL[k] = omegaL[0]*uL[0] + omegaL[1]*uL[1] + omegaL[2]*uL[2];
        
        // Правое состояние: отражённые данные comps[k][1..5] -> rev[0..4]
        std::vector<double> cR(5);
        for (int j = 0; j < 5; ++j) cR[j] = comps[k][5 - j];
        double betaR[3] = {beta0(cR), beta1(cR), beta2(cR)};
        double omegaR[3];
        compute_weights(betaR, omegaR);
        
        // Три кандидата u^(r) для правого (на rev)
        double uR[3];
        for (int r = 0; r < 3; ++r) uR[r] = value_left_face(comps[k], r);
        vR[k] = omegaR[0]*uR[0] + omegaR[1]*uR[1] + omegaR[2]*uR[2];
        
        // Сумма весов для полосы (только для k=0, плотность)
        if (k == 0) {
            w0_sum = omegaL[0];
            w1_sum = omegaL[1];
            w2_sum = omegaL[2];
        }
    }
    
    out.w0 = w0_sum;
    out.w1 = w1_sum;
    out.w2 = w2_sum;

    // Обратный переход из характеристических в примитивные
    out.W_left  = toPrimitive(from_characteristic({vL[0],vL[1],vL[2]}, Wf, gamma), gamma);
    out.W_right = toPrimitive(from_characteristic({vR[0],vR[1],vR[2]}, Wf, gamma), gamma);
    
    // Поправка §22.7
    if (!(out.W_left.rho > 0 && out.W_left.p > 0 && std::isfinite(out.W_left.p))) {
        out.W_left = limit_positive(out.W_left, cells[m + 2], gamma);
    }
    if (!(out.W_right.rho > 0 && out.W_right.p > 0 && std::isfinite(out.W_right.p))) {
        out.W_right = limit_positive(out.W_right, cells[m + 3], gamma);
    }
    
    return out;
}
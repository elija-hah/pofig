#include <iostream>
#include "riemann/exact_solver.h"
#include "core/eos.h"
#include <cmath>
#include <stdexcept>
#include <algorithm> // для std::max, std::min
#include <string>    // для std::string

// --- Приватные статические вспомогательные функции ---

// Вспомогательная функция для GUESSP (не была в заголовке, делаем локальной)
static double calculate_m(double rho_K, double p_K, double gamma, double p_hat) {
    double inside_sqrt = rho_K * ((gamma + 1.0) * p_hat + (gamma - 1.0) * p_K) / 2.0;
    return std::sqrt(inside_sqrt);
}

double ExactRiemannSolver::fK(double p, double rho_K, double p_K, double gamma) {
    if (p > p_K) {
        double numerator = p - p_K;
        double denominator = std::sqrt(0.5 * rho_K * ((gamma + 1.0) * p + (gamma - 1.0) * p_K));
        return numerator / denominator;
    }
    double a = std::sqrt(gamma * p_K / rho_K);
    double base = p / p_K;
    double exponent = (gamma - 1.0) / (2.0 * gamma);
    return (2.0 * a / (gamma - 1.0)) * (std::pow(base, exponent) - 1.0);
}

double ExactRiemannSolver::dfK(double p, double rho_K, double p_K, double gamma) {
    if (p > p_K) {
        double A = 2.0 / (gamma + 1.0) / rho_K;
        double B = (gamma - 1.0) * p_K / (gamma + 1.0);
        return std::sqrt(A / (p + B)) * (1.0 - (p - p_K) / 2.0 / (p + B));
    }
    double a = std::sqrt(gamma * p_K / rho_K);
    double base = p / p_K;
    double exponent = -(gamma + 1.0) / (2.0 * gamma);
    return (1.0 / rho_K / a) * std::pow(base, exponent);
}

double ExactRiemannSolver::guessp(const PrimitiveVars& W_L, const PrimitiveVars& W_R, 
                                  double gamma, std::string& branch) {
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);

    double numerator = W_L.p * W_R.rho * a_R 
                     + W_R.p * W_L.rho * a_L 
                     + (W_L.u - W_R.u) * W_L.rho * a_L * W_R.rho * a_R;
    double denominator = W_L.rho * a_L + W_R.rho * a_R;

    double p_lin = numerator / denominator;
    double p_max = std::max(W_L.p, W_R.p);
    double p_min = std::min(W_L.p, W_R.p);

    if (p_max / p_min <= 2.0 && p_min <= p_lin && p_lin <= p_max) {
        branch = "linear";
        return p_lin;
    }

    if (p_lin < p_min) {
        double z = (gamma - 1.0) / (2.0 * gamma);
        numerator = a_L + a_R - ((gamma - 1.0) / 2.0) * (W_R.u - W_L.u);
        denominator = a_L / std::pow(W_L.p, z) + a_R / std::pow(W_R.p, z);
        double base = numerator / denominator;
        branch = "two_rarefaction";
        return std::pow(base, 1.0 / z);
    }

    double m_L = calculate_m(W_L.rho, W_L.p, gamma, p_lin);
    double m_R = calculate_m(W_R.rho, W_R.p, gamma, p_lin);

    numerator = m_L * m_R * (W_L.u - W_R.u) + m_R * W_L.p + m_L * W_R.p;
    denominator = m_L + m_R;

    branch = "two_shock";
    return numerator / denominator;
}

double ExactRiemannSolver::rhoStar(double p_star, double rho_K, double p_K, double gamma) {
    if (p_star > p_K) {
        double num = (gamma + 1.0) * p_star + (gamma - 1.0) * p_K;
        double den = (gamma - 1.0) * p_star + (gamma + 1.0) * p_K;
        return rho_K * num / den;
    }
    double base = p_star / p_K;
    double exponent = 1.0 / gamma;
    return rho_K * std::pow(base, exponent);
}

std::vector<PUPoint> ExactRiemannSolver::computePU(const PrimitiveVars& W_L,
                                                   const PrimitiveVars& W_R,
                                                   double gamma,
                                                   const RiemannResult& res,
                                                   int n) const {
    double p_min = std::min({W_L.p, W_R.p, res.p_star}) * 0.05;
    double p_max = std::max({W_L.p, W_R.p, res.p_star}) * 20.0;

    std::vector<double> ps;
    ps.reserve(n + 3);

    // Логарифмическая сетка: равномерно покрывает порядки, нет дыр на лог-оси
    for (int i = 0; i < n; ++i) {
        double frac = static_cast<double>(i) / (n - 1);
        ps.push_back(p_min * std::pow(p_max / p_min, frac));
    }

    // Гарантируем стык ветвей ровно в характерных точках
    ps.push_back(W_L.p);
    ps.push_back(W_R.p);
    ps.push_back(res.p_star);
    std::sort(ps.begin(), ps.end());
    ps.erase(std::unique(ps.begin(), ps.end()), ps.end());

    std::vector<PUPoint> out;
    out.reserve(ps.size());
    for (double p : ps) {
        PUPoint pt;
        pt.p       = p;
        pt.u_left  = W_L.u - fK(p, W_L.rho, W_L.p, gamma);
        pt.u_right = W_R.u + fK(p, W_R.rho, W_R.p, gamma);
        out.push_back(pt);
    }
    return out;
}

// --- Главный публичный метод ---

RiemannResult ExactRiemannSolver::solve(const PrimitiveVars& W_L, const PrimitiveVars& W_R, double gamma) const {
    RiemannResult res;
    res.vacuum = false;
    res.iterations = 0;

    // 1. Проверка вакуума (п. 1.2.6)
    double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    double a_R = soundSpeed(W_R.rho, W_R.p, gamma);
    if ((W_R.u - W_L.u) >= 2.0 * (a_L + a_R) / (gamma - 1.0)) {
        res.vacuum = true;
        return res;
    }

    // 2. Начальное приближение (п. 1.2.1)
    res.initial_guess_p = guessp(W_L, W_R, gamma, res.guessp_branch);
    double p_star_new = res.initial_guess_p;
    double p_star_old = 0.0;
    double tol = 1e-6;

    // 3. Метод Ньютона с защитой
    while (true) {

        p_star_old = p_star_new;
        
        double numerator = fK(p_star_old, W_L.rho, W_L.p, gamma) 
                         + fK(p_star_old, W_R.rho, W_R.p, gamma) 
                         + (W_R.u - W_L.u);
        double denominator = dfK(p_star_old, W_L.rho, W_L.p, gamma) 
                           + dfK(p_star_old, W_R.rho, W_R.p, gamma);

        p_star_new = p_star_old - numerator / denominator;
        res.iterations++;

        // Защита от отрицательного давления
        if (p_star_new <= 0.0) {
            p_star_new = 0.5 * p_star_old;
        }

        // Критерий остановки: относительное изменение < 1e-6
        if (2.0 * std::abs(p_star_new - p_star_old) / (p_star_new + p_star_old) < tol) {
            break;
        }

        if (res.iterations > 1000) {
            throw std::runtime_error("Метод Ньютона не сошелся за 1000 итераций");
        }
    }

    // 4. Заполнение результатов (п. 1.2.2)
    res.p_star = p_star_new;
    res.u_star = 0.5 * (W_L.u + W_R.u) + 0.5 * (fK(res.p_star, W_R.rho, W_R.p, gamma) - fK(res.p_star, W_L.rho, W_L.p, gamma));
    
    res.rho_star_L = rhoStar(res.p_star, W_L.rho, W_L.p, gamma);
    res.rho_star_R = rhoStar(res.p_star, W_R.rho, W_R.p, gamma);

    // 5. Определение типов и скоростей волн (п. 1.2.3)
    if (res.p_star > W_L.p) {
        res.left_wave.type = WaveType::Shock;
        double a = soundSpeed(W_L.rho, W_L.p, gamma);
        double speed = W_L.u - a * std::sqrt((gamma + 1.0) * res.p_star / (2.0 * gamma * W_L.p) + (gamma - 1.0) / (2.0 * gamma));
        res.left_wave.speed_head = speed;
        res.left_wave.speed_tail = speed;
    } else {
        res.left_wave.type = WaveType::Rarefaction;
        double a = soundSpeed(W_L.rho, W_L.p, gamma);
        double exponent = (gamma - 1.0) / (2.0 * gamma);
        res.left_wave.speed_head = W_L.u - a;
        res.left_wave.speed_tail = res.u_star - a * std::pow(res.p_star / W_L.p, exponent);
    }

    if (res.p_star > W_R.p) {
        res.right_wave.type = WaveType::Shock;
        double a = soundSpeed(W_R.rho, W_R.p, gamma);
        double speed = W_R.u + a * std::sqrt((gamma + 1.0) * res.p_star / (2.0 * gamma * W_R.p) + (gamma - 1.0) / (2.0 * gamma));
        res.right_wave.speed_head = speed;
        res.right_wave.speed_tail = speed;
    } else {
        res.right_wave.type = WaveType::Rarefaction;
        double a = soundSpeed(W_R.rho, W_R.p, gamma);
        double exponent = (gamma - 1.0) / (2.0 * gamma);
        res.right_wave.speed_head = W_R.u + a;
        res.right_wave.speed_tail = res.u_star + a * std::pow(res.p_star / W_R.p, exponent);
    }

    return res;
}
#pragma once
#include <vector>
#include "core/variables.h"
#include "core/eos.h"
#include <algorithm>
#include <limits>
#include <cmath>

// CHECK: CFL_DT
// Обычный CFL: dt = cfl * min_i (dx / (|u_i| + a_i))
inline double computeTimeStep(const std::vector<PrimitiveVars>& solution,
                              double gamma, double cfl, double dx) {
    double min_dt = std::numeric_limits<double>::max();
    for (const auto& W : solution) {
        double a = soundSpeed(W.rho, W.p, gamma);
        double wave_speed = std::abs(W.u) + a;
        double dt_cell = dx / wave_speed;
        min_dt = std::min(min_dt, dt_cell);
    }
    return cfl * min_dt;
}

// Для smooth-теста WENO: dt = cfl * dx^{5/3} / max(|u|+a)
// Нужно, чтобы 5-й порядок по пространству не маскировался 3-м по времени RK3-SSP.
inline double computeTimeStep53(const std::vector<PrimitiveVars>& solution,
                                double gamma, double cfl, double dx) {
    double max_speed = 0.0;
    for (const auto& W : solution) {
        double a = soundSpeed(W.rho, W.p, gamma);
        max_speed = std::max(max_speed, std::abs(W.u) + a);
    }
    if (max_speed < 1e-30) max_speed = 1.0;
    return cfl * std::pow(dx, 5.0/3.0) / max_speed;
}
#pragma once
#include <vector>
#include "core/variables.h"
#include "core/eos.h"
#include <algorithm>
#include <limits>

// Вычислить шаг по времени по формуле (15.24)
// dt = CFL * min_i (dx / (|u_i| + a_i))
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
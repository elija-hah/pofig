#pragma once
#include "core/variables.h"
#include <string>

enum class WaveType { Shock, Rarefaction };

struct WaveInfo {
    WaveType type; 

    //для ударной волны скорости совпадают
    double speed_head;
    double speed_tail;
};

struct RiemannResult {
    double p_star;
    double u_star;
    double rho_star_L;
    double rho_star_R;

    WaveInfo left_wave;
    WaveInfo right_wave;

    bool   vacuum;
    int    iterations;
    double initial_guess_p;
    std::string guessp_branch; //хранит какой способ расчета первого приближения использовался "two_rarefaction" / "linear" / "two_shock"
};
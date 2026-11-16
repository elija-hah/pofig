#include "riemann/wave_sampling.h"
#include "core/eos.h"
#include <cmath>

PrimitiveVars sampleSolution(double S,
                             const PrimitiveVars& W_L,
                             const PrimitiveVars& W_R,
                             const RiemannResult& res,
                             double gamma) {
    // Состояния в звездной области (создаём из res)
    PrimitiveVars W_star_L = {res.rho_star_L, res.u_star, res.p_star};
    PrimitiveVars W_star_R = {res.rho_star_R, res.u_star, res.p_star};

    // Скорости звука в начальных состояниях
    const double a_L = soundSpeed(W_L.rho, W_L.p, gamma);
    const double a_R = soundSpeed(W_R.rho, W_R.p, gamma);

    // 1. Левая сторона (S < u*)
    if (S < res.u_star) {
        if (res.p_star > W_L.p) { // Ударная волна
            if (S < res.left_wave.speed_head) {
                return W_L;
            }
            return W_star_L;
        } 
        else { // Волна разрежения
            const double S_HL = res.left_wave.speed_head;
            const double S_TL = res.left_wave.speed_tail;

            if (S < S_HL) return W_L;
            if (S > S_TL) return W_star_L;

            // Мы внутри веера разрежения
            const double u = (2.0 / (gamma + 1.0)) * (a_L + ((gamma - 1.0) / 2.0) * W_L.u + S);
            const double bracket_term = (2.0 / (gamma + 1.0)) + ((gamma - 1.0) / ((gamma + 1.0) * a_L)) * (W_L.u - S);
            
            const double rho = W_L.rho * std::pow(bracket_term, 2.0 / (gamma - 1.0));
            const double p   = W_L.p   * std::pow(bracket_term, (2.0 * gamma) / (gamma - 1.0));

            return {rho, u, p};
        }
    }
    
    // 2. Правая сторона (S >= u*)
    if (res.p_star > W_R.p) { // Ударная волна
        if (S > res.right_wave.speed_head) {
            return W_R;
        }
        return W_star_R;
    } 
    else { // Волна разрежения
        const double S_HR = res.right_wave.speed_head;
        const double S_TR = res.right_wave.speed_tail;

        if (S > S_HR) return W_R;
        if (S < S_TR) return W_star_R;

        // Мы внутри веера разрежения
        const double u = (2.0 / (gamma + 1.0)) * (-a_R + ((gamma - 1.0) / 2.0) * W_R.u + S);
        const double bracket_term = (2.0 / (gamma + 1.0)) - ((gamma - 1.0) / ((gamma + 1.0) * a_R)) * (W_R.u - S);
        
        const double rho = W_R.rho * std::pow(bracket_term, 2.0 / (gamma - 1.0));
        const double p   = W_R.p   * std::pow(bracket_term, (2.0 * gamma) / (gamma - 1.0));

        return {rho, u, p};
    }
}
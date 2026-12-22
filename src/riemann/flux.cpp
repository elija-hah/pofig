#include "riemann/flux.h"
#include "riemann/wave_sampling.h"
#include "core/variables.h"

ConservativeVars riemannFlux(const PrimitiveVars& W_L,
                             const PrimitiveVars& W_R,
                             const RiemannResult& res,
                             double gamma) {
    if (res.flux_ready) return res.flux;
    
    // 1. Состояние на грани (S = 0)
    PrimitiveVars W0 = sampleSolution(0.0, W_L, W_R, res, gamma);

    // 2. Консервативные переменные от W0
    ConservativeVars U0 = toConservative(W0, gamma);

    // 3. Поток F(W0) = (ρu, ρu² + p, u(E + p))
    ConservativeVars F;
    F.rho   = U0.rho_u;                       // ρu
    F.rho_u = U0.rho_u * W0.u + W0.p;         // ρu² + p
    F.E     = W0.u * (U0.E + W0.p);           // u(E + p)

    return F;
}
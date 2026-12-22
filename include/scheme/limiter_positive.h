#pragma once
#include "core/variables.h"
#include "core/eos.h"
#include <cmath>
// Поправка §22.7: U± -> Ubar + theta*(U± - Ubar), max theta в [0,1] с rho>0,p>0.
inline PrimitiveVars limit_positive(const PrimitiveVars& Wrec,
                                    const PrimitiveVars& Wbar, double gamma) {
    if (!(Wbar.rho>0 && Wbar.p>0 && std::isfinite(Wbar.p))) return Wbar;
    if (!(std::isfinite(Wrec.rho)&&std::isfinite(Wrec.u)&&std::isfinite(Wrec.p))) return Wbar;
    ConservativeVars Ur=toConservative(Wrec,gamma), Ua=toConservative(Wbar,gamma);
    const double rmin=1e-12, pmin=1e-12;
    auto p_of=[&](double t){ ConservativeVars U{Ua.rho+t*(Ur.rho-Ua.rho),Ua.rho_u+t*(Ur.rho_u-Ua.rho_u),Ua.E+t*(Ur.E-Ua.E)}; return toPrimitive(U,gamma).p; };
    double th=1.0;
    if (Ur.rho<rmin) th=std::min(th,(Ua.rho-rmin)/std::max(1e-300,Ua.rho-Ur.rho));
    if (p_of(th)<pmin){ double lo=0,hi=th; for(int i=0;i<16;++i){double m=.5*(lo+hi); (p_of(m)>=pmin)?lo=m:hi=m;} th=lo; }
    ConservativeVars U{Ua.rho+th*(Ur.rho-Ua.rho),Ua.rho_u+th*(Ur.rho_u-Ua.rho_u),Ua.E+th*(Ur.E-Ua.E)};
    PrimitiveVars W=toPrimitive(U,gamma);
    return (W.rho>0&&W.p>0&&std::isfinite(W.p))?W:Wbar;
}
#include "scheme/advection_scheme.h"
#include "scheme/reconstruction_semenov.h"
#include <cmath>
#include <algorithm>

void AdvectionScheme::initialize(int n,double a,double xmin,double xmax){
    n_=n; a_=a; dx_=(xmax-xmin)/n; u_.assign(n,0.0); s_.assign(n,0.0);
}
void AdvectionScheme::setInitialData(const std::vector<double>& u){ u_=u; s_.assign(n_,0.0); }

void AdvectionScheme::step(double dt){
    const double C=a_*dt/dx_;
    SlopeStart st=SlopeStart::Minmod; SlopeMode md=SlopeMode::Sequential;
    if(recon_mode_=="godunov") st=SlopeStart::Zero;
    else if(recon_mode_=="minmod") st=SlopeStart::Minmod;
    else if(recon_mode_=="vanleer") st=SlopeStart::VanLeer;
    else if(recon_mode_=="semenov_s0"){st=SlopeStart::Zero;}
    else if(recon_mode_=="semenov_mm"){st=SlopeStart::Minmod;}
    else if(recon_mode_=="semenov_vl"){st=SlopeStart::VanLeer;}
    else if(recon_mode_=="semenov_sim"){st=SlopeStart::Minmod; md=SlopeMode::Simultaneous;}
    bool use_semenov = recon_mode_.rfind("semenov",0)==0;
    if(!use_semenov){ // чистый ограничитель, без проходов
        // для minmod/vanleer/godunov старт уже = наклон, проходы не нужны
        s_= (recon_mode_=="godunov")? std::vector<double>(n_,0.0)
            : (recon_mode_=="minmod"? initial_slopes_pub(u_,st,periodic())
            : initial_slopes_pub(u_,st,periodic()));
        passes_=0;
    } else {
        auto r=semenov_slopes(u_,st,md,periodic()); s_=r.s; passes_=r.passes;
    }
    const int N=n_;
    std::vector<double> us(N);
    for(int i=0;i<N;++i) us[i]=u_[i]+0.5*(1.0-C)*s_[i];
    std::vector<double> un(N);
    for(int i=0;i<N;++i){ int ip=(i-1+N)%N; un[i]=u_[i]-C*(us[i]-us[ip]); }
    u_=un;
}
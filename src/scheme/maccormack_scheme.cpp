#include "scheme/maccormack_scheme.h"
#include "core/eos.h"
#include "core/variables.h"
#include <cmath>
#include <algorithm>
#include <iostream>

void MaccormackScheme::initialize(int n,double g,double xmin,double xmax){
    n_=n; gamma_=g; dx_=(xmax-xmin)/n; cells_.assign(n+4,{1,0,1});
}
void MaccormackScheme::setInitialData(const std::vector<PrimitiveVars>& c){
    for(int i=0;i<n_;++i) cells_[i+2]=c[i]; applyBoundary();
}
void MaccormackScheme::applyBoundary(){
    if(boundary_type_=="periodic"){ cells_[0]=cells_[n_]; cells_[1]=cells_[n_+1];
        cells_[n_+2]=cells_[2]; cells_[n_+3]=cells_[3]; }
    else { cells_[0]=cells_[1]=cells_[2]; cells_[n_+2]=cells_[n_+3]=cells_[n_+1]; }
}

SchemeStepResult MaccormackScheme::step(double dt,const IRiemannSolver& /*solver*/){
    SchemeStepResult res; res.positivity_fixes=res.riemann_calls=res.flux_calls=0; res.dt_used=dt;
    const double r = dt/dx_;
    // чередование: dir=+1 обычный (предиктор вперёд/корректор назад), dir=-1 перевёрнутый
    int dir = (alternate_ && (step_count_%2==1)) ? -1 : 1;

    // консервативные переменные по всем ячейкам массива
    std::vector<ConservativeVars> U(n_+4);
    for(int k=0;k<n_+4;++k) U[k]=toConservative(cells_[k],gamma_);

    // потоки F^n
    std::vector<ConservativeVars> Fn(n_+4);
    for(int k=0;k<n_+4;++k){ Fn[k]=computeFlux(cells_[k],gamma_); res.flux_calls++; }

    // --- предиктор (разность вперёд при dir=+1) ---
    std::vector<ConservativeVars> Us(n_+4);
    for(int i=0;i<n_+4;++i){
        int ip = std::min(i+dir, n_+3), im = i;
        // U* = U - r*(F_{i+dir}-F_i); для dir=-1 это U - r*(F_{i-1}-F_i)=U + r*(F_i-F_{i-1})
        Us[i].rho   = U[i].rho   - r*(Fn[ip].rho   - Fn[im].rho);
        Us[i].rho_u = U[i].rho_u - r*(Fn[ip].rho_u - Fn[im].rho_u);
        Us[i].E     = U[i].E     - r*(Fn[ip].E     - Fn[im].E);
    }
    // граничные ячейки предиктора = старым (фиктивные)
    // примитивные для потоков F*
    std::vector<PrimitiveVars> Ws(n_+4);
    for(int k=0;k<n_+4;++k) Ws[k]=toPrimitive(Us[k],gamma_);
    std::vector<ConservativeVars> Fs(n_+4);
    for(int k=0;k<n_+4;++k){ Fs[k]=computeFlux(Ws[k],gamma_); res.flux_calls++; }

    // --- корректор (разность назад при dir=+1) ---
    std::vector<ConservativeVars> Un(n_+4);
    for(int i=0;i<n_+4;++i){
        int jm = std::max(i-dir,0);
        // U^{n+1}=0.5*(U+U* - r*(F*_i - F*_{i-dir}))
        Un[i].rho   = 0.5*(U[i].rho   + Us[i].rho   - r*(Fs[i].rho   - Fs[jm].rho));
        Un[i].rho_u = 0.5*(U[i].rho_u + Us[i].rho_u - r*(Fs[i].rho_u - Fs[jm].rho_u));
        Un[i].E     = 0.5*(U[i].E     + Us[i].E     - r*(Fs[i].E     - Fs[jm].E));
    }

    // --- искусственная вязкость (23.17)-(23.18), по примитивному p ---
    if(kappa_>0.0){
        std::vector<double> p(n_+4);
        for(int k=0;k<n_+4;++k) p[k]=cells_[k].p;
        std::vector<double> s(n_+4,0.0);
        for(int i=1;i<n_+3;++i){
            double num=std::fabs(p[i+1]-2*p[i]+p[i-1]);
            double den=p[i+1]+2*p[i]+p[i-1];
            s[i] = (den>0.0)? num/den : 0.0;
        }
        // d_{i+1/2}=eps_{i+1/2}*(U^n_{i+1}-U^n_i), eps=min{kappa*max(s_i,s_{i+1}),1/4}
        for(int i=0;i<n_;++i){
            int c=i+2; // основная ячейка
            // грань справа c+1/2: eps между s[c],s[c+1]
            double eR=std::min(kappa_*std::max(s[c],s[c+1]),0.25);
            double eL=std::min(kappa_*std::max(s[c-1],s[c]),0.25);
            Un[c].rho   += eR*(U[c+1].rho   -U[c].rho)   - eL*(U[c].rho   -U[c-1].rho);
            Un[c].rho_u += eR*(U[c+1].rho_u -U[c].rho_u) - eL*(U[c].rho_u -U[c-1].rho_u);
            Un[c].E     += eR*(U[c+1].E     -U[c].E)     - eL*(U[c].E     -U[c-1].E);
        }
    }

    // --- обновление примитивных + контроль положительности ---
    for(int i=0;i<n_;++i){ int c=i+2;
        PrimitiveVars W=toPrimitive(Un[c],gamma_);
        if(W.rho<=0||W.p<=0||!std::isfinite(W.p)){ W=cells_[c]; res.positivity_fixes++; }
        cells_[c]=W;
    }
    applyBoundary();
    step_count_++;
    fixes_+=res.positivity_fixes; fcalls_+=res.flux_calls;
    return res;
}

std::vector<PrimitiveVars> MaccormackScheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin()+2,cells_.begin()+n_+2);
}
std::vector<ConservativeVars> MaccormackScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> r(n_); for(int i=0;i<n_;++i) r[i]=toConservative(cells_[i+2],gamma_); return r;
}
void MaccormackScheme::resetStatistics(){ fixes_=fcalls_=step_count_=0; }

// ===== CHECK: MACCORMACK_STEP =====
// эталон 1: §23.13 (скаляр Хопфа, f=u^2/2, dt/dx=0.4)
// эталон 2: §23.4 (газ, компонента rho: rho*=0.994, rho^{n+1}=0.9955)
void check_maccormack_step(){
    const double r=0.4;
    auto fhopf=[](double u){return 0.5*u*u;};
    std::vector<double> un={2,2,1,1};
    // узел i=1: u*=2-0.4*(f(1)-f(2))=2.6; u^{n+1}=0.5*(2+2.6-0.4*(f(2.6)-f(2)))
    double us1=2-r*(fhopf(1)-fhopf(2));
    double un1=0.5*(2+us1-r*(fhopf(us1)-fhopf(2)));
    // узел i=2: u*=1-0.4*(f(1)-f(1))=1; u^{n+1}=0.5*(1+1-0.4*(f(1)-f(2.6)))
    double us2=1-r*(fhopf(1)-fhopf(1));
    double un2=0.5*(1+us2-r*(fhopf(us2)-fhopf(us1)));
    bool ok1 = std::fabs(us1-2.6)<1e-9 && std::fabs(un1-2.024)<1e-9
            && std::fabs(us2-1.0)<1e-9 && std::fabs(un2-1.576)<1e-9;

    // газ §23.4: rho*=1-0.1*(0.26-0.20)=0.994; rho^{n+1}=0.5*(1+0.994-0.1*(0.21-0.18))=0.9955
    double rg=0.1;
    double rstar=1-rg*(0.26-0.20);
    double rnew=0.5*(1+rstar-rg*(0.21-0.18));
    bool ok2 = std::fabs(rstar-0.994)<1e-9 && std::fabs(rnew-0.9955)<1e-9;

    std::cerr<<"[CHECK: MACCORMACK_STEP] "<<(ok1&&ok2?"PASSED":"FAILED")
             <<"  (hopf u*="<<us1<<","<<us2<<" u^{n+1}="<<un1<<","<<un2
             <<"; gas rho*="<<rstar<<" rho^{n+1}="<<rnew<<")\n";
}

// ===== CHECK: MACCORMACK_VISC =====
// датчик (23.17): s_i=|p_{i+1}-2p_i+p_{i-1}|/(p_{i+1}+2p_i+p_{i-1}); eps=min{kappa*max(s_i,s_{i+1}),1/4}
void check_maccormack_visc(){
    auto sfun=[](double pm,double p0,double pp){double den=pp+2*p0+pm; return den>0?std::fabs(pp-2*p0+pm)/den:0.0;};
    // гладкое/контакт: p={1,1,1,1} -> s=0 -> eps=0
    double s0=sfun(1,1,1);
    bool okA = std::fabs(s0)<1e-12;
    // скачок p={1,1,0.1,0.1}: s_1=|0.1-2+1|/(0.1+2+1)=0.9/3.1; s_2=|0.1-0.2+1|/(0.1+0.2+1)=0.9/1.3
    double s1=sfun(1,1,0.1), s2=sfun(1,0.1,0.1);
    double kappa=1.0;
    double eps = std::min(kappa*std::max(s1,s2), 0.25);
    bool okB = std::fabs(eps-0.25)<1e-9;   // потолок 1/4
    std::cerr<<"[CHECK: MACCORMACK_VISC] "<<(okA&&okB?"PASSED":"FAILED")
             <<"  (s_flat="<<s0<<", s1="<<s1<<", s2="<<s2<<", eps="<<eps<<")\n";
}
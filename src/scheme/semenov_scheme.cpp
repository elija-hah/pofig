#include "scheme/semenov_scheme.h"
#include "scheme/reconstruction_semenov.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include <cmath>
#include <algorithm>

void SemenovScheme::initialize(int n,double g,double xmin,double xmax){
    n_=n; gamma_=g; dx_=(xmax-xmin)/n; cells_.assign(n+4,{1,0,1});
}
void SemenovScheme::setInitialData(const std::vector<PrimitiveVars>& c){
    for(int i=0;i<n_;++i) cells_[i+2]=c[i]; applyBoundary();
}
void SemenovScheme::applyBoundary(){
    if(boundary_type_=="periodic"){ cells_[0]=cells_[n_]; cells_[1]=cells_[n_+1];
        cells_[n_+2]=cells_[2]; cells_[n_+3]=cells_[3]; }
    else { cells_[0]=cells_[1]=cells_[2]; cells_[n_+2]=cells_[n_+3]=cells_[n_+1]; }
}
// наклон по компоненте: массив значений ячеек 2..n+1 -> s того же размера
static std::vector<double> comp_slopes(const std::vector<PrimitiveVars>& cells,int n,
                                       int which,const std::string& mode){
    const int M = n+4;
    std::vector<double> u(M);
    for(int k=0;k<M;++k) u[k] = which==0?cells[k].rho : which==1?cells[k].u : cells[k].p;
    SlopeStart st=SlopeStart::Minmod; SlopeMode md=SlopeMode::Sequential;
    if(mode=="semenov_s0") st=SlopeStart::Zero;
    else if(mode=="semenov_vl") st=SlopeStart::VanLeer;
    else if(mode=="semenov_sim"){ st=SlopeStart::Minmod; md=SlopeMode::Simultaneous; }
    auto r=semenov_slopes(u,st,md,false);   // фиктивные уже задают цикличность/края
    return r.s;
}

SchemeStepResult SemenovScheme::step(double dt,const IRiemannSolver& solver){
    SchemeStepResult res; res.positivity_fixes=res.riemann_calls=res.flux_calls=0; res.dt_used=dt;
    auto sR=comp_slopes(cells_,n_,0,recon_mode_);
    auto sU=comp_slopes(cells_,n_,1,recon_mode_);
    auto sP=comp_slopes(cells_,n_,2,recon_mode_);

    std::vector<ConservativeVars> flux(n_+1);
    for(int m=0;m<=n_;++m){
        int il=m+1, ir=m+2; // ячейки массива слева/справа грани
        PrimitiveVars WL{cells_[il].rho+0.5*sR[il], cells_[il].u+0.5*sU[il], cells_[il].p+0.5*sP[il]};
        PrimitiveVars WR{cells_[ir].rho-0.5*sR[ir], cells_[ir].u-0.5*sU[ir], cells_[ir].p-0.5*sP[ir]};
        if(!(WL.rho>0&&WL.p>0)){WL=cells_[il];res.positivity_fixes++;}
        if(!(WR.rho>0&&WR.p>0)){WR=cells_[ir];res.positivity_fixes++;}
        auto r=solver.solve(WL,WR,gamma_); res.riemann_calls++;
        flux[m]=riemannFlux(WL,WR,r,gamma_); res.flux_calls++;
    }
    for(int i=0;i<n_;++i){ int c=i+2;
        ConservativeVars U=toConservative(cells_[c],gamma_);
        U.rho-=dt/dx_*(flux[i+1].rho-flux[i].rho);
        U.rho_u-=dt/dx_*(flux[i+1].rho_u-flux[i].rho_u);
        U.E-=dt/dx_*(flux[i+1].E-flux[i].E);
        PrimitiveVars W=toPrimitive(U,gamma_);
        if(W.rho<=0||W.p<=0||!std::isfinite(W.p)){W=cells_[c];res.positivity_fixes++;}
        cells_[c]=W;
    }
    applyBoundary();
    fixes_+=res.positivity_fixes; rcalls_+=res.riemann_calls; fcalls_+=res.flux_calls;
    return res;
}
std::vector<PrimitiveVars> SemenovScheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin()+2,cells_.begin()+n_+2);
}
std::vector<ConservativeVars> SemenovScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> r(n_); for(int i=0;i<n_;++i) r[i]=toConservative(cells_[i+2],gamma_); return r;
}
void SemenovScheme::resetStatistics(){ fixes_=rcalls_=fcalls_=0; }
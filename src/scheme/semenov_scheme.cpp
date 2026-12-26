#include "scheme/semenov_scheme.h"
#include "scheme/characteristics.h"
#include "core/eos.h"
#include "riemann/flux.h"
#include <cmath>
#include <algorithm>
#include <vector>

// --- Вспомогательные функции для лимитеров ---
static double sgn(double x){ return (x>0.0)?1.0:((x<0.0)?-1.0:0.0); }
static double minmod2(double a,double b){ if(a*b<=0.0)return 0.0; return std::fabs(a)<=std::fabs(b)?a:b; }
static double vanleer2(double a,double b){ if(a*b<=0.0)return 0.0; return 2.0*a*b/(a+b); }

// --- Арифметика консервативных переменных ---
static ConservativeVars cons_add(const ConservativeVars& a, const ConservativeVars& b) {
    return {a.rho + b.rho, a.rho_u + b.rho_u, a.E + b.E};
}
static ConservativeVars cons_sub(const ConservativeVars& a, const ConservativeVars& b) {
    return {a.rho - b.rho, a.rho_u - b.rho_u, a.E - b.E};
}
static ConservativeVars cons_scale(double s, const ConservativeVars& a) {
    return {s * a.rho, s * a.rho_u, s * a.E};
}

// --- Физический поток F(U) ---
static ConservativeVars physicalFlux(const ConservativeVars& U, double gamma) {
    PrimitiveVars W = toPrimitive(U, gamma);
    return {W.rho * W.u, 
            W.rho * W.u * W.u + W.p, 
            W.u * (U.E + W.p)};
}

void SemenovScheme::initialize(int n,double g,double xmin,double xmax){
    n_=n; gamma_=g; dx_=(xmax-xmin)/n; cells_.assign(n+4,{1,0,1});
}

void SemenovScheme::setInitialData(const std::vector<PrimitiveVars>& c){
    for(int i=0;i<n_;++i) cells_[i+2]=c[i]; 
    applyBoundary();
}

void SemenovScheme::applyBoundary(){
    if(boundary_type_=="periodic"){ 
        cells_[0]=cells_[n_]; cells_[1]=cells_[n_+1];
        cells_[n_+2]=cells_[2]; cells_[n_+3]=cells_[3]; 
    } else { 
        cells_[0]=cells_[1]=cells_[2]; 
        cells_[n_+2]=cells_[n_+3]=cells_[n_+1]; 
    }
}

SchemeStepResult SemenovScheme::step(double dt,const IRiemannSolver& solver){
    SchemeStepResult res; 
    res.positivity_fixes=res.riemann_calls=res.flux_calls=0; 
    res.dt_used=dt;

    // 1. Вычисление наклонов Q_j в характеристических переменных
    std::vector<ConservativeVars> Q_full(n_ + 4, {0,0,0});
    for (int i = 0; i < n_; ++i) {
        int c = i + 2;
        PrimitiveVars W = cells_[c];
        ConservativeVars U = toConservative(W, gamma_);
        ConservativeVars U_left = toConservative(cells_[c-1], gamma_);
        ConservativeVars U_right = toConservative(cells_[c+1], gamma_);
        
        auto dL = cons_sub(U, U_left);
        auto dR = cons_sub(U_right, U);
        
        // Проекция на характеристические переменные: dw = L * dU
        auto L = computeR_inv(W, gamma_);
        auto dwL = mat_vec_mul(L, {dL.rho, dL.rho_u, dL.E});
        auto dwR = mat_vec_mul(L, {dR.rho, dR.rho_u, dR.E});
        
        // Ограничение наклонов в характеристическом пространстве
        std::vector<double> dw_lim(3, 0.0);
        if (recon_mode_ == "semenov_s0") {
            dw_lim = {0, 0, 0};
        } else if (recon_mode_ == "semenov_vl") {
            for (int k=0; k<3; ++k) dw_lim[k] = vanleer2(dwL[k], dwR[k]);
        } else { // minmod (по умолчанию для semenov_mm и semenov_sim)
            for (int k=0; k<3; ++k) dw_lim[k] = minmod2(dwL[k], dwR[k]);
        }
        
        // Возврат в физическое пространство: dU = R * dw
        auto R = computeR(W, gamma_);
        auto dU = mat_vec_mul(R, dw_lim);
        Q_full[c] = {dU[0], dU[1], dU[2]};
    }
    
    // Граничные условия для наклонов Q_full
    if(boundary_type_=="periodic"){ 
        Q_full[0]=Q_full[n_]; Q_full[1]=Q_full[n_+1];
        Q_full[n_+2]=Q_full[2]; Q_full[n_+3]=Q_full[3]; 
    } else { 
        Q_full[0]=Q_full[1]=Q_full[2]; 
        Q_full[n_+2]=Q_full[n_+3]=Q_full[n_+1]; 
    }

    // 2. Предиктор: первый шаг (формула 2.5.7)
    std::vector<ConservativeVars> U_hat(n_);
    for (int i = 0; i < n_; ++i) {
        int c = i + 2;
        ConservativeVars U = toConservative(cells_[c], gamma_);
        
        // Значения на границах ячейки j через экстраполяцию
        ConservativeVars U_R = cons_add(U, cons_scale(0.5 * dx_, Q_full[c]));  // правая граница
        ConservativeVars U_L = cons_sub(U, cons_scale(0.5 * dx_, Q_full[c]));  // левая граница
        
        ConservativeVars F_R = physicalFlux(U_R, gamma_);
        ConservativeVars F_L = physicalFlux(U_L, gamma_);
        
        U_hat[i] = cons_sub(U, cons_scale(dt / dx_, cons_sub(F_R, F_L)));
    }
    
    // 3. Предиктор: второй шаг — промежуточный слой (формула 2.5.8)
    std::vector<PrimitiveVars> cells_half(n_ + 4);
    for (int i = 0; i < n_; ++i) {
        int c = i + 2;
        ConservativeVars U = toConservative(cells_[c], gamma_);
        ConservativeVars U_half = cons_scale(0.5, cons_add(U_hat[i], U));
        PrimitiveVars W_half = toPrimitive(U_half, gamma_);
        if (!(W_half.rho > 0 && W_half.p > 0)) W_half = cells_[c];
        cells_half[c] = W_half;
    }
    // Граничные условия для промежуточного слоя
    if(boundary_type_=="periodic"){ 
        cells_half[0]=cells_half[n_]; cells_half[1]=cells_half[n_+1];
        cells_half[n_+2]=cells_half[2]; cells_half[n_+3]=cells_half[3]; 
    } else { 
        cells_half[0]=cells_half[1]=cells_half[2]; 
        cells_half[n_+2]=cells_half[n_+3]=cells_half[n_+1]; 
    }
    
    // 4. Корректор: конечно-объемная схема (формулы 2.5.9, 2.5.10)
    std::vector<ConservativeVars> flux(n_ + 1);
    for (int m = 0; m <= n_; ++m) {
        int il = m + 1; // ячейка j
        int ir = m + 2; // ячейка j+1
        
        ConservativeVars U_half_L = toConservative(cells_half[il], gamma_);
        ConservativeVars U_half_R = toConservative(cells_half[ir], gamma_);
        
        // Начальные данные для задачи Римана на грани (формула 2.5.10)
        ConservativeVars U_L_star = cons_add(U_half_L, cons_scale(0.5 * dx_, Q_full[il]));
        ConservativeVars U_R_star = cons_sub(U_half_R, cons_scale(0.5 * dx_, Q_full[ir]));
        
        PrimitiveVars WL = toPrimitive(U_L_star, gamma_);
        PrimitiveVars WR = toPrimitive(U_R_star, gamma_);
        
        if (!(WL.rho > 0 && WL.p > 0)) { WL = cells_half[il]; res.positivity_fixes++; }
        if (!(WR.rho > 0 && WR.p > 0)) { WR = cells_half[ir]; res.positivity_fixes++; }
        
        auto r = solver.solve(WL, WR, gamma_); res.riemann_calls++;
        flux[m] = riemannFlux(WL, WR, r, gamma_); res.flux_calls++;
    }
    
    // Обновление консервативных переменных
    for (int i = 0; i < n_; ++i) { 
        int c = i + 2;
        ConservativeVars U = toConservative(cells_[c], gamma_);
        U.rho   -= dt/dx_ * (flux[i+1].rho   - flux[i].rho);
        U.rho_u -= dt/dx_ * (flux[i+1].rho_u - flux[i].rho_u);
        U.E     -= dt/dx_ * (flux[i+1].E     - flux[i].E);
        
        PrimitiveVars W = toPrimitive(U, gamma_);
        if (W.rho <= 0 || W.p <= 0 || !std::isfinite(W.p)) {
            W = cells_[c]; res.positivity_fixes++;
        }
        cells_[c] = W;
    }
    
    applyBoundary();
    fixes_ += res.positivity_fixes; 
    rcalls_ += res.riemann_calls; 
    fcalls_ += res.flux_calls;
    
    return res;
}

std::vector<PrimitiveVars> SemenovScheme::getSolution() const {
    return std::vector<PrimitiveVars>(cells_.begin()+2, cells_.begin()+n_+2);
}

std::vector<ConservativeVars> SemenovScheme::getConservativeSolution() const {
    std::vector<ConservativeVars> r(n_); 
    for(int i=0;i<n_;++i) r[i]=toConservative(cells_[i+2], gamma_); 
    return r;
}

void SemenovScheme::resetStatistics(){ 
    fixes_=rcalls_=fcalls_=0; 
}
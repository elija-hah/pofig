#include "scheme/maccormack_scalar.h"
#include <cmath>
#include <algorithm>

void MaccormackScalar::initialize(int n, double a, double xmin, double xmax){
    n_=n; a_=a; dx_=(xmax-xmin)/n; u_.assign(n,0.0);
}
void MaccormackScalar::setInitialData(const std::vector<double>& u){ u_=u; }

void MaccormackScalar::step(double dt){
    const int N=n_;
    auto idx=[&](int i){ return periodic()?((i%N+N)%N):std::min(std::max(i,0),N-1); };
    
    // предиктор: u* = u - (dt/dx)(f_{i+1}-f_i)
    std::vector<double> us(N);
    for(int i=0;i<N;++i){
        double fi = flux(u_[i]), fi1 = flux(u_[idx(i+1)]);
        us[i] = u_[i] - (dt/dx_)*(fi1 - fi);
    }
    
    // корректор: u^{n+1} = 0.5*(u + u* - (dt/dx)(f*_i - f*_{i-1}))
    std::vector<double> un(N);
    for(int i=0;i<N;++i){
        double fsi = flux(us[i]), fsim = flux(us[idx(i-1)]);
        un[i] = 0.5*(u_[i] + us[i] - (dt/dx_)*(fsi - fsim));
    }
    u_=un;
}
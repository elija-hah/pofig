#include "scheme/reconstruction_semenov.h"
#include <cmath>
#include <algorithm>
#include <iostream>

static double sgn(double x){ return (x>0.0)?1.0:((x<0.0)?-1.0:0.0); }
static double minmod2(double a,double b){ if(a*b<=0.0)return 0.0; return std::fabs(a)<=std::fabs(b)?a:b; }
static double vanleer2(double a,double b){ if(a*b<=0.0)return 0.0; return 2.0*a*b/(a+b); }

static std::vector<double> initial_slopes(const std::vector<double>& u, SlopeStart st, bool periodic){
    const int N=(int)u.size();
    auto idx=[&](int i){ return periodic?((i%N+N)%N):std::min(std::max(i,0),N-1); };
    std::vector<double> s(N,0.0);
    auto dL=[&](int i){ return u[i]-u[idx(i-1)]; };
    auto dR=[&](int i){ return u[idx(i+1)]-u[i]; };
    for(int i=0;i<N;++i){
        double a=dL(i),b=dR(i);
        switch(st){
            case SlopeStart::Zero: s[i]=0.0; break;
            case SlopeStart::Minmod: s[i]=minmod2(a,b); break;
            case SlopeStart::VanLeer: s[i]=vanleer2(a,b); break;
            case SlopeStart::ThirdOrder:{
                auto aR=[&](int j){ return (7.0*(u[j]+u[idx(j+1)])-(u[idx(j-1)]+u[idx(j+2)]))/12.0; };
                auto aL=[&](int j){ return (7.0*(u[idx(j-1)]+u[j])-(u[idx(j-2)]+u[idx(j+1)]))/12.0; };
                s[i]=aR(i)-aL(i); break; }
        }
    }
    return s;
}

static double slope_to_limit(const std::vector<double>& u,const std::vector<double>& s,int i,bool periodic){
    const int N=(int)u.size();
    auto idx=[&](int k){ return periodic?((k%N+N)%N):std::min(std::max(k,0),N-1); };
    double dL=u[i]-u[idx(i-1)], dR=u[idx(i+1)]-u[i];
    if(dL*dR<=0.0) return 0.0;
    double sL=s[idx(i-1)], sR=s[idx(i+1)];
    double m=std::min(2.0*std::fabs(dL)-std::fabs(sL), 2.0*std::fabs(dR)-std::fabs(sR));
    return sgn(dR)*std::max(0.0,m);
}

SemenovSlopes semenov_slopes(const std::vector<double>& u,SlopeStart start,SlopeMode mode,bool periodic){
    SemenovSlopes out; const int N=(int)u.size();
    out.s=initial_slopes(u,start,periodic); out.passes=0;
    if(N==0) return out;
    if(mode==SlopeMode::Sequential){
        for(int pass=0;pass<10;++pass){ bool ch=false;
            for(int i=0;i<N;++i){ double ns=slope_to_limit(u,out.s,i,periodic);
                if(ns!=out.s[i]){out.s[i]=ns;ch=true;} }
            if(ch)out.passes++; else break; }
    } else {
        for(int pass=0;pass<1000;++pass){
            std::vector<double> S(N);
            for(int i=0;i<N;++i) S[i]=slope_to_limit(u,out.s,i,periodic);
            bool ch=false;
            double max_diff=0;
            for(int i=0;i<N;++i){ double ns=out.s[i]+0.5*(S[i]-out.s[i]);
                max_diff=std::max(max_diff,std::fabs(ns-out.s[i]));
                if(ns!=out.s[i]){out.s[i]=ns;ch=true;} }
            if(ch)out.passes++; else break;
            if(max_diff<1e-10) break;
        }
    }
    return out;
}

SlopeStart parse_slope_start(const std::string& s){
    if(s=="zero") return SlopeStart::Zero;
    if(s=="minmod") return SlopeStart::Minmod;
    if(s=="vanleer") return SlopeStart::VanLeer;
    if(s=="third") return SlopeStart::ThirdOrder;
    return SlopeStart::Minmod;
}

SlopeMode parse_slope_mode(const std::string& s){
    return (s=="simultaneous"||s=="sim")?SlopeMode::Simultaneous:SlopeMode::Sequential;
}

static double tv_of_slopes(const std::vector<double>& u,const std::vector<double>& s,bool periodic){
    const int N=(int)u.size(); double tv=0;
    for(int i=0;i<N;++i) tv+=std::fabs(s[i]);
    auto idx=[&](int k){return periodic?((k%N+N)%N):std::min(std::max(k,0),N-1);};
    int m=periodic?N:N-1;
    for(int i=0;i<m;++i){ double d=u[idx(i+1)]-u[idx(i)]; tv+=std::fabs(d-0.5*(s[i]+s[idx(i+1)])); }
    return tv;
}

void check_semenov_limit(){
    // эталон 1: §15б.6, 13 ячеек, старт минмод, LR, free_exit
    std::vector<double> u1={0.20,0.20,0.25,0.60,0.90,1.00,1.10,1.35,1.50,1.40,1.00,0.60,0.60};
    auto r1=semenov_slopes(u1,SlopeStart::Minmod,SlopeMode::Sequential,false);
    std::vector<double> ref1={0,0,0.10,0.50,0.10,0.10,0.10,0.30,0,-0.20,-0.60,0,0};
    bool ok1=(r1.passes==1);
    for(int i=0;i<13;++i) if(std::fabs(r1.s[i]-ref1[i])>1e-9) ok1=false;
    double tv=tv_of_slopes(u1,r1.s,false);
    double sumD=0; for(int i=0;i+1<13;++i) sumD+=std::fabs(u1[i+1]-u1[i]);
    ok1=ok1&&std::fabs(tv-sumD)<1e-9&&std::fabs(tv-2.20)<1e-9;

    // эталон 2: §15б.8, 0,1,2,3, старт s=0, LR -> (2;0)
    std::vector<double> u2={0.0,1.0,2.0,3.0};
    auto r2=semenov_slopes(u2,SlopeStart::Zero,SlopeMode::Sequential,false);
    bool ok2=std::fabs(r2.s[1]-2.0)<1e-9&&std::fabs(r2.s[2]-0.0)<1e-9;

    // === ЭТАЛОН 3: одновременный на §15б.6 (ожидание s9≈-0.188, s10≈-0.612) ===
    auto r3=semenov_slopes(u1,SlopeStart::Minmod,SlopeMode::Simultaneous,false);
    bool ok3 = std::fabs(r3.s[9]-(-0.188))<0.005 && std::fabs(r3.s[10]-(-0.612))<0.005;
    std::cerr << "  [sim] s9=" << r3.s[9] << " s10=" << r3.s[10] << (ok3?" OK":" BAD") << "\n";

    std::cerr<<"[CHECK: SEMENOV_LIMIT] "<<(ok1&&ok2&&ok3?"PASSED":"FAILED")
             <<"  (passes="<<r1.passes<<", TV="<<tv<<", s1="<<r2.s[1]<<", s2="<<r2.s[2]<<")\n";
}

std::vector<double> initial_slopes_pub(const std::vector<double>& u, SlopeStart st, bool periodic){
    return initial_slopes(u, st, periodic);
}
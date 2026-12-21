#pragma once
#include <string>
#include <vector>
class AdvectionScheme {
public:
    void initialize(int n,double a,double x_min,double x_max);
    void setInitialData(const std::vector<double>& u);
    void setBoundaryType(const std::string& t){ boundary_type_=t; }
    void setReconMode(const std::string& m){ recon_mode_=m; }
    void step(double dt);
    const std::vector<double>& getSolution() const { return u_; }
    const std::vector<double>& getSlopes() const { return s_; }
    int getPasses() const { return passes_; }
    void resetStatistics(){ passes_=0; }
private:
    int n_=0; double a_=1.0, dx_=1.0;
    std::string boundary_type_="periodic", recon_mode_="minmod";
    std::vector<double> u_, s_;
    int passes_=0;
    bool periodic() const { return boundary_type_=="periodic"; }
};
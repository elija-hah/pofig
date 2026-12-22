#pragma once
#include <vector>
#include <string>

class MaccormackScalar {
public:
    void initialize(int n, double a, double x_min, double x_max);
    void setInitialData(const std::vector<double>& u);
    void setBoundaryType(const std::string& t){ boundary_type_=t; }
    void setFluxType(const std::string& f){ flux_type_=f; }  // "linear" или "hopf"
    void step(double dt);
    const std::vector<double>& getSolution() const { return u_; }
    void resetStatistics(){}
private:
    int n_=0; double a_=1.0, dx_=1.0;
    std::string boundary_type_="periodic", flux_type_="linear";
    std::vector<double> u_;
    bool periodic() const { return boundary_type_=="periodic"; }
    double flux(double u) const { return flux_type_=="hopf" ? 0.5*u*u : a_*u; }
};
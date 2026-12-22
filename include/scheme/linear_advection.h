#pragma once
#include <string>
#include <vector>

// Скалярные линейные схемы переноса u_t + a u_x = 0 (раздел 2, §5, §10).
// Все схемы консервативны: u_i^{n+1} = u_i - (dt/dx)(F_{i+1/2} - F_{i-1/2}).
class LinearAdvectionScheme {
public:
    void initialize(int n, double a, double x_min, double x_max);
    void setScheme(const std::string& name);
    void setBoundaryType(const std::string& t) { boundary_type_ = t; }
    void setInitialData(const std::vector<double>& u) { u_ = u; }
    void step(double dt);
    const std::vector<double>& getSolution() const { return u_; }

    static bool isLinear(const std::string& name);
private:
    int n_ = 0; double a_ = 1.0, dx_ = 1.0;
    std::string boundary_type_ = "periodic", scheme_ = "upwind";
    std::vector<double> u_;
    bool periodic() const { return boundary_type_ == "periodic"; }
};
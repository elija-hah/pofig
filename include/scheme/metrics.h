#pragma once
#include <string>
#include <vector>
#include <functional> 
#include "core/variables.h"
#include "riemann/exact_solver.h"

// Усреднённое точное решение по ячейкам (квадратура). x_min — левая граница домена.
std::vector<double> computeExactAveraged(
    const ExactRiemannSolver& exact_solver,
    const PrimitiveVars& W_L, const PrimitiveVars& W_R,
    double gamma, double x0, double tout,
    double x_min, int n_cells, double dx,
    int quadrature_points);

// Усреднённое точное решение для гладкого теста (энтропийная волна).
std::vector<double> computeExactAveragedSmooth(
    int n_cells, double dx, double x_min,
    double amp, double u_const, double tout);

// L1 по плотности от УЖЕ усреднённого точного решения (без повторной квадратуры).
double computeL1FromAveraged(const std::vector<PrimitiveVars>& numerical,
                             const std::vector<double>& exact_averaged);

double computeTV(const std::vector<PrimitiveVars>& solution);
double computeTVFromAveraged(const std::vector<double>& rho_avg);
double computeTVPlus(const std::vector<PrimitiveVars>& numerical,
                     const std::vector<double>& exact_averaged);

bool checkPositivity(const std::vector<PrimitiveVars>& solution);
bool hasMetric(const std::vector<std::string>& metrics, const std::string& name);

double computeLinfFromAveraged(const std::vector<PrimitiveVars>& numerical,
                               const std::vector<double>& exact_averaged);

double computeLinfScalar(const std::vector<double>& numerical,
                         const std::vector<double>& exact);

// Точное среднее по ячейке численной квадратурой (nq точек).
double cellAverage(const std::function<double(double)>& f,
                   double xl, double xr, int nq);

// L1/Linf по маске (для adv_step/adv_sin2).
double computeL1Masked(const std::vector<double>& u, const std::vector<double>& e,
                       const std::vector<char>& mask, double dx);
double computeLinfMasked(const std::vector<double>& u, const std::vector<double>& e,
                         const std::vector<char>& mask);
// TV скалярной сеточной функции (10.1), периодическое замыкание.
double computeTVScalar(const std::vector<double>& u);
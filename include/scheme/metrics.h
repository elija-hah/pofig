#pragma once
#include <vector>
#include "core/variables.h"
#include "riemann/exact_solver.h"

// Среднее точного решения по плотности в каждой ячейке (квадратура midpoint).
// Область [0,1], n_cells ячеек, dx = 1/n_cells. quadrature_points >= 16.
std::vector<double> computeExactAveraged(
    const ExactRiemannSolver& exact_solver,
    const PrimitiveVars& W_L, const PrimitiveVars& W_R,
    double gamma, double x0, double tout,
    int n_cells, double dx,
    int quadrature_points = 16);

// П. 1.6: ошибка L1 по плотности
double computeL1Error(const std::vector<PrimitiveVars>& numerical,
                      const ExactRiemannSolver& exact_solver,
                      const PrimitiveVars& W_L, const PrimitiveVars& W_R,
                      double gamma, double x0, double tout,
                      int quadrature_points = 16);

double computeL1ErrorSmooth(const std::vector<PrimitiveVars>& numerical,
                            double amp, double u_const, double tout);

// Полная вариация плотности
double computeTV(const std::vector<PrimitiveVars>& solution);

// П. 1.7: лишняя полная вариация
double computeTVPlus(const std::vector<PrimitiveVars>& numerical,
                     const std::vector<double>& exact_averaged);

// П. 1.5: проверка положительности и числовости
bool checkPositivity(const std::vector<PrimitiveVars>& solution);
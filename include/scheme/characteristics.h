#pragma once
#include "core/variables.h"
#include <vector>

// Матрица правых собственных векторов R для 1D Euler (Toro, eq. 8.15)
// Столбцы соответствуют собственным значениям λ₁=u-a, λ₂=u, λ₃=u+a
// R = | 1      1      1     |
//     | u-a    u      u+a   |
//     | H-ua   u²/2   H+ua  |
// где H = (E+p)/ρ — полная энтальпия

// Вычислить матрицу R по состоянию W (примитивные переменные)
// Возвращает 3×3 матрицу в виде вектора векторов (row-major)
std::vector<std::vector<double>> computeR(const PrimitiveVars& W, double gamma);

// Вычислить обратную матрицу R^{-1} (Toro, eq. 8.16)
std::vector<std::vector<double>> computeR_inv(const PrimitiveVars& W, double gamma);

// Переход от консервативных U к характеристическим w = R^{-1} * U
// W_face — состояние на грани (для вычисления R)
std::vector<double> to_characteristic(const ConservativeVars& U, 
                                       const PrimitiveVars& W_face, 
                                       double gamma);

// Обратный переход: U = R * w
ConservativeVars from_characteristic(const std::vector<double>& w, 
                                      const PrimitiveVars& W_face, 
                                      double gamma);

// Умножение матрицы 3×3 на вектор 3×1
std::vector<double> mat_vec_mul(const std::vector<std::vector<double>>& A, 
                                 const std::vector<double>& v);
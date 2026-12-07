#pragma once
#include <vector>
#include "core/variables.h"

// Ограничитель minmod (формула 15а.4)
double minmod(double a, double b);

// Приращения для реконструкции (формула 15а.4)
struct Increments {
    double drho;
    double du;
    double dp;
};

// Вычислить приращения в ячейке i
// cells — массив ячеек (включая фиктивные)
// i — индекс ячейки (от 1 до n, где 0 и n+1 — фиктивные)
Increments computeIncrements(const std::vector<PrimitiveVars>& cells, int i);

// Реконструкция на грани i+1/2 (формула 15а.2)
// Возвращает W^L_{i+1/2} и W^R_{i+1/2}
void reconstruct(const std::vector<PrimitiveVars>& cells, int i,
                 const Increments& inc_i, const Increments& inc_ip1,
                 PrimitiveVars& W_left, PrimitiveVars& W_right);
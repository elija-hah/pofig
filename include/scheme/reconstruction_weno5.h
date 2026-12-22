#pragma once
#include "core/variables.h"
#include <vector>

struct WENO5Face {
    PrimitiveVars W_left;
    PrimitiveVars W_right;
    double w0, w1, w2;  // веса левого состояния (для полосы)
};

// Реконструкция WENO-5 на грани m (между cells[m] и cells[m+1])
// cells — примитивные переменные
// check_weights — если true, прогнать CHECK: WENO5_WEIGHTS на данных §22.5
WENO5Face reconstruct_weno5(const std::vector<PrimitiveVars>& cells, int m,
                            double gamma, bool check_weights = false);

void check_weno5_weights(); 
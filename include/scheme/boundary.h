#pragma once
#include "core/variables.h"
#include <vector>
#include <string>
#include <algorithm>
// Применяет граничные условия к массиву cells (размер n + 2*kghost),
// где основные ячейки [kghost .. kghost+n-1].
// CHECK: BOUNDARY
inline void applyBoundary(std::vector<PrimitiveVars>& cells, int n,
                          const std::string& type, int kghost) {
    if (n<=0) return;
    int L = kghost, R = kghost + n - 1;   // границы основной области
    if (type=="periodic") {
        for (int g=0; g<kghost; ++g){ cells[L-1-g]=cells[R-g]; cells[R+1+g]=cells[L+g]; }
    } else if (type=="reflective") {      // стенка: зеркально по u
        for (int g=0; g<kghost; ++g){
            cells[L-1-g]=cells[L+g];   cells[L-1-g].u=-cells[L-1-g].u;
            cells[R+1+g]=cells[R-g];   cells[R+1+g].u=-cells[R+1+g].u;
        }
    } else { // free_exit: нулевой градиент (экстраполяция)
        for (int g=0; g<kghost; ++g){ cells[L-1-g]=cells[L]; cells[R+1+g]=cells[R]; }
    }
}
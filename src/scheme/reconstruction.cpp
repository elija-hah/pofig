#include "scheme/reconstruction.h"
#include <cmath>

// Ограничитель minmod (формула 15а.4)
double minmod(double a, double b) {
    if (a * b <= 0.0) {
        return 0.0;  // противоположные знаки или ноль
    }
    if (std::fabs(a) <= std::fabs(b)) {
        return a;  // |a| ≤ |b| и ab > 0
    }
    return b;  // |b| < |a| и ab > 0
}

// Вычислить приращения в ячейке i (формула 15а.4)
// cells — массив ячеек (включая фиктивные)
// i — индекс ячейки (от 1 до n, где 0 и n+1 — фиктивные)
Increments computeIncrements(const std::vector<PrimitiveVars>& cells, int i) {
    Increments inc;
    
    // Приращения по каждой компоненте: minmod(W_i - W_{i-1}, W_{i+1} - W_i)
    inc.drho = minmod(cells[i].rho - cells[i-1].rho, cells[i+1].rho - cells[i].rho);
    inc.du   = minmod(cells[i].u   - cells[i-1].u,   cells[i+1].u   - cells[i].u);
    inc.dp   = minmod(cells[i].p   - cells[i-1].p,   cells[i+1].p   - cells[i].p);
    
    return inc;
}

// Реконструкция на грани i+1/2 (формула 15а.2)
// Возвращает W^L_{i+1/2} и W^R_{i+1/2}
// CHECK: KOLGAN_RECON
void reconstruct(const std::vector<PrimitiveVars>& cells, int i,
                 const Increments& inc_i, const Increments& inc_ip1,
                 PrimitiveVars& W_left, PrimitiveVars& W_right) {
    
    // W^L_{i+1/2} = W_i + (1/2)ΔW_i
    W_left.rho = cells[i].rho + 0.5 * inc_i.drho;
    W_left.u   = cells[i].u   + 0.5 * inc_i.du;
    W_left.p   = cells[i].p   + 0.5 * inc_i.dp;
    
    // W^R_{i+1/2} = W_{i+1} - (1/2)ΔW_{i+1}
    W_right.rho = cells[i+1].rho - 0.5 * inc_ip1.drho;
    W_right.u   = cells[i+1].u   - 0.5 * inc_ip1.du;
    W_right.p   = cells[i+1].p   - 0.5 * inc_ip1.dp;
}
#include "scheme/reconstruction_eno3.h"
#include "scheme/characteristics.h"
#include "core/variables.h"
#include "core/eos.h"
#include "scheme/limiter_positive.h"
#include <cmath>
#include <algorithm>

ReconVars parse_recon_vars(const std::string& s) {
    if (s == "conservative") return ReconVars::Conservative;
    if (s == "primitive")    return ReconVars::Primitive;
    return ReconVars::Characteristic;
}

// comps[0..5] = u_{m-2}..u_{m+3}; грань x_{m+1/2} между comps[2] и comps[3].

static double delta1(const std::vector<double>& u, int j) { return u[j+1] - u[j]; }
static double delta2(const std::vector<double>& u, int j) { return u[j+1] - 2.0*u[j] + u[j-1]; }

// Значение на ПРАВОЙ грани ячейки m (левое состояние W^L), шаблон t (21.3)
static double value_right_face(const std::vector<double>& c, int t) {
    switch (t) {
        case 0: return (1.0/3.0)*c[0] - (7.0/6.0)*c[1] + (11.0/6.0)*c[2];
        case 1: return -(1.0/6.0)*c[1] + (5.0/6.0)*c[2] + (1.0/3.0)*c[3];
        default:return (1.0/3.0)*c[2] + (5.0/6.0)*c[3] - (1.0/6.0)*c[4];
    }
}
// Значение на ЛЕВОЙ грани ячейки m+1 (правое состояние W^R), зеркало (21.3)
static double value_left_face(const std::vector<double>& c, int t) {
    switch (t) {
        case 0: return (1.0/3.0)*c[5] - (7.0/6.0)*c[4] + (11.0/6.0)*c[3];
        case 1: return -(1.0/6.0)*c[4] + (5.0/6.0)*c[3] + (1.0/3.0)*c[2];
        default:return (1.0/3.0)*c[3] + (5.0/6.0)*c[2] - (1.0/6.0)*c[1];
    }
}

// Единый выбор шаблона по всем компонентам (согласованно через R), §21.10.
// Сумма абсолютных разностей (без нормировки).
static double sdelta1(const std::vector<std::vector<double>>& comps, int j) {
    double s = 0; for (const auto& c : comps) s += std::fabs(delta1(c, j)); return s;
}
static double sdelta2(const std::vector<std::vector<double>>& comps, int j) {
    double s = 0; for (const auto& c : comps) s += std::fabs(delta2(c, j)); return s;
}

// ЛЕВОЕ состояние: центр ячейки m (index 2), грань справа.
static int choose_template_left(const std::vector<std::vector<double>>& comps) {
    if (sdelta1(comps, 1) < sdelta1(comps, 2)) {
        return (sdelta2(comps, 1) < sdelta2(comps, 2)) ? 0 : 1;
    } else {
        return (sdelta2(comps, 2) < sdelta2(comps, 3)) ? 1 : 2;
    }
}

// ПРАВОЕ состояние: центр ячейки m+1 (index 3), грань слева.
static int choose_template_right(const std::vector<std::vector<double>>& comps) {
    if (sdelta1(comps, 2) < sdelta1(comps, 3)) {
        return (sdelta2(comps, 2) < sdelta2(comps, 3)) ? 2 : 1;
    } else {
        return (sdelta2(comps, 3) < sdelta2(comps, 4)) ? 1 : 0;
    }
}

// CHECK: ENO3_RECON

ENO3Face reconstruct_eno3(const std::vector<PrimitiveVars>& cells, int m,
                          double gamma, ReconVars mode) {
    ENO3Face out;
    const int n = (int)cells.size();
    auto safe = [&](int idx){ return std::min(std::max(idx, 0), n-1); };

    const PrimitiveVars Wf = {
        0.5*(cells[m].rho + cells[m+1].rho),
        0.5*(cells[m].u   + cells[m+1].u),
        0.5*(cells[m].p   + cells[m+1].p)
    };

    std::vector<std::vector<double>> comps(3, std::vector<double>(6));

    if (mode == ReconVars::Characteristic) {
        for (int j = 0; j < 6; ++j) {
            ConservativeVars U = toConservative(cells[safe(m - 2 + j)], gamma);
            auto w = to_characteristic(U, Wf, gamma);
            comps[0][j] = w[0]; comps[1][j] = w[1]; comps[2][j] = w[2];
        }
    } else {
        for (int j = 0; j < 6; ++j) {
            int idx = safe(m - 2 + j);
            if (mode == ReconVars::Conservative) {
                ConservativeVars U = toConservative(cells[idx], gamma);
                comps[0][j] = U.rho; comps[1][j] = U.rho_u; comps[2][j] = U.E;
            } else {
                comps[0][j] = cells[idx].rho;
                comps[1][j] = cells[idx].u;
                comps[2][j] = cells[idx].p;
            }
        }
    }

    int tL = choose_template_left(comps);
    int tR = choose_template_right(comps);
    out.tmpl_left  = tL;
    out.tmpl_right = tR;

    double vL[3], vR[3];
    for (int k = 0; k < 3; ++k) {
        vL[k] = value_right_face(comps[k], tL);
        vR[k] = value_left_face (comps[k], tR);
    }

    if (mode == ReconVars::Characteristic) {
        out.W_left  = toPrimitive(from_characteristic({vL[0],vL[1],vL[2]}, Wf, gamma), gamma);
        out.W_right = toPrimitive(from_characteristic({vR[0],vR[1],vR[2]}, Wf, gamma), gamma);
    } else if (mode == ReconVars::Conservative) {
        out.W_left  = toPrimitive({vL[0],vL[1],vL[2]}, gamma);
        out.W_right = toPrimitive({vR[0],vR[1],vR[2]}, gamma);
    } else {
        out.W_left  = {vL[0], vL[1], vL[2]};
        out.W_right = {vR[0], vR[1], vR[2]};
    }
    if (!(out.W_left.rho>0 && out.W_left.p>0 && std::isfinite(out.W_left.p)))
        out.W_left = limit_positive(out.W_left, cells[m], gamma);
    if (!(out.W_right.rho>0 && out.W_right.p>0 && std::isfinite(out.W_right.p)))
        out.W_right = limit_positive(out.W_right, cells[m+1], gamma);
    return out;
}
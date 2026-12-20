#pragma once
#include "core/variables.h"
#include <vector>
#include <string>

enum class ReconVars { Characteristic, Conservative, Primitive };

struct ENO3Face {
    PrimitiveVars W_left;
    PrimitiveVars W_right;
    int tmpl_left;   // шаблон для грани x_{m+1/2} слева (состояние W^L)
    int tmpl_right;  // шаблон для грани x_{m+1/2} справа (состояние W^R)
};

// Скалярная ENO-3: значение на правой грани ячейки i и на левой грани ячейки i+1
// u_bar — массив средних (глобальная нумерация), i — индекс левой ячейки грани
// Возвращает (value_at_x_{i+1/2} from left, value_at_x_{i+1/2} from right, tmpl_left, tmpl_right)
struct ENO3Scalar { double vL, vR; int tL, tR; };
ENO3Scalar eno3_scalar(const std::vector<double>& u_bar, int i);

// Реконструкция на грани m (между cells[m] и cells[m+1])
// cells — примитивные переменные (всегда; для консервативного режима внутри конвертируем)
// mode — какие переменные реконструируем
ENO3Face reconstruct_eno3(const std::vector<PrimitiveVars>& cells, int m,
                          double gamma, ReconVars mode);

ReconVars parse_recon_vars(const std::string& s);
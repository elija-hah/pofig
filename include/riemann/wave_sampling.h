#pragma once
#include "core/variables.h"
#include "riemann_result.h"

PrimitiveVars sampleSolution(double S,
                             const PrimitiveVars& W_L,
                             const PrimitiveVars& W_R,
                             const RiemannResult& res,
                             double gamma);
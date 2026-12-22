#include "scheme/characteristics.h"
#include "core/eos.h"
#include <cmath>

std::vector<double> mat_vec_mul(const std::vector<std::vector<double>>& A,
                                 const std::vector<double>& v) {
    std::vector<double> r(3, 0.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i] += A[i][j] * v[j];
    return r;
}

// Обратная матрица 3x3 через адъюнкту (гарантированно R * R_inv = I).
static std::vector<std::vector<double>> inv3x3(const std::vector<std::vector<double>>& A) {
    double a = A[0][0], b = A[0][1], c = A[0][2];
    double d = A[1][0], e = A[1][1], f = A[1][2];
    double g = A[2][0], h = A[2][1], i = A[2][2];

    double det = a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g);
    if (std::abs(det) < 1e-30) det = (det >= 0 ? 1e-30 : -1e-30);
    double id = 1.0 / det;

    std::vector<std::vector<double>> R(3, std::vector<double>(3));
    R[0][0] = (e*i - f*h) * id;
    R[0][1] = (c*h - b*i) * id;
    R[0][2] = (b*f - c*e) * id;
    R[1][0] = (f*g - d*i) * id;
    R[1][1] = (a*i - c*g) * id;
    R[1][2] = (c*d - a*f) * id;
    R[2][0] = (d*h - e*g) * id;
    R[2][1] = (b*g - a*h) * id;
    R[2][2] = (a*e - b*d) * id;
    return R;
}

// CHECK: CHAR_VARS

std::vector<std::vector<double>> computeR(const PrimitiveVars& W, double gamma) {
    double a = soundSpeed(W.rho, W.p, gamma);
    double H = specificEnthalpy(W.rho, W.u, W.p, gamma);  // H = e + p/rho + u^2/2
    return {
        {1.0, 1.0, 1.0},
        {W.u - a, W.u, W.u + a},
        {H - W.u * a, 0.5 * W.u * W.u, H + W.u * a}
    };
}

std::vector<std::vector<double>> computeR_inv(const PrimitiveVars& W, double gamma) {
    return inv3x3(computeR(W, gamma));
}

std::vector<double> to_characteristic(const ConservativeVars& U,
                                       const PrimitiveVars& W_face,
                                       double gamma) {
    auto R_inv = computeR_inv(W_face, gamma);
    return mat_vec_mul(R_inv, {U.rho, U.rho_u, U.E});
}

ConservativeVars from_characteristic(const std::vector<double>& w,
                                      const PrimitiveVars& W_face,
                                      double gamma) {
    auto R = computeR(W_face, gamma);
    auto U = mat_vec_mul(R, w);
    return {U[0], U[1], U[2]};
}
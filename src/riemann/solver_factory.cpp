#include "riemann/solver_factory.h"
#include "riemann/exact_solver.h"
#include "riemann/hllc_solver.h"
#include <stdexcept>

std::unique_ptr<IRiemannSolver> createSolver(const std::string& name) {
    if (name == "exact") {
        return std::make_unique<ExactRiemannSolver>();
    }
    if (name == "hllc") {
        return std::make_unique<HLLCSolver>();
    }
    // if (name == "hll") {
    //     return std::make_unique<HLLSolver>();
    // }
    // if (name == "roe") {
    //     return std::make_unique<RoeSolver>();
    // }
    
    throw std::runtime_error("Неизвестный решатель: " + name 
        + ". Доступные: exact, hll, hllc, roe");
}
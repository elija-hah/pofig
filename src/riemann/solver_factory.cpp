#include "riemann/solver_factory.h"
#include "riemann/exact_solver.h"
#include "riemann/hllc_solver.h"
#include "riemann/hll_solver.h"
#include "riemann/roe_solver.h"
#include "riemann/osher_solver.h"
#include <stdexcept>

// CHECK: RIEMANN_FACTORY
std::unique_ptr<IRiemannSolver> createSolver(const std::string& name) {
    if (name == "exact") return std::make_unique<ExactRiemannSolver>();

    if (name == "hllc") return std::make_unique<HLLCSolver>();

    if (name == "hll") return std::make_unique<HLLSolver>();

    if (name == "roe" || name == "roe_nofix") {
        auto s = std::make_unique<RoeSolver>();
        s->setEntropyFix(name == "roe");
        s->setFallbackToHLL(false);
        return s;
    }

    if (name == "osher") return std::make_unique<OsherSolver>();

    throw std::runtime_error("Неизвестный решатель: " + name 
        + ". Доступные: exact, hll, hllc, roe, osher");
}
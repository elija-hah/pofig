#pragma once
#include <memory>
#include <string>
#include "iriemann_solver.h"

std::unique_ptr<IRiemannSolver> createSolver(const std::string& name);
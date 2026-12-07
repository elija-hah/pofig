#pragma once
#include <memory>
#include <string>
#include "scheme/ischeme.h"

std::unique_ptr<IScheme> createScheme(const std::string& name);
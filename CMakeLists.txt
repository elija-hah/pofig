cmake_minimum_required(VERSION 3.16)
project(gas_dynamics LANGUAGES CXX)

# Требование задания: C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# --- Подключение зависимостей через FetchContent ---
include(FetchContent)

# 1. GoogleTest v1.14.0
FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# 2. nlohmann/json v3.11.3
FetchContent_Declare(
    json
    URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz
)
FetchContent_MakeAvailable(json)

# --- Исходные файлы ядра (точное решение) ---
set(CORE_SOURCES
    src/core/variables.cpp
    src/riemann/exact_solver.cpp
    src/riemann/wave_sampling.cpp
    src/riemann/flux.cpp
    src/riemann/solver_factory.cpp
    src/riemann/hllc_solver.cpp
    src/riemann/hll.cpp
    src/riemann/roe.cpp
    src/riemann/osher.cpp
)

# --- Исходные файлы схем (разностные схемы) ---
set(SCHEME_SOURCES
    src/scheme/godunov_scheme.cpp
    src/scheme/godunov_kolgan_scheme.cpp
    src/scheme/godunov_kolgan_rodionov_scheme.cpp
    src/scheme/scheme_factory.cpp
    src/scheme/reconstruction.cpp
    src/scheme/metrics.cpp
    src/scheme/characteristics.cpp
    src/scheme/reconstruction_eno3.cpp
    src/scheme/eno3_scheme.cpp
    src/scheme/reconstruction_weno5.cpp
    src/scheme/weno5_scheme.cpp
    src/scheme/reconstruction_semenov.cpp
    src/scheme/advection_scheme.cpp
    src/scheme/semenov_scheme.cpp
    src/scheme/maccormack_scheme.cpp
    src/scheme/maccormack_scalar.cpp
    src/scheme/linear_advection.cpp
)

# --- Создаём статическую библиотеку ядра (prac15 + схемы) ---
add_library(gas_core STATIC ${CORE_SOURCES} ${SCHEME_SOURCES})
target_include_directories(gas_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(gas_core PUBLIC nlohmann_json::nlohmann_json)

# --- Флаги компиляции (для всех таргетов, требование 1.2: сборка без предупреждений) ---
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    add_compile_options(-g -O0)
else()
    add_compile_options(-O3 -DNDEBUG)
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# === prac15 (не трогаем) ===

# --- Исполняемый файл для тестов Торо (точное решение) ---
add_executable(run_toro tests/run_toro.cpp)
target_link_libraries(run_toro PRIVATE gas_core gas_runner gtest_main)

enable_testing()
include(GoogleTest)
gtest_discover_tests(run_toro)

# --- Основной исполняемый файл для генерации CSV (точное решение) ---
add_executable(main apps/main.cpp)
target_link_libraries(main PRIVATE gas_core nlohmann_json::nlohmann_json)

# === 15а: слой runner ===

add_library(gas_runner STATIC
    src/runner/scheme_runner.cpp
    src/runner/task_runner.cpp
)
target_include_directories(gas_runner PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(gas_runner PUBLIC gas_core nlohmann_json::nlohmann_json)

# --- Одна команда на серию расчётов (задания 15а) ---
add_executable(run_task apps/run_task.cpp)
target_link_libraries(run_task PRIVATE gas_runner)

# --- Отладка одного прогона (тонкая обёртка над runOne) ---
# ВНИМАНИЕ: этот блок был раньше (со ссылкой на gas_core) — его НУЖНО УДАЛИТЬ,
# а ниже оставить только один add_executable(run_schemes ...).
add_executable(run_schemes apps/run_schemes.cpp)
target_link_libraries(run_schemes PRIVATE gas_runner nlohmann_json::nlohmann_json)


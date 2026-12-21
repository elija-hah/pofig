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
    src/scheme/cross_scheme.cpp
    src/scheme/maccormack_scheme.cpp
    src/scheme/maccormack_scalar.cpp
)

# --- Создаём статическую библиотеку ядра (prac15 + схемы) ---
add_library(gas_core STATIC ${CORE_SOURCES} ${SCHEME_SOURCES})
target_include_directories(gas_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(gas_core PUBLIC nlohmann_json::nlohmann_json)

# --- Флаги компиляции ---
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(gas_core PRIVATE -Wall -Wextra -Wpedantic)
    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        target_compile_options(gas_core PRIVATE -g -O0)
    else()
        target_compile_options(gas_core PRIVATE -O3 -DNDEBUG)
    endif()
endif()

# === prac15 (не трогаем) ===

# --- Исполняемый файл для тестов Торо (точное решение) ---
add_executable(run_toro tests/run_toro.cpp)
target_link_libraries(run_toro PRIVATE gas_core gtest_main)

# Регистрация тестов для запуска одной командой ctest
enable_testing()
add_test(NAME toro_all COMMAND run_toro)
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


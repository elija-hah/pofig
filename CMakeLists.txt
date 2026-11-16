cmake_minimum_required(VERSION 3.16)
project(gas_dynamics LANGUAGES CXX)

# Требование задания: C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Задел на распараллеливание (п. 2.6, 2.7)
option(USE_MPI "Enable MPI support" OFF)
option(USE_OPENMP "Enable OpenMP support" OFF)

# --- Подключение зависимостей через FetchContent ---
include(FetchContent)

# 1. GoogleTest v1.14.0
FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# 2. nlohmann/json v3.11.3 (понадобится для main.cpp позже)
FetchContent_Declare(
    json
    URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz
)
FetchContent_MakeAvailable(json)

# --- Исходные файлы ядра ---
set(CORE_SOURCES
    src/core/variables.cpp
    src/riemann/exact_solver.cpp
    src/riemann/wave_sampling.cpp
    src/riemann/flux.cpp
    src/riemann/solver_factory.cpp
)

# Создаем статическую библиотеку ядра (п. 2.6)
add_library(gas_core STATIC ${CORE_SOURCES})
target_include_directories(gas_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(gas_core PUBLIC nlohmann_json::nlohmann_json)

# Флаги компиляции (п. 2.6)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(gas_core PRIVATE -Wall -Wextra -Wpedantic)
    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        target_compile_options(gas_core PRIVATE -g -O0)
        # Раскомментируйте для строгой отладки:
        # target_compile_options(gas_core PRIVATE -fsanitize=address,undefined)
        # target_link_options(gas_core PRIVATE -fsanitize=address,undefined)
    else()
        target_compile_options(gas_core PRIVATE -O3 -DNDEBUG)
    endif()
endif()

# --- Исполняемый файл для тестов Торо ---
add_executable(run_toro tests/run_toro.cpp)
target_link_libraries(run_toro PRIVATE gas_core gtest_main)

# Регистрация тестов для запуска одной командой ctest (п. 2.8)
enable_testing()
add_test(NAME toro_all COMMAND run_toro)

include(GoogleTest)
gtest_discover_tests(run_toro)

# --- Основной исполняемый файл для генерации CSV ---
add_executable(main apps/main.cpp)
target_link_libraries(main PRIVATE gas_core)
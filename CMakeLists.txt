cmake_minimum_required(VERSION 3.16)
project(LidCavityCPP LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(LIDCAVITY_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(LIDCAVITY_ENABLE_OPENMP "Enable OpenMP in the shared production solver" OFF)
if(LIDCAVITY_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
endif()

function(lidcavity_apply_warnings target)
    if(LIDCAVITY_ENABLE_OPENMP)
        target_link_libraries(${target} PRIVATE OpenMP::OpenMP_CXX)
    endif()
    target_compile_options(${target} PRIVATE
        -Wall -Wextra -Wpedantic -Wconversion -Wshadow
    )
    if(LIDCAVITY_ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(${target} PRIVATE -fsanitize=address,undefined)
    endif()
endfunction()

add_executable(lid_cavity src/lid_cavity.cpp)
lidcavity_apply_warnings(lid_cavity)

add_library(lidcavity_verification
    src/verification/operators.cpp
    src/verification/poisson.cpp
    src/verification/convergence.cpp
)
target_include_directories(lidcavity_verification PUBLIC include)
lidcavity_apply_warnings(lidcavity_verification)

enable_testing()

function(add_lidcavity_test target source)
    add_executable(${target} ${source})
    target_link_libraries(${target} PRIVATE lidcavity_verification)
    lidcavity_apply_warnings(${target})
    add_test(NAME ${target} COMMAND ${target})
endfunction()

add_lidcavity_test(test_operators tests/test_operators.cpp)
add_lidcavity_test(test_poisson tests/test_poisson.cpp)
add_lidcavity_test(test_convergence tests/test_convergence.cpp)
add_lidcavity_test(test_production_momentum tests/test_production_momentum.cpp)
add_lidcavity_test(test_manufactured_momentum tests/test_manufactured_momentum.cpp)
add_lidcavity_test(test_multigrid tests/test_multigrid.cpp)

add_test(
    NAME canonical_cavity_regression
    COMMAND lid_cavity
        --single
        --N 32
        --Re 100
        --scheme upwind
        --pressure RBSOR
        --strict
        --no-fields
)
set_tests_properties(canonical_cavity_regression PROPERTIES TIMEOUT 120)

add_test(NAME canonical_multigrid_regression COMMAND lid_cavity
    --single --N 32 --Re 100 --scheme upwind --pressure MG --strict --no-fields)
set_tests_properties(canonical_multigrid_regression PROPERTIES TIMEOUT 120 RUN_SERIAL TRUE)

if(LIDCAVITY_ENABLE_OPENMP)
    add_lidcavity_test(test_openmp_equivalence tests/test_openmp_equivalence.cpp)
    set_tests_properties(test_openmp_equivalence PROPERTIES TIMEOUT 120)
endif()

cmake_minimum_required(VERSION 3.16)
project(ClusterBall LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(FetchContent)

add_library(clusterball_core
    src/cal/calculator.cpp
    src/cal/neighbor_list.cpp
    src/cal/potential.cpp
    src/core/atom.cpp
    src/core/atom_mass.cpp
    src/core/boundary_conditions.cpp
    src/core/command_queue.cpp
    src/core/dynamics.cpp
    src/core/element_database.cpp
    src/core/semf.cpp
    src/core/simulation_session.cpp
    src/core/system.cpp
    src/core/units.cpp
    src/random/random_engine.cpp
    src/initialization/velocity_initializer.cpp
    src/thermodynamics/temperature.cpp
)
target_include_directories(clusterball_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_features(clusterball_core PUBLIC cxx_std_17)

option(CLUSTERBALL_BUILD_CLI "Build the audit-only command line interface" OFF)
if(CLUSTERBALL_BUILD_CLI)
    FetchContent_Declare(
        CLI11
        GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
        GIT_TAG v2.7.2
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(CLI11)
    add_executable(clusterball
        app/cli/main.cpp
        app/cli/commands.cpp
        app/cli/runtime.cpp
        app/cli/state_store.cpp
    )
    target_link_libraries(clusterball PRIVATE clusterball_core CLI11::CLI11)
endif()

option(CLUSTERBALL_BUILD_TESTS "Build ClusterBall unit and regression tests" OFF)
if(CLUSTERBALL_BUILD_TESTS)
    enable_testing()
    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG v1.17.0
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(googletest)
    add_executable(clusterball_domain_tests tests/unit/test_domains.cpp app/cli/runtime.cpp app/cli/state_store.cpp)
    target_link_libraries(clusterball_domain_tests PRIVATE clusterball_core GTest::gtest_main)
    include(GoogleTest)
    gtest_discover_tests(clusterball_domain_tests)
    add_executable(clusterball_session_tests tests/test_simulation_session.cpp)
    target_link_libraries(clusterball_session_tests PRIVATE clusterball_core)
    add_test(NAME clusterball_session_tests COMMAND clusterball_session_tests)
endif()

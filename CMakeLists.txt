cmake_minimum_required(VERSION 3.14)

project(HomotopyContinuationCpp)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Enable FetchContent for downloading dependencies
include(FetchContent)

# Download and configure xsimd automatically
FetchContent_Declare(
    xsimd
    GIT_REPOSITORY https://github.com/xtensor-stack/xsimd.git
    GIT_TAG 10.0.0
    GIT_SHALLOW TRUE
)

FetchContent_MakeAvailable(xsimd)

# Create header-only library
add_library(HomotopyContinuation INTERFACE)
target_include_directories(HomotopyContinuation INTERFACE include)
target_link_libraries(HomotopyContinuation INTERFACE xsimd)

# Test executables
add_executable(test_basic test/test_basic.cpp)
add_executable(test_polynomial test/test_polynomial.cpp)
add_executable(test_polynomial_basic test/test_polynomial_basic.cpp)
add_executable(test_newton test/test_newton.cpp)
add_executable(test_path_tracker test/test_path_tracker.cpp)
add_executable(test_solver test/test_solver.cpp)
add_executable(test_endgame_tracker test/test_endgame_tracker.cpp)
add_executable(test_complex_systems test/test_complex_systems.cpp)
add_executable(test_root_cluster test/test_root_cluster.cpp)
add_executable(test_simple_root_cluster test/test_simple_root_cluster.cpp)
add_executable(test_level3 test/test_level3.cpp)
add_executable(test_level3_ld test/test_level3_ld.cpp)

# Example executables
add_executable(predictor_corrector_example examples/predictor_corrector_example.cpp)
add_executable(predictor_corrector_detailed examples/predictor_corrector_detailed.cpp)

# Link the library to the test executables
target_link_libraries(test_basic HomotopyContinuation)
target_link_libraries(test_polynomial HomotopyContinuation)
target_link_libraries(test_polynomial_basic HomotopyContinuation)
target_link_libraries(test_newton HomotopyContinuation)
target_link_libraries(test_path_tracker HomotopyContinuation)
target_link_libraries(test_solver HomotopyContinuation)
target_link_libraries(test_endgame_tracker HomotopyContinuation)
target_link_libraries(test_complex_systems HomotopyContinuation)
target_link_libraries(test_root_cluster HomotopyContinuation)
target_link_libraries(test_simple_root_cluster HomotopyContinuation)
target_link_libraries(test_level3 HomotopyContinuation)
target_link_libraries(test_level3_ld HomotopyContinuation)

# Link the library to the example executables
target_link_libraries(predictor_corrector_example HomotopyContinuation)
target_link_libraries(predictor_corrector_detailed HomotopyContinuation)

# Enable testing
enable_testing()
add_test(NAME BasicTest COMMAND test_basic)
add_test(NAME PolynomialTest COMMAND test_polynomial)
add_test(NAME PolynomialBasicTest COMMAND test_polynomial_basic)
add_test(NAME NewtonTest COMMAND test_newton)
add_test(NAME PathTrackerTest COMMAND test_path_tracker)
add_test(NAME SolverTest COMMAND test_solver)
add_test(NAME EndgameTrackerTest COMMAND test_endgame_tracker)
add_test(NAME RootClusterTest COMMAND test_root_cluster)

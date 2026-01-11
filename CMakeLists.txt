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

# Download and configure Google Test automatically
FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
    GIT_PROGRESS TRUE
)

# Set Google Test to use dynamic runtime to match our project
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

# Make dependencies available
FetchContent_MakeAvailable(xsimd googletest)

# Create header-only library
add_library(HomotopyContinuation INTERFACE)
target_include_directories(HomotopyContinuation INTERFACE include)
target_link_libraries(HomotopyContinuation INTERFACE xsimd)

# Test executables
# Create separate test executables for each test

# Test basic functionality
add_executable(test_basic test/test_basic.cpp)
target_link_libraries(test_basic 
    HomotopyContinuation
    GTest::gtest_main
)

# Test polynomial functionality
add_executable(test_polynomial test/test_polynomial.cpp)
target_link_libraries(test_polynomial 
    HomotopyContinuation
    GTest::gtest_main
)

# Test polynomial basic functionality
add_executable(test_polynomial_basic test/test_polynomial_basic.cpp)
target_link_libraries(test_polynomial_basic 
    HomotopyContinuation
    GTest::gtest_main
)

# Test Newton functionality
add_executable(test_newton test/test_newton.cpp)
target_link_libraries(test_newton 
    HomotopyContinuation
    GTest::gtest_main
)

# Test path tracker functionality with Google Test
add_executable(test_path_tracker test/test_path_tracker.cpp)
target_link_libraries(test_path_tracker 
    HomotopyContinuation
    GTest::gtest_main
)

# Test solver functionality
add_executable(test_solver test/test_solver.cpp)
target_link_libraries(test_solver 
    HomotopyContinuation
    GTest::gtest_main
)

# Test endgame tracker functionality
add_executable(test_endgame_tracker test/test_endgame_tracker.cpp)
target_link_libraries(test_endgame_tracker 
    HomotopyContinuation
    GTest::gtest_main
)

# Test complex systems functionality
add_executable(test_complex_systems test/test_complex_systems.cpp)
target_link_libraries(test_complex_systems 
    HomotopyContinuation
    GTest::gtest_main
)

# Test root cluster functionality
add_executable(test_root_cluster test/test_root_cluster.cpp)
target_link_libraries(test_root_cluster 
    HomotopyContinuation
    GTest::gtest_main
)

# Test simple root cluster functionality
add_executable(test_simple_root_cluster test/test_simple_root_cluster.cpp)
target_link_libraries(test_simple_root_cluster 
    HomotopyContinuation
    GTest::gtest_main
)

# Test simple Newton functionality
add_executable(test_simple_newton test/test_simple_newton.cpp)
target_link_libraries(test_simple_newton 
    HomotopyContinuation
    GTest::gtest_main
)

# Test level3 functionality
add_executable(test_level3 test/test_level3.cpp)
target_link_libraries(test_level3 
    HomotopyContinuation
    GTest::gtest_main
)

# Test level3_ld functionality
add_executable(test_level3_ld test/test_level3_ld.cpp)
target_link_libraries(test_level3_ld 
    HomotopyContinuation
    GTest::gtest_main
)

# Test path tracker debug functionality
add_executable(test_path_tracker_debug test/test_path_tracker_debug.cpp)
target_link_libraries(test_path_tracker_debug 
    HomotopyContinuation
    GTest::gtest_main
)

# Example executables
add_executable(predictor_corrector_example examples/predictor_corrector_example.cpp)
target_link_libraries(predictor_corrector_example HomotopyContinuation)

add_executable(predictor_corrector_detailed examples/predictor_corrector_detailed.cpp)
target_link_libraries(predictor_corrector_detailed HomotopyContinuation)

# Enable testing
enable_testing()

# Add tests to CTest
add_test(NAME BasicTest COMMAND test_basic)
add_test(NAME PolynomialTest COMMAND test_polynomial)
add_test(NAME PolynomialBasicTest COMMAND test_polynomial_basic)
add_test(NAME NewtonTest COMMAND test_newton)
add_test(NAME PathTrackerTest COMMAND test_path_tracker)
add_test(NAME SolverTest COMMAND test_solver)
add_test(NAME EndgameTrackerTest COMMAND test_endgame_tracker)
add_test(NAME ComplexSystemsTest COMMAND test_complex_systems)
add_test(NAME RootClusterTest COMMAND test_root_cluster)
add_test(NAME SimpleRootClusterTest COMMAND test_simple_root_cluster)
add_test(NAME SimpleNewtonTest COMMAND test_simple_newton)
add_test(NAME Level3Test COMMAND test_level3)
add_test(NAME Level3LDTest COMMAND test_level3_ld)
add_test(NAME PathTrackerDebugTest COMMAND test_path_tracker_debug)

#include "HomotopyContinuation.h"
#include <gtest/gtest.h>
#include <complex>

using namespace HomotopyContinuation;

TEST(PolynomialTest, CanSolveQuadraticSystem) {
    // Test a simple quadratic system
    // System: x^2 + 2y = 0, y^2 - 2 = 0
    System<double> system;
    
    // Add first polynomial: x^2 + 2y = 0
    Polynomial<double> p1;
    p1.addTerm(1.0, {2, 0}); // x^2
    p1.addTerm(2.0, {0, 1}); // 2y
    system.addPolynomial(p1);
    
    // Add second polynomial: y^2 - 2 = 0
    Polynomial<double> p2;
    p2.addTerm(1.0, {0, 2}); // y^2
    p2.addTerm(-2.0, {0, 0}); // -2
    system.addPolynomial(p2);
    
    // Create solver and solve the system
    Solver<double> solver;
    SolverOptions options;
    options.verbose = false;
    solver.setOptions(options);
    
    SolverResult<double> result = solver.solve(system);
    
    // Verify solver found some solutions
    EXPECT_GT(result.successCount, 0) << "Solver did not find any solutions!";
    
    // For this system, we expect 4 solutions
    EXPECT_EQ(result.successCount, 4) << "Solver did not find all expected solutions!";
}

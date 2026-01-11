#include "HomotopyContinuation.h"
#include "Newton.h"
#include <gtest/gtest.h>
#include <complex>

using namespace HomotopyContinuation;

TEST(NewtonTest, CanCorrectToSolution) {
    // Create a simple polynomial system: x^2 - 4 = 0, y^2 - 9 = 0
    // Solutions should be (±2, ±3)
    System<double> system;
    
    // Create first polynomial: x^2 - 4 = 0
    Polynomial<double> p1;
    p1.addTerm(1.0, {2, 0}); // x^2
    p1.addTerm(-4.0, {0, 0}); // -4
    system.addPolynomial(p1);
    
    // Create second polynomial: y^2 - 9 = 0
    Polynomial<double> p2;
    p2.addTerm(1.0, {0, 2}); // y^2
    p2.addTerm(-9.0, {0, 0}); // -9
    system.addPolynomial(p2);
    
    // Create Newton object with double precision
    Newton<double> newton;
    
    // Test Newton's method with initial guess (1, 1)
    ComplexVector<double> initialGuess = {1.0, 1.0};
    NewtonOptions<double> options;
    options.verbose = true;
    
    NewtonResult<Complex<double>> result = newton.correct(system, initialGuess, options);
    
    // Verify the solution
    EXPECT_TRUE(result.converged) << "Newton's method did not converge!";
    EXPECT_LT(std::abs(result.solution[0] - 2.0), 1e-10) << "x-coordinate is incorrect!";
    EXPECT_LT(std::abs(result.solution[1] - 3.0), 1e-10) << "y-coordinate is incorrect!";
}

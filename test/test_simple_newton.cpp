#define _USE_MATH_DEFINES
#include "Newton.h"
#include "Homotopy.h"
#include <gtest/gtest.h>
#include <cmath>

using namespace HomotopyContinuation;

TEST(SimpleNewtonTest, CanCorrectToRootCluster) {
    // Create the target system: (x-1)^3 - 1e-9 = 0, y - x = 0
    System<double> F;
    size_t n = 2;
    
    // First equation: (x-1)^3 - 1e-9 = 0
    Polynomial<double> p1;
    
    // (x-1)^3 = x^3 - 3x^2 + 3x - 1
    // So (x-1)^3 - 1e-9 = x^3 - 3x^2 + 3x - (1 + 1e-9)
    
    // Term: x^3 (coefficient 1.0)
    std::vector<int> exps11(n, 0);
    exps11[0] = 3;
    Term<double> t11(1.0, exps11);
    p1.addTerm(t11);
    
    // Term: -3x^2 (coefficient -3.0)
    std::vector<int> exps12(n, 0);
    exps12[0] = 2;
    Term<double> t12(-3.0, exps12);
    p1.addTerm(t12);
    
    // Term: 3x (coefficient 3.0)
    std::vector<int> exps13(n, 0);
    exps13[0] = 1;
    Term<double> t13(3.0, exps13);
    p1.addTerm(t13);
    
    // Term: -(1 + 1e-9) (coefficient -1.000000001)
    std::vector<int> exps14(n, 0);
    Term<double> t14(-1.000000001, exps14);
    p1.addTerm(t14);
    
    F.addPolynomial(p1);
    
    // Second equation: y - x = 0
    Polynomial<double> p2;
    
    // Term: y (coefficient 1.0)
    std::vector<int> exps21(n, 0);
    exps21[1] = 1;
    Term<double> t21(1.0, exps21);
    p2.addTerm(t21);
    
    // Term: -x (coefficient -1.0)
    std::vector<int> exps22(n, 0);
    exps22[0] = 1;
    Term<double> t22(-1.0, exps22);
    p2.addTerm(t22);
    
    F.addPolynomial(p2);
    
    // Expected roots: x1=1.001, x2=1+0.001*e^(i2π/3), x3=1+0.001*e^(i4π/3)
    const double root_radius = 0.001;
    
    ComplexDouble expected_root1(1.0 + root_radius, 0.0);
    ComplexDouble expected_root2(1.0 + root_radius * cos(2 * M_PI / 3), root_radius * sin(2 * M_PI / 3));
    ComplexDouble expected_root3(1.0 + root_radius * cos(4 * M_PI / 3), root_radius * sin(4 * M_PI / 3));
    
    const std::vector<ComplexVectorDouble> expectedSolutions = {
        {expected_root1, expected_root1},
        {expected_root2, expected_root2},
        {expected_root3, expected_root3}
    };
    
    // Create Newton cache
    NewtonCache<double> cache(F);
    
    int successful = 0;
    for (size_t i = 0; i < expectedSolutions.size(); ++i) {
        const auto& expected = expectedSolutions[i];
        
        // Create initial guess by perturbing the expected solution slightly
        ComplexVectorDouble initial_guess(n);
        for (size_t j = 0; j < n; ++j) {
            initial_guess[j] = expected[j] + ComplexDouble(1e-6, 1e-6);
        }
        
        // Run Newton iteration
        ComplexVectorDouble result;
        int iterations = 0;
        double error = 0.0;
        bool converged = Newton<>::correct(F, initial_guess, result, iterations, error, cache);
        
        // Check if the result is close to the expected solution
        if (converged) {
            bool close_to_expected = true;
            for (size_t j = 0; j < n; ++j) {
                if (std::norm(result[j] - expected[j]) > 1e-10) {
                    close_to_expected = false;
                    break;
                }
            }
            if (close_to_expected) {
                successful++;
            }
        }
    }
    
    // All Newton iterations should succeed
    EXPECT_EQ(successful, expectedSolutions.size()) 
        << "Found " << successful << " out of " << expectedSolutions.size() << " successful Newton iterations";
}
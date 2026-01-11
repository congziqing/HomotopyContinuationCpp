#define _USE_MATH_DEFINES
#include "Solver.h"
#include "PathTracker.h"
#include <gtest/gtest.h>
#include <cmath>
#include <complex>

using namespace HomotopyContinuation;

bool areSolutionsClose(const ComplexVectorDouble& sol1, const ComplexVectorDouble& sol2, double tolerance = 1e-6) {
    if (sol1.size() != sol2.size()) {
        return false;
    }
    
    for (size_t i = 0; i < sol1.size(); ++i) {
        if (std::norm(sol1[i] - sol2[i]) > tolerance * tolerance) {
            return false;
        }
    }
    
    return true;
}

TEST(RootClusterTest, CanDistinguishRootCluster) {
    // Create the system: (x-1)^3 - 1e-9 = 0, y - x = 0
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
    
    // Create solver options with verbosity enabled and more aggressive parameters
    SolverOptions options;
    options.verbose = true;
    options.pathTrackerOptions.extended_precision = false;
    options.pathTrackerOptions.max_step_size = 0.1; // Larger step size for faster execution
    options.pathTrackerOptions.min_step_size = 1e-8; // Lower precision but faster
    options.pathTrackerOptions.max_initial_step_size = 0.1; // Larger initial step size
    options.pathTrackerOptions.parameters = DEFAULT_TRACKER_PARAMETERS;
    
    // Create solver
    Solver<double> solver(options);
    
    // Solve the system with automatic initial system generation
    SolverResult<double> result = solver.solve(F);
    
    // Expected roots: x1=1.001, x2=1+0.001*e^(i2π/3), x3=1+0.001*e^(i4π/3)
    const double epsilon = 1e-9;
    const double root_radius = 0.001;
    
    ComplexDouble expected_root1(1.0 + root_radius, 0.0);
    ComplexDouble expected_root2(1.0 + root_radius * cos(2 * M_PI / 3), root_radius * sin(2 * M_PI / 3));
    ComplexDouble expected_root3(1.0 + root_radius * cos(4 * M_PI / 3), root_radius * sin(4 * M_PI / 3));
    
    const std::vector<ComplexVectorDouble> expectedSolutions = {
        {expected_root1, expected_root1},
        {expected_root2, expected_root2},
        {expected_root3, expected_root3}
    };
    
    // Verify solutions
    int correctSolutions = 0;
    for (const auto& sol : result.solutions) {
        for (const auto& expected : expectedSolutions) {
            if (areSolutionsClose(sol, expected, 1e-6)) {
                correctSolutions++;
                break;
            }
        }
    }
    
    EXPECT_EQ(correctSolutions, expectedSolutions.size()) 
        << "Found " << correctSolutions << " out of " << expectedSolutions.size() << " expected solutions";
}
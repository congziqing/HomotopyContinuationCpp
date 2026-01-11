#include "Solver.h"
#include <gtest/gtest.h>
#include <cmath>

using namespace HomotopyContinuation;

template <typename T>
bool areSolutionsClose(const ComplexVector<T>& sol1, const ComplexVector<T>& sol2, double tolerance = 1e-10) {
    if (sol1.size() != sol2.size()) {
        return false;
    }
    
    for (size_t i = 0; i < sol1.size(); ++i) {
        if (std::norm(sol1[i] - sol2[i]) > tolerance) {
            return false;
        }
    }
    
    return true;
}

TEST(SolverTest, CanSolveQuadraticSystem) {
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
    // Solutions should be (±1, ±1)
    System<double> F;
    size_t n = 2;
    
    // First equation: x² - 1 = 0
    Polynomial<double> p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 2;
    Term<double> t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term<double> t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y² - 1 = 0
    Polynomial<double> p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 2;
    Term<double> t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term<double> t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Create solver options
    SolverOptions options;
    options.verbose = true;
    
    // Create solver with double precision
    Solver<double> solver(options);
    
    // Solve the system
    SolverResult<double> result = solver.solve(F);
    
    // Verify solver found all solutions
    EXPECT_EQ(result.successCount, 4) << "Solver did not find all expected solutions!";
    
    // Verify solutions
    const std::vector<ComplexVector<double>> expectedSolutions = {
        {{1.0, 0.0}, {1.0, 0.0}},
        {{1.0, 0.0}, {-1.0, 0.0}},
        {{-1.0, 0.0}, {1.0, 0.0}},
        {{-1.0, 0.0}, {-1.0, 0.0}}
    };
    
    int correctSolutions = 0;
    for (const auto& sol : result.solutions) {
        for (const auto& expected : expectedSolutions) {
            if (areSolutionsClose(sol, expected)) {
                correctSolutions++;
                break;
            }
        }
    }
    
    EXPECT_EQ(correctSolutions, expectedSolutions.size()) 
        << "Found " << correctSolutions << " out of " << expectedSolutions.size() << " expected solutions";
}

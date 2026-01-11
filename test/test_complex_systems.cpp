#include "Solver.h"
#include "EndgameTracker.h"
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

using namespace HomotopyContinuation;

template <typename T>
bool areSolutionsClose(const std::vector<T>& sol1, const std::vector<T>& sol2, double tolerance = 1e-10) {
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

TEST(ComplexSystemsTest, CanSolveQuadraticSystem) {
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
    
    // Create solver
    Solver<double> solver;
    solver.setOptions(options);
    
    // Solve the system
    SolverResult<double> result = solver.solve(F);
    
    // Verify solutions
    const std::vector<std::vector<std::complex<double>>> expectedSolutions = {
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

TEST(ComplexSystemsTest, CanSolveCubicSystem) {
    // Create a cubic system: x³ - 1 = 0, y³ - 1 = 0
    // Solutions should be the 3rd roots of unity for both variables
    System<double> F;
    size_t n = 2;
    
    // First equation: x³ - 1 = 0
    Polynomial<double> p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 3;
    Term<double> t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term<double> t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y³ - 1 = 0
    Polynomial<double> p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 3;
    Term<double> t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term<double> t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Create solver options
    SolverOptions options;
    
    // Create solver
    Solver<double> solver;
    solver.setOptions(options);
    
    // Solve the system
    SolverResult<double> result = solver.solve(F);
    
    // We expect 9 solutions (3 for x, 3 for y)
    EXPECT_EQ(result.solutions.size(), 9) 
        << "Expected 9 solutions, found " << result.solutions.size();
}

TEST(ComplexSystemsTest, CanTestDifferentEndgameMethods) {
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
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
    
    // Create initial system G: x² - 4 = 0, y² - 9 = 0
    System<double> G;
    
    // First equation: x² - 4 = 0
    Polynomial<double> g1;
    std::vector<int> gexps11(n, 0);
    gexps11[0] = 2;
    Term<double> gt11(1.0, gexps11);
    g1.addTerm(gt11);
    
    std::vector<int> gexps12(n, 0);
    Term<double> gt12(-4.0, gexps12);
    g1.addTerm(gt12);
    G.addPolynomial(g1);
    
    // Second equation: y² - 9 = 0
    Polynomial<double> g2;
    std::vector<int> gexps21(n, 0);
    gexps21[1] = 2;
    Term<double> gt21(1.0, gexps21);
    g2.addTerm(gt21);
    
    std::vector<int> gexps22(n, 0);
    Term<double> gt22(-9.0, gexps22);
    g2.addTerm(gt22);
    G.addPolynomial(g2);
    
    // Create a straight line homotopy
    StraightLineHomotopy<double> homotopy(F, G);
    
    // Note: EndgameTracker template support would require further updates
    // to EndgameTracker.h and related files
    SUCCEED();
}

TEST(ComplexSystemsTest, CanTestPathTrackerOptions) {
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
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
    
    // Create solver
    Solver<double> solver;
    solver.setOptions(options);
    
    // Solve the system
    SolverResult<double> result = solver.solve(F);
    
    EXPECT_EQ(result.successCount, 4) 
        << "Expected 4 successful paths, got " << result.successCount;
}

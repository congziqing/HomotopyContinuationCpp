#include "Solver.h"
#include "EndgameTracker.h"

#include <iostream>
#include <cmath>
#include <vector>

using namespace HomotopyContinuation;

bool areSolutionsClose(const ComplexVector& sol1, const ComplexVector& sol2, double tolerance = 1e-10) {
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

void testQuadraticSystem() {
    std::cout << "\n=== Testing Quadratic System ===" << std::endl;
    
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
    // Solutions should be (±1, ±1)
    System F;
    size_t n = 2;
    
    // First equation: x² - 1 = 0
    Polynomial p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 2;
    Term t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y² - 1 = 0
    Polynomial p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 2;
    Term t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Create solver options
    SolverOptions options;
    options.verbose = true;
    options.pathTrackerOptions.verbose = false;
    
    // Create solver
    Solver solver(options);
    
    // Solve the system
    SolverResult<Complex> result = solver.solve(F);
    
    // Print results
    std::cout << "Solver Result:" << std::endl;
    std::cout << "Total paths: " << result.totalPaths << std::endl;
    std::cout << "Successful paths: " << result.successCount << std::endl;
    std::cout << "Total time: " << result.totalTime << " seconds" << std::endl;
    
    std::cout << "Found solutions:" << std::endl;
    for (size_t i = 0; i < result.solutions.size(); ++i) {
        std::cout << "Solution " << i+1 << ": [";
        for (size_t j = 0; j < result.solutions[i].size(); ++j) {
            std::cout << "(" << result.solutions[i][j].real() << ", " << result.solutions[i][j].imag() << ")";
            if (j < result.solutions[i].size() - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << std::endl;
    }
    
    // Verify solutions
    const std::vector<ComplexVector> expectedSolutions = {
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
    
    std::cout << "Verification: " << correctSolutions << " out of " << expectedSolutions.size() << " expected solutions found" << std::endl;
    
    if (correctSolutions == expectedSolutions.size()) {
        std::cout << "Test passed!" << std::endl;
    } else {
        std::cout << "Test failed!" << std::endl;
    }
}

void testCubicSystem() {
    std::cout << "\n=== Testing Cubic System ===" << std::endl;
    
    // Create a cubic system: x³ - 1 = 0, y³ - 1 = 0
    // Solutions should be the 3rd roots of unity for both variables
    System F;
    size_t n = 2;
    
    // First equation: x³ - 1 = 0
    Polynomial p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 3;
    Term t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y³ - 1 = 0
    Polynomial p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 3;
    Term t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Create solver options
    SolverOptions options;
    options.verbose = true;
    options.pathTrackerOptions.verbose = false;
    options.pathTrackerOptions.predictorType = PathTrackerOptions::RUNGE_KUTTA_4;
    options.pathTrackerOptions.tolerance = 1e-14;
    
    // Create solver
    Solver solver(options);
    
    // Solve the system
    SolverResult<Complex> result = solver.solve(F);
    
    // Print results
    std::cout << "Solver Result:" << std::endl;
    std::cout << "Total paths: " << result.totalPaths << std::endl;
    std::cout << "Successful paths: " << result.successCount << std::endl;
    std::cout << "Total time: " << result.totalTime << " seconds" << std::endl;
    
    std::cout << "Found solutions:" << std::endl;
    for (size_t i = 0; i < result.solutions.size(); ++i) {
        std::cout << "Solution " << i+1 << ": [";
        for (size_t j = 0; j < result.solutions[i].size(); ++j) {
            std::cout << "(" << result.solutions[i][j].real() << ", " << result.solutions[i][j].imag() << ")";
            if (j < result.solutions[i].size() - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << std::endl;
    }
    
    // We expect 9 solutions (3 for x, 3 for y)
    std::cout << "Expected number of solutions: 9" << std::endl;
    std::cout << "Found: " << result.solutions.size() << std::endl;
    
    if (result.solutions.size() == 9) {
        std::cout << "Test passed!" << std::endl;
    } else {
        std::cout << "Test failed!" << std::endl;
    }
}

void testDifferentEndgameMethods() {
    std::cout << "\n=== Testing Different Endgame Methods ===" << std::endl;
    
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
    System F;
    size_t n = 2;
    
    // First equation: x² - 1 = 0
    Polynomial p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 2;
    Term t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y² - 1 = 0
    Polynomial p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 2;
    Term t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Create initial system G: x² - 4 = 0, y² - 9 = 0
    System G;
    
    // First equation: x² - 4 = 0
    Polynomial g1;
    std::vector<int> gexps11(n, 0);
    gexps11[0] = 2;
    Term gt11(1.0, gexps11);
    g1.addTerm(gt11);
    
    std::vector<int> gexps12(n, 0);
    Term gt12(-4.0, gexps12);
    g1.addTerm(gt12);
    G.addPolynomial(g1);
    
    // Second equation: y² - 9 = 0
    Polynomial g2;
    std::vector<int> gexps21(n, 0);
    gexps21[1] = 2;
    Term gt21(1.0, gexps21);
    g2.addTerm(gt21);
    
    std::vector<int> gexps22(n, 0);
    Term gt22(-9.0, gexps22);
    g2.addTerm(gt22);
    G.addPolynomial(g2);
    
    // Create a straight line homotopy
    StraightLineHomotopy homotopy(F, G);
    
    // Test different endgame methods
    std::vector<EndgameTrackerOptions::EndgameMethod> endgameMethods = {
        EndgameTrackerOptions::SECANT,
        EndgameTrackerOptions::NEWTON,
        EndgameTrackerOptions::RENORMALIZATION
    };
    
    std::vector<std::string> methodNames = {"SECANT", "NEWTON", "RENORMALIZATION"};
    
    // Test with one initial solution: (2, 3)
    ComplexVector initialSolution = {{2.0, 0.0}, {3.0, 0.0}};
    double startT = 0.1;
    
    for (size_t i = 0; i < endgameMethods.size(); ++i) {
        std::cout << "\nTesting " << methodNames[i] << " endgame method..." << std::endl;
        
        // Create endgame tracker options
        EndgameTrackerOptions options;
        options.verbose = true;
        options.endgameMethod = endgameMethods[i];
        options.newtonOptions.tolerance = 1e-14;
        options.newtonOptions.maxIterations = 20;
        options.pathTrackerOptions.verbose = false;
        
        // Create endgame tracker
        EndgameTracker endgameTracker(homotopy, options);
        
        // Track the path using endgame tracker
        EndgameResult<Complex> result = endgameTracker.track(initialSolution, startT);
        
        // Print results
        std::cout << "Endgame Result:" << std::endl;
        std::cout << "Success: " << (result.success ? "yes" : "no") << std::endl;
        std::cout << "Steps: " << result.steps << std::endl;
        std::cout << "Error: " << result.error << std::endl;
        std::cout << "Final t: " << result.finalT << std::endl;
        std::cout << "Message: " << result.message << std::endl;
        
        if (result.success) {
            std::cout << methodNames[i] << " method passed!" << std::endl;
        } else {
            std::cout << methodNames[i] << " method failed!" << std::endl;
        }
    }
}

void testPathTrackerOptions() {
    std::cout << "\n=== Testing Different Path Tracker Options ===" << std::endl;
    
    // Create a simple quadratic system: x² - 1 = 0, y² - 1 = 0
    System F;
    size_t n = 2;
    
    // First equation: x² - 1 = 0
    Polynomial p1;
    std::vector<int> exps11(n, 0);
    exps11[0] = 2;
    Term t11(1.0, exps11);
    p1.addTerm(t11);
    
    std::vector<int> exps12(n, 0);
    Term t12(-1.0, exps12);
    p1.addTerm(t12);
    F.addPolynomial(p1);
    
    // Second equation: y² - 1 = 0
    Polynomial p2;
    std::vector<int> exps21(n, 0);
    exps21[1] = 2;
    Term t21(1.0, exps21);
    p2.addTerm(t21);
    
    std::vector<int> exps22(n, 0);
    Term t22(-1.0, exps22);
    p2.addTerm(t22);
    F.addPolynomial(p2);
    
    // Test different predictor types
    std::vector<PathTrackerOptions::PredictorType> predictorTypes = {
        PathTrackerOptions::EULER,
        PathTrackerOptions::RUNGE_KUTTA_4
    };
    
    std::vector<std::string> predictorNames = {"EULER", "RUNGE_KUTTA_4"};
    
    for (size_t i = 0; i < predictorTypes.size(); ++i) {
        std::cout << "\nTesting " << predictorNames[i] << " predictor..." << std::endl;
        
        // Create solver options
        SolverOptions options;
        options.verbose = true;
        options.pathTrackerOptions.verbose = false;
        options.pathTrackerOptions.predictorType = predictorTypes[i];
        options.pathTrackerOptions.tolerance = 1e-14;
        
        // Create solver
        Solver solver(options);
        
        // Solve the system
        SolverResult<Complex> result = solver.solve(F);
        
        // Print results
        std::cout << "Solver Result:" << std::endl;
        std::cout << "Total paths: " << result.totalPaths << std::endl;
        std::cout << "Successful paths: " << result.successCount << std::endl;
        std::cout << "Total time: " << result.totalTime << " seconds" << std::endl;
        
        if (result.successCount == 4) {
            std::cout << predictorNames[i] << " predictor passed!" << std::endl;
        } else {
            std::cout << predictorNames[i] << " predictor failed!" << std::endl;
        }
    }
}

int main() {
    std::cout << "Testing Complex Polynomial Systems..." << std::endl;
    
    // Test different polynomial systems and options
    testQuadraticSystem();
    testCubicSystem();
    testDifferentEndgameMethods();
    testPathTrackerOptions();
    
    std::cout << "\nAll tests completed!" << std::endl;
    return 0;
}

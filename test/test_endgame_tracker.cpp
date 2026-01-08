#include "EndgameTracker.h"

#include <iostream>
#include <cmath>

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

int main() {
    std::cout << "Testing Endgame Tracker..." << std::endl;
    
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
    
    // Create initial system G: x² - 4 = 0, y² - 9 = 0
    // Solutions should be (±2, ±3)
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
    
    // Create a straight line homotopy H(x,t) = (1-t)*G(x) + t*F(x)
    StraightLineHomotopy homotopy(F, G);
    
    // Create endgame tracker options with verbosity enabled
    EndgameTrackerOptions options;
    options.verbose = true;
    options.endgameMethod = EndgameTrackerOptions::SECANT;
    options.newtonOptions.tolerance = 1e-14;
    options.newtonOptions.maxIterations = 20;
    options.pathTrackerOptions.verbose = false;
    
    // Create endgame tracker
    EndgameTracker endgameTracker(homotopy, options);
    
    // Test with one initial solution: (2, 3)
    ComplexVector initialSolution = {{2.0, 0.0}, {3.0, 0.0}};
    double startT = 0.1;
    
    // Track the path using endgame tracker
    EndgameResult<Complex> result = endgameTracker.track(initialSolution, startT);
    
    // Print results
    std::cout << "\nEndgame Result:" << std::endl;
    std::cout << "Success: " << (result.success ? "yes" : "no") << std::endl;
    std::cout << "Steps: " << result.steps << std::endl;
    std::cout << "Error: " << result.error << std::endl;
    std::cout << "Final t: " << result.finalT << std::endl;
    std::cout << "Message: " << result.message << std::endl;
    std::cout << "Solution: [";
    for (size_t j = 0; j < result.solution.size(); ++j) {
        std::cout << "(" << result.solution[j].real() << ", " << result.solution[j].imag() << ")";
        if (j < result.solution.size() - 1) {
            std::cout << ", ";
        }
    }
    std::cout << "]" << std::endl;
    
    // Expected solution is (1, 1)
    ComplexVector expectedSolution = {{1.0, 0.0}, {1.0, 0.0}};
    bool isClose = areSolutionsClose(result.solution, expectedSolution);
    
    if (result.success && isClose) {
        std::cout << "\nTest passed!" << std::endl;
        return 0;
    } else {
        std::cout << "\nTest failed!" << std::endl;
        std::cout << "Expected solution: [(1, 0), (1, 0)]" << std::endl;
        return 1;
    }
}

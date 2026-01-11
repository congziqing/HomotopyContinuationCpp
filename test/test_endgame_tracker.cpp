#include "EndgameTracker.h"
#include <gtest/gtest.h>
#include <cmath>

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

TEST(EndgameTrackerTest, CanTrackPathWithEndgame) {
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
    
    // Create initial system G: x² - 4 = 0, y² - 9 = 0
    // Solutions should be (±2, ±3)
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
    
    // Create a straight line homotopy H(x,t) = (1-t)*G(x) + t*F(x)
    StraightLineHomotopy<double> homotopy(F, G);
    
    // Create endgame tracker options with verbosity enabled
    EndgameTrackerOptions<double> options;
    options.verbose = true;
    options.endgameMethod = EndgameTrackerOptions<double>::SECANT;
    options.newtonOptions.tolerance = 1e-14;
    options.newtonOptions.maxIterations = 20;
    
    // Create endgame tracker
    EndgameTracker<double> endgameTracker(homotopy, options);
    
    // Test with one initial solution: (2, 3)
    ComplexVector<double> initialSolution = {2.0, 3.0};
    double startT = 0.1;
    
    // Track the path using endgame tracker
    auto result = endgameTracker.track(initialSolution, startT);
    
    // Verify the result
    EXPECT_TRUE(result.success) << "Endgame tracking failed!";
    
    // Expected solution is (1, 1)
    ComplexVector<double> expectedSolution = {1.0, 1.0};
    EXPECT_TRUE(areSolutionsClose(result.solution, expectedSolution)) 
        << "Solution is not close to expected value!";
}

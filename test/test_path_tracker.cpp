#include "HomotopyContinuation.h"
#include "PathTracker.h"

#include <iostream>
#include <cassert>
#include <complex>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing Path Tracker..." << std::endl;

    // Create a simple polynomial system G: x^2 - 4 = 0, y^2 - 9 = 0
    // Solutions should be (±2, ±3)
    System G;
    
    // Create first polynomial: x^2 - 4 = 0
    Polynomial g1;
    g1.addTerm(1.0, {2, 0}); // x^2
    g1.addTerm(-4.0, {0, 0}); // -4
    G.addPolynomial(g1);
    
    // Create second polynomial: y^2 - 9 = 0
    Polynomial g2;
    g2.addTerm(1.0, {0, 2}); // y^2
    g2.addTerm(-9.0, {0, 0}); // -9
    G.addPolynomial(g2);
    
    // Create another simple polynomial system F: x^2 - 1 = 0, y^2 - 1 = 0
    // Solutions should be (±1, ±1)
    System F;
    
    // Create first polynomial: x^2 - 1 = 0
    Polynomial f1;
    f1.addTerm(1.0, {2, 0}); // x^2
    f1.addTerm(-1.0, {0, 0}); // -1
    F.addPolynomial(f1);
    
    // Create second polynomial: y^2 - 1 = 0
    Polynomial f2;
    f2.addTerm(1.0, {0, 2}); // y^2
    f2.addTerm(-1.0, {0, 0}); // -1
    F.addPolynomial(f2);
    
    // Create a straight line homotopy H(x,t) = (1-t)*F(x) + t*G(x)
    // So when t=1, it's G(x), and when t=0, it's F(x)
    StraightLineHomotopy homotopy(F, G);
    
    // Create PathTracker options
    PathTrackerOptions options;
    options.verbose = true;
    options.newtonOptions.verbose = false;
    
    // Create PathTracker
    PathTracker tracker(homotopy, options);
    
    // Test path tracking from t=1 to t=0, starting from (2, 3) which is a solution to G
    ComplexVector initialPoint = {2.0, 3.0};
    PathResult<Complex> result = tracker.track(initialPoint);
    
    std::cout << "\nPath Tracking Result:" << std::endl;
    std::cout << "Success: " << (result.success ? "yes" : "no") << std::endl;
    std::cout << "Steps: " << result.steps << std::endl;
    std::cout << "Error: " << result.error << std::endl;
    std::cout << "Final t: " << result.finalT << std::endl;
    std::cout << "Message: " << result.message << std::endl;
    std::cout << "Solution: [" << result.solution[0] << ", " << result.solution[1] << "]" << std::endl;
    
    // Verify the result - should be close to (1, 1), a solution to F
    assert(result.success);
    assert(std::abs(result.solution[0] - 1.0) < 1e-6);
    assert(std::abs(result.solution[1] - 1.0) < 1e-6);
    
    std::cout << "\nTest passed!" << std::endl;
    
    return 0;
}

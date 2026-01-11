#include <iostream>
#include "Polynomial.h"
#include "Homotopy.h"
#include "PathTracker.h"

using namespace HomotopyContinuation;

int main() {
    // ===============================
    // Example: Using Predictor-Corrector method to track solution path
    // ===============================
    
    // 1. Create target polynomial system F(x) = 0
    // Simple quadratic system:
    // F1(x1, x2) = x1^2 + x2^2 - 1
    // F2(x1, x2) = x1 + x2 - 1
    System<double> F;
    
    // Polynomial 1: x1^2 + x2^2 - 1
    Polynomial<double> f1;
    f1.addTerm(1.0, {2, 0});  // x1^2
    f1.addTerm(1.0, {0, 2});  // x2^2
    f1.addTerm(-1.0, {0, 0}); // -1
    F.addPolynomial(f1);
    
    // Polynomial 2: x1 + x2 - 1
    Polynomial<double> f2;
    f2.addTerm(1.0, {1, 0});  // x1
    f2.addTerm(1.0, {0, 1});  // x2
    f2.addTerm(-1.0, {0, 0}); // -1
    F.addPolynomial(f2);
    
    // 2. Create start polynomial system G(x) = 0
    // Linear system:
    // G1(x1, x2) = x1 - 1
    // G2(x1, x2) = x2
    System<double> G;
    
    // Polynomial 1: x1 - 1
    Polynomial<double> g1;
    g1.addTerm(1.0, {1, 0});  // x1
    g1.addTerm(-1.0, {0, 0}); // -1
    G.addPolynomial(g1);
    
    // Polynomial 2: x2
    Polynomial<double> g2;
    g2.addTerm(1.0, {0, 1});  // x2
    G.addPolynomial(g2);
    
    // 3. Create homotopy H(x, t) = (1-t)*G(x) + t*F(x)
    StraightLineHomotopy<double> homotopy(G, F);
    
    // 4. Define path tracker options
    PathTrackerOptions options;
    options.max_steps = 1000;
    options.max_step_size = 0.1;
    options.min_step_size = 1e-8;
    
    // 5. Create path tracker
    PathTracker<double> tracker(homotopy, options);
    
    // 6. Provide initial solution (solution to G(x)=0 at t=1)
    ComplexVector initialSolution = {1.0, 0.0};
    
    std::cout << "Starting path tracking..." << std::endl;
    std::cout << "Initial solution (t=1): [1.0, 0.0]" << std::endl;
    
    // 7. Perform path tracking (using predictor-corrector method)
    PathTrackerResult<std::complex<double>> result = tracker.track(initialSolution);
    
    // 8. Output results
    std::cout << "\nPath tracking results:" << std::endl;
    std::cout << "Return code: " << static_cast<int>(result.return_code) << std::endl;
    std::cout << "Final t value: " << result.t << std::endl;
    std::cout << "Accuracy: " << result.accuracy << std::endl;
    std::cout << "Accepted steps: " << result.accepted_steps << std::endl;
    std::cout << "Rejected steps: " << result.rejected_steps << std::endl;
    
    std::cout << "\nFinal solution (t=0): [" << result.solution[0] << ", " << result.solution[1] << "]" << std::endl;
    
    // 9. Verify solution satisfies target system F(x) = 0
    ComplexVector f_eval = F.evaluate(result.solution);
    std::cout << "\nVerifying solution satisfies target system:" << std::endl;
    std::cout << "F1(x) = " << f_eval[0] << std::endl;
    std::cout << "F2(x) = " << f_eval[1] << std::endl;
    
    std::cout << "\nPredictor-Corrector example completed!" << std::endl;
    
    return 0;
}
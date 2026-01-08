#include "HomotopyContinuation.h"
#include "Newton.h"

#include <iostream>
#include <cassert>
#include <complex>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing Newton's Method..." << std::endl;

    // Create a simple polynomial system: x^2 - 4 = 0, y^2 - 9 = 0
    // Solutions should be (±2, ±3)
    System system;
    
    // Create first polynomial: x^2 - 4 = 0
    Polynomial p1;
    p1.addTerm(1.0, {2, 0}); // x^2
    p1.addTerm(-4.0, {0, 0}); // -4
    system.addPolynomial(p1);
    
    // Create second polynomial: y^2 - 9 = 0
    Polynomial p2;
    p2.addTerm(1.0, {0, 2}); // y^2
    p2.addTerm(-9.0, {0, 0}); // -9
    system.addPolynomial(p2);
    
    // Create Newton object
    Newton newton;
    
    // Test Newton's method with initial guess (1, 1)
    ComplexVector initialGuess = {1.0, 1.0};
    NewtonOptions<Complex> options;
    options.verbose = true;
    
    NewtonResult<Complex> result = newton.correct(system, initialGuess, options);
    
    std::cout << "\nNewton Result:" << std::endl;
    std::cout << "Converged: " << (result.converged ? "yes" : "no") << std::endl;
    std::cout << "Iterations: " << result.iterations << std::endl;
    std::cout << "Error: " << result.error << std::endl;
    std::cout << "Solution: [" << result.solution[0] << ", " << result.solution[1] << "]" << std::endl;
    
    // Verify the solution
    assert(result.converged);
    assert(std::abs(result.solution[0] - 2.0) < 1e-10);
    assert(std::abs(result.solution[1] - 3.0) < 1e-10);
    
    std::cout << "\nTest passed!" << std::endl;
    
    return 0;
}

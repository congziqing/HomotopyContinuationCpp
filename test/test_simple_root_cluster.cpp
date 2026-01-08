#define _USE_MATH_DEFINES
#include "Newton.h"
#include "Polynomial.h"

#include <iostream>
#include <cmath>
#include <complex>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing Simple Root Cluster Case with Direct Newton Iteration..." << std::endl;
    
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
    
    // Expected roots
    const double root_radius = 0.001;
    
    ComplexDouble expected_root1(1.0 + root_radius, 0.0);
    ComplexDouble expected_root2(1.0 + root_radius * cos(2 * M_PI / 3), root_radius * sin(2 * M_PI / 3));
    ComplexDouble expected_root3(1.0 + root_radius * cos(4 * M_PI / 3), root_radius * sin(4 * M_PI / 3));
    
    const std::vector<ComplexVectorDouble> expectedSolutions = {
        {expected_root1, expected_root1},
        {expected_root2, expected_root2},
        {expected_root3, expected_root3}
    };
    
    // Test Newton iteration directly on the target system
    Newton<double> newton;
    NewtonOptions<double> options;
    options.tolerance = 1e-12;
    options.maxIterations = 20;
    options.verbose = true;
    
    std::cout << "\nTesting Newton iteration on target system with expected roots as initial guesses:" << std::endl;
    int successCount = 0;
    
    for (size_t i = 0; i < expectedSolutions.size(); ++i) {
        std::cout << "\nTesting root " << i+1 << ":" << std::endl;
        std::cout << "Initial guess: [" << expectedSolutions[i][0] << ", " << expectedSolutions[i][1] << "]" << std::endl;
        
        auto result = newton.correct(F, expectedSolutions[i], options);
        
        std::cout << "Converged: " << (result.converged ? "Yes" : "No") << std::endl;
        std::cout << "Iterations: " << result.iterations << std::endl;
        std::cout << "Error: " << result.error << std::endl;
        std::cout << "Residual: " << result.residual << std::endl;
        std::cout << "Final solution: [" << result.solution[0] << ", " << result.solution[1] << "]" << std::endl;
        
        if (result.converged && result.error < 1e-10) {
            successCount++;
        }
    }
    
    std::cout << "\nNewton iteration test: " << successCount << " out of " << expectedSolutions.size() << " expected solutions converged successfully." << std::endl;
    
    return 0;
}
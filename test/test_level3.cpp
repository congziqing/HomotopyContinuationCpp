#include "Solver.h"

#include <iostream>
#include <cmath>
#include <chrono>

using namespace HomotopyContinuation;

template <typename T>
bool areSolutionsClose(const ComplexVector<T>& sol1, const ComplexVector<T>& sol2, double tolerance = 1e-8) {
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
    std::cout << "Testing Level 3: Mignotte-like Cluster (Weierstrass Singularity)..." << std::endl;
    
    // Create the system: x^10 - (10x - 1)^2 = 0, y - x = 0
    System<double> F;
    size_t n = 2;
    
    // First equation: x^10 - (10x - 1)^2 = 0
    Polynomial<double> p1;
    
    // Term 1: x^10
    std::vector<int> exps11(n, 0);
    exps11[0] = 10;
    Term<double> t11(1.0, exps11);
    p1.addTerm(t11);
    
    // Expand (10x - 1)^2 = 100x^2 - 20x + 1
    // Term 2: -100x^2
    std::vector<int> exps12(n, 0);
    exps12[0] = 2;
    Term<double> t12(-100.0, exps12);
    p1.addTerm(t12);
    
    // Term 3: +20x
    std::vector<int> exps13(n, 0);
    exps13[0] = 1;
    Term<double> t13(20.0, exps13);
    p1.addTerm(t13);
    
    // Term 4: -1
    std::vector<int> exps14(n, 0);
    Term<double> t14(-1.0, exps14);
    p1.addTerm(t14);
    
    F.addPolynomial(p1);
    
    // Second equation: y - x = 0
    Polynomial<double> p2;
    
    // Term 1: y
    std::vector<int> exps21(n, 0);
    exps21[1] = 1;
    Term<double> t21(1.0, exps21);
    p2.addTerm(t21);
    
    // Term 2: -x
    std::vector<int> exps22(n, 0);
    exps22[0] = 1;
    Term<double> t22(-1.0, exps22);
    p2.addTerm(t22);
    
    F.addPolynomial(p2);
    
    // Create solver options with AMP enabled
    SolverOptions options;
    options.verbose = true;
    // Set appropriate parameters for Mignotte-like cluster
    options.pathTrackerOptions.max_steps = 50000; // Allow more steps
    options.pathTrackerOptions.min_step_size = 1e-60; // Extremely small step size
    options.pathTrackerOptions.max_step_size = 1e-4; // Reasonable max step size
    
    // Create solver with double precision
    Solver<double> solver(options);
    
    // Solve the system
    std::cout << "Solving the system..." << std::endl;
    auto start_time = std::chrono::high_resolution_clock::now();
    SolverResult<double> result = solver.solve(F);
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time);
    std::cout << "Solving completed in " << duration.count() << " seconds." << std::endl;
    
    // Print results
    std::cout << "\nSolver Result:" << std::endl;
    std::cout << "Total paths: " << result.totalPaths << std::endl;
    std::cout << "Successful paths: " << result.successCount << std::endl;
    std::cout << "Total time: " << result.totalTime << " seconds" << std::endl;
    
    std::cout << "\nFound solutions:" << std::endl;
    int validRoots = 0;
    for (size_t i = 0; i < result.solutions.size(); ++i) {
        const auto& sol = result.solutions[i];
        const auto& pathResult = result.pathResults[i];
        
        // Evaluate the system at this solution to get residual
        ComplexVector<double> eval = F.evaluate(sol);
        double residual = 0.0;
        for (const auto& val : eval) {
            residual += std::norm(val);
        }
        residual = std::sqrt(residual);
        
        std::cout << "Solution " << i+1 << ": [";
        for (size_t j = 0; j < sol.size(); ++j) {
            std::cout << "(" << sol[j].real() << ", " << sol[j].imag() << ")";
            if (j < sol.size() - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]"; 
        std::cout << " | Residual: " << residual;
        std::cout << " | Converged: " << (pathResult.return_code == PathTrackerCode::SUCCESS ? "Yes" : "No") << std::endl;
        
        // Count valid roots (converged and residual < 1e-10)
        if (pathResult.return_code == PathTrackerCode::SUCCESS && residual < 1e-10) {
            validRoots++;
        }
    }
    
    std::cout << "\nVerification: " << validRoots << " out of 10 expected roots found with residual < 1e-10" << std::endl;
    
    if (validRoots == 10) {
        std::cout << "\n✅ Level 3 Test PASSED!" << std::endl;
        return 0;
    } else {
        std::cout << "\n❌ Level 3 Test FAILED!" << std::endl;
        return 1;
    }
}
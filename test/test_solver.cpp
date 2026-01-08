#include "Solver.h"

#include <iostream>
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

int main() {
    std::cout << "Testing Solver..." << std::endl;
    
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
    
    // Print results
    std::cout << "\nSolver Result:" << std::endl;
    std::cout << "Total paths: " << result.totalPaths << std::endl;
    std::cout << "Successful paths: " << result.successCount << std::endl;
    std::cout << "Total time: " << result.totalTime << " seconds" << std::endl;
    
    std::cout << "\nFound solutions:" << std::endl;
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
    
    std::cout << "\nVerification: " << correctSolutions << " out of " << expectedSolutions.size() << " expected solutions found" << std::endl;
    
    if (correctSolutions == expectedSolutions.size()) {
        std::cout << "\nTest passed!" << std::endl;
        return 0;
    } else {
        std::cout << "\nTest failed!" << std::endl;
        return 1;
    }
}

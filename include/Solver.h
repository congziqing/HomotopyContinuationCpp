#define _USE_MATH_DEFINES
#include <cmath>
#pragma once

// Fix M_PI definition if it's not already defined
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "PathTracker.h"
#include "Polynomial.h"
#include "PathResult.h"

namespace HomotopyContinuation {

// SolverOptions for controlling the solver behavior
struct SolverOptions {
    PathTrackerOptions pathTrackerOptions;
    bool verbose = false;
};

// SolverResult for storing the result of a solver run
template <typename T>
struct SolverResult {
    std::vector<ComplexVector<T>> solutions;
    std::vector<PathResult<Complex<T>>> pathResults;
    int successCount = 0;
    int totalPaths = 0;
    double totalTime = 0.0;
    std::string message = "";
};

// Solver for solving polynomial systems using homotopy continuation
template <typename T>
class Solver {
private:
    SolverOptions options;

public:
    Solver(const SolverOptions& options = SolverOptions()) : options(options) {
        // Initialize solver
    }
    
    // Solve a polynomial system using homotopy continuation
    SolverResult<T> solve(const System<T>& F) {
        // Create total degree initial system G
        System<T> G = createTotalDegreeInitialSystem(F);
        return solve(F, G);
    }
    
    // Create a total degree initial system for a given system F
    System<T> createTotalDegreeInitialSystem(const System<T>& F) const {
        System<T> G;
        size_t n = F.numberOfVariables();
        const auto& polynomials = F.getPolynomials();
        
        // For each polynomial in F, create a corresponding polynomial in G
        for (size_t i = 0; i < polynomials.size(); ++i) {
            const Polynomial<T>& p = polynomials[i];
            Polynomial<T> g;
            
            // Get the degree of the polynomial
            int degree = p.degree();
            
            // Create monomial x_i^degree for this equation
            std::vector<int> exponents(n, 0);
            exponents[i] = degree;
            
            // Add term with coefficient 1.0
            Term<T> term1(1.0, exponents);
            g.addTerm(term1);
            
            // Add constant term -1.0
            std::vector<int> zero_exponents(n, 0);
            Term<T> term2(-1.0, zero_exponents);
            g.addTerm(term2);
            
            G.addPolynomial(g);
        }
        
        return G;
    }
    
    // Solve a polynomial system using homotopy continuation with a custom initial system
    SolverResult<T> solve(const System<T>& F, const System<T>& G) {
        SolverResult<T> result;
        
        // Create homotopy H(x, t) = (1-t)*G(x) + t*F(x)
        // But since StraightLineHomotopy was modified to use H(x,t) = t*G + (1-t)*F,
        // we need to swap G and F to get the correct homotopy direction
        StraightLineHomotopy<T> homotopy(F, G);
        
        // Generate initial solutions for G
        std::vector<ComplexVector<T>> initialSolutions = generateInitialSolutions(G);
        result.totalPaths = initialSolutions.size();
        
        // Track each path
        for (size_t i = 0; i < initialSolutions.size(); ++i) {
            const auto& initialSolution = initialSolutions[i];
            std::cout << "Tracking path " << i+1 << " of " << initialSolutions.size() << "..." << std::endl;
            
            // Create a new AMP path tracker (Adaptive Multi-Precision) for each path
            // This ensures proper AMP logic execution for each path
            AMPPathTracker<T> tracker(homotopy, options.pathTrackerOptions);
            
            std::cout << "Path tracker created, calling track()..." << std::endl;
            PathTrackerResult<Complex<T>> trackResult = tracker.track(initialSolution);
            std::cout << "Path tracking completed, return code: " << static_cast<int>(trackResult.return_code) << std::endl;
            
            // Create PathResult
            PathResult<Complex<T>> pathResult(
                trackResult.solution,
                trackResult.return_code,
                trackResult.accuracy,
                trackResult.t,
                trackResult.steps(),
                false, // TODO: Check if solution is real
                false  // TODO: Check if solution is singular
            );
            
            result.pathResults.push_back(pathResult);
            
            // If successful, add to solutions
            if (trackResult.isSuccess()) {
                result.solutions.push_back(trackResult.solution);
                result.successCount++;
            }
        }
        
        return result;
    }
    
    // Generate initial solutions for a given system
    std::vector<ComplexVector<T>> generateInitialSolutions(const System<T>& G) const {
        // For now, implement a simple total degree homotopy initial solution generation
        // This works for systems where each equation is a monomial
        std::vector<ComplexVector<T>> solutions;
        size_t n = G.numberOfVariables();
        size_t m = G.size();
        
        if (n != m) {
            // Only works for square systems
            return solutions;
        }
        
        // Calculate total degree
        std::vector<int> degrees(m, 0);
        const auto& polynomials = G.getPolynomials();
        for (size_t i = 0; i < m; ++i) {
            // Get the degree of each polynomial
            degrees[i] = polynomials[i].degree();
        }
        
        // Generate all initial solutions
        std::vector<ComplexVector<T>> current_solutions;
        current_solutions.push_back(ComplexVector<T>());
        
        for (size_t i = 0; i < n; ++i) {
            std::vector<ComplexVector<T>> new_solutions;
            int degree = degrees[i];
            
            // Generate all roots of x^degree = 1
            for (int j = 0; j < degree; ++j) {
                double theta = 2 * M_PI * j / degree;
                Complex<T> root(cos(theta), sin(theta));
                
                // Add this root to all existing solutions
                for (auto& sol : current_solutions) {
                    ComplexVector<T> new_sol = sol;
                    new_sol.push_back(root);
                    new_solutions.push_back(new_sol);
                }
            }
            
            current_solutions = new_solutions;
        }
        
        return current_solutions;
    }
    
    // Set solver options
    void setOptions(const SolverOptions& options) {
        this->options = options;
    }
};

} // namespace HomotopyContinuation

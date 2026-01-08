#pragma once

#include <vector>
#include <complex>
#include <random>
#include <memory>
#include <iostream>
#include <iomanip>

#include "Polynomial.h"
#include "Homotopy.h"
#include "Newton.h"
#include "PathTracker.h"
#include "Predictor.h"
#include "LinearAlgebra.h"
#include "Solver.h"
#include "EndgameTracker.h"

namespace HomotopyContinuation {

// Core functionality
enum class CompileMode {
    NONE,
    MIXED,
    ALL
};

// Static variable for default compile mode
static CompileMode defaultCompileMode = CompileMode::MIXED;

// Set the default compile mode
void setDefaultCompile(CompileMode mode) {
    defaultCompileMode = mode;
}

// Solution class for storing individual solutions
template <typename T>
class Solution {
public:
    Solution() = default;
    Solution(const std::vector<T>& point, bool isReal = false, bool isSingular = false)
        : point(point), isReal(isReal), isSingular(isSingular) {}

    const std::vector<T>& getPoint() const { return point; }
    bool isRealSolution() const { return isReal; }
    bool isSingularSolution() const { return isSingular; }

private:
    std::vector<T> point;
    bool isReal;
    bool isSingular;
};

// Result class for storing solutions
template <typename T>
class Result {
public:
    Result() = default;
    
    // Add a solution to the result
    void addSolution(const Solution<T>& solution) {
        solutions.push_back(solution);
    }
    
    void addSolution(const std::vector<T>& point, bool isReal = false, bool isSingular = false) {
        solutions.emplace_back(point, isReal, isSingular);
    }
    
    // Get the solutions
    const std::vector<Solution<T>>& getSolutions() const { return solutions; }
    
    // Get statistics
    size_t numberOfSolutions() const { return solutions.size(); }
    
    size_t numberOfRealSolutions() const {
        size_t count = 0;
        for (const auto& sol : solutions) {
            if (sol.isRealSolution()) {
                ++count;
            }
        }
        return count;
    }
    
    size_t numberOfSingularSolutions() const {
        size_t count = 0;
        for (const auto& sol : solutions) {
            if (sol.isSingularSolution()) {
                ++count;
            }
        }
        return count;
    }
    
    size_t numberOfRegularSolutions() const {
        return solutions.size() - numberOfSingularSolutions();
    }
    
    // Print the result
    void print() const {
        size_t nregular = numberOfRegularSolutions();
        size_t nsingular = numberOfSingularSolutions();
        size_t nreal = numberOfRealSolutions();
        size_t nregular_real = 0;
        size_t nsingular_real = 0;
        
        for (const auto& sol : solutions) {
            if (sol.isRealSolution()) {
                if (sol.isSingularSolution()) {
                    ++nsingular_real;
                } else {
                    ++nregular_real;
                }
            }
        }
        
        std::cout << "Result with " << solutions.size() << " solutions" << std::endl;
        std::cout << "==============================" << std::endl;
        std::cout << "• " << nregular << " non-singular solutions (" << nregular_real << " real)" << std::endl;
        std::cout << "• " << nsingular << " singular solutions (" << nsingular_real << " real)" << std::endl;
        std::cout << "• " << npaths << " paths tracked" << std::endl;
        std::cout << "• random seed: 0x" << std::hex << seed << std::dec << std::endl;
        
        // Print solutions
        for (size_t i = 0; i < solutions.size(); ++i) {
            const auto& sol = solutions[i];
            std::cout << "\nSolution " << (i + 1) << ":" << std::endl;
            std::cout << "  Type: " << (sol.isSingularSolution() ? "singular" : "regular") << std::endl;
            std::cout << "  Real: " << (sol.isRealSolution() ? "yes" : "no") << std::endl;
            std::cout << "  Point: [";
            const auto& point = sol.getPoint();
            for (size_t j = 0; j < point.size(); ++j) {
                std::cout << std::fixed << std::setprecision(4) << point[j];
                if (j < point.size() - 1) {
                    std::cout << ", ";
                }
            }
            std::cout << "]" << std::endl;
        }
    }

private:
    std::vector<Solution<T>> solutions;
    size_t npaths = 0;
    uint32_t seed = 0;
};

// Main solve function template
template <typename T>
Result<Complex<T>> solve(const System<T>& system) {
    // Use the existing Solver<T> class from Solver.h
    Solver<T> solver;
    SolverResult<T> solverResult = solver.solve(system);
    
    // Convert SolverResult to Result
    Result<Complex<T>> result;
    result.solutions.reserve(solverResult.solutions.size());
    
    for (const auto& sol : solverResult.solutions) {
        result.addSolution(sol);
    }
    
    return result;
}

// Backward compatibility aliases
typedef Solution<ComplexDouble> SolutionDouble;
typedef Solution<ComplexLongDouble> SolutionLongDouble;
typedef Result<ComplexDouble> ResultDouble;
typedef Result<ComplexLongDouble> ResultLongDouble;

// Backward compatibility solve function
ResultDouble solve(const SystemDouble& system) {
    return solve<double>(system);
}

} // namespace HomotopyContinuation

#pragma once

#include "Homotopy.h"
#include "LinearAlgebra.h"
#include <cmath>
#include <limits>

namespace HomotopyContinuation {

// Template NewtonOptions class for Newton iteration options
template <typename T>
struct NewtonOptions {
    double tolerance = 1e-14;
    int maxIterations = 20;
    bool verbose = false;
    bool extendedPrecision = false;
    double contractionFactor = 1.0;
};

// Template NewtonResult class for storing Newton iteration results
template <typename T>
struct NewtonResult {
    bool converged = false;
    std::vector<T> solution;
    double error = 0.0;
    int iterations = 0;
    double residual = 0.0;
};

// Template NewtonResult class for storing Newton iteration results with return codes
template <typename T>
struct NewtonResultWithCode {
    enum class ReturnCode {
        SUCCESS,
        REJECTED,
        MAX_ITERS
    };

    ReturnCode returnCode = ReturnCode::MAX_ITERS;
    std::vector<T> x;
    double accuracy = 0.0;
    double residual = 0.0;
    int iters = 0;
    double contractionRatio = 0.0;

    NewtonResultWithCode() = default;
    NewtonResultWithCode(ReturnCode code, const std::vector<T>& x, double accuracy, double residual, int iters, double contractionRatio)
        : returnCode(code), x(x), accuracy(accuracy), residual(residual), iters(iters), contractionRatio(contractionRatio) {}

    // Getters
    ReturnCode getReturnCode() const { return returnCode; }
    const std::vector<T>& getSolution() const { return x; }
    double getAccuracy() const { return accuracy; }
    double getResidual() const { return residual; }
    int getIterations() const { return iters; }
    double getContractionRatio() const { return contractionRatio; }

    // Check if the iteration was successful
    bool isSuccess() const { return returnCode == ReturnCode::SUCCESS; }
};

// Template NewtonCache class for pre-allocating memory
template <typename T>
class NewtonCache {
public:
    NewtonCache(const System<T>& F) {
        size_t nvars = F.numberOfVariables();
        size_t neqns = F.size();
        
        x.resize(nvars);
        deltaX.resize(nvars);
        residual.resize(neqns);
        jacobian.resize(neqns, std::vector<T>(nvars));
    }
    
    NewtonCache(const Homotopy<T>& H) {
        size_t nvars = H.numberOfVariables();
        size_t neqns = H.numberOfEquations();
        
        x.resize(nvars);
        deltaX.resize(nvars);
        residual.resize(neqns);
        jacobian.resize(neqns, std::vector<T>(nvars));
    }
    
    // Getters (const versions)
    const std::vector<T>& getX() const { return x; }
    const std::vector<T>& getDeltaX() const { return deltaX; }
    const std::vector<T>& getResidual() const { return residual; }
    const std::vector<std::vector<T>>& getJacobian() const { return jacobian; }
    
    // Non-const getters
    std::vector<T>& getX() { return x; }
    std::vector<T>& getDeltaX() { return deltaX; }
    std::vector<T>& getResidual() { return residual; }
    std::vector<std::vector<T>>& getJacobian() { return jacobian; }
    
private:
    std::vector<T> x;
    std::vector<T> deltaX;
    std::vector<T> residual;
    std::vector<std::vector<T>> jacobian;
};

// Newton class for performing Newton iterations
template <typename T>
class Newton {
public:
    Newton() = default;
    
    // Solve linear system Ax = b using Gaussian elimination for real matrices and vectors
    std::vector<T> solveLinearSystem(const std::vector<std::vector<T>>& A, const std::vector<T>& b) {
        size_t n = A.size();
        if (A[0].size() != n || b.size() != n) {
            throw std::invalid_argument("Matrix must be square and vector must have the same size");
        }
        
        // Use LinearAlgebra utility for solving
        return LinearAlgebra<T>::solveGauss(A, b);
    }
    
    // Solve linear system Ax = b using Gaussian elimination for complex matrices and vectors
    ComplexVector<T> solveLinearSystem(const ComplexMatrix<T>& A, const ComplexVector<T>& b) {
        size_t n = A.size();
        if (A[0].size() != n || b.size() != n) {
            throw std::invalid_argument("Matrix must be square and vector must have the same size");
        }
        
        // Use LinearAlgebra utility for solving complex systems
        return LinearAlgebra<T>::solveGauss(A, b);
    }
    
    // Correct a point using Newton iteration for a System with real vectors
    NewtonResult<T> correct(const System<T>& F, const std::vector<T>& x0, const NewtonOptions<T>& options) {
        NewtonResult<T> result;
        result.solution = x0;
        
        size_t n = x0.size();
        
        for (int iter = 0; iter < options.maxIterations; ++iter) {
            // Evaluate system and Jacobian
            std::vector<T> F_eval = F.evaluate(result.solution);
            std::vector<std::vector<T>> J = F.jacobian(result.solution);
            
            // Calculate residual
            double residual = 0.0;
            for (const auto& f : F_eval) {
                residual += std::norm(f);
            }
            residual = std::sqrt(residual);
            
            // Check if we've converged
            if (residual < options.tolerance) {
                result.converged = true;
                result.error = residual;
                result.iterations = iter;
                result.residual = residual;
                return result;
            }
            
            // Solve J*delta_x = -F_eval
            std::vector<T> rhs(n);
            for (size_t i = 0; i < n; ++i) {
                rhs[i] = -F_eval[i];
            }
            std::vector<T> delta_x = solveLinearSystem(J, rhs);
            
            // Update solution
            for (size_t i = 0; i < n; ++i) {
                result.solution[i] += delta_x[i];
            }
            
            // Calculate error
            double error = 0.0;
            for (const auto& dx : delta_x) {
                error += std::norm(dx);
            }
            error = std::sqrt(error);
            
            if (options.verbose) {
                std::cout << "Iteration " << iter + 1 << ": error = " << error 
                          << ", residual = " << residual << std::endl;
            }
        }
        
        // Max iterations reached
        result.converged = false;
        // Calculate final residual
        std::vector<T> F_eval = F.evaluate(result.solution);
        double residual = 0.0;
        for (const auto& f : F_eval) {
            residual += std::norm(f);
        }
        result.residual = std::sqrt(residual);
        result.error = result.residual;
        result.iterations = options.maxIterations;
        
        return result;
    }
    
    // Correct a point using Newton iteration for a System with complex vectors
    NewtonResult<Complex<T>> correct(const System<T>& F, const ComplexVector<T>& x0, const NewtonOptions<T>& options) {
        NewtonResult<Complex<T>> result;
        result.solution = x0;
        
        size_t n = x0.size();
        
        for (int iter = 0; iter < options.maxIterations; ++iter) {
            // Evaluate system and Jacobian
            ComplexVector<T> F_eval = F.evaluate(result.solution);
            ComplexMatrix<T> J = F.jacobian(result.solution);
            
            // Calculate residual
            double residual = 0.0;
            for (const auto& f : F_eval) {
                residual += std::norm(f);
            }
            residual = std::sqrt(residual);
            
            // Check if we've converged
            if (residual < options.tolerance) {
                result.converged = true;
                result.error = residual;
                result.iterations = iter;
                result.residual = residual;
                return result;
            }
            
            // Solve J*delta_x = -F_eval
            ComplexVector<T> rhs(n);
            for (size_t i = 0; i < n; ++i) {
                rhs[i] = -F_eval[i];
            }
            ComplexVector<T> delta_x = solveLinearSystem(J, rhs);
            
            // Update solution
            for (size_t i = 0; i < n; ++i) {
                result.solution[i] += delta_x[i];
            }
            
            // Calculate error
            double error = 0.0;
            for (const auto& dx : delta_x) {
                error += std::norm(dx);
            }
            error = std::sqrt(error);
            
            if (options.verbose) {
                std::cout << "Iteration " << iter + 1 << ": error = " << error 
                          << ", residual = " << residual << std::endl;
            }
        }
        
        // Max iterations reached
        result.converged = false;
        // Calculate final residual
        ComplexVector<T> F_eval = F.evaluate(result.solution);
        double residual = 0.0;
        for (const auto& f : F_eval) {
            residual += std::norm(f);
        }
        result.residual = std::sqrt(residual);
        result.error = result.residual;
        result.iterations = options.maxIterations;
        
        return result;
    }
    
    // Correct a point using Newton iteration for a Homotopy
    NewtonResult<T> correct(const Homotopy<T>& H, const std::vector<T>& x0, double t, const NewtonOptions<T>& options) {
        NewtonResult<T> result;
        result.solution = x0;
        
        size_t n = x0.size();
        
        for (int iter = 0; iter < options.maxIterations; ++iter) {
            // Evaluate homotopy and Jacobian
            std::vector<T> H_eval = H.evaluate(result.solution, t);
            std::vector<std::vector<T>> J = H.jacobian(result.solution, t);
            
            // Calculate residual
            double residual = 0.0;
            for (const auto& h : H_eval) {
                residual += std::norm(h);
            }
            residual = std::sqrt(residual);
            
            // Check if we've converged
            if (residual < options.tolerance) {
                result.converged = true;
                result.error = residual;
                result.iterations = iter;
                result.residual = residual;
                return result;
            }
            
            // Solve J*delta_x = -H_eval
            std::vector<T> rhs(n);
            for (size_t i = 0; i < n; ++i) {
                rhs[i] = -H_eval[i];
            }
            std::vector<T> delta_x = solveLinearSystem(J, rhs);
            
            // Update solution
            for (size_t i = 0; i < n; ++i) {
                result.solution[i] += delta_x[i];
            }
            
            // Calculate error
            double error = 0.0;
            for (const auto& dx : delta_x) {
                error += std::norm(dx);
            }
            error = std::sqrt(error);
            
            if (options.verbose) {
                std::cout << "Iteration " << iter + 1 << ": error = " << error 
                          << ", residual = " << residual << std::endl;
            }
        }
        
        // Max iterations reached
        result.converged = false;
        // Calculate final residual
        std::vector<T> H_eval = H.evaluate(result.solution, t);
        double residual = 0.0;
        for (const auto& h : H_eval) {
            residual += std::norm(h);
        }
        result.residual = std::sqrt(residual);
        result.error = result.residual;
        result.iterations = options.maxIterations;
        
        return result;
    }
};

// Template norm functions
template <typename T>
inline double infNorm(const std::vector<T>& v) {
    double maxNorm = 0.0;
    for (const auto& val : v) {
        maxNorm = std::max(maxNorm, static_cast<double>(std::abs(val)));
    }
    return maxNorm;
}

template <typename T>
inline double infNorm(const std::vector<std::vector<T>>& m) {
    double maxNorm = 0.0;
    for (const auto& row : m) {
        maxNorm = std::max(maxNorm, infNorm(row));
    }
    return maxNorm;
}

// Template Newton iteration function
template <typename T>
NewtonResultWithCode<T> newton(
    const System<T>& F,
    const std::vector<T>& x0,
    const NewtonCache<T>& cache,
    double atol = 1e-8,
    double rtol = 1e-8,
    int maxIters = 20,
    bool extendedPrecision = false,
    double contractionFactor = 1.0,
    int minContractionIters = 1000000,
    double maxAbsNormFirstUpdate = std::numeric_limits<double>::infinity(),
    double maxRelNormFirstUpdate = std::numeric_limits<double>::infinity()
) {
    // Create local copies of the cache data
    std::vector<T> x = x0;
    std::vector<T> deltaX(x.size());
    std::vector<T> residual(x.size());
    std::vector<std::vector<T>> jacobian(F.size(), std::vector<T>(F.numberOfVariables()));
    
    double a = contractionFactor;
    double norm_x = infNorm(x);
    double norm_deltaX_i = 0.0;
    double norm_deltaX_i_1 = 0.0;
    
    size_t neqns = F.size();
    size_t nvars = F.numberOfVariables();
    
    for (int i = 1; i <= maxIters; ++i) {
        // Evaluate residual and Jacobian
        residual = F.evaluate(x);
        jacobian = F.jacobian(x);
        
        // Solve linear system JΔx = -r using Gaussian elimination
        std::vector<T> rhs(nvars);
        for (size_t j = 0; j < nvars; ++j) {
            rhs[j] = -residual[j];
        }
        deltaX = LinearAlgebra<T>::solveGauss(jacobian, rhs);
        
        norm_deltaX_i = infNorm(deltaX);
        
        // Update x
        for (size_t j = 0; j < nvars; ++j) {
            x[j] -= deltaX[j];
        }
        
        if (i > 1) {
            if (norm_deltaX_i < a * norm_deltaX_i_1) {
                norm_deltaX_i_1 = norm_deltaX_i;
                a *= a;
            } else if (i > minContractionIters || norm_deltaX_i < std::max(atol, rtol * norm_x)) {
                return NewtonResultWithCode<T>(
                    NewtonResultWithCode<T>::ReturnCode::SUCCESS,
                    x,
                    norm_deltaX_i,
                    infNorm(residual),
                    i,
                    norm_deltaX_i / norm_deltaX_i_1
                );
            } else {
                return NewtonResultWithCode<T>(
                    NewtonResultWithCode<T>::ReturnCode::REJECTED,
                    x,
                    norm_deltaX_i,
                    infNorm(residual),
                    i,
                    norm_deltaX_i / norm_deltaX_i_1
                );
            }
        } else if (i == 1 && (norm_deltaX_i > maxRelNormFirstUpdate * norm_x || norm_deltaX_i > maxAbsNormFirstUpdate)) {
            return NewtonResultWithCode<T>(
                NewtonResultWithCode<T>::ReturnCode::REJECTED,
                x,
                norm_deltaX_i,
                infNorm(residual),
                i,
                std::numeric_limits<double>::quiet_NaN()
            );
        } else {
            norm_deltaX_i_1 = norm_deltaX_i;
        }
    }
    
    return NewtonResultWithCode<T>(
        NewtonResultWithCode<T>::ReturnCode::MAX_ITERS,
        x,
        norm_deltaX_i,
        infNorm(residual),
        maxIters,
        norm_deltaX_i / norm_deltaX_i_1
    );
}

// Overload for Homotopy (template version)
template <typename T>
NewtonResultWithCode<Complex<T>> newton(
    const Homotopy<T>& H,
    const ComplexVector<T>& x0,
    double t,
    const NewtonCache<T>& cache,
    double atol = 1e-8,
    double rtol = 1e-8,
    int maxIters = 20,
    bool extendedPrecision = false,
    double contractionFactor = 1.0,
    int minContractionIters = 1000000,
    double maxAbsNormFirstUpdate = std::numeric_limits<double>::infinity(),
    double maxRelNormFirstUpdate = std::numeric_limits<double>::infinity()
) {
    // Create local copies of the cache data
    ComplexVector<T> x = x0;
    ComplexVector<T> deltaX(x.size());
    ComplexVector<T> residual(x.size());
    ComplexMatrix<T> jacobian(H.numberOfEquations(), ComplexVector<T>(H.numberOfVariables()));
    
    double a = contractionFactor;
    double norm_x = infNorm(x);
    double norm_deltaX_i = 0.0;
    double norm_deltaX_i_1 = 0.0;
    
    size_t neqns = H.numberOfEquations();
    size_t nvars = H.numberOfVariables();
    
    for (int i = 1; i <= maxIters; ++i) {
        // Evaluate residual and Jacobian
        residual = H.evaluate(x, t);
        jacobian = H.jacobian(x, t);
        
        // Solve linear system JΔx = -r using Gaussian elimination
        ComplexVector<T> rhs(nvars);
        for (size_t j = 0; j < nvars; ++j) {
            rhs[j] = -residual[j];
        }
        deltaX = LinearAlgebra<T>::solveGauss(jacobian, rhs);
        
        norm_deltaX_i = infNorm(deltaX);
        
        // Update x
        for (size_t j = 0; j < nvars; ++j) {
            x[j] -= deltaX[j];
        }
        
        if (i > 1) {
            if (norm_deltaX_i < a * norm_deltaX_i_1) {
                norm_deltaX_i_1 = norm_deltaX_i;
                a *= a;
            } else if (i > minContractionIters || norm_deltaX_i < std::max(atol, rtol * norm_x)) {
                return NewtonResultWithCode<Complex<T>>(
                    NewtonResultWithCode<Complex<T>>::ReturnCode::SUCCESS,
                    x,
                    norm_deltaX_i,
                    infNorm(residual),
                    i,
                    norm_deltaX_i / norm_deltaX_i_1
                );
            } else {
                return NewtonResultWithCode<Complex<T>>(
                    NewtonResultWithCode<Complex<T>>::ReturnCode::REJECTED,
                    x,
                    norm_deltaX_i,
                    infNorm(residual),
                    i,
                    norm_deltaX_i / norm_deltaX_i_1
                );
            }
        } else if (i == 1 && (norm_deltaX_i > maxRelNormFirstUpdate * norm_x || norm_deltaX_i > maxAbsNormFirstUpdate)) {
            return NewtonResultWithCode<Complex<T>>(
                NewtonResultWithCode<Complex<T>>::ReturnCode::REJECTED,
                x,
                norm_deltaX_i,
                infNorm(residual),
                i,
                std::numeric_limits<double>::quiet_NaN()
            );
        } else {
            norm_deltaX_i_1 = norm_deltaX_i;
        }
    }
    
    return NewtonResultWithCode<Complex<T>>(
        NewtonResultWithCode<Complex<T>>::ReturnCode::MAX_ITERS,
        x,
        norm_deltaX_i,
        infNorm(residual),
        maxIters,
        norm_deltaX_i / norm_deltaX_i_1
    );
}

// Helper function to create a NewtonCache for a System
template <typename T>
inline NewtonCache<T> createNewtonCache(const System<T>& F) {
    return NewtonCache<T>(F);
}

// Helper function to create a NewtonCache for a Homotopy
template <typename T>
inline NewtonCache<T> createNewtonCache(const Homotopy<T>& H) {
    return NewtonCache<T>(H);
}

} // namespace HomotopyContinuation

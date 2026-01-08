#pragma once

#include "Polynomial.h"
#include <xsimd/xsimd.hpp> // For cross-platform SIMD support

namespace HomotopyContinuation {

// Linear algebra utilities for solving linear systems
template <typename T>
class LinearAlgebra {
public:
    // Solve linear system Ax = b using Gaussian elimination
    static ComplexVector<T> solveGauss(const ComplexMatrix<T>& A, const ComplexVector<T>& b) {
        size_t n = A.size();
        if (A[0].size() != n || b.size() != n) {
            throw std::invalid_argument("Matrix must be square and vector must have the same size");
        }
        
        // Create augmented matrix [A | b]
        std::vector<std::vector<Complex<T>>> aug(n, std::vector<Complex<T>>(n + 1));
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                aug[i][j] = A[i][j];
            }
            aug[i][n] = b[i];
        }
        
        // Forward elimination with partial pivoting
        for (size_t k = 0; k < n; ++k) {
            // Find pivot row
            size_t pivotRow = k;
            double maxVal = std::abs(aug[k][k]);
            for (size_t i = k + 1; i < n; ++i) {
                double val = std::abs(aug[i][k]);
                if (val > maxVal) {
                    maxVal = val;
                    pivotRow = i;
                }
            }
            
            // Swap rows if necessary
            if (pivotRow != k) {
                std::swap(aug[k], aug[pivotRow]);
            }
            
            // Check for singular matrix
            if (std::abs(aug[k][k]) < 1e-12) {
                throw std::runtime_error("Matrix is singular or nearly singular");
            }
            
            // Eliminate lower triangular part
            for (size_t i = k + 1; i < n; ++i) {
                Complex<T> factor = aug[i][k] / aug[k][k];
                for (size_t j = k; j < n + 1; ++j) {
                    aug[i][j] -= factor * aug[k][j];
                }
            }
        }
        
        // Backward substitution
        ComplexVector<T> x(n);
        for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
            x[i] = aug[i][n];
            for (size_t j = i + 1; j < n; ++j) {
                x[i] -= aug[i][j] * x[j];
            }
            x[i] /= aug[i][i];
        }
        
        return x;
    }
    
    // Compute the inverse of a matrix using Gaussian elimination
    static ComplexMatrix<T> inverseGauss(const ComplexMatrix<T>& A) {
        size_t n = A.size();
        if (A[0].size() != n) {
            throw std::invalid_argument("Matrix must be square");
        }
        
        // Create augmented matrix [A | I]
        std::vector<std::vector<Complex<T>>> aug(n, std::vector<Complex<T>>(2 * n));
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                aug[i][j] = A[i][j];
            }
            aug[i][i + n] = Complex<T>(1.0, 0.0); // Identity matrix
        }
        
        // Forward elimination with partial pivoting
        for (size_t k = 0; k < n; ++k) {
            // Find pivot row
            size_t pivotRow = k;
            double maxVal = std::abs(aug[k][k]);
            for (size_t i = k + 1; i < n; ++i) {
                double val = std::abs(aug[i][k]);
                if (val > maxVal) {
                    maxVal = val;
                    pivotRow = i;
                }
            }
            
            // Swap rows if necessary
            if (pivotRow != k) {
                std::swap(aug[k], aug[pivotRow]);
            }
            
            // Check for singular matrix
            if (std::abs(aug[k][k]) < 1e-12) {
                throw std::runtime_error("Matrix is singular or nearly singular");
            }
            
            // Eliminate lower triangular part
            for (size_t i = k + 1; i < n; ++i) {
                Complex<T> factor = aug[i][k] / aug[k][k];
                for (size_t j = k; j < 2 * n; ++j) {
                    aug[i][j] -= factor * aug[k][j];
                }
            }
        }
        
        // Backward elimination to get upper triangular matrix
        for (int k = static_cast<int>(n) - 1; k > 0; --k) {
            for (int i = k - 1; i >= 0; --i) {
                Complex<T> factor = aug[i][k] / aug[k][k];
                for (size_t j = k; j < 2 * n; ++j) {
                    aug[i][j] -= factor * aug[k][j];
                }
            }
        }
        
        // Normalize rows to get identity matrix on the left
        for (size_t i = 0; i < n; ++i) {
            Complex<T> diag = aug[i][i];
            for (size_t j = 0; j < 2 * n; ++j) {
                aug[i][j] /= diag;
            }
        }
        
        // Extract inverse matrix from augmented matrix
        ComplexMatrix<T> inv(n, ComplexVector<T>(n));
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                inv[i][j] = aug[i][j + n];
            }
        }
        
        return inv;
    }
    
    // Matrix-vector multiplication (SIMD optimized for double precision)
    static ComplexVector<T> multiply(const ComplexMatrix<T>& A, const ComplexVector<T>& x) {
        size_t m = A.size();
        size_t n = A[0].size();
        if (x.size() != n) {
            throw std::invalid_argument("Matrix and vector dimensions do not match for multiplication");
        }
        
        ComplexVector<T> result(m, Complex<T>(0.0, 0.0));
        
        if constexpr (std::is_same_v<T, double>) {
            // xsimd optimized implementation for double precision
            using batch_type = xsimd::batch<double>;
            const size_t batch_size = batch_type::size;
            
            for (size_t i = 0; i < m; ++i) {
                double re = 0.0;
                double im = 0.0;
                
                size_t j = 0;
                
                // Process aligned part with xsimd
                for (; j + batch_size <= n; j += batch_size) {
                    batch_type real_sum = batch_type(0.0);
                    batch_type imag_sum = batch_type(0.0);
                    
                    for (size_t k = 0; k < batch_size; k += 2) {
                        // Load two complex numbers (4 doubles) from matrix
                        const double* A_ptr = reinterpret_cast<const double*>(&A[i][j + k]);
                        batch_type A_re = xsimd::load_unaligned(A_ptr);
                        batch_type A_im = xsimd::load_unaligned(A_ptr + 2);
                        
                        // Load two complex numbers (4 doubles) from vector
                        const double* x_ptr = reinterpret_cast<const double*>(&x[j + k]);
                        batch_type x_re = xsimd::load_unaligned(x_ptr);
                        batch_type x_im = xsimd::load_unaligned(x_ptr + 2);
                        
                        // (A_re + iA_im) * (x_re + ix_im) = (A_re*x_re - A_im*x_im) + i(A_re*x_im + A_im*x_re)
                        batch_type real_part = xsimd::sub(xsimd::mul(A_re, x_re), xsimd::mul(A_im, x_im));
                        batch_type imag_part = xsimd::add(xsimd::mul(A_re, x_im), xsimd::mul(A_im, x_re));
                        
                        real_sum = xsimd::add(real_sum, real_part);
                        imag_sum = xsimd::add(imag_sum, imag_part);
                    }
                    
                    // Extract sum from xsimd registers
                    re += xsimd::reduce_add(real_sum);
                    im += xsimd::reduce_add(imag_sum);
                }
                
                // Process remaining elements (if any)
                for (; j < n; ++j) {
                    const Complex<T>& A_elem = A[i][j];
                    const Complex<T>& x_elem = x[j];
                    re += A_elem.real() * x_elem.real() - A_elem.imag() * x_elem.imag();
                    im += A_elem.real() * x_elem.imag() + A_elem.imag() * x_elem.real();
                }
                
                result[i] = Complex<T>(re, im);
            }
        } else {
            // Fallback implementation for other precisions
            for (size_t i = 0; i < m; ++i) {
                for (size_t j = 0; j < n; ++j) {
                    result[i] += A[i][j] * x[j];
                }
            }
        }
        
        return result;
    }
    
    // Compute the infinity norm of a vector (SIMD optimized for double precision)
    static double infNorm(const ComplexVector<T>& v) {
        if constexpr (std::is_same_v<T, double>) {
            // xsimd optimized implementation for double precision
            using batch_type = xsimd::batch<double>;
            const size_t n = v.size();
            const size_t batch_size = batch_type::size;
            const size_t aligned_size = (n / batch_size) * batch_size;
            
            // Initialize with zero
            batch_type max_norm_vec = batch_type(0.0);
            
            // Process aligned part with xsimd
            for (size_t i = 0; i < aligned_size; i += batch_size) {
                batch_type real_sq = batch_type(0.0);
                batch_type imag_sq = batch_type(0.0);
                
                for (size_t k = 0; k < batch_size; k += 2) {
                    // Load two complex numbers (4 doubles)
                    const double* v_ptr = reinterpret_cast<const double*>(&v[i + k]);
                    batch_type re = xsimd::load_unaligned(v_ptr);
                    batch_type im = xsimd::load_unaligned(v_ptr + 2);
                    
                    // Compute real^2 + imag^2
                    real_sq = xsimd::add(real_sq, xsimd::mul(re, re));
                    imag_sq = xsimd::add(imag_sq, xsimd::mul(im, im));
                }
                
                batch_type abs_sq = xsimd::add(real_sq, imag_sq);
                max_norm_vec = xsimd::max(max_norm_vec, abs_sq);
            }
            
            // Extract max values from xsimd register
            double max_sq = xsimd::reduce_max(max_norm_vec);
            double max_norm = std::sqrt(max_sq);
            
            // Process remaining elements (if any)
            for (size_t i = aligned_size; i < n; ++i) {
                const double abs_val = std::abs(v[i]);
                if (abs_val > max_norm) {
                    max_norm = abs_val;
                }
            }
            
            return max_norm;
        } else {
            // Fallback for other precisions
            double maxNorm = 0.0;
            for (const auto& val : v) {
                maxNorm = std::max(maxNorm, std::abs(val));
            }
            return maxNorm;
        }
    }
    
    // Compute the infinity norm of a matrix (SIMD optimized for double precision)
    static double infNorm(const ComplexMatrix<T>& A) {
        if constexpr (std::is_same_v<T, double>) {
            // xsimd optimized implementation for double precision
            double maxNorm = 0.0;
            using batch_type = xsimd::batch<double>;
            const size_t batch_size = batch_type::size;
            
            for (const auto& row : A) {
                const size_t n = row.size();
                const size_t aligned_size = (n / batch_size) * batch_size;
                
                double rowSum = 0.0;
                
                // Process aligned part with xsimd
                for (size_t j = 0; j < aligned_size; j += batch_size) {
                    batch_type sum = batch_type(0.0);
                    
                    for (size_t k = 0; k < batch_size; k += 2) {
                        // Load two complex numbers (4 doubles)
                        const double* row_ptr = reinterpret_cast<const double*>(&row[j + k]);
                        batch_type re = xsimd::load_unaligned(row_ptr);
                        batch_type im = xsimd::load_unaligned(row_ptr + 2);
                        
                        // Compute sqrt(real^2 + imag^2) and accumulate
                        batch_type real_sq = xsimd::mul(re, re);
                        batch_type imag_sq = xsimd::mul(im, im);
                        batch_type abs_sq = xsimd::add(real_sq, imag_sq);
                        batch_type abs_val = xsimd::sqrt(abs_sq);
                        
                        sum = xsimd::add(sum, abs_val);
                    }
                    
                    // Extract row sum from xsimd register
                    rowSum += xsimd::reduce_add(sum);
                }
                
                // Process remaining elements (if any)
                for (size_t j = aligned_size; j < n; ++j) {
                    rowSum += std::abs(row[j]);
                }
                
                // Update max norm
                if (rowSum > maxNorm) {
                    maxNorm = rowSum;
                }
            }
            
            return maxNorm;
        } else {
            // Fallback for other precisions
            double maxNorm = 0.0;
            for (const auto& row : A) {
                double rowSum = 0.0;
                for (const auto& val : row) {
                    rowSum += std::abs(val);
                }
                maxNorm = std::max(maxNorm, rowSum);
            }
            return maxNorm;
        }
    }
    
    // Compute the 2-norm of a vector (SIMD optimized for double precision)
    static double norm(const ComplexVector<T>& v) {
        if constexpr (std::is_same_v<T, double>) {
            // xsimd optimized implementation for double precision
            using batch_type = xsimd::batch<double>;
            const size_t n = v.size();
            const size_t batch_size = batch_type::size;
            const size_t aligned_size = (n / batch_size) * batch_size;
            
            // Initialize with zero
            batch_type sum_vec = batch_type(0.0);
            
            // Process aligned part with xsimd
            for (size_t i = 0; i < aligned_size; i += batch_size) {
                batch_type real_sq = batch_type(0.0);
                batch_type imag_sq = batch_type(0.0);
                
                for (size_t k = 0; k < batch_size; k += 2) {
                    // Load two complex numbers (4 doubles)
                    const double* v_ptr = reinterpret_cast<const double*>(&v[i + k]);
                    batch_type re = xsimd::load_unaligned(v_ptr);
                    batch_type im = xsimd::load_unaligned(v_ptr + 2);
                    
                    // Compute real^2 + imag^2
                    real_sq = xsimd::add(real_sq, xsimd::mul(re, re));
                    imag_sq = xsimd::add(imag_sq, xsimd::mul(im, im));
                }
                
                batch_type abs_sq = xsimd::add(real_sq, imag_sq);
                sum_vec = xsimd::add(sum_vec, abs_sq);
            }
            
            // Extract sum from xsimd register
            double sum = xsimd::reduce_add(sum_vec);
            
            // Process remaining elements (if any)
            for (size_t i = aligned_size; i < n; ++i) {
                const double abs_val = std::abs(v[i]);
                sum += abs_val * abs_val;
            }
            
            return std::sqrt(sum);
        } else {
            // Fallback for other precisions
            double sum = 0.0;
            for (const auto& val : v) {
                const double abs_val = std::abs(val);
                sum += abs_val * abs_val;
            }
            return std::sqrt(sum);
        }
    }
};

} // namespace HomotopyContinuation

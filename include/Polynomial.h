#pragma once

#include <vector>
#include <complex>
#include <string>
#include <map>
#include <algorithm>
#include <numeric>
#include <type_traits>

namespace HomotopyContinuation {

// Forward declarations of template types
template <typename T>
class Term;

template <typename T>
class Polynomial;

template <typename T>
class System;

// Template type aliases
template <typename T>
using Vector = std::vector<T>;

template <typename T>
using Complex = std::complex<T>;

template <typename T>
using ComplexVector = std::vector<Complex<T>>;

template <typename T>
using ComplexMatrix = std::vector<ComplexVector<T>>;

// PrecisionTraits class for handling different precision types
template <typename T>
struct PrecisionTraits {
    // Default: no next higher precision
    using HigherPrecision = T;
    static constexpr bool HasHigherPrecision = false;
    static constexpr double Epsilon = std::numeric_limits<T>::epsilon();
    static constexpr double MachinePrecision = std::numeric_limits<T>::epsilon();
};

// Specialization for double
template <>
struct PrecisionTraits<double> {
    using HigherPrecision = long double;
    static constexpr bool HasHigherPrecision = true;
    static constexpr double Epsilon = std::numeric_limits<double>::epsilon();
    static constexpr double MachinePrecision = std::numeric_limits<double>::epsilon();
};

// Specialization for long double
template <>
struct PrecisionTraits<long double> {
    using HigherPrecision = long double; // No higher precision available in standard C++
    static constexpr bool HasHigherPrecision = false;
    static constexpr double Epsilon = std::numeric_limits<long double>::epsilon();
    static constexpr double MachinePrecision = std::numeric_limits<long double>::epsilon();
};

// Precision conversion utilities
template <typename To, typename From>
Complex<To> convertComplex(const Complex<From>& c) {
    return Complex<To>(static_cast<To>(c.real()), static_cast<To>(c.imag()));
}

template <typename To, typename From>
ComplexVector<To> convertComplexVector(const ComplexVector<From>& v) {
    ComplexVector<To> result(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        result[i] = convertComplex<To, From>(v[i]);
    }
    return result;
}

template <typename To, typename From>
ComplexMatrix<To> convertComplexMatrix(const ComplexMatrix<From>& m) {
    ComplexMatrix<To> result(m.size());
    for (size_t i = 0; i < m.size(); ++i) {
        result[i] = convertComplexVector<To, From>(m[i]);
    }
    return result;
}

// Term class for polynomial terms
template <typename T>
class Term {
public:
    Term() : coefficient(1.0), exponents() {}
    Term(T coeff, const std::vector<int>& exps)
        : coefficient(coeff), exponents(exps) {}
    Term(Complex<T> coeff, const std::vector<int>& exps)
        : coefficient(coeff), exponents(exps) {}

    T realCoefficient() const { return coefficient.real(); }
    Complex<T> complexCoefficient() const { return coefficient; }
    const std::vector<int>& getExponents() const { return exponents; }

    bool operator==(const Term<T>& other) const {
        return coefficient == other.coefficient && exponents == other.exponents;
    }

private:
    Complex<T> coefficient;
    std::vector<int> exponents; // exponents[i] is the exponent of variable i
};

// Polynomial class for representing polynomials
template <typename T>
class Polynomial {
public:
    Polynomial() = default;
    
    // Add a term to the polynomial
    void addTerm(const Term<T>& term) {
        terms.push_back(term);
        size_t termVars = term.getExponents().size();
        nvars = std::max(nvars, termVars);
        
        // Update max degree
        int termDegree = std::accumulate(term.getExponents().begin(), term.getExponents().end(), 0);
        maxDegree = std::max(maxDegree, termDegree);
    }
    
    void addTerm(T coeff, const std::vector<int>& exps) {
        addTerm(Term<T>(coeff, exps));
    }
    
    void addTerm(Complex<T> coeff, const std::vector<int>& exps) {
        addTerm(Term<T>(coeff, exps));
    }
    
    // Evaluate the polynomial at a given point
    Complex<T> evaluate(const ComplexVector<T>& point) const {
        Complex<T> result = 0.0;
        
        for (const auto& term : terms) {
            const auto& exps = term.getExponents();
            Complex<T> termValue = term.complexCoefficient();
            
            for (size_t i = 0; i < exps.size() && i < point.size(); ++i) {
                if (exps[i] > 0) {
                    termValue *= std::pow(point[i], exps[i]);
                }
            }
            
            result += termValue;
        }
        
        return result;
    }
    
    // Evaluate the gradient of the polynomial at a given point
    ComplexVector<T> gradient(const ComplexVector<T>& point) const {
        ComplexVector<T> grad(nvars, 0.0);
        
        for (const auto& term : terms) {
            const auto& exps = term.getExponents();
            Complex<T> coeff = term.complexCoefficient();
            
            for (size_t i = 0; i < nvars; ++i) {
                if (i >= exps.size() || exps[i] == 0) {
                    continue; // No contribution to gradient for this variable
                }
                
                Complex<T> termValue = coeff;
                
                // Calculate the derivative of the term with respect to variable i
                for (size_t j = 0; j < exps.size() && j < point.size(); ++j) {
                    if (j == i) {
                        // Derivative with respect to i: exps[i] * point[i]^(exps[i]-1)
                        if (exps[j] > 1) {
                            termValue *= static_cast<T>(exps[j]) * std::pow(point[j], exps[j] - 1);
                        } else if (exps[j] == 1) {
                            // Derivative is just the coefficient
                            termValue *= static_cast<T>(1.0);
                        }
                    } else {
                        // Other variables: same as in evaluate
                        if (exps[j] > 0) {
                            termValue *= std::pow(point[j], exps[j]);
                        }
                    }
                }
                
                grad[i] += termValue;
            }
        }
        
        return grad;
    }
    
    // Get the degree of the polynomial
    int degree() const {
        return maxDegree;
    }
    
    // Get the number of variables
    size_t numberOfVariables() const {
        return nvars;
    }
    
    // Get the terms of the polynomial
    const std::vector<Term<T>>& getTerms() const { return terms; }

private:
    std::vector<Term<T>> terms;
    size_t nvars = 0;
    int maxDegree = 0;
};

// System class for polynomial systems
template <typename T>
class System {
public:
    System() = default;
    
    // Add a polynomial to the system
    void addPolynomial(const Polynomial<T>& poly) {
        polynomials.push_back(poly);
    }
    
    // Evaluate the system at a given point
    ComplexVector<T> evaluate(const ComplexVector<T>& point) const {
        ComplexVector<T> result(polynomials.size());
        
        for (size_t i = 0; i < polynomials.size(); ++i) {
            result[i] = polynomials[i].evaluate(point);
        }
        
        return result;
    }
    
    // Evaluate the Jacobian matrix of the system at a given point
    ComplexMatrix<T> jacobian(const ComplexVector<T>& point) const {
        ComplexMatrix<T> jac(polynomials.size());
        
        for (size_t i = 0; i < polynomials.size(); ++i) {
            jac[i] = polynomials[i].gradient(point);
        }
        
        return jac;
    }
    
    // Get the number of polynomials in the system
    size_t size() const { return polynomials.size(); }
    
    // Get the number of variables
    size_t numberOfVariables() const {
        if (polynomials.empty()) {
            return 0;
        }
        
        size_t maxVars = 0;
        for (const auto& poly : polynomials) {
            maxVars = std::max(maxVars, poly.numberOfVariables());
        }
        
        return maxVars;
    }
    
    // Get the polynomials in the system
    const std::vector<Polynomial<T>>& getPolynomials() const { return polynomials; }

private:
    std::vector<Polynomial<T>> polynomials;
};

// Default type aliases for backward compatibility
using ComplexDouble = std::complex<double>;
using VectorDouble = std::vector<double>;
using ComplexVectorDouble = std::vector<ComplexDouble>;
using ComplexMatrixDouble = std::vector<ComplexVectorDouble>;
using TermDouble = Term<double>;
using PolynomialDouble = Polynomial<double>;
using SystemDouble = System<double>;

// Long double type aliases
using ComplexLongDouble = std::complex<long double>;
using VectorLongDouble = std::vector<long double>;
using ComplexVectorLongDouble = std::vector<ComplexLongDouble>;
using ComplexMatrixLongDouble = std::vector<ComplexVectorLongDouble>;
using TermLongDouble = Term<long double>;
using PolynomialLongDouble = Polynomial<long double>;
using SystemLongDouble = System<long double>;

} // namespace HomotopyContinuation

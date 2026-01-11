#include "Polynomial.h"
#include <gtest/gtest.h>
#include <complex>

using namespace HomotopyContinuation;

TEST(PolynomialBasicTest, CanCreatePolynomialWithTerms) {
    // Create a polynomial and add terms
    Polynomial<double> poly;
    
    // Add term: 2x^2y
    std::vector<int> exps1 = {2, 1}; // x^2 y^1
    poly.addTerm(2.0, exps1);
    
    // Add term: -3xy^2
    std::vector<int> exps2 = {1, 2}; // x^1 y^2
    poly.addTerm(-3.0, exps2);
    
    // Add term: 5
    std::vector<int> exps3 = {0, 0}; // constant term
    poly.addTerm(5.0, exps3);
    
    // Verify polynomial has correct properties
    EXPECT_EQ(poly.numberOfVariables(), 2);
    EXPECT_EQ(poly.degree(), 3); // Maximum degree is 2+1=3
}

TEST(PolynomialBasicTest, CanEvaluatePolynomial) {
    // Create polynomial: 2x^2y - 3xy^2 + 5
    Polynomial<double> poly;
    poly.addTerm(2.0, {2, 1});
    poly.addTerm(-3.0, {1, 2});
    poly.addTerm(5.0, {0, 0});
    
    // Evaluate at x=1, y=2
    ComplexVector<double> point = {1.0, 2.0};
    std::complex<double> result = poly.evaluate(point);
    
    // Expected value: 2*(1)^2*(2) + (-3)*(1)*(2)^2 + 5 = 4 - 12 + 5 = -3
    std::complex<double> expected = -3.0;
    EXPECT_LT(std::abs(result - expected), 1e-10);
}

TEST(PolynomialBasicTest, CanCalculateGradient) {
    // Create polynomial: 2x^2y - 3xy^2 + 5
    Polynomial<double> poly;
    poly.addTerm(2.0, {2, 1});
    poly.addTerm(-3.0, {1, 2});
    poly.addTerm(5.0, {0, 0});
    
    // Calculate gradient at x=1, y=2
    ComplexVector<double> point = {1.0, 2.0};
    ComplexVector<double> grad = poly.gradient(point);
    
    // Expected gradient: [d/dx, d/dy]
    // d/dx = 4xy - 3y^2 = 4*1*2 - 3*4 = 8 - 12 = -4
    // d/dy = 2x^2 - 6xy = 2*1 - 6*1*2 = 2 - 12 = -10
    ComplexVector<double> expected_grad = {-4.0, -10.0};
    EXPECT_LT(std::abs(grad[0] - expected_grad[0]), 1e-10);
    EXPECT_LT(std::abs(grad[1] - expected_grad[1]), 1e-10);
}

TEST(PolynomialBasicTest, CanCreateAndEvaluateSystem) {
    // Create a polynomial: 2x^2y - 3xy^2 + 5
    Polynomial<double> poly;
    poly.addTerm(2.0, {2, 1});
    poly.addTerm(-3.0, {1, 2});
    poly.addTerm(5.0, {0, 0});
    
    // Create a system of polynomials
    System<double> system;
    system.addPolynomial(poly);
    
    // Add a second polynomial: x + y - 3
    Polynomial<double> poly2;
    poly2.addTerm(1.0, {1, 0}); // x^1
    poly2.addTerm(1.0, {0, 1}); // y^1
    poly2.addTerm(-3.0, {0, 0}); // constant term
    system.addPolynomial(poly2);
    
    // Verify system properties
    EXPECT_EQ(system.size(), 2);
    EXPECT_EQ(system.numberOfVariables(), 2);
    
    // Evaluate the system at a point
    ComplexVector<double> point = {1.0, 2.0}; // x=1, y=2
    ComplexVector<double> system_result = system.evaluate(point);
    
    // Verify results
    EXPECT_EQ(system_result.size(), 2);
    EXPECT_LT(std::abs(system_result[0] - (-3.0)), 1e-10); // First polynomial result
    EXPECT_LT(std::abs(system_result[1] - (1.0 + 2.0 - 3.0)), 1e-10); // Second polynomial result
}

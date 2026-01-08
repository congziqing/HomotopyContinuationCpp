#include "Polynomial.h"

#include <iostream>
#include <cassert>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing Basic Polynomial Functionality..." << std::endl;

    // Test 1: Create a polynomial and add terms
    Polynomial poly;
    
    // Add term: 2x^2y
    std::vector<int> exps1 = {2, 1}; // x^2 y^1
    poly.addTerm(2.0, exps1);
    
    // Add term: -3xy^2
    std::vector<int> exps2 = {1, 2}; // x^1 y^2
    poly.addTerm(-3.0, exps2);
    
    // Add term: 5
    std::vector<int> exps3 = {0, 0}; // constant term
    poly.addTerm(5.0, exps3);
    
    std::cout << "✓ Polynomial created with 3 terms" << std::endl;
    
    // Test 2: Check polynomial properties
    assert(poly.numberOfVariables() == 2);
    assert(poly.degree() == 3); // Maximum degree is 2+1=3
    std::cout << "✓ Polynomial properties are correct" << std::endl;
    
    // Test 3: Evaluate the polynomial at a point
    ComplexVector point = {1.0, 2.0}; // x=1, y=2
    Complex result = poly.evaluate(point);
    
    // Expected value: 2*(1)^2*(2) + (-3)*(1)*(2)^2 + 5 = 4 - 12 + 5 = -3
    Complex expected = -3.0;
    assert(std::abs(result - expected) < 1e-10);
    std::cout << "✓ Polynomial evaluation is correct: " << result << " (expected: " << expected << ")" << std::endl;
    
    // Test 4: Test gradient calculation
    ComplexVector grad = poly.gradient(point);
    
    // Expected gradient: [d/dx, d/dy]
    // d/dx = 4xy - 3y^2 = 4*1*2 - 3*4 = 8 - 12 = -4
    // d/dy = 2x^2 - 6xy = 2*1 - 6*1*2 = 2 - 12 = -10
    ComplexVector expected_grad = {-4.0, -10.0};
    assert(std::abs(grad[0] - expected_grad[0]) < 1e-10);
    assert(std::abs(grad[1] - expected_grad[1]) < 1e-10);
    std::cout << "✓ Polynomial gradient calculation is correct" << std::endl;
    
    // Test 5: Create a system of polynomials
    System system;
    system.addPolynomial(poly);
    
    // Add a second polynomial: x + y - 3
    Polynomial poly2;
    std::vector<int> exps4 = {1, 0}; // x^1
    poly2.addTerm(1.0, exps4);
    std::vector<int> exps5 = {0, 1}; // y^1
    poly2.addTerm(1.0, exps5);
    std::vector<int> exps6 = {0, 0}; // constant term
    poly2.addTerm(-3.0, exps6);
    system.addPolynomial(poly2);
    
    assert(system.size() == 2);
    assert(system.numberOfVariables() == 2);
    std::cout << "✓ System created with 2 polynomials" << std::endl;
    
    // Test 6: Evaluate the system
    ComplexVector system_result = system.evaluate(point);
    assert(system_result.size() == 2);
    assert(std::abs(system_result[0] - expected) < 1e-10);
    assert(std::abs(system_result[1] - (1.0 + 2.0 - 3.0)) < 1e-10);
    std::cout << "✓ System evaluation is correct" << std::endl;
    
    std::cout << "\nAll basic polynomial tests passed!" << std::endl;
    return 0;
}

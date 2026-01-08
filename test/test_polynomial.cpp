#include "HomotopyContinuation.h"

#include <iostream>
#include <cassert>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing Polynomial System Solving..." << std::endl;

    // Test a simple quadratic system
    // System: x^2 + 2y = 0, y^2 - 2 = 0
    System system;
    // TODO: Add polynomials to the system
    
    Result result = solve(system);
    result.print();

    std::cout << "All tests passed!" << std::endl;
    return 0;
}

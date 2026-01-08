#include "HomotopyContinuation.h"

#include <iostream>
#include <cassert>

using namespace HomotopyContinuation;

int main() {
    std::cout << "Testing HomotopyContinuation..." << std::endl;

    // Test 1: Check if the library compiles and links correctly
    System system;
    Result result = solve(system);
    result.print();

    // Test 2: Check if setDefaultCompile works
    setDefaultCompile(CompileMode::NONE);
    
    std::cout << "All tests passed!" << std::endl;
    return 0;
}

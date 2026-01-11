#include "HomotopyContinuation.h"
#include <gtest/gtest.h>

using namespace HomotopyContinuation;

TEST(BasicTest, CanCreateSystem) {
    // Test if we can create a simple system
    System<double> system;
    Polynomial<double> p1;
    p1.addTerm(1.0, {2}); // x^2
    p1.addTerm(-1.0, {0}); // -1
    system.addPolynomial(p1);
    
    // Just verify the system can be created and polynomial added
    SUCCEED();
}

TEST(BasicTest, CanCreateSolver) {
    // Test if we can create a solver
    Solver<double> solver;
    // Just verify the solver can be created
    SUCCEED();
}

TEST(BasicTest, CanCreateSolverOptions) {
    // Test if we can get solver options
    SolverOptions options;
    // Just verify options can be created
    SUCCEED();
}

TEST(BasicTest, CanCreateHomotopy) {
    // Test if we can create a homotopy
    System<double> system;
    Polynomial<double> p1;
    p1.addTerm(1.0, {2}); // x^2
    p1.addTerm(-1.0, {0}); // -1
    system.addPolynomial(p1);
    
    System<double> initialSystem;
    Polynomial<double> initialPoly;
    initialPoly.addTerm(1.0, {2}); // x^2
    initialPoly.addTerm(-1.0, {0}); // -1
    initialSystem.addPolynomial(initialPoly);
    
    StraightLineHomotopy<double> homotopy(system, initialSystem);
    // Just verify homotopy can be created
    SUCCEED();
}

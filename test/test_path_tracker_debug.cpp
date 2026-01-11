#include "HomotopyContinuation.h"
#include "PathTracker.h"
#include <gtest/gtest.h>
#include <iostream>
#include <complex>

using namespace HomotopyContinuation;

TEST(PathTrackerDebugTest, CanDebugPathTracking) {
    std::cout << "Debugging Path Tracker..." << std::endl;

    // Create a very simple polynomial system G: x - 2 = 0
    // Solution is x = 2
    System<double> G;
    Polynomial<double> g1;
    g1.addTerm(1.0, {1}); // x
    g1.addTerm(-2.0, {0}); // -2
    G.addPolynomial(g1);
    
    // Create another simple polynomial system F: x - 1 = 0
    // Solution is x = 1
    System<double> F;
    Polynomial<double> f1;
    f1.addTerm(1.0, {1}); // x
    f1.addTerm(-1.0, {0}); // -1
    F.addPolynomial(f1);
    
    // Create a straight line homotopy H(x,t) = t*G(x) + (1-t)*F(x)
    StraightLineHomotopy<double> homotopy(G, F);
    
    // Create PathTracker options with more relaxed settings
    PathTrackerOptions options;
    options.max_steps = 1000;
    options.max_step_size = 0.5; // Increase max step size
    options.min_step_size = 1e-10; // Decrease min step size
    options.min_rel_step_size = 1e-10; // Decrease min relative step size
    
    // Create PathTracker and initialize with t=1.0 to t=0.0
    PathTracker<double> tracker(homotopy, options);
    ComplexVector<double> initialPoint = {2.0};
    
    // Debug: Initialize manually and check state
    tracker.init(initialPoint, 1.0, 0.0);
    
    // Get initial state
    auto& state = tracker.getState();
    std::cout << "Initial state: t=" << state.segment_stepper.getCurrentT() << ", x=[" << state.x[0] << "]" << std::endl;
    
    // Run a few steps manually to debug
    for (int i = 0; i < 10; i++) {
        tracker.step();
        
        // Check state after step
        double current_t = state.segment_stepper.getCurrentT();
        std::cout << "Step " << i+1 << ": t=" << current_t << ", x=[" << state.x[0] << "]" << std::endl;
        std::cout << "  newton_converged: " << (state.newton_converged ? "yes" : "no") << std::endl;
        std::cout << "  accuracy: " << state.accuracy << std::endl;
        std::cout << "  delta_s_prev: " << state.delta_s_prev << std::endl;
        std::cout << "  code: " << static_cast<int>(state.code) << std::endl;
        
        if (state.segment_stepper.isFinished()) {
            std::cout << "Finished!" << std::endl;
            break;
        }
    }
    
    // Just verify we didn't crash
    EXPECT_TRUE(true);
}
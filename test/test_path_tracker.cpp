#include "HomotopyContinuation.h"
#include "PathTracker.h"
#include <gtest/gtest.h>

using namespace HomotopyContinuation;

TEST(PathTrackerTest, CanTrackPathFromT1ToT0) {
    // Create a very simple polynomial system G: x - 2 = 0
    // Solution is x = 2
    System<double> G;
    
    // Create polynomial: x - 2 = 0
    Polynomial<double> g1;
    g1.addTerm(1.0, {1}); // x
    g1.addTerm(-2.0, {0}); // -2
    G.addPolynomial(g1);
    
    // Create another simple polynomial system F: x - 1 = 0
    // Solution is x = 1
    System<double> F;
    
    // Create polynomial: x - 1 = 0
    Polynomial<double> f1;
    f1.addTerm(1.0, {1}); // x
    f1.addTerm(-1.0, {0}); // -1
    F.addPolynomial(f1);
    
    // Create a straight line homotopy H(x,t) = t*G(x) + (1-t)*F(x)
    // According to StraightLineHomotopy implementation:
    // - When t=1, H(x,t)=G(x) (initial system with solution x=2)
    // - When t=0, H(x,t)=F(x) (target system with solution x=1)
    StraightLineHomotopy<double> homotopy(G, F);
    
    // Create PathTracker options
    PathTrackerOptions options;
    
    // Create PathTracker and track from t=1.0 (initial system) to t=0.0 (target system)
    PathTracker<double> tracker(homotopy, options);
    
    // Test path tracking from t=1 to t=0, starting from x=2 which is a solution to G
    ComplexVector<double> initialPoint = {2.0};
    PathTrackerResult<Complex<double>> result = tracker.track(initialPoint);
    
    // Verify the path tracking completed successfully
    EXPECT_TRUE(isSuccess(result.return_code)) << "Path tracking did not complete successfully!";
    
    // Verify we reached t=0.0
    EXPECT_EQ(result.t, 0.0) << "Path tracking did not reach t=0.0!";
    
    // Verify the solution is close to x=1.0 (within reasonable tolerance)
    double solution_real = result.solution[0].real();
    EXPECT_NEAR(solution_real, 1.0, 1e-3) << "Solution is not close to x=1.0!";
}

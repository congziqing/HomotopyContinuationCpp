#include <iostream>
#include "Polynomial.h"
#include "Homotopy.h"
#include "PathTracker.h"
#include "Predictor.h"
#include "LinearAlgebra.h"

using namespace HomotopyContinuation;

int main() {
    // ===============================
    // Detailed Example: Inner Workings of the Predictor-Corrector Method
    // ===============================
    
    std::cout << "=== Detailed Example: Predictor-Corrector Method ===\n" << std::endl;
    
    // 1. Create a simple polynomial system and homotopy
    // Target system F(x) = x^2 - 1
    // Initial system G(x) = x - 1
    // Homotopy H(x,t) = (1-t)*G(x) + t*F(x)
    
    System<double> F;
    Polynomial<double> f;
    f.addTerm(1.0, {2});  // x^2
    f.addTerm(-1.0, {0}); // -1
    F.addPolynomial(f);
    
    System<double> G;
    Polynomial<double> g;
    g.addTerm(1.0, {1});  // x
    g.addTerm(-1.0, {0}); // -1
    G.addPolynomial(g);
    
    StraightLineHomotopy<double> homotopy(G, F);
    
    // 2. Initialize variables
    ComplexVector x = {1.0};  // Initial solution at t=1
    double t = 1.0;
    double delta_t = -0.1;  // Step size
    
    // 3. Create predictor and path tracking state
    Predictor<double> predictor(homotopy);
    PathTrackerOptions options;
    PathTracker<double> tracker(homotopy, options);
    
    std::cout << "Initial state: " << std::endl;
    std::cout << "x = [" << x[0] << "], t = " << t << std::endl;
    std::cout << "Step size delta_t = " << delta_t << std::endl;
    
    // 4. Manually execute predictor-corrector steps
    for (int step = 1; step <= 10; ++step) {
        std::cout << "\n=== Step " << step << " ===" << std::endl;
        
        // 4.1 Calculate current Jacobian
        ComplexMatrix jacobian = homotopy.jacobian(x, t);
        
        // 4.2 Update predictor (based on current solution)
        predictor.update(homotopy, x, t, jacobian);
        
        // 4.3 Use predictor to estimate next point
        ComplexVector x_hat = ComplexVector(x.size());
        predictor.predict(x_hat, homotopy, x, t, delta_t);
        
        std::cout << "Predictor stage: " << std::endl;
        std::cout << "Predicted next point x̂ = [" << x_hat[0] << "]" << std::endl;
        
        // 4.4 Use Newton iteration (corrector) to refine the predicted point
        double next_t = t + delta_t;
        NewtonCache<double> newton_cache(F);
        NewtonResult<std::complex<double>> newton_result = newton<double>(homotopy, x_hat, next_t, newton_cache, 1e-10, 1e-10, 5);
        
        ComplexVector x_corrected = newton_result.getSolution();
        
        std::cout << "Corrector stage: " << std::endl;
        std::cout << "Corrected point x̄ = [" << x_corrected[0] << "]" << std::endl;
        std::cout << "Correction accuracy: " << newton_result.getAccuracy() << std::endl;
        
        // 4.5 Update current state
        x = x_corrected;
        t = next_t;
        
        // 4.6 Update step size (simple strategy: adjust based on correction accuracy)
        if (newton_result.getAccuracy() < 1e-8) {
            delta_t *= 1.2;  // Good accuracy, increase step size
            delta_t = std::max(delta_t, -0.2);  // Limit maximum step size
        } else {
            delta_t *= 0.8;  // Poor accuracy, decrease step size
            delta_t = std::min(delta_t, -0.05);  // Limit minimum step size
        }
        
        std::cout << "Updated state: " << std::endl;
        std::cout << "x = [" << x[0] << "], t = " << t << std::endl;
        std::cout << "New step size delta_t = " << delta_t << std::endl;
        
        // Check if we've reached the end
        if (t <= 0.0) {
            std::cout << "\nReached end at t=0!" << std::endl;
            break;
        }
    }
    
    // 5. Verify the final solution
    std::cout << "\n=== Final Result ===" << std::endl;
    std::cout << "Final solution x = [" << x[0] << "] at t = " << t << std::endl;
    
    ComplexVector f_eval = F.evaluate(x);
    std::cout << "Verification F(x) = [" << f_eval[0] << "]" << std::endl;
    
    if (LinearAlgebra::norm(f_eval) < 1e-6) {
        std::cout << "✓ Solution satisfies the target system!" << std::endl;
    } else {
        std::cout << "✗ Solution does not satisfy the target system!" << std::endl;
    }
    
    std::cout << "\n=== Detailed Predictor-Corrector Example Complete ===\n" << std::endl;
    
    return 0;
}

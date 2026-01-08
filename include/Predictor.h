#pragma once

#include "Homotopy.h"
#include "Newton.h"
#include "LinearAlgebra.h"

namespace HomotopyContinuation {

// PredictionMethod enum for prediction methods
enum class PredictionMethod {
    Pade21,
    Hermite
};

// Forward declaration for TaylorVector
template <typename T>
class TaylorVector;

// Predictor class for predicting the next point on a path
template <typename T>
class Predictor {
public:
    Predictor(const Homotopy<T>& homotopy) {
        size_t n = homotopy.numberOfVariables();
        size_t m = homotopy.numberOfEquations();
        
        // Initialize vectors
        x0 = ComplexVector<T>(n);
        x1 = ComplexVector<T>(n);
        x2 = ComplexVector<T>(n);
        x3 = ComplexVector<T>(n);
        
        xtemp = ComplexVector<T>(n);
        u = ComplexVector<T>(m);
        u1 = ComplexVector<T>(m);
        u2 = ComplexVector<T>(m);
        
        prev_x0 = ComplexVector<T>(n);
        prev_x1 = ComplexVector<T>(n);
        
        y0 = ComplexVector<T>(n);
        y1 = ComplexVector<T>(n);
        prev_y0 = ComplexVector<T>(n);
        prev_y1 = ComplexVector<T>(n);
        
        init();
    }
    
    // Update the predictor with new solution (x,t)
    void update(const Homotopy<T>& homotopy, const ComplexVector<T>& x, double t_val, 
               const ComplexMatrix<T>& jacobian, const ComplexVector<T>& x_hat = ComplexVector<T>()) {
        // Save previous state
        prev_t = t;
        prev_x0 = x0;
        prev_x1 = x1;
        prev_s = s;
        
        t = t_val;
        
        // Use accuracy of previous prediction for local error estimate
        if (x_hat.size() > 0) {
            double delta_s = std::abs(t - prev_t);
            // Compute difference vector
            ComplexVector<T> diff = ComplexVector<T>(x.size());
            for (size_t i = 0; i < x.size(); ++i) {
                diff[i] = x_hat[i] - x[i];
            }
            local_error = LinearAlgebra<T>::norm(diff) / std::pow(delta_s, order);
        } else {
            local_error = std::numeric_limits<double>::quiet_NaN();
        }
        
        // Store current x
        x0 = x;
        
        // Compute ẋ using finite differences
        ComplexVector<T> rhs = ComplexVector<T>(homotopy.numberOfEquations());
        
        // Simple finite difference for first derivative of the homotopy with respect to t
        double h = 1e-8;
        ComplexVector<T> f_plus_h = homotopy.evaluate(x, t + h);
        ComplexVector<T> f_minus_h = homotopy.evaluate(x, t - h);
        
        // First derivative using central difference: dh/dt = (h(x, t+h) - h(x, t-h))/(2h)
        for (size_t i = 0; i < f_plus_h.size(); ++i) {
            rhs[i] = (f_plus_h[i] - f_minus_h[i]) / (static_cast<T>(2.0) * static_cast<T>(h));
        }
        
        // Negate rhs: J * x1 = -dh/dt
        for (size_t i = 0; i < rhs.size(); ++i) {
            rhs[i] = -rhs[i];
        }
        
        // Solve J * x1 = -rhs using Gaussian elimination
        try {
            x1 = LinearAlgebra<T>::solveGauss(jacobian, rhs);
        } catch (const std::exception& e) {
            // If solving fails, use a fallback
            x1 = ComplexVector<T>(x.size(), 0.0);
        }
        
        // Compute tx_norm
        double norm_x0 = LinearAlgebra<T>::norm(x0);
        tx_norm[0] = norm_x0;
        
        double norm_x1 = LinearAlgebra<T>::norm(x1);
        tx_norm[1] = norm_x1;
        
        // Check if we're in endgame mode
        if (winding_number > 1) {
            s = tToSPlane(t, winding_number);
            
            double mu = 0.0;
            if (winding_number == 2) {
                mu = 2.0 * s;
            } else {
                mu = winding_number * std::pow(s, winding_number - 1);
            }
            
            y0 = x0;
            // Element-wise scalar multiplication
            y1.resize(x1.size());
            for (size_t i = 0; i < x1.size(); ++i) {
                y1[i] = static_cast<T>(mu) * x1[i];
            }
            
            method = PredictionMethod::Hermite;
            order = 4;
            trust_region = tx_norm[0] / std::max(tx_norm[1], 1e-12);
            
            if (std::isnan(local_error)) {
                local_error = std::pow(tx_norm[2] / std::max(tx_norm[1], 1e-12), 3);
            }
            
            return;
        }
        
        // Compute x''
        // Compute second derivative of the homotopy with respect to t
        ComplexVector<T> f = homotopy.evaluate(x, t);
        ComplexVector<T> f_plus_2h = homotopy.evaluate(x, t + 2.0 * h);
        ComplexVector<T> f_minus_2h = homotopy.evaluate(x, t - 2.0 * h);
        
        // Second derivative using central difference: d²h/dt² = (h(x, t+2h) - 2h(x, t) + h(x, t-2h))/(2h)²
        for (size_t i = 0; i < f_plus_h.size(); ++i) {
            rhs[i] = (f_plus_2h[i] - static_cast<T>(2.0) * f[i] + f_minus_2h[i]) / (static_cast<T>(4.0) * static_cast<T>(h) * static_cast<T>(h));
        }
        
        // Compute second derivative terms
        ComplexVector<T> Jx1 = LinearAlgebra<T>::multiply(jacobian, x1);
        ComplexVector<T> Jx1_x1 = ComplexVector<T>(x.size(), 0.0); // Placeholder for Jacobian derivative
        
        // Negate rhs and add Jacobian derivative term: J * x2 = -d²h/dt² - dJ/dx(x1, x1)
        for (size_t i = 0; i < rhs.size(); ++i) {
            rhs[i] = -rhs[i] - Jx1_x1[i];
        }
        
        // Solve J * x2 = rhs using Gaussian elimination
        try {
            x2 = LinearAlgebra<T>::solveGauss(jacobian, rhs);
        } catch (const std::exception& e) {
            // If solving fails, use a fallback
            x2 = ComplexVector<T>(x.size(), 0.0);
        }
        
        // Compute norm of x2
        double norm_x2 = LinearAlgebra<T>::norm(x2);
        tx_norm[2] = norm_x2;
        
        // Compute x'''
        // Compute third derivative of the homotopy with respect to t
        double h3 = 1e-6;
        ComplexVector<T> f_plus_h3 = homotopy.evaluate(x, t + h3);
        ComplexVector<T> f_minus_h3 = homotopy.evaluate(x, t - h3);
        ComplexVector<T> f_plus_2h3 = homotopy.evaluate(x, t + 2.0 * h3);
        ComplexVector<T> f_minus_2h3 = homotopy.evaluate(x, t - 2.0 * h3);
        
        // Third derivative using central difference formula
        for (size_t i = 0; i < f_plus_2h3.size(); ++i) {
            rhs[i] = (-f_plus_2h3[i] + static_cast<T>(8.0) * f_plus_h3[i] - static_cast<T>(8.0) * f_minus_h3[i] + f_minus_2h3[i]) / (static_cast<T>(12.0) * static_cast<T>(h3) * static_cast<T>(h3) * static_cast<T>(h3));
        }
        
        // Negate rhs: J * x3 = -d³h/dt³ - higher order terms
        for (size_t i = 0; i < rhs.size(); ++i) {
            rhs[i] = -rhs[i];
        }
        
        // Solve J * x3 = rhs using Gaussian elimination
        try {
            x3 = LinearAlgebra<T>::solveGauss(jacobian, rhs);
        } catch (const std::exception& e) {
            // If solving fails, use a fallback
            x3 = ComplexVector<T>(x.size(), 0.0);
        }
        
        // Compute norm of x3
        double norm_x3 = LinearAlgebra<T>::norm(x3);
        tx_norm[3] = norm_x3;
        
        // Compute trust region for Padé approximant
        double tau = std::numeric_limits<double>::infinity();
        double tol = 1e-14;
        
        for (size_t i = 0; i < x.size(); ++i) {
            double c = std::abs(x0[i]);
            double c1 = std::abs(x1[i]);
            double c2 = std::abs(x2[i]);
            double c3 = std::abs(x3[i]);
            
            double lambda = std::max(1e-6, c1);
            c1 /= lambda;
            c2 /= lambda * lambda;
            c3 /= lambda * lambda * lambda;
            
            double tau_i = std::numeric_limits<double>::infinity();
            if (!(c1 <= tol && c2 <= tol && c3 <= tol) && c2 > tol) {
                tau_i = c2 / c3;
            }
            
            if (tau_i < tau) {
                tau = tau_i;
            }
        }
        
        if (!std::isfinite(tau)) {
            tau = std::max(tx_norm[1], 1e-12) / std::max(tx_norm[2], 1e-12);
        }
        if (!std::isfinite(tau)) {
            tau = 1e-6;
        }
        
        method = PredictionMethod::Pade21;
        order = 4;
        trust_region = tau;
        
        if (std::isnan(local_error)) {
            local_error = std::pow(1.0 / tau, 4);
        }
    }
    
    // Predict the next point x̂ given current x, t and Δt
    void predict(ComplexVector<T>& x_hat, const Homotopy<T>& homotopy, 
                const ComplexVector<T>& x, double t, double delta_t) {
        if (method == PredictionMethod::Pade21) {
            predictPade21(x_hat, x, t, delta_t);
        } else {
            predictHermite(x_hat, x, t, delta_t);
        }
    }
    
    // Initialize the predictor
    void init() {
        cond_H_ẋ = 1.0;
        winding_number = 1;
        
        t = prev_t = std::numeric_limits<double>::quiet_NaN();
        s = prev_s = std::numeric_limits<double>::quiet_NaN();
        trust_region = local_error = std::numeric_limits<double>::infinity();
        use_hermite = true;
        method = PredictionMethod::Pade21;
        order = 4;
    }
    
    // Set winding number for endgame
    void setWindingNumber(int m) {
        winding_number = m;
    }
    
    // Getters
    int getOrder() const { return order; }
    double getLocalError() const { return local_error; }
    double getTrustRegion() const { return trust_region; }
    PredictionMethod getMethod() const { return method; }
    
private:
    // Internal prediction methods
    void predictPade21(ComplexVector<T>& x_hat, const ComplexVector<T>& x, double t, double delta_t) {
        double lambda = trust_region;
        double lambda_sq = lambda * lambda;
        double lambda_cub = lambda_sq * lambda;
        double tol = 1e-12;
        
        x_hat = ComplexVector<T>(x.size());
        
        for (size_t i = 0; i < x.size(); ++i) {
            double c = std::abs(x0[i]);
            double c1 = std::abs(x1[i]);
            double c2 = std::abs(x2[i]);
            double c3 = std::abs(x3[i]);
            
            double threshold = tol * std::sqrt(c * c + (c1 * lambda) * (c1 * lambda) + 
                                             (c2 * lambda_sq) * (c2 * lambda_sq) + 
                                             (c3 * lambda_cub) * (c3 * lambda_cub));
            
            if (c3 * lambda_cub <= threshold || c2 * lambda_sq <= threshold) {
                // Use Taylor series
                x_hat[i] = x[i] + static_cast<T>(delta_t) * (x1[i] + static_cast<T>(delta_t) * x2[i]);
            } else {
                // Use Padé approximant
                Complex<T> delta_i = static_cast<T>(1.0) - static_cast<T>(delta_t) * x3[i] / x2[i];
                x_hat[i] = x[i] + static_cast<T>(delta_t) * (x1[i] + static_cast<T>(delta_t) * x2[i] / delta_i);
            }
        }
    }
    
    void predictHermite(ComplexVector<T>& x_hat, const ComplexVector<T>& x, double t, double delta_t) {
        double prev_s = tToSPlane(prev_t, winding_number);
        double s_val = tToSPlane(t, winding_number);
        double s_prime = tToSPlane(t + delta_t, winding_number);
        
        ComplexVector<T> prev_ty1_0 = ComplexVector<T>(x.size());
        ComplexVector<T> prev_ty1_1 = ComplexVector<T>(x.size());
        ComplexVector<T> ty1_0 = ComplexVector<T>(x.size());
        ComplexVector<T> ty1_1 = ComplexVector<T>(x.size());
        
        // Transform derivatives for Hermite interpolation
        double prev_sm, sm;
        if (winding_number == 2) {
            prev_sm = 2.0 * prev_s;
            sm = 2.0 * s_val;
        } else {
            prev_sm = winding_number * std::pow(prev_s, winding_number - 1);
            sm = winding_number * std::pow(s_val, winding_number - 1);
        }
        
        prev_ty1_0 = prev_x0;
        prev_ty1_1.resize(prev_x1.size());
        for (size_t i = 0; i < prev_x1.size(); ++i) {
            prev_ty1_1[i] = static_cast<T>(prev_sm) * prev_x1[i];
        }
        ty1_0 = x0;
        ty1_1.resize(x1.size());
        for (size_t i = 0; i < x1.size(); ++i) {
            ty1_1[i] = static_cast<T>(sm) * x1[i];
        }
        
        cubicHermite(x_hat, prev_ty1_0, prev_ty1_1, prev_s, ty1_0, ty1_1, s_val, s_prime);
    }
    
    // Helper functions
    double tToSPlane(double t_val, int m) const {
        double r = std::abs(t_val);
        if (t_val > 0) {
            return std::pow(r, 1.0 / m);
        } else {
            double theta = std::arg(std::complex<T>(t_val, 0.0));
            return std::pow(r, 1.0 / m) * std::cos(theta / m);
        }
    }
    
    void cubicHermite(ComplexVector<T>& x_hat, const ComplexVector<T>& prev_tx1_0, const ComplexVector<T>& prev_tx1_1,
                     double prev_t, const ComplexVector<T>& tx1_0, const ComplexVector<T>& tx1_1,
                     double t, double t_prime) {
        double s = (t_prime - prev_t) / (t - prev_t);
        double h00 = (1.0 + 2.0 * s) * std::pow(1.0 - s, 2.0);
        double h10 = (t_prime - prev_t) * std::pow(1.0 - s, 2.0);
        double h01 = std::pow(s, 2.0) * (3.0 - 2.0 * s);
        double h11 = (t_prime - prev_t) * s * (s - 1.0);
        
        // Initialize x_hat with the correct size
        x_hat.resize(prev_tx1_0.size(), static_cast<T>(0.0));
        
        // Perform element-wise multiplication and addition
        for (size_t i = 0; i < x_hat.size(); ++i) {
            x_hat[i] = static_cast<T>(h00) * prev_tx1_0[i] + static_cast<T>(h10) * prev_tx1_1[i] + static_cast<T>(h01) * tx1_0[i] + static_cast<T>(h11) * tx1_1[i];
        }
    }
    
    // Prediction method
    PredictionMethod method = PredictionMethod::Pade21;
    int order = 4;
    bool use_hermite = true;
    double trust_region = std::numeric_limits<double>::infinity();
    double local_error = std::numeric_limits<double>::infinity();
    double cond_H_ẋ = std::numeric_limits<double>::infinity();
    
    // Taylor vectors for derivatives
    ComplexVector<T> x0;    // x(t)
    ComplexVector<T> x1;    // x'(t)
    ComplexVector<T> x2;    // x''(t)
    ComplexVector<T> x3;    // x'''(t)
    
    double t = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> tx_norm{0.0, 0.0, 0.0, 0.0};
    
    // Finite difference variables
    ComplexVector<T> xtemp;
    ComplexVector<T> u;
    ComplexVector<T> u1;
    ComplexVector<T> u2;
    
    // For interpolation
    ComplexVector<T> prev_x0;
    ComplexVector<T> prev_x1;
    double prev_t = std::numeric_limits<double>::quiet_NaN();
    
    // Endgame predictor
    int winding_number = 1;
    double s = std::numeric_limits<double>::quiet_NaN();
    double prev_s = std::numeric_limits<double>::quiet_NaN();
    ComplexVector<T> y0;
    ComplexVector<T> y1;
    ComplexVector<T> prev_y0;
    ComplexVector<T> prev_y1;
};

// TaylorVector class for storing Taylor expansion coefficients
template <typename T>
class TaylorVector {
public:
    TaylorVector(int order, int size)
        : order(order), size(size), 
          coefficients((order + 1) * size, 0.0) {
    }
    
    // Access coefficients
    T& operator()(int index, int derivative) {
        return coefficients[index * (order + 1) + derivative];
    }
    
    const T& operator()(int index, int derivative) const {
        return coefficients[index * (order + 1) + derivative];
    }
    
    // Get the vector for a specific derivative
    std::vector<T> getDerivativeVector(int derivative) const {
        std::vector<T> vec(size);
        for (int i = 0; i < size; ++i) {
            vec[i] = coefficients[i * (order + 1) + derivative];
        }
        return vec;
    }
    
    // Set the vector for a specific derivative
    void setDerivativeVector(int derivative, const std::vector<T>& vec) {
        for (int i = 0; i < size; ++i) {
            coefficients[i * (order + 1) + derivative] = vec[i];
        }
    }
    
    // Get order and size
    int getOrder() const { return order; }
    int getSize() const { return size; }
    
private:
    int order;  // Highest derivative order stored
    int size;   // Size of the vector
    std::vector<T> coefficients;  // coefficients[index * (order+1) + derivative]
};

} // namespace HomotopyContinuation

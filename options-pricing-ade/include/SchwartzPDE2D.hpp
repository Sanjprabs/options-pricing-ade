#ifndef SchwartzPDE2D_HPP
#define SchwartzPDE2D_HPP

#include "detfunction.hpp"
#include <cmath>

struct SchwartzParams {
    double kappa;     // Mean reversion 
    double alphaHat;  // convenience yield
    double sigma1;    // Spot volatility
    double sigma2;    // Convenience yield volatility
    double rho;       // Correlation
    double r;        // Risk-free rate
};
inline double N(double x) {
    return 0.5 * std::erfc(-x * std::sqrt(0.5));
}

class SchwartzPDE2D {
public:
    SchwartzParams p;

    SchwartzPDE2D(const SchwartzParams& params) : p(params) {}

    // x = ln(S), y = delta
    // Drift of x = r - y - 0.5*sigma1^2
    double driftX(double x, double y) const {
        return p.r - y - 0.5 * p.sigma1 * p.sigma1;
    }

    // Drift of y = kappa * (alphaHat - y)
    double driftY(double x, double y) const {
        return p.kappa * (p.alphaHat - y);
    }

    // Diffusion of x = 0.5 * sigma1^2
    double diffX() const {
        return 0.5 * p.sigma1 * p.sigma1;
    }

    // Diffusion of y= 0.5 * sigma2^2
    double diffY() const {
        return 0.5 * p.sigma2 * p.sigma2;
    }

    // Cross diffusion = rho * sigma1 * sigma2
    double diffCross() const {
        return p.rho * p.sigma1 * p.sigma2;
    }

    // European closed-form solution
    double GetExactEuropeanPrice(double S, double delta, double T, double K) const {
        double k = p.kappa;
        double a = p.alphaHat;
        double s1 = p.sigma1;
        double s2 = p.sigma2;
        double rho = p.rho;
        double r = p.r;

        // Calculate futures price using closed-form from Chapter 2 F(S, delta, T)
        double exp_kT = std::exp(-k * T);

        // Broken A(t) into 3 components for ease
        double AT_term1 = (r - a + 0.5 * (s2 * s2) / (k * k) - (rho * s1 * s2) / k) * T;
        double AT_term2 = (s2 * s2 / (4.0 * std::pow(k, 3))) * (1.0 - std::exp(-2.0 * k * T));
        double AT_term3 = (a * k + rho * s1 * s2 - (s2 * s2) / k) * ((1.0 - exp_kT) / (k * k));
        double AT = AT_term1 + AT_term2 + AT_term3;

        double F = S * std::exp(-delta * (1.0 - exp_kT) / k + AT);

        // Calculate total variance in similar manner
        double v1 = s1 * s1 * T;
        double v2 = (s2 * s2 / (k * k)) * (T - (2.0 / k) * (1.0 - exp_kT) + (1.0 / (2.0 * k)) * (1.0 - std::exp(-2.0 * k * T)));
        double v3 = (2.0 * rho * s1 * s2 / k) * (T - (1.0 / k) * (1.0 - exp_kT));

        double sigma2T = v1 + v2 - v3;
        double sigmaT = std::sqrt(sigma2T);

        // Use Black 76 formula for price
        double d1 = (std::log(F / K) + 0.5 * sigma2T) / sigmaT;
        double d2 = d1 - sigmaT;
        double price = std::exp(-r * T) * (K * N(-d2) - F * N(-d1));

        return price;
    }
};

#endif
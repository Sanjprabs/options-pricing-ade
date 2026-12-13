#ifndef Payoff2D_HPP
#define Payoff2D_HPP

#include <algorithm>
#include <cmath>

// Realistically only doing puts since American
enum class OptionType { Call, Put };

class Payoff2D {
private:
    double K;
    OptionType type;

public:
    Payoff2D(double strike, OptionType optType) : K(strike), type(optType) {}

    double operator()(double S, double delta) const {
        if (type == OptionType::Call) return std::max(S - K, 0.0);
        return std::max(K - S, 0.0);
    }

    // Dirichlet boundary value under Fichera thoery
    double getDirichlet(double S, double delta, double tau, double r) const {
        if (type == OptionType::Put) {
            // Put is worth discounted strike
            return K * std::exp(-r * tau);
        }
        // Call is worth 0
        return 0.0;
    }
};
#endif
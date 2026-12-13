#ifndef LSMC_HPP
#define LSMC_HPP

#include <vector>
#include "SchwartzPDE2D.hpp"
#include "Payoff2D.hpp"

struct SchwartzPath {
    std::vector<double> S;
    std::vector<double> delta;
};

// Struct to output both values

struct LSMCResult {
    double price;
    double standardError;
};

class LSMC {

private:

    std::vector<SchwartzPath> GeneratePaths(
        const SchwartzParams& p,
        double S0,
        double delta0,
        double T,
        int paths,
        int steps);


    std::vector<double> Basis(
        double S,
        double delta,
        double K);


    std::vector<double> SolveLinearSystem(
        std::vector<std::vector<double>> A,
        std::vector<double> b);


    std::vector<double> Regression(const std::vector<std::vector<double>>& X,
        const std::vector<double>& Y);

public:
    LSMCResult Calculate(const SchwartzParams& p,
        const Payoff2D& payoff,
        double T,
        double S0,
        double delta0,
        double K,
        int paths,
        int steps);

    // Adding an European Monte Carlo for additional benchmarking before American exercise
 //   double LSMC::EuropeanMC(
    double EuropeanMC(
        const SchwartzParams& p,
        const Payoff2D& payoff,
        double T,
        double S0,
        double delta0,
        int paths,
        int steps);
};
#endif
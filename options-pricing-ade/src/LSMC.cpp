#include "LSMC.hpp"

#include <vector>
#include <random>
#include <cmath>
#include <algorithm>
#include <iostream>


// Generate correlated Schwartz two-factor paths
// dS/S = (r - delta)dt + sigma1 dW1
// d(delta) = kappa(alpha - delta)dt + sigma2 dW2
// Corr(dW1,dW2) = rho

std::vector<SchwartzPath> LSMC::GeneratePaths(
    const SchwartzParams& p,
    double S0,
    double delta0,
    double T,
    int paths,
    int steps) {

    double dt = T / steps;

    std::vector<SchwartzPath> simulations(paths);

    std::mt19937 gen(31);
    std::normal_distribution<double> normal(0.0, 1.0);

    for (int i = 0; i < paths; i++) {

        simulations[i].S.resize(steps + 1);
        simulations[i].delta.resize(steps + 1);

        simulations[i].S[0] = S0;
        simulations[i].delta[0] = delta0;

        for (int t = 0; t < steps; t++) {

            double z1 = normal(gen);

            double z2 =
                p.rho * z1
                +
                std::sqrt(1.0 - p.rho * p.rho) * normal(gen);


            simulations[i].S[t + 1] = simulations[i].S[t] * std::exp((p.r - simulations[i].delta[t]
                - 0.5 * p.sigma1 * p.sigma1) * dt + p.sigma1 * std::sqrt(dt) * z1);

            simulations[i].delta[t + 1] = simulations[i].delta[t] + p.kappa * (p.alphaHat - simulations[i].delta[t]) * dt
                + p.sigma2 * std::sqrt(dt) * z2;
        }
    }

    return simulations;
}


// Quadratic regression basis
// 1
// S
// delta
// S^2
// delta^2
// S*delta

std::vector<double> LSMC::Basis(double S, double delta, double K) {

    std::vector<double> basis(6);

    // Normalize relative to K so weightage in x*delta isn't as large towards S
    double x = (S - K) / K;

    basis[0] = 1.0;
    basis[1] = x;
    basis[2] = delta;
    basis[3] = x * x;
    basis[4] = delta * delta;
    basis[5] = x * delta;

    return basis;
}
// Solve Ax=b

std::vector<double> LSMC::SolveLinearSystem(
    std::vector<std::vector<double>> A,
    std::vector<double> b) {

    int n = b.size();

    for (int i = 0; i < n; i++) {
        int pivot = i;
        for (int j = i + 1; j < n; j++) {
            if (std::abs(A[j][i]) > std::abs(A[pivot][i])) {
                pivot = j;
            }
        }

        std::swap(A[i], A[pivot]);
        std::swap(b[i], b[pivot]);
        double diag = A[i][i];
        if (std::abs(diag) < 1e-12) {
            return std::vector<double>(n, 0.0);
        }

        for (int j = i; j < n; j++) {
            A[i][j] /= diag;
        }
        b[i] /= diag;

        for (int k = 0; k < n; k++) {
            if (k == i) {
                continue;
            }
            double factor = A[k][i];

            for (int j = i; j < n; j++) {
                A[k][j] -= factor * A[i][j];
            }

            b[k] -= factor * b[i];
        }
    }
    return b;
}

// Least squares regression beta = (X'X)^(-1)X'Y

std::vector<double> LSMC::Regression(
    const std::vector<std::vector<double>>& X,
    const std::vector<double>& Y) {

    int rows = X.size();
    int cols = X[0].size();
    std::vector<std::vector<double>> XtX(
        cols,
        std::vector<double>(cols, 0.0)
    );

    std::vector<double> XtY(cols, 0.0);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            XtY[j] += X[i][j] * Y[i];

            for (int k = 0; k < cols; k++) {
                XtX[j][k] += X[i][j] * X[i][k];
            }
        }
    }
    return SolveLinearSystem(XtX, XtY);
}


LSMCResult LSMC::Calculate(const SchwartzParams& p,
    const Payoff2D& payoff,
    double T,
    double S0,
    double delta0,
    double K,
    int paths,
    int steps) {

    double dt = T / steps;
    double discount = std::exp(-p.r * dt);

    std::vector<SchwartzPath> simulations =
        GeneratePaths(p, S0, delta0, T, paths, steps);

    // cashflows[i] will always store the value of the option for path i at time t
    std::vector<double> cashflows(paths);

    // Terminal payoff at time T
    for (int i = 0; i < paths; i++) {
        cashflows[i] = payoff(simulations[i].S[steps], simulations[i].delta[steps]);
    }

    // Backwawrd induction
    for (int t = steps - 1; t >= 1; t--) {
        std::vector<std::vector<double>> X;
        std::vector<double> Y;
        std::vector<int> itmIndices;

        // Identify paths that re ITM
        for (int i = 0; i < paths; i++) {
            double exercise = payoff(simulations[i].S[t], simulations[i].delta[t]);

            // LSMC only regresses on ITM paths
            if (exercise > 0.0) {
                itmIndices.push_back(i);
                X.push_back(Basis(simulations[i].S[t], simulations[i].delta[t], K));
                Y.push_back(cashflows[i] * discount);
            }
        }

        // Run regression and execute decision to exercise
        if (!X.empty()) {
            std::vector<double> beta = Regression(X, Y);

            for (size_t i = 0; i < itmIndices.size(); i++) {
                int pathIdx = itmIndices[i];
                double S = simulations[pathIdx].S[t];
                double d = simulations[pathIdx].delta[t];

                double exercise = payoff(S, d);
                double continuation = 0.0;
                for (int j = 0; j < (int)beta.size(); j++) {
                    continuation += beta[j] * X[i][j];
                }

                if (exercise > continuation) {
                    cashflows[pathIdx] = exercise; // Exercise
                }
                else {
                    cashflows[pathIdx] *= discount; // Don't exercise just discount future
                }
            }
        }
        // If a path wasn't ITM or we chose not to exercise, its value at time t  we discount its value at t+1 discounted by one step.
        std::vector<bool> wasProcessed(paths, false);
        for (int idx : itmIndices) wasProcessed[idx] = true;

        for (int i = 0; i < paths; i++) {
            if (!wasProcessed[i]) {
                cashflows[i] *= discount;
            }
        }
    }

    // Calculations at t=0
    double sumPayoffs = 0.0;
    double sumSqPayoffs = 0.0;

    for (int i = 0; i < paths; i++) {
        // One final discount from t=1 to t=0
        double finalPayoff = cashflows[i] * discount;
        sumPayoffs += finalPayoff;
        sumSqPayoffs += (finalPayoff * finalPayoff);
    }

    double price = sumPayoffs / paths;
    double variance = (sumSqPayoffs / paths) - (price * price);

    // Using unbiased sample variance for SE
    double sampleVariance = variance * (static_cast<double>(paths) / (paths - 1));
    double stError = std::sqrt(sampleVariance) / std::sqrt(paths);

    LSMCResult result;
    result.price = price;
    result.standardError = stError;
    return result;
}

double LSMC::EuropeanMC(
    const SchwartzParams& p,
    const Payoff2D& payoff,
    double T,
    double S0,
    double delta0,
    int paths,
    int steps)
{
    std::vector<SchwartzPath> simulations =
        GeneratePaths(p, S0, delta0, T, paths, steps);

    double sum = 0.0;
    double sumSquared = 0.0;

    for (int i = 0; i < paths; i++) {

        double payoffValue =
            payoff(
                simulations[i].S[steps],
                simulations[i].delta[steps]
            );

        double discounted =
            std::exp(-p.r * T) * payoffValue;

        sum += discounted;
        sumSquared += discounted * discounted;
    }

    double price = sum / paths;

    double variance =
        (sumSquared / paths) - price * price;

    double standardDeviation =
        std::sqrt(std::max(variance, 0.0));

    double standardError =
        standardDeviation / std::sqrt((double)paths);

    std::cout << "European MC Price: "
        << price << std::endl;

    std::cout << "European MC Standard Error: "
        << standardError << std::endl;

    return price;
}


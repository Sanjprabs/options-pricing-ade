#ifndef ADE2DSolver_HPP
#define ADE2DSolver_HPP

#include "NumericMatrix.hpp"
#include "SchwartzPDE2D.hpp"
#include "Payoff2D.hpp"
#include "Vector.hpp"

class ADE2DSolver {
private:
    SchwartzPDE2D* pde;
    Payoff2D* payoff;

    // Grid sizes
    double dt, dx, dy;
    int nx, ny;

public:
    ADE2DSolver(SchwartzPDE2D* pdePtr, Payoff2D* payoffPtr,
        double timeStep, double spaceStepX, double spaceStepY)
        : pde(pdePtr), payoff(payoffPtr), dt(timeStep), dx(spaceStepX), dy(spaceStepY) {
    }

    // Enforce the American exercise
    void applyAmericanConstraint(NumericMatrix<double, int>& V,
        const Vector<double, int>& xMesh,
        const Vector<double, int>& yMesh) {
        for (int i = V.MinRowIndex(); i <= V.MaxRowIndex(); ++i) {
            for (int j = V.MinColumnIndex(); j <= V.MaxColumnIndex(); ++j) {
                double S = std::exp(xMesh[i]);
                double delta = yMesh[j];
                V(i, j) = std::max(V(i, j), (*payoff)(S, delta));
            }
        }
    }

    // ADE Step
    void solveStep(NumericMatrix<double, int>& V,
        const Vector<double, int>& xMesh,
        const Vector<double, int>& yMesh,
        double tau);
};

#endif
#include "ADE2DSolver.hpp"
#include "SchwartzPDE2D.hpp"
#include "Payoff2D.hpp"
#include "CSVExcelDriver.hpp"
#include "ConvergenceTable.hpp"
#include "LSMC.hpp"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <chrono>
#include <vector>
#include <map>
#include <string>
#include <cstdio>
#include <cmath>
#include <algorithm>

// From Duffy 2004
#include "Vector.cpp"
#include "NumericMatrix.cpp"
#include "FullMatrix.cpp"
#include "FullArray.cpp"
#include "Array.cpp"
#include "range.cpp"

using namespace std;

// ---------------------------------------------------------------------------------------------
// SETTINGS
// ---------------------------------------------------------------------------------------------
#ifndef TIMING_REPS
#define TIMING_REPS 3          // PDE timings are the best of this many runs
#endif
static const bool RUN_PART1_PRICER_AND_GREEKS = true;   // your original single-run pricer + Greeks
static const bool RUN_EUROPEAN_ADE = false;  // original code had this commented out
static const bool RUN_TABLES = true;   // Tables 7.5 and 7.6 (DS vs Saul'yev vs LSMC)
static const int  REF_N = 400;                         // reference grid for ADE errors (N_X = N_Y)
static const int  REF_NT = 2400;

enum class ADEScheme { DoubleSweep, Saulyev };

// ---------------------------------------------------------------------------------------------
// ADE2DSolver::solveStep  (DOUBLE SWEEP) -- unchanged from your code
// ---------------------------------------------------------------------------------------------
void ADE2DSolver::solveStep(NumericMatrix<double, int>& V,
    const Vector<double, int>& xMesh,
    const Vector<double, int>& yMesh,
    double tau)
{
    // Boundaries to ensure no vector overflow (had to do lots of debugging for that)
    const int minI = V.MinRowIndex();
    const int maxI = V.MaxRowIndex();
    const int minJ = V.MinColumnIndex();
    const int maxJ = V.MaxColumnIndex();

    // Create work matrices
    NumericMatrix<double, int> U = V;
    NumericMatrix<double, int> W = V;

    double rx = (pde->diffX() * dt) / (dx * dx);
    double ry = (pde->diffY() * dt) / (dy * dy);
    double rxy = (pde->diffCross() * dt) / (4.0 * dx * dy);
    double r_rate = pde->p.r * dt;

    // Upward sweep (i: min+1 -> max-1)
    for (int i = minI + 1; i <= maxI - 1; ++i) {
        for (int j = minJ + 1; j <= maxJ - 1; ++j) {

            double mux = pde->driftX(xMesh[i], yMesh[j]) * (dt / (2.0 * dx));
            double muy = pde->driftY(xMesh[i], yMesh[j]) * (dt / (2.0 * dy));

            // Cross derivative with 4 points
            double cross = rxy * (V(i + 1, j + 1) - V(i - 1, j + 1) - V(i + 1, j - 1) + V(i - 1, j - 1));

            double val = (V(i, j) * (1.0 - rx - ry - r_rate) + V(i + 1, j) * (rx + mux)
                + U(i - 1, j) * (rx - mux) + V(i, j + 1) * (ry + muy)
                + U(i, j - 1) * (ry - muy) + cross);

            U(i, j) = val / (1.0 + rx + ry);
        }
    }

    // Downward sweep (i: max-1 -> min+1)
    for (int i = maxI - 1; i >= minI + 1; --i) {
        for (int j = maxJ - 1; j >= minJ + 1; --j) {

            double mux = pde->driftX(xMesh[i], yMesh[j]) * (dt / (2.0 * dx));
            double muy = pde->driftY(xMesh[i], yMesh[j]) * (dt / (2.0 * dy));

            double cross = rxy * (V(i + 1, j + 1) - V(i - 1, j + 1) - V(i + 1, j - 1) + V(i - 1, j - 1));

            double val = (V(i, j) * (1.0 - rx - ry - r_rate) + W(i + 1, j) * (rx + mux)
                + V(i - 1, j) * (rx - mux) + W(i, j + 1) * (ry + muy)
                + V(i, j - 1) * (ry - muy) + cross);

            W(i, j) = val / (1.0 + rx + ry);
        }
    }

    // Boundaries and averaging
    for (int i = minI; i <= maxI; ++i) {
        for (int j = minJ; j <= maxJ; ++j) {

            // Fichera boundary treatment
            if (i == minI || i == maxI || j == minJ || j == maxJ) {
                // S -> 0 Boundary
                if (i == minI) {
                    double fichera = pde->driftX(xMesh[minI], yMesh[j]);
                    if (fichera < 0) {
                        V(i, j) = payoff->getDirichlet(exp(xMesh[i]), yMesh[j], tau, pde->p.r);
                    }
                    else {
                        V(i, j) = V(i + 1, j);
                    }
                }
                // Far field Boundary
                else if (i == maxI) {
                    V(i, j) = 2.0 * V(i - 1, j) - V(i - 2, j);
                }
                // Yield boundaries
                else {
                    V(i, j) = V(i, (j == minJ) ? j + 1 : j - 1);
                }
            }
            else {
                // Interior nodes
                V(i, j) = 0.5 * (U(i, j) + W(i, j));
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// saulyevStep  (NEW) -- Saul'yev alternating scheme, written as a FREE FUNCTION so that
// ADE2DSolver.hpp does not need to be modified.  It receives the same ingredients that
// ADE2DSolver holds (pde, payoff, dt, dx, dy) as arguments.
//   * ONE array, updated in place.  Neighbours on the "already swept" side hold level n+1,
//     the others still hold level n, so the SAME stencil is used in both directions.
//   * upward = true  : loops i,j increasing (odd steps n = 1,3,5,...)
//     upward = false : loops i,j decreasing (even steps)
//   * Stencil, reaction treatment and boundary block are identical to ADE2DSolver::solveStep,
//     so the only difference between the two schemes is the sweep structure.
//   * The American constraint is still applied afterwards with solver.applyAmericanConstraint.
// ---------------------------------------------------------------------------------------------
static void saulyevStep(SchwartzPDE2D& pdeRef, Payoff2D& payoffRef,
    double dt, double dx, double dy,
    NumericMatrix<double, int>& V,
    const Vector<double, int>& xMesh,
    const Vector<double, int>& yMesh,
    double tau, bool upward)
{
    SchwartzPDE2D* pde = &pdeRef;        // keeps the body identical to solveStep
    Payoff2D* payoff = &payoffRef;

    const int minI = V.MinRowIndex();
    const int maxI = V.MaxRowIndex();
    const int minJ = V.MinColumnIndex();
    const int maxJ = V.MaxColumnIndex();

    // Level-n copy: used for the centre point and the explicit cross-derivative term
    NumericMatrix<double, int> Vold = V;

    double rx = (pde->diffX() * dt) / (dx * dx);
    double ry = (pde->diffY() * dt) / (dy * dy);
    double rxy = (pde->diffCross() * dt) / (4.0 * dx * dy);
    double r_rate = pde->p.r * dt;

    auto update = [&](int i, int j) {
        double mux = pde->driftX(xMesh[i], yMesh[j]) * (dt / (2.0 * dx));
        double muy = pde->driftY(xMesh[i], yMesh[j]) * (dt / (2.0 * dy));

        double cross = rxy * (Vold(i + 1, j + 1) - Vold(i - 1, j + 1) - Vold(i + 1, j - 1) + Vold(i - 1, j - 1));

        double val = (Vold(i, j) * (1.0 - rx - ry - r_rate) + V(i + 1, j) * (rx + mux)
            + V(i - 1, j) * (rx - mux) + V(i, j + 1) * (ry + muy)
            + V(i, j - 1) * (ry - muy) + cross);

        V(i, j) = val / (1.0 + rx + ry);
        };

    if (upward) {
        for (int i = minI + 1; i <= maxI - 1; ++i)
            for (int j = minJ + 1; j <= maxJ - 1; ++j)
                update(i, j);
    }
    else {
        for (int i = maxI - 1; i >= minI + 1; --i)
            for (int j = maxJ - 1; j >= minJ + 1; --j)
                update(i, j);
    }

    // Boundaries (same treatment as the double sweep; interior nodes are already updated in place)
    for (int i = minI; i <= maxI; ++i) {
        for (int j = minJ; j <= maxJ; ++j) {
            if (i == minI || i == maxI || j == minJ || j == maxJ) {
                if (i == minI) {
                    double fichera = pde->driftX(xMesh[minI], yMesh[j]);
                    if (fichera < 0) {
                        V(i, j) = payoff->getDirichlet(exp(xMesh[i]), yMesh[j], tau, pde->p.r);
                    }
                    else {
                        V(i, j) = V(i + 1, j);
                    }
                }
                else if (i == maxI) {
                    V(i, j) = 2.0 * V(i - 1, j) - V(i - 2, j);
                }
                else {
                    V(i, j) = V(i, (j == minJ) ? j + 1 : j - 1);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Helpers for the comparison tables
// ---------------------------------------------------------------------------------------------
struct RunOut { double price; double seconds; };

// Full American solve with the chosen scheme on an N x N mesh centred on (S0, delta0).
// Returns the price at the centre node (= S0, delta0).  Mesh construction mirrors your main().
static double runADE(const SchwartzParams& p, double K, double T, double S0, double delta0,
    int N, int NT, ADEScheme scheme)
{
    const int NX = N, NY = N;                       // square mesh
    double x0 = log(S0);
    Range<double> xRange(x0 - 1.2, x0 + 1.2);
    Range<double> yRange(delta0 - 0.4, delta0 + 0.4);
    Vector<double, int> xM = xRange.mesh(NX);
    Vector<double, int> yM = yRange.mesh(NY);
    double dx = xRange.spread() / NX;
    double dy = yRange.spread() / NY;
    double dt = T / NT;

    SchwartzPDE2D pde(p);
    Payoff2D payoff(K, OptionType::Put);
    ADE2DSolver solver(&pde, &payoff, dt, dx, dy);

    NumericMatrix<double, int> V(NX + 1, NY + 1, 1, 1);
    for (int r = 1; r <= NX + 1; ++r)
        for (int c = 1; c <= NY + 1; ++c)
            V(r, c) = payoff(exp(xM[r]), yM[c]);

    for (int n = 1; n <= NT; ++n) {
        if (scheme == ADEScheme::DoubleSweep)
            solver.solveStep(V, xM, yM, n * dt);
        else
            saulyevStep(pde, payoff, dt, dx, dy, V, xM, yM, n * dt, (n % 2 == 1));   // NT must be even
        solver.applyAmericanConstraint(V, xM, yM);
    }
    int mid = (NX / 2) + 1;
    return V(mid, mid);
}

// Best-of-reps wall-clock time (includes mesh construction and the American projection)
static RunOut timedADE(const SchwartzParams& p, double K, double T, double S0, double delta0,
    int N, int NT, ADEScheme scheme, int reps)
{
    double best = 1e300, price = 0.0;
    for (int r = 0; r < reps; ++r) {
        auto t0 = chrono::steady_clock::now();
        price = runADE(p, K, T, S0, delta0, N, NT, scheme);
        auto t1 = chrono::steady_clock::now();
        best = std::min<double>(best, chrono::duration<double>(t1 - t0).count());
    }
    return { price, best };
}

// "$a.b\times10^{e}$" with two significant digits
static string texSci(double v)
{
    if (v == 0.0) return "$0$";
    int e = (int)floor(log10(fabs(v)));
    double m = v / pow(10.0, e);
    if (fabs(m) >= 9.95) { m /= 10.0; ++e; }
    char buf[96];
    snprintf(buf, sizeof(buf), "$%.1f\\times10^{%d}$", m, e);
    return string(buf);
}
static string fix(double v, int d)
{
    char buf[64];
    snprintf(buf, sizeof(buf), "%.*f", d, v);
    return string(buf);
}
static void emit(const string& text, const string& filename)
{
    cout << text << endl;
    ofstream f(filename.c_str());
    f << text;
}

// ---------------------------------------------------------------------------------------------
int main() {
    double spotDelta = 0, yieldDelta = 0, dVdx = 0;

    // Schwartz 97 Parameters (constant point estimates; no seasonality)
    SchwartzParams p = { 1.49, 0.0161, 0.158, 0.115, 0.189, 0.05 };
    double K = 100.0, T = 0.5, S_target = 100.0, delta_target = 0.1;

    double bestAmericanADE = 0;
    double bestEuropeanADE = 0;
    bool europeanRun = false;

    // =========================================================================================
    // PART 1: original pricer (double sweep) + Greeks, constant parameters
    // =========================================================================================
    if (RUN_PART1_PRICER_AND_GREEKS) {
        std::vector<int> NX_ref = { 400 };
        std::vector<int> NT_ref = { 1200 };
        ConvergenceTable table("Schwartz American Put Convergence", NX_ref, NT_ref);

        cout << "\n--- RUNNING PRICER... ---" << endl;
        for (int i = 0; i < (int)NX_ref.size(); ++i) {
            for (int j = 0; j < (int)NT_ref.size(); ++j) {
                int NX = NX_ref[i];
                int NY = NX; // square mesh
                int NT = NT_ref[j];

                // Centering mesh based on input
                double x_target = log(S_target);
                Range<double> xRange(x_target - 1.2, x_target + 1.2);
                Range<double> yRange(delta_target - 0.4, delta_target + 0.4);

                Vector<double, int> xM = xRange.mesh(NX);
                Vector<double, int> yM = yRange.mesh(NY);
                double dx = xRange.spread() / NX;
                double dy = yRange.spread() / NY;
                double dt = T / NT;

                SchwartzPDE2D pde(p);
                Payoff2D payoff(K, OptionType::Put);
                ADE2DSolver solver(&pde, &payoff, dt, dx, dy);

                NumericMatrix<double, int> V_Am(NX + 1, NY + 1, 1, 1);   // American
                NumericMatrix<double, int> V_Eu(NX + 1, NY + 1, 1, 1);   // European
                for (int r = 1; r <= NX + 1; ++r) {
                    for (int c = 1; c <= NY + 1; ++c) {
                        double payoffVal = payoff(exp(xM[r]), yM[c]);
                        V_Am(r, c) = payoffVal;
                        V_Eu(r, c) = payoffVal;
                    }
                }

                // Solving (constant parameters: no seasonality)
                for (int n = 1; n <= NT; ++n) {
                    solver.solveStep(V_Am, xM, yM, n * dt);
                    solver.applyAmericanConstraint(V_Am, xM, yM);
                    if (RUN_EUROPEAN_ADE) solver.solveStep(V_Eu, xM, yM, n * dt);
                }

                // --- EXTRACTION AND GREEKS ---
                int midI = (NX / 2) + 1;
                int midJ = (NY / 2) + 1;

                // 1. Spot Delta (dV/dS) using chain rule on ln(S) grid: (1/S) * (dV/dx)
                dVdx = (V_Am(midI + 1, midJ) - V_Am(midI - 1, midJ)) / (2.0 * dx);
                spotDelta = dVdx / S_target;

                // 2. Yield Delta (dV/dDelta)
                yieldDelta = (V_Am(midI, midJ + 1) - V_Am(midI, midJ - 1)) / (2.0 * dy);

                table.SetCell(i, j, V_Am(midI, midJ));

                if (NX == 400 && NT == 1200) {
                    bestAmericanADE = V_Am(midI, midJ);
                    if (RUN_EUROPEAN_ADE) { bestEuropeanADE = V_Eu(midI, midJ); europeanRun = true; }
                }
                cout << "Level " << NX << "x" << NT << " completed." << endl;
            }
        }

        // Benchmarking
        cout << fixed << setprecision(6);
        cout << "\n--- FINAL BENCHMARK VALIDATION ---" << endl;
        cout << "\n==========================================" << endl;
        cout << "PART 1: EUROPEAN VALIDATION (Checking PDE Solver)" << endl;
        if (europeanRun) cout << "ADE European Price:     " << bestEuropeanADE << endl;
        else             cout << "ADE European Price:     (not run: set RUN_EUROPEAN_ADE = true)" << endl;

        SchwartzPDE2D pde(p);
        Payoff2D payoff(K, OptionType::Put);
        LSMC lsmc;

        double exactEuro = pde.GetExactEuropeanPrice(S_target, delta_target, T, K); // Outputs price and SE itself
        double mcEuro = lsmc.EuropeanMC(p, payoff, T, S_target, delta_target, 250000, 100);
        LSMCResult lsmcResult = lsmc.Calculate(p, payoff, T, S_target, delta_target, K, 250000, 50);
        (void)exactEuro; (void)mcEuro;

        cout << "Analytical Exact Price: " << exactEuro << endl;
        cout << "------------------------------------------" << endl;
        cout << "PART 2: AMERICAN VALIDATION" << endl;
        cout << "ADE American Price:     " << bestAmericanADE << endl;
        cout << "LSMC American Price:    " << lsmcResult.price << endl;
        cout << "LSMC American Standard Error:    " << lsmcResult.standardError << endl;
        cout << "==========================================" << endl;

        cout << "Spot Delta (dV/dS):             " << spotDelta << endl;
        cout << "Yield Delta (dV/d-delta):       " << yieldDelta << endl;
        cout << "------------------------------------------" << endl;
        cout << "Parameters used (constant): " << endl;
        cout << "AlphaHat: " << pde.p.alphaHat << " | Sigma1: " << pde.p.sigma1 << " | Sigma2: " << pde.p.sigma2 << endl;
        cout << "==========================================" << endl;
    }

    // =========================================================================================
    // PART 2: Tables 7.5 (DS vs Saul'yev outputs) and 7.6 (runtime: DS vs Saul'yev vs LSMC)
    //         Table runs use S0 = 90, delta0 = 0.1 (mesh centred on S0), K = 100, T = 0.5.
    // =========================================================================================
    if (RUN_TABLES) {
        const double S0 = 90.0, d0 = 0.1;
        cout << fixed << setprecision(6);
        cout << "\n\n######## TABLES 7.5 / 7.6  (S0 = " << S0 << ", delta0 = " << d0
            << ", timings = best of " << TIMING_REPS << ") ########" << endl;

        // ---- reference price (finest double-sweep grid), not timed ----
        cout << "Computing reference price (double sweep, N = " << REF_N << ", NT = " << REF_NT << ")..." << endl;
        const double Vref = runADE(p, K, T, S0, d0, REF_N, REF_NT, ADEScheme::DoubleSweep);
        cout << "V_ref = " << Vref << endl;

        // ---- run every (N_Y, N_T) combination once per scheme ----
        typedef std::pair<int, int> Cfg;
        std::vector<Cfg> cfgs = { {50,300}, {100,300}, {100,600}, {100,1200},
                                  {200,300}, {200,600}, {200,1200} };
        std::map<Cfg, RunOut> DS, SY;
        for (size_t k = 0; k < cfgs.size(); ++k) {
            int N = cfgs[k].first, NT = cfgs[k].second;
            cout << "  grid N = " << N << ", NT = " << NT << " ..." << endl;
            DS[cfgs[k]] = timedADE(p, K, T, S0, d0, N, NT, ADEScheme::DoubleSweep, TIMING_REPS);
            SY[cfgs[k]] = timedADE(p, K, T, S0, d0, N, NT, ADEScheme::Saulyev, TIMING_REPS);
        }

        // ---- Table 7.5 (outputs only) ----
        {
            std::vector<Cfg> rows = { {100,300}, {100,1200}, {200,300}, {200,1200} };
            ostringstream o;
            o << "\\begin{table}[h!]\n\\centering\n"
                << "\\caption{Double-sweep versus Saul'yev ADE, American put, $S_0=90$, $\\delta_0=0.1$.}\n"
                << "\\label{tab:compare}\n\\begin{tabular}{cc|ccc}\n\\hline\n"
                << "$N_Y$ & $N_T$ & Double sweep & Saul'yev & Difference (S $-$ DS) \\\\\n\\hline\n";
            for (size_t k = 0; k < rows.size(); ++k) {
                double a = DS[rows[k]].price, b = SY[rows[k]].price;
                o << rows[k].first << " & " << rows[k].second << " & " << fix(a, 6) << " & " << fix(b, 6)
                    << " & " << texSci(b - a) << " \\\\\n";
            }
            o << "\\hline\n\\end{tabular}\n\\end{table}\n";
            cout << "\n%%%%%%%%%% TABLE 7.5 (also written to table_7_5.tex) %%%%%%%%%%" << endl;
            emit(o.str(), "table_7_5.tex");

            // observed order in dt: p = log2[(V600-V300)/(V1200-V600)]
            for (int N : {100, 200}) {
                double a1 = DS[Cfg(N, 300)].price, a2 = DS[Cfg(N, 600)].price, a3 = DS[Cfg(N, 1200)].price;
                double b1 = SY[Cfg(N, 300)].price, b2 = SY[Cfg(N, 600)].price, b3 = SY[Cfg(N, 1200)].price;
                cout << "Observed order p (N_Y = " << N << "):  double sweep = "
                    << log((a2 - a1) / (a3 - a2)) / log(2.0)
                    << ",  Saul'yev = " << log((b2 - b1) / (b3 - b2)) / log(2.0) << endl;
            }
        }

        // ---- LSMC runs (timed once each) ----
        struct LsmcRow { int M; double price, se, seconds; };
        std::vector<LsmcRow> lrows;
        {
            Payoff2D payoff(K, OptionType::Put);
            LSMC lsmc;
            for (int M : {10000, 50000, 250000}) {
                auto t0 = chrono::steady_clock::now();
                LSMCResult r = lsmc.Calculate(p, payoff, T, S0, d0, K, M, 50);
                auto t1 = chrono::steady_clock::now();
                lrows.push_back({ M, r.price, r.standardError, chrono::duration<double>(t1 - t0).count() });
            }
        }

        // ---- Table 7.6 (runtime) ----
        {
            std::vector<Cfg> rows = { {50,300}, {100,600}, {200,600}, {200,1200} };
            ostringstream o;
            o << "\\begin{table}[h!]\n\\centering\n"
                << "\\caption{Runtime and accuracy of the double-sweep ADE, Saul'yev ADE and LSMC (American put, $S_0=90$, $\\delta_0=0.1$). "
                << "For ADE the error is $|V-V_{\\mathrm{ref}}|$; for LSMC the entry is the standard error. "
                << "Best of " << TIMING_REPS << " runs for ADE, single run for LSMC.}\n"
                << "\\label{tab:runtime}\n\\begin{tabular}{llccc}\n\\hline\n"
                << "Method & Configuration & Price & $|$Error$|$ / SE & Time (s) \\\\\n\\hline\n";
            for (size_t k = 0; k < rows.size(); ++k) {
                int N = rows[k].first, NT = rows[k].second;
                RunOut a = DS[rows[k]], b = SY[rows[k]];
                o << "Double sweep & $N_Y=" << N << ",\\ N_T=" << NT << "$ & " << fix(a.price, 6) << " & "
                    << texSci(fabs(a.price - Vref)) << " & " << fix(a.seconds, 3) << " \\\\\n";
                o << "Saul'yev & $N_Y=" << N << ",\\ N_T=" << NT << "$ & " << fix(b.price, 6) << " & "
                    << texSci(fabs(b.price - Vref)) << " & " << fix(b.seconds, 3) << " \\\\\n";
            }
            o << "\\hline\n";
            for (size_t k = 0; k < lrows.size(); ++k) {
                o << "LSMC & $M=" << lrows[k].M << "$ & " << fix(lrows[k].price, 6) << " & $\\pm" << fix(lrows[k].se, 4)
                    << "$ & " << fix(lrows[k].seconds, 3) << " \\\\\n";
            }
            o << "\\hline\n\\end{tabular}\n\\end{table}\n";
            cout << "\n%%%%%%%%%% TABLE 7.6 (also written to table_7_6.tex) %%%%%%%%%%" << endl;
            emit(o.str(), "table_7_6.tex");

            // ---- numbers quoted in the Section 7.6 discussion ----
            cout << "V_ref used for ADE errors: " << Vref << endl;
            cout << "Speed ratio (double sweep time / Saul'yev time):" << endl;
            for (size_t k = 0; k < cfgs.size(); ++k)
                cout << "   N_Y=" << cfgs[k].first << ", N_T=" << cfgs[k].second << " : "
                << DS[cfgs[k]].seconds / SY[cfgs[k]].seconds << endl;

            // Extrapolated LSMC cost to match the error of the cheapest listed ADE run
            const LsmcRow& ref = lrows.back();
            Cfg c0 = rows[0];
            double errTarget = std::max<double>(fabs(SY[c0].price - Vref), 1e-12);
            double Mneeded = ref.M * pow(ref.se / errTarget, 2.0);
            double tLsmc = ref.seconds * Mneeded / ref.M;
            cout << "LSMC extrapolation (SE ~ 1/sqrt(M), time ~ M): to reach SE = " << errTarget
                << " (Saul'yev, N_Y=" << c0.first << ", N_T=" << c0.second << ") needs M ~ " << Mneeded
                << " paths, ~ " << tLsmc << " s vs " << SY[c0].seconds << " s (Saul'yev) and "
                << DS[c0].seconds << " s (double sweep)." << endl;
        }
    }

    return 0;
}
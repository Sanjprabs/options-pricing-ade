# Pricing American Commodity Options with the ADE Method

C++ code for the paper by Sanjith Prabhu (advisor: Dr. Daniel J. Duffy).
American puts are priced under the Schwartz two-factor model (spot price and stochastic convenience yield).

## What the code does
- Double-sweep and Saul'yev Alternating Direction Explicit (ADE) finite difference schemes
- Fichera-based boundary treatment and projection for early exercise
- Benchmarks: closed-form European price, Monte Carlo and Longstaff-Schwartz (LSMC)
- Spot and convenience-yield deltas

## Results (S0 = 90, delta0 = 0.1, K = 100, T = 0.5)
| Method | Grid / paths | Price |
|---|---|---|
| Double-sweep ADE | N_Y = 200, N_T = 1200 | 11.891584 |
| Saul'yev ADE | N_Y = 200, N_T = 1200 | 11.891587 |
| LSMC | M = 250,000 | 11.888911 (SE 0.0144) |

Saul'yev ran about 1.8 times faster than the double sweep. Timings depend on the machine.
LSMC values can differ between compilers because `std::normal_distribution` is implementation-defined.

## Build
**Visual Studio 2022:** open `Pricer3.sln`, select Release x64, and run.

**CMake with MSVC:**

    cmake -B build
    cmake --build build --config Release

**g++:**

    g++ -std=c++17 -O2 -include cstddef -Iinclude -Ithird_party/datasim src/Pricer.cpp src/LSMC.cpp -o pricer

The program writes `table_7_5.tex` and `table_7_6.tex` to the folder it is run from.

## Layout
- `src/`, `include/`: solver and pricing code
- `third_party/datasim/`: matrix, vector and function classes
- `results/`: tables and convergence data
- `paper/`: the paper

## Third-party code
Files in `third_party/datasim/` are (C) Datasim (see the file headers) and belong to their owners, not the author of this project.

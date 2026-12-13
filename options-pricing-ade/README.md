# Pricing American Commodity Options with the ADE Method

C++ code for the paper by Sanjith Prabhu and Dr. Daniel J. Duffy.
American puts are priced under the Schwartz two-factor model (spot price and stochastic convenience yield).

## Overview
The American early-exercise feature has no closed-form price, so the code solves the two-factor pricing PDE on a finite difference grid. It checks the solver against the European closed-form solution, then compares American prices with Longstaff-Schwartz Monte Carlo (LSMC).

## Model
Under the risk-neutral measure, with spot price S and convenience yield δ:

$$dS = (r-\delta)S\,dt + \sigma_1 S\,dW_1$$

$$d\delta = \kappa(\hat\alpha-\delta)\,dt + \sigma_2\,dW_2, \qquad dW_1\,dW_2=\rho\,dt$$

With x = ln S and time to maturity τ, the continuation value satisfies

$$V_\tau = \tfrac12\sigma_1^2V_{xx} + \rho\sigma_1\sigma_2V_{x\delta} + \tfrac12\sigma_2^2V_{\delta\delta} + (r-\delta-\tfrac12\sigma_1^2)V_x + \kappa(\hat\alpha-\delta)V_\delta - rV$$

## Numerical method
- **Double sweep:** each time step runs an upward and a downward sweep, then averages them.
- **Saul'yev:** one sweep per step, alternating direction, so the number of time steps should be even.
- **Cross derivative:** four-point stencil, treated explicitly.
- **Early exercise:** after each step, V is set to the larger of V and the payoff.
- **Domain:** ln S0 ± 1.2 and δ0 ± 0.4.
- **Boundaries:** Fichera condition at the lower spot edge, linear extrapolation at the upper edge, and zero normal slope at the δ edges.

## Parameters
| Symbol | Meaning | Value |
|---|---|---|
| κ | Mean reversion speed | 1.49 |
| α̂ | Long-run convenience yield | 0.0161 |
| σ1 | Spot volatility | 0.158 |
| σ2 | Convenience yield volatility | 0.115 |
| ρ | Correlation | 0.189 |
| r | Risk-free rate | 0.05 |
| K | Strike | 100 |
| T | Maturity (years) | 0.5 |

## Results
All values below are as reported in the paper. American puts use K = 100 and T = 0.5.

### European validation (S0 = 90, δ0 = 0.1)
| Method | Price |
|---|---|
| Closed form | 11.601861 |
| Monte Carlo | 11.602859 (SE 0.0164725) |
| ADE | 11.601279 |

### Convergence of double-sweep ADE (S0 = 90, δ0 = 0.1)
| N_Y \\ N_T | 100 | 300 | 600 | 1200 |
|---|---|---|---|---|
| 50 | 11.8684 | 11.8711 | 11.8715 | 11.8716 |
| 100 | 11.8821 | 11.8898 | 11.8907 | 11.8909 |
| 200 | 11.8598 | 11.8880 | 11.8908 | 11.8916 |
| 400 | 11.7705 | 11.8788 | 11.8894 | 11.8921 |

Time steps should be refined at least as fast as spatial steps.

### ADE and LSMC across scenarios
| Scenario | S0 | δ0 | ADE | LSMC | Difference |
|---|---|---|---|---|---|
| In the money | 90 | 0.1 | 11.892050 | 11.888911 | 0.003139 |
| At the money | 100 | 0.1 | 5.020935 | 5.024249 | 0.003314 |
| In the money, high yield | 90 | 0.3 | 16.952677 | 16.989201 | 0.036524 |

### Double sweep and Saul'yev (S0 = 90, δ0 = 0.1)
| N_Y | N_T | Double sweep | Saul'yev | Difference |
|---|---|---|---|---|
| 100 | 300 | 11.889786 | 11.889802 | 1.6e-5 |
| 100 | 1200 | 11.890940 | 11.890941 | 1.2e-6 |
| 200 | 300 | 11.888018 | 11.888039 | 2.1e-5 |
| 200 | 1200 | 11.891584 | 11.891587 | 2.3e-6 |

### Runtime and accuracy
| N_Y, N_T | ADE error | Double sweep (s) | Saul'yev (s) |
|---|---|---|---|
| 50, 300 | 2.2e-2 | 0.093 | 0.050 |
| 100, 600 | 2.1e-3 | 0.749 | 0.410 |
| 200, 600 | 1.9e-3 | 2.986 | 1.655 |
| 200, 1200 | 1.2e-3 | 6.016 | 3.267 |

| LSMC paths | Standard error | Time (s) |
|---|---|---|
| 10,000 | 0.0708 | 0.088 |
| 50,000 | 0.0327 | 0.632 |
| 250,000 | 0.0144 | 3.365 |

Saul'yev was 1.80 to 1.89 times faster than the double sweep. To match an error of about 2e-3, LSMC would need roughly 1.2e7 paths and about 160 s (extrapolated). On that basis, ADE is roughly 210 times faster than LSMC with the double sweep and 390 times faster with Saul'yev.

## Changing settings
Edit the top of `src/Pricer.cpp`:

- `RUN_PART1_PRICER_AND_GREEKS`: single price and deltas
- `RUN_EUROPEAN_ADE`: European ADE price (off by default)
- `RUN_TABLES`: scheme comparison tables
- `REF_N`, `REF_NT`: reference grid
- `TIMING_REPS`: timing repetitions

Model parameters are set at the start of `main()`.

## Scope
The code uses constant parameters and exercise on the spot price. The futures-exercise and seasonal extensions discussed in the paper are not included here.

## Build
**Visual Studio 2022:** open `Pricer3.sln`, select Release x64, and run.

**CMake with MSVC:**

    cmake -B build
    cmake --build build --config Release


## Layout
- `src/`, `include/`: solver and pricing code
- `third_party/datasim/`: matrix, vector and function classes
- `results/`: tables and convergence data
- `paper/`: the paper

## Credits
The matrix, vector and function classes in `third_party/datasim/` are from coauthor Dr. Daniel J. Duffy (copyright notices are in the file headers).

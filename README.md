# 2D Ising Model: Monte Carlo Simulation and Finite-Size Scaling

A reproducible Python project for the ferromagnetic Ising model on a two-dimensional square lattice. It uses checkerboard Metropolis updates, periodic boundaries, thermodynamic observables, autocorrelation analysis, and finite-size scaling.

## Physical model

The Hamiltonian is H = -J sum over nearest-neighbour pairs of s_i s_j, with s_i in {-1,+1}. Periodic boundary conditions are used and simulation units are J = k_B = 1. The exact critical temperature is

T_c = 2 / ln(1 + sqrt(2)) = 2.2691853142...

The Onsager reference exponents are nu = 1, gamma/nu = 7/4, beta/nu = 1/8, and alpha = 0 (logarithmic specific-heat singularity).

## Numerical method

Each Monte Carlo sweep updates both checkerboard sublattices once. A proposed spin flip is accepted with probability min(1, exp(-Delta E/T)). Checkerboard updates require even lattice dimensions for the periodic bipartite square lattice.

The production grid uses L = 8, 12, 16, 24, 32 and 27 temperatures T = T_c + 0.02 n, n = -10, ..., 16.

### Production sampling protocol

| Setting | Value |
|---|---:|
| Equilibration | 20,000 sweeps per (L,T) |
| Measurement | 60,000 sweeps per (L,T) |
| Sampling interval | 10 sweeps |
| Temperatures | 27 |
| Lattice sizes | 8, 12, 16, 24, 32 |

The random-number generator is seeded deterministically. Each size-temperature chain receives a reproducible seed; seeds and sampling parameters are recorded in the output CSV.

## Observables and conventions

With e = E/N and m = M/N, the specific heat is C_V = N/T^2 [<e^2> - <e>^2]. The susceptibility convention used here is chi = N/T [<m^2> - <|m|>^2]. The Binder cumulant is U_4 = 1 - <m^4>/(3 <m^2>^2).

## Equilibration and autocorrelation

Equilibration was diagnosed by comparing independent ordered (cold) and random (hot) initial configurations for L = 8, 12, 16, 24, 32 at T_c - 0.04, T_c, and T_c + 0.04. Each diagnostic chain runs 60,000 sweeps. Energy and absolute magnetization are sampled every 5 sweeps, and trace points are recorded every 20 sweeps.

Cold/hot block means are compared in consecutive 5,000-sweep blocks using autocorrelation-based standard errors. A candidate burn-in is recorded only after three consecutive blocks agree within two combined standard errors. Energy and |m| are assessed independently, and the final 20,000 sweeps are checked separately for tail agreement.

Autocorrelation functions are estimated with an FFT method and integrated autocorrelation times with Sokal's self-consistent window (c = 6). Production blocking uses a block length of at least ten times the larger of the energy and absolute-magnetization autocorrelation times. Blocking errors are reported only when at least eight complete blocks are available.

These diagnostics support the selected protocol near the critical temperature; they are not proof of equilibration at every temperature in the production grid. Sampling every ten sweeps does not automatically make observations independent.

## Repository contents

| File | Purpose |
|---|---|
| Ising_2D_Monte_Carlo.ipynb | Guided notebook for model, sampling, and analysis |
| ising_model.py | Lattice dynamics, observables, FFT autocorrelation, Sokal estimator |
| run_ising.py | Production temperature scans, CSV outputs, plots |
| diagnostics/run_diagnostics.py | Ordered/random start equilibration diagnostics |
| tests/test_model.py | Unit tests for core model and estimators |
| diagnostics/output/burnin_block_comparisons.csv | Per-block ordered/random comparisons produced when diagnostics are run |
| requirements.txt | Python dependencies |
| FINAL_REPORT.md, report.txt | Project report and numerical summary |
| plot_thermo.png, plot_binder.png, plot_fss.png, check_onsager.png | Existing report figures |

## Installation

Python 3.10 or later is recommended.

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install --upgrade pip
    python -m pip install -r requirements.txt

On Windows PowerShell, activate the environment with .venv\\Scripts\\Activate.ps1.

## Run the production simulation

Quick smoke test (not the full production protocol):

    python run_ising.py --sizes 8 12 --equil-sweeps 200 --measure-sweeps 2000 --sample-every 5 --output results_smoke

Full production scan:

    python run_ising.py

Output is written to results/processed (thermo.csv, binder.csv, fss_summary.csv) and results/figures. The full run is computationally more expensive than the smoke test.

## Run equilibration diagnostics

    python diagnostics/run_diagnostics.py

A reduced check can be run with:

    python diagnostics/run_diagnostics.py --sizes 8 12 --sweeps 10000 --output diagnostics/smoke

The outputs include burnin_traces.csv, tau_sokal.csv, burnin_summary.csv, burnin_block_comparisons.csv, and trace plots. The 60,000 sweeps refer to diagnostic chain length; the production equilibration setting is 20,000 sweeps.

## Run tests

    python -m pytest -q

## Analysis and limitations

The reported finite-size exponents are estimates over the five available lattice sizes. Leave-one-size-out sensitivity, where reported in the analysis, describes sensitivity to omitting a size; it is not a complete Monte Carlo uncertainty estimate. Blocking errors and finite-size fit sensitivity quantify different sources of variation and should not be conflated.

Because alpha = 0, the exact specific heat has a logarithmic singularity. A positive fitted slope of C_V against ln L is consistent with increasing specific heat but does not by itself establish the logarithmic form. Binder crossings are linearly interpolated between adjacent temperature-grid points, limiting their resolution. The peak-shift fit uses the exact fixed value nu = 1.

The burn-in comparison is performed at three temperatures around T_c, not all production temperatures. Finite-size effects, residual autocorrelation, and the finite temperature resolution should be considered when interpreting numerical estimates.

## Existing figures

![Thermodynamic observables](plot_thermo.png)

![Binder cumulant](plot_binder.png)

![Finite-size scaling](plot_fss.png)

![Onsager comparison](check_onsager.png)

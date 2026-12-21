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
| requirements.txt | Python dependencies |
| FINAL_REPORT.md, report.txt | Project report and numerical summary |
| results/processed/ | `fss_summary.csv`, `thermo.csv`, `binder.csv` from the completed production run |
| results/figures/ | `magnetization`, `susceptibility`, `specific_heat`, `binder` charts (SVG) |
| diagnostics/output/ | `burnin_summary.csv`, `burnin_block_comparisons.csv`, `tau_sokal.csv` from the completed diagnostics run |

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

Output is written to `results/processed` (`thermo.csv`, `binder.csv`,
`fss_summary.csv`) and `results/figures`. The completed run's
`fss_summary.csv`, `thermo.csv` and `binder.csv` are all committed.
Rerunning `python run_ising.py` regenerates the CSV outputs and matching
PNG previews plus SVG figures. The committed SVGs are the report-ready charts;
PNG previews are generated locally but are not committed.

## Run equilibration diagnostics

    python diagnostics/run_diagnostics.py

A reduced check can be run with:

    python diagnostics/run_diagnostics.py --sizes 8 12 --sweeps 10000 --output diagnostics/smoke

## Unit tests

    python -m pytest tests/ -q

## Finite-size scaling summary

The production run yields the finite-size scaling estimates
`gamma_over_nu = 1.767192` (leave-one-size-out
error 0.020636; propagated blocking error 0.014712),
`beta_over_nu = 0.132764` (errors 0.010504 and 0.006741), and
`dCv_dlnL = 0.496150` (errors 0.013470 and 0.026217). With the grid-edge
size L=8 omitted, `gamma_over_nu = 1.753704`.

`dCv_dlnL` is fitted using `Cv_at_nearest_Tc`, not `Cv_max`. The current
runner does not export `Cv_max` or `T(Cv_max)`; do not relabel the
`Cv_at_nearest_Tc` column as a maximum.

## Analysis and limitations

The reported finite-size exponents are estimates over the five available lattice sizes. Leave-one-size-out sensitivity, where reported in the analysis, describes sensitivity to omitting a size; it is not a complete Monte Carlo uncertainty estimate. Blocking errors and finite-size fit sensitivity quantify different sources of variation and should not be conflated.

Because alpha = 0, the exact specific heat has a logarithmic singularity. A positive fitted slope of C_V against ln L is consistent with increasing specific heat but does not by itself establish the logarithmic form. The Binder cumulant U_4(T) is exported and plotted for every lattice size, but crossing points between sizes are not located, and no fit of T_c(infinity) to the chi-peak positions is performed.

The burn-in comparison is performed at three temperatures around T_c, not all production temperatures. Finite-size effects, residual autocorrelation, and the finite temperature resolution should be considered when interpreting numerical estimates.

## Plot palette and figures

All production plots use one fixed color assignment so a lattice size has the
same color in every figure:

| Lattice size | Color | Hex |
|---:|---|---|
| L=8 | Black | `#000000` |
| L=12 | Brown | `#8B4513` |
| L=16 | Dark purple / indigo | `#4B0082` |
| L=24 | Burgundy | `#800020` |
| L=32 | Dark green | `#006400` |

Figures use a white chart area, subtle horizontal gridlines, clear titles,
and a consistent legend. They are regenerated by `run_ising.py` from
`results/processed/thermo.csv`.

Run `python run_ising.py` to regenerate four production figure pairs
(PNG preview and SVG report version) in `results/figures/`. The SVG versions
are committed for direct viewing or download:

- [Magnetization](results/figures/magnetization.svg)
- [Susceptibility](results/figures/susceptibility.svg)
- [Specific heat](results/figures/specific_heat.svg)
- [Binder cumulant](results/figures/binder.svg)

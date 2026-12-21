# Ising 2D Monte Carlo — Final Report

**Production run:** 2026-12-20
**Protocol:** 20,000 equilibration sweeps; 60,000 measurement sweeps; sampling every 10 sweeps.

## 1. Model and Method

Two-dimensional Ising model on a square lattice with periodic boundary conditions:

$$\mathcal{H} = -J \sum_{\langle i,j \rangle} \sigma_i \sigma_j, \qquad \sigma_i \in \{-1,+1\}$$

with $J = k_B = 1$. Simulations use Metropolis dynamics. The production protocol uses 20,000 equilibration sweeps, 60,000 measurement sweeps, and sampling every 10 sweeps.

## 2. Reference (Onsager)

| Quantity | Exact value |
|---|---|
| $T_c$ | 2.269185 |
| $\nu$ | 1 |
| $\gamma/\nu$ | 7/4 = 1.75 |
| $\beta/\nu$ | 1/8 = 0.125 |
| $\alpha$ | 0 (logarithmic) |

## 4. Finite-size scaling

Per-size values from the completed production run:

| L | chi_max_on_grid | T_at_chi_max | Peak at grid edge? | abs_m_at_nearest_Tc | Cv_at_nearest_Tc |
|---:|---:|---:|:---:|---:|---:|
| 8 | 1.779945 | 2.589185 | Yes | 0.778932 | 1.149496 |
| 12 | 3.670108 | 2.429185 | No | 0.736273 | 1.335538 |
| 16 | 6.204803 | 2.389185 | No | 0.717432 | 1.485045 |
| 24 | 12.617933 | 2.349185 | No | 0.679520 | 1.682192 |
| 32 | 20.508313 | 2.349185 | No | 0.644030 | 1.837041 |

Global exponent estimates and their two distinct uncertainty measures:

| Quantity | Estimate | Leave-one-size-out error | Propagated blocking error |
|---|---:|---:|---:|
| gamma/nu | 1.767192 | 0.020636 | 0.014712 |
| beta/nu | 0.132764 | 0.010504 | 0.006741 |
| dCv/dlnL using Cv(Tc) | 0.496150 | 0.013470 | 0.026217 |

With the grid-edge size L=8 omitted, the corresponding estimates are
gamma/nu = 1.753704, beta/nu = 0.136097, and dCv/dlnL = 0.507644.
L=8 has its susceptibility maximum at the upper temperature-grid boundary
(T = 2.589185), so this maximum is not bracketed by the sampled grid.

## 5. Thermodynamic observables and definitions

The per-size table reports `chi_max_on_grid`, `T_at_chi_max_on_grid`,
`chi_peak_on_grid_edge`, `abs_m_at_nearest_Tc`, and
`Cv_at_nearest_Tc`. The production runner does not calculate
`Cv_max` or `T(Cv_max)`; those columns are therefore not reported.

The fitted `dCv/dlnL` uses (C_v) at the nearest sampled temperature to
(T_c), not the maximum of (C_v). These are different observables and
must not be assigned the same label.

## 6. Equilibration diagnostics

For the completed ordered/random diagnostic chains, the final-tail comparison at (T_c - 0.04) fails the two-combined-standard-error criterion for both energy and absolute magnetization at L=12 and L=16. The absolute difference divided by the combined Sokal standard error is 2.16 and 2.04 for L=12, and 2.18 and 2.53 for L=16, respectively. At L=12 and (T_c + 0.04), the energy candidate burn-in is 55,000 sweeps; the absolute-magnetization candidate is 15,000 sweeps. A candidate burn-in is a diagnostic threshold, not proof of equilibration at every production temperature.

## 7. Systematic effects and limitations

- **Finite-size shift of T_c:** the chi peak position scales as
  $T_c(L) = T_c(\infty) + a\, L^{-1/\nu}$, so small L systematically
  pushes the peak to higher T.
- **Residual autocorrelation and uncertainty:** SAMPLE_EVERY reduces but
  does not eliminate correlations. Blocking errors and leave-one-size-out
  sensitivity describe different aspects of uncertainty; neither is a
  complete Monte Carlo uncertainty budget.
- **Finite-size range:** five lattice sizes (L = 8, 12, 16, 24, 32) are
  included. The range is still limited, so the extracted exponents may
  retain finite-size and fitting-systematic effects.
- **Wolff cluster not used in production:** the Python Wolff is slower
  than vectorised Metropolis for L ≤ 32, so Metropolis was used
  throughout.

## 8. Files

- `check_onsager.png`
- `plot_binder.png`
- `plot_fss.png`
- `plot_thermo.png`
- `README.md`
- `Ising_2D_Monte_Carlo.ipynb`
- `ising_model.py`
- `run_ising.py`
- `diagnostics/run_diagnostics.py`
- `tests/test_model.py`

The completed `fss_summary.csv` is committed under `results/processed/`,
and `burnin_summary.csv` is committed under `diagnostics/output/`.
The full `thermo.csv`, `binder.csv`, detailed block/Sokal diagnostics, and
new production figures are included in the companion run-output archive.

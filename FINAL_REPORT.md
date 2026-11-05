# Ising 2D Monte Carlo — Final Report

**Generated:** 2026-11-04 14:46
**Project root:** `C:\Users\JapShop\Documents\ising2d`

## 1. Model and Method

Two-dimensional Ising model on a square lattice with periodic boundary conditions:

$$\mathcal{H} = -J \sum_{\langle i,j \rangle} \sigma_i \sigma_j, \qquad \sigma_i \in \{-1,+1\}$$

with $J = k_B = 1$. Simulations use Metropolis dynamics; equilibration and
measurement lengths are listed in the notebook.

## 2. Reference (Onsager)

| Quantity | Exact value |
|---|---|
| $T_c$ | 2.269185 |
| $\nu$ | 1 |
| $\gamma/\nu$ | 7/4 = 1.75 |
| $\beta/\nu$ | 1/8 = 0.125 |
| $\alpha$ | 0 (logarithmic) |

## 4. Finite-size scaling

Per-L extracted quantities:

| L | chi_max | Cv_max | T(peak chi) | |M|(T_c) |
|---|---|---|---|---|
| 8 | 2.073 | 1.279 | 2.469 | 0.7777 |
| 12 | 3.951 | 1.478 | 2.389 | 0.7434 |
| 16 | 6.716 | 1.790 | 2.369 | 0.7228 |
| 24 | 13.211 | 1.801 | 2.344 | 0.6475 |
| 32 | 23.728 | 1.967 | 2.314 | 0.6642 |

### Extracted exponents

| Quantity | Extracted | Onsager | Deviation |
|---|---|---|---|
| $\gamma/\nu$ | 1.752 ± 0.039 | 1.75 | 0.1% |
| $\beta/\nu$ | 0.133 ± 0.026 | 0.125 | 6.0% |
| $dC_v/d\ln L$ | 0.486 ± 0.082 | > 0 (α=0) | — |

## 5. Thermodynamic observables

| L | chi_max | T(chi_max) | Cv_max | T(Cv_max) |
|---|---|---|---|---|
| 8 | 2.073 | 2.469 | 1.279 | 2.349 |
| 12 | 3.951 | 2.389 | 1.478 | 2.349 |
| 16 | 6.716 | 2.369 | 1.790 | 2.369 |
| 24 | 13.211 | 2.344 | 1.801 | 2.269 |
| 32 | 23.728 | 2.314 | 1.967 | 2.284 |

## 6. Systematic effects and limitations

- **Finite-size shift of T_c:** the chi peak position scales as
  $T_c(L) = T_c(\infty) + a\, L^{-1/\nu}$, so small L systematically
  pushes the peak to higher T.
- **Residual autocorrelation:** SAMPLE_EVERY reduces but does not
  eliminate correlations; error bars from jackknife/blocking should be
  treated as lower bounds.
- **Only three L values for FSS:** this is the minimum for a
  three-parameter fit and leads to a systematic floor of a few percent
  on the extracted exponents.
- **Wolff cluster not used in production:** the Python Wolff is slower
  than vectorised Metropolis for L ≤ 32, so Metropolis was used
  throughout.

## 7. Files

- `check_onsager.png`
- `plot_binder.png`
- `plot_fss.png`
- `plot_thermo.png`
- `data/processed/fss.csv`
- `data/processed/thermo.csv`

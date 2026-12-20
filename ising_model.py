"""Core routines for the square-lattice two-dimensional Ising model."""
from __future__ import annotations

from typing import Iterable
import numpy as np

J = 1.0
KB = 1.0


def energy_per_spin(spins: np.ndarray, coupling: float = J) -> float:
    """Return energy per spin, counting right and down bonds once."""
    s = np.asarray(spins, dtype=np.int8)
    if s.ndim != 2 or s.shape[0] != s.shape[1]:
        raise ValueError("spins must be a square 2D array")
    bond_sum = np.sum(s * (np.roll(s, -1, axis=0) + np.roll(s, -1, axis=1)))
    return float(-coupling * bond_sum / s.size)


def magnetization_per_spin(spins: np.ndarray) -> float:
    """Return signed magnetization per spin."""
    s = np.asarray(spins)
    if s.ndim != 2:
        raise ValueError("spins must be a 2D array")
    return float(np.mean(s))


class Ising2D:
    """Nearest-neighbour 2D Ising lattice with checkerboard Metropolis moves."""

    def __init__(
        self,
        size: int,
        temperature: float,
        rng: np.random.Generator | None = None,
        initial_state: str = "random",
        coupling: float = J,
    ) -> None:
        if size < 4 or size % 2:
            raise ValueError("size must be an even integer >= 4")
        if not np.isfinite(temperature) or temperature <= 0:
            raise ValueError("temperature must be finite and positive")
        if not np.isfinite(coupling) or coupling <= 0:
            raise ValueError("coupling must be finite and positive")
        self.size = int(size)
        self.n_sites = self.size**2
        self.temperature = float(temperature)
        self.coupling = float(coupling)
        self.rng = rng if rng is not None else np.random.default_rng()

        if initial_state == "random":
            self.spins = self.rng.choice(
                np.array([-1, 1], dtype=np.int8),
                size=(self.size, self.size),
            )
        elif initial_state == "ordered":
            self.spins = np.ones((self.size, self.size), dtype=np.int8)
        else:
            raise ValueError("initial_state must be 'random' or 'ordered'")

        rows, cols = np.indices((self.size, self.size))
        parity = (rows + cols) % 2
        self._checkerboard_masks = (parity == 0, parity == 1)

    def sweep(self) -> None:
        """Update both checkerboard sublattices once."""
        for mask in self._checkerboard_masks:
            nn_sum = (
                np.roll(self.spins, 1, axis=0)
                + np.roll(self.spins, -1, axis=0)
                + np.roll(self.spins, 1, axis=1)
                + np.roll(self.spins, -1, axis=1)
            )
            delta_energy = 2.0 * self.coupling * self.spins * nn_sum
            random_values = self.rng.random(self.spins.shape)
            accept = mask & (
                (delta_energy <= 0.0)
                | (random_values < np.exp(-delta_energy / (KB * self.temperature)))
            )
            self.spins[accept] *= -1

    def observe(self) -> tuple[float, float, float]:
        """Return energy/spin, signed magnetization/spin, and absolute magnetization."""
        energy = energy_per_spin(self.spins, self.coupling)
        magnetization = magnetization_per_spin(self.spins)
        return energy, magnetization, abs(magnetization)


def autocorrelation_fft(values: Iterable[float]) -> np.ndarray:
    """Normalized FFT autocorrelation with an N-lag unbiased covariance normalization."""
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or x.size < 2:
        raise ValueError("values must be 1D with at least two entries")
    x = x - np.mean(x)
    variance_sum = float(np.dot(x, x))
    if variance_sum <= np.finfo(float).eps:
        return np.ones(1, dtype=float)
    n = x.size
    nfft = 1 << (2 * n - 1).bit_length()
    spectrum = np.fft.rfft(x, n=nfft)
    covariance = np.fft.irfft(spectrum * np.conjugate(spectrum), n=nfft)[:n]
    covariance /= np.arange(n, 0, -1, dtype=float)
    if covariance[0] <= 0 or not np.isfinite(covariance[0]):
        return np.ones(1, dtype=float)
    return covariance / covariance[0]


def sokal_tau_int(
    values: Iterable[float],
    c: float = 6.0,
) -> tuple[float, int]:
    """Estimate integrated autocorrelation time with Sokal's self-consistent window.

    Returns tau_int and the selected window in units of input samples. If the
    self-consistency condition is not reached before the series ends, the
    longest available window is used and should be treated cautiously.
    """
    if c <= 0:
        raise ValueError("c must be positive")
    rho = autocorrelation_fft(values)
    if rho.size == 1:
        return 0.5, 0
    tau_by_lag = 0.5 + np.cumsum(rho[1:])
    for lag, tau in enumerate(tau_by_lag, start=1):
        if lag >= c * max(float(tau), 0.5):
            return max(0.5, float(tau)), lag
    return max(0.5, float(tau_by_lag[-1])), int(rho.size - 1)


def thermodynamic_observables(
    energies_per_spin: Iterable[float],
    magnetizations_per_spin: Iterable[float],
    size: int,
    temperature: float,
) -> dict[str, float]:
    """Calculate E/N, m, |m|, susceptibility, specific heat, and Binder cumulant.

    Project convention: chi = N/(k_B T) * (<m^2> - <|m|>^2).
    """
    e = np.asarray(energies_per_spin, dtype=float)
    m = np.asarray(magnetizations_per_spin, dtype=float)
    if e.ndim != 1 or m.ndim != 1 or e.size != m.size or e.size == 0:
        raise ValueError("energy and magnetization samples must be equal non-empty 1D arrays")
    if size < 1 or temperature <= 0:
        raise ValueError("size and temperature must be positive")
    n_sites = int(size) ** 2
    mean_e, mean_m = float(np.mean(e)), float(np.mean(m))
    mean_abs_m = float(np.mean(np.abs(m)))
    mean_e2, mean_m2, mean_m4 = float(np.mean(e**2)), float(np.mean(m**2)), float(np.mean(m**4))
    cv = n_sites * (mean_e2 - mean_e**2) / (KB * temperature**2)
    chi = n_sites * (mean_m2 - mean_abs_m**2) / (KB * temperature)
    binder = 1.0 - mean_m4 / (3.0 * mean_m2**2) if mean_m2 > 0 else float("nan")
    return {
        "energy_per_spin": mean_e,
        "magnetization_per_spin": mean_m,
        "abs_magnetization_per_spin": mean_abs_m,
        "susceptibility": float(chi),
        "specific_heat": float(cv),
        "binder_cumulant": float(binder),
    }

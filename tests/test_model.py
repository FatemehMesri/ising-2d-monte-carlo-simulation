import numpy as np
import pytest

from ising_model import (
    Ising2D,
    autocorrelation_fft,
    energy_per_spin,
    magnetization_per_spin,
    sokal_tau_int,
    thermodynamic_observables,
)


def test_ordered_lattice_has_energy_minus_two_j_per_spin():
    spins = np.ones((4, 4), dtype=np.int8)
    assert energy_per_spin(spins) == pytest.approx(-2.0)
    assert magnetization_per_spin(spins) == pytest.approx(1.0)


def test_energy_is_invariant_under_global_spin_flip():
    rng = np.random.default_rng(42)
    spins = rng.choice(np.array([-1, 1], dtype=np.int8), size=(8, 8))
    assert energy_per_spin(spins) == pytest.approx(energy_per_spin(-spins))


def test_checkerboard_masks_partition_the_lattice():
    model = Ising2D(8, 2.3, rng=np.random.default_rng(1))
    first, second = model._checkerboard_masks
    assert np.all(first ^ second)
    assert not np.any(first & second)
    assert int(np.sum(first)) + int(np.sum(second)) == 64


def test_sweep_preserves_spin_values_and_lattice_shape():
    model = Ising2D(8, 2.3, rng=np.random.default_rng(2))
    model.sweep()
    assert model.spins.shape == (8, 8)
    assert set(np.unique(model.spins)).issubset({-1, 1})


def test_autocorrelation_is_normalized_at_zero_lag():
    rho = autocorrelation_fft(np.random.default_rng(3).normal(size=1000))
    assert rho[0] == pytest.approx(1.0)


def test_sokal_tau_is_finite_and_positive():
    tau, window = sokal_tau_int(np.random.default_rng(4).normal(size=2000))
    assert np.isfinite(tau)
    assert tau >= 0.5
    assert window >= 0


def test_thermodynamic_observable_keys_and_finiteness():
    rng = np.random.default_rng(5)
    e = rng.normal(-1.0, 0.1, size=500)
    m = rng.uniform(-1.0, 1.0, size=500)
    result = thermodynamic_observables(e, m, size=8, temperature=2.3)
    expected = {
        "energy_per_spin", "magnetization_per_spin",
        "abs_magnetization_per_spin", "susceptibility",
        "specific_heat", "binder_cumulant",
    }
    assert expected.issubset(result)
    assert all(np.isfinite(result[key]) for key in expected)


def test_invalid_odd_lattice_size_is_rejected():
    with pytest.raises(ValueError):
        Ising2D(7, 2.3)

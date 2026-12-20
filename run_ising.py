#!/usr/bin/env python3
"""Production 2D Ising Monte Carlo temperature scan.

Default: L=8,12,16,24,32; 20,000 equilibration sweeps; 60,000
measurement sweeps; measurement every 10 sweeps.

Quick smoke test:
  python run_ising.py --sizes 8 12 --equil-sweeps 200 --measure-sweeps 2000

Full production scan:
  python run_ising.py
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

import numpy as np

from ising_model import Ising2D, sokal_tau_int, thermodynamic_observables

TC_EXACT = 2.0 / np.log(1.0 + np.sqrt(2.0))
DEFAULT_SIZES = (8, 12, 16, 24, 32)
DEFAULT_TEMPERATURES = TC_EXACT + 0.02 * np.arange(-10, 17, dtype=float)


def _block_standard_errors(
    energies: np.ndarray,
    magnetizations: np.ndarray,
    size: int,
    temperature: float,
    block_length: int,
    minimum_blocks: int = 8,
) -> tuple[dict[str, float], int]:
    n_blocks = len(energies) // block_length
    keys = (
        "energy_per_spin", "magnetization_per_spin",
        "abs_magnetization_per_spin", "susceptibility",
        "specific_heat", "binder_cumulant",
    )
    if n_blocks < minimum_blocks:
        return {key + "_block_se": float("nan") for key in keys}, n_blocks

    estimates = []
    for block_index in range(n_blocks):
        start = block_index * block_length
        stop = start + block_length
        estimates.append(
            thermodynamic_observables(
                energies[start:stop], magnetizations[start:stop], size, temperature
            )
        )
    errors = {}
    for key in keys:
        values = np.asarray([item[key] for item in estimates], dtype=float)
        errors[key + "_block_se"] = (
            float(np.std(values, ddof=1) / np.sqrt(n_blocks))
            if np.all(np.isfinite(values)) else float("nan")
        )
    return errors, n_blocks


def simulate_point(
    size: int,
    temperature: float,
    equil_sweeps: int,
    measure_sweeps: int,
    sample_every: int,
    seed: int,
) -> dict[str, Any]:
    """Run one independent chain with a reproducible seed."""
    rng = np.random.default_rng(seed)
    model = Ising2D(size, temperature, rng=rng, initial_state="random")
    for _ in range(equil_sweeps):
        model.sweep()

    energies: list[float] = []
    magnetizations: list[float] = []
    for sweep_index in range(1, measure_sweeps + 1):
        model.sweep()
        if sweep_index % sample_every == 0:
            energy, magnetization, _ = model.observe()
            energies.append(energy)
            magnetizations.append(magnetization)

    e = np.asarray(energies, dtype=float)
    m = np.asarray(magnetizations, dtype=float)
    if e.size < 32:
        raise RuntimeError("Too few measurements; increase measure_sweeps or reduce sample_every")

    tau_e, window_e = sokal_tau_int(e, c=6.0)
    tau_m, window_m = sokal_tau_int(m, c=6.0)
    tau_abs_m, window_abs_m = sokal_tau_int(np.abs(m), c=6.0)
    block_length = max(1, int(np.ceil(10.0 * max(tau_e, tau_abs_m))))
    block_errors, n_blocks = _block_standard_errors(
        e, m, size, temperature, block_length
    )

    result: dict[str, Any] = thermodynamic_observables(e, m, size, temperature)
    result.update(block_errors)
    result.update({
        "L": int(size),
        "N": int(size**2),
        "temperature": float(temperature),
        "equilibration_sweeps": int(equil_sweeps),
        "measurement_sweeps": int(measure_sweeps),
        "sample_every": int(sample_every),
        "n_measurements": int(e.size),
        "tau_int_energy_samples": tau_e,
        "tau_int_magnetization_samples": tau_m,
        "tau_int_abs_magnetization_samples": tau_abs_m,
        "tau_int_energy_sweeps": tau_e * sample_every,
        "tau_int_magnetization_sweeps": tau_m * sample_every,
        "tau_int_abs_magnetization_sweeps": tau_abs_m * sample_every,
        "sokal_window_energy_samples": window_e,
        "sokal_window_magnetization_samples": window_m,
        "sokal_window_abs_magnetization_samples": window_abs_m,
        "block_length_samples": block_length,
        "n_blocks": n_blocks,
        "block_errors_available": bool(n_blocks >= 8),
        "seed": int(seed),
    })
    return result


def finite_size_summary(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Summarize susceptibility peaks and observables near the exact Tc."""
    sizes = sorted({int(row["L"]) for row in rows})
    summary: list[dict[str, Any]] = []
    chi_peaks: list[float] = []
    abs_m_at_tc: list[float] = []
    cv_at_tc: list[float] = []

    for size in sizes:
        group = [row for row in rows if int(row["L"]) == size]
        peak = max(group, key=lambda row: float(row["susceptibility"]))
        at_tc = min(group, key=lambda row: abs(float(row["temperature"]) - TC_EXACT))
        chi_peaks.append(float(peak["susceptibility"]))
        abs_m_at_tc.append(float(at_tc["abs_magnetization_per_spin"]))
        cv_at_tc.append(float(at_tc["specific_heat"]))
        summary.append({
            "L": size,
            "chi_max_on_grid": float(peak["susceptibility"]),
            "T_at_chi_max_on_grid": float(peak["temperature"]),
            "abs_m_at_nearest_Tc": float(at_tc["abs_magnetization_per_spin"]),
            "Cv_at_nearest_Tc": float(at_tc["specific_heat"]),
        })

    if len(sizes) >= 3 and all(x > 0 for x in chi_peaks + abs_m_at_tc):
        gamma_nu = float(np.polyfit(np.log(sizes), np.log(chi_peaks), 1)[0])
        beta_nu = float(-np.polyfit(np.log(sizes), np.log(abs_m_at_tc), 1)[0])
        cv_slope = float(np.polyfit(np.log(sizes), cv_at_tc, 1)[0])
        for item in summary:
            item["gamma_over_nu_loglog_slope"] = gamma_nu
            item["beta_over_nu_loglog_slope"] = beta_nu
            item["dCv_dlnL_loglog_slope"] = cv_slope
    return summary


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError("Cannot write an empty CSV: {}".format(path))
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _make_plots(rows: list[dict[str, Any]], output_dir: Path) -> None:
    import matplotlib.pyplot as plt

    output_dir.mkdir(parents=True, exist_ok=True)
    observables = (
        ("abs_magnetization_per_spin", "Absolute magnetization per spin", "magnetization.png"),
        ("susceptibility", "Susceptibility", "susceptibility.png"),
        ("specific_heat", "Specific heat", "specific_heat.png"),
        ("binder_cumulant", "Binder cumulant", "binder.png"),
    )
    sizes = sorted({int(row["L"]) for row in rows})
    for key, ylabel, filename in observables:
        fig, ax = plt.subplots(figsize=(7.2, 5.0))
        for size in sizes:
            group = sorted(
                (row for row in rows if int(row["L"]) == size),
                key=lambda row: float(row["temperature"]),
            )
            ax.plot(
                [row["temperature"] for row in group],
                [row[key] for row in group],
                marker="o",
                markersize=3,
                label="L={}".format(size),
            )
        ax.axvline(TC_EXACT, color="black", linestyle="--", linewidth=1.0, label="Exact Tc")
        ax.set_xlabel("Temperature (J/kB units)")
        ax.set_ylabel(ylabel)
        ax.legend()
        fig.tight_layout()
        fig.savefig(output_dir / filename, dpi=180)
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=list(DEFAULT_SIZES))
    parser.add_argument("--equil-sweeps", type=int, default=20_000)
    parser.add_argument("--measure-sweeps", type=int, default=60_000)
    parser.add_argument("--sample-every", type=int, default=10)
    parser.add_argument("--seed", type=int, default=20261104)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()

    if args.equil_sweeps < 0 or args.measure_sweeps <= 0 or args.sample_every <= 0:
        parser.error("equil-sweeps must be >= 0; other sweep counts must be > 0")
    if not args.sizes or any(size < 4 or size % 2 for size in args.sizes):
        parser.error("all lattice sizes must be even integers >= 4")

    rows: list[dict[str, Any]] = []
    total = len(args.sizes) * len(DEFAULT_TEMPERATURES)
    counter = 0
    for size_index, size in enumerate(args.sizes):
        for temperature_index, temperature in enumerate(DEFAULT_TEMPERATURES):
            counter += 1
            point_seed = args.seed + 100_000 * size_index + temperature_index
            print("[{}/{}] L={}, T={:.8f}".format(counter, total, size, temperature), flush=True)
            rows.append(simulate_point(
                size, float(temperature), args.equil_sweeps,
                args.measure_sweeps, args.sample_every, point_seed
            ))

    processed = args.output / "processed"
    figures = args.output / "figures"
    _write_csv(processed / "thermo.csv", rows)
    _write_csv(processed / "binder.csv", [
        {"L": row["L"], "temperature": row["temperature"], "binder_cumulant": row["binder_cumulant"]}
        for row in rows
    ])
    _write_csv(processed / "fss_summary.csv", finite_size_summary(rows))
    _make_plots(rows, figures)
    print("Completed. Results saved under {}".format(args.output.resolve()))


if __name__ == "__main__":
    main()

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

# Consistent lattice-size palette for all production plots and Excel charts.
# Old Matplotlib cycle mapping: blue -> black, orange -> brown, green -> dark purple,
# red -> burgundy, purple -> dark green.
SIZE_COLORS = {
    8: "#000000",
    12: "#8B4513",
    16: "#4B0082",
    24: "#800020",
    32: "#006400",
}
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


def _slope(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.polyfit(x, y, 1)[0])


def _exponents(sizes, chi_peaks, abs_m, cv) -> np.ndarray:
    """Return gamma/nu, beta/nu and dCv/dlnL from log-log / semi-log slopes."""
    ln_l = np.log(np.asarray(sizes, dtype=float))
    return np.array([
        _slope(ln_l, np.log(chi_peaks)),
        -_slope(ln_l, np.log(abs_m)),
        _slope(ln_l, cv),
    ])


def _leave_one_size_out_error(sizes, chi_peaks, abs_m, cv) -> np.ndarray:
    """Jackknife error from dropping each lattice size in turn (sensitivity to the size range)."""
    n = len(sizes)
    reps = np.array([
        _exponents(np.delete(sizes, i), np.delete(chi_peaks, i),
                   np.delete(abs_m, i), np.delete(cv, i))
        for i in range(n)
    ])
    return np.sqrt((n - 1) / n * np.sum((reps - reps.mean(axis=0)) ** 2, axis=0))


def _block_error_propagation(sizes, chi_peaks, abs_m, cv, chi_se, abs_m_se, cv_se, draws=5000):
    """Monte Carlo propagation of the blocking errors of chi_max, |m|(Tc) and Cv(Tc) into the exponents.

    Ignores the bias from taking a maximum on a discrete temperature grid.
    """
    if not all(np.all(np.isfinite(e)) for e in (chi_se, abs_m_se, cv_se)):
        return np.full(3, np.nan)
    rng = np.random.default_rng(12345)
    out = np.array([
        _exponents(sizes, rng.normal(chi_peaks, chi_se), rng.normal(abs_m, abs_m_se), rng.normal(cv, cv_se))
        for _ in range(draws)
    ])
    return out.std(axis=0, ddof=1)


def finite_size_summary(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Summarize susceptibility peaks and observables near the exact Tc.

    Besides the exponents, it reports (i) a leave-one-size-out error, (ii) the propagated
    blocking error, and (iii) a flag for sizes whose chi peak lies on the edge of the
    temperature grid (the maximum is then not bracketed). Exponents are also given with
    those sizes removed.
    """
    sizes = sorted({int(row["L"]) for row in rows})
    summary: list[dict[str, Any]] = []
    chi_peaks, abs_m_at_tc, cv_at_tc = [], [], []
    chi_se, abs_m_se, cv_se, on_edge = [], [], [], []

    for size in sizes:
        group = [row for row in rows if int(row["L"]) == size]
        temps = [float(row["temperature"]) for row in group]
        peak = max(group, key=lambda row: float(row["susceptibility"]))
        at_tc = min(group, key=lambda row: abs(float(row["temperature"]) - TC_EXACT))
        chi_peaks.append(float(peak["susceptibility"]))
        abs_m_at_tc.append(float(at_tc["abs_magnetization_per_spin"]))
        cv_at_tc.append(float(at_tc["specific_heat"]))
        chi_se.append(float(peak.get("susceptibility_block_se", float("nan"))))
        abs_m_se.append(float(at_tc.get("abs_magnetization_per_spin_block_se", float("nan"))))
        cv_se.append(float(at_tc.get("specific_heat_block_se", float("nan"))))
        on_edge.append(float(peak["temperature"]) in (min(temps), max(temps)))
        summary.append({
            "L": size,
            "chi_max_on_grid": float(peak["susceptibility"]),
            "T_at_chi_max_on_grid": float(peak["temperature"]),
            "chi_peak_on_grid_edge": bool(on_edge[-1]),
            "abs_m_at_nearest_Tc": float(at_tc["abs_magnetization_per_spin"]),
            "Cv_at_nearest_Tc": float(at_tc["specific_heat"]),
        })

    if len(sizes) >= 3 and all(x > 0 for x in chi_peaks + abs_m_at_tc):
        s, c, m, v = (np.asarray(x, dtype=float) for x in (sizes, chi_peaks, abs_m_at_tc, cv_at_tc))
        value = _exponents(s, c, m, v)
        loo = _leave_one_size_out_error(s, c, m, v) if len(sizes) >= 4 else np.full(3, np.nan)
        blk = _block_error_propagation(s, c, m, v, np.asarray(chi_se), np.asarray(abs_m_se), np.asarray(cv_se))
        keep = ~np.asarray(on_edge)
        value_ok = _exponents(s[keep], c[keep], m[keep], v[keep]) if keep.sum() >= 3 else np.full(3, np.nan)
        names = ("gamma_over_nu", "beta_over_nu", "dCv_dlnL")
        for item in summary:
            for k, name in enumerate(names):
                item[name] = float(value[k])
                item[name + "_leave_one_size_out_err"] = float(loo[k])
                item[name + "_block_propagated_err"] = float(blk[k])
                item[name + "_without_grid_edge_sizes"] = float(value_ok[k])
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
    """Create Excel-inspired figures using the fixed SIZE_COLORS mapping."""
    import matplotlib.pyplot as plt

    output_dir.mkdir(parents=True, exist_ok=True)
    observables = (
        ("abs_magnetization_per_spin", "Absolute magnetization per spin", "Absolute Magnetization vs Temperature", "magnetization.png"),
        ("susceptibility", "Susceptibility", "Magnetic Susceptibility vs Temperature", "susceptibility.png"),
        ("specific_heat", "Specific heat", "Specific Heat vs Temperature", "specific_heat.png"),
        ("binder_cumulant", "Binder cumulant", "Binder Cumulant vs Temperature", "binder.png"),
    )
    sizes = sorted({int(row["L"]) for row in rows})
    with plt.rc_context({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 12,
        "axes.titleweight": "semibold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    }):
        for key, ylabel, title, filename in observables:
            fig, ax = plt.subplots(figsize=(9.2, 5.7))
            fig.patch.set_facecolor("white")
            ax.set_facecolor("white")
            for size in sizes:
                group = sorted(
                    (row for row in rows if int(row["L"]) == size),
                    key=lambda row: float(row["temperature"]),
                )
                color = SIZE_COLORS.get(size, "#444444")
                ax.plot(
                    [float(row["temperature"]) for row in group],
                    [float(row[key]) for row in group],
                    color=color,
                    linewidth=1.9,
                    marker="o",
                    markersize=4.0,
                    markerfacecolor=color,
                    markeredgecolor=color,
                    markeredgewidth=0.7,
                    label="L={}".format(size),
                )
            ax.axvline(
                TC_EXACT, color="#666666", linestyle=(0, (5, 3)),
                linewidth=1.15, label="Exact $T_c$", zorder=0,
            )
            ax.set_title(title, pad=11, color="#222222")
            ax.set_xlabel("Temperature (J/kB units)", labelpad=8, color="#333333")
            ax.set_ylabel(ylabel, labelpad=8, color="#333333")
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#D9D9D9", linewidth=0.7)
            ax.grid(axis="x", visible=False)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                ax.spines[side].set_color("#777777")
                ax.spines[side].set_linewidth(0.8)
            ax.tick_params(axis="both", colors="#444444", width=0.7, length=3)
            ax.margins(x=0.02)
            legend = ax.legend(
                loc="best", ncol=3, frameon=True, fancybox=False,
                framealpha=1.0, facecolor="white", edgecolor="#B7B7B7",
                borderpad=0.65, handlelength=2.2, columnspacing=1.2,
            )
            legend.get_frame().set_linewidth(0.8)
            fig.tight_layout(pad=1.5)
            fig.savefig(output_dir / filename, dpi=260, bbox_inches="tight")
            fig.savefig((output_dir / filename).with_suffix(".svg"), format="svg", bbox_inches="tight")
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

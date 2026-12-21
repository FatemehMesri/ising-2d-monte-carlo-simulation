#!/usr/bin/env python3
"""Hot/cold-start equilibration and autocorrelation diagnostics near Tc.

For each L and each of Tc-0.04, Tc, Tc+0.04, this script runs independent
ordered and random initial-state chains. Defaults: 60,000 sweeps per chain,
sampling every 5 sweeps, trace output every 20 sweeps, 5,000-sweep blocks.
Energy and |m| are tested separately. Three consecutive block comparisons
within two combined Sokal-based standard errors define a candidate burn-in.
The final 20,000 sweeps are checked separately for tail agreement.

This diagnostic covers three temperatures near Tc; it is not proof of
equilibration at every temperature in the production grid.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # repository root
from ising_model import Ising2D, sokal_tau_int

TC = 2.0 / np.log(1.0 + np.sqrt(2.0))
SIZES = (8, 12, 16, 24, 32)
TEMPERATURES = (TC - 0.04, TC, TC + 0.04)
START_COLORS = {"ordered": "#000000", "random": "#800020"}


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("Refusing to write an empty CSV: {}".format(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_chain(
    size: int, temperature: float, start: str, sweeps: int,
    sample_every: int, trace_every: int, seed: int,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    rng = np.random.default_rng(seed)
    model = Ising2D(size, temperature, rng=rng, initial_state=start)
    energies, abs_m = [], []
    traces = []

    for sweep in range(1, sweeps + 1):
        model.sweep()
        if sweep % sample_every == 0:
            e, _, ma = model.observe()
            energies.append(e)
            abs_m.append(ma)
        if sweep % trace_every == 0:
            e, _, ma = model.observe()
            traces.append({
                "L": size, "temperature": temperature, "initial_state": start,
                "sweep": sweep, "energy_per_spin": e,
                "abs_magnetization_per_spin": ma,
            })

    return np.asarray(energies), np.asarray(abs_m), traces


def standard_error(values: np.ndarray, tau: float) -> float:
    if values.size < 2:
        return float("nan")
    return float(np.std(values, ddof=1) * np.sqrt(2.0 * tau / values.size))


def compare_blocks(
    cold: np.ndarray, hot: np.ndarray, sample_every: int, block_sweeps: int,
) -> tuple[int | None, list[dict[str, Any]]]:
    """Return candidate burn-in and per-block hot/cold comparisons."""
    block_samples = block_sweeps // sample_every
    if block_samples < 2:
        raise ValueError("Each comparison block must contain at least two samples")
    n_blocks = min(cold.size, hot.size) // block_samples
    tau_cold, _ = sokal_tau_int(cold, c=6.0)
    tau_hot, _ = sokal_tau_int(hot, c=6.0)
    rows, passed = [], []

    for index in range(n_blocks):
        lo, hi = index * block_samples, (index + 1) * block_samples
        cb, hb = cold[lo:hi], hot[lo:hi]
        se_c, se_h = standard_error(cb, tau_cold), standard_error(hb, tau_hot)
        combined = float(np.sqrt(se_c**2 + se_h**2))
        difference = abs(float(np.mean(cb) - np.mean(hb)))
        is_agree = bool(difference <= 2.0 * combined)
        passed.append(is_agree)
        rows.append({
            "block": index + 1,
            "start_sweep": index * block_sweeps,
            "end_sweep": (index + 1) * block_sweeps,
            "ordered_mean": float(np.mean(cb)),
            "random_mean": float(np.mean(hb)),
            "absolute_difference": difference,
            "combined_sokal_standard_error": combined,
            "within_two_combined_errors": is_agree,
        })

    candidate = None
    for i in range(len(passed) - 2):
        if passed[i] and passed[i + 1] and passed[i + 2]:
            candidate = (i + 3) * block_sweeps
            break
    return candidate, rows


def tail_agreement(
    cold: np.ndarray, hot: np.ndarray, sample_every: int, tail_sweeps: int,
) -> tuple[bool, float, float]:
    count = tail_sweeps // sample_every
    if count < 2 or cold.size < count or hot.size < count:
        return False, float("nan"), float("nan")
    cb, hb = cold[-count:], hot[-count:]
    tau_c, _ = sokal_tau_int(cb, c=6.0)
    tau_h, _ = sokal_tau_int(hb, c=6.0)
    combined = float(np.sqrt(standard_error(cb, tau_c)**2 + standard_error(hb, tau_h)**2))
    difference = abs(float(np.mean(cb) - np.mean(hb)))
    return bool(difference <= 2.0 * combined), difference, combined


def plot_traces(rows: list[dict[str, Any]], directory: Path) -> None:
    """Plot ordered/random traces with a restrained Excel-like white theme."""
    import matplotlib.pyplot as plt

    directory.mkdir(parents=True, exist_ok=True)
    grouped: dict[tuple[int, float], dict[str, list[dict[str, Any]]]] = {}
    for row in rows:
        case = (int(row["L"]), float(row["temperature"]))
        grouped.setdefault(case, {"ordered": [], "random": []})[row["initial_state"]].append(row)
    cases = sorted(grouped)
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 8.5,
        "axes.titlesize": 10.5, "axes.titleweight": "semibold",
        "axes.labelsize": 9, "legend.fontsize": 8.5,
        "figure.facecolor": "white", "axes.facecolor": "white",
    }):
        for size, temperature in cases:
            fig, axes = plt.subplots(2, 1, figsize=(9.2, 6.0), sharex=True)
            fig.patch.set_facecolor("white")
            subset = grouped[(size, temperature)]
            for start in ("ordered", "random"):
                group = sorted(subset[start], key=lambda r: r["sweep"])
                color = START_COLORS[start]
                axes[0].plot(
                    [r["sweep"] for r in group], [r["energy_per_spin"] for r in group],
                    label=start, color=color, linewidth=1.35,
                )
                axes[1].plot(
                    [r["sweep"] for r in group], [r["abs_magnetization_per_spin"] for r in group],
                    label=start, color=color, linewidth=1.35,
                )
            axes[0].set_ylabel("Energy per spin")
            axes[1].set_ylabel("Absolute magnetization per spin")
            axes[1].set_xlabel("Monte Carlo sweep")
            for ax in axes:
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="#D9D9D9", linewidth=0.6)
                ax.grid(axis="x", visible=False)
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                ax.spines["left"].set_color("#777777")
                ax.spines["bottom"].set_color("#777777")
                ax.legend(
                    loc="best", frameon=True, fancybox=False, framealpha=1,
                    facecolor="white", edgecolor="#B7B7B7",
                )
            fig.suptitle("Burn-in comparison: L={}, T={:.5f}".format(size, temperature), y=0.99)
            fig.tight_layout(rect=(0, 0, 1, 0.97))
            filename = "burnin_L{}_T{}.png".format(size, "{:.5f}".format(temperature).replace(".", "p"))
            fig.savefig(directory / filename, dpi=220, bbox_inches="tight", facecolor="white")
            plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=list(SIZES))
    parser.add_argument("--sweeps", type=int, default=60_000)
    parser.add_argument("--sample-every", type=int, default=5)
    parser.add_argument("--trace-every", type=int, default=20)
    parser.add_argument("--block-sweeps", type=int, default=5_000)
    parser.add_argument("--tail-sweeps", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=20261105)
    parser.add_argument("--output", type=Path, default=Path("diagnostics/output"))
    args = parser.parse_args()

    if args.sweeps <= 0 or args.sample_every <= 0 or args.trace_every <= 0:
        parser.error("sweeps and sampling intervals must be positive")
    if args.block_sweeps <= 0 or args.tail_sweeps <= 0:
        parser.error("block and tail lengths must be positive")
    if any(size < 4 or size % 2 for size in args.sizes):
        parser.error("all lattice sizes must be even integers >= 4")
    if args.block_sweeps % args.sample_every:
        parser.error("block-sweeps must be divisible by sample-every")

    trace_rows, tau_rows, summary_rows, block_rows = [], [], [], []
    for li, size in enumerate(args.sizes):
        for ti, temperature in enumerate(TEMPERATURES):
            chains: dict[str, dict[str, np.ndarray]] = {}
            for si, start in enumerate(("ordered", "random")):
                seed = args.seed + li * 100_000 + ti * 1_000 + si
                energy, abs_m, traces = run_chain(
                    size, float(temperature), start, args.sweeps,
                    args.sample_every, args.trace_every, seed,
                )
                chains[start] = {"energy": energy, "abs_m": abs_m}
                trace_rows.extend(traces)
                for name, values in (("energy", energy), ("abs_magnetization", abs_m)):
                    tau, window = sokal_tau_int(values, c=6.0)
                    tau_rows.append({
                        "L": size, "temperature": float(temperature),
                        "initial_state": start, "observable": name,
                        "tau_int_samples": tau,
                        "tau_int_sweeps": tau * args.sample_every,
                        "sokal_window_samples": window,
                        "n_samples": values.size,
                    })

            summary: dict[str, Any] = {"L": size, "temperature": float(temperature)}
            for name in ("energy", "abs_m"):
                candidate, comparisons = compare_blocks(
                    chains["ordered"][name], chains["random"][name],
                    args.sample_every, args.block_sweeps,
                )
                summary[name + "_burnin_candidate_sweeps"] = candidate
                for item in comparisons:
                    item.update({"L": size, "temperature": float(temperature), "observable": name})
                    block_rows.append(item)
                ok, difference, combined = tail_agreement(
                    chains["ordered"][name], chains["random"][name],
                    args.sample_every, args.tail_sweeps,
                )
                summary[name + "_tail_agreement"] = ok
                summary[name + "_tail_abs_difference"] = difference
                summary[name + "_tail_combined_se"] = combined
            summary_rows.append(summary)

    write_csv(args.output / "burnin_traces.csv", trace_rows)
    write_csv(args.output / "tau_sokal.csv", tau_rows)
    write_csv(args.output / "burnin_summary.csv", summary_rows)
    write_csv(args.output / "burnin_block_comparisons.csv", block_rows)
    plot_traces(trace_rows, args.output / "plots")
    print("Diagnostic results written to {}".format(args.output.resolve()))


if __name__ == "__main__":
    main()

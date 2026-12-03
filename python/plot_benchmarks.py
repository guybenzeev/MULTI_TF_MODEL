#!/usr/bin/env python3
"""
Print controlled linear fits and create one uncontrolled exponential-fit graph.

Terminology:
    Runtime:
        The input passed to MultiTFMarkovChain::runSimulation().
        CSV column: simulation_run_time

    Simulation time:
        The measured wall-clock execution time.
        CSV column: wall_runtime_seconds

Outputs:

1. Printed linear fits for chain length vs number of iterations,
   calculated separately for every runtime value.

2. Printed linear fits for runtime vs number of iterations,
   calculated separately for every chain length.

3. One uncontrolled graph:
       x = chain length
       y = measured simulation time / number of iterations

   All CSV rows are included, regardless of runtime. An exponential fit of
   the form y = a * exp(bx) is overlaid and its equation and R-squared value
   are displayed.

Usage:
    python3 python/print_benchmark_fits.py data/trajectory_benchmarks.csv

Optional graph output path:
    python3 python/print_benchmark_fits.py data/trajectory_benchmarks.csv \
        --plot-file plots/length_vs_time_per_iteration.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


REQUIRED_COLUMNS = {
    "chain_length",
    "simulation_run_time",
    "wall_runtime_seconds",
    "num_iterations",
}


def load_data(csv_path: Path) -> pd.DataFrame:
    """Read, validate, and prepare the benchmark CSV."""
    if not csv_path.exists():
        raise FileNotFoundError(f"CSV file not found: {csv_path}")

    data = pd.read_csv(csv_path)

    missing_columns = REQUIRED_COLUMNS - set(data.columns)
    if missing_columns:
        raise ValueError(
            "CSV is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    for column in REQUIRED_COLUMNS:
        data[column] = pd.to_numeric(data[column], errors="coerce")

    data = data.dropna(subset=list(REQUIRED_COLUMNS))

    # Remove rows that cannot produce a valid time-per-iteration value.
    data = data[
        (data["num_iterations"] > 0)
        & (data["wall_runtime_seconds"] > 0)
        & (data["simulation_run_time"] > 0)
    ].copy()

    if data.empty:
        raise ValueError("The CSV contains no valid benchmark rows.")

    data["simulation_time_per_iteration"] = (
        data["wall_runtime_seconds"] / data["num_iterations"]
    )

    # Computational throughput: iterations completed per second of
    # measured wall-clock execution time.
    data["iterations_per_wall_runtime"] = (
        data["num_iterations"] / data["wall_runtime_seconds"]
    )

    # Normalize the number of iterations by the model-input runtime.
    # This represents iterations completed per unit of simulated runtime.
    data["normalized_num_iterations"] = (
        data["num_iterations"] / data["simulation_run_time"]
    )

    data.replace([np.inf, -np.inf], np.nan, inplace=True)
    data.dropna(subset=["simulation_time_per_iteration"], inplace=True)

    return data


def calculate_linear_fit(
    x: pd.Series,
    y: pd.Series,
) -> tuple[float, float, float, int]:
    """
    Calculate the linear least-squares fit y = mx + b.

    Returns:
        slope, intercept, r_squared, number_of_points
    """
    x_values = x.to_numpy(dtype=float)
    y_values = y.to_numpy(dtype=float)

    valid = np.isfinite(x_values) & np.isfinite(y_values)
    x_values = x_values[valid]
    y_values = y_values[valid]

    if len(x_values) < 2:
        raise ValueError("At least two valid data points are required.")

    if len(np.unique(x_values)) < 2:
        raise ValueError("At least two distinct x-values are required.")

    slope, intercept = np.polyfit(x_values, y_values, 1)

    predicted = slope * x_values + intercept
    residual_sum_squares = np.sum((y_values - predicted) ** 2)
    total_sum_squares = np.sum((y_values - np.mean(y_values)) ** 2)

    if total_sum_squares == 0:
        r_squared = float("nan")
    else:
        r_squared = 1.0 - (
            residual_sum_squares / total_sum_squares
        )

    return slope, intercept, r_squared, len(x_values)


def calculate_logarithmic_fit(
    x: pd.Series,
    y: pd.Series,
) -> tuple[float, float, float, int]:
    """
    Fit the logarithmic model:

        y = a * ln(x) + b

    Only positive x-values can be used.

    Returns:
        log_coefficient, intercept, r_squared, number_of_points
    """
    x_values = x.to_numpy(dtype=float)
    y_values = y.to_numpy(dtype=float)

    valid = (
        np.isfinite(x_values)
        & np.isfinite(y_values)
        & (x_values > 0)
    )

    x_values = x_values[valid]
    y_values = y_values[valid]

    if len(x_values) < 2:
        raise ValueError(
            "At least two valid points with positive x-values are required."
        )

    if len(np.unique(x_values)) < 2:
        raise ValueError(
            "At least two distinct chain lengths are required."
        )

    log_x_values = np.log(x_values)

    log_coefficient, intercept = np.polyfit(
        log_x_values,
        y_values,
        1,
    )

    predicted = log_coefficient * log_x_values + intercept

    residual_sum_squares = np.sum(
        (y_values - predicted) ** 2
    )
    total_sum_squares = np.sum(
        (y_values - np.mean(y_values)) ** 2
    )

    if total_sum_squares == 0:
        r_squared = float("nan")
    else:
        r_squared = 1.0 - (
            residual_sum_squares / total_sum_squares
        )

    return (
        log_coefficient,
        intercept,
        r_squared,
        len(x_values),
    )


def format_linear_equation(slope: float, intercept: float) -> str:
    """Format y = mx + b with a clean intercept sign."""
    return f"y = {slope:.8g}x {intercept:+.8g}"


def format_logarithmic_equation(
    log_coefficient: float,
    intercept: float,
) -> str:
    """Format y = a * ln(x) + b with a clean intercept sign."""
    return (
        f"y = {log_coefficient:.8g}ln(x) "
        f"{intercept:+.8g}"
    )


def print_length_vs_iterations(data: pd.DataFrame) -> None:
    """
    Print chain length vs iteration fits.

    A separate fit is calculated for every runtime control value.
    """
    print("=" * 72)
    print("CHAIN LENGTH VS NUMBER OF ITERATIONS")
    print("x = chain length")
    print("y = number of iterations")
    print("Controlled independently for each runtime")
    print("=" * 72)

    runtime_values = sorted(data["simulation_run_time"].unique())

    for runtime in runtime_values:
        controlled_data = data[
            np.isclose(
                data["simulation_run_time"],
                runtime,
                rtol=1e-9,
                atol=1e-12,
            )
        ]

        try:
            slope, intercept, r_squared, point_count = (
                calculate_linear_fit(
                    controlled_data["chain_length"],
                    controlled_data["num_iterations"],
                )
            )

            print(f"\nRuntime = {runtime:g}")
            print(f"  {format_linear_equation(slope, intercept)}")
            print(f"  R^2 = {r_squared:.8f}")
            print(f"  Number of data points = {point_count}")

        except ValueError as error:
            print(f"\nRuntime = {runtime:g}")
            print(f"  Could not calculate fit: {error}")


def print_runtime_vs_iterations(data: pd.DataFrame) -> None:
    """
    Print runtime vs iteration fits.

    A separate fit is calculated for every chain-length control value.
    """
    print("\n")
    print("=" * 72)
    print("RUNTIME VS NUMBER OF ITERATIONS")
    print("x = runtime input to the model")
    print("y = number of iterations")
    print("Controlled independently for each chain length")
    print("=" * 72)

    chain_lengths = sorted(data["chain_length"].unique())

    for chain_length in chain_lengths:
        controlled_data = data[
            data["chain_length"] == chain_length
        ]

        try:
            slope, intercept, r_squared, point_count = (
                calculate_linear_fit(
                    controlled_data["simulation_run_time"],
                    controlled_data["num_iterations"],
                )
            )

            print(f"\nChain length = {chain_length:g}")
            print(f"  {format_linear_equation(slope, intercept)}")
            print(f"  R^2 = {r_squared:.8f}")
            print(f"  Number of data points = {point_count}")

        except ValueError as error:
            print(f"\nChain length = {chain_length:g}")
            print(f"  Could not calculate fit: {error}")


def create_time_per_iteration_plot(
    data: pd.DataFrame,
    plot_file: Path,
) -> None:
    """
    Plot chain length vs measured simulation time per iteration.

    Every valid CSV row is displayed. However, the logarithmic fit only
    uses rows where chain_length >= 50.

    Points are color-coded by simulation_run_time.
    """
    all_x_values = data["chain_length"].to_numpy(dtype=float)
    all_y_values = data[
        "simulation_time_per_iteration"
    ].to_numpy(dtype=float)
    all_runtime_values = data[
        "simulation_run_time"
    ].to_numpy(dtype=float)

    valid = (
        np.isfinite(all_x_values)
        & np.isfinite(all_y_values)
        & np.isfinite(all_runtime_values)
    )

    all_x_values = all_x_values[valid]
    all_y_values = all_y_values[valid]
    all_runtime_values = all_runtime_values[valid]

    # Only chain lengths of at least 50 affect the logarithmic fit.
    fit_mask = all_x_values >= 50

    fit_x_values = all_x_values[fit_mask]
    fit_y_values = all_y_values[fit_mask]

    (
        log_coefficient,
        intercept,
        r_squared,
        point_count,
    ) = calculate_logarithmic_fit(
        pd.Series(fit_x_values),
        pd.Series(fit_y_values),
    )

    x_line = np.linspace(
        fit_x_values.min(),
        fit_x_values.max(),
        500,
    )
    y_line = (
        log_coefficient * np.log(x_line)
        + intercept
    )

    figure, axis = plt.subplots(figsize=(9, 6))

    scatter = axis.scatter(
        all_x_values,
        all_y_values,
        c=all_runtime_values,
        cmap="viridis",
        alpha=0.75,
    )

    axis.plot(
        x_line,
        y_line,
        linewidth=2,
        label="Logarithmic best fit",
    )

    colorbar = figure.colorbar(scatter, ax=axis)
    colorbar.set_label("Runtime input to the model")

    equation = format_logarithmic_equation(
        log_coefficient,
        intercept,
    )

    axis.text(
        0.05,
        0.95,
        (
            f"Logarithmic fit:\n"
            f"{equation}\n"
            f"$R^2$ = {r_squared:.8f}\n"
            f"Fit points = {point_count}\n"
            f"Fit uses chain length >= 50"
        ),
        transform=axis.transAxes,
        verticalalignment="top",
        bbox={
            "boxstyle": "round",
            "facecolor": "white",
            "alpha": 0.85,
        },
    )

    axis.set_title(
        "Chain Length vs Measured Simulation Time per Iteration\n"
        "Logarithmic Fit Uses Chain Lengths of at Least 50"
    )
    axis.set_xlabel("Chain length")
    axis.set_ylabel(
        "Measured simulation time per iteration (seconds)"
    )
    axis.grid(True, alpha=0.3)
    axis.legend()

    figure.tight_layout()

    if plot_file.parent != Path("."):
        plot_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    figure.savefig(
        plot_file,
        dpi=300,
        bbox_inches="tight",
    )

    print("\n")
    print("=" * 72)
    print("CHAIN LENGTH VS SIMULATION TIME PER ITERATION")
    print("All valid rows are displayed")
    print("Logarithmic fit only uses chain length >= 50")
    print("=" * 72)
    print(f"  Logarithmic equation: {equation}")
    print(f"  R^2 = {r_squared:.8f}")
    print(f"  Number of fit data points = {point_count}")
    print(f"  Plot saved to: {plot_file.resolve()}")

    plt.show()



def create_normalized_iterations_plot(
    data: pd.DataFrame,
    plot_file: Path,
) -> None:
    """
    Plot chain length vs normalized number of iterations.

    Normalized iterations are calculated as:

        num_iterations / simulation_run_time

    No runtime control is applied. Every valid CSV row is included.
    Points are color-coded by simulation_run_time.
    """
    x_values = data["chain_length"].to_numpy(dtype=float)
    y_values = data[
        "normalized_num_iterations"
    ].to_numpy(dtype=float)
    runtime_values = data[
        "simulation_run_time"
    ].to_numpy(dtype=float)

    valid = (
        np.isfinite(x_values)
        & np.isfinite(y_values)
        & np.isfinite(runtime_values)
    )

    x_values = x_values[valid]
    y_values = y_values[valid]
    runtime_values = runtime_values[valid]

    if len(x_values) < 2:
        raise ValueError(
            "At least two valid points are required for the normalized plot."
        )

    slope, intercept, r_squared, point_count = (
        calculate_linear_fit(
            pd.Series(x_values),
            pd.Series(y_values),
        )
    )

    x_line = np.linspace(
        x_values.min(),
        x_values.max(),
        500,
    )
    y_line = slope * x_line + intercept

    figure, axis = plt.subplots(figsize=(9, 6))

    scatter = axis.scatter(
        x_values,
        y_values,
        c=runtime_values,
        cmap="viridis",
        alpha=0.75,
    )

    axis.plot(
        x_line,
        y_line,
        linewidth=2,
        label="Linear best fit",
    )

    colorbar = figure.colorbar(scatter, ax=axis)
    colorbar.set_label("Runtime input to the model")

    equation = format_linear_equation(
        slope,
        intercept,
    )

    axis.text(
        0.05,
        0.95,
        (
            f"Linear fit:\n"
            f"{equation}\n"
            f"$R^2$ = {r_squared:.8f}\n"
            f"Points = {point_count}"
        ),
        transform=axis.transAxes,
        verticalalignment="top",
        bbox={
            "boxstyle": "round",
            "facecolor": "white",
            "alpha": 0.85,
        },
    )

    axis.set_title(
        "Chain Length vs Normalized Number of Iterations\n"
        "Points Colored by Runtime"
    )
    axis.set_xlabel("Chain length")
    axis.set_ylabel(
        "Number of iterations / runtime"
    )
    axis.grid(True, alpha=0.3)
    axis.legend()

    figure.tight_layout()

    if plot_file.parent != Path("."):
        plot_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    figure.savefig(
        plot_file,
        dpi=300,
        bbox_inches="tight",
    )

    print("\n")
    print("=" * 72)
    print("CHAIN LENGTH VS NORMALIZED NUMBER OF ITERATIONS")
    print("Normalized iterations = num_iterations / runtime")
    print("No runtime control: all valid rows are included")
    print("=" * 72)
    print(f"  Linear equation: {equation}")
    print(f"  R^2 = {r_squared:.8f}")
    print(f"  Number of data points = {point_count}")
    print(f"  Plot saved to: {plot_file.resolve()}")

    plt.show()


def create_wall_clock_per_iteration_plot(
    data: pd.DataFrame,
    plot_file: Path,
) -> None:
    """
    Plot chain length vs measured wall-clock runtime per iteration.

    x = chain_length
    y = wall_runtime_seconds / num_iterations

    Every valid benchmark row is displayed. Points are color-coded by the
    model-input runtime, simulation_run_time.
    """
    x_values = data["chain_length"].to_numpy(dtype=float)
    y_values = data[
        "simulation_time_per_iteration"
    ].to_numpy(dtype=float)
    runtime_values = data[
        "simulation_run_time"
    ].to_numpy(dtype=float)

    valid = (
        np.isfinite(x_values)
        & np.isfinite(y_values)
        & np.isfinite(runtime_values)
        & (y_values > 0)
    )

    x_values = x_values[valid]
    y_values = y_values[valid]
    runtime_values = runtime_values[valid]

    if len(x_values) < 2:
        raise ValueError(
            "At least two valid points are required for the "
            "wall-clock-per-iteration plot."
        )

    figure, axis = plt.subplots(figsize=(9, 6))

    scatter = axis.scatter(
        x_values,
        y_values,
        c=runtime_values,
        cmap="viridis",
        alpha=0.75,
    )

    colorbar = figure.colorbar(scatter, ax=axis)
    colorbar.set_label("Runtime input to the model")

    axis.set_title(
        "Chain Length vs Wall-Clock Time per Iteration\n"
        "Points Colored by Runtime"
    )
    axis.set_xlabel("Chain length")
    axis.set_ylabel(
        "Measured wall-clock runtime / number of iterations (seconds)"
    )
    axis.grid(True, alpha=0.3)

    # Use a logarithmic y-axis only when the measured values span
    # at least one order of magnitude.
    if y_values.max() / y_values.min() >= 10:
        axis.set_yscale("log")

    figure.tight_layout()

    if plot_file.parent != Path("."):
        plot_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    figure.savefig(
        plot_file,
        dpi=300,
        bbox_inches="tight",
    )

    print("\n")
    print("=" * 72)
    print("CHAIN LENGTH VS WALL-CLOCK TIME PER ITERATION")
    print("x = chain length")
    print("y = wall_runtime_seconds / num_iterations")
    print("Points are color-coded by model-input runtime")
    print("=" * 72)
    print(f"  Number of data points = {len(x_values)}")
    print(f"  Plot saved to: {plot_file.resolve()}")

    plt.show()



def create_iterations_per_wall_runtime_plot(
    data: pd.DataFrame,
    plot_file: Path,
) -> None:
    """
    Plot chain length vs iterations completed per measured wall-clock second.

    x = chain_length
    y = num_iterations / wall_runtime_seconds

    Every valid benchmark row is displayed. Points are color-coded by the
    model-input runtime, simulation_run_time.
    """
    x_values = data["chain_length"].to_numpy(dtype=float)
    y_values = data[
        "iterations_per_wall_runtime"
    ].to_numpy(dtype=float)
    runtime_values = data[
        "simulation_run_time"
    ].to_numpy(dtype=float)

    valid = (
        np.isfinite(x_values)
        & np.isfinite(y_values)
        & np.isfinite(runtime_values)
        & (y_values > 0)
    )

    x_values = x_values[valid]
    y_values = y_values[valid]
    runtime_values = runtime_values[valid]

    if len(x_values) < 2:
        raise ValueError(
            "At least two valid points are required for the "
            "iterations-per-wall-runtime plot."
        )

    figure, axis = plt.subplots(figsize=(9, 6))

    scatter = axis.scatter(
        x_values,
        y_values,
        c=runtime_values,
        cmap="viridis",
        alpha=0.75,
    )

    colorbar = figure.colorbar(scatter, ax=axis)
    colorbar.set_label("Runtime input to the model")

    axis.set_title(
        "Chain Length vs Iterations per Measured Runtime\n"
        "Points Colored by Runtime"
    )
    axis.set_xlabel("Chain length")
    axis.set_ylabel(
        "Number of iterations / measured wall-clock runtime "
        "(iterations per second)"
    )
    axis.grid(True, alpha=0.3)

    if y_values.max() / y_values.min() >= 10:
        axis.set_yscale("log")

    figure.tight_layout()

    if plot_file.parent != Path("."):
        plot_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    figure.savefig(
        plot_file,
        dpi=300,
        bbox_inches="tight",
    )

    print("\n")
    print("=" * 72)
    print("CHAIN LENGTH VS ITERATIONS PER MEASURED RUNTIME")
    print("x = chain length")
    print("y = num_iterations / wall_runtime_seconds")
    print("Points are color-coded by model-input runtime")
    print("=" * 72)
    print(f"  Number of data points = {len(x_values)}")
    print(f"  Plot saved to: {plot_file.resolve()}")

    plt.show()


def parse_arguments() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Print controlled benchmark fits and plot an uncontrolled "
            "logarithmic time-per-iteration fit."
        )
    )

    parser.add_argument(
        "csv_file",
        type=Path,
        help="Path to the benchmark CSV file.",
    )

    parser.add_argument(
        "--plot-file",
        type=Path,
        default=Path(
            "plots/length_vs_simulation_time_per_iteration.png"
        ),
        help=(
            "Output path for the logarithmic-fit graph. "
            "Default: plots/length_vs_simulation_time_per_iteration.png"
        ),
    )

    parser.add_argument(
        "--normalized-plot-file",
        type=Path,
        default=Path(
            "plots/length_vs_normalized_num_iterations.png"
        ),
        help=(
            "Output path for the normalized-iterations graph. "
            "Default: plots/length_vs_normalized_num_iterations.png"
        ),
    )

    parser.add_argument(
        "--wall-clock-plot-file",
        type=Path,
        default=Path(
            "plots/chain_length_vs_wall_clock_time_per_iteration.png"
        ),
        help=(
            "Output path for chain length vs wall-clock time per iteration. "
            "Default: plots/chain_length_vs_wall_clock_time_per_iteration.png"
        ),
    )

    parser.add_argument(
        "--iterations-per-wall-runtime-plot-file",
        type=Path,
        default=Path(
            "plots/chain_length_vs_iterations_per_wall_runtime.png"
        ),
        help=(
            "Output path for chain length vs iterations per measured "
            "wall-clock runtime. Default: "
            "plots/chain_length_vs_iterations_per_wall_runtime.png"
        ),
    )

    return parser.parse_args()


def main() -> None:
    args = parse_arguments()
    data = load_data(args.csv_file)

    print_length_vs_iterations(data)
    print_runtime_vs_iterations(data)
    create_time_per_iteration_plot(data, args.plot_file)
    create_normalized_iterations_plot(
        data,
        args.normalized_plot_file,
    )
    create_wall_clock_per_iteration_plot(
        data,
        args.wall_clock_plot_file,
    )
    create_iterations_per_wall_runtime_plot(
        data,
        args.iterations_per_wall_runtime_plot_file,
    )


if __name__ == "__main__":
    main()
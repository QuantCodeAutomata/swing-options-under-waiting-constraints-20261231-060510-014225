"""Table 5: exponential waiting time, comparison with Table 4 and Figure 1.

Run with ``python -m exp.exp2`` after ``python -m exp.exp1``.
"""

import argparse
import logging

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config, contract
from src.convergence import (
    RESULTS_DIR,
    convergence_orders,
    plot_convergence,
    value_table,
)


def waiting_days_table() -> pd.DataFrame:
    """Waiting times of Figure 1 in days, computed and reported."""
    amounts = np.asarray(config.FIGURE1_AMOUNTS)
    rows = {"a": amounts}
    for name, waiting, paper in (
        ("tau1", contract.waiting_polynomial, config.FIGURE1_DAYS_TAU1),
        ("tau2", contract.waiting_exponential, config.FIGURE1_DAYS_TAU2),
    ):
        rows[f"{name}_days"] = waiting(amounts) * config.DAYS_PER_YEAR
        rows[f"{name}_paper"] = paper
    return pd.DataFrame(rows)


def plot_waiting_times() -> None:
    """Figure 1: the two waiting-time functions in days."""
    amounts = np.linspace(0.0, config.L_UPPER, 200)
    figure, axis = plt.subplots(figsize=(6, 3.8))
    for label, waiting in (
        (r"polynomial $\tau_1$", contract.waiting_polynomial),
        (r"exponential $\tau_2$", contract.waiting_exponential),
    ):
        axis.plot(amounts, waiting(amounts) * config.DAYS_PER_YEAR, label=label)
    axis.set_xlabel("exercise amount a [MWh]")
    axis.set_ylabel("waiting time [days]")
    axis.set_title("Waiting-time functions (Figure 1)")
    axis.legend()
    figure.tight_layout()
    figure.savefig(RESULTS_DIR / "exp2_figure1_waiting_times.png", dpi=150)
    plt.close(figure)


def main() -> None:
    """Price the contract under ``tau_2`` and compare with ``tau_1``."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--steps", type=int, nargs="+", default=config.TIME_STEPS,
        choices=config.TIME_STEPS, help="refinement levels N",
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    RESULTS_DIR.mkdir(exist_ok=True)
    waiting_days_table().to_csv(
        RESULTS_DIR / "exp2_waiting_times.csv", index=False, float_format="%.4f"
    )
    plot_waiting_times()

    table = value_table(
        contract.waiting_exponential, tuple(args.steps), config.TABLE5_PAPER,
        RESULTS_DIR / "exp2_table5.csv",
    )
    print(table.pivot(index="N", columns=["x", "y"], values="value").round(4))
    if len(args.steps) > 1:
        convergence_orders(table).to_csv(
            RESULTS_DIR / "exp2_convergence.csv", index=False, float_format="%.6f"
        )
        plot_convergence(
            table, "Exponential waiting time (case 2)",
            RESULTS_DIR / "exp2_convergence.png",
        )

    polynomial_path = RESULTS_DIR / "exp1_table4.csv"
    if not polynomial_path.exists():
        raise FileNotFoundError("run `python -m exp.exp1` before the comparison")
    keys = ["N", "x", "y"]
    merged = table.merge(
        pd.read_csv(polynomial_path), on=keys, suffixes=("_tau2", "_tau1")
    )
    if len(merged) != len(table):
        raise ValueError("exp1 does not cover all requested refinement levels")
    merged["premium"] = merged["value_tau2"] - merged["value_tau1"]
    merged["premium_paper"] = merged["paper_tau2"] - merged["paper_tau1"]
    columns = keys + ["value_tau1", "value_tau2", "premium", "premium_paper"]
    merged[columns].to_csv(
        RESULTS_DIR / "exp2_comparison.csv", index=False, float_format="%.6f"
    )
    print(merged[columns].round(4).to_string(index=False))


if __name__ == "__main__":
    main()

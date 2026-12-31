"""Figure 2 and Table 6: distribution of the optimal exercise amounts.

Run with ``python -m exp.exp3``. ``--steps`` and ``--paths`` change the time
grid and the number of simulated paths; the time-grid check is selected with
``--check`` and the amount-step check of the linear and quadratic cases with
``--step-check``.
"""

import argparse
import logging
import resource

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data.generate_synthetic import simulate_paths
from src import config, contract
from src.convergence import RESULTS_DIR
from src.solver import solve_swing
from src.strategy import StrategyStatistics, trace_strategy

LOGGER = logging.getLogger(__name__)
NAMES = {1: "linear", 2: "quadratic", 3: "cubic"}

Case = tuple[int, float, float, float]  # (i, beta, lambda, M)


def figure2_cases() -> list[Case]:
    """The 3 x 3 grid of Figure 2."""
    return [
        (power, beta, lam, config.FIGURE2_VOLUME_CAP)
        for beta, lam in config.STRATEGY_SPIKES
        for power in config.STRATEGY_POWERS
    ]


def table6_cases() -> list[Case]:
    """Cubic waiting time over the volume caps of Table 6."""
    return [
        (3, beta, lam, cap)
        for beta, lam in config.TABLE6_SPIKES
        for cap in config.TABLE6_VOLUME_CAPS
    ]


def run_case(
    case: Case, n_steps: int, n_paths: int
) -> tuple[StrategyStatistics, float]:
    """Solve one parameter set, trace its strategy and return ``V_0^0`` too.

    Args:
        case: ``(i, beta, lambda, M)``.
        n_steps: time steps ``N``.
        n_paths: simulated paths.
    """
    power, beta, lam, cap = case
    waiting = contract.waiting_power(power)
    paths = simulate_paths(
        n_steps, n_paths, config.STRATEGY_STATE, beta, lam, config.SEED
    )
    solution = solve_swing(
        waiting, n_steps, volume_cap=cap, beta=beta, lam=lam,
        query_states=(config.STRATEGY_STATE,), paths=paths,
    )
    statistics = trace_strategy(solution, paths, waiting, cap)
    LOGGER.info(
        "case %s N=%d: interior %.1f%%, value %.3f, simulated %.3f, %.0f s, "
        "peak %.2f GB",
        case, n_steps, statistics.interior_share, solution.values[0],
        statistics.value_estimate, solution.seconds,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2,
    )
    return statistics, float(solution.values[0])


def summary_row(
    case: Case, n_steps: int, statistics: StrategyStatistics, value: float
) -> dict:
    """Aggregate metrics of one case next to the values reported in the paper."""
    power, beta, lam, cap = case
    if power == 3 and (cap, beta) in config.TABLE6_PAPER:
        table6 = config.TABLE6_PAPER[cap, beta]
    else:
        table6 = np.nan
    text = (
        config.INTERIOR_TEXT_PAPER.get((beta, power), np.nan)
        if cap == config.FIGURE2_VOLUME_CAP else np.nan
    )
    figure2 = cap == config.FIGURE2_VOLUME_CAP
    lower = config.FIGURE2_LOWER_PAPER.get((beta, power), np.nan)
    upper = config.FIGURE2_UPPER_PAPER.get((beta, power), np.nan)
    return {
        "waiting": NAMES[power], "i": power, "beta": beta, "lambda": lam, "M": cap,
        "N": n_steps, "paths": config.STRATEGY_PATHS,
        "interior_share": statistics.interior_share,
        "interior_se": statistics.interior_standard_error,
        "paper_text": text, "paper_table6": table6,
        "share_lower": statistics.shares[0],
        "paper_share_lower": lower if figure2 else np.nan,
        "share_upper": statistics.shares[-1],
        "paper_share_upper": upper if figure2 else np.nan,
        "exercises_per_path": statistics.exercises_per_path,
        "volume_per_path": statistics.volume_per_path,
        "value_chebyshev": value,
        "value_simulated": statistics.value_estimate,
        "value_simulated_se": statistics.value_standard_error,
    }


def share_rows(case: Case, n_steps: int, statistics: StrategyStatistics) -> list[dict]:
    """One row per exercise amount of one case."""
    power, beta, lam, cap = case
    return [
        {
            "waiting": NAMES[power], "i": power, "beta": beta, "lambda": lam,
            "M": cap, "N": n_steps, "amount": amount, "share": share,
        }
        for amount, share in zip(statistics.amounts, statistics.shares)
    ]


def run_cases(cases: list[Case], n_steps: int, n_paths: int, stem: str) -> None:
    """Run the cases and rewrite ``<stem>_summary.csv`` / ``_shares.csv``."""
    summaries: list[dict] = []
    shares: list[dict] = []
    for case in cases:
        statistics, value = run_case(case, n_steps, n_paths)
        row = summary_row(case, n_steps, statistics, value)
        row["paths"] = n_paths
        summaries.append(row)
        shares.extend(share_rows(case, n_steps, statistics))
        pd.DataFrame(summaries).to_csv(
            RESULTS_DIR / f"{stem}_summary.csv", index=False, float_format="%.4f"
        )
        pd.DataFrame(shares).to_csv(
            RESULTS_DIR / f"{stem}_shares.csv", index=False, float_format="%.4f"
        )


def plot_figure2(shares: pd.DataFrame) -> None:
    """Bar charts of the shares, one panel per waiting function and spike pair."""
    spikes = config.STRATEGY_SPIKES
    powers = config.STRATEGY_POWERS
    figure, axes = plt.subplots(
        len(powers), len(spikes), figsize=(12, 9), sharex=True, sharey=True
    )
    for row, power in enumerate(powers):
        for column, (beta, lam) in enumerate(spikes):
            panel = shares[
                (shares["i"] == power) & (shares["beta"] == beta)
                & (shares["M"] == config.FIGURE2_VOLUME_CAP)
            ]
            axis = axes[row, column]
            axis.bar(panel["amount"], panel["share"], width=0.4, label="share")
            axis.set_title(
                f"{NAMES[power]}, $\\beta$={beta:g}, $\\lambda$={lam:g}"
            )
            axis.set_xticks(panel["amount"])
            if column == 0:
                axis.set_ylabel("share of exercises [%]")
            if row == len(powers) - 1:
                axis.set_xlabel("exercise amount a [MWh]")
    figure.suptitle("Optimal exercise amounts, M = 48, (x, y) = (80, 0) (Figure 2)")
    figure.tight_layout()
    figure.savefig(RESULTS_DIR / "exp3_figure2.png", dpi=150)
    plt.close(figure)


def main() -> None:
    """Run the Figure 2 and Table 6 cases, or the time-grid check."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=None, help="time steps N")
    parser.add_argument("--paths", type=int, default=config.STRATEGY_PATHS)
    parser.add_argument(
        "--check", action="store_true",
        help="the Figure 2 cases of the base spikes on the finer time grid",
    )
    parser.add_argument(
        "--step-check", action="store_true",
        help="linear and quadratic cases of the base spikes with a unit amount step",
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    RESULTS_DIR.mkdir(exist_ok=True)

    if args.check:
        base = config.STRATEGY_SPIKES[0]
        cases = [case for case in figure2_cases() if case[1:3] == base]
        n_steps = args.steps or config.STRATEGY_TIME_STEPS_CHECK
        run_cases(cases, n_steps, args.paths, "exp3_check")
        return

    n_steps = args.steps or config.STRATEGY_TIME_STEPS
    if args.step_check:
        config.DELTA_Z = config.STRATEGY_DELTA_Z_CHECK
        beta, lam = config.STRATEGY_SPIKES[0]
        cases = [
            (power, beta, lam, config.FIGURE2_VOLUME_CAP)
            for power in config.STRATEGY_POWERS_DELTA_Z_CHECK
        ]
        run_cases(cases, n_steps, args.paths, "exp3_step_check")
        return

    cases = figure2_cases()
    cases += [case for case in table6_cases() if case not in cases]
    run_cases(cases, n_steps, args.paths, "exp3")
    plot_figure2(pd.read_csv(RESULTS_DIR / "exp3_shares.csv"))
    summary = pd.read_csv(RESULTS_DIR / "exp3_summary.csv")
    table6 = summary[summary["paper_table6"].notna()]
    columns = ["M", "beta", "lambda", "interior_share", "interior_se", "paper_table6"]
    table6[columns].sort_values(["beta", "M"]).to_csv(
        RESULTS_DIR / "exp3_table6.csv", index=False, float_format="%.4f"
    )


if __name__ == "__main__":
    main()

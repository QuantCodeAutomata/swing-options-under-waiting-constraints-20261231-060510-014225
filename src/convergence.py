"""Option values under time refinement (Tables 4 and 5) and their comparison."""

import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config, contract
from src.solver import solve_swing

LOGGER = logging.getLogger(__name__)
RESULTS_DIR = Path(__file__).resolve().parents[1] / "results"


def state_label(state: tuple[float, float]) -> str:
    """Column label of an initial state ``(x, y)``."""
    return f"x{state[0]:g}_y{state[1]:g}"


def value_table(
    waiting: contract.WaitingTime,
    time_steps: tuple[int, ...],
    paper: tuple[tuple[float, ...], ...],
    path: Path,
) -> pd.DataFrame:
    """Solve for every ``N`` and state; one row per ``(N, state)``.

    The table is written to ``path`` after every solve, so finished refinement
    levels survive an interrupted run.

    Args:
        waiting: waiting-time function.
        time_steps: refinement levels ``N``.
        paper: reported values, rows as ``config.TIME_STEPS`` and columns as
            ``config.QUERY_STATES``.
        path: output CSV.

    Returns:
        Columns ``N, x, y, value, paper, difference, seconds``.
    """
    if not time_steps:
        raise ValueError("no refinement level requested")
    rows: list[dict] = []
    for n_steps in time_steps:
        solution = solve_swing(waiting, n_steps)
        reference = paper[config.TIME_STEPS.index(n_steps)]
        for state, value, target in zip(config.QUERY_STATES, solution.values, reference):
            rows.append({
                "N": n_steps, "x": state[0], "y": state[1], "value": value,
                "paper": target, "difference": value - target,
                "seconds": round(solution.seconds, 1),
            })
        LOGGER.info("N=%d values %s", n_steps, np.round(solution.values, 4))
        pd.DataFrame(rows).to_csv(path, index=False, float_format="%.6f")
    return pd.DataFrame(rows)


def convergence_orders(table: pd.DataFrame) -> pd.DataFrame:
    """Observed order ``log2(d_N / d_2N)`` and Richardson limit per state.

    Args:
        table: output of :func:`value_table` with doubling ``N``.

    Returns:
        Columns ``x, y, N, increment, order, richardson_limit``; ``increment`` is
        ``V_N - V_{N/2}`` and the limit assumes first-order convergence.
    """
    rows: list[dict] = []
    for (x, y), group in table.groupby(["x", "y"], sort=False):
        group = group.sort_values("N")
        steps = group["N"].to_numpy()
        if np.any(steps[1:] != 2 * steps[:-1]):
            raise ValueError("convergence orders need doubling refinement levels")
        increments = np.diff(group["value"].to_numpy())
        for i, increment in enumerate(increments):
            previous = increments[i - 1] if i else np.nan
            order = np.log2(previous / increment) if i and increment > 0 < previous else np.nan
            rows.append({
                "x": x, "y": y, "N": steps[i + 1], "increment": increment,
                "order": order,
                "richardson_limit": group["value"].iloc[i + 1] + increment,
            })
    return pd.DataFrame(rows)


def plot_convergence(table: pd.DataFrame, title: str, path: Path) -> None:
    """Values against ``N`` with the reported values, one panel per state.

    Args:
        table: output of :func:`value_table`.
        title: figure title.
        path: output PNG.
    """
    groups = list(table.groupby(["x", "y"], sort=False))
    figure, axes = plt.subplots(1, len(groups), figsize=(4.2 * len(groups), 3.6))
    for axis, ((x, y), group) in zip(np.atleast_1d(axes), groups):
        axis.plot(group["N"], group["value"], "o-", label="this implementation")
        axis.plot(group["N"], group["paper"], "x--", markersize=9, label="paper")
        axis.set_xscale("log", base=2)
        axis.set_xticks(group["N"], labels=[str(n) for n in group["N"]])
        axis.set_title(f"x = {x:g}, y = {y:g}")
        axis.set_xlabel("time steps N")
        axis.set_ylabel("option value $V_0^0$")
        axis.legend()
    figure.suptitle(title)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)

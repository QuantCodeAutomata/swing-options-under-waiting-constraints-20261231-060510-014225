"""Tracing of the optimal exercise strategy along simulated price paths.

The paper traces the optimal strategy back from the results of Algorithm 1 but
does not specify the procedure. Here ``(X, Y)`` is simulated exactly on the time
grid (``data.generate_synthetic``), the backward recursion records the maximising decision at every path
state, and a forward pass follows these decisions from ``(z, t) = (0, 0)``.
"""

from typing import NamedTuple

import numpy as np

from src import config, contract
from src.solver import SwingSolution


class StrategyStatistics(NamedTuple):
    """Exercise decisions pooled over all paths.

    Attributes:
        amounts: exercise amounts ``a`` in MWh.
        counts: number of decisions per amount.
        shares: ``counts`` in percent of all exercise decisions.
        interior_share: percent of decisions with ``L_lower < a < L_upper``.
        interior_standard_error: Monte Carlo standard error of the interior share.
        exercises_per_path: mean number of exercises.
        volume_per_path: mean exercised volume in MWh.
        value_estimate: mean discounted payoff of the traced strategy.
        value_standard_error: its Monte Carlo standard error.
    """

    amounts: np.ndarray
    counts: np.ndarray
    shares: np.ndarray
    interior_share: float
    interior_standard_error: float
    exercises_per_path: float
    volume_per_path: float
    value_estimate: float
    value_standard_error: float


def trace_strategy(
    solution: SwingSolution,
    paths: tuple[np.ndarray, np.ndarray],
    waiting: contract.WaitingTime,
    volume_cap: float,
) -> StrategyStatistics:
    """Follow the recorded optimal decisions forward in time on every path.

    After exercising ``a`` at ``t_n`` the next decision is taken at the first
    grid time not earlier than ``t_n + tau(a)``. At maturity ``phi(z)`` is bought
    if the spot exceeds the strike.

    Args:
        solution: solve with recorded decisions.
        paths: the ``(x, y)`` arrays used in that solve.
        waiting: waiting-time function of that solve.
        volume_cap: global cap ``M`` of that solve.
    """
    if solution.decisions is None:
        raise ValueError("the solution holds no decisions; solve with paths")
    path_x, path_y = paths
    n_steps, n_paths = len(path_x) - 1, path_x.shape[1]
    dt = config.MATURITY / n_steps
    cap_units = contract.to_units(volume_cap)
    lowest = contract.to_units(config.L_LOWER)
    highest = contract.to_units(config.L_UPPER)

    wait_steps = np.zeros(highest + 1, dtype=np.int64)
    for units in range(lowest, highest + 1):
        lag, theta = contract.lag_steps(float(waiting(units * config.DELTA_Z)), dt)
        wait_steps[units] = lag + (theta > 0)
    position_of = np.full(cap_units + 1, -1)
    position_of[solution.levels] = np.arange(len(solution.levels))

    level = np.zeros(n_paths, dtype=np.int64)
    next_decision = np.zeros(n_paths, dtype=np.int64)
    counts = np.zeros((n_paths, highest + 1), dtype=np.int64)
    payoff = np.zeros(n_paths)

    for n in range(n_steps + 1):
        active = np.flatnonzero((next_decision == n) & (position_of[level] >= 0))
        if active.size == 0:
            continue
        spread = path_x[n, active] + path_y[n, active] - config.STRIKE
        if n < n_steps:
            units = solution.decisions[n, position_of[level[active]], active].astype(int)
        else:
            phi_units = np.clip(cap_units - level[active], 0, highest)
            units = np.where((spread > 0) & (phi_units >= lowest), phi_units, 0)
        exercised = units > 0
        chosen, amount_units = active[exercised], units[exercised]
        counts[chosen, amount_units] += 1
        payoff[chosen] += (
            np.exp(-config.RATE * n * dt)
            * amount_units * config.DELTA_Z * spread[exercised]
        )
        level[chosen] += amount_units
        next_decision[chosen] = n + wait_steps[amount_units]
        next_decision[active[~exercised]] = n + 1

    return _summarise(counts[:, lowest:], payoff)


def _summarise(per_path: np.ndarray, payoff: np.ndarray) -> StrategyStatistics:
    """Pool the per-path counts of amounts ``L_lower, ..., L_upper``."""
    n_paths = len(per_path)
    amounts = config.L_LOWER + config.DELTA_Z * np.arange(per_path.shape[1])
    counts = per_path.sum(axis=0)
    total = counts.sum()
    if total == 0:
        raise ValueError("no exercise on any path")
    interior = per_path[:, 1:-1].sum(axis=1)
    decisions = per_path.sum(axis=1)
    share = interior.sum() / total
    # delta-method standard error of the ratio of path means
    residual = interior - share * decisions
    error = residual.std(ddof=1) / np.sqrt(n_paths) / decisions.mean() if n_paths > 1 else np.nan
    return StrategyStatistics(
        amounts=amounts,
        counts=counts,
        shares=100.0 * counts / total,
        interior_share=float(100.0 * share),
        interior_standard_error=float(100.0 * error),
        exercises_per_path=float(decisions.mean()),
        volume_per_path=float((per_path @ amounts).mean()),
        value_estimate=float(payoff.mean()),
        value_standard_error=float(payoff.std(ddof=1) / np.sqrt(n_paths))
        if n_paths > 1 else float("nan"),
    )

"""Long-run average exercised volume ``R(a) = a / tau(a)`` (Section 5)."""

import numpy as np
from scipy.optimize import brentq

from src import config, contract


def volume_rate(waiting: contract.WaitingTime, amount: np.ndarray) -> np.ndarray:
    """``a / tau(a)`` in MWh per year.

    Args:
        waiting: waiting-time function in years.
        amount: exercise amounts in MWh.
    """
    return np.asarray(amount, dtype=float) / waiting(amount)


def stationarity_gap(
    waiting: contract.WaitingTime, amount: float, step: float = 1e-6
) -> float:
    """``a tau'(a) - tau(a)`` in years, zero at an interior maximiser of ``R``.

    Args:
        waiting: waiting-time function in years.
        amount: exercise amount in MWh.
        step: step of the central difference for ``tau'``.
    """
    slope = (waiting(amount + step) - waiting(amount - step)) / (2 * step)
    return float(amount * slope - waiting(amount))


def maximise_rate(
    waiting: contract.WaitingTime,
    lower: float = config.L_LOWER,
    upper: float = config.L_UPPER,
    points: int = config.RATE_GRID_POINTS,
) -> dict[str, float]:
    """Maximiser ``a*`` and maximum ``R*`` of ``R`` on ``[lower, upper]``.

    An interior maximiser found on the grid is refined as the root of
    ``a tau'(a) = tau(a)``.

    Args:
        waiting: waiting-time function in years.
        lower: smallest amount.
        upper: largest amount.
        points: grid points.

    Returns:
        ``a_star``, ``rate_star``, ``rate_min`` and ``interior`` (0 or 1). For a
        constant ratio ``a_star`` is NaN.
    """
    grid = np.linspace(lower, upper, points)
    rates = volume_rate(waiting, grid)
    best = int(np.argmax(rates))
    result = {"rate_star": float(rates[best]), "rate_min": float(rates.min())}
    if np.ptp(rates) <= 1e-9 * rates[best]:
        return {"a_star": float("nan"), "interior": 0.0, **result}
    if best in (0, points - 1):
        return {"a_star": float(grid[best]), "interior": 0.0, **result}
    root = brentq(
        lambda a: stationarity_gap(waiting, a), grid[best - 1], grid[best + 1]
    )
    result["rate_star"] = float(volume_rate(waiting, root))
    return {"a_star": float(root), "interior": 1.0, **result}


def maximal_volume(waiting: contract.WaitingTime, horizon: float) -> float:
    """Exact maximum of ``sum a_i`` on ``[0, T]`` without a global cap.

    Knapsack over volume units: ``w(v)`` is the smallest total waiting time of
    exercises adding up to ``v``; the last exercise needs no waiting.

    Args:
        waiting: waiting-time function in years.
        horizon: maturity ``T`` in years.
    """
    units = np.arange(
        contract.to_units(config.L_LOWER), contract.to_units(config.L_UPPER) + 1
    )
    taus = waiting(units * config.DELTA_Z)
    limit = int(horizon * np.max(units / taus)) + units[-1] + 1
    needed = np.full(limit + 1, np.inf)
    needed[0] = 0.0
    for volume in range(units[0], limit + 1):
        usable = units <= volume
        needed[volume] = np.min(needed[volume - units[usable]] + taus[usable])
    feasible = np.flatnonzero(needed <= horizon * (1 + 1e-12))
    return float((feasible[-1] + units[-1]) * config.DELTA_Z)


def repeated_volume(
    waiting: contract.WaitingTime, amount: float, horizon: float
) -> float:
    """``a (1 + floor(T / tau(a)))``: exercise ``a`` at ``0, tau(a), 2 tau(a), ...``.

    Args:
        waiting: waiting-time function in years.
        amount: repeated amount in MWh.
        horizon: maturity ``T`` in years.
    """
    return float(amount * (1 + np.floor(horizon / waiting(amount) + 1e-12)))

"""Swing contract: waiting-time functions, admissible amounts and time lags."""

from typing import Callable

import numpy as np

from src import config

WaitingTime = Callable[[np.ndarray], np.ndarray]


def waiting_polynomial(amount: np.ndarray) -> np.ndarray:
    """``tau_1(a) = ((a/6)^2 + a) / 365`` in years (Section 5, case 1).

    Args:
        amount: exercised amount ``a`` in MWh.
    """
    amount = np.asarray(amount, dtype=float)
    return ((amount / 6.0) ** 2 + amount) / config.DAYS_PER_YEAR


def waiting_exponential(amount: np.ndarray) -> np.ndarray:
    """``tau_2(a) = 6 (1 - exp(-a/2)) / 365`` in years (Section 5, case 2).

    Args:
        amount: exercised amount ``a`` in MWh.
    """
    amount = np.asarray(amount, dtype=float)
    return 6.0 * -np.expm1(-0.5 * amount) / config.DAYS_PER_YEAR


def waiting_power(power: int) -> WaitingTime:
    """``tau_i(a) = (2 + 4 ((a-2)/4)^i) / 365`` of the strategy study, eq. (5.61).

    Args:
        power: exponent ``i`` (1 linear, 2 quadratic, 3 cubic).
    """
    if power < 1:
        raise ValueError("the exponent must be a positive integer")

    def waiting(amount: np.ndarray) -> np.ndarray:
        amount = np.asarray(amount, dtype=float)
        return (2.0 + 4.0 * ((amount - 2.0) / 4.0) ** power) / config.DAYS_PER_YEAR

    return waiting


def to_units(volume: float) -> int:
    """Number of volume steps ``dz`` in ``volume``; it must be a multiple of ``dz``.

    Args:
        volume: volume in MWh.
    """
    units = volume / config.DELTA_Z
    if units < 0 or abs(units - round(units)) > 1e-9:
        raise ValueError(f"volume {volume} is not a multiple of dz={config.DELTA_Z}")
    return int(round(units))


def admissible_units(level: int, cap_units: int) -> range:
    """Amounts ``a_m = m dz`` in ``A_dz(z_l)``, as multiples ``m`` of ``dz``.

    Args:
        level: volume level ``l`` (exercised volume ``z_l = l dz``).
        cap_units: global cap ``M`` in units of ``dz``.
    """
    upper = min(to_units(config.L_UPPER), cap_units - level)
    return range(to_units(config.L_LOWER), upper + 1)


def terminal_volume(level: int, cap_units: int) -> float:
    """``phi(z_l)``: volume bought at maturity when the payoff is positive.

    Args:
        level: volume level ``l``.
        cap_units: global cap ``M`` in units of ``dz``.
    """
    units = admissible_units(level, cap_units)
    return units[-1] * config.DELTA_Z if len(units) else 0.0


def value_levels(cap_units: int) -> list[int]:
    """Volume levels that carry a value and can be reached from ``z = 0``.

    Levels with ``M - z < L_lower`` have value zero and levels strictly between
    ``0`` and ``L_lower`` are never attained.

    Args:
        cap_units: global cap ``M`` in units of ``dz``.
    """
    lower = to_units(config.L_LOWER)
    return [0, *range(lower, cap_units - lower + 1)]


def lag_steps(waiting: float, dt: float) -> tuple[int, float]:
    """Split ``waiting / dt`` into the grid lag ``k`` and the weight ``theta``.

    ``t_n + tau`` lies in ``[t_{n+k}, t_{n+k+1})`` with interpolation weight
    ``theta``, identical for every ``n`` on a uniform time grid.

    Args:
        waiting: waiting time ``tau`` in years.
        dt: time step in years.
    """
    steps = waiting / dt
    nearest = round(steps)
    if abs(steps - nearest) < 1e-9:
        return int(nearest), 0.0
    lag = int(np.floor(steps))
    return lag, steps - lag

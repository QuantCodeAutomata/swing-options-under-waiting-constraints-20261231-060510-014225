"""Synthetic inputs of the experiments: price paths and exercise strategies.

The paper uses no market data; everything is generated from the parameters of
Tables 1 and 2.
"""

import numpy as np

from src import config, contract
from src.solver import build_grids


def simulate_paths(
    n_steps: int,
    n_paths: int,
    state: tuple[float, float],
    beta: float,
    lam: float,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact simulation of ``(X, Y)`` on the uniform grid of ``[0, T]``.

    Paths leaving the truncated domain are clipped to it, because the value
    function is only represented there.

    Args:
        n_steps: number of time steps ``N``.
        n_paths: number of paths.
        state: initial ``(x, y)``.
        beta: mean-reversion speed of the spikes.
        lam: jump intensity.
        seed: seed of the generator.

    Returns:
        ``(x, y)``, both ``(N+1, n_paths)``.
    """
    if n_steps < 1 or n_paths < 1:
        raise ValueError("need at least one step and one path")
    rng = np.random.default_rng(seed)
    dt = config.MATURITY / n_steps
    decay_x = np.exp(-config.ALPHA * dt)
    std_x = config.SIGMA * np.sqrt(-np.expm1(-2 * config.ALPHA * dt) / (2 * config.ALPHA))
    decay_y = np.exp(-beta * dt)

    x = np.empty((n_steps + 1, n_paths))
    y = np.empty((n_steps + 1, n_paths))
    x[0], y[0] = state
    for n in range(n_steps):
        noise = rng.standard_normal(n_paths)
        x[n + 1] = config.MU + (x[n] - config.MU) * decay_x + std_x * noise
        counts = rng.poisson(lam * dt, n_paths)
        owner = np.repeat(np.arange(n_paths), counts)
        remaining = rng.uniform(0.0, dt, owner.size)  # time from jump to t_{n+1}
        upward = rng.uniform(size=owner.size) < config.P_HAT
        size = rng.standard_exponential(owner.size)
        jumps = np.where(upward, size / config.ETA_1, -size / config.ETA_2)
        y[n + 1] = decay_y * y[n]
        np.add.at(y[n + 1], owner, jumps * np.exp(-beta * remaining))

    grid_x, grid_y = build_grids()
    np.clip(x, grid_x.edges[0], grid_x.edges[-1], out=x)
    np.clip(y, grid_y.edges[0], grid_y.edges[-1], out=y)
    return x, y


def random_strategy_volumes(
    waiting: contract.WaitingTime, horizon: float, count: int, seed: int
) -> np.ndarray:
    """Total volume of random admissible strategies with continuous amounts.

    Each strategy waits exactly ``tau(a_i)`` plus, for half of the strategies, a
    random idle time before the next exercise.

    Args:
        waiting: waiting-time function in years.
        horizon: maturity ``T`` in years.
        count: number of strategies.
        seed: seed of the generator.
    """
    rng = np.random.default_rng(seed)
    clock = np.zeros(count)
    total = np.zeros(count)
    idle_scale = np.where(np.arange(count) % 2 == 0, 0.0, 1.0 / config.DAYS_PER_YEAR)
    alive = clock <= horizon
    while alive.any():
        amount = rng.uniform(config.L_LOWER, config.L_UPPER, alive.sum())
        total[alive] += amount
        clock[alive] += waiting(amount) + idle_scale[alive] * rng.exponential(
            size=alive.sum()
        )
        alive = clock <= horizon
    return total

"""Dynamic Chebyshev approximation of the swing option value (Algorithm 1).

Value surfaces are stored by their values on the Chebyshev-Lobatto nodes, so the
transition operator ``P_h`` of the piecewise expansion (5.53)-(5.58) is the pair
of matrices ``(Px, Py)`` acting on node values as ``Px V Py^T``. Blocks of
surfaces have the layout ``(x-node, level, y-node)``.
"""

import logging
import time
from functools import lru_cache
from typing import NamedTuple

import numpy as np
from numba import njit, prange

from src import config, contract
from src.chebyshev import (
    Grid1D,
    interpolation_weights,
    make_grid,
    node_to_coefficient,
)
from src.transition import gamma_x, gamma_y

LOGGER = logging.getLogger(__name__)


class SwingSolution(NamedTuple):
    """Result of one backward recursion.

    Attributes:
        values: ``V_0^0`` at the query states.
        levels: computed volume levels ``l``.
        decisions: ``(N, len(levels), paths)`` exercised units ``m`` chosen at the
            path states (0: no exercise), or ``None`` without paths.
        seconds: wall-clock time of the solve.
    """

    values: np.ndarray
    levels: list[int]
    decisions: np.ndarray | None
    seconds: float


def build_grids() -> tuple[Grid1D, Grid1D]:
    """Cell partitions of the truncated x- and y-domains of Table 3."""
    half_x = config.X_HALF_WIDTH_STD * config.SIGMA / np.sqrt(2 * config.ALPHA)
    grid_x = make_grid(
        config.MU - half_x, config.MU + half_x, config.CELLS_X, config.DEGREE
    )
    grid_y = make_grid(
        -config.Y_TAIL_MULTIPLE / config.ETA_2,
        config.Y_TAIL_MULTIPLE / config.ETA_1,
        config.CELLS_Y,
        config.DEGREE,
    )
    return grid_x, grid_y


def fourier_step(grid_y: Grid1D) -> float:
    """``du = 2 pi / (y_max - y_min + 30 / min(eta))`` of Table 3."""
    width = grid_y.edges[-1] - grid_y.edges[0]
    padding = config.FOURIER_STEP_PADDING / min(config.ETA_1, config.ETA_2)
    return float(2 * np.pi / (width + padding))


@lru_cache(maxsize=64)
def transition_matrices(h: float, beta: float, lam: float) -> tuple[np.ndarray, ...]:
    """Node-to-node matrices ``(Px, Py)`` of ``P_h``.

    Args:
        h: horizon in years.
        beta: mean-reversion speed of the spikes.
        lam: jump intensity.
    """
    grid_x, grid_y = build_grids()
    px = gamma_x(
        h, grid_x.nodes, grid_x, config.ALPHA, config.MU, config.SIGMA,
        config.QUADRATURE_X,
    ) @ node_to_coefficient(grid_x)
    no_jump, jump = gamma_y(
        h, grid_y.nodes, grid_y, beta, lam, config.P_HAT, config.ETA_1,
        config.ETA_2, config.FOURIER_TRUNCATION, fourier_step(grid_y),
        config.QUADRATURE_G,
    )
    py = (no_jump + jump) @ node_to_coefficient(grid_y)
    return px, py


def apply_operator(px: np.ndarray, py: np.ndarray, block: np.ndarray) -> np.ndarray:
    """``(P_h V)`` on the nodes for every surface of the block.

    Args:
        px: x-matrix of ``P_h``.
        py: y-matrix of ``P_h``.
        block: node values ``(n_x, J, n_y)``.
    """
    n_x, surfaces, n_y = block.shape
    half_applied = px @ block.reshape(n_x, surfaces * n_y)
    return (half_applied.reshape(n_x * surfaces, n_y) @ py.T).reshape(block.shape)


@njit(cache=False)
def evaluate_block(
    block: np.ndarray,
    index_x: np.ndarray,
    weights_x: np.ndarray,
    index_y: np.ndarray,
    weights_y: np.ndarray,
) -> np.ndarray:
    """Tensor expansion (5.53) of every surface at scattered points.

    Args:
        block: node values ``(n_x, J, n_y)``.
        index_x: ``(P, d+1)`` x-node indices of each point's cell.
        weights_x: ``(P, d+1)`` x-node weights.
        index_y: ``(P, d+1)`` y-node indices.
        weights_y: ``(P, d+1)`` y-node weights.

    Returns:
        Array ``(P, J)``.
    """
    points, size = index_x.shape
    surfaces = block.shape[1]
    result = np.zeros((points, surfaces))
    for p in range(points):
        for a in range(size):
            i = index_x[p, a]
            for j in range(surfaces):
                total = 0.0
                for b in range(size):
                    total += weights_y[p, b] * block[i, j, index_y[p, b]]
                result[p, j] += weights_x[p, a] * total
    return result


@njit(parallel=True, cache=False)
def raise_to_exercise(
    best: np.ndarray,
    immediate: np.ndarray,
    future: np.ndarray,
    positions: np.ndarray,
    columns: np.ndarray,
) -> None:
    """``best = max(best, immediate + future)`` in place for every position.

    Args:
        best: current maximum ``(n_x, L, n_y)``.
        immediate: payoff ``a (x + y - K)`` of the amount, ``(n_x, n_y)``.
        future: discounted continuation ``(n_x, J, n_y)``.
        positions: levels of ``best`` at which the amount is admissible.
        columns: column of ``future`` per position, ``-1`` without continuation.
    """
    for i in prange(best.shape[0]):
        for k in range(len(positions)):
            position, column = positions[k], columns[k]
            for j in range(best.shape[2]):
                value = immediate[i, j]
                if column >= 0:
                    value += future[i, column, j]
                if value > best[i, position, j]:
                    best[i, position, j] = value


@njit(cache=False)
def blend_into(
    target: np.ndarray, lower: np.ndarray, upper: np.ndarray, theta: float
) -> None:
    """``target = (1 - theta) lower + theta upper`` in double precision."""
    for i in range(target.shape[0]):
        for j in range(target.shape[1]):
            target[i, j] = (1.0 - theta) * lower[i, j] + theta * upper[i, j]


class _History:
    """Ring buffers of past value surfaces, one per level that is exercised into."""

    def __init__(self, depth: dict[int, int], shape: tuple[int, int]) -> None:
        """Allocate ``depth[j]`` surfaces (single precision) for every level ``j``."""
        self.buffers = {
            level: np.zeros((size, *shape), dtype=np.float32)
            for level, size in depth.items()
        }

    def store(self, n: int, levels: list[int], block: np.ndarray) -> None:
        """Save ``V_n^l`` of the block for the levels that are kept."""
        for position, level in enumerate(levels):
            buffer = self.buffers.get(level)
            if buffer is not None:
                buffer[n % len(buffer)] = block[:, position, :]

    def interpolate(self, k: int, theta: float, targets: list[int]) -> np.ndarray:
        """``(1 - theta) V_k^j + theta V_{k+1}^j`` for every target level ``j``."""
        n_x, n_y = self.buffers[targets[0]].shape[1:]
        block = np.empty((n_x, len(targets), n_y))
        for position, level in enumerate(targets):
            buffer = self.buffers[level]
            # theta = 0 needs V_k only; V_{k+1} may not have been computed
            upper = k + 1 if theta > 0.0 else k
            blend_into(
                block[:, position, :], buffer[k % len(buffer)],
                buffer[upper % len(buffer)], theta,
            )
        return block


def _exercise_plan(
    levels: list[int], cap_units: int, waiting: contract.WaitingTime, dt: float
) -> list[dict]:
    """Per amount ``m``: lags, admissible level positions and target levels."""
    nonzero = set(levels)
    plan = []
    for units in range(
        contract.to_units(config.L_LOWER), contract.to_units(config.L_UPPER) + 1
    ):
        positions = [
            i for i, level in enumerate(levels)
            if units in contract.admissible_units(level, cap_units)
        ]
        if not positions:
            continue
        amount = units * config.DELTA_Z
        tau = float(waiting(amount))
        lag, theta = contract.lag_steps(tau, dt)
        if lag < 1:
            raise ValueError("the time step must not exceed any waiting time")
        # positions whose target level l + m still carries a non-zero value
        continued = [i for i in positions if levels[i] + units in nonzero]
        plan.append({
            "units": units,
            "amount": amount,
            "tau": tau,
            "lag": lag,
            "theta": theta,
            "positions": positions,
            "continued": continued,
            "targets": [levels[i] + units for i in continued],
        })
    return plan


def history_depth(plan: list[dict]) -> dict[int, int]:
    """Number of past time levels each target level has to keep.

    Args:
        plan: exercise plan of the solve.
    """
    depth: dict[int, int] = {}
    for item in plan:
        for level in item["targets"]:
            depth[level] = max(depth.get(level, 0), item["lag"] + 2)
    return depth


def solve_swing(
    waiting: contract.WaitingTime,
    n_steps: int,
    volume_cap: float = config.VOLUME_CAP,
    beta: float = config.BETA,
    lam: float = config.LAMBDA,
    query_states: tuple[tuple[float, float], ...] = config.QUERY_STATES,
    paths: tuple[np.ndarray, np.ndarray] | None = None,
) -> SwingSolution:
    """Backward recursion of Algorithm 1.

    Args:
        waiting: waiting-time function ``tau(a)`` in years.
        n_steps: number ``N`` of time steps on ``[0, T]``.
        volume_cap: global volume constraint ``M`` in MWh.
        beta: mean-reversion speed of the spikes.
        lam: jump intensity.
        query_states: points ``(x, y)`` at which ``V_0^0`` is returned.
        paths: optional ``(x, y)`` arrays of shape ``(N+1, P)``; the optimal
            decision is then recorded at every path state.

    Returns:
        A :class:`SwingSolution`.
    """
    if n_steps < 1:
        raise ValueError("at least one time step is required")
    start = time.time()
    grid_x, grid_y = build_grids()
    n_x, n_y = len(grid_x.nodes), len(grid_y.nodes)
    cap_units = contract.to_units(volume_cap)
    levels = contract.value_levels(cap_units)
    dt = config.MATURITY / n_steps
    plan = _exercise_plan(levels, cap_units, waiting, dt)
    for item in plan:
        item["px"], item["py"] = transition_matrices(item["tau"], beta, lam)
        item["discount"] = np.exp(-config.RATE * item["tau"])
    px_dt, py_dt = transition_matrices(dt, beta, lam)
    discount_dt = np.exp(-config.RATE * dt)
    LOGGER.info("operators ready after %.1f s", time.time() - start)

    spread = grid_x.nodes[:, None] + grid_y.nodes[None, :] - config.STRIKE
    phi = np.array([contract.terminal_volume(level, cap_units) for level in levels])
    current = np.maximum(spread, 0.0)[:, None, :] * phi[None, :, None]
    history = _History(history_depth(plan), (n_x, n_y))
    history.store(n_steps, levels, current)

    decisions = None
    if paths is not None:
        path_x, path_y = paths
        if path_x.shape != path_y.shape or len(path_x) != n_steps + 1:
            raise ValueError("paths must have shape (N+1, P)")
        decisions = np.zeros((n_steps, len(levels), path_x.shape[1]), dtype=np.int8)

    for n in range(n_steps - 1, -1, -1):
        continuation = discount_dt * apply_operator(px_dt, py_dt, current)
        best = np.maximum(continuation, 0.0)
        if decisions is not None:
            index_x, weights_x = interpolation_weights(grid_x, path_x[n])
            index_y, weights_y = interpolation_weights(grid_y, path_y[n])
            points = (index_x, weights_x, index_y, weights_y)
            spread_points = path_x[n] + path_y[n] - config.STRIKE
            best_points = np.maximum(evaluate_block(continuation, *points), 0.0)

        for item in plan:
            # 1{t_n + tau(a_m) <= T}
            alive = bool(item["targets"]) and (
                n + item["lag"] + item["theta"] <= n_steps + 1e-9
            )
            future = None
            if alive:
                block = history.interpolate(
                    n + item["lag"], item["theta"], item["targets"]
                )
                future = apply_operator(item["px"], item["py"], block)
                future *= item["discount"]
            column = {position: i for i, position in enumerate(item["continued"])}
            raise_to_exercise(
                best,
                item["amount"] * spread,
                future if alive else np.empty((n_x, 0, n_y)),
                np.array(item["positions"], dtype=np.int64),
                np.array(
                    [column.get(p, -1) if alive else -1 for p in item["positions"]],
                    dtype=np.int64,
                ),
            )

            if decisions is None:
                continue
            value_points = np.repeat(
                (item["amount"] * spread_points)[:, None], len(item["positions"]), 1
            )
            if alive:
                columns = [item["positions"].index(i) for i in item["continued"]]
                value_points[:, columns] += evaluate_block(future, *points)
            better = value_points > best_points[:, item["positions"]]
            best_points[:, item["positions"]] = np.where(
                better, value_points, best_points[:, item["positions"]]
            )
            chosen = decisions[n, item["positions"], :]
            decisions[n, item["positions"], :] = np.where(
                better.T, item["units"], chosen
            )

        current = best
        history.store(n, levels, current)
        if n % max(n_steps // 10, 1) == 0:
            LOGGER.info("step %d/%d, %.1f s", n_steps - n, n_steps, time.time() - start)

    values = evaluate_states(current[:, :1, :], query_states)[:, 0]
    return SwingSolution(values, levels, decisions, time.time() - start)


def evaluate_states(
    block: np.ndarray, states: tuple[tuple[float, float], ...]
) -> np.ndarray:
    """Chebyshev expansion of every surface of the block at states ``(x, y)``.

    Args:
        block: node values ``(n_x, J, n_y)``.
        states: points ``(x, y)`` inside the truncated domain.
    """
    grid_x, grid_y = build_grids()
    points = np.asarray(states, dtype=float)
    index_x, weights_x = interpolation_weights(grid_x, points[:, 0])
    index_y, weights_y = interpolation_weights(grid_y, points[:, 1])
    return evaluate_block(
        np.ascontiguousarray(block), index_x, weights_x, index_y, weights_y
    )

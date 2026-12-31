"""Properties of the backward recursion and of the traced strategy."""

import numpy as np
import pytest

from data.generate_synthetic import simulate_paths
from src import config, contract
from src.solver import SwingSolution, evaluate_states, solve_swing
from src.strategy import trace_strategy

STATES = ((50.0, 40.0), (70.0, 5.0), (80.0, -40.0))
STEPS = 30
PATHS = 4000


@pytest.fixture(scope="module")
def paths() -> tuple[np.ndarray, np.ndarray]:
    return simulate_paths(
        STEPS, PATHS, (80.0, 0.0), config.BETA, config.LAMBDA, config.SEED
    )


@pytest.fixture(scope="module")
def solved(paths: tuple[np.ndarray, np.ndarray]) -> SwingSolution:
    return solve_swing(
        contract.waiting_polynomial, STEPS, query_states=((80.0, 0.0), *STATES),
        paths=paths,
    )


def test_values_dominate_immediate_exercise_and_respect_bound(
    solved: SwingSolution,
) -> None:
    states = np.array([(80.0, 0.0), *STATES])
    immediate = config.L_UPPER * np.maximum(states.sum(axis=1) - config.STRIKE, 0)
    assert np.all(solved.values >= immediate)
    assert np.all(solved.values < config.VOLUME_CAP * 100)


def test_value_grows_with_the_spot_and_the_volume_cap() -> None:
    states = ((70.0, 0.0), (80.0, 0.0), (90.0, 0.0))
    small = solve_swing(contract.waiting_polynomial, STEPS, 6.0, query_states=states)
    large = solve_swing(contract.waiting_polynomial, STEPS, 12.0, query_states=states)
    assert np.all(np.diff(small.values) > 0)
    assert np.all(large.values > small.values)


def test_exponential_waiting_is_worth_more_than_polynomial() -> None:
    polynomial = solve_swing(contract.waiting_polynomial, STEPS)
    exponential = solve_swing(contract.waiting_exponential, STEPS)
    assert np.all(exponential.values > polynomial.values)


def test_single_right_dominates_its_european_counterpart() -> None:
    solution = solve_swing(
        contract.waiting_polynomial, STEPS, 2.0, query_states=((80.0, 0.0),)
    )
    path_x, path_y = simulate_paths(
        STEPS, 20000, (80.0, 0.0), config.BETA, config.LAMBDA, 1
    )
    payoff = 2.0 * np.maximum(path_x[-1] + path_y[-1] - config.STRIKE, 0)
    european = np.exp(-config.RATE * config.MATURITY) * payoff.mean()
    assert solution.values[0] > european


def test_decisions_do_not_look_ahead(
    solved: SwingSolution, paths: tuple[np.ndarray, np.ndarray]
) -> None:
    path_x, path_y = (array.copy() for array in paths)
    path_x[STEPS // 2 :] = config.MU
    path_y[STEPS // 2 :] = 0.0
    changed = solve_swing(
        contract.waiting_polynomial, STEPS, query_states=((80.0, 0.0),),
        paths=(path_x, path_y),
    )
    np.testing.assert_array_equal(
        changed.decisions[: STEPS // 2], solved.decisions[: STEPS // 2]
    )


def test_traced_strategy_is_admissible_and_reaches_the_value(
    solved: SwingSolution, paths: tuple[np.ndarray, np.ndarray]
) -> None:
    result = trace_strategy(
        solved, paths, contract.waiting_polynomial, config.VOLUME_CAP
    )
    assert result.shares.sum() == pytest.approx(100.0)
    assert result.volume_per_path <= config.VOLUME_CAP
    assert 0 <= result.interior_share <= 100
    # the simulated policy value estimates V_0^0 up to Monte Carlo and grid error
    assert result.value_estimate == pytest.approx(
        solved.values[0], abs=4 * result.value_standard_error + 0.02 * solved.values[0]
    )


def test_tracing_requires_recorded_decisions(
    paths: tuple[np.ndarray, np.ndarray],
) -> None:
    solution = solve_swing(contract.waiting_polynomial, STEPS)
    with pytest.raises(ValueError):
        trace_strategy(solution, paths, contract.waiting_polynomial, 12.0)


def test_step_longer_than_a_waiting_time_is_rejected() -> None:
    with pytest.raises(ValueError):
        solve_swing(contract.waiting_polynomial, 10)


def test_terminal_surface_is_reproduced_at_states() -> None:
    nodes = np.ones((193, 1, 353))
    np.testing.assert_allclose(evaluate_states(nodes, STATES), 1.0)


def test_paths_are_reproducible_and_have_the_model_moments() -> None:
    first = simulate_paths(5, 50000, (60.0, 30.0), 120.0, 100.0, 3)
    second = simulate_paths(5, 50000, (60.0, 30.0), 120.0, 100.0, 3)
    np.testing.assert_array_equal(first[1], second[1])
    decay = np.exp(-config.ALPHA * config.MATURITY)
    assert first[0][-1].mean() == pytest.approx(80 - 20 * decay, abs=0.2)
    spike_decay = np.exp(-120.0 * config.MATURITY)
    jump_mean = 0.5 / config.ETA_1 - 0.5 / config.ETA_2
    expected = 30 * spike_decay + 100 * jump_mean * (1 - spike_decay) / 120
    assert first[1][-1].mean() == pytest.approx(expected, abs=0.5)

"""Unit tests of the Chebyshev expansion, transition quantities and contract."""

import numpy as np
import pytest

from src import config, contract
from src.chebyshev import cell_of, evaluation_matrix, make_grid, node_to_coefficient
from src.solver import build_grids, fourier_step, transition_matrices
from src.transition import gamma_y, jump_characteristic_function, x_moments


def test_expansion_reproduces_polynomials_of_degree_d() -> None:
    grid = make_grid(-3.0, 5.0, 4, 4)
    points = np.linspace(-3.0, 5.0, 101)
    polynomial = np.polynomial.Polynomial([1.0, -2.0, 0.5, 0.1, -0.03])
    approximation = evaluation_matrix(grid, points) @ polynomial(grid.nodes)
    np.testing.assert_allclose(approximation, polynomial(points), atol=1e-11)


def test_nodes_are_shared_between_cells_and_increasing() -> None:
    grid = make_grid(0.0, 1.0, 3, 4)
    assert len(grid.nodes) == 3 * 4 + 1
    assert np.all(np.diff(grid.nodes) > 0)
    assert node_to_coefficient(grid).shape == (15, 13)


def test_points_on_edges_belong_to_one_cell() -> None:
    grid = make_grid(0.0, 3.0, 3, 2)
    np.testing.assert_array_equal(cell_of(grid, [0.0, 1.0, 3.0]), [0, 1, 2])


def test_evaluation_outside_the_domain_is_rejected() -> None:
    with pytest.raises(ValueError):
        evaluation_matrix(make_grid(0.0, 1.0, 2, 2), [1.5])


def test_characteristic_function_properties() -> None:
    u = np.linspace(-50, 50, 201)
    psi = jump_characteristic_function(u, 0.01, 120.0, 100.0, 0.5, 0.05, 0.06)
    assert psi[100] == pytest.approx(1.0)
    assert np.all(np.abs(psi) <= 1 + 1e-12)
    np.testing.assert_allclose(psi, np.conj(psi[::-1]))


@pytest.mark.parametrize("h", [config.MATURITY / 480, 5.0 / 365.0])
def test_transition_matrices_reproduce_conditional_moments(h: float) -> None:
    grid_x, grid_y = build_grids()
    px, py = transition_matrices(h, config.BETA, config.LAMBDA)
    inner_x = np.abs(grid_x.nodes - config.MU) < 15
    inner_y = np.abs(grid_y.nodes) < 60
    np.testing.assert_allclose(px.sum(axis=1)[inner_x], 1.0, atol=1e-6)
    np.testing.assert_allclose(py.sum(axis=1)[inner_y], 1.0, atol=1e-4)
    mean_x, _ = x_moments(grid_x.nodes, h, config.ALPHA, config.MU, config.SIGMA)
    np.testing.assert_allclose((px @ grid_x.nodes)[inner_x], mean_x[inner_x], atol=1e-4)
    decay = np.exp(-config.BETA * h)
    jump_mean = config.P_HAT / config.ETA_1 - (1 - config.P_HAT) / config.ETA_2
    mean_y = grid_y.nodes * decay + config.LAMBDA * jump_mean * (1 - decay) / config.BETA
    np.testing.assert_allclose((py @ grid_y.nodes)[inner_y], mean_y[inner_y], atol=0.05)


def test_point_mass_term_carries_the_no_jump_probability() -> None:
    _, grid_y = build_grids()
    h = 2.0 / 365.0
    no_jump, _ = gamma_y(
        h, np.array([10.0]), grid_y, config.BETA, config.LAMBDA, config.P_HAT,
        config.ETA_1, config.ETA_2, config.FOURIER_TRUNCATION,
        fourier_step(grid_y), config.QUADRATURE_G,
    )
    assert no_jump[0, :: grid_y.degree + 1].sum() == pytest.approx(
        np.exp(-config.LAMBDA * h)
    )


def test_fourier_step_matches_table3() -> None:
    assert fourier_step(build_grids()[1]) == pytest.approx(5.3e-3, rel=0.01)


def test_waiting_times_match_figure1() -> None:
    amounts = np.asarray(config.FIGURE1_AMOUNTS)
    for waiting, days in (
        (contract.waiting_polynomial, config.FIGURE1_DAYS_TAU1),
        (contract.waiting_exponential, config.FIGURE1_DAYS_TAU2),
    ):
        computed = waiting(amounts) * config.DAYS_PER_YEAR
        np.testing.assert_allclose(computed, days, atol=0.06)  # chart readings


@pytest.mark.parametrize("power", [1, 2, 3])
def test_strategy_waiting_family_runs_from_two_to_six_days(power: int) -> None:
    days = contract.waiting_power(power)(np.array([2.0, 6.0])) * config.DAYS_PER_YEAR
    np.testing.assert_allclose(days, [2.0, 6.0])


def test_admissible_amounts_and_terminal_volume() -> None:
    cap = contract.to_units(config.VOLUME_CAP)
    assert list(contract.admissible_units(0, cap)) == list(range(4, 13))
    assert list(contract.admissible_units(cap - 5, cap)) == [4, 5]
    assert len(contract.admissible_units(cap - 3, cap)) == 0
    assert contract.terminal_volume(cap - 5, cap) == 2.5
    assert contract.terminal_volume(cap - 3, cap) == 0.0
    assert contract.value_levels(cap) == [0, *range(4, 21)]


def test_volume_off_the_grid_is_rejected() -> None:
    with pytest.raises(ValueError):
        contract.to_units(2.3)


def test_lag_steps_splits_waiting_time() -> None:
    assert contract.lag_steps(1.0, 0.25) == (4, 0.0)
    lag, theta = contract.lag_steps(1.1, 0.25)
    assert lag == 4 and theta == pytest.approx(0.4)

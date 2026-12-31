"""Long-run exercised volume rate of Section 5."""

import numpy as np
import pytest

from data.generate_synthetic import random_strategy_volumes
from src import config, contract
from src.volume_rate import maximal_volume, maximise_rate, repeated_volume


@pytest.mark.parametrize("power,expected", [(2, np.sqrt(12.0)), (3, 3.82164)])
def test_interior_maximisers(power: int, expected: float) -> None:
    result = maximise_rate(contract.waiting_power(power))
    assert result["interior"] == 1
    assert result["a_star"] == pytest.approx(expected, abs=1e-4)


def test_linear_ratio_is_constant() -> None:
    result = maximise_rate(contract.waiting_power(1))
    assert result["rate_star"] == pytest.approx(result["rate_min"])
    assert np.isnan(result["a_star"])


@pytest.mark.parametrize("power", [1, 2, 3])
def test_no_strategy_exceeds_the_volume_bound(power: int) -> None:
    waiting = contract.waiting_power(power)
    rate_star = maximise_rate(waiting)["rate_star"]
    horizon = 0.5
    bound = horizon * rate_star + config.L_UPPER
    assert maximal_volume(waiting, horizon) <= bound + 1e-9
    assert random_strategy_volumes(waiting, horizon, 500, 0).max() <= bound + 1e-9


@pytest.mark.parametrize("power", [2, 3])
def test_repeating_the_maximiser_attains_the_bound(power: int) -> None:
    waiting = contract.waiting_power(power)
    result = maximise_rate(waiting)
    for horizon in (1.0, 20.0):
        volume = repeated_volume(waiting, result["a_star"], horizon)
        assert volume >= horizon * result["rate_star"] - 1e-9
    assert volume / horizon == pytest.approx(result["rate_star"], rel=1e-3)


def test_maximal_volume_of_a_short_horizon() -> None:
    # tau_1 linear gives tau(a) = a days: T = 4 days allows 2 + 2 + 6 MWh
    assert maximal_volume(contract.waiting_power(1), 4.0 / 365.0) == 10.0

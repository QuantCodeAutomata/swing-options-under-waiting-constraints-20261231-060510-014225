"""Integration tests of the experiment workflows."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exp import exp2, exp3, exp4
from src import config, contract
from src.convergence import convergence_orders, value_table


def test_table4_coarsest_level_is_reproduced(tmp_path: Path) -> None:
    table = value_table(
        contract.waiting_polynomial, (480,), config.TABLE4_PAPER, tmp_path / "t.csv"
    )
    np.testing.assert_allclose(table["value"], table["paper"], atol=5e-3)
    assert (tmp_path / "t.csv").exists()


def test_value_table_rejects_an_empty_request(tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        value_table(contract.waiting_polynomial, (), config.TABLE4_PAPER, tmp_path / "t")


def test_convergence_orders_of_a_first_order_sequence() -> None:
    steps = np.array([1, 2, 4, 8])
    table = pd.DataFrame({"N": steps, "x": 0.0, "y": 0.0, "value": 1 - 1 / steps})
    result = convergence_orders(table)
    np.testing.assert_allclose(result["order"].iloc[1:], 1.0)
    np.testing.assert_allclose(result["richardson_limit"], 1.0)


def test_waiting_day_table_matches_figure1() -> None:
    table = exp2.waiting_days_table()
    np.testing.assert_allclose(table["tau1_days"], table["tau1_paper"], atol=0.06)
    np.testing.assert_allclose(table["tau2_days"], table["tau2_paper"], atol=0.06)


def test_strategy_workflow_writes_aggregate_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # redirect the output directory only; the computation is the real one
    monkeypatch.setattr(exp3, "RESULTS_DIR", tmp_path)
    cases = [(1, 120.0, 100.0, 24.0), (3, 120.0, 100.0, 24.0)]
    exp3.run_cases(cases, 60, 500, "smoke")
    shares = pd.read_csv(tmp_path / "smoke_shares.csv")
    summary = pd.read_csv(tmp_path / "smoke_summary.csv").set_index("i")
    assert list(shares[shares["i"] == 3]["amount"]) == list(np.arange(2.0, 6.5, 0.5))
    np.testing.assert_allclose(shares.groupby("i")["share"].sum(), 100.0, atol=0.01)
    # near bang-bang under the linear function, interior amounts under the cubic one
    assert summary.loc[3, "interior_share"] > summary.loc[1, "interior_share"] + 20


def test_step_check_uses_unit_amounts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(exp3, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(config, "DELTA_Z", config.DELTA_Z)  # restored after the run
    monkeypatch.setattr(
        "sys.argv", ["exp3", "--step-check", "--steps", "60", "--paths", "200"]
    )
    exp3.main()
    shares = pd.read_csv(tmp_path / "exp3_step_check_shares.csv")
    assert set(shares["i"]) == {1, 2}
    for _, case in shares.groupby("i"):
        assert list(case["amount"]) == [2.0, 3.0, 4.0, 5.0, 6.0]
        assert case["share"].sum() == pytest.approx(100.0, abs=0.01)


def test_figure2_and_table6_cases() -> None:
    assert len(exp3.figure2_cases()) == 9
    assert len(exp3.table6_cases()) == 6
    assert len(set(exp3.figure2_cases()) & set(exp3.table6_cases())) == 2


def test_volume_rate_tables() -> None:
    maximisers = exp4.maximiser_table().set_index("waiting")
    assert maximisers.loc["quadratic (i=2)", "a_star"] == pytest.approx(3.46, abs=0.01)
    assert maximisers.loc["cubic (i=3)", "a_star"] == pytest.approx(3.82, abs=0.01)
    assert (exp4.attainment_table()["bound_violations"] == 0).all()

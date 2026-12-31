"""Section 5: long-run exercised volume rate ``a / tau(a)``.

Run with ``python -m exp.exp4``.
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data.generate_synthetic import random_strategy_volumes
from src import config, contract
from src.convergence import RESULTS_DIR
from src.volume_rate import (
    maximal_volume,
    maximise_rate,
    repeated_volume,
    stationarity_gap,
    volume_rate,
)

FAMILY = {
    "linear (i=1)": (contract.waiting_power(1), None),
    "quadratic (i=2)": (contract.waiting_power(2), config.A_STAR_PAPER[2]),
    "cubic (i=3)": (contract.waiting_power(3), config.A_STAR_PAPER[3]),
}
ALL_WAITING = {
    **{name: waiting for name, (waiting, _) in FAMILY.items()},
    "polynomial (case 1)": contract.waiting_polynomial,
    "exponential (case 2)": contract.waiting_exponential,
}


def maximiser_table() -> pd.DataFrame:
    """``a*`` and ``R*`` of every waiting function."""
    rows = []
    for name, waiting in ALL_WAITING.items():
        result = maximise_rate(waiting)
        a_star = result["a_star"]
        rows.append({
            "waiting": name,
            "a_star": a_star,
            "a_star_paper": FAMILY.get(name, (None, None))[1],
            "rate_star": result["rate_star"],
            "rate_min": result["rate_min"],
            "interior": int(result["interior"]),
            "stationarity_gap": stationarity_gap(waiting, a_star)
            if result["interior"] else np.nan,
        })
    return pd.DataFrame(rows)


def attainment_table() -> pd.DataFrame:
    """Bound ``T R* + L_upper``, exact maximum and the repeated-``a*`` strategy."""
    rows = []
    for name, waiting in ALL_WAITING.items():
        result = maximise_rate(waiting)
        # any amount attains R* when the ratio is constant
        a_star = result["a_star"] if np.isfinite(result["a_star"]) else config.L_UPPER
        for horizon in config.RATE_HORIZONS_YEARS:
            bound = horizon * result["rate_star"] + config.L_UPPER
            random_volumes = random_strategy_volumes(
                waiting, horizon, config.RANDOM_STRATEGIES, config.SEED
            )
            repeated = repeated_volume(waiting, a_star, horizon)
            exact = maximal_volume(waiting, horizon)
            rows.append({
                "waiting": name,
                "horizon_years": horizon,
                "T_rate_star": horizon * result["rate_star"],
                "upper_bound": bound,
                "repeated_volume": repeated,
                "maximal_volume_grid": exact,
                "max_random_volume": random_volumes.max(),
                "bound_violations": int((random_volumes > bound + 1e-9).sum())
                + int(exact > bound + 1e-9),
                "repeated_rate": repeated / horizon,
                "maximal_rate_grid": exact / horizon,
                "rate_star": result["rate_star"],
            })
    return pd.DataFrame(rows)


def plot_rates() -> None:
    """``a / tau_i(a)`` on ``[L_lower, L_upper]`` with the interior maximisers."""
    amounts = np.linspace(config.L_LOWER, config.L_UPPER, config.RATE_GRID_POINTS)
    figure, axis = plt.subplots(figsize=(6.5, 4))
    for name, (waiting, _) in FAMILY.items():
        line, = axis.plot(amounts, volume_rate(waiting, amounts), label=name)
        result = maximise_rate(waiting)
        if result["interior"]:
            axis.plot(result["a_star"], result["rate_star"], "o", color=line.get_color())
            axis.annotate(
                f"a* = {result['a_star']:.2f}",
                (result["a_star"], result["rate_star"]),
                textcoords="offset points", xytext=(0, 7), ha="center",
            )
    axis.set_xlabel("exercise amount a [MWh]")
    axis.set_ylabel("a / tau(a) [MWh per year]")
    axis.set_title("Long-run exercised volume rate")
    axis.legend()
    figure.tight_layout()
    figure.savefig(RESULTS_DIR / "exp4_volume_rate.png", dpi=150)
    plt.close(figure)


def main() -> None:
    """Write the two tables and the figure."""
    RESULTS_DIR.mkdir(exist_ok=True)
    maximisers = maximiser_table()
    maximisers.to_csv(
        RESULTS_DIR / "exp4_maximisers.csv", index=False, float_format="%.6f"
    )
    attainment = attainment_table()
    attainment.to_csv(
        RESULTS_DIR / "exp4_attainment.csv", index=False, float_format="%.6f"
    )
    plot_rates()
    print(maximisers.to_string(index=False))
    print(attainment.to_string(index=False))


if __name__ == "__main__":
    main()

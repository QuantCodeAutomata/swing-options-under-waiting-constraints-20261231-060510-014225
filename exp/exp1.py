"""Table 4: polynomial waiting time and temporal convergence.

Run with ``python -m exp.exp1`` (all ``N`` of the paper).
"""

import argparse
import logging

from src import config, contract
from src.convergence import (
    RESULTS_DIR,
    convergence_orders,
    plot_convergence,
    value_table,
)


def main() -> None:
    """Price the contract under ``tau_1`` for every requested ``N``."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--steps", type=int, nargs="+", default=config.TIME_STEPS,
        choices=config.TIME_STEPS, help="refinement levels N",
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    RESULTS_DIR.mkdir(exist_ok=True)
    table = value_table(
        contract.waiting_polynomial, tuple(args.steps), config.TABLE4_PAPER,
        RESULTS_DIR / "exp1_table4.csv",
    )
    print(table.pivot(index="N", columns=["x", "y"], values="value").round(4))
    if len(args.steps) > 1:
        convergence_orders(table).to_csv(
            RESULTS_DIR / "exp1_convergence.csv", index=False, float_format="%.6f"
        )
        plot_convergence(
            table, "Polynomial waiting time (case 1)",
            RESULTS_DIR / "exp1_convergence.png",
        )


if __name__ == "__main__":
    main()

# Swing options under waiting constraints

Replication of numerical results of:

> **Swing options under waiting constraints**, Mustapha Regragui, Michèle Vanmaele and Fred Espen Benth,
> arXiv:2612.48194v1, 2026.

An American-style swing option on electricity is priced under a two-factor
model (Ornstein-Uhlenbeck diffusion plus a mean-reverting Kou jump factor) when
the waiting time after an exercise depends on the exercised amount. The value
function is computed with the dynamic Chebyshev method (Algorithm 1). All inputs
are model and contract parameters of the paper; no market data is used.

## Experiments

| Command | Content |
|---|---|
| `python -m exp.exp1` | Table 4: values under the polynomial waiting time, `N` = 480 to 7680, temporal convergence |
| `python -m exp.exp2` | Table 5 and Figure 1: exponential waiting time, comparison with Table 4 (run `exp1` first) |
| `python -m exp.exp3` | Figure 2 and Table 6: distribution of the optimal exercise amounts |
| `python -m exp.exp3 --check` | Figure 2 cases with the base spike parameters on a finer time grid |
| `python -m exp.exp3 --step-check` | Linear and quadratic base cases of Figure 2 with a unit amount step |
| `python -m exp.exp4` | Long-run exercised volume rate `a / tau(a)` (Section 5) |

`exp1` and `exp2` accept `--steps` to select refinement levels, `exp3` accepts
`--steps` and `--paths`.

Findings, comparison with the paper and deviations are in
[`results/RESULTS.md`](results/RESULTS.md).

## Setup and tests

```bash
pip install -r requirements.txt
python -m pytest
```

`./reproduce.sh` runs the tests and all experiments.

The matrix products are BLAS bound. If OpenBLAS selects a slow kernel for the
processor, setting `OPENBLAS_CORETYPE` (for example `SkylakeX` on AVX-512
machines) can speed up the runs considerably.

## Layout

- `src/config.py`: all parameters
- `src/`: contract, Chebyshev expansion, transition operator, backward
  recursion, strategy tracing, volume-rate analysis
- `data/generate_synthetic.py`: simulated price paths and random exercise
  strategies
- `exp/`: experiment scripts
- `tests/`: unit and workflow tests
- `results/`: tables and figures

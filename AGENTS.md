# Guide to the repository

Replication of the numerical experiments of Mustapha Regragui, Michèle Vanmaele and Fred Espen Benth,
"Swing options under waiting constraints", arXiv:2612.48194v1 (2026): swing
option pricing with volume-dependent waiting times by the dynamic Chebyshev
method (Algorithm 1), Tables 4-6, Figures 1 and 2 and the volume-rate analysis of
Section 5.

## Layout

| Path | Content |
|---|---|
| `src/config.py` | all parameters |
| `src/contract.py` | waiting-time functions, volume grid, admissible amounts |
| `src/chebyshev.py` | piecewise Chebyshev grid and interpolation weights |
| `src/transition.py` | `Gamma^X` (quadrature) and `Gamma^Y` (Fourier inversion) |
| `src/solver.py` | backward recursion of Algorithm 1 |
| `src/strategy.py` | forward tracing of the optimal strategy |
| `src/volume_rate.py` | long-run volume rate `a / tau(a)` |
| `src/convergence.py` | shared runner and tables of Tables 4 and 5 |
| `data/generate_synthetic.py` | simulated price paths and random strategies |
| `exp/` | experiment scripts |
| `tests/` | pytest tests |
| `results/` | aggregate tables, figures and `RESULTS.md` |

## Commands

Run from the repository root.

```bash
pip install -r requirements.txt
python -m pytest
python -m pytest -m "not market_data"   # the same set: no test needs market data
python -m exp.exp1            # Table 4, N = 480 ... 7680
python -m exp.exp2            # Table 5 and Figure 1 (after exp1)
python -m exp.exp3            # Figure 2 and Table 6
python -m exp.exp3 --check    # Figure 2, base spikes, finer time grid
python -m exp.exp3 --step-check  # linear and quadratic base cases, unit step
python -m exp.exp4            # volume-rate analysis
```

These commands run the full configuration. `--steps` (exp1-exp3) and `--paths`
(exp3) select smaller or finer ones. `./reproduce.sh` runs tests and experiments.

## Conventions

- Parameters only in `src/config.py`, each with its unit and source.
- No market data is used; simulated inputs come from `data/` only.
- Tests run on small grids and synthetic inputs; `tests/` holds all of them.
- A rerun overwrites the files in `results/`. The numbers and verdicts in
  `results/RESULTS.md` must then be checked against the new files and updated by
  hand.

## Performance and memory

The runtime is dominated by dense matrix products (BLAS). If OpenBLAS picks a slow
kernel, `OPENBLAS_CORETYPE` (for example `SkylakeX` on AVX-512 machines) helps.
The solver keeps the past value surfaces needed by the longest waiting time, so
memory grows with `N`: about 3 GiB at `N = 7680`. Run one experiment at a time.

# Results

**Swing options under waiting constraints**, Mustapha Regragui, Michèle Vanmaele and Fred Espen Benth,
arXiv:2612.48194v1, 2026.

All inputs are the model, contract and numerical parameters of Tables 1-3; no
market data is involved. Verdicts: *reproduced* means within 10 % of the paper's
value with the same sign and the paper's qualitative statement holds; *not
reproduced* means a difference of more than 50 %, a wrong sign or a failed
qualitative statement; anything in between is *partially reproduced*.

## Dynamic Chebyshev pricing of the swing option with polynomial waiting time (Case 1) and temporal convergence study

Table 4, waiting time `tau_1(a) = ((a/6)^2 + a)/365`
(`exp1_table4.csv`, `exp1_convergence.csv`, `exp1_convergence.png`).

| N | (50, 40) | paper | (70, 5) | paper | (80, -40) | paper | verdict |
|---|---|---|---|---|---|---|---|
| 480 | 227.7702 | 227.7702 | 284.0502 | 284.0502 | 309.8795 | 309.8795 | reproduced |
| 960 | 231.3702 | 231.3702 | 287.7067 | 287.7067 | 313.4677 | 313.4677 | reproduced |
| 1920 | 233.1933 | 233.1933 | 289.5579 | 289.5579 | 315.2839 | 315.2839 | reproduced |
| 3840 | 234.1025 | 234.1025 | 290.4830 | 290.4830 | 316.1924 | 316.1924 | reproduced |
| 7680 | 234.5542 | 234.5542 | 290.9436 | 290.9436 | 316.6455 | 316.6455 | reproduced |

The largest absolute difference from the paper is below 5e-5, the rounding of the
paper's four decimals. The values increase with `N`; the observed order
`log2(d_N / d_2N)` of the increments lies between 0.98 and 1.01 (first order).
The Richardson limits from the two finest levels are 235.006, 291.404 and
317.099.

## Dynamic Chebyshev pricing with exponential waiting time (Case 2) and comparison against the polynomial waiting case

Table 5, waiting time `tau_2(a) = 6 (1 - exp(-a/2))/365`
(`exp2_table5.csv`, `exp2_convergence.csv`, `exp2_convergence.png`).

| N | (50, 40) | paper | (70, 5) | paper | (80, -40) | paper | verdict |
|---|---|---|---|---|---|---|---|
| 480 | 231.3049 | 231.3049 | 288.4655 | 288.4655 | 314.8109 | 314.8109 | reproduced |
| 960 | 234.9588 | 234.9588 | 292.1808 | 292.1808 | 318.4607 | 318.4607 | reproduced |
| 1920 | 236.8116 | 236.8116 | 294.0625 | 294.0625 | 320.3083 | 320.3083 | reproduced |
| 3840 | 237.7355 | 237.7355 | 295.0025 | 295.0025 | 321.2320 | 321.2320 | reproduced |
| 7680 | 238.1940 | 238.1940 | 295.4698 | 295.4698 | 321.6921 | 321.6921 | reproduced |

The largest absolute difference from the paper is below 5e-5.

**Comparison with Case 1** (`exp2_comparison.csv`). Exponential waiting gives a
higher value at every `N` and every state, as the paper states (verdict:
reproduced). At `N = 7680` the premiums are 3.6397, 4.5262 and 5.0466, against
3.6398, 4.5262 and 5.0466 from the values of Tables 4 and 5.

**Figure 1** (`exp2_figure1_waiting_times.png`, `exp2_waiting_times.csv`).
Waiting times in days; paper values are read from the figure.

| a | 0 | 1 | 2 | 3 | 4 | 5 | 6 | verdict |
|---|---|---|---|---|---|---|---|---|
| `tau_1` | 0.00 | 1.03 | 2.11 | 3.25 | 4.44 | 5.69 | 7.00 | reproduced |
| `tau_1`, paper | 0 | 1 | 2.1 | 3.3 | 4.5 | 5.7 | 7 | |
| `tau_2` | 0.00 | 2.36 | 3.79 | 4.66 | 5.19 | 5.51 | 5.70 | reproduced |
| `tau_2`, paper | 0 | 2.4 | 3.8 | 4.7 | 5.2 | 5.5 | 5.7 | |

`tau_2` imposes the longer wait after small exercises and is concave, so
additional volume costs little extra waiting; `tau_1` is convex and reaches
7 days at `a = 6`.

## Effect of waiting-time function shape, spike parameters (beta, lambda), and global volume M on the optimal exercise-amount distribution

Waiting times `tau_i(a) = (2 + 4 ((a - 2)/4)^i)/365`, eq. (5.61), with initial
state `(x, y) = (80, 0)`. Shares are percentages of all exercise decisions on
4000 simulated paths, `N = 480` (`exp3_summary.csv`, `exp3_shares.csv`,
`exp3_figure2.png`, `exp3_table6.csv`). Verdict codes: R reproduced, P partially
reproduced, NR not reproduced.

**Figure 2** (`M = 48`). Paper interior shares are taken from the text of Section
5, paper shares of `a = 2` and `a = 6` from the chart.

| waiting | (beta, lambda) | interior | paper | verdict | a = 2 | paper | verdict | a = 6 | paper | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| linear | (120, 100) | 2.3 | 1 | NR | 22.4 | 28 | P | 75.3 | 71 | R |
| quadratic | (120, 100) | 55.8 | 57 | R | 0.0 | 0 | R | 44.2 | 42 | R |
| cubic | (120, 100) | 80.9 | 78 | R | 0.0 | 0 | R | 19.1 | 21 | R |
| linear | (240, 200) | 1.1 | 1 | R | 3.3 | 4 | P | 95.5 | 94 | R |
| quadratic | (240, 200) | 48.2 | 47 | R | 0.0 | 0 | R | 51.8 | 53 | R |
| cubic | (240, 200) | 70.0 | 67 | R | 0.0 | 0 | R | 30.0 | 32 | R |
| linear | (480, 400) | 1.5 | 1.5 | R | 0.1 | 0 | R | 98.4 | 98 | R |
| quadratic | (480, 400) | 54.6 | 52 | R | 0.0 | 0 | R | 45.3 | 48 | R |
| cubic | (480, 400) | 76.1 | 75 | R | 0.0 | 0 | R | 23.9 | 24 | R |

The text of Section 5 quotes about 70 % and 30 % for `a = 6` and `a = 2` in the
linear base case; against 30 % the share of `a = 2` is partially reproduced.

**Linear base case, sensitivity of the gap.** The interior share is not
reproduced. It was recomputed on a finer time grid
(`exp3_check_summary.csv`) and with a unit amount step
(`exp3_step_check_summary.csv`).

| run | N | step | interior | paper | verdict | a = 2 | paper | verdict |
|---|---|---|---|---|---|---|---|---|
| main | 480 | 0.5 | 2.3 | 1 | NR | 22.4 | 28 | P |
| finer time grid | 960 | 0.5 | 2.4 | 1 | NR | 20.6 | 28 | P |
| unit amount step | 480 | 1 | 1.8 | 1 | NR | 22.8 | 28 | P |

Neither the time grid nor the amount step closes the gap, and the gap of the
interior share is several Monte Carlo standard errors (0.13 points at most). Its
cause was not identified. For the linear function the ratio `a / tau(a)` is
constant, and the paper does not specify how the strategy is traced. The
finer-grid run is saved for the linear case only: the other two base cases
exceeded the replication's time limit. `python -m exp.exp3 --check` runs all
three in about 70 minutes.

**Quadratic base case by amount.** The paper's text gives the shares of 3, 4 and
5 MWh.

| amount | step 0.5 (main run) | verdict | step 1 (`exp3_step_check_shares.csv`) | verdict | paper |
|---|---|---|---|---|---|
| 3 | 10.6 | P | 18.1 | R | 20 |
| 4 | 11.9 | P | 23.6 | R | 23 |
| 5 | 5.9 | NR | 12.2 | R | 13 |

With the step 0.5 of Table 3, the half-integer amounts 3.5, 4.5 and 5.5 take
14.2, 9.1 and 3.9 %. With a unit step the same code gives the paper's three
shares, an interior share of 53.9 % (paper 57) and 46.0 % at `a = 6` (paper 42).
The quadratic shares of the paper therefore appear to correspond to a unit
amount step, although its cubic chart shows half-integer amounts. The main run
keeps the step 0.5.

**Cubic panels by amount.** Bar values as read from the chart of Figure 2; only
amounts whose value can be read are listed (`exp3_shares.csv`).

| (beta, lambda) | amount | 3.5 | 4 | 4.5 | 5 | 5.5 |
|---|---|---|---|---|---|---|
| (120, 100) | ours | 12.5 | 23.2 | 29.9 | 10.8 | 4.2 |
| (120, 100) | paper | 9 | 34 | 25 | 9 | 3 |
| (120, 100) | verdict | P | P | P | P | P |
| (480, 400) | ours | | 21.5 | 23.8 | | 12.8 |
| (480, 400) | paper | | 27 | 20 | | 10 |
| (480, 400) | verdict | | P | P | | P |

The interior totals of these panels agree with the paper, but their allocation
across the interior amounts is only partially reproduced: the paper has more
weight on 4 MWh and less on the neighbouring amounts. The cause was not
identified.

**Table 6** (cubic waiting time, interior share).

| M | (120, 100) | paper | verdict | (480, 400) | paper | verdict |
|---|---|---|---|---|---|---|
| 24 | 60.6 | 57.3 | R | 43.6 | 41.5 | R |
| 48 | 80.9 | 78.5 | R | 76.1 | 75.0 | R |
| 72 | 82.7 | 80.5 | R | 76.9 | 75.8 | R |

Monte Carlo standard errors of the interior shares are at most 0.54 percentage
points.

**Qualitative statements.**

- Linear waiting is almost bang-bang (at least 97 % of decisions at 2 or 6):
  reproduced.
- Quadratic and cubic waiting give mostly interior amounts for (120, 100):
  reproduced.
- Larger `beta` and `lambda` move amounts upwards: the mean amount per exercise
  (`volume_per_path / exercises_per_path`) rises from 5.06 to 5.86 and 5.98
  (linear), 4.87 to 5.15 and 5.19 (quadratic), 4.64 to 4.94 and 4.96 (cubic):
  reproduced.
- The interior share of the cubic case rises with `M` for both spike pairs:
  reproduced.

The discounted payoff of the traced strategy (`value_simulated`) is 0.4 to 1.1 %
below the Chebyshev value of the same case.

## Long-run volume-rate analysis: interior maximizers of the ratio a/tau(a) for waiting time functions

`R(a) = a / tau(a)` in MWh per year on `[2, 6]`
(`exp4_maximisers.csv`, `exp4_attainment.csv`, `exp4_volume_rate.png`).

| waiting time | a* | paper | R* | verdict |
|---|---|---|---|---|
| linear (i=1) | ratio constant | ratio constant | 365.00 | reproduced |
| quadratic (i=2) | 3.4641 (= sqrt 12) | 3.46 | 498.60 | reproduced |
| cubic (i=3) | 3.8216 (root of a³ - 3a² - 12) | 3.82 | 586.63 | reproduced |

For comparison, the ratio of the polynomial waiting time of Case 1 is largest at
the lower bound (`a = 2`, `R* = 345.79`) and that of the exponential waiting time
of Case 2 at the upper bound (`a = 6`, `R* = 384.12`).

The bound `sum a_i <= T R* + 6` was checked for every waiting function and
horizons `T` of 60 days, 1, 2, 5, 10 and 20 years with 2000 random admissible
strategies: no violation. Repeating `a*` every `tau(a*)` years gives a volume
within 6 MWh of `T R*` at every horizon, and its volume per year approaches `R*`
(20 years: quadratic 498.66, cubic 586.81). Verdict: reproduced.

## Deviations from the paper

- **Truncated domain.** The paper does not specify how probability mass leaving
  the truncated `(x, y)` domain is treated. It contributes zero to `P_h V`.
- **Fourier integral.** The paper gives the truncation `U` and the step `du`
  (Table 3). The integral is evaluated by the trapezoidal rule on `[0, U]`;
  `G_nu` is computed with 256-node Gauss-Legendre quadrature, which the paper
  does not specify.
- **Strategy tracing.** Section 5 traces the strategy back from the results of
  Algorithm 1 without specifying the procedure. Here `(X, Y)` is simulated exactly
  on the time grid (4000 paths, fixed seed), the maximising decision is recorded at
  every path state, and the decisions are followed forward from `z = 0`. After an
  exercise the next decision is at the first grid time not earlier than
  `t + tau(a)`. Paths leaving the truncated domain are clipped to it.
- **Time grid of the strategy runs.** The paper does not specify `N` for Figure 2
  and Table 6; `N = 480` is used.
- **Linear base case.** The interior share is 2.3 % against 1 % in the paper, and
  the share of `a = 2` is 22.4 % against about 28 %; the cause was not identified.
- **Cubic shares by amount.** The allocation across interior amounts differs from
  the chart of Figure 2 (for example 23.2 % against 34 % at 4 MWh in the base
  case), while the interior totals agree; the cause was not identified.
- **Quadratic shares by amount.** The shares of 3, 4 and 5 MWh differ materially
  from the paper with the step 0.5 of Table 3 and agree with it for a unit step
  (see the experiment's section).

## Not reproduced

Nothing to report.

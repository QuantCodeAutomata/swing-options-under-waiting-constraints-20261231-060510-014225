# Results

**Swing options under waiting constraints**, Regragui, Vanmaele and Benth,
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

## Not reproduced

Nothing to report.

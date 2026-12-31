"""Parameters of all experiments.

Sources refer to Regragui, Vanmaele and Benth, "Swing options under waiting
constraints" (arXiv:2612.48194v1, 2026).
"""

# ---------------------------------------------------------------------------
# Electricity price model (Table 1)
# ---------------------------------------------------------------------------
MU = 80.0  # constant seasonality level of X [EUR/MWh]; Table 1
ALPHA = 10.0  # mean-reversion speed of X [1/year]; Table 1
SIGMA = 30.0  # volatility of X [EUR/MWh/sqrt(year)]; Table 1
BETA = 120.0  # mean-reversion speed of the spike factor Y [1/year]; Table 1
LAMBDA = 100.0  # Poisson jump intensity [1/year]; Table 1
P_HAT = 0.5  # probability of an upward jump (Kou density) [-]; Table 1
ETA_1 = 0.05  # decay rate of upward jumps [MWh/EUR]; Table 1
ETA_2 = 0.06  # decay rate of downward jumps [MWh/EUR]; Table 1

# ---------------------------------------------------------------------------
# Swing contract (Table 2)
# ---------------------------------------------------------------------------
MATURITY = 60.0 / 365.0  # contract maturity T [years]; Table 2
RATE = 0.03  # risk-free rate r [1/year]; Table 2
STRIKE = 90.0  # strike K [EUR/MWh]; Table 2
L_LOWER = 2.0  # minimum exercise amount [MWh]; Table 2
L_UPPER = 6.0  # maximum exercise amount [MWh]; Table 2
VOLUME_CAP = 12.0  # global volume constraint M [MWh]; Table 2
DAYS_PER_YEAR = 365.0  # day count of the waiting-time functions; Section 5

# ---------------------------------------------------------------------------
# Dynamic Chebyshev approximation (Table 3)
# ---------------------------------------------------------------------------
DELTA_Z = 0.5  # volume step [MWh]; Table 3
DEGREE = 4  # polynomial degree d per cell and dimension [-]; Table 3
CELLS_X = 48  # number of cells m1 in x [-]; Table 3
CELLS_Y = 88  # number of cells m2 in y [-]; Table 3
X_HALF_WIDTH_STD = 6.0  # x-domain mu +/- 6 sigma / sqrt(2 alpha); Table 3
Y_TAIL_MULTIPLE = 16.0  # y-domain [-16/eta2, 16/eta1]; Table 3
QUADRATURE_X = 32  # Gauss-Legendre nodes Q_X for Gamma^X [-]; Table 3
FOURIER_TRUNCATION = 83.33  # truncation U of the Fourier integral; Table 3
FOURIER_STEP_PADDING = 30.0  # du = 2 pi / (y_max - y_min + 30 / min(eta)); Table 3
# Gauss-Legendre nodes for G_nu(theta) = int e^{-i theta zeta} T_nu(zeta) dzeta,
# large enough to be exact to machine precision up to theta = U * cell half-width;
# not specified in the paper.
QUADRATURE_G = 256

# ---------------------------------------------------------------------------
# Experiments 1 and 2: option values under time refinement (Tables 4 and 5)
# ---------------------------------------------------------------------------
TIME_STEPS = (480, 960, 1920, 3840, 7680)  # refinement levels N; Tables 4 and 5
QUERY_STATES = ((50.0, 40.0), (70.0, 5.0), (80.0, -40.0))  # (x, y); Tables 4, 5

# Option values reported in Table 4 (waiting time tau_1), rows ordered as N above
# and columns as QUERY_STATES.
TABLE4_PAPER = (
    (227.7702, 284.0502, 309.8795),
    (231.3702, 287.7067, 313.4677),
    (233.1933, 289.5579, 315.2839),
    (234.1025, 290.4830, 316.1924),
    (234.5542, 290.9436, 316.6455),
)
# Option values reported in Table 5 (waiting time tau_2).
TABLE5_PAPER = (
    (231.3049, 288.4655, 314.8109),
    (234.9588, 292.1808, 318.4607),
    (236.8116, 294.0625, 320.3083),
    (237.7355, 295.0025, 321.2320),
    (238.1940, 295.4698, 321.6921),
)
# Waiting times in days at a = 0, ..., 6 read from the curves of Figure 1.
FIGURE1_AMOUNTS = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0)  # amounts a [MWh]; Figure 1
FIGURE1_DAYS_TAU1 = (0.0, 1.0, 2.1, 3.3, 4.5, 5.7, 7.0)  # Figure 1, polynomial
FIGURE1_DAYS_TAU2 = (0.0, 2.4, 3.8, 4.7, 5.2, 5.5, 5.7)  # Figure 1, exponential

# ---------------------------------------------------------------------------
# Experiment 3: optimal exercise amounts (Figure 2 and Table 6)
# ---------------------------------------------------------------------------
STRATEGY_STATE = (80.0, 0.0)  # initial (x, y); Figure 2
STRATEGY_POWERS = (1, 2, 3)  # exponent i of tau_i (linear, quadratic, cubic); (5.61)
STRATEGY_SPIKES = ((120.0, 100.0), (240.0, 200.0), (480.0, 400.0))  # (beta, lambda)
FIGURE2_VOLUME_CAP = 48.0  # M of Figure 2 [MWh]
TABLE6_VOLUME_CAPS = (24.0, 48.0, 72.0)  # M of Table 6 [MWh]
TABLE6_SPIKES = ((120.0, 100.0), (480.0, 400.0))  # (beta, lambda) of Table 6
# Time steps N of the strategy solves; not specified in the paper.
STRATEGY_TIME_STEPS = 480
# Time steps of the sensitivity check of the shares; not specified in the paper.
STRATEGY_TIME_STEPS_CHECK = 960
# Amount step (MWh) of the sensitivity run; not in the paper, whose Table 3 gives
# DELTA_Z = 0.5.
STRATEGY_DELTA_Z_CHECK = 1.0
# Waiting-time powers i of the sensitivity run, the cases with a gap to Section 5.
STRATEGY_POWERS_DELTA_Z_CHECK = (1, 2)
# Simulated price paths used to trace the optimal strategy; not specified in the paper.
STRATEGY_PATHS = 4000
SEED = 20261231  # random seed of the price paths; not specified in the paper

# Shares (%) of a = L_lower = 2 and a = L_upper = 6 in Figure 2 (chart readings),
# keyed by (beta, power).
FIGURE2_LOWER_PAPER = {
    (120.0, 1): 28.0, (120.0, 2): 0.0, (120.0, 3): 0.0,
    (240.0, 1): 4.0, (240.0, 2): 0.0, (240.0, 3): 0.0,
    (480.0, 1): 0.0, (480.0, 2): 0.0, (480.0, 3): 0.0,
}
FIGURE2_UPPER_PAPER = {
    (120.0, 1): 71.0, (120.0, 2): 42.0, (120.0, 3): 21.0,
    (240.0, 1): 94.0, (240.0, 2): 53.0, (240.0, 3): 32.0,
    (480.0, 1): 98.0, (480.0, 2): 48.0, (480.0, 3): 24.0,
}
# Shares (%) quoted in the text of Section 5 for the quadratic waiting time with
# (beta, lambda) = (120, 100), keyed by the amount a.
QUADRATIC_AMOUNTS_TEXT_PAPER = {3.0: 20.0, 4.0: 23.0, 5.0: 13.0}
# Interior shares (%) 2 < a < 6 quoted in the text of Section 5, keyed by
# (beta, power).
INTERIOR_TEXT_PAPER = {
    (120.0, 1): 1.0,
    (120.0, 2): 57.0,
    (120.0, 3): 78.0,
    (240.0, 1): 1.0,
    (240.0, 2): 47.0,
    (240.0, 3): 67.0,
    (480.0, 1): 1.5,
    (480.0, 2): 52.0,
    (480.0, 3): 75.0,
}
# Table 6: interior share (%) under the cubic waiting time, keyed by (M, beta).
TABLE6_PAPER = {
    (24.0, 120.0): 57.3,
    (48.0, 120.0): 78.5,
    (72.0, 120.0): 80.5,
    (24.0, 480.0): 41.5,
    (48.0, 480.0): 75.0,
    (72.0, 480.0): 75.8,
}

# ---------------------------------------------------------------------------
# Experiment 4: long-run volume rate a / tau(a) (Section 5)
# ---------------------------------------------------------------------------
RATE_GRID_POINTS = 4001  # points of the a-grid on [L_LOWER, L_UPPER]; not in paper
RATE_HORIZONS_YEARS = (60.0 / 365.0, 1.0, 2.0, 5.0, 10.0, 20.0)  # horizons T [years]
RANDOM_STRATEGIES = 2000  # random admissible strategies per waiting function
A_STAR_PAPER = {2: 3.46, 3: 3.82}  # interior maximisers of a/tau_i(a); Section 5

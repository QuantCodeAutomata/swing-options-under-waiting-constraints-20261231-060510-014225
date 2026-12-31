"""Transition quantities of the two-factor model (eqs. 5.56-5.60).

``X`` is an Ornstein-Uhlenbeck process with constant level ``mu`` and ``Y`` a
mean-reverting compound Poisson process with Kou double-exponential jumps. The
functions return the expectations of the cell basis functions, one row per
starting point and one column per ``(cell, rho)`` pair.
"""

import numpy as np
from numpy.polynomial import chebyshev, legendre

from src.chebyshev import Grid1D, cell_of

_FOURIER_BLOCK = 2048


def x_moments(
    x: np.ndarray, h: float, alpha: float, mu: float, sigma: float
) -> tuple[np.ndarray, float]:
    """Mean ``m_h(x)`` and standard deviation ``sigma_h`` of ``X_h | X_0 = x``.

    Args:
        x: starting values.
        h: horizon in years.
        alpha: mean-reversion speed.
        mu: mean-reversion level.
        sigma: volatility.
    """
    decay = np.exp(-alpha * h)
    std = float(np.sqrt(sigma**2 / (2 * alpha) * -np.expm1(-2 * alpha * h)))
    return mu + (np.asarray(x, dtype=float) - mu) * decay, std


def gamma_x(
    h: float,
    points: np.ndarray,
    grid: Grid1D,
    alpha: float,
    mu: float,
    sigma: float,
    quadrature: int,
) -> np.ndarray:
    """``Gamma^X_{i,rho}(h; x)`` by Gauss-Legendre quadrature, eq. (5.58).

    Args:
        h: horizon in years.
        points: starting values ``x``.
        grid: cell partition of the x-domain.
        alpha: mean-reversion speed.
        mu: mean-reversion level.
        sigma: volatility.
        quadrature: number of Gauss-Legendre nodes ``Q_X``.

    Returns:
        Array ``(n_points, cells * (d+1))``.
    """
    if h <= 0:
        raise ValueError("the horizon h must be positive")
    zeta, omega = legendre.leggauss(quadrature)
    mean, std = x_moments(np.atleast_1d(points), h, alpha, mu, sigma)
    half = grid.half_width
    abscissae = grid.edges[:-1, None] + half + half * zeta[None, :]
    basis = chebyshev.chebvander(zeta, grid.degree)
    standardised = (abscissae[None, :, :] - mean[:, None, None]) / std
    density = np.exp(-0.5 * standardised**2)
    values = half / (std * np.sqrt(2 * np.pi)) * ((density * omega) @ basis)
    return values.reshape(len(values), -1)


def jump_characteristic_function(
    u: np.ndarray,
    h: float,
    beta: float,
    lam: float,
    p_hat: float,
    eta_1: float,
    eta_2: float,
) -> np.ndarray:
    """``psi_h(u) = E[exp(i u Z_h)]`` of the jump integral, eq. (5.59).

    Args:
        u: Fourier variable.
        h: horizon in years.
        beta: mean-reversion speed of the spikes.
        lam: jump intensity.
        p_hat: probability of an upward jump.
        eta_1: decay rate of upward jumps.
        eta_2: decay rate of downward jumps.
    """
    u = np.asarray(u, dtype=float)
    decay = np.exp(-beta * h)
    up = np.log((eta_1 - 1j * u * decay) / (eta_1 - 1j * u))
    down = np.log((eta_2 + 1j * u * decay) / (eta_2 + 1j * u))
    return np.exp(lam * p_hat / beta * up + lam * (1 - p_hat) / beta * down)


def chebyshev_fourier_integrals(
    theta: np.ndarray, degree: int, quadrature: int
) -> np.ndarray:
    """``G_nu(theta) = int_{-1}^{1} exp(-i theta zeta) T_nu(zeta) dzeta``.

    Args:
        theta: frequencies.
        degree: highest polynomial degree.
        quadrature: number of Gauss-Legendre nodes.

    Returns:
        Complex array ``(len(theta), degree + 1)``.
    """
    zeta, omega = legendre.leggauss(quadrature)
    weighted = chebyshev.chebvander(zeta, degree) * omega[:, None]
    theta = np.asarray(theta, dtype=float)
    result = np.empty((len(theta), degree + 1), dtype=complex)
    for start in range(0, len(theta), _FOURIER_BLOCK):
        block = slice(start, start + _FOURIER_BLOCK)
        result[block] = np.exp(-1j * np.outer(theta[block], zeta)) @ weighted
    return result


def fourier_nodes(truncation: float, step: float) -> tuple[np.ndarray, np.ndarray]:
    """Nodes ``u_k = k du`` on ``[0, U]`` and their trapezoidal weights.

    Args:
        truncation: upper integration limit ``U``.
        step: spacing ``du``.
    """
    count = int(round(truncation / step))
    if count < 1:
        raise ValueError("the truncation must cover at least one step")
    nodes = step * np.arange(count + 1)
    weights = np.full(count + 1, step)
    weights[[0, -1]] = step / 2
    return nodes, weights


def gamma_y(
    h: float,
    points: np.ndarray,
    grid: Grid1D,
    beta: float,
    lam: float,
    p_hat: float,
    eta_1: float,
    eta_2: float,
    truncation: float,
    step: float,
    quadrature_g: int,
) -> tuple[np.ndarray, np.ndarray]:
    """``Gamma^Y_{j,nu}(h; y)`` by Parseval inversion, eq. (5.60).

    Args:
        h: horizon in years.
        points: starting values ``y``.
        grid: cell partition of the y-domain.
        beta: mean-reversion speed of the spikes.
        lam: jump intensity.
        p_hat: probability of an upward jump.
        eta_1: decay rate of upward jumps.
        eta_2: decay rate of downward jumps.
        truncation: Fourier truncation ``U``.
        step: Fourier step ``du``.
        quadrature_g: Gauss-Legendre nodes for ``G_nu``.

    Returns:
        ``(no_jump, jump)``, both ``(n_points, cells * (d+1))``, with
        ``Gamma^Y = no_jump + jump``. ``no_jump`` is the point-mass term
        ``exp(-lambda h) T_nu(y_j(y~)) 1_{cell j}(y~)`` with
        ``y~ = exp(-beta h) y``; ``jump`` is the Fourier integral.
    """
    if h <= 0:
        raise ValueError("the horizon h must be positive")
    points = np.atleast_1d(np.asarray(points, dtype=float))
    degree, half, size = grid.degree, grid.half_width, grid.degree + 1
    shifted = np.exp(-beta * h) * points
    atom = np.exp(-lam * h)

    no_jump = np.zeros((len(points), grid.cells * size))
    cell = cell_of(grid, shifted)
    local = (shifted - grid.edges[cell] - half) / half
    basis = chebyshev.chebvander(local, degree)
    columns = cell[:, None] * size + np.arange(size)
    np.put_along_axis(no_jump, columns, atom * basis, axis=1)

    u, weights = fourier_nodes(truncation, step)
    density = jump_characteristic_function(u, h, beta, lam, p_hat, eta_1, eta_2)
    spectrum = weights * (density - atom)
    g = chebyshev_fourier_integrals(u * half, degree, quadrature_g)
    centres = grid.edges[:-1] + half
    # Re[sum_k a_k(y~) b_k(j, nu)] with a = e^{iu y~} w (psi - atom) and
    # b = e^{-iu ybar_j} G_nu(u delta), accumulated over blocks of u.
    jump = np.zeros((len(points), grid.cells * size))
    for start in range(0, len(u), _FOURIER_BLOCK):
        block = slice(start, start + _FOURIER_BLOCK)
        a = np.exp(1j * np.outer(shifted, u[block])) * spectrum[block]
        phase = np.exp(-1j * np.outer(u[block], centres))
        b = (phase[:, :, None] * g[block, None, :]).reshape(len(phase), -1)
        # contiguous copies let numpy hand the real products to BLAS
        a_re, a_im = a.real.copy(), a.imag.copy()
        jump += a_re @ b.real.copy() - a_im @ b.imag.copy()
    jump *= half / np.pi
    return no_jump, jump

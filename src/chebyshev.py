"""Piecewise Chebyshev representation on a uniform cell partition (eqs. 5.53-5.54).

Each of the ``cells`` uniform cells carries ``degree + 1`` Chebyshev-Lobatto
nodes. Neighbouring cells share their end points, so node values are stored
once on the ``cells * degree + 1`` distinct nodes in increasing order.
"""

from typing import NamedTuple

import numpy as np
from numpy.polynomial import chebyshev


class Grid1D(NamedTuple):
    """Uniform cell partition with Chebyshev-Lobatto nodes."""

    edges: np.ndarray
    nodes: np.ndarray
    degree: int

    @property
    def cells(self) -> int:
        """Number of cells."""
        return len(self.edges) - 1

    @property
    def half_width(self) -> float:
        """Half width of one cell."""
        return float(self.edges[-1] - self.edges[0]) / (2.0 * self.cells)


def make_grid(lower: float, upper: float, cells: int, degree: int) -> Grid1D:
    """Build the uniform partition of ``[lower, upper]`` with Lobatto nodes.

    Args:
        lower: left end of the truncated domain.
        upper: right end of the truncated domain.
        cells: number of uniform cells.
        degree: polynomial degree ``d`` on each cell.
    """
    if not (upper > lower and cells >= 1 and degree >= 1):
        raise ValueError("need upper > lower, cells >= 1 and degree >= 1")
    edges = np.linspace(lower, upper, cells + 1)
    half = (upper - lower) / (2.0 * cells)
    reference = np.cos(np.arange(degree, -1, -1) * np.pi / degree)  # increasing
    inner = edges[:-1, None] + half + half * reference[None, :-1]
    nodes = np.append(inner.ravel(), upper)
    return Grid1D(edges=edges, nodes=nodes, degree=degree)


def coefficient_matrix(degree: int) -> np.ndarray:
    """Matrix mapping values at ``cos(p pi / d)``, p = 0..d, to coefficients.

    Implements eq. (5.54) in one dimension:
    ``c_rho = beta_rho / d * sum_p w_p V(x_p) cos(rho p pi / d)``.

    Args:
        degree: polynomial degree ``d``.
    """
    index = np.arange(degree + 1)
    beta = np.where((index == 0) | (index == degree), 1.0, 2.0)
    weights = np.where((index == 0) | (index == degree), 0.5, 1.0)
    cosines = np.cos(np.outer(index, index) * np.pi / degree)
    return beta[:, None] / degree * cosines * weights[None, :]


def local_node_index(grid: Grid1D, cell: np.ndarray) -> np.ndarray:
    """Global node index of the local nodes p = 0..d of the given cells.

    Local node p sits at ``cos(p pi / d)``, so p = 0 is the right end point.

    Args:
        grid: cell partition.
        cell: cell indices.
    """
    p = np.arange(grid.degree + 1)
    return np.asarray(cell)[..., None] * grid.degree + (grid.degree - p)


def node_to_coefficient(grid: Grid1D) -> np.ndarray:
    """Dense matrix ``(cells*(d+1), n_nodes)`` from node values to coefficients.

    Args:
        grid: cell partition.
    """
    size = grid.degree + 1
    matrix = np.zeros((grid.cells * size, len(grid.nodes)))
    local = coefficient_matrix(grid.degree)
    index = local_node_index(grid, np.arange(grid.cells))
    for cell in range(grid.cells):
        matrix[np.ix_(np.arange(cell * size, (cell + 1) * size), index[cell])] = local
    return matrix


def cell_of(grid: Grid1D, points: np.ndarray) -> np.ndarray:
    """Cell containing each point, using half-open cells ``[x_i, x_{i+1})``.

    The last cell is closed. A point is assigned to exactly one cell, which
    matters for point masses located on a cell edge.

    Args:
        grid: cell partition.
        points: evaluation points.
    """
    position = (np.asarray(points, dtype=float) - grid.edges[0]) / (2 * grid.half_width)
    return np.clip(np.floor(position).astype(np.int64), 0, grid.cells - 1)


def interpolation_weights(
    grid: Grid1D, points: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Weights of the cell expansion (5.53) on the node values.

    Args:
        grid: cell partition.
        points: evaluation points inside the domain.

    Returns:
        ``(index, weights)`` of shape ``(n_points, d+1)`` with
        ``f(points[k]) = sum_p weights[k, p] * values[index[k, p]]``.
    """
    points = np.atleast_1d(np.asarray(points, dtype=float))
    lower, upper = grid.edges[0], grid.edges[-1]
    if np.any(points < lower - 1e-9) or np.any(points > upper + 1e-9):
        raise ValueError("evaluation point outside the truncated domain")
    cell = cell_of(grid, points)
    centre = grid.edges[cell] + grid.half_width
    local = (points - centre) / grid.half_width
    basis = chebyshev.chebvander(local, grid.degree)
    weights = basis @ coefficient_matrix(grid.degree)
    return local_node_index(grid, cell), weights


def evaluation_matrix(grid: Grid1D, points: np.ndarray) -> np.ndarray:
    """Dense ``(n_points, n_nodes)`` version of :func:`interpolation_weights`.

    Args:
        grid: cell partition.
        points: evaluation points inside the domain.
    """
    index, weights = interpolation_weights(grid, points)
    matrix = np.zeros((len(index), len(grid.nodes)))
    np.put_along_axis(matrix, index, weights, axis=1)
    return matrix

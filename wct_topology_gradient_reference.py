"""Reference vertexwise finite-difference gradient for topology-flow audit (#14).

The historical wct_topology_flow.energy_gradient shifts *all* vertices in
one direction and measures an exactly zero rigid-translation derivative.
This explicit opt-in O(N) reference instead perturbs one vertex at a time.
It is not claimed to be a certified converged derivative, energy-stable
integrator, topology preserving evolution or physical folding algorithm.
"""
import cupy as cp

from wct_topology_flow import total_energy


def vertexwise_fd_gradient(points, sa_weight=50.0, h=1e-3):
    """Coordinate finite differences of the implemented discrete energy.

    h>0 is assumed; require a finite (n,3) floating-point array.
    This returns the true per-coordinate *finite-difference proxy*, not
    the old bulk-translation derivative (which is exactly 0 analytically).
    """
    if h <= 0:
        raise ValueError("h must be strictly positive")
    if getattr(points, "ndim", None) != 2 or points.shape[1] != 3:
        raise ValueError("points must have shape (N,3)")
    gradient = cp.zeros_like(points, dtype=cp.float64)
    for i in range(points.shape[0]):
        for axis in range(3):
            plus = points.copy()
            minus = points.copy()
            plus[i, axis] += h
            minus[i, axis] -= h
            gradient[i, axis] = (total_energy(plus, sa_weight)
                                 - total_energy(minus, sa_weight)) / (2*h)
    return gradient

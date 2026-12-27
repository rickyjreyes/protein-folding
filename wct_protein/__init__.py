"""Curvature-torsion spectral analysis of protein C-alpha backbones.

Reference implementation of the reduced operator

    H = -d^2/ds^2 + w_k kappa(s)^2 + w_t tau(s)^2,   w_k = w_t = 2/3 by default

used in R. J. Reyes, "Wave Confinement Theory: Spectral Scale Invariance from
Elementary Particles to the Cosmos" (doi:10.5281/zenodo.25682647), together with
independent cross-checks, knot identification and control analyses.

This package characterises the geometry of experimentally determined
structures. It does not predict structures or simulate folding.
"""

__version__ = "0.1.0"
EQUAL_FRAME_WEIGHTS = (2.0 / 3.0, 2.0 / 3.0)

# PDB pseudo-dihedral transport, issue #20

The source \`wct_pdb_transport.py\` computes four-point pseudo-dihedral
angle proxies on an *open* chain of Cα vertices. The edge vector and
cross-product normal calculations are translation invariant. The Lean
file \`PDBDihedralTransport.lean\` models the two exact inputs to
\`numpy.arctan2(y, x)\` and proves their invariance.

The true geometric normal requires nonzero edges and noncollinear adjacent
bonds. The code replaces singular normalization by division through
\`norm+1e-8\`: this makes a computable proxy, **not** a geometric Frenet
frame at a singular configuration.

The source-level Python regression explicitly demonstrates that a
collinear chain yields all-zero angles and is nevertheless classified
as 'closed' by the numeric proxy. It also exercises the asymmetric
one-sided modulo test. Symmetric circular distance is mathematically
different from \`abs(mod(theta,2*pi))\`.

No current theorem establishes orientation-reversal sign covariance,
holonomy of a connection along a closed path, or a physically meaningful
quantization law. Thus issue #20 remains **PARTIAL**.

Build: \`cd lean && lake exe cache get && lake build\`.
Regression: \`python -m unittest discover -s tests -p 'test_*.py' -v\`.

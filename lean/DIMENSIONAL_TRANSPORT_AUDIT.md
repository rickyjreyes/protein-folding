# Dimensional transport statistic counterexample (#17)

Source: \`wct_dimensional_locking.py::transport_angle\`.

The implemented statistic is an unsigned sum of \`arccos\` of clipped
normalized adjacent tangent dot products. An isometric embedding from
three into four dimensions obtained by appending a zero coordinate preserves
every edge norm, normalized dot product, and angle. Thus it preserves the
complete turning sum. The invariance applies to closed nondegenerate polygons,
including the four-vertex square in the source-level regression fixture.

Lean declarations:
* \`norm4_embed3\`
* \`inner4_embed3\`
* \`normalize4_embed3\`
* \`turn_embed3\`
* \`turningScore_embedding\`

Python test: \`tests/test_dimensional_locking_embedding.py\`.

The same Python regression demonstrates that the source's one-sided
\`abs(mod(phi, 2*pi)) < TOL\` is asymmetric about each multiple of \`2*pi\`.
A circular distance should use \`min(r, 2*pi-r)\` for \`r=mod(phi,2*pi)\`.

A tangent turning-angle sum is not the ordered product of frame transports.
A genuine holonomy requires a specified connection and transport prescription.
Different randomized survival fractions between dimensions therefore cannot
establish a prohibition on four-dimensional closure.

The Lean proof models exact real arithmetic. It does not certify CuPy
floating-point accuracy or the stochastic trial outcomes.

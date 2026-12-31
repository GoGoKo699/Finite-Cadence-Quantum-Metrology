# Three spins or four under shared noise

Under shared Brownian offset and slope noise, three spins need order T² cells for T^(−1/4) resolution. A fourth spin reaches this scale with the allowed linear cell budget.

## A cadence bound that survives moving the sensors

The fixed-generator cadence argument prices a prescribed commuting signal by its polynomial degree in the noise generators. Spatial imaging adds two difficulties. The controller can change the generator at each boundary, and almost coincident sites can make a spectral interpolation unstable. Here each cell holds at most three sensing spins at fixed positions, with arbitrary ideal boundary control and noiseless ancillas. There is no in-cell correction or noise record.

Compare edges split by half-spacing s and variance v against one edge of variance v + s². Their field difference and its first two derivatives have order at most s⁴. Interpolating at three sites by divided differences therefore keeps the quadratic coefficients bounded by a constant times s⁴, regardless of the gaps. The quadratic position moment of the spin signal is cubic in the two shared noise generators. Expand the product of the offset with the squared slope and eliminate the triple Pauli term using the cubed offset.

For a cell of duration τ at most one, the exact Brownian damping is an overlap of coherent environment states with amplitudes proportional to √τ. Balance creation and annihilation operators in the cubic term of the environment correction. Its coefficient contains 1/√τ, but at least one annihilator acts on the coherent state, restoring √τ. Compressing to the span of the actual environment states keeps that bound. The corrected dilation has zero overlap with its derivative, so different cell derivatives contribute in quadrature even under classical feedback.

Thus distinguishability is bounded by a constant times √M s⁴. A separate elapsed-time bound costs T s⁴. Both limits are attained by a protected second difference, spending order D² cells for coherent duration D and counting phase unwrapping. With four equally spaced spins the signs (1, −1, −1, 1) annihilate offset and slope exactly. At spacing π/6 they preserve every measured harmonic and eliminate the need for repeated short correction cells.

## Proof and checks

The [full derivation in Magnetic-Edge-Resolution](https://github.com/GoGoKo699/Magnetic-Edge-Resolution/blob/7648aa282b78b1d8b67dd401a685209c863b5ec1/science/edge-cadence.md) gives the hypotheses, proof and limits. The [original account](https://github.com/GoGoKo699/Finite-Cadence-Quantum-Metrology/tree/937a0a12b1620a954d112e01f12bb1935d23e730/science) supplies the starting model here.

Run `python3 verification/check_edge_cadence.py` from the repository root to [check the finite example](../verification/check_edge_cadence.py). See the [guided application](../learning/MILESTONES.md) and [overview](../README.md).

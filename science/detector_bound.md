# How much information can one intervention buy?

In the [commuting dephasing model](cadence_budget.md), a qubit with G=Z/2 and jump Z has degree one. Without an environment record the information is at most order T, however fast the corrections. Here the detector reports only the first hit after each recovery. The reported times change the physical channel and the achievable precision.

## A local law with a running clock

One qubit evolves under ωZ/2 and unit-rate Poisson Z flips. The process is independent of the controller and runs even during storage. The detector starts live. A live hit at time t is reported with its exact time at t+1. Until then the detector is blind. Ignored hits leave the recovery time unchanged. All records available by the deadline can be used.

Allow noiseless auxiliaries, instantaneous parameter-independent boundary instruments and classical adaptive timing. Every intervention on the sensor or memory counts. Between interventions only the specified evolution acts. The controller can wait, set timers and process classical records. Bound both elapsed time T and the intervention count M on every run. Write F* for optimal classical Fisher information at ω=0. Uniformly for large budgets,

```math
F^*(T,M)=\Theta\!\left(\min\{M,T^2\}\right).
```

In particular T^(3/2) information requires order T^(3/2) interventions and that order suffices. This is a local information theorem. The project's global risk laws use their own access models.

The [construction with delayed retrieval](https://github.com/GoGoKo699/Detector-Dead-Time-Metrology/blob/5a2a0c1bafbd131b9e8544268e4661da10a46e05/science/swap.md) realizes each physical Z as a swap of the current logical qubit with a fresh memory qubit. At zero, the first odd slot stores the state out of reach of all later swaps. The delayed mark selects a slot. A positive even count there costs order 1/K in mean contrast for K slots per fixed live window, while the phase slope stays bounded below. Repeating blocks of K cycles gives order K² information per block at order K² interventions and order K elapsed time, with a common hard cutoff. The companion gives the exact channel and the budget rounding.

This page proves necessity. It extends the [zero-drift argument](cadence_budget_converse.md) to a gap whose length can itself depend on reports that arrive while the controller waits.

## Which records can be revealed?

For the upper bound give the controller, **at each intervention**, every registered time up to that boundary, including pending reports. Also give it independent classical decision coins in advance. This only enlarges access. Never reveal an ignored hit. Fix this past, including earlier instrument outcomes. At the start of a gap the residual blind time is known. The gap ends at the next intervention or the deadline, whichever comes first. Write τ for its duration.

No newly registered hit can report in the first unit of the gap. Consequently either τ is a fixed number below one, or τ is at least one almost surely, conditional on this past. In the second case the end can depend on future reports. Reveal all registered times through the end there. The original delayed controller is simulated by ignoring the advance information. The process beyond the gap keeps its actual residual blind time.

Let y contain the visible stopped history of this gap, including its duration, and D its total blind duration. Given y, the hidden count is Poisson with mean D. Indeed one can generate the detector by drawing the next live waiting time from an independent exponential at each recovery, then filling the blind intervals with independent Poisson processes. This includes the residual blind prefix and a possibly truncated final interval. Neither the next registration nor the stopping rule reads those processes. Independent increments also give fresh hidden noise after a cut inside an unfinished blind period. Thus y has a parameter-independent conditional law and D is a function of y. Quantum measurement outcomes at the **end** are generated after this channel.

## The short-gap calculation

For fixed duration h at most one, clip the initial blind remainder to d in [0,h]. With probability exp(−(h−d)) there is no new mark and D=d. A first mark at offset x from the end of the blind prefix has density exp(−x) for 0 ≤ x ≤ h−d and gives D=h−x. Hence

```math
\mathbb E D=h-1+e^{-(h-d)}
\ge h-1+e^{-h}
=h^2\int_0^1 (1-z)e^{-hz}\,dz
\ge h^2/e .
```

In particular a live start has mean hidden duration asymptotic to h²/2. Writing Δ for the remaining time after the first mark in a live cell, the **hidden** odd probability is (1−exp(−2Δ))/2. The known first kick reverses that parity for the total slot. The detector and the hidden count are different records.

## A gauge on hidden indices only

Work conditionally on the starting history. All expectations below average over the gap's visible law. The known kicks multiply by a known power of Z, which commutes with every term and can be factored out. Set

```math
p=(1+e^{-2D})/2,\quad q=1-p,\quad g=\sqrt{pq},
\qquad A=\mathbb E g^2,\quad B=\mathbb E[\tau e^{-4D}].
```

For each visible y, the Kraus column, integrated against its probability law, is

```math
K_y=\begin{pmatrix}\sqrt p\, I\\ \sqrt q\, Z\end{pmatrix}
e^{-i\omega\tau Z/2}.
```

Keep y accessible and an immutable copy in the dilation. Only the two Kraus indices **within** y can be mixed by the following environment unitary. Use exp(iω f X) on those indices with

```math
f=\tau g + \frac{B g}{4A}.
```

Zero duration uses the identity instead. This is a proof device. It gives the controller no parity information. For the resulting isometry V, differentiating and using the pullback of X, namely 2gZ, gives

```math
\begin{aligned}
V^\dagger\dot V
 &=i\mathbb E[2fg-\tau/2]Z=0,\\
\dot V^\dagger\dot V
 &=\mathbb E[(f-\tau g)^2+\tau^2 e^{-4D}/4]I\\
 &=\left(\frac{B^2}{16A}
   +\frac{\mathbb E[\tau^2 e^{-4D}]}4\right)I .
\end{aligned}
```

The first equality uses 4g²=1−exp(−4D). Cancellation takes place **after averaging** over the visible output of this gap, separately at every incoming history. A live no-mark outcome alone is unitary. Attempting to cancel its tangent within that outcome would fail.

## Uniform cost even for a stopped long gap

For deterministic h in (0,1], concavity on [0,1] and the short-gap estimate imply

```math
4A=\mathbb E(1-e^{-4D})\ge (1-e^{-4})h^2/e .
```

Here f=hg/(4A) and the squared derivative norm is h²/(16A)−h²/4, uniformly bounded. For longer waits a deterministic-duration calculation alone would leave an adaptive stopping gap.

Extend the exogenous detector for analysis, and write Dₙ for accumulated blindness over the first n time units from this gap's start. The unit estimate is uniform over initial clocks. Conditioning at consecutive integer times gives

```math
\mathbb E e^{-4D_n}\le \eta^n,
\qquad \eta=1-(1-e^{-4})/e\lt 1 .
```

If τ≥1, then 4A≥1−η. On n ≤ τ < n+1 the actual D is at least Dₙ. Dropping the indicator after this comparison yields

```math
B^2\le\mathbb E[\tau^2 e^{-4D}]
\le \sum_{n\ge1}(n+1)^2\eta^n\lt\infty.
```

The first inequality is Cauchy–Schwarz. This bounds the tangent cost by an absolute constant even if the controller waits for a favorable visible pattern. No independence between τ and D was used.

## Composition and time

Purify all boundary instruments, keep immutable copies of classical histories and pad stopped branches by identities. At most M+1 gaps occur, including the final wait. Derivative contributions from distinct gaps are orthogonal because the later insertion contains V†V′=0 as an operator at every incoming history. Future controls can use the output y since subsequent isometries cancel in that inner product. Continuous histories use the same argument with integrals. The preceding derivative bounds hold at every frequency for the chosen gauges, so difference quotients on each incoming branch are uniformly norm bounded even for arbitrarily short gaps. The resulting pure-state Fisher bound is at most four times the sum of those squared norms. Discarding systems and measuring gives F ≤ C(M+1).

For the independent time ceiling use the original, ungauged dilation and condition on a complete exogenous Poisson path, sampled independently of ω. Even if the path is supplied in advance, a gap of length τ contributes derivative norm at most τ/2. With the path and incoming record fixed, the next duration is determined. Induction with remaining budget t bounds the controlled continuation by (t−τ)/2, since the alternative outcome histories are orthogonal. The triangle inequality gives t/2 overall. Averaging the path or forgetting it cannot increase information beyond T².

[Gauge check](../verification/check_detector.py) · [Model](model.md) · [Related work](../references/RELATED_WORK.md) · [Overview](../README.md)

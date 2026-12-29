# One message to the compensation field

How much information must the field controller receive to unlock inverse-square precision? There is a difference between how finely a field can be set and how often it can depend on the data. Here every real setting is calibrated. Only one schedule choice may depend on the experiment.

## Model and result

Use the [transverse cell](grid_upper.md) with known positive flip rate $`\gamma`$, fixed duration $`\tau\gt0`$, fixed band $`[-W,W]`$ of positive width and at most $`N`$ cells. One qubit experiences Hamiltonian $`(\omega-c)Z/2`$ and Poisson flips by $`X`$ during each cell. There is no environment access or control inside a cell. All boundary instruments, coherent storage, resets and the final estimator may use the full available history. All laboratory operations except the physical channel are parameter independent given their records.

Fix before sensing a pilot length, its field schedule and a menu of at most $`K`$ complete suffix schedules. After the pilot a classical index selects one suffix. Every entry in every schedule is a real field value, constant only within its own cell. The index includes all feedback to the field, including any choice of switching time. We use a fixed pilot boundary. A shared parameter-independent seed may randomize the whole design. There is no coherent access to field choices. Unused cells can be filled with discarded probes. The menu counts possible schedules, irrespective of the number of different amplitudes inside one schedule.

Use dimensionless frequency $`x=\tau\omega`$, field $`u=\tau c`$ and half-width $`w_0=\tau W`$. Let $`a=\mathbb E R\gt0`$ for the signed occupation time in [U5](grid_upper.md), and $`D`$ be the radius in U10. For example assume

```math
0\lt w_0\le\min\{D/4,1/64\}.
```

**Theorem.** Uniformly in integers $`K\ge1`$ as $`N`$ grows, the minimax mean-square frequency error satisfies

```math
R^*_{N,K}=\Theta\!\left(N^{-2}+(NK)^{-4/3}\right).
```

Constants can depend on the fixed band, rate and duration. Rescaling risk in $`x`$ by $`1/\tau^2`$ gives risk in $`\omega`$. One preset but arbitrarily varying schedule gives order $`N^{-4/3}`$. Order $`\sqrt N`$ choices suffice, and at least this order is necessary, for inverse-square risk. With fixed-length binary encoding the threshold is half a logarithm to base two of the cell count up to bounded additive cost.

## A scan with a preset field

We first cover any known interval $`I`$ of dimensionless length $`b`$ inside the band. The scan uses no field feedback. For a dyadic maximum depth $`L`$ it attains mean-square error $`O(L^{-2})`$ with

```math
O(L+bL^{3/2})
```

cells. The interval size affects the cost because a coherent probe of depth $`\ell`$ needs a field within order $`1/\sqrt\ell`$ for visibility, whereas its phase can resolve order $`1/\ell`$.

Prepare a logical plus state using the repetition encoding and parity correction of [U3–U6](grid_upper.md). With field $`u`$ the normalized off-diagonal signal after $`\ell`$ cells is $`f(x-u)^\ell`$. Independent repeats measured in two logical quadratures give bounded observations with these real and imaginary means, choosing the sign of the second axis accordingly. For all differences of two band points U12 gives

```math
f(z)=|f(z)|e^{-i\phi(z)},\quad
|f(z)|\ge e^{-z^2},\quad a/2\le\phi'(z)\le2a.
```

Use every depth $`\ell=1,2,4,\ldots,L`$. At each depth prearrange fresh experiments for a net in $`I`$ of covering radius $`1/\sqrt\ell`$ and size $`O(1+b\sqrt\ell)`$. Include one point for a singleton. The entire ordered list of fields and measurements can be fixed before the data arrive.

Start the estimate at the midpoint of $`I`$. Given the previous estimate $`y`$, take the data from the nearest field to $`y`$ at the current depth, with deterministic tie breaking. Restrict the new estimate to

```math
J=I\cap [y-2d/\ell,y+2d/\ell],\quad d=1/32 .
```

Choose the point of this interval whose predicted unit phase is nearest in chord distance to the empirical unit phase. Break ties by smallest coordinate, with any fixed unit direction for zero empirical signal.

While earlier updates succeeded, $`x\in J`$, initially by the band condition. The chosen field satisfies $`|x-u|\le(1+2d)/\sqrt\ell`$, so visibility is at least $`v=\exp(-(1+2d)^2)`$. Across the whole search interval the phase varies by at most $`8ad\lt\pi`$. Points more than $`d/\ell`$ from the truth have unit phase distance at least $`ad/\pi`$, by the lower slope and the chord inequality. If the complex empirical error is at most $`vad/(8\pi)`$, normalization gives directional error at most $`ad/(4\pi)`$. The closest phase then ensures error at most $`d/\ell`$.

The choice uses only earlier depths. Conditional on those observations the selected data therefore obey the same two Hoeffding bounds as for a fixed net point. With $`m`$ repeats per quadrature the conditional probability of a first failure is at most $`4e^{-c_0m}`$ for a fixed positive constant. No union over net points is needed.

Use $`m=\lceil C(1+\log(L/\ell))\rceil`$ with $`C`$ large enough to bound the failure probability by $`(\ell/L)^3`$. If the first failure is at depth $`\ell`$, the remaining shifts including that update sum to at most $`4d/\ell`$. Final error is at most $`6d/\ell`$. Summing the squared bound against first-failure probabilities gives $`O(L^{-2})`$ by a geometric series, including the all-success event. The deterministic cost is bounded by a constant times

```math
\sum_{\ell}\ell(1+b\sqrt\ell)(1+\log(L/\ell)).
```

Summing backwards from $`L`$ proves the scan claim. Unselected data and both quadratures have been paid for.

## Use the message once

Take $`k=\min\{K,\lfloor\sqrt N\rfloor\}`$. For the pilot use the full interval up to the largest dyadic depth at most $`\sqrt N`$ with $`C'\log N`$ repeats per quadrature rounded up. The first-failure bound now gives error at most $`2d/\sqrt N`$ except with probability at most $`N^{-3}`$. This costs $`O(N^{3/4}\log N)=o(N)`$ cells.

Divide the band into $`k`$ equal intervals. Send the index containing the pilot estimate. Prepad each interval by $`2d/\sqrt N`$ on both sides and intersect with the band. On pilot success the selected padded interval contains the truth. Each length is $`O(1/k)`$, so a fresh preset scan on that interval can reach the largest dyadic depth at most

```math
c_1\min\{N,(Nk)^{2/3}\}
```

within the remaining cells for a sufficiently small fixed $`c_1\gt0`$. The suffixes can all be padded to equal cost. The squared error on pilot failure is bounded by the squared band diameter. This proves the claimed upper rate. With one choice the pilot can be omitted.

## Bound a fixed schedule without crossing a singularity

Compare two dimensionless frequencies $`x`$ and $`x+h`$ in the band, with $`0\lt h\le w/2`$. Temporarily fix the entire field list and the initial state. Count entries with $`|x-u|\le w`$ as near and denote their number by $`A`$. Set

```math
B=\sum_{\rm far}\big(1+|x-u|^{-2}\big).
```

The trace distance (half the trace norm of the difference) between final states including all records is at most

```math
C h (A+\sqrt B).
```

To see this, first vary only the far channels along the frequency segment. Keep each near channel **fixed** at its starting value. All boundary operations remain the original ones. For each far entry the absolute detuning stays at least half its starting magnitude. The physical right logarithmic derivative information bound [L13](grid_lower.md) after rescaling to $`x`$ is at most a constant times its summand in $`B`$. The [channel information chain rule](converse_proof.md) bounds the information of any final measurement by $`C B`$ throughout this hybrid path. Frozen channels and all boundary maps are parameter independent on this path, including frozen channels exactly at resonance.

For clarity, fix the optimal binary test of the two endpoints of this path. If its first-outcome probability is $`p(t)`$, classical Fisher information gives $`|p'(t)|\le\sqrt{CB}/2`$. A probability at zero or one has derivative zero at an interior extremum. Alternatively mix the test with an arbitrarily small fair coin and take the limit. Integrate to get the trace bound for the far part. This uses no unbiasedness or invertibility of the final memory state.

Now replace near channels one at a time. For a common jump path the two qubit unitaries differ in operator norm by at most $`h/2`$ because the signed fraction in U5 has absolute value at most one and the final jump parity is common. This bounds the output trace distance even with a reference, by purification, convexity and contraction. Sum over near replacements. Using this last argument for every cell, including classically controlled fields with the same history in each comparison, also gives the unconditional bound $`Nh/2`$. Two interior points spaced by a sufficiently small constant over $`N`$ force risk at least of order $`N^{-2}`$.

## A single index cannot cover every frequency

Condition first on the shared seed. Compare the two post-pilot states, **including** the index, using the fixed-schedule inequality. Send both through the suffix process at the second frequency. Distance cannot increase. For the other term of the triangle inequality, start the two suffix processes on the **same** first-frequency post-pilot state. The index is classical. In each index block we have a common initial state and a fixed field schedule. The bound applies even to the conditional quantum memory. Average with the common branch probabilities, or simply take the largest bound. This avoids differentiating a postselected state or charging an index as if its distribution were independent of the parameter.

Pool the pilot and all suffix lists solely for this bound. There are at most $`KN`$ entries counting multiplicities. Let $`A,B`$ now denote pooled sums. Pilot plus suffix costs at most $`C' h(A+\sqrt B)`$. Average $`x`$ uniformly over the middle half of the fixed band. For each real field the average near indicator is at most $`2w/w_0`$. The far inverse-square integral is at most $`2/w`$ before division by the interval length. Thus for $`w\le1`$

```math
\mathbb E A\le C KNw,\qquad
\mathbb E B\le C KN/w .
```

The bounds are uniform in the seed. Average over it as well, keeping the seed in the data. Concavity of the square root bounds the mean trace distance by

```math
C h\left(KNw+\sqrt{KN/w}\right).
```

For $`K\le\sqrt N`$ take $`w=(NK)^{-1/3}`$ and $`h=c_2 w^2`$. The shifted points stay in the band for large $`N`$. A fixed small enough $`c_2`$ makes this average at most one half. For some pair the trace distance including the seed is therefore at most one half. The nearest-point decision from any estimate has average error probability at least one quarter for that pair. A wrong decision incurs squared loss at least $`h^2/4`$, proving the second lower bound. For larger menus the unconditional time bound suffices.

## What the law prices

A field list with many distinct values can be fixed in advance. Only one small part of that list is nearly resonant for a given input. A message lets the apparatus concentrate long exposures in a narrower interval. This explains why guessing the cost from the number of distinct field values would miss the preset exponent. The [grid result](grid_lower.md) allows repeated choices but limits the physical field values. The present theorem leaves their precision unrestricted and counts possible lists. It gives no tradeoff for several rounds of messages, an unknown calibration offset or a detector with access to jump times.

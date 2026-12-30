# Reproduce the finite checks

These deterministic matrix calculations test vulnerable identities and representative parameter regimes. The [scientific proofs](../science/model.md) establish the general claims. Passing the suite does not independently prove a universal noise-algebra classification or an asymptotic minimax theorem.

## Run

From the repository root, with Python 3:

```bash
python3 -m pip install -r verification/requirements.txt
python3 verification/run_all.py
```

The checked dependency versions are pinned in `requirements.txt`. The runner prints one `PASS` line per successful script, stops on a failure and writes `results/summary.json`. Individual scripts also write their detailed results. Floating-point residuals can vary slightly across numerical libraries and platforms; each script checks scientifically relevant tolerances.

| Script | Independent calculation | Scope |
|---|---|---|
| `check_algebra.py` | Builds the explicit Gram-matrix decoder and compares a Frechet derivative of the physical semigroup with the integrated Heisenberg tangent | 18 cases across a noncommuting $`\mathstrut{M_2\otimes I}`$ algebra and a diagonal qutrit algebra, including zero rates; also checks the four-level HNLS residual and Gaussian kernel positivity |
| `check_exact_cycle.py` | Exponentiates the full sensor–ancilla density-matrix generator and applies parity recovery | 72 exact-channel comparisons and 13,020 finite sign-margin cases |
| `check_grid_upper.py` | Uses an independent two-state telegraph generator to evaluate visibility, phase and classical X/Y processing | 19,200 parameter/width/offset cases; zero rate is included as an identity check, not as a matched-grid lower-bound claim |
| `check_physical_choi.py` | Exponentiates the unrecovered qubit channel and its Frechet derivative, then forms its Choi matrix | 104 cases testing the analytical positive-eigenvalue, derivative and RLD upper bounds |
| `check_fast_separation.py` | Checks the explicit four-level code and its recovered finite-cell response | Finite global-fast-protocol margins and error bounds; the script reports its actual sampled scope |
| `check_cadence_budget.py` | Builds the polynomial syndrome and checks its exact Schur response, the balanced small-cell Kraus gauge and the separate long-cell Gram gauge | 72 finite checks across cubic, quintic and two-jump quintic examples |

The source uses column-stacking for numerical superoperators and explicitly constructs Choi matrices in output-factor-first tensor order. This convention does not change the abstract support or information statements.

## What the checks do not settle

The arbitrary-ancilla adaptive converse uses the cited channel RLD chain rule and the written full-history argument. Numerical eigenvalues do not prove exact Kraus support for all parameters. A finite margin grid does not prove a uniform inequality, and no finite simulation establishes the infinite-horizon rate. The global upper bounds therefore give explicit constants, first-failure risk accounting and deterministic budget selection in their proof files.

These calculations assume the exact mathematical model. They do not simulate faulty recovery, calibration drift, non-Markovian baths, hidden environment monitoring or subcell controls. No laboratory performance or optimal gate count is inferred from them.

## Standalone check for one classical message

From the repository root, run this additional check with Python 3.8 or later and its standard library.

```bash
python3 verification/check_menu.py
```

The script prints JSON to standard output. The main runner includes these results alongside the six earlier checks. A failed test raises an exception.

- **Phase recovery.** With unit cell time, flip rate $`1/2`$ and half bandwidth $`W=1/64`$, the script uses the exact $`f(z)`$ in [U6](../science/grid_upper.md#2-exact-corrected-cell). Each dyadic length $`\ell`$ has a preset net of field midpoints. The previous estimate selects which pair of quadratures to analyze. The check perturbs each quadrature by up to $`1/128`$ and recovers the winding number by comparison with the previous prediction. It also reverses the quadratures from each possible first bad stage through $`L=2^{16}`$. Limiting each move to $`3/(8\ell)`$ should keep the final error below $`1/\ell`$ when the first bad length is $`\ell`$. The 2,592 cases are deterministic perturbations, without Monte Carlo sampling.
- **Cell budget.** For 15 pairs of $`N,K`$ on both sides of the crossover, the check charges the full pilot, then a scan over the maximum padded subband width. Both quadratures and every field are included. It checks the concentration budgets and sums the squared error allowances for first failure. The very large cell counts are evaluated symbolically to accommodate conservative constants. Only the stage totals are computed.
- **Converse.** For eight preset suffixes sharing one pilot, exact rational integration compares the largest near-field slot count at each frequency with the count across the menu. In this example the integrated maximum is three times the single-schedule bound. The script also integrates the inverse squared detuning on far intervals. This tests why the menu size enters the bound. The information inequality for arbitrary quantum memory is a separate analytic step.

## Delayed detector

[check_detector.py](check_detector.py) integrates the no-mark atom and marked outcomes for 20 cells. It checks the channel isometry, the zero-drift tangent and its cost at different initial clock states. Treating the whole live cell as blind gives a detectable residual drift. These examples test the short-cell calculation in the [proof](../science/detector_bound.md). The uniform bound for random stopping uses a separate analytical estimate.

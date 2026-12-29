# v0.30.9 · Repeated Gaussian births and guarded removal in SOC dynamics

**Early growth gave the smallest spinor error in both initial conditions.**
All eight packets carried evolving electronic amplitudes, but only the parent
shape moved. Delayed growth activated a second shape and reached seven
packets. This difference matters when interpreting the apparent advantage of
the larger basis.

The [numerical report](results/v0309_moving_soc_evidence.json) covers 36 runs
and 24 paired removal experiments. The stable package remains v0.27.0.

## Controlled comparison

The [v0.30.8 singlet–triplet model](V308_SOC_SPATIAL.md) uses mass 2, SOC
scale 0.2, width 1.1 and chirp 0.08 in atomic units. The central and displaced
initial conditions are $(q,p)=(0.1,0.3)$ and $(-0.25,0.55)$. Every run uses
the same 111 interior grid points with $h=1/8$ and zero Dirichlet walls at
$\pm 7$. We check activation every 0.005 through $t=0.08$, including in the
two-packet control. This cadence differs from v0.30.8.

| Policy | Birth opportunities | Packets at 0.070 | Moving shapes at 0.070 |
|---|---|---:|---:|
| Two-packet control | Initial birth only | 2 | 2 |
| Early growth | Start at 0 and continue every 0.005 up to the cap of 8 | 8 | 1 |
| Delayed growth | Initial birth, then 0.040 through 0.065 every 0.005 | 7 | 2 |

All three policies start with the same positive momentum displacement. The
first child activates at 0.035 in the control and delayed runs. Early growth
allows several dormant shapes at once, a change from the serial v0.30.7
admission policy. Centers, momenta, widths and chirps remain exactly fixed
during dormancy. Each packet's complete complex four-state spinor evolves
from birth. No coefficient seed, renormalization or phase fitting is used.

## Selection and conditioning

Each new trial uses the current parent geometry. Position and momentum
displacements are $\pm s/\sqrt{\Gamma}$ and $\pm s\sqrt{\Gamma}$, respectively,
for $s=1,2,3$. Each of the twelve signed displacements may be selected once.
The fine-grid endpoint never enters a decision.

For the quadrature-weighted active Jacobian $J$ and candidate block $K$, the
algorithm realifies $J$ and $[K,iK]$. It projects out the existing tangent,
then scores the squared TDSE defect captured by the eight new real directions.
The enlarged solve must reproduce that reduction within absolute tolerance
$10^{-14}$ plus relative tolerance $10^{-5}$. A zero-coefficient append
preserves the original field and energy. The candidate with the largest
admissible gain wins, with dictionary order breaking ties within $10^{-14}$.

With $N$ packets and $A$ active shapes the metric must have rank $8N+4A$.
The new opt-in rank check covers the initial, iterative and final midpoint
evaluations and trial activations. A two-packet regression example has all
four new shape directions locally, yet only 22 of 24 directions survive
the full metric cutoff. The strict check keeps that shape dormant. Older
callers retain their original defaults and receipt format.

The complex coefficient basis must have condition number below $10^6$.
The birth limit on the full real metric is $5\times10^9$, half the solver
limit. This is an experimental margin chosen during pilot runs. The largest
admitted condition was $4.833\times10^9$. At 0.065 in the delayed runs, four
of six remaining trials had rank 70 of 72. The other two exceeded the birth
limit. The driver therefore stopped at seven packets. Metric conditioning
depends on coordinates. Agreement between these two gauges is empirical.

## What did pruning cost?

At 0.070 the two growth policies independently project the state onto each
basis obtained by dropping one non-parent packet aged at least one checkpoint.
The parent is protected. The trial must retain full rank and satisfy both
relative squared state loss $\le 2\times10^{-7}$ and absolute energy jump
$\le 2\times10^{-6}$ Hartree. The moving-basis test then compares physical
field derivatives with the same phase rotation removed on both sides.

$$
D = J\dot\theta+iE\psi_w,\qquad
D_- = J_-\dot\theta_-+iE\psi_{w,-},\qquad
\frac{\lVert D_--D\rVert_2}{\lVert D\rVert_2}\le 0.01.
$$

Here $\psi_w$ includes the square root of the quadrature weight and $E$ is
the pre-removal energy. The trial recomputes the velocity in its reduced
active space. Using a common origin cancels constant energy shifts. Tests
include a +10 Hartree shift, a packet permutation and direct least squares
on the realified Jacobian. A vanishing denominator stops the comparison.

In the delayed runs, dropping the first child passed the state and energy
limits but changed the centered derivative by **1.208%** for the central case
and **1.080%** for the displaced case on the finest fixed-frame mesh. Both
exceeded the 1% budget carried over from the earlier fixture. The minimum
admissible change instead selected packet 6. Early growth selected packet 7.
The solver continued each original and pruned state to 0.080, allowing
activation but no more births. The largest distance between these matched
endpoints was $7.138\times10^{-6}$ or less. This measures only 0.010 atomic
time units of subsequent evolution.

## Endpoint results

All distances are phase-sensitive weighted spinor norms. The same-grid
reference uses an independently assembled finite-difference Hamiltonian and
a sparse exponential. The sine-DVR comparison evaluates the final Gaussian
expansion on $L=9$, $h=1/32$ and uses 160 Strang steps. Its differences include
spatial discretization error. Values below use the fixed electronic frame
and $\Delta t=0.00025$.

| Evolution | Central, same grid | Displaced, same grid | Central, sine DVR | Displaced, sine DVR |
|---|---:|---:|---:|---:|
| Two-packet control | 3.88857e-4 | 3.88739e-4 | 4.01064e-4 | 4.18912e-4 |
| Early, retain 8 | 7.02919e-5 | 7.03009e-5 | 1.26853e-4 | 1.73744e-4 |
| Early, prune to 7 | 7.10519e-5 | 7.10681e-5 | 1.27276e-4 | 1.74056e-4 |
| Delayed, retain 7 | 3.86108e-4 | 3.86180e-4 | 3.99557e-4 | 4.17244e-4 |
| Delayed, prune to 6 | 3.86196e-4 | 3.86267e-4 | 3.99640e-4 | 4.17321e-4 |

The three schedules, two initial conditions, two electronic gauges and
5, 10 and 20 substeps per checkpoint give 36 runs. All replayed exactly,
including every unselected trial. The 7,280 forward substeps include both
continuations and count their shared prefix once. All 33 numerical checks
passed. Across matched histories, successive timestep differences gave
orders 1.9931–2.0000. The largest finest-step gauge distance was below
$6.47\times10^{-9}$. The squared norm drifted by less than
$3.53\times10^{-8}$ and the energy by less than $5.25\times10^{-8}$ Hartree.

The next comparison should hold packet count fixed while changing birth
timing and activation. The present design changes all three together.
No continuum accuracy, general molecular performance, dataset certification
or training eligibility follows from these short analytic trajectories.

## Reproduce

The committed report used Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0.
From the repository root on Linux x86-64 with Python 3.12, run

```bash
python -m pip install --only-binary=:all: --require-hashes -r requirements-pyscf-v270-linux-x86_64-py312.txt
python -m pip install -e ".[dev]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0309_*.py
python examples/166_recompute_v0309_moving_soc.py --workers 2 \
  --output results/local-v0309.json --trace-directory results/local-v0309-traces
```

The trace directory must be empty or new. Omit it to replay in memory.
The compact report retains endpoints, masks, decisions, blocked trials at
the failed birth, solver extrema and full trace fingerprints. The offline
audit reconstructs endpoint comparisons. Recomputing the campaign also
reruns every microstep and decision in the same numerical runtime.

# v0.30.16 · Is one forecast at the initial birth enough?

**On these eight launches, yes.** Giving the entire 60-step preview
budget to the first birth reproduced every admission of the longer
v0.30.14 policy with 26.3% fewer total midpoint steps. At the
same preview step count as six short forecasts, it improved four launches
and tied four. Both new launches had nearly identical instantaneous
gain gaps. Only the negative-momentum launch benefited from changing
the first choice.

Keep the [v0.30.12 prescribed order](V312_RESIDUAL_CLOCK.md) as the
low-cost benchmark. The first-only policy uses 75% more midpoint steps
than prescribed growth and its gains over that baseline are small.

## Experiment fixed before the new runs

We used the [v0.30.15 recommendation](V315_MARGIN.md) without fitting
a cutoff. At $t=0$, score the top two admissible candidates over the same
30-tick window as [v0.30.14](V314_HORIZON.md). At each later birth use
the instantaneous leader. The other five policies serve as controls.
The two new initial conditions share $q_0=-0.35$ and have $p_0=-0.75$
and $+0.75$ in atomic units. Reversing momentum holds the initial
kinetic energy fixed. We evaluated all six policies on both launches.

| Policy | Preview ticks per finalist, in birth order | Live steps | Preview steps | Total |
|---|:---:|---:|---:|---:|
| Prescribed order, original_residual | 0, 0, 0, 0, 0, 0 | 80 | 0 | 80 |
| Instantaneous, joint | 0, 0, 0, 0, 0, 0 | 80 | 0 | 80 |
| Six short, horizon | 5, 5, 5, 5, 5, 5 | 80 | 60 | 140 |
| Long first, long_first | 30, 5, 5, 5, 5, 5 | 80 | 110 | 190 |
| Selective, selective | 30 if the gap is at most 0.125% | 80 | 0 or 60 observed | 80 or 140 |
| **First only, first_only** | **30, 0, 0, 0, 0, 0** | **80** | **60** | **140** |

Each clock tick is 0.001 a.u. The counts above use one midpoint step
per tick. Multiply by two and four on the finer meshes. They count
individual midpoint steps before replay and exclude reference solves.
Both short and long forecasts start from two separate zero-amplitude
inclusions. No future birth, reference solution or propagated preview
state enters the live trajectory.

### Selection and timing

In the four-state, one-coordinate singlet–triplet model, let
$r=J_w\dot\theta+i(H\Psi)_w$ denote the quadrature-weighted TDSE defect.
The birth clock integrates the norm on the live path. After the separate
initial birth, trigger a search on a strict crossing of
$\eta=\sum_m \Delta t_m\lVert r_m\rVert_2>5\times10^{-6}$ before
$t=0.065$, with fewer than seven packets. Reset only on admission.

Rank unused signed parent-width offsets by the [complete spinor
gain](V313_JOINT_SPAWNING.md)
$\Delta_s=\lVert r_0\rVert_2^2-\lVert r_s(t)\rVert_2^2$.
The Schur prediction must agree with the measured gain. Retain the
rank, condition, zero-amplitude inclusion and energy guards. For the
first birth require two eligible finalists $a,b$. Propagate each in
isolation with a fixed packet count and score

$$
L_s(\tau)=\sum_m \Delta t_m\lVert r_{s,m+1/2}\rVert_2^2,
\qquad \tau=0.030.
$$

Select $b$ if $L_a-L_b>10^{-14}\tau$, otherwise retain the
instantaneous leader $a$. Admit the original, unevolved inclusion. At
later births take the largest admissible instantaneous gain with the
inherited canonical near-tie rule. A sole survivor can win directly.
Zero survivors veto a later search. No birth is forced.

This gives a direct test of the five short forecasts after the first
birth. The two policies start from exactly the same initial branch.
Assume their live states and clock agree up to a later search. They
then see the same eligible candidates. If the short forecast keeps the
instantaneous winner, both insert the same packet and continue from the
same data. By induction, **the earliest later override is the first
possible divergence**. The audit allows a real divergence, records the
tick, and checks the common history through the propagation preceding
that admission. Agreement is an empirical outcome.

### Equal step counts and different system sizes

With $N$ packets there are $2(4)N$ real amplitude coordinates and four
active parent shape coordinates. Thus the solved dimension is $8N+4$.
The five later births increase it from 20 to 60. Activating a child
would require four additional independent directions. At 0.065 the
proposal again reached rank 60 of 64. It remained inactive.

At one midpoint step per tick the first-only rule spends $2(30)=60$
preview steps at dimension 20. Six short forecasts spend $2(5)=10$
steps at each of 20, 28, 36, 44, 52 and 60, averaging dimension 40.
This comparison fixes the number of steps. Runtime also depends on
dimension, nonlinear iterations and hardware. The raw traces include
all midpoint ranks and solver diagnostics. The companion CPU table
reports observed process time only for fresh runs.

Across eight launches, two frames and three meshes the first-only
policy used 15,680 total midpoint steps. Long first used 21,280.
The selective policy used 12,320, so first only cost 27.3% more
than v0.30.15. It recovered two missed reversals, fast and left.

| Policy | Simulation CPU seconds | Replay CPU seconds |
|---|---:|---:|
| Prescribed order | 371.91 | 401.65 |
| Instantaneous | 377.06 | 385.32 |
| Six short | 613.24 | 630.01 |
| Long first | 640.80 | 655.66 |
| Selective | 345.15 | 331.51 |
| First only | 451.11 | 463.26 |

These times sum the same twelve fresh paths for each policy on the
two new launches. They exclude reference solves and writing the traces.
The runs shared a machine. The three policies with no forecasts on this
pair illustrate the timing variability even at the same step count.

## Physical comparisons

All observed paths admitted the six children at ticks 0, 1, 3, 7, 17
and 34, with one moving parent and integrated packet count
$\int_0^{0.080} N(t)dt=0.498$. The time sequence was measured after
propagation. No schedule was imposed.

The entries below are final spinor errors multiplied by $10^6$ in the
fixed electronic frame at $\Delta t=0.00025$. FD uses the same-grid
finite-difference Hamiltonian exponential with 111 interior nodes. The
independent sine-DVR reference uses 575 nodes and 160 split steps.
Both are compared to physical wavefunctions without renormalization
or phase alignment. Smaller values indicate closer agreement.

| Initial $(q_0,p_0)$ | Prescribed FD | Six short FD | Selective FD | First only FD | First only sine |
|---|---:|---:|---:|---:|---:|
| Central (0.10, 0.30) | 25.91303 | 25.91303 | 25.91303 | 25.91303 | 109.13669 |
| Displaced (−0.25, 0.55) | 25.93348 | 25.93348 | 25.93348 | 25.93348 | 161.14498 |
| Reverse (0.40, −0.55) | 25.84777 | 25.93683 | 25.83696 | 25.83696 | 161.01960 |
| Incident (−0.45, 0.95) | 25.96827 | 25.96827 | 25.96827 | 25.96827 | 305.99520 |
| Moderate (0.20, −0.40) | 25.85833 | 25.92449 | 25.85656 | 25.85656 | 126.55720 |
| Fast (0.20, −0.80) | 25.82978 | 25.95883 | 25.95883 | 25.80367 | 241.50349 |
| **New left (−0.35, −0.75)** | 25.83211 | 25.95531 | 25.95531 | **25.80899** | **222.78790** |
| **New right (−0.35, 0.75)** | 25.95064 | 25.95064 | 25.95064 | **25.95064** | **222.99834** |

The two omitted FD columns coincide with displayed columns. Instantaneous
selection reproduced six short forecasts. Long first reproduced first
only. The complete data include both references, triplet error, norm,
Gaussian-span projections and time refinement on every path.

### What changed on the new pair

Both new launches produced an initial gain gap of 0.14458%, above the
v0.30.15 cutoff of 0.125%. On the left-moving launch the action difference
$L_a-L_b$ changed sign between ticks 24 and 25. On the right-moving
launch the instantaneous leader remained ahead throughout the 30 ticks.
These are **forecast durations**. Both live births occurred at time zero.

Compared with six short forecasts, first only reduced the new left
launch's FD error by 0.5637% and its sine-DVR error by 0.1254%.
Compared with prescribed order the reductions were 0.0895% and 0.0011%.
On the right-moving launch every policy produced the same endpoint.
Those small reductions do not establish accuracy on a broader ensemble.

### Interpretation and next control

Across all eight launches, the finest fixed-frame mean FD error fell
by 0.1454% relative to selective growth and 0.0298% relative to
prescribed order. Mean sine-DVR error fell by 0.0358% and 0.00041%,
respectively. These are ratios of arithmetic means with equal weight
per launch.

The 30-tick choice at zero was the positive unit momentum offset for
every launch. On the four negative-momentum launches it overturned the
instantaneous preference. Compared with the prescribed order, only the
sixth displacement changed on those four paths, from negative to positive
two-width position offset. Both observations came from this sample.

A useful new control would prescribe only the first positive unit
momentum offset, then allow all remaining displacements to compete
greedily. Keep all admissibility and rank checks. Compare prospectively
on different initial widths, chirps or momenta before fitting any
predictor. The present result covers one coordinate, one model and a
short evolution time. It provides neither a continuum guarantee nor
independent training labels from repeated meshes and gauges.

## Validation and reproduction

The campaign has 108 fresh trajectories and 180 inherited controls.
The first-only policy runs on all eight launches. All five controls are
rerun on the two new launches. The six earlier launches use pinned
control rows from v0.30.13, v0.30.14 and v0.30.15. The earlier rows
also bind the repeated v0.30.12 paths. Archived summary metrics are
ignored. All 288 endpoint comparisons use fresh reference evaluations.
Frame and mesh repetitions check numerical consistency. The independent
unit for the allocation comparison is the launch.

### Replay and comparison with earlier runs

All 108 new trajectories replayed exactly from serialized data.
On both new launches, all twelve first-only and long-first pairs
had identical first forecasts, live paths and endpoints. A separate
same-runtime rerun and replay of the long-first control for each of
the central and fast fixed-frame coarse cases also gave exact matches.
These supplemental controls are excluded from the work and timing tables.

The 36 comparisons to earlier long-first traces differed in low-order
digits, beginning with a condition estimate before the first selection.
For example, the first central fixed-frame candidate gave
482.6662496252977 here and 482.6662496253143 in the archive. We did
not establish the exact source of the difference. We added a separate
cross-run check after observing it. Existing replay, archive hashes,
within-run equality, solver acceptance and physical error limits are
unchanged.

For these cross-run comparisons require identical operators, solver
settings, times, discrete trial outcomes, ranks, masks, activation
decisions and live admissions up to any documented override. Check
condition estimates within $10^{-7}$ relative, gains and five-tick
actions within $10^{-14}$ absolute, and clock increments and defect
samples within $10^{-12}$. Check the actual physical spinor distance
against $10^{-10}$ at the forecast endpoints, fork and terminal time.
The offline raw audit extends that check to every live and first
forecast step, including the unused candidate. The largest distances were
$1.265\times10^{-13}$ for live states and $6.870\times10^{-16}$ for
forecast states.
The compact report records literal endpoint equality separately from
the physical distance. The contrasts retain full precision. Identical
slot and time sequences count as ties when interpreting these results.

Seven midpoint solves on the fast, fixed-frame coarse path stopped
after three iterations in one run and four in the other. Each passed
the same independent convergence test, with scaled residual at most
0.99933. The cross-run audit allows one iteration of difference and
counts such steps explicitly. The largest spinor gap at those seven
steps was $1.2634\times10^{-13}$, rounded to five significant figures. The supplemental fast rerun
matched all iteration counts exactly.

### Acceptance checks

New traces undergo full repropagation from their serialized initial
specifications. The compact audit reconstructs every residual threshold
crossing, candidate guard, shortlist, forecast duration and admission.
Every solved midpoint must have full active rank. Forecasts retain the
live solver, gauge and Hamiltonian, and the accepted branch must match
the live path until the first later birth or forecast end. The two new
launches use the tighter v0.30.13 midpoint tolerances, absolute
$10^{-12}$ and relative $10^{-11}$, on all controls and both frames.

Each policy must repeat the same decisions across both electronic
frames and all three time meshes. Require maximum physical gauge
distance below $10^{-6}$, gain and five-tick-normalized action
discrepancies at most $10^{-14}$, spinor errors below $5\times10^{-4}$,
triplet error below $10^{-5}$, norm drift below $2\times10^{-6}$ and
energy drift below $10^{-6}$ hartree. Observed temporal orders must
lie between 1.8 and 2.2 on the common decision grid. Check the
reference sensitivity separately at 320 split steps with 575 and
1,151 nodes. The [projection audit](V311_BIRTH_ORDER.md) requires
rank seven and closure of the squared error decomposition.

All 387 campaign checks passed. The maximum terminal physical
gauge distance was $4.52\times10^{-10}$. Observed orders lay between
1.9974 and 2.0001. Doubling the sine-DVR
time resolution with either node count changed the finest fixed-frame
errors by less than $7\times10^{-12}$.

Use the pinned single-thread Python 3.12 scientific environment in the
[workflow](.github/workflows/moving-soc.yml). From the repository root
the following Bash commands run the regression tests and rescore the
compact report without propagating the trajectories again.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0306_*.py tests/test_v0309_*.py tests/test_v031{0,1,2,3,4,5,6}_*.py
python examples/173_recompute_v0316_first.py \
    --rescore results/v0316_first_evidence.json --output results/recheck-v0316.json
~~~

For offline checks with the companion evidence archive, extract it
into the directory named `evidence` in the patched repository. The
following command also checks each trace against its compact row and
compares the complete live paths and first forecasts across the two
policies. The extra five discarded forecasts in the long-first control
are excluded from the live comparisons.

~~~bash
python examples/173_recompute_v0316_first.py \
    --rescore results/v0316_first_evidence.json \
    --trace-directory evidence/traces --archive-trace-directory evidence/archived-traces \
    --output results/offline-v0316.json
~~~

To repeat all 108 new simulations and their numerical replay, choose a
new or empty output directory for the traces.

~~~bash
python examples/173_recompute_v0316_first.py --workers 2 \
    --trace-directory results/local-traces-v0316 --output results/local-v0316.json
~~~

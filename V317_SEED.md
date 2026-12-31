# v0.30.17 · Can we prescribe the first momentum displacement?

**A positive first offset reproduced the forecast on 12 of 14 launches.**
It saved 42.9% of midpoint steps. Both exceptions occurred among the six
new launches. For one of them the preferred displacement depends on how
we discretize the physical reference. Keep the [prescribed displacement
order](V312_RESIDUAL_CLOCK.md) as the inexpensive benchmark and the
[first-only forecast](V316_FIRST.md) as the adaptive comparator.

## One change to the decision rule

Use the same one-dimensional, four-state singlet–triplet Hamiltonian, in
atomic units, with mass 2 and final time 0.080. The initial physical
singlet has spatial factor

$$
g(x)=(a/\pi)^{1/4}\exp[-(a-ib)(x-q)^2/2 + ip(x-q)] .
$$

Here $a>0$ is the precision parameter. The density variance is $1/(2a)$,
and $b$ sets the linear variation of local momentum across the packet.
Taking $y=\sqrt a(x-q)$, a unit momentum offset in the scaled coordinate
adds a phase $iy$ to the exponent. The new child therefore starts at

$$
(q',p',a',b')=(q,p+\sqrt a,a,b), \qquad C'=0\in\mathbb C^4 .
$$

The offset has positive sign even when $p<0$. All twelve initial
candidates face the original rank, conditioning, zero-amplitude
inclusion, energy and measured-gain checks. The prescribed candidate
must pass. If it fails, the experiment stops. The child adds four
complex amplitudes while its shape stays fixed.

Let $r_m=J_w\dot\theta+i(H\Psi)_w$ be the quadrature-weighted midpoint
TDSE defect. After the initial insertion the clock attempts another birth
when $\sum_m \Delta t_m\lVert r_m\rVert_2>5\times10^{-6}$, checked every
0.001 up to but excluding 0.065. Reset on admission and stop at seven
packets. All four policies use this clock.

| Policy | First admission | Later admissions |
|---|---|---|
| seed_first (new) | Prescribe $\Delta p=+\sqrt a$ | Best eligible instantaneous gain |
| first_only (v0.30.16) | Forecast the leading two for 30 ticks each | Best eligible instantaneous gain |
| joint (v0.30.13) | Best eligible instantaneous gain | Best eligible instantaneous gain |
| original_residual (v0.30.12) | First prescribed slot | Remaining prescribed order |

The instantaneous gain is the decrease in squared defect when the
complete spinor block enters the tangent space. The forecast minimizes
the time integral of squared defect along an isolated preview with no
further births. It discards both evolved states. The live path begins
with the original inclusion. Consequently, when seed_first and
first_only agree at time zero they have the same future decision map,
including the clock. Compare their entire live histories in that case.

A coarse trajectory costs 80 live steps. The forecast adds $2(30)=60$,
so the fractional saving is $60/140=3/7$. Both counts scale by two and
four on the finer meshes. Across 14 launches, two frames and three
meshes, the counts are 15,680 and 27,440 respectively. These totals
exclude replay, reference solves and the additional timing experiment.
A preview advances only two packets. Its steps are cheaper than many
live steps, so this ratio cannot predict elapsed time.

On the six new launches, 36 simulations per policy, the positive
offset took 779.97 process CPU seconds in total versus 941.07 for
the forecast, a 17.1% saving. These are single measurements under
concurrent load, summed across workers, with one numerical library
thread per worker. The timed region includes setup and trajectory
construction and excludes file writing, replay and reference evaluation.

## Transfer to new initial conditions

The eight earlier launches exposed the regularity that motivated this
test. Treat them as development cases. Starting from the earlier left
and right launches with $q=-0.35$, $p=\pm0.75$, $a=1.10$, $b=0.08$,
change a single factor per pair. No reference state or forecast enters
the prescribed decision. The table reports the finest fixed-frame
difference in **spinor-error norms**, prescribed minus forecast, in units of
$10^{-6}$. Positive values favor the forecast. The two frames and three
meshes test the same six initial conditions.

| Change | $p$ | Forecast $\Delta p/\sqrt a$ | Last tick, prescribed / forecast | Same-grid FD | Sine-DVR |
|---|---:|---:|---:|---:|---:|
| $a=0.90$ | −0.75 | +1 | 31 / 31 | 0 | 0 |
| $a=0.90$ | +0.75 | −1 | 31 / 31 | +0.09449 | +0.19277 |
| $b=-0.25$ | −0.75 | −1 | 34 / 35 | +0.15795 | −0.23699 |
| $b=-0.25$ | +0.75 | +1 | 35 / 35 | 0 | 0 |
| $\lvert p\rvert=1.10$ | −1.10 | +1 | 35 / 35 | 0 | 0 |
| $\lvert p\rvert=1.10$ | +1.10 | +1 | 34 / 34 | 0 | 0 |

For the wider right-moving packet, the initial instantaneous leader
is positive. The forecast first favors the negative candidate at tick 19.
The two live paths admit at ticks 0, 1, 3, 6, 15 and 31. In the same units
the errors are 27.43515 versus 27.34066 on the propagation grid and
171.42539 versus 171.23263 on the independent reference. Both favor
forecasting, by small margins.

### Does a one-tick change in packet exposure explain the chirp result?

For the left-moving chirped packet the negative candidate leads from
the start. The observed paths differ in sign and final admission time.
We filled in the missing cells **after** observing this difference.
Use the observed schedules with the first five ticks fixed at 0, 1, 3,
7 and 17. Prescribe the first sign and apply the same greedy rule to
each later search. Within each sign the five later selected slots were
unchanged by moving the final tick. The sign contrast includes the
downstream effects on which packets enter.

| First sign | Final tick | Source | Same-grid FD × $10^6$ | Sine-DVR × $10^6$ |
|---|---:|---|---:|---:|
| + | 34 | Observed prescribed | 25.98366 | 237.12782 |
| − | 34 | Timing control | 25.74510 | 237.35608 |
| + | 35 | Timing control | 26.07011 | 237.13729 |
| − | 35 | Observed forecast | 25.82571 | 237.36481 |

Delaying the last birth reduces integrated packet count by 0.001 and
increases both errors for either sign. At either matched time, the
same-grid reference still favors the negative choice and sine-DVR
still favors the positive choice.

### Which part of the reference changes the conclusion?

Let $u,v$ be the two fixed Gaussian endpoints and
$D_R=\lVert u-R\rVert_h^2-\lVert v-R\rVert_h^2$. The same-grid
reference $F$ uses the matrix exponential of the three-point Hamiltonian
on 111 interior nodes on $(-7,7)$. The independent reference $S$ uses
160 Strang steps in a sine basis on 575 nodes on $(-9,9)$. Every
propagation node is a sine-grid node. Restrict $S$ to those nodes to
keep the quadrature and domain fixed. Expanding both squared norms gives

$$
D_{S_h}-D_F=2\,\mathrm{Re}\langle F-S_h,u-v\rangle_h .
$$

The chirp contrast goes from $+8.1833\times10^{-12}$ to
$-1.1245\times10^{-10}$. Changing the reference field contributes
$-1.2063\times10^{-10}$, while switching to the full sine quadrature
and domain adds only $-7.0\times10^{-21}$. We also refined the FD
reference alone, keeping both Gaussian endpoints frozen.

| Interior nodes | 111 | 223 | 447 | 895 | Sine-DVR |
|---|---:|---:|---:|---:|---:|
| Width, positive $p$ | +0.09449 | +0.19574 | +0.19340 | +0.19292 | +0.19277 |
| Chirp, negative $p$ | +0.15795 | −0.22975 | −0.23554 | −0.23664 | −0.23699 |

Entries again give differences in spinor-error norms in units of $10^{-6}$. Reference
refinement reverses the chirp ordering on the first halving. The FD
comparison isolates error against the discrete Hamiltonian used in
propagation. The finer references also see the spatial discretization
error of that Hamiltonian. This diagnostic cannot establish convergence
of a Gaussian trajectory propagated on a finer grid.

## How do the two inexpensive controls compare?

The table gives the same-grid spinor error in units of $10^{-6}$ on the
finest fixed-frame path. Each launch has equal weight. Matching values
in a row often arise because the policies make the same decisions.

| Launch | Positive first | First forecast | Instantaneous | Prescribed order |
|---|---:|---:|---:|---:|
| Width, left | 27.33389 | 27.33389 | 27.44112 | 27.32910 |
| Width, right | 27.43515 | 27.34066 | 27.43515 | 27.43515 |
| Chirp, left | 25.98366 | 25.82571 | 25.82571 | 26.09655 |
| Chirp, right | 25.82543 | 25.82543 | 25.82543 | 26.15065 |
| Speed, left | 25.84542 | 25.84542 | 25.98651 | 25.89595 |
| Speed, right | 25.98203 | 25.98203 | 25.98203 | 25.98203 |

Compared with the full prescribed order, prescribing just the first
offset improves both errors on three launches, ties two and loses on
the wider left-moving launch. These comparisons include all downstream
clock changes. Six paired perturbations give limited evidence about the
distribution of future launches.

The [projection decomposition](V311_BIRTH_ORDER.md) also explains why
selecting a basis by its final span alone can mislead. For the wider
right-moving launch the positive first offset lowers the same-grid
out-of-span error from 14.52512 to 14.43255, but raises the in-span
error from 23.16318 to 23.33214. These components add in quadrature.
The total error increases.

The next experiment should repeat the two disagreements with the
**propagation grid** refined as well. First replay each observed birth
schedule and slot sequence, then let the residual clock and choice
rule respond to the refined Hamiltonian. This separates spatial error
from a changed trajectory of decisions. Keep the seven-packet budget
and defer learning a spawning rule until the labels are stable.

## What happened at the activation test?

At $t=0.065$ the parent-only tangent has $7(2\times4)+4=60$ real
parameters. Activating the first child's position, momentum, width and
chirp would bring this to 64. A coefficient norm squared below $10^{-6}$
stops the test before any trial solve. In those cases the stored rank
is empty. Otherwise we reconstruct the four projected shape eigenvalues
and the full trial metric from the fork state. Rank four in the
projected block alone is insufficient.

For the wider right-moving packet the **native trial ranks differ**.
For example, in the finest prescribed run the 61st singular value of
the full metric is approximately $4.33345\times10^{-10}$. The cutoff
$\max(10^{-12},10^{-10}\sigma_1)$ is $4.60624\times10^{-10}$ in
the fixed coordinates and $4.18059\times10^{-10}$ in the moving
coordinates. This gives 60 and 61 respectively. A coordinate change
that mixes center and coefficient derivatives need not preserve the
singular values of the parameter metric.

We report this discrepancy separately. For new launches, the audit
requires each reported rank to match its independent reconstruction,
agreement across time steps within each frame, identical veto reasons
and identical ranks in common coordinates. To perform the last check,
transform each coefficient by $C_j^{\rm fixed}=G(q_j)C_j^{\rm moving}$
and rebuild the fixed-frame Jacobian. Both give rank 60 for this
proposal. Both native solves veto activation under the original full
rank requirement. Every propagated midpoint still requires full rank.
No trial velocity replaces the live velocity. The older launches retain
their strict cross-frame history checks.

## Validation and reproduction

### Initial time-refinement failure

The first pass used the inherited absolute and relative midpoint
tolerances $10^{-12}$ and $10^{-11}$ on all six new launches. Four of
545 checks failed. On the moving-frame width pair the observed order
was 1.396 for the left instantaneous policy and 1.220 for the right
instantaneous, positive-first and prescribed-order policies. These
last three follow the same physical path. On the finest right
positive-first run, 219 of 320 moving-frame steps stopped at iteration
two, compared with 31 in the fixed frame. Both coarser grids stopped
at iteration three on every step of that path.

We repeated **all 48 width trajectories** with absolute tolerance
$10^{-13}$ and relative tolerance $10^{-12}$, including both signs,
all four policies, both frames and all step sizes. The original order
window, physical error bounds, rank cutoffs and iteration cap are
unchanged. The evidence archive includes the preliminary and repeated
measurements side by side in `width_solver_study.csv`. All headline
comparisons use the repeated width runs.

At the tighter tolerances, the same coarse moving-frame path for the
right width case encountered a finite $60\times60$ metric for which
NumPy's divide-and-conquer SVD failed to converge. We retry a failed
decomposition using LAPACK's QR-based SVD (GESVD) on that exact
symmetric matrix. All cutoffs and compatibility tests apply to the
result. A second failure propagates. The metric had condition number
$5.56\times10^6$ and relative reconstruction error $2.70\times10^{-15}$.
The retry occurred once each in the positive-first, instantaneous and
prescribed-order trajectories and again at replay in this environment.
The finest positive-first path now took three iterations at every
step in both frames. Temporal orders for the entire width pair ranged
from 2.0006 to 2.0024. All 48 reruns retained every birth time and
slot. The largest changes to any of their FD and sine-DVR errors were
$1.62\times10^{-11}$ and $3.67\times10^{-11}$ respectively.

### Campaign checks

The main experiment comprises $14\times 4\times 2\times 3=336$
paths. It reuses 144 archived controls after checking the complete
ordered ancestor campaigns. Each of 192 fresh main paths and 12 extra
timing paths undergoes numerical replay from its initial conditions.
Archive comparisons retain the [v0.30.16 precision limits](V316_FIRST.md).
Identical admissions within new paired runs require identical live
states. The compact report stores the initial frames, actions, switches,
birth ticks, packet exposure, rejected activations and error decomposition.
The companion archive includes all 348 raw traces.

For each frame compare $\Delta t=0.001,0.0005,0.00025$. Require
observed temporal order between 1.8 and 2.2, successive spinor distance
below $2\times10^{-6}$, fixed-to-moving physical distance below
$10^{-6}$, and candidate gain differences at most $10^{-14}$.
Both spinor errors must be below $5\times10^{-4}$, absolute same-grid
triplet population error below $10^{-5}$, norm drift below
$2\times10^{-6}$ and energy drift below $10^{-6}$ hartree. The final
spatial projection must have rank seven and close the squared error
decomposition. The sine reference is also checked at 320 split steps on
575 and 1,151 nodes.

All 545 checks passed. Across the main and timing experiments the
largest terminal physical gauge difference was $4.52\times10^{-10}$,
the maximum triplet error was $3.32\times10^{-8}$ and the observed
temporal orders ranged from 1.9486 to 2.0044. The largest change under
sine-reference refinement was $8.24\times10^{-12}$ or less. The
native rank discrepancy described above remains in the report.

Use the pinned Python 3.12 environment in the
[workflow](.github/workflows/moving-soc.yml). From the repository root,
the following Bash commands run the focused regressions and recompute
the physical measurements from stored trajectory rows.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v029{2,3}_*.py tests/test_v030{1,2}_*.py
python -m pytest -q tests/test_v0306_*.py tests/test_v0308_*.py tests/test_v0309_*.py tests/test_v031{0,1,2,3,4,5,6,7}_*.py
python examples/174_recompute_v0317_seed.py \
    --rescore results/v0317_seed_evidence.json --output results/recheck-v0317.json
~~~

For the full offline check, extract the companion evidence ZIP into
`evidence/` under the repository root. The following command also verifies
each raw trace against the corresponding compact row and checks the
paired live paths through every common propagation step.

~~~bash
python examples/174_recompute_v0317_seed.py \
    --rescore results/v0317_seed_evidence.json \
    --trace-directory evidence/traces --archive-trace-directory evidence/archived-traces \
    --output results/offline-v0317.json
~~~

To repeat all 204 new simulations and their numerical replays, use a
new or empty trace directory.

~~~bash
python examples/174_recompute_v0317_seed.py --workers 2 \
    --trace-directory results/local-traces-v0317 --output results/local-v0317.json
~~~

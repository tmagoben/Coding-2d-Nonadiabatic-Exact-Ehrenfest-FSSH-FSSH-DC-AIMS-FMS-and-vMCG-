# v0.30.15 · When is a forecast worth the work?

**Keep the v0.30.12 prescribed residual clock as the benchmark.** On six
launches the selective rule used 36.8% fewer midpoint steps than the
[v0.30.14 long-first policy](V314_HORIZON.md). It reproduced five of the
six endpoint trajectories. The faster new launch missed a reversal that
cost 0.601% in same-grid error and 0.114% against the sine-DVR reference.
The relative gap between the two instantaneous gains alone did not
reliably predict which forecast would matter.

## Rule fixed before the two new launches

The [residual clock](V312_RESIDUAL_CLOCK.md) and the [full-spinor candidate
search](V313_JOINT_SPAWNING.md) are unchanged. In atomic units, let
$r=J_w\dot\theta+i(H\Psi)_w$ denote the quadrature-weighted midpoint
TDSE defect. At each 0.001 a.u. tick, accumulate
$\eta\leftarrow\eta+\sum_m \Delta t_m\lVert r_m\rVert_2$ on the live
trajectory. Request a birth on strict crossing of $5\times10^{-6}$
while $t<0.065$ and fewer than seven packets are present. The first
birth occurs separately at zero. Only an accepted birth resets the clock.

Rank eligible displacements by their instantaneous reduction
$\Delta_s=\lVert r_0\rVert^2-\lVert r_s(t)\rVert^2$, using the
projected Schur gain and checking it against the enlarged active solve.
For the first two eligible candidates $a,b$ compute

$$
\chi=\frac{|\Delta_a-\Delta_b|}{\max(\Delta_a,\Delta_b,10^{-14})}.
$$

The absolute difference handles canonical near-ties. The denominator
keeps the score finite near zero. This is a dimensionless measure of
separation. It has no probabilistic calibration.

- When $\chi>0.00125$, admit the instantaneous leader directly.
- At or below the cutoff, propagate both zero-amplitude inclusions in
  isolation for 30 ticks, clipped at $T=0.080$. Keep topology fixed in
  these forecasts. Minimize $L_s(\tau)=\sum_m\Delta t_m\lVert
  r_{s,m+1/2}\rVert_2^2$. Keep $a$ within the action tie $10^{-14}\tau$.
  Discard both continuations and admit the winner at the original time.
- One survivor wins immediately. Zero survivors veto the search. The
  experiment fails if the cap is unfilled at the fork. An inadmissible
  child is never inserted to complete a comparison.

The screen applies at **every** birth. Only zero-time searches triggered
it in this sample. Neither reference solution enters propagation.

### Why the cutoff can fail

For smooth fixed-topology forecasts, writing $D_s(u)=\lVert r_s(u)\rVert^2$,

$$
\frac{L_a(\tau)-L_b(\tau)}{\tau}
=-(\Delta_a-\Delta_b)+\frac{\tau}{2}
  [\dot D_a(t)-\dot D_b(t)]+O(\tau^2).
$$

The gap describes the first term. The slope and higher derivatives can
reverse the order. Even a correct two-packet reversal does not guarantee
a smaller final error after five more admissions. We test the actual
seven-packet endpoint independently.

The original four launches were development data. The reverse launch
changed its first choice at a gap of 0.10643%. The smallest later gap was
0.15155%. We chose 0.125% between them. The table counts archived
searches across two policies, two frames and three meshes. All six
observed reversals are repeats of one initial condition.

| Cutoff | Searches within cutoff out of 288 | Prior first reversals included |
|---:|---:|---:|
| 0.100% | 12 | 0 of 6 |
| 0.125% | 36 | 6 of 6 |
| 0.150% | 36 | 6 of 6 |

These are screens of archived searches. Changing a decision can change
all later states. No trajectories at the two alternative cutoffs enter
the results.

## Matched experiment

The analytic singlet–triplet model has one nuclear coordinate, four
electronic components and one moving parent. Each new Gaussian starts
with four zero complex amplitudes, which then evolve with its shape held
fixed. The active real dimension is $8N+4$, ending at 60. The first-child
activation proposal at 0.065 reached only 60 of 64 directions. Every
trajectory retained the parent-only mask. All policies admitted children
at ticks 0, 1, 3, 7, 17 and 34, giving integrated packet count
$\int_0^T N(t)dt=0.498$. This agreement was observed after the runs.

We evaluated five policies with both fixed and coordinate-dependent
electronic frames and one, two and four midpoint steps per tick.

| Policy | Displacement choice | Preview steps per path at one step per tick |
|---|---|---:|
| original_residual (v0.30.12) | Prescribed six slots | 0 |
| joint (v0.30.13) | Instantaneous leader | 0 |
| horizon (v0.30.14) | Two finalists for five ticks every time | 60 |
| long_first (v0.30.14) | Thirty ticks first, five thereafter | 110 |
| selective (v0.30.15) | Thirty ticks per finalist when the screen fires | 0 or 60 observed |

The 84 fresh paths comprise the selective arm on the four inherited
launches and all five arms on both new launches. All were serialized
and repropagated exactly. For the inherited launches, 96 control paths
come from hash-pinned v0.30.13 and v0.30.14 archives. The original
v0.30.12 controls are cross-checked where available. Both new launches
use the tighter inherited solver settings on every arm, with absolute
and relative tolerances of $10^{-12}$ and $10^{-11}$.

### Physical errors

The table gives spinor norms multiplied by $10^6$ at the finest fixed
frame step $\Delta t=0.00025$. The same-grid reference is the
finite-difference Hamiltonian exponential on 111 interior nodes.
The independent sine-DVR split propagator uses 575 nodes and 160 steps.
Both comparisons use physical fields without phase alignment or
renormalization. The results file includes both errors for every policy,
triplet errors, gauge distances and the projections on each mesh.

| Launch $(q_0,p_0)$ | Initial gap | Forecast? | Prescribed FD | Instantaneous FD | Long first FD | Selective FD | Selective sine |
|---|---:|:---:|---:|---:|---:|---:|---:|
| Central (0.10, 0.30) | 0.0582% | Yes | 25.91303 | 25.91303 | 25.91303 | 25.91303 | 109.13669 |
| Displaced (−0.25, 0.55) | 0.1064% | Yes | 25.93348 | 25.93348 | 25.93348 | 25.93348 | 161.14498 |
| Reverse (0.40, −0.55) | 0.1064% | Yes | 25.84777 | 25.93683 | 25.83696 | 25.83696 | 161.01960 |
| Incident (−0.45, 0.95) | 0.1822% | No | 25.96827 | 25.96827 | 25.96827 | 25.96827 | 305.99520 |
| New (0.20, −0.40) | 0.0776% | Yes | 25.85833 | 25.92449 | 25.85656 | 25.85656 | 126.55720 |
| New (0.20, −0.80) | 0.1540% | No | 25.82978 | 25.95883 | 25.80367 | 25.95883 | 241.77861 |

The five-tick policy matched instantaneous selection. In both new cases
the instantaneous first choice was a negative momentum offset. The
30-tick control switched to a positive offset at cumulative tick 25
and 26, respectively. These times characterize the forecast length.
Both physical births occurred at time zero.

- At $p_0=-0.40$, selective forecasting reproduced the long-first result,
  improving on instantaneous selection by 0.262% on the same grid and
  0.206% against sine-DVR. Its same-grid advantage over prescribed order
  was only 0.0068%. The sine errors were nearly indistinguishable.
- At $p_0=-0.80$, selective forecasting skipped the reversal. Its same-grid
  error exceeded the prescribed order by 0.500%. Relative to long first,
  the orthogonal basis error actually fell from 13.195 to 13.140 while
  the error inside the span grew from 22.175 to 22.387, in the same
  scaled units. The components add in quadrature.

For historical context, rescoring the unpruned eight-packet early path
from [v0.30.9](V309_MOVING_SOC.md) on central and displaced gives
same-grid reductions of 63.14% and 63.11% and sine reductions of 13.97%
and 7.25% for selective growth. The test uses the original archived
rows. This comparison changes both packet count and timing. The two
new launches have no matching eight-packet archive.

### Work and interpretation

The combined 36 paths per policy require 6,720 live midpoint steps.
Long first adds 9,240 forecast steps, five ticks adds 5,040 and selective
adds 3,360. That gives 10,080 total for selective versus 15,960 for long
first and 11,760 for five ticks. The reduction versus long first is
63.6% of preview work and 36.8% of total work. Selective still costs
50% more steps than instantaneous or prescribed growth. On the two new
launches alone it saves 42.1% of total steps versus long first.
Step counts exclude replay and reference solves. The active dimension
changes over time, so elapsed time need not scale in the same ratio.

All observed long-first overrides occurred at the initial birth. A
useful next control is a 30-tick forecast at zero followed by greedy
choices. At the coarsest mesh that would require 140 total steps versus
190 for long first. Test it prospectively on new launches. The present
sample contains too few independent reversals to justify a learned
spawning rule or a new fitted cutoff.

## Audit and reproduction

Use the pinned Python 3.12 environment in the
[workflow](.github/workflows/moving-soc.yml). From the repository root
run the following Bash commands.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0306_*.py tests/test_v0309_*.py tests/test_v031{0,1,2,3,4,5}_*.py
python examples/172_recompute_v0315_margin.py \
    --rescore results/v0315_margin_evidence.json --output results/rescored-v0315.json
python examples/172_recompute_v0315_margin.py --workers 2 \
    --trace-directory results/traces-v0315 --output results/local-v0315.json
~~~

Use an empty or new trace directory for a fresh campaign. Rescoring
reconstructs the decisions and both physical oracles from the compact
rows. Include an existing trace directory on the rescore command to
check every fresh trace, including discarded branches. A fresh run
also repeats all numerical propagation for exact replay.

The audit reconstructs eligibility, the clock, the screen, the signed
offset, preview duration and winner. Each preview must use the correct
child geometry, solver, bridge, full active rank and dormant mask. The
selected preview must agree exactly with live steps through the next
birth or the end of the forecast. A skipped forecast must have no
branches. Across policies we require identical initial trial data
before selection, matching short and long preview prefixes, and
identical dynamics for identical birth histories.

The physical and numerical gates are inherited from v0.30.14. Gain
differences and action discrepancies normalized to five ticks must
be at most $10^{-14}$ across frames. Physical gauge distances must
remain below $10^{-6}$. Spinor errors must be below $5\times10^{-4}$,
triplet errors below $10^{-5}$, norm drift below $2\times10^{-6}$ and
energy drift below $10^{-6}$ hartree. Second-order convergence requires
orders between 1.8 and 2.2 with identical choices across all frames
and step sizes. Sine-DVR refinement uses 320 steps with 575 and 1,151
nodes. No continuous event-time or continuum convergence is claimed.

### Recorded validation

All 231 campaign gates passed in Python 3.12.16 with NumPy 2.5.2 and
SciPy 1.18.0. The 84 fresh paths accounted for 15,680 live and 8,120
preview midpoint steps before replay. Their maximum norm and energy
drifts were below $7.93\times10^{-10}$ and $1.71\times10^{-10}$ hartree,
respectively. Across all 180 paths, the maximum live and preview gauge
distances were below $4.53\times10^{-10}$ and $2.23\times10^{-10}$.
The maximum gain and duration-normalized action discrepancies were
below $5.28\times10^{-16}$ and $6.04\times10^{-15}$. Observed orders
ranged from 1.99745 to 2.00004. Refining the sine reference changed
the reported finest-mesh errors by less than $7.0\times10^{-12}$.
These checks validate the comparison. They do not require the new
policy to win.

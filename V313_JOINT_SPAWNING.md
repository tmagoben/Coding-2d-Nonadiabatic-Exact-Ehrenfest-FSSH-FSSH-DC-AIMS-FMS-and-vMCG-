# v0.30.13 · Joint birth timing and displacement selection

**Keep the v0.30.12 residual clock with its prescribed order as the benchmark.**
The new online selector recovered that order for three of four launches.
It chose a different order in the reverse case, where the final spinor
error increased slightly. We tested one local selection rule on a short
analytic trajectory. There is no evidence here of a general advantage
for either order on other Hamiltonians.

## Counting Gaussian parameters

For $D$ nuclear coordinates, $S$ complete electronic states and $G$
packets the physical field can be written

$$
\Psi(R)=\sum_{j=1}^{G}g_j(R)U(q_j)c_j,\qquad c_j\in\mathbb C^S,
$$

$$
g_j=\left(\frac{\det\Gamma_j}{\pi^D}\right)^{1/4}
\exp\left[-\tfrac12 x_j^T(\Gamma_j-iB_j)x_j+i p_j^Tx_j\right],
\quad x_j=R-q_j,\quad\Gamma_j=\exp E_j.
$$

The electronic frame $U$ is supplied by the model. Each packet carries
$S$ real and $S$ imaginary amplitudes, even if its shape stays fixed.
The coefficients carry the overall phase. The solver retains these full
coordinates and monitors norm conservation.

Each moving shape contributes two length-$D$ vectors, $q_j$ and $p_j$.
Each of $E_j$ and $B_j$ is real symmetric, with $D$ diagonal and
$\sum_{i=1}^{D-1}i=D(D-1)/2$ independent off-diagonal entries. The matrix
exponential enforces positive width without reducing the dimension.
For $A$ moving shapes, this gives

$$
P=2GS+A\left[2D+2\left(D+\frac{D(D-1)}{2}\right)\right]
 =\boxed{2GS+A(D^2+3D)}.
$$

For $A=G$ this recovers the [full-width count](V270_ALGORITHM_COMPLEXITY.md).
It counts active real columns. Linear dependence can lower numerical
rank. At $D=1,S=4,G=7$ we propagate with $A=1$ and require rank 60.
The first-child activation trial at 0.065 would need rank 64. Only 60
directions survived. All four policies keep the same parent-only motion
throughout. The polynomial count does not remove the exponential size of
tensor-grid references. This study remains one-dimensional.

For example, with $G=7$ and $S=4$ the one-shape count is
$56+D^2+3D$. If all shapes were active the count would be
$56+7(D^2+3D)$. The two counts give 60 and 84 at $D=1$, or 186 and
966 at $D=10$. The higher-dimensional example is algebraic only.

There is a separate polynomial count for moment integrals. For monomials
$x_1^{a_1}\cdots x_D^{a_D}$ of total degree at most $m$, introduce a
nonnegative slack exponent $a_{D+1}=m-\sum_{i=1}^D a_i$. The resulting
$D+1$ nonnegative integers sum to $m$. Placing $D$ dividers among $m+D$
positions gives $\binom{D+m}{m}$ choices. Through fourth degree this is
$\binom{D+4}{4}$. Those moments are derived quantities, so they add no
independent TDVP parameters.

## The joint rule

We reuse the [integrated residual](V312_RESIDUAL_CLOCK.md) and
[whole-spinor admission audit](V309_MOVING_SOC.md). The Hamiltonian,
quadrature, gauge transport, midpoint solver and seven-packet cap are
unchanged. A common initial search occurs at zero. Each later search on
the residual clock requires

$$
\eta_k^-=\eta_{k-1}^+ + \sum_{m\in I_k}\Delta t_m
\left\|J_w\dot\theta+i(H\Psi)_w\right\|_{m+1/2}
>5\times10^{-6},\quad N<7,\quad t_k<0.065 .
$$

Here $I_k$ spans the **preceding** 0.001 a.u. Newborn spinors have zero
amplitude. A veto keeps the accumulator and leaves the slot available.
Only an accepted birth resets the clock. An underfilled run fails the
budget comparison. Each accepted slot changes the basis used to compute
the next velocity, residual and search time.

At a search, enumerate unused displacements from the **current parent**.
A signed integer $k\in\{\pm1,\pm2,\pm3\}$ gives either
$\Delta p=k\sqrt\Gamma$ or $\Delta q=k/\sqrt\Gamma$. The signed slot
can be used only once. All electronic components of a candidate are
evaluated together. Let $J_R$ be the stacked real and imaginary parts of
the current weighted tangent, $r_R$ the realified TDSE defect, and
$K_s$ the four complex coefficient columns of the proposed Gaussian.
The new real coefficient directions are

$$
C_s=\begin{bmatrix}\Re K_s&-\Im K_s\\\Im K_s&\Re K_s\end{bmatrix}.
$$

Let $P_J$ project onto the retained column space of $J_R$. A thin SVD
of $(I-P_J)C_s$ gives the retained left vectors $Q_s$. Orthogonally
projecting the remaining defect onto these new directions predicts the
instantaneous decrease in **squared** residual,

$$
\Delta_s=\left\|Q_s^T(I-P_J)r_R\right\|_2^2,
\qquad s^*=\arg\max_{s\,\text{admissible}}\Delta_s .
$$

Each candidate must satisfy inherited metric, coefficient conditioning,
rank-eight novelty, gain, inclusion and energy tests. The enlarged TDVP
solve independently checks $\Delta_s$ within $10^{-14}+10^{-5}\Delta_s$.
Among scores within $10^{-14}$ of the best eligible score, use the first
in canonical order. Iterate scales 1, 2, 3 and within each scale use
negative momentum, positive momentum, negative position, positive position.
The selected block changes the tangent immediately. Its zero amplitude
preserves the physical state at admission. Maximizing $\Delta_s$ gives
no guarantee about the endpoint.

## Controlled comparison

The two inherited schedules come from the strongest original-order
comparison in v0.30.12. The residual threshold and fixed schedule were
frozen before evaluating the new cases. The initial search at zero is
included in the choice of displacement, and excluded from the threshold
test. The earlier order is p+1, q−1, p−1, q+1, p+2, q−2.

| Policy | Timing | Displacement rule |
|---|---|---|
| original_uniform | Fixed ticks 0, 4, 8, 12, 17, 21 | Earlier order |
| original_residual | Residual clock | Earlier order, direct v0.30.12 comparator |
| ranked | Fixed ticks 0, 4, 8, 12, 17, 21 | Maximum eligible gain |
| joint | Residual clock | Maximum eligible gain |

Both residual arms fired at ticks 0, 1, 3, 7, 17, 34 for all four cases.
These are measured events. No schedule is supplied to the adaptive
decision. Both clocks happen to give the same integrated packet count
$7T-\sum b_j=0.498$ at $T=0.080$. A future run can fire at different
times. Equal integrated packet count does not guarantee equal CPU cost.

| Case | Initial centre | Initial momentum | Use |
|---|---:|---:|---|
| Central | 0.10 | 0.30 | Inherited |
| Displaced | −0.25 | 0.55 | Inherited |
| Reverse | 0.40 | −0.55 | New, test only |
| Incident | −0.45 | 0.95 | New, test only |

### What changed at the endpoint

Entries are phase-sensitive spinor errors times $10^6$ at
$\Delta t=0.00025$ in the fixed frame. Each pair is **same-grid FD /
sine DVR**. The estimates use the independent sparse FD exponential
and the separate 160-step sine reference on 575 nodes. The latter also
includes spatial discretization error. Neither reference enters a search.

| Case | Fixed, prescribed | Fixed, ranked | v0.30.12 residual | v0.30.13 joint |
|---|---:|---:|---:|---:|
| Central | 57.459 / 120.317 | 57.459 / 120.317 | 25.913 / 109.137 | 25.913 / 109.137 |
| Displaced | 57.473 / 169.004 | 57.473 / 169.004 | 25.933 / 161.145 | 25.933 / 161.145 |
| Reverse | 57.443 / 168.223 | 57.478 / 169.156 | 25.848 / 161.021 | 25.937 / 161.303 |
| Incident | 57.508 / 310.238 | 57.515 / 310.239 | 25.968 / 305.995 | 25.968 / 305.995 |

The two new v0.30.12 entries are fresh runs of the frozen policy.
The 24 control trajectories on the two inherited launches also match
the archived compact evidence, excluding version-specific fingerprints.
The archived input is bound by its ordered row hash.

For context, the earlier main v0.30.12 study used the v0.30.11 slots
and a different threshold. Its two-moving-shape FD errors were 254.295
and 254.991 for central and displaced. The eight-packet v0.30.9 results
were 70.29 and 70.30. These archived values put the present errors in
context. The direct selection comparison uses the stronger v0.30.12
original-order residual arm in the table, matching packet count, shape
count, threshold and initial conditions.

* In the reverse case, both ranked arms selected p−1, q+1, p+1, q−1,
  p−2, q+2. At the initial search, p−1 won by about $4.30\times10^{-7}$
  in squared residual reduction over p+1. Yet the joint arm increased
  FD error by 0.345% and sine error by 0.175% against the residual control.
  The [orthogonal projection](V311_BIRTH_ORDER.md) explains the balance.
  In the table's units, FD in-span error fell from 22.411 to 22.388
  while the best achievable error on the final shapes increased from
  12.878 to 13.095. The two contributions add in squared units.
* In the faster incident case, only fixed-time ranking exchanged the
  last two slots. The joint and prescribed residual paths coincided.
  Both inherited launches also retained their original residual paths.
* Comparing joint with fixed, prescribed growth gives about 55% lower
  FD error. The timing-only arm already accounts for that improvement.
  The paired comparisons isolate the lack of an additional accuracy gain
  from this greedy ranking rule in these four launches.

### Midpoint accuracy on the new launches

The first campaign used the inherited midpoint tolerances everywhere.
All four incident policies failed two checks each. The observed refinement
order fell as low as 1.458 and the maximum difference between gauges in
candidate gains reached $3.33\times10^{-13}$. In the coarse joint run
the solver took a third iteration on 16 of 80 steps in the fixed frame
and 14 in the moving frame. No incident contrast was accepted from that run.

We kept the two new launches and repeated all 48 of their trajectories
using the same tighter midpoint settings on every policy, frame and mesh.
Absolute and relative tolerances changed from $2\times10^{-10}$ and
$2\times10^{-9}$ to $10^{-12}$ and $10^{-11}$. A trial at $2\times10^{-14}$
and $2\times10^{-13}$ had failed to converge within the iteration limit.
The chosen tolerances force an additional correction on the finest mesh
while remaining attainable on the coarsest. The historical launches keep
their archived settings for exact control comparisons. Compare policies
**within each launch**. These new conditions are held out from spawning
rule design, and their numerical diagnostics informed the solver settings.

The clock threshold, acceptance criteria and displacement ranking stayed
fixed. The final audit checks the solver settings across the entire
prefix and continuation. The evidence bundle includes the failed pilot,
the corrected trajectories and a paired comparison of solver tolerances.
Across the 16 finest-mesh holdout pairs the largest norm of the difference
between physical fields was below $2.94\times10^{-10}$ on either grid.
The reverse-launch difference in FD errors was about $8.91\times10^{-8}$.
The solver sensitivity on this mesh is small compared with that difference.

## When to use a learned spawning rule

Keep the physical solver in charge. In three single-thread repeats of
the central fixed-frame joint trajectory, the six searches together
took a median 5.28% of simulation CPU time on the coarsest mesh and
1.90% on the finest. This times the entire search, including checks
a learned shortlist would still have to pay for. It excludes replay,
reference calculations and file I/O. These are local timings for one
small dictionary. The evidence bundle includes the profiler and raw times.

The optional candidate export is a diagnostic following the project's
[pre-ML boundary](V294_PRE_ML_CONTRACT.md). It separates pre-decision
geometry from eligibility, the local gain maximizer, the actual action
and the measured gain. A prescribed action can differ from the maximizer.
Neither is an oracle for **final** error. A model trained on instantaneous
gain could reproduce the reverse-launch penalty exactly.

The 5,472 candidate records represent just four launch groups on one
Hamiltonian. Both new groups are test only. Keep every gauge, refinement,
policy and search of a launch in its group. All candidates in these runs
passed eligibility, and the export only samples search times. It cannot
train a veto detector or a reliable trigger. Every row is marked ineligible
for training. No model has been fitted.

Before introducing ML, collect more distinct launch and Hamiltonian
families, real rejections and examples of when to wait. To study accuracy,
compare candidate continuations at a common future time and packet budget.
To study speed, first measure search cost for larger dictionaries. A first
model can rank a shortlist in parallel with exhaustive search, with no
control over the trajectory. Evaluate best-candidate recall, lost gain,
end-to-end CPU time and both physical endpoint errors on unseen families.
Keep the full physical admission tests and exhaustive fallback.

## Validation and reproduction

Full simulation rebuilds each trace from its inputs and compares every
decision, including losing candidates. Rescoring a compact report uses
stored states and freshly constructed physical references. It does not
repeat propagation. Supplying the full traces on rescore additionally
checks fingerprints, newborn geometry and compact receipts before export.

The acceptance limits include $10^{-14}$ for differences in candidate
gains across gauges, $10^{-6}$ for the physical gauge distance,
$5\times10^{-4}$ for both spinor errors, $10^{-5}$ for triplet population
error, $2\times10^{-6}$ for norm drift and $10^{-6}$ hartree for energy
drift. Matched histories must give order between 1.8 and 2.2 on refinement
with successive field changes below $2\times10^{-6}$. This tests midpoint
integration at fixed clock resolution. Event-time convergence and continuum
accuracy remain open.

Use Python 3.12 with the repository's pinned Linux packages. The recorded
run used Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0. Run from the
repository root in Bash. Use a new trace directory and candidate filename.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0309_*.py tests/test_v031{0,1,2,3}_*.py
python examples/170_recompute_v0313_joint.py \
    --rescore results/v0313_joint_evidence.json --output results/rescored-v0313.json
python examples/170_recompute_v0313_joint.py --workers 2 \
    --trace-directory results/traces-v0313 --output results/local-v0313.json \
    --candidates results/candidates-v0313.jsonl
~~~

The four launches, four policies, two electronic frames and three
substep counts produce 96 trajectories. The compact report stores
signed fractional reductions $1-e_\mathrm{target}/e_\mathrm{base}$.
Positive reductions favor the target. Inspect the reference errors
and the gate results alongside any reductions.

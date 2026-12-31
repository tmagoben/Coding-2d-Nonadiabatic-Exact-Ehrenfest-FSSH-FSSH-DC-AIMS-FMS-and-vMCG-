# v0.30.14 · Can a short forecast improve Gaussian spawning?

**Keep the v0.30.12 original-order residual clock as the benchmark.**
The primary five-tick forecast reproduced the instantaneous v0.30.13
decisions in every case. A longer first forecast recovered the small
reverse-momentum deficit and edged past the prescribed order. We selected
that longer horizon after observing a crossover on the reverse launch.
The result is exploratory and costs more than twice as many midpoint
steps as a trajectory without forecasts.

## What changes

All live paths use the [v0.30.12 clock](V312_RESIDUAL_CLOCK.md), the
[v0.30.13 full-spinor ranking](V313_JOINT_SPAWNING.md) and the same
four-state, one-coordinate SOC model. The clock can admit six children
beside the parent. Each child starts at zero amplitude. Its four complex
coefficients evolve from birth while its shape remains dormant. Only the
parent's centre, momentum, log width and chirp move. The final active
dimension is $2(7)(4)+4=60$. The first-child activation trial at 0.065
again produced rank 60 of 64. Its proposed activation never enters a step.

Let $r=J_w\dot\theta+i(H\Psi)_w$ be the quadrature-weighted TDSE defect
at a solved midpoint. Two different integrals serve two different purposes.

1. **When to try a birth.** Accumulate $\eta\leftarrow\eta+\sum_m
   \Delta t_m\|r_m\|$ using only the completed 0.001 a.u. clock interval.
   A search is due when $\eta>5\times10^{-6}$, before 0.065 and below
   the seven-packet cap. As before, there is a separate birth at zero.
   Reset only on successful admission. Never force a birth to fill the cap.
2. **Which child to admit.** Recheck every unused signed parent-width
   displacement with the original full-rank, conditioning, novelty,
   inclusion, energy and gain guards. Shortlist the two highest admissible
   instantaneous gains. Zero survivors veto the search. A sole survivor
   cannot support the matched two-candidate experiment and stops the run.

For a finalist $s$, form the zero-amplitude inclusion at time $t$. Evolve
a private copy with the same grid, bridge, mask, solver settings and time
step. Hold the packet count fixed and forbid any further births throughout
the forecast. Score the entire interval,

$$
L_s(\tau)=\int_t^{t+\tau}\|r_s(u)\|_2^2\,du
\simeq \sum_{m=1}^{M}\Delta t_m\|r_{s,m+1/2}\|_2^2.
$$

The instantaneous rule maximizes $\Delta_s=\|r_0\|^2-\|r_s(t)\|^2$.
For smooth fixed-topology evolution,

$$
\frac{L_s(\tau)}{\tau}=\|r_0\|^2-\Delta_s+
\frac{\tau}{2}\left.\frac{d}{du}\|r_s(u)\|^2\right|_{u=t}+O(\tau^2).
$$

This explains why a short forecast can agree with the instantaneous rule.
Different growth rates of the defect can reverse that ranking. The policy
minimizes $L_s$. Within $10^{-14}\tau$ it prefers the instantaneous
leader. We discard both propagated copies. The live solver takes the
chosen **initial** inclusion at $t$, preserving the physical field and
leaving elapsed time, residual history and packet ages untouched. An
invalid preview aborts the experiment. Neither exact reference enters
the shortlist, evolution or selection.

The forecast measures a local property of the candidate basis. It omits
future births and the vector cancellation of propagated defects. It does
not optimize final wavefunction error directly.

## Design and chronology

| Policy | First forecast at zero | Later forecasts | Evidence |
|---|---:|---:|---|
| original_residual | Prescribed order | Prescribed order | v0.30.12 rule |
| joint | Instantaneous | Instantaneous | v0.30.13 |
| horizon | 0.005 | 0.005 | Primary v0.30.14 |
| long_first | 0.030 | 0.005 | Exploratory v0.30.14 |

Times are atomic units. We fixed the primary horizon at five clock ticks
before running the experiment. The reverse launch then motivated a
separate diagnostic. Propagate only the first two hypothetical systems,
each with the parent and one child, to 0.080. Evaluate the cumulative
squared defect on each of the 80 clock ticks. The diagnostic supplies
no live state. Its first five and thirty ticks must match the corresponding
live forecasts exactly at the same mesh and gauge.

For the reverse launch, let $L_-$ and $L_+$ denote the first negative
and positive momentum candidates. The sign of $L_+-L_-$ first changed
between 0.025 and 0.026 in both frames at all three step sizes. At 0.005,
$L_+$ was 0.3083% larger than $L_-$ on the finest fixed mesh. At 0.030,
$L_+$ was 0.0776% smaller. We chose 0.030 after inspecting this crossover
and applied it to the first birth of all four launches. The actual second
birth is at 0.001, so much of the diagnostic describes a different
two-packet system. No new independent validation launches were added.

## Seven-packet results

The two control policies are pinned by the ordered v0.30.13 evidence and
the original v0.30.12 row digest. The v0.30.12 policy for reverse and
incident comes from the v0.30.13 reruns. We reconstruct all controls in
the physical frame and recompute their reference errors. All four policies
admitted children at 0, 0.001, 0.003, 0.007, 0.017 and 0.034. These times
are outputs. The integrated live packet count was $7T-\sum b_j=0.498$
at $T=0.080$ for each policy. No forecast contributes to that exposure.

Each pair below gives **same-grid FD / sine DVR** errors multiplied by
$10^6$ at $\Delta t=0.00025$ in the fixed frame. They are weighted spinor
norms with phase retained. The independent FD exponential uses 111 nodes
and the sine-DVR split propagator uses 575 nodes and 160 steps.

| Launch $(q_0,p_0)$ | v0.30.12 | v0.30.13 | Five ticks | Thirty ticks first |
|---|---:|---:|---:|---:|
| Central (0.10, 0.30) | 25.913 / 109.137 | 25.913 / 109.137 | 25.913 / 109.137 | 25.913 / 109.137 |
| Displaced (−0.25, 0.55) | 25.933 / 161.145 | 25.933 / 161.145 | 25.933 / 161.145 | 25.933 / 161.145 |
| Reverse (0.40, −0.55) | 25.848 / 161.021 | 25.937 / 161.303 | 25.937 / 161.303 | 25.837 / 161.020 |
| Incident (−0.45, 0.95) | 25.968 / 305.995 | 25.968 / 305.995 | 25.968 / 305.995 | 25.968 / 305.995 |

On reverse, the longer first forecast reduced FD error by 0.3850%
against v0.30.13 and 0.0418% against v0.30.12. The sine reductions were
0.1757% and 0.00089%. Doubling the independent reference steps to 320
on both 575 and 1,151 nodes preserved the small $1.43\times10^{-9}$
absolute sine advantage over v0.30.12. This perturbs the reference only.
It establishes neither accuracy in the continuum nor generalization.

| Reverse policy | Signed slots in birth order | FD projection floor | FD in-span error |
|---|---|---:|---:|
| v0.30.12 | p+1, q−1, p−1, q+1, p+2, q−2 | 12.878 | 22.411 |
| v0.30.13 and five ticks | p−1, q+1, p+1, q−1, p−2, q+2 | 13.095 | 22.388 |
| Thirty ticks first | p+1, q−1, p−1, q+1, p+2, q+2 | 13.189 | 22.217 |

The two error components add in quadrature. The longer forecast chose
the instantaneous runner-up only at zero on reverse. The changed parent
trajectory then changed later choices. Against the prescribed order
only the final slot differs. The lower in-span error offsets a higher
basis floor. Compare [the projection derivation](V311_BIRTH_ORDER.md).

### Computational cost

At one midpoint step per tick each control takes 80 live steps. Both
new policies evaluate the same 57 instantaneous candidates over six
births. For two finalists the primary policy adds $2(6)(5)=60$ steps,
and the exploratory policy adds $2(30+5\cdot5)=110$. Total counts are
1.75 and 2.375 times the live count, respectively. These are work counts.
The earlier, smaller metrics generally make previews cheaper per step.
We make no claim of a corresponding wall-clock ratio.

A useful next experiment would extend previews only when the two best
scores are close. Freeze a margin rule on development launches, then
evaluate unseen launches and report the added work. A learned predictor
would first need evidence that the decision is worth approximating.

## Validation and reproduction

Each of 48 new seven-packet trajectories was serialized, repropagated
and compared in full. Each of six separate two-packet sensitivity traces
was also replayed. The 48 archived controls are rescored. They are not
counted as new simulations. Use the single-threaded Python 3.12 environment
from [the workflow](.github/workflows/moving-soc.yml). The recorded run used
Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0. From the repository root in Bash
run the following commands.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0309_*.py tests/test_v031{0,1,2,3,4}_*.py
python examples/171_recompute_v0314_horizon.py \
    --rescore results/v0314_horizon_evidence.json --output results/rescore-v0314.json
python examples/171_recompute_v0314_horizon.py --workers 2 \
    --trace-directory results/traces-v0314 --output results/local-v0314.json
~~~

Use a new or empty trace directory for simulation. Rescoring uses the
compact report, reconstructs the clock and both forecast scores, and
rebuilds the physical references. Adding an existing trace directory to
the rescore command also checks full trace contents against the report.
Only a fresh simulation repeats the physical solves.

Every preview uses the live rank and midpoint guards, including the tighter
settings for reverse and incident introduced in v0.30.13. The audits check
each losing branch, step continuity, dormant shapes, candidate order,
and exact agreement of the selected forecast with the live path through
the next admission or the forecast end, whichever comes first. Both
policies must reproduce the same initial five-tick forecast prefixes.

The absolute gain discrepancy across gauges is limited to $10^{-14}$.
For the integrated scores we compare $|L_f-L_m|(0.005/\tau)$ against
$10^{-14}$, putting all horizons on the same duration scale. We also
retain the unscaled differences. Physical gauge distances at forecast
and live endpoints must stay below $10^{-6}$. Final spinor errors must
be below $5\times10^{-4}$, triplet error below $10^{-5}$, norm drift
below $2\times10^{-6}$ and energy drift below $10^{-6}$ hartree.
Require matched histories and second-order refinement between 1.8 and
2.2 at one, two and four steps per tick. This checks time integration
with a fixed decision grid. It leaves continuous event-time convergence
open. No learned model, new fitted parameter or reference trajectory is
used in the propagation.

All 124 checks passed on the archived campaign. The 8,960 live midpoint
steps and 9,520 preview steps had maximum norm drift below $7.93\times10^{-10}$
and energy drift below $1.71\times10^{-10}$ hartree. The largest live and
preview physical gauge distances were below $4.53\times10^{-10}$ and
$2.23\times10^{-10}$, respectively. The maximum raw forecast discrepancy
was below $3.62\times10^{-14}$, or at most $6.04\times10^{-15}$ when scaled
to five ticks. Observed orders ranged from 1.99774 to 2.00004.
The six two-packet traces and their replay are counted separately.

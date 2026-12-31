# v0.30.12 · When should the next Gaussian enter?

**The answer depends on which Gaussian enters next.** With the
[v0.30.11](V311_BIRTH_ORDER.md) sequence, accumulated residual gave a
6.1% reduction in same-grid spinor error over the best previous seven-packet
run. A fixed schedule with equal integrated packet count reproduced nearly
all of that gain. With the first six displacements of the
[original eight-packet run](V309_MOVING_SOC.md), an exploratory clock
reduced the same-grid error by about 55% against its own equal-exposure
control. Both studies cap the expansion at seven packets from the outset.

## One change to the dynamics

The real McLachlan velocity, four-state SOC Hamiltonian and midpoint
integrator are unchanged. At each solved midpoint take the quadrature-weighted
physical TDSE defect in atomic units,

$$
r_{m+1/2}=\|J_w\dot\theta+i(H\Psi)_w\|_2,\qquad
\eta_k^- = \eta_{k-1}^+ + \sum_{m\in I_k} \Delta t_m r_{m+1/2}.
$$

Here $I_k$ covers the preceding 0.001 a.u. The norm includes all electronic
components. The nonlinear iteration residual measures how accurately we
solved the implicit step and plays no role in the clock. The sum estimates
accumulated defect, without cancellations. It is neither a direct measurement
of endpoint error nor a guaranteed bound for the discrete integrator.

1. Start with the same parent and insert the same zero-amplitude p+1 child
   at zero in every arm. Start the accumulator at zero.
2. On a tick strictly before 0.065, try the next prescribed displacement if
   $N<7$ and $\eta_k^->\varepsilon$. Only past propagation enters the
   decision. Fixed controls run the identical solver and record the defect
   but use their specified times.
3. Admit at most one child. Require the inherited eight-dimensional real
   coefficient block, positive residual gain, zero-amplitude inclusion,
   full metric rank and conditioning checks. Reset to zero only on success.
   On veto, retain the accumulator and the pending slot. A residual search
   can retry next tick. Reject an underfilled comparison at 0.065.
4. Every coefficient evolves from birth. Only the parent shape moves up to
   0.065. The paired runs share one physical state there. Continue to 0.080
   with the parent alone or with the first child also moving. The latter
   requires a successful activation trial. No pruning occurs.

The full real rank is $8N+4A$ for $A$ moving shapes. At seven packets that
is 60 or 64. In the original sequence the first-child trial failed full
rank, so the exploratory comparisons use only the parent, as in the
eight-packet benchmark. A rejected activation never enters the integrator.

## Two displacement sequences

Signed p and q steps are relative to the instantaneous parent in units of
$\sqrt{\Gamma}$ and $1/\sqrt{\Gamma}$ respectively. Retiming can therefore
change absolute geometry. The order stays fixed within each comparison.

* **v0.30.11** uses p+1, p−2, q−2, q+3, p+3, p−3. The main threshold is
  $2\times10^{-5}$ with half and double as sensitivity runs.
* **Original** uses p+1, q−1, p−1, q+1, p+2, q−2. The v0.30.9 early
  benchmark also added p−2 at 0.030. The fixed seven-packet truncation
  omits that last birth and keeps the other six times. This isolates the
  contribution of that particular last packet on the early schedule.

The exploratory sequence accumulated less defect. A central fixed-frame
pilot with $2\times10^{-5}$ reached just six packets by 0.065. The driver
rejected it. We chose $5\times10^{-6}$ after checking feasibility and added
the near-uniform comparison after seeing the resulting event times.
The exploratory result needs confirmation on new initial conditions.
To reproduce the underfill, call
`clock_run_v312("central", "fixed", "original_residual", 5, epsilon=2e-5)`.

### Actual event times

One tick is 0.001 a.u. Every row also has the common initial birth at zero.
Packet-time $\int_0^T N(t)\,dt=T+\sum_j(T-b_j)$ accounts for how long each
child was available. Equal packet-time does not equalize solve cost, the
number of moving parameters or time spent at each individual rank.

| Sequence | Clock | Subsequent birth ticks | Packet-time |
|---|---|---|---:|
| v0.30.11 | Earlier study, closer early | 5, 10, 15, 20, 25 | 0.485 |
| v0.30.11 | Main residual | 2, 5, 9, 13, 18 | 0.513 |
| v0.30.11 | Matched fixed | 3, 6, 9, 13, 16 | 0.513 |
| v0.30.11 | Half threshold | 1, 3, 5, 7, 10 | 0.534 |
| v0.30.11 | Double threshold | 4, 9, 16, 24, 33 | 0.474 |
| Original | Fixed truncation | 5, 10, 15, 20, 25 | 0.485 |
| Original | Exploratory residual | 1, 3, 7, 17, 34 | 0.498 |
| Original | Matched fixed | 4, 8, 12, 17, 21 | 0.498 |
| Original | v0.30.9, retain eight | 5, 10, 15, 20, 25, 30 | 0.535 |

## Physical endpoint errors

Entries are phase-sensitive weighted spinor norms times $10^6$ in the fixed
frame at $\Delta t=0.00025$. FD uses the independently assembled 111-node
finite-difference Hamiltonian and sparse exponential. Sine DVR uses 575
nodes and 160 Strang steps. That comparison also contains spatial
discretization error. Neither reference is available to the propagation.

| Seven packets unless specified | Moving shapes after 0.065 | Central FD | Displaced FD | Central sine | Displaced sine |
|---|---:|---:|---:|---:|---:|
| v0.30.11 closer early | 1 | 323.21 | 324.22 | 340.03 | 361.08 |
| Main residual | 1 | 309.59 | 310.72 | 327.21 | 349.05 |
| v0.30.11 closer early | 2 | 270.90 | 271.50 | 290.76 | 314.59 |
| Matched fixed | 2 | 254.51 | 255.17 | 275.63 | 300.65 |
| Main residual | 2 | 254.30 | 254.99 | 275.46 | 300.51 |
| Half threshold | 2 | 246.99 | 247.71 | 268.78 | 294.37 |
| Double threshold | 2 | 278.32 | 278.96 | 297.70 | 321.06 |
| v0.30.9 original eight | 1 | 70.29 | 70.30 | 126.85 | 173.74 |
| Original fixed truncation | 1 | 71.05 | 71.07 | 127.27 | 174.06 |
| Original matched fixed | 1 | 57.46 | 57.47 | 120.32 | 169.00 |
| Original exploratory residual | 1 | **25.91** | **25.93** | **109.14** | **161.14** |

On the original schedule, omitting the eighth packet raised same-grid
error by about 1.1%. With the original sequence and equal packet-time,
the adaptive clock put the first three post-initial children in earlier
and the last one in later. It reached seven packets at 0.034, compared
with 0.021 for its fixed control. The central FD projection floor hardly
changed ($13.00$ to $13.04$ in table units), while the in-span error fell
from $55.97$ to $22.39$. These components add in **squared** units.
This supports a timing effect for this sequence. Comparing the exploratory
row directly with v0.30.11 changes the displacements and activation too.

### Validation and interpretation

The compact [results](results/v0312_residual_clock_evidence.json) include
84 traces with 132 final states across two initial conditions, two electronic
frames and three integration step sizes. Each new trace was serialized,
regenerated and compared in full. The 132 previous endpoints come from
hash-checked v0.30.11 and v0.30.9 evidence. They were rescored in the
physical frame. The eight-packet control is early/keep throughout. Historical
accuracy misses remain in the older reports. Relative reductions use
$1-E_{\rm new}/E_{\rm base}$, with the eight-packet arm labelled separately.

All admitted births and midpoint solves must pass their rank checks. The
endpoint audit verifies both projection identities, triplet error below
$10^{-5}$, norm-squared error below $2\times10^{-6}$, both spinor norms
below $5\times10^{-4}$ and physical gauge distance below $10^{-6}$. It
reconstructs crossings from the stored increments. Histories must agree
between frames and all three meshes before estimating order. Refinement
uses one, two and four steps per tick, with order in (1.8, 2.2).
All 110 checks passed. Across 17,360 midpoint solves the maximum norm
drift was $1.98\times10^{-8}$ or less and the maximum absolute energy drift
was below $1.93\times10^{-8}$ Hartree. Physical gauge distances were below
$5.31\times10^{-8}$. Observed orders ranged from 1.99865 to 2.00004.
This tests integration at fixed decision resolution. Convergence of
continuous event times remains open.

## Reproduction

Use the pinned Python 3.12 scientific environment from
[the moving SOC workflow](.github/workflows/moving-soc.yml). Keep BLAS
single-threaded. The checked-in evidence used Python 3.12.16, NumPy 2.5.2
and SciPy 1.18.0. From the repository root run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python -m pytest -q tests/test_v030{6,7,8,9}_*.py tests/test_v031{0,1,2}_*.py
python examples/169_recompute_v0312_residual_clock.py \
  --rescore results/v0312_residual_clock_evidence.json --output results/rescored-v0312.json
python examples/169_recompute_v0312_residual_clock.py \
  --workers 2 --trace-directory results/traces-v0312 --output results/local-v0312.json
```

Rescoring rebuilds both references and reads the stored replay declarations.
The last command instead runs and replays every trajectory and requires a
new or empty trace directory. For a single saved trace, pass its decoded
JSON to `gaussian_dynamics.v312_clock.replay_clock_v312`. Exact replay is
scoped to the same numerical runtime. This short analytic test does not
certify continuum accuracy, training data or transfer to a molecular system.

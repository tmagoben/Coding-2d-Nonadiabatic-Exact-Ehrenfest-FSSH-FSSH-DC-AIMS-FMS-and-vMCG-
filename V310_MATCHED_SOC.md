# v0.30.10 pilot · When should a Gaussian packet enter the basis?

**Earlier growth had the larger effect in all four matched cases.** At a
fixed budget of seven packets it reduced the final spinor error by 73–84%
against the same-grid exponential. Adding an eighth packet to the early
schedule reduced that error by 1–21%. The order of the improvements also
held against a separate sine-DVR reference.

The [v0.30.9 experiment](V309_MOVING_SOC.md) changed the packet count, time of
birth, candidate geometry and number of moving shapes together. This pilot
prescribes the child geometries and varies one intervention per comparison.
The [numerical report](results/v0310_matched_soc_evidence.json) contains
84 completed trajectories and 12 stopped attempts. The stable package remains
v0.27.0.

## How the pairs were matched

All four schedules start with the same parent and a zero-amplitude child at
time zero. The parent shape moves throughout. Every packet's four complex
electronic coefficients evolve from birth. The table gives the remaining
birth times in atomic units, with a spacing of 0.005 within each interval.
The counts include the parent.

| Schedule | Planned count | Later births | Child shapes |
|---|---:|---|---|
| Early 8 | 8 | 0.005–0.030 | Frozen |
| Early 7 | 7 | 0.005–0.025 | Frozen |
| Delayed 7 | 7 | 0.040–0.060 | Frozen |
| Delayed 7 with activation | 7 | 0.040–0.060 | Apply the v0.30.9 activation rule |

Within a pair, the same initial packet determines each child's geometry, even
when the parent has moved before the birth. Write $Q_s$ for a shift
$s/\sqrt{\Gamma}$ in position and $P_s$ for $s\sqrt{\Gamma}$ in momentum.
The width is $\Gamma=1.1$ and the chirp is 0.08. The two orders follow the
v0.30.9 early and delayed selections. We extended the shorter order B with
the smallest unused positive momentum displacement.

| Sequence | Child 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| A | $P_{+1}$ | $Q_{-1}$ | $P_{-1}$ | $Q_{+1}$ | $P_{+2}$ | $Q_{-2}$ | $P_{-2}$ |
| B | $P_{+1}$ | $Q_{+1}$ | $Q_{-2}$ | $P_{-2}$ | $P_{-3}$ | $Q_{-3}$ | $P_{+2}$ |

The solver tests only the requested candidate, using the same rank, conditioning,
energy and residual checks as v0.30.9. A refusal stops that attempt. There is
no reselection, pruning or coefficient seeding. Every checkpoint records both
the proposed activation and the applied mask. The audit compares state histories
up to the intervention. All reference scores are computed after propagation.

## How much did each intervention help?

The entries are **percent reductions in phase-sensitive spinor error** at
$t=0.080$ in the fixed frame with $\Delta t=0.00025$. Each cell gives the
same-grid exponential first and sine DVR second. Each percentage uses its own
baseline $100(1-e_{\rm changed}/e_{\rm baseline})$. The effects cannot be added.

| Initial condition and sequence | Delayed 7 → early 7 | Early 7 → early 8 | Delayed 7 → allow activation |
|---|---:|---:|---:|
| Central A | 84.26 / 72.51 | 1.08 / 0.33 | Blocked |
| Central B | 72.85 / 65.46 | 20.92 / 11.73 | 17.15 / 16.28 |
| Displaced A | 84.26 / 63.63 | 1.09 / 0.18 | Blocked |
| Displaced B | 72.93 / 58.76 | 20.86 / 7.51 | 17.14 / 15.22 |

For example, in central A the same-grid error decreased from
$4.516\times10^{-4}$ to $7.107\times10^{-5}$ with earlier births. The eighth
packet lowered it to $7.030\times10^{-5}$. Sequence B benefited more from
the extra packet. These estimates depend on which geometry was added last.

The analytic singlet–triplet model and both references are described in
[the spatial study](V308_SOC_SPATIAL.md). The initial $(q,p)$ values are
$(0.1,0.3)$ and $(-0.25,0.55)$. The finite-difference exponential uses the
propagation grid ($L=7$, $h=1/8$). The sine-DVR solution uses $L=9$, $h=1/32$
and 160 Strang steps, so that comparison includes spatial discretization
effects. No phase fitting or renormalization is applied.

## Why two activation comparisons have no endpoint

The first child activated at 0.035 in both sequences when permitted. At
0.040, adding $Q_{-1}$ in A failed the metric check in both initial conditions,
both gauges and all three time meshes. The state remained at two packets.
We excluded those 12 partial runs from all final-time contrasts. B admitted
$Q_{+1}$ and completed the schedule.

As a cross-check, the audit reconstructs the weighted tangent directly in
the physical spin frame and applies an SVD to its stacked real and imaginary
parts. The enlarged basis has 24 real coefficient directions and eight
shape directions. With the squared singular-value cutoff
$\max(10^{-12},10^{-10}\sigma_{\max}^2)$, 31 of 32 directions survived in
the central case. In the displaced case, 30 survived in the fixed frame and
31 in the moving frame. The relative projection of the right-hand side onto
the discarded subspace ranged from $2.49\times10^{-8}$ to $3.69\times10^{-8}$,
above the $2\times10^{-8}$ tolerance. Both gauges agreed on the refusal.
The numerical rank depends on the parameterization and cutoff.

## Checks and scope

The 96 attempts covered two initial conditions, two sequences, four schedules,
two electronic frames and 5, 10 or 20 substeps per checkpoint. All replayed
exactly in the same runtime. The 16,800 forward steps exclude replay.
All 47 numerical checks passed, including the expected refusals. For completed
runs the observed time orders were 1.9951–2.0001 and the largest finest-step
gauge distance was below $5.85\times10^{-9}$. All ten feasible paired changes
reduced the error on both references in both frames at all three step sizes.

These are short deterministic controls with prescribed geometries. The two
sequences came from earlier work on the same model. A useful next test is to
repeat the timing comparison on new initial conditions with the schedules and
geometries fixed in advance. This study establishes no continuum accuracy,
molecular applicability, dataset certification or training eligibility.

## Reproduce

The recorded runtime used Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0.
From the repository root on Linux x86-64 with Python 3.12, run

```bash
python -m pip install --only-binary=:all: --require-hashes -r requirements-pyscf-v270-linux-x86_64-py312.txt
python -m pip install -e ".[dev]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0310_*.py
python examples/167_recompute_v0310_matched_soc.py --workers 2 \
  --output results/local-v0310.json --trace-directory results/local-v0310-traces
```

The tests reconstruct measurements from compact records and exercise selected
live runs. The command regenerates and replays every attempt. Use a new or
empty trace directory, or omit that option for in-memory replay.

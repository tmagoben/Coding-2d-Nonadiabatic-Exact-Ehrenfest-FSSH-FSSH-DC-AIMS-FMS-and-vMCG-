# v0.30.10 · Birth timing and shape activation at seven packets

**Earlier births lowered the error in both activation branches.** Moving the
first child helped more after early growth. Across the two initial conditions,
the timing advantage on the finest mesh was about 31% with just the parent
moving and 37% with both shapes moving. The [campaign report](results/v0310_matched_soc_evidence.json)
records **26 of 30 checks passing**. All four delayed case/arm combinations
exceeded the inherited absolute spinor-error limit.

## What is matched

The [previous study](V309_MOVING_SOC.md) compared eight early packets, seven
delayed packets and a two-packet control. Here both schedules start with the
same parent, add the same first child at zero, and admit five more children
in the same order. The seven-packet budget matches the smaller retained basis
from that study. We omit pruning, which would change the budget.

| Birth schedule | Subsequent birth times (a.u.) | Parent only from 0.065 | Parent and first child from 0.065 |
|---|---|---:|---:|
| Early | 0.005, 0.010, 0.015, 0.020, 0.025 | 7 packets, rank 60 | 7 packets, rank 64 |
| Delayed | 0.040, 0.045, 0.050, 0.055, 0.060 | 7 packets, rank 60 | 7 packets, rank 64 |

The timing contrast includes the extra time spent in the expanded basis.
The relative displacements are fixed. Absolute centers and momenta at birth
depend on the evolving parent. For a given schedule, both activation arms
start from exactly the same state at 0.065, one checkpoint after the last
delayed birth. They differ only in the first child's four shape derivatives
during the remaining 0.015 a.u. All complex spinor coefficients evolve from
birth, including on shapes that stay fixed.

### Basis and guards

An early seven-packet pilot using the first six v0.30.9 early slots failed
the first-child full-metric test. At 0.065 in the central fixed-frame pilot
with five substeps the trial rank was 60 of 64. Forcing that mask would
invalidate the activation contrast. We chose wider displacements and a late
fork in feasibility trials. An earlier fork at 0.035 with these wider slots
could pass activation yet fail the ensuing coarse midpoint iteration.

Both schedules prescribe the following sequence in parent width units,
with position steps scaled by $1/\sqrt{\Gamma}$ and momentum steps by
$\sqrt{\Gamma}$.

1. Momentum +1
2. Momentum −3
3. Position −3
4. Position +3
5. Momentum +3
6. Momentum −2

The driver scores all unused candidates against the current active tangent,
then admits only the prescribed slot if eligible. A blocked slot or a failed
first-child activation aborts the pair. There is no replacement candidate,
delayed retry, coefficient seed, phase fit or renormalization. The previous
greedy selector remains the default outside this experiment.

At each checkpoint the full activation proposal is diagnostic. The applied
mask stays fixed through each interval on either side of the fork. The first
child is the first dormant ID tested at the fork, against the parent alone.
The projected block must supply four directions and the full trial must
pass the inherited population, conditioning, speed and rank checks.
Midpoint evaluations require full rank $8N+4A$ for $N$ packets and $A$
moving shapes. Birth trials retain the rank-eight coefficient block, gain
agreement, zero-embedding, basis condition below $10^6$ and metric condition
at most $5\times10^9$ checks. Neither reference enters propagation or selection.

## Physical results

The model, two initial conditions, 111-point grid, fixed and moving electronic
frames, 0.005 checkpoint spacing and final time 0.080 follow v0.30.9.
These are phase-sensitive, quadrature-weighted physical spinor distances
in the fixed frame at $\Delta t=0.00025$. The same-grid oracle uses an
independently assembled finite-difference exponential. The sine-DVR oracle
uses half-domain 9, spacing 1/32 and 160 Strang steps. Its error includes a
spatial discretization difference.

| Schedule and moving shapes | Central grid | Displaced grid | Central sine DVR | Displaced sine DVR |
|---|---:|---:|---:|---:|
| Early, parent | 4.64066e-4 | 4.64745e-4 | 4.75862e-4 | 4.91172e-4 |
| Early, parent and child | 3.92228e-4 | 3.92636e-4 | 4.06101e-4 | 4.23561e-4 |
| Delayed, parent | 6.74214e-4 | 6.74927e-4 | 6.81958e-4 | 6.93185e-4 |
| Delayed, parent and child | 6.27153e-4 | 6.27650e-4 | 6.35461e-4 | 6.47228e-4 |

For each case, gauge, mesh and reference, the report subtracts delayed error
from early error at fixed activation, and parent-only error from activated
error at fixed timing. Negative differences favor earlier births or activation.
The interaction is the early activation difference minus the delayed one.
For the same-grid central case, activation reduced error by 7.184e-5 after
early births and 4.706e-5 after delayed births, giving an interaction of
−2.478e-5. The displaced interaction was −2.483e-5. Both references agreed
on the signs across all meshes and gauges.

The absolute 5e-4 limit fails on both references for every delayed arm.
Triplet errors stayed below 7.09e-7. Even the best central same-grid result
here is slightly above the historical two-packet error of 3.88857e-4.
The original 82% reduction used a different dictionary, activation history
and comparator. These conditional effects cannot decompose that reduction
or establish a general advantage for a larger basis.

### Validation and reproduction

The 24 paired traces cover 48 endpoints with 5, 10 and 20 substeps per
checkpoint. Counting the shared prefixes once gives 5,320 forward microsteps.
Exact replay reconstructs both tails and every trial. All observed orders
were between 1.9988 and 2.0000, with maximum finest-mesh physical gauge
distance below 2.73e-9. Squared-norm and energy drifts stayed below 1.94e-8
and 1.65e-8 Hartree respectively. This short analytic study leaves the
package release at v0.27.0. Continuum accuracy and dataset or training
eligibility remain uncertified.

Use the Linux x86-64 Python 3.12 environment from v0.30.9. The evidence
used Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0. From the repository root
run the following commands with a fresh or empty trace directory.

```bash
python -m pip install --only-binary=:all: --require-hashes -r requirements-pyscf-v270-linux-x86_64-py312.txt
python -m pip install -e ".[dev]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0309_*.py tests/test_v0310_*.py
python examples/167_recompute_v0310_matched_soc.py --workers 2 \
  --output results/local-v0310.json --trace-directory results/local-v0310-traces
```

The command writes the report and **exits 1** when any scientific check
fails. The recorded run has four false `delayed/*:references` checks.
Tests independently reconstruct the endpoints and verify that the report
preserves these failures. They also exercise a real paired replay, including
rejection of a modified, rehashed unselected trial. A passing regression
suite means the observations reproduced. The scientific verdict stays false.

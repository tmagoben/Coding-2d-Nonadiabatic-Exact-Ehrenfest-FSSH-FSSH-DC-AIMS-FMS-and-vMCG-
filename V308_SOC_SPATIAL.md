# v0.30.8 development · SOC spatial refinement and packet budgets

How much of the two-Gaussian error survives when the spatial grid is refined?
The native study repeats the adaptive decision on each grid. A separate
coefficient-only experiment isolates the effect of adding more Gaussian
functions. The stable release remains v0.27.0.

## Spatial experiment

The [v0.30.7 model](V307_ADAPTIVE_SOC_CONVERGENCE.md) has one singlet, three
triplet components, SOC scale 0.2 and mass 2 in atomic units. The initial
Gaussian has width 1.1 and chirp 0.08. The central and displaced initial
conditions are $(q,p)=(0.1,0.3)$ and $(-0.25,0.55)$. All runs keep the
original normalization and complex phase.

The native grid contains interior points $-L+h,\ldots,L-h$ with zero
Dirichlet values at $\pm L$. Thus the original 13 nodes from −3 to 3 use
$L=3.5$. Refining at fixed outermost node would move the boundary.

| Levels | Half-width $L$ | Spacing $h$ | Substeps per checkpoint |
|---|---:|---|---:|
| 0–2 | 3.5 | 0.5, 0.25, 0.125 | 80 |
| 3 | 5 | 0.125 | 80 |
| 4–6 | 7 | 0.125, 0.0625, 0.03125 | 80 |
| 7 | 7 | 0.03125 | 40 |

The eight settings, two initial conditions and two electronic gauges give 32
trajectories. At time zero the native residual oracle considers four child
geometries and performs projection and energy checks. The newborn starts with
dormant shape and unseeded electronic coefficients. The ordinary implicit
midpoint solver advances to 0.02, 0.04, 0.06 and 0.08. Each checkpoint applies
the original activation and topology checks. The two-packet cap stays fixed.
Levels 6 and 7 isolate sensitivity to halving the timestep.

### Operator and frame checks

The prepared bridge builds the original audited sparse Hamiltonian. On the
declared stationary linear-phase model it batches the straight Wilson
sections $W(R\leftarrow q)=G(R)^\dagger G(q)$ and shares the resulting
coefficient basis between field and Jacobian. Each call checks the provider
binding, analytic configuration and sampled grid. The tangent includes the
center connection term. The metric solve, center transport audits, midpoint
tolerances and activation gates are inherited. Generic molecular providers
retain pointwise evaluation. A distinct straight-path endpoint one floating-point
step away now receives its actual transport. Exact coincidences give identity,
and degenerate intermediate legs still fail validation.

Two independent calculations check different errors.

1. A fixed-frame three-point stencil and sparse exponential check the native
   grid operator after transformation back to the spin basis. The same-grid
   error compares the Gaussian result with this finite-grid evolution.
2. A sine-DVR Strang evolution uses 160 steps on $L=9$, $h=1/32$. The
   reference study changes box, spacing and timestep separately. It restricts
   fine fields to shared nodes for spacing tests and zero-extends the smaller
   box for domain tests. Gaussian endpoints can instead be evaluated directly
   on the common grid using $\psi(R)=\sum_i g_i(R)G(q_i)c_i$.

All endpoint distances use $\sqrt{h\sum_{n,s}|\Delta\psi_s(R_n)|^2}$.
The reported spatial order is $\log_2(d_{h,h/2}/d_{h/2,h/4})$. Each triple
must preserve the admitted shapes, activation masks, checkpoint times and
topology events. The evidence retains adjacent differences even when an
order is withheld. Entries 0–1 in each difference array measure small-box
refinement, 2–3 change the domain, 4–5 measure large-box refinement, and 6
changes the timestep.

## Prospective basis experiment

The fixed-geometry comparison uses $L=7$, $h=1/8$. The dictionary consists
of the parent and twelve signed coordinate or momentum displacements at one,
two and three width units. A trial adds all four electronic columns. An SVD
of the quadrature-weighted basis supplies orthonormal columns $Q$. The next
packet minimizes

$$
\lVert (I-QQ^\dagger) H\psi(0) \rVert_2.
$$

The initial state remains in every space. Each selected block must add four
directions, the minimum singular value must exceed $10^{-12}$ and the
condition number must stay below $10^6$. Each prefix of size 1, 2, 4 or 8
evolves under $Q^\dagger H Q$. Only after both gauges finish selection and
propagation does the code compute the independent grid endpoint for scoring.

At eight packets, each non-parent removal is tried independently. Let $P$
be the full projector, $P_-$ the trial projector, $\psi_-=P_-\psi$ and
$E=\langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle$ at the full endpoint.
The two diagnostic budgets are

$$
\frac{\lVert\psi_- - \psi\rVert^2}{\lVert\psi\rVert^2}\le 2\times10^{-7},
\qquad
\frac{\lVert P_-(H-E)\psi_- - P(H-E)\psi\rVert}{\lVert P(H-E)\psi\rVert}
\le 0.01 .
$$

Using the same energy origin in both terms makes the decision invariant to
adding a scalar to $H$. A $+10$ Hartree shift tests this directly. The state
budget follows the inherited projection gate. The 1% action budget was chosen
after inspecting these fixtures. No removal is executed and the trials do
not predict errors over a future time interval.

## Measured results

The [committed evidence](results/v0308_soc_spatial_evidence.json) comes from
source commit `bf8c6f2e29f25cda19a61338773660439dc64fc4` on Python 3.12.16,
NumPy 2.5.2 and SciPy 1.18.0. All 32 native trajectories completed, with
9,600 integration substeps. All 26 top-level checks passed, including the
independent reference study (18 checks) and the fixed-geometry study (16 checks).

| Initial condition | Large-box order, fixed / moving | Finest fixed-frame error vs sine reference | Finest gauge difference |
|---|---:|---:|---:|
| Central | 1.996305 / 1.996305 | 4.42758e-4 | 4.16388e-9 |
| Displaced | 1.995643 / 1.995643 | 4.43061e-4 | 5.02426e-9 |

Every child activated at the sampled time 0.04. In both gauges the displaced
case at $L=3.5$, $h=0.125$ chose $q_0-1/\sqrt{1.1}$ at unchanged momentum.
The adjacent runs chose $p_0+\sqrt{1.1}$ at unchanged position. The two
comparisons touching this switch mix grid and admission effects. The displaced
small-box order is therefore absent from the numerical report.

At fixed $h=0.125$, enlarging the half-width from 5 to 7 changed the common
fields by at most $2.51\times10^{-10}$. Halving the finest-grid timestep
changed them by at most $7.44\times10^{-8}$. The residual error near
$4.43\times10^{-4}$ persists across both checks. These observations are
consistent with a limitation of the two-packet manifold or adaptation policy.
They cannot isolate which one dominates.

| Maximum across native runs | Observed | Gate |
|---|---:|---:|
| Independent grid exponential discrepancy | 3.92e-13 or less | < 1e-10 |
| Scaled midpoint residual | 0.996398 | ≤ 1 |
| Midpoint metric condition | 9.174e8 | ≤ 1e10 |
| Squared-norm drift | 4.054e-8 | < 2e-6 |
| Energy drift (Hartree) | 1.430e-8 | < 1e-6 |

The following errors use the independent exponential on the **same**
$L=7$, $h=0.125$ grid as the coefficient-only calculation. They describe
a different manifold and reference from the adaptive table.

| Fixed geometry | 1 packet | 2 packets | 4 packets | 8 packets |
|---|---:|---:|---:|---:|
| Central | 1.77642e-2 | 1.01218e-2 | 1.41885e-3 | 1.74793e-4 |
| Displaced | 2.23702e-2 | 7.71304e-3 | 1.68581e-3 | 2.48488e-4 |

Both gauges chose the same packets. The largest weighted basis condition
number was 48.74. At the central endpoint, removing dictionary element 5
or 10 met the state budget, but neither met the action budget. At the
displaced endpoint, 10 and 12 met the state budget and only 12 also met
the action budget. Removing 10 changed the centered action by about
1.21% in each case despite a squared relative state loss below $1.2\times10^{-7}$.

## Reproduction and scope

From a clean checkout with Python 3.12, run the following commands. The optional
trace directory must be empty or new.

```bash
python -m pip install -e ".[dev]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0308_*.py
python examples/165_recompute_v0308_soc_spatial.py --workers 2 \
  --output results/local-v0308.json --trace-directory results/local-v0308-traces
```

The generator replays the admission and entire checkpoint trajectory for
level 0 of each case and gauge. Other levels carry a null replay field.
Compact rows store checkpoint states, trajectory fingerprints and solver
extrema. The offline audit reconstructs physical fields, grid errors, gauge
differences and convergence orders. Replaying the underlying microsteps
requires the full receipts and the same numerical runtime.

The next experiment should test repeated births and guarded removals in a
larger moving basis, including the effects of shape activation and nonlinear
solver conditioning. This analytic short-time fixture grants no continuum,
dataset, training or general molecular certification.

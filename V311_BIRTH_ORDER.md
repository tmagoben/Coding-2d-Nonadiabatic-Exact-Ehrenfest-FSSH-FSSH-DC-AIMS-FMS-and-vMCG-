# v0.30.11 · Where does the seven-packet error come from?

The [v0.30.10 study](V310_MATCHED_SOC.md) held the final budget and activation
clock fixed. Its four delayed comparisons failed the spinor threshold. Here
the first question is whether any coefficients on those final shapes could
meet the threshold. The second is whether changing birth order, spacing or
one birth time improves the actual TDVP evolution.

**The delayed shapes could represent a more accurate state.** In all 48
delayed endpoint/reference comparisons from v0.30.10, the best error at fixed
shapes was below $5\times10^{-4}$. The error *within* their span alone
exceeded that limit. It accounted for 60.7–70.7% of squared error. We used
this diagnosis to design the interventions below. Reference spinors never
enter a birth, activation or midpoint solve.

## What is measured

In atomic units, the four-component field in the fixed electronic frame is

$$
\Psi(x)=\sum_{j=1}^N g_j(x) U(q_j)c_j,\qquad
g_j(x)=(\Gamma_j/\pi)^{1/4}
\exp[-(\Gamma_j-iB_j)(x-q_j)^2/2+ip_j(x-q_j)].
$$

The center rotation $U(q_j)$ is the identity in the fixed gauge. The analytic
fixture has complete four-state local spinors and unitary center rotations.
Consequently the spatial span is identical for each of four independent
right-hand sides. On each uniform reference grid, compute the thin SVD of
$G_{ij}=\sqrt h\,g_j(x_i)$ and let $P=QQ^\dagger$ use the retained left
singular vectors. All seven singular values must exceed
$\max(10^{-12},\sigma_1/10^6)$. The lifted complex rank is 28.

For the physical error $e=\sqrt h(\Psi-\Psi_{\rm ref})$, orthogonality gives

$$
E^2=\underbrace{\|(I-P)e\|_F^2}_{E_\perp^2}
   +\underbrace{\|Pe\|_F^2}_{E_\parallel^2}.
$$

* $E_\perp$ is the smallest error achievable with unconstrained complex
  coefficients on these final shapes. The fit need not conserve energy or norm.
* $E_\parallel$ compares the propagated field with that fit. It includes
  the entire propagation and basis history. It cannot isolate timestep error.
  The sine-DVR comparison also includes the spatial operator difference.

Compute the two projectors separately on the 111-node finite-difference (FD)
grid and 575-node sine grid. Preserve the global phase. The decomposition
checks squared closure and orthogonality to relative $10^{-12}$. Tests solve
the full complex block least-squares problem independently. Signed changes
in **squared** components add to the signed change in squared total error.

### What an unseeded birth can change immediately

Initially only the parent's shape moves. The first child is born at zero.
At the next birth, write $P_-$ and $P_+$ for the nested coefficient spaces
and $u$ for the normalized component of the new Gaussian orthogonal to the
old space. Then $P_+-P_-=uu^\dagger$. The physical field and total error
are continuous because the appended spinor is zero, but

$$
E_{\perp,-}^2-E_{\perp,+}^2
=E_{\parallel,+}^2-E_{\parallel,-}^2
=\|u^\dagger\sqrt h\,\Psi_{\rm ref}(t)\|_2^2.
$$

The arrival audit obtains $u$ by QR and checks both equalities against the
SVD results within $10^{-17}$ absolute squared error. The FD reference is
propagated to the actual birth time by a separate sparse exponential.
For the central fixed-frame finest mesh the transferred norm was
$3.456\times10^{-5}$ at 0.005 and $2.774\times10^{-4}$ at 0.040.
An earlier birth gives the new coefficients longer to evolve. The identity
at a birth alone makes no prediction about the final error.

## Controlled changes

The real McLachlan solve still minimizes
$\|J\dot\theta+i(H\Psi)_w\|_2^2$. Each packet contributes eight real
coefficient directions. Each moving shape contributes position, momentum,
log-width and chirp. The two branches share a single state at 0.065 and
continue to 0.080 with rank 60 (parent) or 64 (parent and first child).
Every admission, full-rank midpoint check and activation guard is inherited.

The following ordered slots are relative to the moving parent. A signed
position step is in units of $1/\sqrt{\Gamma}$ and momentum in units of
$\sqrt{\Gamma}$. The absolute shapes may therefore differ between schedules.

| Plan | Six displacements in order | Comparison |
|---|---|---|
| v0.30.10 control | p+1, p−3, q−3, q+3, p+3, p−2 | Archived, rescored |
| Swap | p+1, p−2, q−3, q+3, p+3, p−3 | Exchange slots 2 and 6 |
| Closer | p+1, p−2, q−2, q+3, p+3, p−3 | Change only slot 3 relative to swap |

Each sequence uses both early (0, .005, .010, .015, .020, .025) and delayed
(0, .040, .045, .050, .055, .060) clocks. **Advance one** uses the closer
sequence and changes only .040 to .005 on the delayed clock. All other times
are fixed. The comparison of advance one with closer early advances the
remaining four births together.

The swap was motivated by local squared TDSE defect reduction. At .040 the
central control predicted $4.862\times10^{-5}$ for p−2 versus
$9.836\times10^{-6}$ for p−3. Feasibility pilots checked the closer sequence
for activation rank and convergence. These are preassigned interventions
within each trajectory. No global optimality or out-of-sample validation is
claimed.

## Endpoint evidence

The values below are actual propagated spinor errors multiplied by $10^6$,
in the fixed electronic frame at $\Delta t=0.00025$. Each entry gives
**parent only / parent and first child**. Both must be below 500 for both
arms to meet the respective spinor limit.

| Plan | Central FD | Displaced FD | Central sine | Displaced sine |
|---|---:|---:|---:|---:|
| Control delayed | 674.2 / 627.2 | 674.9 / 627.6 | 682.0 / 635.5 | 693.2 / 647.2 |
| Swap delayed | 621.7 / 570.4 | 622.4 / 570.9 | 630.2 / 579.6 | 642.2 / 592.4 |
| Closer delayed | 557.0 / 528.8 | 557.4 / 529.2 | 566.4 / 538.7 | 579.4 / 552.2 |
| Advance one | 485.1 / 452.4 | 485.5 / 452.7 | 496.4 / 464.5 | 510.8 / 479.7 |
| Control early | 464.1 / 392.2 | 464.7 / 392.6 | 475.9 / 406.1 | 491.2 / 423.6 |
| Swap early | 442.3 / 366.3 | 442.9 / 366.7 | 454.7 / 381.2 | 470.6 / 399.7 |
| Closer early | 323.2 / 270.9 | 324.2 / 271.5 | 340.0 / 290.8 | 361.1 / 314.6 |

For central FD with the first child moving, swapping the early order reduced
$E_\parallel$ from 188.3 to 132.5 in these units. Moving q−3 to q−2
then lowered $E_\perp$ from 341.5 to 243.7. In the closer sequence, moving
one birth forward reduced $E_\parallel$ from 467.7 to 381.1. Advancing
the remaining four reduced it to 118.4. Thus the comparisons distinguish
how well the final shapes can represent the reference from how closely the
actual coefficients approach that representation.

The best new result is conditional on this seven-packet design. The
v0.30.9 early eight-packet FD error was about 70.3 in the same units.
The present experiment does not recover or explain that entire difference.

## Validation and reproduction

The [evidence](results/v0311_birth_order_evidence.json) includes 60 new paired
rows, plus independent rescoring of the 24 archived control rows in
[the preceding report](results/v0310_matched_soc_evidence.json). Across two
initial conditions, two gauges, three meshes and two activation arms this
gives 168 endpoints and 336 endpoint/reference comparisons. The controls
are pinned by the hash of the original rows. New runs replay every trial
and both branches. Their 13,300 forward microsteps count each common prefix
once. The stable package remains v0.27.0.

**116 of 129 checks passed.** Twelve reference checks failed across the three
fully delayed plans, including four from the old controls. The thirteenth
was the displaced parent-only advance-one arm, which passed FD but missed
the sine limit. All other checks passed. The original reference limits are
unchanged. Results remain exploratory and carry no continuum, dataset or
training certification.

For new runs, the observed order ranged from 1.99647 to 1.99999. The largest
finest-mesh gauge discrepancy was below $3.59\times10^{-9}$. The maximum
midpoint condition was $5.225\times10^9$, within the $10^{10}$ solver
limit. The stricter $5\times10^9$ admission limit applies at births.
Squared-norm and energy drifts were below $2.55\times10^{-8}$ and
$2.32\times10^{-8}$ Hartree. Endpoint squared closure was below
$8\times10^{-22}$ and arrival balance below $1.28\times10^{-21}$.

Use the v0.30.10 Linux x86-64 Python 3.12 environment. The recorded runtime
used Python 3.12.16, NumPy 2.5.2 and SciPy 1.18.0. Run from the repository
root with a new or empty trace directory.

```bash
python -m pip install --only-binary=:all: --require-hashes -r requirements-pyscf-v270-linux-x86_64-py312.txt
python -m pip install -e ".[dev]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q tests/test_v0308_*.py tests/test_v0309_*.py tests/test_v0310_*.py tests/test_v0311_*.py
python examples/168_recompute_v0311_birth_order.py --workers 4 \
  --trace-directory results/local-v0311-traces --output results/local-v0311.json
```

To recompute the endpoint and arrival diagnostics from stored rows without
rerunning trajectories, use

```bash
python examples/168_recompute_v0311_birth_order.py \
  --rescore results/v0311_birth_order_evidence.json --output results/rescored-v0311.json
```

Both commands write a report and **exit 1** on scientific failure. Expect
the 13 reference misses above. Rescoring reads archived replay flags and
records its own runtime. Only the full command regenerates and replays all
new trajectories. Tests independently check the failures, the two error
components, shared embeddings and replay rejection of a rehashed change.

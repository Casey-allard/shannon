# qd-p2-w15 — SDP / moment feasibility bounds for local-dimension m=11 ensembles

**Agent:** `qd-p2-w15` (direct worker, Pod 2 — quantum lower construction)
**Assignment:** SDP / moment / relaxation feasibility bounds for the m=11
entanglement-assisted zero-error ensemble on `C7 ⊠ C7` at small/local
dimension.
**Status:** numerical / computer-assisted-relaxation evidence only.
**Global claim:** none. `10 <= alpha*(C7 ⊠ C7) <= 11` is unchanged; no m=11
witness was produced; no residual below `1e-12` was found; no global upper or
lower bound on `alpha*` is claimed.

Environment: every run used
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
with numpy 2.5.4, scipy 1.18.1, cvxpy 1.9.4, CLARABEL and SCS. No installs,
no git, no compiled artifacts; writes are only inside this agent directory.

---

## 1. Exact problem and conventions

From the read-only prior `common/c7sq.py`: `VERT` lists the 49 vertices
`(i,j) in Z7^2`; the confusability mask `M` has 441 ordered confusable pairs
(`u~v` iff `u=v` or `u,v` adjacent in the strong product), so the closed
neighbourhood has 9 vertices, `N0 = {-1,0,1}^2 mod 7`, and the 196 unordered
edges are `C7 ⊠ C7`.

An unrestricted m-message ensemble at local dimension `r` is

```
rho >= 0,  Tr rho = 1,
beta_i^u >= 0  (i=0..m-1, u in V, r x r),
sum_u beta_i^u = rho   for every i,
beta_i^u beta_j^v = 0   for i != j and u ~ v.
```

Since `beta_i^u` and `beta_j^v` are PSD, `beta_i^u beta_j^v = 0` implies and
is implied by `Tr(beta_i^u beta_j^v) = 0`.

---

## 2. Result table (all numbers are float solver receipts, not exact proofs)

| # | Relaxation / restricted ansatz | Problem | CLARABEL status | Key numbers |
|---:|---|---|---|---|
| R1 | General HS-Gram relaxation (prior R2), normalized `S = 1^T P 1 = 1` | m=11 | **optimal**, obj 0 | `t=7.57 s`; `S=1.0000000000000107`; `min eig(P-Q) = -8.37e-15`; `min eig(P+10Q) = +1.84e-06`; `Tr P=0.9996512`; `P_00=0.0204010` |
| R1 | same, m=12 control | m=12 | **infeasible** | `t=15.78 s` (reproduces prior theta-floor 11.0069) |
| R1b | Scale-invariant `max S / Tr P` under R1 constraints | m=11 | **optimal** | value `1.001413790990341`; `t=34.85 s` (`S=1^T P1`, `TrP=49 P_00`) |
| R2 | Valid actual-scale Gram relaxation + identity-row consequence (`S=Tr rho^2 in [1/r,1]`, `P_00 >= 1/(2401 r)`, `P,Q <= S/49`) | m=11, r=1..100 | **optimal** for every tested r (r=7,10 `optimal_inaccurate`, min eig down to `-1.06e-09`) | feasible for all tested r=1,2,3,4,5,6,7,8,10,12,16,24,32,48,49,64,100; e.g. r=7: `S=0.835470`, `P_00=1.705e-02`, `min eig(P-Q)=-7.16e-10`, `min eig(P+10Q)=+3.80e-06` |
| R2b | Restricted uniform-trace symmetric relaxation: R2 **plus** `P_00 <= 1/2401` | m=11, r=1..64 | **infeasible for r<=48**, **optimal for r>=49** | r=1..48 all infeasible; r=49: `S=0.02040846`, `P_00=4.16314e-04`; r=50,56,64 optimal; `max S` at r=7 infeasible, at r=49 optimal `0.02043703` |
| R3 | d=7 Weyl-Heisenberg-covariant (`Z7^2`) level-1 Shor/moment LP (50 vars, 257 constraints) | m=11 | **infeasible** (`t=7.89 s`, no warnings) | SCS backup also **infeasible** (`t=3.87 s`); uniform-violation margin `t* = 8.72249e-06 > 0`; full duals recorded (257 nonzero) |
| R3 control | same LP, m-scan | m=2..12 | **optimal for m=2,3,4; infeasible for m=5..12** | restricted covariant no-go starts at m=5 |
| R4 | Direct nonlinear projected gradient on d=7 Weyl-covariant seeds (LP-moment-seeded and random controls) | m=11 | numerical local search | best residual metric `6.49354e-05` (random PSD control); LP-moment-seeded best `8.76674e-05`; **no residual near 1e-12** |

Detailed raw receipts: `outputs/summary.json`, `outputs/sdp_gram_scan.json`,
`outputs/sdp_valid_scan.json`, `outputs/weyl_shor_sdp.json`,
`outputs/weyl_shor_threshold.json`, `outputs/weyl_nonlinear_check.json`,
`outputs/sdp_dual_receipts.json`.

---

## 3. What each relaxation actually says

### R1 — general Hilbert–Schmidt Gram relaxation (dimension-free)

Define the 49m x 49m Gram matrix
`G_{(i,u),(j,v)} = Tr(beta_i^u beta_j^v) >= 0`. Averaging over
`Aut(C7⊠C7) x S_m` gives a block matrix with same-message block `P` and
different-message block `Q` (both 10-orbit invariant 49x49 matrices):

* `P - Q >= 0` and `P + (m-1) Q >= 0` (PSD of the averaged Gram);
* `Q` vanishes on the three confusable orbits `(0,0), (0,1), (1,1)`;
* `P >= 0, Q >= 0` entrywise (PSD matrices have nonnegative HS inner products);
* common row sum `P 1 = Q 1`;
* normalization `1^T P 1 = Tr(rho^2) = 1` in R1 (scale-invariant).

**Result.** R1 is feasible at m=11 (CLARABEL `optimal`, objective 0, eigenvalue
margins above) and infeasible at m=12. This reproduces the prior round-1
W03 result and the Lovász-theta floor `floor(theta(C7⊠C7))=11`; hence this
first-order Gram relaxation **cannot** exclude m=11. The scale-invariant
maximum `S/TrP = 1.001413790990341` measures how far the averaged Gram is from
the "near-orthogonal unit-vector" ray (`S/TrP = 1` would be attained if the 49
terms per message were mutually orthogonal).

### R2 — valid actual-scale Gram relaxation with the identity vector

In an actual r x r ensemble the vectorization of the identity matrix `I_r`
has squared Hilbert–Schmidt norm `Tr(I^2)=r` and inner product
`Tr(beta_i^u)=1/49` with every `beta_i^u`. Including it in the Gram matrix and
using Schur complement gives, in addition to the R1 constraints, the
dimension-dependent necessary condition

```
S := 1^T P 1 = Tr(rho^2) >= 1/r,      S <= 1,
P_00 = Tr((beta_i^u)^2) >= 1/(2401 r)   (since Tr beta_i^u = 1/49),
P_uv, Q_uv <= S/49                       (since beta_i^u <= rho).
```

These constraints are all necessary for any exact r x r ensemble after
averaging its Gram matrix over `Aut x S_m` (the diagonal lower bound follows
from `Tr(B^2) >= (Tr B)^2/r` and Cauchy–Schwarz on the traces, which sum to
11 over all 11x49 pairs).

**Result.** This valid relaxation is **feasible for every tested local
dimension `r = 1,2,...,100`** (CLARABEL optimal; r=7 and r=10 returned
`optimal_inaccurate` with PSD eigenvalue margins around `-1e-9`, still
consistent with approximate feasibility). Therefore this first-order
Gram + identity-vector SDP does **not** prove infeasibility at any small
local dimension, including the Weyl-natural r=7. The obstruction is the
nonconvex requirement that the abstract Gram vectors be realized by
PSD r x r matrices (rank/cone structure), not a first-order trace/purity
inequality.

### R2b — restricted uniform-trace symmetric variant (important caveat)

If one additionally imposes `P_00 <= 1/2401`, the SDP becomes **infeasible
for every r <= 48** and optimal for `r >= 49` (the scale-invariant ratio
`max S/TrP = 1.00141379` plus `S<=49*P_00` gives the integer threshold
`49`). We report this as an explicitly **restricted/relaxed** result:

* `P_00 <= 1/2401` is valid for an ensemble with
  `Tr(beta_i^u) = 1/49` **for every i,u** (a uniform-trace, fully symmetric
  ansatz).
* It is **not** a valid consequence for the symmetry-averaged Gram matrix of
  an arbitrary exact ensemble: averaging `Tr((beta_i^u)^2)` over the
  transitive `Aut x S_m` orbit gives
  `(1/(11*49)) sum_{i,u} Tr((beta_i^u)^2)`, whose upper bound from
  `sum_u Tr beta_i^u = 1` is `1/49`, not `1/2401` (only the lower bound
  `1/(2401 r)` survives averaging, via Cauchy–Schwarz).
* Consequently the `r <= 48` infeasibility is **not** a valid lower bound on
  the local dimension of unrestricted exact m=11 ensembles. The valid R2
  relaxation is feasible for all tested r. This distinction is recorded in
  `outputs/summary.json` and in the script docstring
  (`scripts/sdp_gram_scan.py`, `diag_upper` flag).

### R3 — d=7 Weyl–Heisenberg-covariant level-1 Shor/moment relaxation

This is the symmetry-reduced fixed-dimension relaxation requested for the
natural `d = r = 7` case. Use `U_g = X^{g1} Z^{g2}` on `C^7` with
`Z X = omega X Z`, `omega = exp(2 pi i / 7)`, and the covariant ansatz

```
beta_i^g = U_g B_i U_g^*,       B_i >= 0 Hermitian 7x7,    Tr(B_i) = 1/49
(equivalent to sum_g beta_i^g = I_7/7 = rho),
B_i U_Delta B_j U_Delta^* = 0   for i != j, Delta in N0.
```

We build an orthonormal Hermitian basis of `Herm_7`:
`E_0 = I/sqrt(7)` plus 24 real 2D pairs transforming under the 24 nontrivial
characters of `Z7^2` under gauge conjugation `B -> U_a B U_a^*`. The level-1
Shor/moment SDP over the 49 real coordinates per seed is convex and invariant
under message permutations `S_m` and this gauge group; averaging over both
leaves 25 real 2D-irrep parameters `mu_rho` (same message) and `nu_rho`
(different messages), with the trace coordinate fixed
`mu_0 = nu_0 = 1/(49^2*7) = 1/16807`:

* `mu_rho - nu_rho >= 0`, `mu_rho + 10 nu_rho >= 0` (PSD of the 11x11 moment
  block per irrep);
* 9 scalar equations `sum_rho w_rho(Delta) nu_rho = 0` for `Delta in N0`
  (equivalently the expected matrix equations; gauge invariance makes the
  expected products scalar, so the full matrix equations reduce to these
  scalar trace equations);
* `0 <= q(Delta) <= 1/343`, `0 <= p(Delta) <= 1/343` for all 49 differences
  `Delta` (`beta <= rho`, `Tr rho = 1`);
* `1/16807 <= p(0) = E Tr(B_i^2) <= 1/2401`.

**Result.** At m=11 the reduced LP is **infeasible** with CLARABEL (7.89 s,
zero warnings) and independently **infeasible** with SCS (3.87 s). The
minimum uniform violation LP gives `t* = 8.72249e-06 > 0`, so infeasibility
is robust and not just a boundary tolerance. All 257 constraint dual values
are stored in `outputs/weyl_shor_sdp.json` (`dual_nonzero`); compact dual
min-eigenvalue receipts for the Gram SDPs are in `outputs/sdp_dual_receipts.json`.
The same LP is feasible for m=2,3,4 and infeasible for m=5..12.

**What it proves.** No exact ensemble exists in the **d=7 Weyl–Heisenberg
covariant ansatz** with m=11 (indeed no m>=5 in this covariant ansatz), because
the relaxation is a necessary condition for that ansatz. **What it does not
prove:** nothing about non-covariant d=7 ensembles, arbitrary r, or global
`alpha*(C7⊠C7)`; this is a restricted-ansatz no-go, not a global upper bound.
It is consistent with the full-covariance Gram scan being infeasible at r=7
for the restricted uniform-trace variant and with the R4 local searches.

### R4 — direct nonlinear feasibility check (SDP/LP-moment seeded)

Using the least-violating LP solution (covariance blocks clipped to PSD) we
sampled Gaussian seeds `B_i`, projected them onto PSD with trace `1/49`, and
ran projected gradient on

```
F(B) = sum_{i!=j} sum_{Delta in N0} || B_i U_Delta B_j U_Delta^* ||_F^2
```

with exact analytic gradient and PSD/trace projection, 200 steps per seed
(8 LP-moment-seeded starts and 4 random PSD controls). Residual metric:
max over `i!=j`, `Delta in N0` of `||B_i U_Delta B_j U_Delta^*||_F`, plus
trace/PSD defects. Best overall residual was `6.493537922953697e-05`
(random PSD control); the best LP-moment-seeded residual was
`8.766735862989233e-05`. No run approaches the `1e-12` witness threshold, and
no candidate arrays or `povm_code` manifest were produced. This is a
numerical local-search diagnostic only, not a proof of infeasibility.

---

## 4. Duals, residuals, eigenvalues (receipts)

* `outputs/sdp_gram_scan.json` — R1/R1b/R2b primal/dual statuses, times,
  orbit values, `S`, `TrP`, `P_00`, min eigenvalues of `P-Q` and `P+10Q`.
* `outputs/sdp_valid_scan.json` — valid R2 scan over r=1..100.
* `outputs/sdp_dual_receipts.json` — CLARABEL dual values for prior_R2 m=12
  (infeasible), restricted actual-scale m=11 r=7 (infeasible), and valid
  actual-scale m=11 r=7 (optimal_inaccurate). For the two infeasible SDPs the
  two 49x49 PSD-block duals have strictly positive min eigenvalues
  (`+3.53, +1.56` for m=12; `+68.02, +8.29` for restricted r=7).
* `outputs/weyl_shor_sdp.json` — full R3 LP data: weights, `group_reps`,
  zero-equation rows, status, dual values (`dual_nonzero`, 257 entries).
* `outputs/weyl_shor_threshold.json` — m-threshold scan, `t*`, SCS backup.
* `outputs/weyl_nonlinear_check.json` — R4 starts, residuals, margin LP.
* `outputs/summary.json` — compact machine-readable summary with SHA-256
  hashes of scripts/outputs.

No exact rational/algebraic certificate is claimed; all duals are float64
solver duals. No `< 1e-12` witness claim is made.

---

## 5. Scripts and reproduction (from this agent directory)

All scripts are pure Python, use only numpy/cvxpy (CLARABEL/SCS), write only
under this directory, and were run with
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

| Script | Purpose |
|---|---|
| `scripts/lib_c7sq.py` | Read-only import of prior `common/c7sq.py` (`VERT`, `M`, `verify_ensemble`, ...), orbit definitions, Weyl unitaries `U_g`, `NEIGH0`. |
| `scripts/sdp_gram_scan.py` | R1 prior-R2 reproduction, R1b ratio SDP, R2 actual-scale Gram SDP with `diag_upper` flag, r-scan, `maxS` checks. |
| `scripts/sdp_valid_scan.py` | R2 valid scan over r=1..100 without the invalid `P_00` upper bound. |
| `scripts/weyl_shor_sdp.py` | Builds orthonormal Hermitian basis, gauge checks, R3 reduced LP, saves `weyl_shor_sdp.json`. |
| `scripts/weyl_shor_threshold.py` | R3 m=2..12 scan, minimum uniform violation `t*`, SCS backup. |
| `scripts/weyl_nonlinear_check.py` | R4 LP-moment-seeded + random PSD nonlinear projected-gradient check. |
| `scripts/sdp_dual_receipts.py` | Re-solves three Gram SDP cases and records compact dual receipts. |
| `scripts/make_summary.py` | Assembles `outputs/summary.json` and hashes. |

Reproduce (run from the agent directory; long R3 basis computation ~117 s):

```bash
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sdp_gram_scan.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sdp_valid_scan.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/weyl_shor_sdp.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/weyl_shor_threshold.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/weyl_nonlinear_check.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sdp_dual_receipts.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_summary.py
```

## 6. Honest limitations

* No global `alpha*(C7⊠C7)` statement; the bracket `{10,11}` remains open.
* R1/R2/R2b are first-order Gram relaxations; they drop PSD-matrix realization
  and rank constraints. R2 feasibility shows only that these first-order
  conditions do not exclude small r; R2b infeasibility is only for the
  explicitly restricted uniform-trace symmetric relaxation (not arbitrary
  ensembles).
* R3 is a restricted `d=7` Weyl–Heisenberg covariant ansatz with a level-1
  moment relaxation; its infeasibility is a restricted-ansatz no-go and a
  float-solver result (CLARABEL + SCS), not an exact rational certificate.
* R4 is a short numerical local search; its `6.49e-5` best residual is far
  from a `1e-12` witness and carries no witness/certificate claim.
* No other pod's Round-1 output was read; the prior campaign was used
  read-only only through `common/c7sq.py` and prior results as context.

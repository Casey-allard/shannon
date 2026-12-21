# qd-p2-w05 — Deep polish and floor diagnosis of the d=6 lead 2.5093e-6

**Agent:** `qd-p2-w05` (Pod 2 `pod2_quantum_lower`, Round 1)
**Assignment:** Deep polish and floor diagnosis of the d=6 lead stored at
`PRIOR/agents/lq-p4l-w06/outputs/arrays/polished_d6.npz` (r=36, independent
residual 2.509345e-6), plus comparison with d=5/d=4 polished leads.
**Status:** numerical diagnosis / negative polish result. **No m=11 code, no
residual `< 1e-12`, no `povm_code` manifest, no exact lift.** The bracket
`10 <= alpha*(C7⊠²) <= 11` is unchanged.

---

## 1. Headline: the d=6 lead is exactly the trivial uniform ensemble

Reproducing `PRIOR/agents/lq-p4l-w06/outputs/arrays/polished_d6.npz` with the
shared `PRIOR/common/c7sq.py::verify_ensemble` gives:

| quantity | value |
|---|---:|
| `residual_metric` | **2.5093447466420677e-06** |
| `cross_product_fro_max` | 2.5093447466420677e-06 |
| `sum_residual` | 2.776e-17 |
| `min_eig_rho` | +3.471e-17 |
| `min_eig_beta` | -8.188e-19 |
| `rho` trace / rank (>1e-10) | 1.0 / **33** (3 zero eigenvalues) |
| `max_{i,u} ||beta_i^u − rho/49||_F` | **7.87e-17** (relative 2.13e-14) |

That is, **every one of the 539 blocks is the same matrix**:
`beta_i^u = rho/49` for all `i=0..10`, `u=0..48`. All 539 blocks have the
identical spectrum `eig(rho)/49` and commute to `~3e-20`.

Consequently the cross residual is an exact algebraic identity, not a
non-trivial constraint violation:

```
cross_product_fro_max = ||rho^2||_F / 2401 = sqrt(Tr rho^4) / 2401
                      = 2.509344746642e-06        (rel. diff 1.08e-14)
F = sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2
  = 24255 * Tr(rho^4) / 2401^2 = 1.527291521997e-07.
```

All 24255 confusable ordered pair residuals are equal:
`T_min/T_max = 0.99999999999996` (relative spread `4.2e-14`). There is **no
dominant message/site pair**; the worst-entry diagnosis in
`outputs/diag_prior_leads.json` is degenerate because every pair has the same
Frobenius norm `2.5093447466e-6` (the named worst pair differs only at the
~1e-14 level). The sum residual ~1e-17 is pure roundoff.

### The prior "GNS leads" d=4/d=5/d=6 are the same artifact

`gns_norm_d{4,5,6}.npz` (the upper-W08 / Gu formula seed) is **also exactly**
`beta_i^u = rho/49` (max Frobenius deviation `<= 6e-17`, relative `<= 3e-14`).
W06's projected-gradient "polish" therefore never left the invariant uniform
subspace; its improvement `8.6044e-6 -> 2.5093e-6` for d=6 is solely a change
of `rho` that lowers `sqrt(Tr rho^4)`, not any non-trivial code structure.
The same holds for d=4 and d=5. Exact values from
`outputs/uniform_identity.json` (all verified with `common.verify_ensemble`):

| array | verify `residual_metric` | identity `||rho^2||_F/2401` | rel diff | max `||beta-rho/49||_F` | rho rank |
|---|---:|---:|---:|---:|---:|
| `gns_norm_d4` | 2.290778307956e-05 | 2.290778307956e-05 | 8.9e-16 | 7.17e-18 | 16 |
| `polished_d4` | 7.169204213415e-06 | 7.169204213412e-06 | 4.8e-13 | 7.04e-14 | 15 |
| `gns_norm_d5` | 1.673207001730e-05 | 1.673207001730e-05 | 1.4e-15 | 6.02e-18 | 23 |
| `polished_d5` | 4.033718014896e-06 | 4.033718014896e-06 | 3.2e-14 | 9.34e-16 | 23 |
| `gns_norm_d6` | 8.604416289975e-06 | 8.604416289975e-06 | 2.0e-16 | 4.43e-18 | 33 |
| `polished_d6` | 2.509344746642e-06 | 2.509344746642e-06 | 1.1e-14 | 7.87e-17 | 33 |

For `polished_d4`, `rho` is the rank-15 projector divided by 15 (up to 2e-12),
so `||rho^2||_F/2401 = 1/(15^{3/2}*2401) = 7.1692042134e-6` exactly.

---

## 2. Uniform-family floor

On the uniform branch `beta_i^u = rho/49`, the residual depends only on `rho`:
`mc(rho) = sqrt(Tr rho^4)/2401`. Over PSD trace-1 `rho` in `r x r` the unique
minimum is `rho = I_r/r`, giving

```
mc_min_uniform(r) = 1 / (r^{3/2} * 2401).
```

* r=36: `1.928208925293e-06` (observed lead 2.509344746642e-06). We optimized
  `rho` directly along the uniform branch (`scripts/uniform_polish.py`,
  `outputs/uniform_polish.json`): starting from the d=6 lead, mc decreases
  monotonically to `1.928208925293481e-06` at `rho ≈ I/36`; the exact `I/36`
  ensemble gives `1.928208925293473e-06`. Both were re-verified with
  `common.verify_ensemble` (sum residual `3.8e-17` / `2.1e-17`, min eig rho
  `0.02777777`, min eig beta `5.6689e-4`; `feasible_numeric_1e-12 = False`).
* r=16 (d=4): floor `6.507705122865e-06`, reached by uniform-branch pinning
  (`rho` -> I/16).
* r=25 (d=5): floor `3.331945022907e-06`, reached by uniform-branch pinning.

This matches independent observations: w03's `lbfgs_polished_d6_lbfgs` final
value `2.19703476998e-06` is exactly our uniform-branch iterate at step ~10
before the later escape to the full-rank floor; w02's saved d=4 Gc R-LBFGS
best (`6.50770528804529e-06`, rho eigenvalues `0.0625`) is the r=16 uniform
floor too.

**Hard floor diagnosis:** within the uniform ansatz the residual can never go
below `1.9282089e-06` for r=36 (6 orders of magnitude above `1e-12`). The
lead's `2.5093e-6` is not a near-code; it is a trivial uniform state whose
residual is algebraically tied to `rho`.

Saved arrays:
* `arrays/uniform_refined_d6.npz` — uniform branch optimized rho, sha256
  `2aa4fad0584bde69f196a8f570e1a15a1324ae21bd04fadf27a20e602d5db64d`.
* `arrays/uniform_Ifull_d6.npz` — exact `rho=I_36/36`,
  `beta=I_36/(49*36)`, sha256
  `df243d2799167696714c5bd5bf6f3b1d9ac5ef9b407c7bb1fe6ee9e9097c7c8e`.

---

## 3. Fixed-rho second variation: analytic positive-definite bound

Let `X = rho/49`, and let `delta` be any Hermitian tangent with
`sum_u delta_i^u = 0` for every message `i` (fixed-rho equal-sum tangent).
With `L_i^u = X delta_i^u + delta_i^u X`, the `t^2` Taylor coefficient of
`F(X + t delta)` is

```
Q(delta) = 90 * sum_{i,u} Tr((delta_i^u)^2 X^2)
           + (1/2) * sum_{i!=j} sum_{u,v} M_uv Tr(L_i^u L_j^v),
```

and the Hessian (second derivative) is `2 Q`. Using:

1. `M` eigenvalues `mu in [-2.4058132074, 9]`
   (`M = A1 ⊗ A1`, `A1` eigenvalues `1+2cos(2πk/7)`;
   `mu_min = 3*(1+2cos(6π/7)) = -2.405813207414515`, `mu_max = 9`);
2. in the `X`-eigenbasis `X=diag(lambda_a)`,
   `Tr(L_D^2) = sum_ab (lambda_a+lambda_b)^2 |D_ab|^2 <= 4 Tr(D^2 X^2)`;
3. for each Fourier site mode `k`,
   `bracket_k = ||sum_i L_i||_F^2 - sum_i ||L_i||_F^2 in [-A_k, 10 A_k]`,
   `A_k = sum_i Tr(L_i^2)`,

we get the rigorous bound

```
Q(delta) >= C * sum_{i,u} Tr((delta_i^u)^2 X^2),
C = 90 - 2*max(9, 10*|mu_min|) = 90 - 48.1162641483 = 41.8837358517 > 0.
```

`outputs/hessian_bound.json` verifies this numerically:

* explicit saturating direction `delta_i^u = f_k(u) (1/sqrt(11)) X` with `f_k`
  the `mu_min` Fourier mode: `Q / sum Tr(delta^2 X^2) = 41.8837358517`
  exactly equal to `C`; finite-difference second derivative equals `2Q` to
  relative error `2.8e-8`; first derivative `0.0`;
* random Fourier-mode Monte Carlo (12 trials): all ratios `~89.93..90.07`,
  all above `C`;
* `outputs/hessian_probe.json` (24 random Hermitian/diagonal/site-only
  directions, equal-sum fixed-rho): all `Q > 0` (`min Q = 3.723e-5`); FD
  second derivative = `2Q` (confirmed by explicit central difference).

Thus the uniform point is a **strict local minimum in every non-uniform
fixed-rho direction**. Any small perturbation increases `F`; no Newton,
Gauss-Newton/predictor-corrector, or nullspace-restricted iteration can
descend off the uniform branch at fixed `rho`.

---

## 4. KKT / Gauss-Newton and perturbation experiments

Valid results in `outputs/kkt_perturb.json`:

* **First-order stationarity:** at the d=6 lead, the fixed-rho tangent
  projection of `grad F` has Frobenius norm `8.77e-20` (machine zero), and
  `||J^T r|| = (1/2)||grad_tangent|| = 4.39e-20`, so the Gauss-Newton normal
  equations `J*J delta = -J*r` have zero right-hand side on that tangent:
  the least-squares/KKT step is zero. The gradient varies across `(i,u)` by
  at most `4.87e-21`. The only first-order descent in the full equal-sum
  problem is the uniform shift `delta_rho/49` (norm `7.158e-6`), which
  changes `rho` only.
* **Uniform-branch rho line search:** `rho(s)=(1-s)rho0+s I/36`; mc endpoints
  `2.5093447466e-6 -> 1.9282089253e-6`, derivative `dg/ds(0) = -2.419e-5 < 0`
  (here `g=Tr rho^4`). A scalar Newton step gives `s=1.795` (overshoots the
  convex interval), confirming the descent direction is solely
  `rho -> I/36`.
* **Feasible fixed-rho perturbations** in the normalized chart
  `beta_i^u = Wh A_i^u Wh^*`, `Wh = rho^{1/2}` on supp(rho) (k=33),
  `A_i^u = (I + t Z_i^u)/49`, `sum_u Z_i^u = 0`, PSD verified:
  residual mc **strictly increases** with t:
  `t=0.02: 2.513798e-6`, `t=0.1: 2.536012e-6`, `t=0.3: 2.623191e-6`,
  `t=0.6: 2.839522e-6`; `F` rises `1.52754e-7 -> 1.76129e-7`; beta sum
  residual stays `~1e-16`; `min eig beta >= -7.2e-19`. This is the finite
  perturbation counterpart of the positive Hessian.

**Important honest caveat — invalid steps in `kkt_perturb.json`:** the
`fixed_rho_A_pgd` history in that file has steps 11–13 that are **spurious**.
After a giant accepted step, the 8-iteration Dykstra projection failed to
converge: `A_sum_err` reached `0.227..1.0`, and `beta_sum_residual`
`0.0048..0.018`. Those steps produced fake mc values `1.17e-6 / 1.44e-6`
off the feasible set. They are explicitly marked
`WARNING_SPURIOUS_INFEASIBLE_STEPS` in `outputs/kkt_perturb.json` and must
not be cited as lower residuals. All steps 1–10 were feasible (sum error
`~1e-15`) and showed monotone relaxation from `2.536e-6` back toward
`2.5093e-6`. A projection-free exact-sum tangent-step rerun
(`scripts/kkt_reopt_clean.py`) was prepared but **not executed** before the
round-1 wrap-up; its output is not claimed.

**PSD-factor parameterization (a):** `scripts/factor_run.py` was written
(tests `Y (11,49,36,s)`, `beta=Y Y^*`, s=33 uniform flow and s=36 noisy
perturbed flow with equal-sum penalty), but it was **not run** before
wrap-up; no factor result is claimed here. The analytic prediction from the
second variation is that non-uniform factor components damp out and the
factor flow can only descend along the uniform branch to the rank-33 floor
`~2.1949e-6` (s=33) or the rank-36 floor `1.9282e-6` (s=36).

---

## 5. Genuinely non-uniform prior seeds: Gc r16/r25/r36

Unlike the uniform Gu/`gns_norm`/`polished_d{4,5,6}` artifacts, the corrected
Gc seeds are **genuinely non-uniform**: full-rank `rho`
(`min eig 0.0188, 0.0120, 0.00831`), `min/median/max` relative distance from
`rho/49` `0.874/0.926/1.013` (r16), `1.052/1.084/1.096` (r25),
`0.930/1.032/1.378` (r36), with median pairwise beta spread `~0.95..1.04`.
Audited from read-only `agents/qd-p2-w01/outputs/canonical/gns_gc_d{4,5,6}_r{16,25,36}.npz`
(`outputs/gc_uniformity_audit.json`):

| Gc seed | verify `residual_metric` | sum residual | rho min eig |
|---|---:|---:|---:|
| r16 | 3.263580081073688e-05 | 5.55e-17 | 0.0188 |
| r25 | 1.6761291522817453e-05 | 4.16e-17 | 0.0120 |
| r36 | 1.1743091597754527e-05 | 5.13e-10 | 0.00831 |

w02's projected init states (`agents/qd-p2-w02/outputs/init_states.json`)
give `mc = 3.263580081e-5, 1.675363006e-5, 1.173803298e-5` for r16/r25/r36.
**w02's R-LBFGS Gc-line residuals** at wrap-up (`agents/qd-p2-w02/outputs/runs/rlbfgs_d{4,5,6}.json`):
* r16 best saved `mc = 6.50770528804529e-6` — however our audit of
  `rlbfgs_d4_best_arrays.npz` shows it is uniform to `6.5e-8` relative with
  `rho ≈ I_16/16`, i.e. it collapsed to the r=16 uniform floor. It is not a
  non-trivial lead.
* r25 current history `mc = 4.064352422178169e-6`, r36 current history
  `mc = 2.2852269113025183e-6` (JSON history only; no `best_saved` npz had
  been written at read time, runs had no stop/verify block). These are the
  strongest Gc-line numbers but are provisional, still `~4e-6/2.3e-6 >> 1e-12`,
  and likely also relaxing toward uniform floors (`3.332e-6`, `1.928e-6`).
  No `<1e-12` code/certificate exists.

---

## 6. Honest scope / falsifier

* No `rho, betas` with all residuals `< 1e-12` was found; none of the arrays
  here is a witness. `common.verify_ensemble` gives
  `feasible_numeric_1e-12 = False` for every saved array.
* No `povm_code` manifest, no exact `Q(zeta_7)` lift, no claim about
  `alpha*(C7⊠2) in {10,11}`.
* Best numerical residual produced by this agent is the trivial uniform
  floor `1.928208925293e-6`; the assigned lead's residual is
  `2.509344746642e-6`, reproduced exactly.
* Falsifier: any explicit PSD equal-sum ensemble passing
  `PRIOR/common/c7sq.py::verify_ensemble` with `residual_metric < 1e-12`, or
  any feasible perturbation of the uniform point with negative second
  variation, would falsify the floor/local-minimum analysis.
* Round-1 isolation respected: only PRIOR (read-only), own Pod-2 teammates'
  shared files cited by the lead, and the common verifier were read. No
  writes outside this agent directory. No subagents, no installs, no git.
  CPU only (`CUDA_VISIBLE_DEVICES=""`, pinned Python `-B -W error`).

---

## 7. Files and reproduction

Scripts (`scripts/`):
* `qdl.py`, `optlib.py` — shared definitions/optimized gradient/projections.
* `diag_leads.py` — reproduce + diagnose prior polished d4/d5/d6 (`outputs/diag_prior_leads.json`).
* `uniform_identity.py` — exact uniform-identity audit (`outputs/uniform_identity.json`).
* `hessian_probe.py` — random equal-sum second-variation probe (`outputs/hessian_probe.json`).
* `hessian_bound.py` — analytic Fourier bound + saturating direction + FD (`outputs/hessian_bound.json`).
* `uniform_polish.py` — uniform-branch rho optimization to floor; saves arrays (`outputs/uniform_polish.json`).
* `kkt_perturb.py` — KKT stationarity, rho line search, fixed-rho perturbations; **contains invalid A-PGD steps (see warning in JSON)** (`outputs/kkt_perturb.json`).
* `factor_run.py` — factor parameterization script, **not executed**.
* `kkt_reopt_clean.py` — clean exact-sum fixed-rho A rerun script, **not executed**.

Outputs (`outputs/`): `diag_prior_leads.json`, `uniform_identity.json`,
`hessian_probe.json`, `hessian_bound.json`, `uniform_polish.json`,
`kkt_perturb.json` (annotated with warning), `gc_uniformity_audit.json`.
Arrays (`arrays/`): `uniform_refined_d6.npz`, `uniform_Ifull_d6.npz` (+ manifests).
Logs (`logs/`): `diag_leads.log`, `uniform_identity.log`, `hessian_probe.log`,
`hessian_bound.log`, `uniform_polish.log`, `kkt_perturb.log`.

Reproduction (from this directory):
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/diag_leads.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/uniform_identity.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hessian_bound.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/uniform_polish.py
```
(`hessian_probe.py` and `kkt_perturb.py` also ran exit 0; `kkt_perturb.py`
takes ~748 s and its A-PGD portion must be read with the warning above.)

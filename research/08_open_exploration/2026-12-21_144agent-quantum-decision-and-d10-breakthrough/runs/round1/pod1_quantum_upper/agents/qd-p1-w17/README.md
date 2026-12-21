# qd-p1-w17 — independent cross-solver & dual-feasibility seat (Pod 1, task-35)

**Status: numerical diagnostic only — NO certificate, NO new upper bound.**
`alpha*(C7⊠²) ∈ {10,11}` remains open. Nothing here is a rational/interval
certificate, and SCS is used as a **diagnostic only**, never as the sole claim.

Tree `tree-a7e8c2de89848c9d`; shared task `task-35`; campaign
`2026-12-21_144agent-quantum-decision-and-d10-breakthrough`.

## Bottom line

Independent SCS cross-check of the lead's cleaned reduced m=11 degree-4
clique-localizer K-lift (4,378 free vars, 44 inequalities, 22 realified PSD
blocks; rows 19,593×4,378) gives:

| run | iters | p (primal) | min-form dobj | dual bound on p | eq/ineq residual | min PSD eig |
|---|---:|---:|---:|---:|---|---:|
| w17 independent SCS max-p (180 s, eps 1e-5) | 6,324 | **0.0204059458** | −0.0204039190 | **+0.0204039190** | 0 / 0 | **−5.26e-5** |
| w17 independent SCS fixed-cap p=1/49 (180 s, eps 1e-5) | 6,309 | **0.02040816326** | +4.07e-6 | n/a (feasibility) | 0 / 0 | **−5.02e-5** |
| lead SCS probe (re-verified on raw export) | 8,828 | 0.0204054472 | — | — | 0 / 0 | −5.31e-5 |

The dual objective approaches **−1/49 = −0.0204081633** (min-form, for
`min −p`), i.e. an upper bound **+1/49 on p**, **not 0**. The relaxation admits
primal points with **p > 0** (even at the cap `p = 1/49`, up to a PSD residual of
≈5e-5). Therefore the as-built w06 K-lift is **not** numerically infeasible at
m=11, and **no Farkas / m=11 exclusion certificate exists for it**. A genuine
m=11 protocol would need p ∈ (0,1/49]; this lift does not exclude any such p.

Honest caveats: the SCS primal points are not exact (min PSD eigenvalue
≈ −5e-5, residual ≈1e-4), so this is strong numerical evidence, not a
certificate. The SCS dual `y` is not an exact dual certificate either: its PSD
min eigenvalue is slightly negative at machine precision (−1.4e-17), its
full-model stationarity residual after restoring the 53 eliminated equality
multipliers is 4.6e-5 (nonzero), and its `bᵀy = +0.0204039 > 0` would not
exclude p>0 even if exact.

## What was done

### 1. Independent reduction verification (`scripts/verify_reduced_model.py`)
Read the raw prior w06 export (`lq-p4u-w06/outputs/sdp_export/m11`,
read-only) and the lead's cleaned model (`qd-pod1/outputs/{Ared,bord,qred,reduction_map}.npz`).
Independent checks all exact (0.0 max diff):
- `T` (4957×4378): free-column block is identity, 552 zero columns are exactly 0;
- all 53 raw equality rows annihilate `T` (`Aeq_raw @ T = 0`, nnz 0);
- `Araw_lead @ T == Ared` for all 19,593 rows (diff nnz 0);
- `bord == braw` (reordered), `qred == Tᵀ qraw` (exact), qred = −e_p;
- b nonzero only at rows 54 (inequality `Np<=1`, rhs 1) and 3541 (M2_triv
  constant τ(1)=1). Output: `outputs/reduction_verification.json`.

### 2. Independent SCS diagnostic (`scripts/run_scs_crosscheck.py`)
My own conic assembly and residual/eigenvalue code (no shared code with the
lead/w07):
- **max-p**: `min −p` s.t. `A_ineq x + s = b_ineq` (s≥0), `A_psd x + s = b_psd`
  (s∈PSD). 180 s, 6,324 iters, `solved (inaccurate - reached time_limit)`.
  p = 0.0204059458, dobj = −0.0204039190, SCS pri/dual residual
  1.09e-4 / 7.53e-5, gap 2.0e-6. Own evaluation on the **raw** 4,957-var
  export (via `T`): eq max 2.6e-18, ineq violation 0, min PSD eig −5.2607e-5
  (worst block old:E_triv). Dual `y` cone min PSD eig −1.43e-17, nonneg min
  −1.3e-24, reduced stationarity 7.53e-5, `bᵀy` = +0.02040392.
- **fixed-cap** (`p = 1/49` equality added, c=0): 180 s, 6,309 iters,
  `solved (inaccurate - reached time_limit)`. p = 0.0204081632613
  (=1/49 − 4.0e-12), eq max 8.2e-18 (raw), ineq violation 0, min PSD eig
  −5.0163e-5. So the relaxation passes even at the maximal allowed p=1/49.
- Logs: `outputs/log_scs_maxp180.txt`, `outputs/log_scs_fixedcap180.txt`;
  receipts `outputs/scs17_{maxp180,fixedcap180}.json` + `_x/_y.npz`.

### 3. Independent raw-export verification (`scripts/verify_certificate.py`)
Maps saved reduced vectors back to full 4,957 variables (`x_full = T x_red`)
and re-evaluates the raw w06 constraint matrices with my own svec code. Also
restores the 53 eliminated equality multipliers by least-squares
(`Aeq_rawᵀ z_eq = −r`) and reports both raw and restored dual stationarity.
Output: `outputs/certificate_crosscheck.json` (`outputs/summary.json`).

### 4. CLARABEL primal feasibility with an elastic/phase-I objective (`scripts/phase1_elastic.py`)
Objective (distinct from w07's max-p): `min t` s.t. `p = 1/49`,
`b_ineq − A_ineq x + t ≥ 0`, `b_psd − A_psd x + t·I ⪰ 0`, `t ≥ 0`
(vars = 4,379; rows = 1 zero + 45 nonneg + 19,496 PSD).
**Honest result:** CLARABEL returned `NumericalError` after **1 iteration**
(wall 83.1 s; `obj_val_primal=0`, `obj_val_dual=−1.3436`, `r_prim=0.965`,
`r_dual=363.7`); the returned `x=0` has `p=0` (equality residual 0.020408) and
is not feasible. No CLARABEL primal/dual certificate or margin was obtained.
This matches the prior w06 experience that CLARABEL stalls on the full-size
model under the current host load. Receipt: `outputs/phase1_smoke.json`.

### 5. Direct dual Farkas margin SDP (`scripts/farkas_dual.py`)
Implements (CLARABEL direct API) the exact conic Farkas alternative for a
primal system `A x + s = b, s∈K`:
`max t s.t. z∈K*, Aᵀz=0, bᵀz + t ≤ 0`, trace normalization
`Σdiag(z_psd)+Σz_nonneg+Σ(u+v)=1`, `z_zero=u−v, u,v≥0`.
Validated on three tiny self-tests (`outputs/farkas_toy_*.json`):
- infeasible equality+nonneg toy → t* = **0.500000** (certificate detected);
- infeasible equality+PSD(2×2) toy → t* = **0.500000** (certificate detected);
- feasible toy → t* = −4.6e-11 ≈ 0 (no certificate).
The full-size Farkas SDP was **not** run to completion (the as-built model is
numerically primal feasible with p>0, so its Farkas margin is expected 0;
full-size CLARABEL dual stalls like the primal). No Farkas certificate claimed.

## Exact gap (what is needed beyond this work)

The lead's cleaned model eliminated the 552 structural zero columns and 27 old
equality pivots from the as-built w06 K-lift, but kept only the as-built rank-27
equality system. Independent pod-1 work (w14) shows additional valid exact
moment identities are missing: extra sum-rule rows (SX 1, SE 56, ST 60, ST2 56)
which raise the augmented equality rank to **746** (nullspace 4,211 vs 4,378).
The as-built lift is therefore weaker than the exact moment identities allow.
To exclude m=11 one needs a genuinely stronger relaxation — e.g. the full `M4`
moment matrix and/or the extra zero-product/sum-rule identities — and a
CLARABEL-converged, rational/interval-checked dual with `bᵀz ≤ 0` (p* = 0),
or an exact primal Farkas certificate for `p>0` infeasibility. Nothing in this
seat reaches that threshold.

## Files / reproduce

Env for every command: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

```
scripts/w17lib.py               loader / svec / cone / receipt helpers
scripts/verify_reduced_model.py  exact structural verification of lead reduced model
scripts/run_scs_crosscheck.py   independent SCS max-p / fixed-cap diagnostic
scripts/verify_certificate.py   raw-export verification of saved x / y vectors
scripts/phase1_elastic.py       CLARABEL elastic phase-I (p=1/49)
scripts/farkas_dual.py          CLARABEL direct dual Farkas margin SDP + toy self-tests
outputs/summary.json            consolidated machine-readable summary
outputs/reduction_verification.json
outputs/certificate_crosscheck.json
outputs/scs17_{maxp180,fixedcap180}.json + _x/_y.npz
outputs/phase1_smoke.json (+ _u.npz)
outputs/farkas_toy_*.json (+ _z.npz)
outputs/log_scs_maxp180.txt, outputs/log_scs_fixedcap180.txt
```

Reproduce (from this directory):
```
python -B scripts/verify_reduced_model.py
python -B scripts/run_scs_crosscheck.py --task maxp --eps 1e-5 --time-limit 180 --max-iters 50000 --tag maxp180
python -B scripts/run_scs_crosscheck.py --task fixedcap --eps 1e-5 --time-limit 180 --max-iters 50000 --tag fixedcap180
python -B scripts/verify_certificate.py
python -B scripts/phase1_elastic.py --time-limit 30 --max-iter 3 --tag smoke
python -B scripts/farkas_dual.py --case toy_infeasible_eq_nonneg --time-limit 20 --max-iter 100 --tol 1e-9
```

Hygiene: wrote only under this agent directory; read-only sources were prior
w06 export, w14 rank receipt, lead outputs; no git, no installs, no compiled
binaries, no `__pycache__`/`.pyc`.

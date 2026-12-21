# qd-p1-w01 — Round-2 independent audit of the V_Q Gram localizer model

- Agent: `qd-p1-w01` (Pod 1, `pod1_quantum_upper`); lead `qd-pod1`
- Task: `task-41`; tree `tree-a7e8c2de89848c9d`
- Status: **complete — PASS on validity/correctness of K_V and the exported
  V_Q model; two documentation inaccuracies in VQ_MODEL_INTERFACE.md flagged
  and acknowledged by lead (no model re-export needed).**
- No new `alpha*(C7⊠²)` bound or certificate claimed (SCS diagnostics only).

## Verdict

The added `V_Q` Gram localizer

```
K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] >= 0,
V_Q = Σ_i B_i(Q0), B_i(Q0)=Σ_{u∈Q0} A_i^u
```

is the Gram matrix of `{H w} ∪ {V_Q w}` under `⟨U,V⟩=tau(U†V)` and is
therefore PSD for every protocol.  It is not implied by the ten `K_i`
blocks: `Σ_i K_i` has top-left `m L_{H^2}` while `K_V` has `L_{H^2}`
(Schur complement m-times stronger; explicit scalar counterexample has
`K_i,ΣK_i >=0` and `K_V` min eig `−0.5530`).  `L_{V_Q^2}` and
`L_{(H−V_Q)^2}` are exact compressions of `K_V` (compression error 0).

## Audit results (all independently recomputed)

- **Hashes/bytes:** 21/21 files match `model/VQ_MODEL_SHA256.json`.
- **Structure:** 32 PSD blocks / 33,048 svec rows = 19,496 prior + **13,552**
  VQ; dims and row counts match meta/manifest; col↔row svec permutation
  verified blockwise; VQ rows are `A = −R_k` (`−svec(K_V)`), sign matches the
  stated conic convention and prior export; first 19,496 rows and Aineq/q/b
  equal the prior w06 export; `b_psd` nonzero [3444]=1, `b_ineq` [1]=1,
  `q=-e_0`.
- **Equalities/T/reduced model:** `E793` rank 749 (mod p), `Aeq749` =
  `E793[keep]`, `T*8` integer with `E793@(8T)=0` exact, `T[free_cols]=I`,
  and `Apsd_red=Apsd@T`, colmajor, Aineq, qred identities exact.
- **Spectrum at Round-1 SCS bridge point (`p=0.02040544716`):** direct
  float64 1080×1080 K_V min eig **−0.04262229747729385** (matches prior
  direct probe −0.042622297477293514 to 3.4e−16; 14 negative eigs);
  K_0 min eig −1.15e−17.  Float32-exported reduced-block union min eig
  **−0.042622297525739636**; expanded 1080-eigenvalue multiset from the 10
  blocks matches direct full spectrum to **8.63e−9** max abs.  A second
  random equality-subspace point matches to 7.19e−7.  Compressions at SCS:
  `L_{V_Q^2}` min +0.002589 (error 0), `L_{(H−V_Q)^2}` min −0.075086
  (error 0).
- **Flagged doc corrections (lead is patching interface):**
  1. `L_{V_Q^2}` is not `m ×` the prior `K_0` AA block in the H0 basis;
     only `HH = L_{H^2}` matches K blocks exactly (at SCS x:
     `max|AA_VQ−m·AA_K0|=2.114`, `max|HA_VQ−m·HA_K0|=0.230`).
  2. Direct float64 full-space min eig is −0.04262229747729385, whereas
     −0.042622297525739636 is the float32 reduced-block value (4.84e−11
     float32 roundoff); state separately.

## Files

- `VQ_VALIDITY_REVIEW.md` — full mathematical derivation and audit report.
- `outputs/hash_and_interface_audit.json` — hash/structure/equality audit.
- `outputs/mathematical_and_spectrum_audit.json` — algebra, block relations,
  spectra, compressions.
- `outputs/run_vq_audit.log` — captured run output.
- `scripts/vq_audit_core.py` — clean-room core (no prior code imported).
- `scripts/run_vq_audit.py` — runnable audit driver (~23 s, deterministic).
- `submission.json` — machine-readable status/claims/evidence/gaps.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_vq_audit.py
```

## Honest scope / gaps

- Certifies validity of K_V and correctness of the exported model, NOT
  infeasibility of the strengthened m=11 SDP and NOT any alpha* bound; SCS is
  diagnostic only, no CLARABEL/rational Farkas certificate was produced here.
- The SCS bridge point is not a feasible protocol point.
- The `VQ_exact_rational_*` variant mentioned in the interface does not yet
  exist; audit covers the float64/float32 model only.
- No __pycache__/.pyc/binaries; no git; wrote only under this agent dir.

# qd-pod4 — Round-2 lead: independent V_Q-strengthened degree-4 model audit

**Task:** `task-44` / R2-4 (redirect Pod 4 to independent V_Q certificate/model audit); tree `tree-a7e8c2de89848c9d`.
**Write dir:** `runs/round2/pod4_vq_certification/` only. Round-1 frontier sweep closed (no live candidates); not re-run.

## Lead contribution (files in this dir)
- `lead_vq_inventory.py` / `lead_vq_inventory.json` — pre-fix hashes + inventory of Pod1 round-1 VQ artifacts (10 blocks, 13,552 rows, n=4,957).
- `lead_model_linalg_audit.py` / `lead_model_linalg_audit.json` — independent structural/hash/linalg audit of the **corrected** Pod1 VQ export.
- `lead_sign_check.py` / `lead_sign_check.json` — independent sign check of VQ rows and eigen-evaluation at the Round-1 SCS candidate.

## Lead audit results on corrected export (Pod1 re-export 2026-12-21T16:23:35Z, manifest sha256 `ab7f1a54…7b8a`)
- 18/18 manifest hashes match; 32 PSD blocks; 19,496 old + 13,552 VQ = 33,048 rows; nnz 3,463,538 = 268,671 + 3,194,867.
- VQ rows 19496:33048 of `VQ_full_Apsd_rowmajor.npz` equal **−Rstack exactly** (`export_equals_minus_R=true`; max|tail+R|=1400.82 pre-fix, max|tail−R|=0.0 post-fix).
- `A_col == A_row[perm]` exact (full and reduced); `perm` bijection 33,048; `Aeq749` rank 749, `Aeq793` rank 749, `Aineq44` rank 21; `Aeq793 @ T = 0` exactly; reduced matrices = full @ T; `T` 4,957×4,208 nnz 18,745; `qred = T^T q`; `b_psd` only row 3444=1; `b_ineq` only row 1=1; `q=-e0`.
- Post-fix interface sha256 `6b2f83ff…`; `VQ_blocks_rowmajor.npz` remains raw +R coefficient blocks (R x = svec(K_V(x))) unchanged; assembly must negate them (`A_vq=-R`).

## Critical finding coordinated (with w12, w08, qd-pod2, lead)
- **Initial export (16:11:21Z) sign error:** all 10 VQ PSD blocks stored **+R** instead of −R, so conic slack `s=b−Ax=−svec(K_V(x))` enforced `K_V(x)⪯0` (invalid NSD constraint) rather than the valid `K_V(x)⪰0`.
- At Round-1 SCS candidate: K_V min/max eig = −0.0426222975 / +2.6737433901 (trace +15.4766); exported +R slack min eig −2.673743.
- Same sign error in Round-1 `scs_vq_probe.py` → its `p=1.697e-4` (and "120× drop") is **withdrawn**; not evidence for the valid strengthening.
- Pod1 acknowledged and re-exported with `A_vq=−Rstack` at 16:23:35Z; interface updated with erratum.
- The intended `K_V=[[L_H2,L_HVQ],[L_VQH,L_VQ2]]` is valid (Gram of {H w, V_Q w}); `L_{R_Q}` invalid; see w12/w13/w20.

## Corrected-sign diagnostics (NOT certificates; for synthesis only)
- w06 single-block CLARABEL: AlmostSolved, 6 iters/27.86s, p=0.0204077, dual −0.0204083 near 1/49.
- w12 SCS: 401 iters/215.8s, p=0.0204101, dual 0.0204145.
- w07 SCS: 196 iters/151.9s, p=0.0204030, bTy=0.0206657.
- w16 CVXPY-SCS: optimal_inaccurate, p=0.020408118.
- qd-pod2 independent SCS: 405 iters/240s, p=0.020408282.
- No corrected-sign primal/dual certificate; no exclusion signal; `10 ≤ alpha*(C7⊠²) ≤ 11` open; corridor unchanged.

## Honest limits
- Full corrected-sign CLARABEL did not complete an iteration (w06 278s, w08 timeout); exact rational export `VQ_exact_rational_*` still absent; real blocks are float32/float64 algebraic images (√2, √10; 2,695,369 float32 underflow entries <1e-12).
- `L_{V_Q²}` blockwise "m× old AA" statement in interface §2 false (w02); exported AA blocks match true operator sum.
- No rational/interval/Lean certificate; no m=11 exclusion claim.

## Post-wrap addendum from qd-pod1 (not independently audited here)
- Interface updated to sha256 `49f5f472…` (doc corrections + §8 M3 addendum); VQ model hashes unchanged (manifest `ab7f1a54…`).
- New valid stronger localizer `M3 = Gram{H w, B0(Q0) w, V_Q w}`: 10 blocks dims `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows, `VQM3_full_A_M3_rowmajor.npz` sha `fef0d53f6f6e33d40834bdd2fae7b0c8acb12d426e4d97dbe0886151708d70f6`, manifest `cb0112c1…`; at corrected VQ SCS point M3 violated up to `-2.48e-4` (8/10 blocks) while K0/KV PSD → stronger valid constraint for Round 3; no M3 SDP solve run.
- Pod1 corrected-sign SCS on VQ model: p `0.02040740`, dual `+0.02040739` → VQ alone numerically feasible near 1/49, no exclusion.


## Preprint assessment (follow-up lead only)
- Bounded assessment of `/Users/casey.allard/Downloads/paper.pdf` ("Arithmetic tensor geometry", OpenAI Dec 9 2026, 104 pp): NOT directly applicable to Theta(C7)/C7^2/degree-4/localizer upper bounds; it is a lower-bound wire-length/tensor-restriction theory with no graph/independence/SDP content. Details: `preprint_assessment/ARITHMETIC_TENSOR_GEOMETRY_ASSESSMENT.md` + `keyword_scan.json` + `paper_text.txt`. Preserve as remote follow-up lead on asymptotic spectrum of tensors only.

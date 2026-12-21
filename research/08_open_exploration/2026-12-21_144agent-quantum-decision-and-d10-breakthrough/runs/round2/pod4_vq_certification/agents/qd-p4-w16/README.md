# qd-p4-w16 — Independent V_Q-strengthened model reimplementation & cross-check (Round 2)

**Task-44 / R2-4.** Write scope: only
`runs/round2/pod4_vq_certification/agents/qd-p4-w16/`.

**Verdict: corrected model cross-checked in an independent CVXPY + HiGHS path;
NO certificate and NO valid bound. The earlier published-sign SCS suppression
(p≈1.70e-4) is an artifact of the sign erratum and must not be used as evidence
that the valid V_Q-strengthened model excludes m=11. On the corrected model our
independent CVXPY-SCS path reaches p≈1/49 (inaccurate, PSD violation
−1.32e-4), and the diagonal LP reaches p=1/49=0.020408163265306 at the cap with
zero violations. α*(C7⊠²) ∈ {10,11} remains open.**

## 1. Sign erratum confirmed and corrected use

`VQ_MODEL_INTERFACE.md` §5–6 initial export (11:11 UTC) had rows
19496:33048 of the PSD block equal to **+R** instead of **−R**
(`R x = svec(K_V(x))`). Conic convention is `A x + s = b, s∈PSD` with
`b_VQ=0`, so:

- published rows `A_VQ=+R` ⇒ slack `s = −R x = −K_V(x)` ⇒ enforced
  **K_V ⪯ 0** (INVALID; valid constraint is K_V ⪰ 0);
- corrected rows `A_VQ=−R` ⇒ slack `s = +R x = +K_V(x)` ⇒ enforces
  **K_V ⪰ 0** (valid).

Pod1 re-exported the corrected model at 11:23 UTC (`VQ_MODEL_SHA256.json`
records `sign_convention` and the erratum). Exact hashes changed:
`VQ_full_Apsd_rowmajor.npz` `d31132f7…` → `51caee1a…`;
`VQ_full_Apsd_colmajor.npz` `e856cdd3…` → `cd68fa43…`. Raw
`VQ_blocks_rowmajor.npz` is unchanged (`b05bd57f…`, stores +R); the sign is
applied when assembling `A`.

Direct evidence (`sign_erratum_check.py`, 10 reduced blocks):
- at `scs_aug_x.npz` (pre-VQ candidate, x0=0.0204077973): min eig K_V =
  **−0.0239895919** (A1_triv), max eig +2.6700 → K_V is not PSD;
- at `scs_vq_x.npz` (VQ probe candidate, x0=0.0001697388): min eig K_V =
  **−2.1264925e-6**, max eig +5.7728e-6.

Our independent reconstruction from Round-1 primitives *with negative VQ
blocks* equals Pod1's corrected `VQ_full_Apsd_rowmajor.npz` exactly
(nnz difference 0), and the independent column-major upper-triangle
permutation equals Pod1's `VQ_full_Apsd_colmajor.npz` exactly
(`col_equals_rowperm=True`). The initial interface-table hashes were archived
in `outputs/superseded_published_sign/independent_audit_before_erratum.json`.

## 2. Comparison table (corrected sign unless marked)

| path | model / sign | framework / solver | status | p = x0 / objective | min PSD eig (block) | eq/inf & ineq viol | time / iters |
|---|---|---|---|---|---|---|---|
| Pod1 Round-1 probe | published +R (**invalid**) | direct SCS 3.4.0, 746-eq variant | solved (inaccurate, time limit) | **p=1.6973879646e-4**, pobj −1.6974e-4, dual bound +8.4910e-5 | −1.27675e-5 (old:M2_triv); VQ A1_triv −2.1265e-6 | 4.96e-8 / 1.62e-8 | 158.23 s, 3875 it |
| **ours** | **corrected −R** | **CVXPY 1.9.4 ≈ SCS 3.4.0**, explicit symmetric PSD blocks, 32 blocks/33,048 rows | **optimal_inaccurate** | **p=0.020408117755684265**, q·x=−0.020408117755684265 | **−1.3241727e-4** (old:E_triv) | 1.186e-7 / 1.397e-7 | 228.59 s solve, 301 it |
| **ours** | **corrected −R** | **scipy HiGHS LP** on diagonal PSD relaxation (749 eq, 1263 ub) | **optimal** | **p=0.02040816326530612 = 1/49** (fun −1/49) | n/a (diagonal only) | 0 / 0 / 0 | 0.593 s |
| ours | corrected −R | direct Clarabel 0.11.1 (Rust), independent colmajor rebuild | not completed correctly | — | — | — | — |
| ours (superseded) | published +R (**invalid**) | CVXPY ≈ SCS, 150 s limit | optimal_inaccurate | p=5.7372186856e-4 | −1.537085e-4 (old:M2_triv) | 6.24e-7 / 2.14e-7 | 225 s, 401 it |
| ours (superseded) | +R rebuild (**pre sign-patch**) | direct Clarabel | NumericalError after 1 iter (60 s) | obj=0, dual=−1.9071 | x=0 only | — | 66.18 s |

Notes:
- The corrected-sign CVXPY objective reaches the cap `p=1/49` to 4.55e-8
  below (`49p=0.99999777`) but with PSD violation −1.324e-4, so it is **not**
  a feasible point and not a certificate. It nevertheless shows that the
  corrected valid V_Q model does **not** reproduce the 120× suppression seen
  with the invalid published sign. A direct Clarabel corrected-sign solve was
  not obtained before the finalize order; the only direct Clarabel run was on
  the pre-patch +R rebuild and terminated `NumericalError` after 1 iteration.
- HiGHS LP on the diagonal relaxation (all diagonal entries of all 32 PSD
  blocks ≥0, 1219 diagonal rows) attains the exact cap 1/49 with zero
  residuals; an LP-level / diagonal-only exclusion is therefore impossible.
- The superseded published-sign rows are kept only as diagnostic evidence of
  the erratum; **do not cite any of their values as a valid bound or as
  evidence of infeasibility**.

## 3. Independently verified assembly facts (`outputs/independent_audit.json`)

- All 18 files in `VQ_MODEL_SHA256.json` match their recorded SHA-256.
- Shapes: Aeq749 749×4957 (nnz 12864), Aineq44 44×4957 (nnz 251),
  Apsd rowmajor/colmajor 33048×4957 (nnz 3463538), dims
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,
  84,40,24,12,48,24,48,24,96,48]` (22 old K + 10 VQ), 33,048 total svec rows.
- `bineq` nonzero only at index 1 (=1, 49p≤1); `bpsd` nonzero only at
  index 3444 (=1); `q=-e_0`.
- Independent rebuild from the Round-1 prior export + `vq_blocks.npz`
  (negating VQ rows) is byte-equivalent to Pod1's corrected rowmajor file
  (difference nnz 0); `Aineq44` equals the prior export slice exactly
  (max abs diff 0.0); `bineq`/`bpsd`/`q` match the prior slices.
- Column-major ordering equals the independently generated upper-triangle
  permutation (outer j, inner i≤j) and `Apsd_colmajor = Apsd_rowmajor[perm]`
  exactly.
- CVXPY PSD expression mapping validated against direct svec reconstruction:
  max abs difference 2.78e-17 (`scs_aug_x`) and 1.32e-23 (`scs_vq_x`) over
  all 32 blocks (`outputs/cvxpy_mapping_check.json`).
- At the saved Round-1 VQ candidate `scs_vq_x.npz`: x0=1.6973879646e-4,
  Aeq749∞=4.9648e-8, Aineq44 viol=1.6244e-8, min PSD eig=−1.27675e-5
  (old:M2_triv); VQ block A1_triv min eig −2.1265e-6 under corrected slack.

## 4. Scripts

- `scripts/independent_audit.py` — hashes, shapes, svec permutation,
  independent rebuild, candidate residuals/min eig.
- `scripts/cvxpy_reimpl.py` — CVXPY explicit symmetric-matrix PSD blocks
  (column-major rows reordered via the verified permutation) + SCS/CLARABEL;
  used for `outputs/cvxpy_scs_corrected.json`.
- `scripts/lp_highs.py` — scipy HiGHS diagonal-relaxation LP.
- `scripts/sign_erratum_check.py` — K_V eigen evidence at saved candidates.
- `scripts/direct_clarabel.py` — direct Clarabel column-major path (rebuild
  sign fixed; corrected-solve not completed; only the pre-patch NumericalError
  run is archived).
- `scripts/direct_scs.py` — prepared direct-SCS corrected-sign cross-check;
  **not executed** before the finalize order.

## 5. Limitations

- No exact/rational Farkas dual and no accepted certificate; α*(C7⊠²) remains
  open.
- Corrected CVXPY-SCS output is `optimal_inaccurate` with min PSD eig
  −1.324e-4; not a feasible point. Corrected direct-CLARABEL solve was not
  completed. Thus we do not claim the corrected model is feasible or
  infeasible; we only invalidate the published-sign suppression as evidence.
- The `−0.042622` full-space K_V value quoted in the interface was not
  reproduced at `scs_aug_x` (our reduced-block value there is −0.0239896);
  it was likely computed at a different (reduced 4378-var) candidate. Both
  values are negative and qualitatively confirm the sign erratum.
- HiGHS LP covers only the diagonal necessary conditions of the PSD cones.

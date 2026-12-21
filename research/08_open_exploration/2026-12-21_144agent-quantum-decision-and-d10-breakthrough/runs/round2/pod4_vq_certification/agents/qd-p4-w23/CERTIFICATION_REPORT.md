# ROUND-2 CERTIFICATION / HANDOFF REPORT — qd-p4-w23

**Agent:** `qd-pod4/qd-p4-w23` (Round-2 seat: consolidated certification/handoff).
**Task:** `task-44` / `R2-4` (redirect Pod 4 to independent V_Q certificate/model audit), tree `tree-a7e8c2de89848c9d`.
**Snapshot:** 2026-12-21 11:31:08 ET (report generated 11:43 ET). Round-2 artifacts were still being produced; 1,060 files existed under `runs/round2/` at snapshot (pod1 81, pod2 116, pod3 567, pod4 294, pod5 1, pod6 1).
**Machine-readable companion:** [`CERTIFICATION_REPORT.json`](CERTIFICATION_REPORT.json). Status snapshot: [`outputs/status_snapshot.json`](outputs/status_snapshot.json) / [`.txt`](outputs/status_snapshot.txt). Sign check: [`outputs/vq_sign_check.json`](outputs/vq_sign_check.json) / [`.txt`](outputs/vq_sign_check.txt).

---

## 0. Executive certification status

- **Accepted `alpha*(C7⊠²) ≤ 10` certificate: NONE** — no `rational_farkas` exclusion, no `npa_degree4`, no rigorous interval dual, no Lean module for the V_Q model.
- **Quantum bracket:** `10 ≤ alpha*(C7⊠²) ≤ 11` remains **open**.
- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
- **Valid V_Q localizer:** the intended `K_V ⪰ 0` is a genuine valid strengthening (Gram matrix of `{H w, V_Q w}`).
- **CRITICAL ERRATUM (fixed):** the *initial* Pod-1 Round-2 export stored the VQ rows as `+R` instead of `−R`, so the conic form `A x + s = b` enforced `s = −svec(K_V) ⪰ 0`, i.e. **`K_V ⪯ 0` (invalid overconstraint)**. Independent finds: qd-p4-w12 (audit_export_sign), qd-p4-w08, qd-pod4 lead, qd-pod2, qd-p4-w20. Pod1 acknowledged and **re-exported at 16:23:35 Z** with `A_vq = −R`; interface now carries an ERRATUM.
- **Round-1 SCS lead WITHDRAWN:** `p = 1.6973879645575465e-4` (158 s, 3875 iters) also stacked `+R` in `scs_vq_probe.py`; it solved the invalid `K_V ⪯ 0` model and is **NOT** evidence for the valid strengthened model.
- **Corrected-sign results:** at snapshot **no converged corrected-sign primal/dual solve exists**. Pod1 `scs_corrF1.log` (started after fix) shows only iteration 0 (`pri 2.62, dua 9.22e-1, gap 6.60e-2, obj −4.09e-2` at 41.5 s); no solution vector saved.
- **Do not use** any pre-fix artifact or any solve started before ~11:24 ET on the old export.

---

## 1. Model validity & interface certification

### 1.1 Validity of the intended `K_V ⪰ 0` (PASS)

With `B_i(Q0)=Σ_{u∈Q0} A_i^u`, `V_Q=Σ_i B_i(Q0)` (Q0 the 2×2 clique), and `L_{XY}[w,w']=τ(w† X Y w')`:

```
K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]] ⪰ 0
```

is the Gram matrix of `{H w}` vs `{V_Q w}` in `τ(·)`, hence valid for **every** genuine protocol.

- `qd-p2-w01` exact-rational protocol m=2,d=2: all protocol axioms hold; `K_V` PSD (min eig `−1.77e-16`); `R_Q=H−V_Q` is **not** PSD (min eig `−0.125`); `L_{R_Q}` min eig `−0.04565` → **INVALID / must not be imposed**. `L_{(H−V_Q)²}` is a compression of `K_V` and adds nothing; `L_{V_Q²}`, `L_{H²}` are blocks of `K_V`.
- `qd-p4-w12` operator_validity: same m=2 protocol `K_V` PSD; classical m=10,d=1 control `K_V` PSD (min eig `−1.16e-14`).
- `qd-p4-w20` / `qd-p4-w22`: independent semantic review — intended `K_V ⪰ 0` valid, no `R_Q ⪰ 0` hidden in the corrected export.
- `K_V` is **not** implied by the ten `K_i` blocks (summing `K_i` gives `m L_{H²}` in the top-left; Schur complement is `m×` weaker).

### 1.2 The sign erratum and its resolution (CONFIRMED & FIXED)

| State | VQ rows | Consequence | Hashes |
| :--- | :--- | :--- | :--- |
| Initial export 16:11:21Z | `+R` | `A x+s=b` ⇒ `s=−svec(K_V)⪰0` ⇒ invalid `K_V⪯0` | rowmajor `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` (superseded); colmajor `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503`; red4208 colmajor `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` |
| Corrected export 16:23:35Z | `−R` | `s=+svec(K_V)⪰0` valid | manifest `ab7f1a54f797d967…` (sha256 `ab7f1a54f797d967af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`? see JSON exact); full rowmajor `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`; full colmajor `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`; red rowmajor `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`; red colmajor `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |

Exact hashes are in [`CERTIFICATION_REPORT.json`](CERTIFICATION_REPORT.json) (`critical_erratum.hashes_*`).

**This seat's independent verification** ([`scripts/verify_vq_sign.py`](scripts/verify_vq_sign.py) → [`outputs/vq_sign_check.txt`](outputs/vq_sign_check.txt)):
- on the *current* corrected export, `A_vq + Rstack = 0` exactly (max abs `0.0`), i.e. `A_vq = −R`; `A_vq − Rstack` max abs `1400.82` (so it is not `+R`).
- at Round-1 pre-VQ candidate `x_old` (`p=0.020405447160986193`): exported slack `b−Ax = +svec(K_V)` has min eig `−0.0426222975257` = direct full-space `K_V` min eig; old 22 blocks reproduce min eig `−5.305954199673002e-5` = Round-1 `scs_probe` reported `−5.3e-5`.
- the Round-1 raw `vq_blocks.npz` remains `+R` reference data (`VQ_blocks_rowmajor.npz`, sha `b05bd57f…`); it must not be stacked directly into `A` without negation.

### 1.3 Structural / hash certification of the corrected model (PASS)

Independently checked by this seat's [`scripts/collect_round2_status.py`](scripts/collect_round2_status.py) and cross-checked by w01, w04, w17, w22, pod2-w21, lead:

| Check | Result |
| :--- | :--- |
| Hash manifest entries | **21/21 match on-disk bytes**, 0 bad, 0 missing |
| PSD blocks | **32** = 22 prior (`old:*` + `clique_K:*`) + 10 `VQ:*` |
| PSD dims | `[42,20,12,6,24,12,24,12,48,24,50,49, 84,40,24,12,48,24,48,24,96,48, 84,40,24,12,48,24,48,24,96,48]` |
| PSD svec rows | **33,048** = 19,496 old + 13,552 VQ (rows `[3570,820,300,78,1176,300,1176,300,4656,1176]`) |
| Variables | full **4,957**; reduced **4,208** (old 0..391, X 392..411, E 412..1874, T 1875..4956) |
| Full A shape / nnz | `(33048, 4957)` / **3,463,538** (rowmajor and colmajor) |
| Equalities | `Aeq749` `(749,4957)` nnz 12,864; `Aeq793_all` `(793,4957)` nnz 16,548; rank **749** mod 1,000,003 and mod 998,244,353 |
| Inequalities | `Aineq44` `(44,4957)` nnz 251 |
| `b_psd` | nonzero only row **3444** (`old:M2_triv` top-left constant), value `1.0` |
| `b_ineq` | nonzero only row **1**, value `1.0` |
| `q` | `−e_p` (index 0) |
| Exact parameterization `T` | `(4957,4208)`; `E793 @ T` max abs **0.0**, nnz 0; `T` integer ×8 |
| svec permutation | 33,048-entry permutation; `A_col = A_row[perm]` exact; **32,868/33,048 rows move** (row/col coincide only dim ≤2) |
| Reduced models | `Apsd@T` = reduced col/rowmajor, `Aineq@T`, `qred=Tᵀq` exact (w04, w12, w22, lead agrees) |

Independent audit verdicts at snapshot: **w01** PASS_HASH_INTERFACE_AUDIT (25 checks, 0 failed); **w04** PASS 129/129 checks 0 failures; **w17** PASS svec ordering (6 fixtures exact roundtrip; conversion warning: use column-major for CLARABEL `PSDTriangleConeT`, row-major for SCS 3.4); **w22** H1–H7 PASS; **w18** provenance/hygiene PASS; **w21** independent reference-artifact re-verification 25/25 PASS (but its submission verdict predates the re-export); **pod2-w21** 21/21 hash + structure independent audit.

---

## 2. Solve / certificate status (primal · dual · interval · rational)

| Stream | Artifact | Solver / status | Numbers | Usable as certificate? |
| :--- | :--- | :--- | :--- | :--- |
| Round-1 VQ SCS (pre-fix `+R`) | `round1/.../scs_vq_probe.json`, `scs_vq_x.npz` | SCS 3.4, time limit, not converged | iters 3875, 158.2 s, `pobj=−1.6973879645575465e-4`, `dobj=−8.491002575205157e-5`, `p=1.6973879645575465e-4`, `pres=4.30e-6`, `dres=3.134e-5`, `aug_eq=4.965e-8`, `ineq_viol=1.624e-8`, `min_psd_eig=−1.2767528853957488e-5` | **NO — WITHDRAWN** (enforced invalid `K_V⪯0`) |
| Round-1 baseline SCS without VQ | `scs_probe.json`, `scs_aug_probe.json` | SCS diagnostic | `p≈0.020405447` (cleaned), `≈0.0204078` (tightened), min eig `−5.3e-5/−6.0e-5`, dual matching | **NO** — diagnostic only; suggests m=11 K-lift feasible near `1/49`; no Farkas dual |
| Corrected-sign Pod1 SCS (full) | `pod1/.../outputs/scs_corrF1.log` | SCS 3.4, running | at snapshot only iter 0: `pri 2.62, dua 9.22e-1, gap 6.60e-2, obj −4.09e-2` (41.5 s) | **NO** — not converged, no vector |
| Pod4 w12 "corrected-sign" SCS | `w12/out/scs_corrected_sign.json` | SCS 3.4, inaccurate/time-limit | `pobj=−0.0204101262`, `dobj=−0.0204144694`, `p=0.0204101262`, 401 iters, 215.8 s, `eq749=3.71e-8`, `ineq_viol(standard)=9.62e-5`, `psd_slack_min_eig=−9.67e-5` | **NO — invalid** (double-flipped; post block eigs show all VQ blocks `≤0`, `VQ_min_eig=−2.48194`, `VQ_max_eig=2.68e-10`, i.e. again `K_V⪯0`) |
| Pod4 w07 approximate dual | `w07/outputs/dual_repair_summary.json` | float64 dual repair, 41 iters, 161.5 s (pre-fix export) | `bTy=+8.491002575269576e-5`, `bTy−1=−0.999915`, `stationarity_linf=9.786e-11`, `y_ineq_min=0` (0 neg), `psd_min_eig=−2.547e-16` (**5 tiny negative eig** — not exact PSD) | **NO** — float-only, pre-fix sign, no rational/interval bound |
| Pod4 w06 CLARABEL max-p single-block attempts | `w06/outputs/maxp_block22_VQ_A1triv.json` | CLARABEL `NumericalError`, 1 iter | `obj_val=0.0`, `obj_val_dual=−0.142857`, `primal_residual_max=6.0`, `x_norm=0.0`, returned block min eig `0.01184` (Ax-based 0.0) | **NO** — solver failure |
| Pod4 w16 CVXPY/SCS reimplementation | `w16/outputs/cvxpy_scs_t30.json` | CVXPY 1.9.4 + SCS, 30 s limit | `cvxpy_status=None`, solver error "Solution may be inaccurate", solve 67.9 s | **NO** — no result |
| Pod4 w08 CLARABEL corrected 30 s probe | `w08/outputs/clarabel_probe_correct_30s.log` | CLARABEL, `max_iter=5`, 30 s | chordal: 32→88 PSD cones, 9,381 vars, 34,489 constraints; log ends before any completed iteration | **NO** — no optimum |
| Pod1 CLARABEL / high precision | interface §5 | **not obtained** | — | — |
| Rational / interval Farkas | — | **none exists** | — | **NO** |
| `npa_degree4` manifest | — | none | — | **NO** |
| Lean kernel certificate (VQ model) | — | none | — | **NO** |

Non-claim manifest-like files at snapshot: `w19` rational_farkas **templates and fixtures** (tooling/selftests, explicitly not claims), `w14/prototype_feasibility_manifest.json` (toy 12×12 block pencil, note says "PROTOTYPE… not a claim about the real V_Q SDP"). No production Pod1/Pod2/Pod4 certificate manifest.

---

## 3. Exact gaps

1. **No converged corrected-sign solve.** Pod1's long corrected SCS is only at iteration 0 in the snapshot; CLARABEL reached no iteration in 30 s (chordal blow-up 32→88 cones, 9,381 vars, 6.82M A-nnz). SCS accuracy at best ~1e-4–1e-5 min eig; far from rigorous interval.
2. **No exact rational/integer coefficient export of the 32 blocks yet.** Current VQ coefficients are float32 images of a `√2`, `√10` isotypic basis; `VQ_exact_rational_*` (integer/Gaussian isotypic basis) promised in interface §6 was not present at snapshot. A rational Farkas manifest cannot be model-bound before this exists.
3. **No rational Farkas dual `Y⪰0`.** Required exact object: 32 rational PSD blocks `Y_k` with exact PSD factorization/Cholesky, `λ≥0` for the 44 inequalities, free equality multipliers, exact stationarity `Aᵀy+q=0`, and strict negative pairing `bᵀy<0` in the exclusion convention (claimed dual objective `<0`, margin `>0`). Nothing of this kind exists; w07's is float-only, pre-fix, and has 5 tiny negative PSD eigenvalues.
4. **No interval certificate** (no verified eigenvalue bounds with outward rounding).
5. **Model binding absent**: no manifest carries exact `system_sha256`/`blocks_sha256`/`equations_sha256` bound to the corrected model; the verifier's acceptance would only cover the supplied exact system.
6. **No Lean kernel certification** has been attempted (nothing to certify).
7. **Numerical question unresolved:** at snapshot no valid corrected-sign run demonstrates exclusion of m=11 nor produces a feasible primal point for the valid V_Q-strengthened model. The only "near-infeasible" evidence was the invalid-sign Round-1 probe and is withdrawn.

---

## 4. Handoff

### 4.1 To qd-pod5 (rational / Lean certification)

**Status: nothing to kernel-certify yet** — no rational dual, no exact feasible primal of the real corrected VQ model.

When a rational dual arrives:
1. Wrap as `manifest_kind: "rational_farkas"`, `claim_type: "exclusion_certificate"`, `certificate.kind: "infeasibility_farkas"`; include exact rational dense/sparse PSD blocks and `psd_factors` `{block:{weights,vectors}}` (rational LDL/D^½ factors), `y` / `map`/`reduced_y`, `claimed_dual_objective < 0` (claimed margin > 0), and `reconstruction` with `system_sha256`, `blocks_sha256`, `equations_sha256`, `reduced_system_sha256` (if reduced).
2. **Bind hashes to the corrected model only:** full rowmajor `51caee1a…`, full colmajor `cd68fa43…`, reduced rowmajor `3d1a3a2d…`, reduced colmajor `5fcc30dc…`, manifest `ab7f1a54…`. Never use pre-fix `d31132f7…`/`e856cdd3…`/`ff7e1246…`.
3. Run `checks/verify_rational_farkas.py --manifest …` (v1.0.1; selftest 47/47 per SYNC_01) and then Pod5's rational PSD/Cholesky/Farkas Lean modules; require exact zero stationarity and exact PSD factors.
4. Existing `w19` fixtures/templates and `w14` prototype are **not** certification inputs.
   Field reference: `runs/round2/pod4_vq_certification/agents/qd-p4-w19/templates/manifest_field_reference.json`; verifier schema at `w19/outputs/verifier_schema.json`.

### 4.2 To qd-pod2 (independent validation / falsifier)

- Round-1 best GNS residual `1.6388e-6` (~6 orders above `1e-12`); no m=11 code. Your exact-protocol checks (w01) and hash audit (w21) are valuable and consistent with this report.
- Requests:
  1. Run an independent corrected-sign solve on the corrected hashes in your own rebuild (column-major rows for CLARABEL, row-major for SCS); report whether the valid VQ-strengthened model is feasible near `p=1/49` or excludes m=11. Discard any pre-11:24 runs.
  2. Evaluate `K_V ⪰ 0` on any genuine m=11 POVM candidate / pseudo-moment: every true protocol satisfies `K_V⪰0` (Gram), so a candidate violating it is either not a valid protocol or signals a derivation error — report immediately.
  3. Confirm no `R_Q⪰0`/`L_{R_Q}` constraint is present; only `K_V⪰0` (and its compressions) is valid.
  4. Keep the exact `Q(ζ7)` cell for any actual m=11 POVM; exact certificate only, no loose `accepted=true`.

### 4.3 To Pod 6 / SYNC_02

Start independent re-audit from the corrected hashes; quarantine all pre-fix artifacts: Round-1 `scs_vq_probe.json`/`scs_vq_x.npz`, initial model hashes (`d31132f7…`, `e856cdd3…`, `ff7e1246…`), and any solver run started before ~11:24 ET.

---

## 5. Verified kills / live candidates

- **Live candidates: none.**
- **Verified/clarified:** intended `K_V⪰0` is valid and not implied by `K_i`; `R_Q⪰0`/`L_{R_Q}` is invalid (exact m=2 counterexample); corrected export is structurally exact and hash-bound; the sign error was real and is fixed; Round-1 `p≈1.70e-4` is withdrawn.
- **Open question:** whether the *valid* V_Q-strengthened degree-4 model excludes m=11 — unresolved numerically at snapshot. No certificate.

---

## 6. Honest conclusion & limitations

**`alpha*(C7⊠²) ∈ {10,11}` remains undecided.** No certificate of any kind was obtained. The V_Q Gram localizer is a legitimate new valid constraint, but the first dramatic numerical signal (`p≈1.7e-4`) was an artifact of an invalid sign (`K_V⪯0`) and has been withdrawn. After the corrected re-export all structural/hash/validity checks pass, but the corrected model has **not** been solved to convergence and has no rational/interval certificate. The next concrete steps are: (i) converge a corrected-sign solve (column-major CLARABEL / long SCS), (ii) export exact rational/integer VQ coefficients, (iii) obtain a rational Farkas dual and kernel-certify it with Pod5.

**Limitations:** snapshot at 11:31:08 ET during active Round 2 (pod4 294 files; submissions present at snapshot: w04, w17, w18, w20, w21 + this report; many workers still running). Some worker verdicts predate the 11:23 re-export (e.g. w21's CRITICAL message describes the pre-fix export). No independent numerical optimum for the corrected model; the sign check confirms convention consistency and validity, not any optimal value. Exact rational VQ coefficient export was absent at snapshot; all VQ coefficients are float32.

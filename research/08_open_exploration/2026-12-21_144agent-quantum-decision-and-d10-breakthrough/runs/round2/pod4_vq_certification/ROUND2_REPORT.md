# Pod 4 — Round 2: Independent V_Q-strengthened degree-4 model / certificate audit

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Timeline:** tree `tree-a7e8c2de89848c9d`, task `task-44` (R2-4); root tasks `qd-pod4`, `qd-reallocate`
- **Lead:** `qd-pod4`; **same 24 members** (23 direct workers `qd-p4-w01..w23` + lead; no new agents)
- **Write scope:** `runs/round2/pod4_vq_certification/` only.
- **Package:** `ROSTER.json` (headcount 24, all completed); `POD_REPORT.md/json`; `build_pod_report.py`; `agents/<24>/` each with `README.md` + `submission.json` + scripts/outputs (406 files, 24/24 submissions & READMEs, zero `__pycache__`/binaries).

## 0. Executive verdict

**NO CERTIFICATE.** `alpha*(C7⊠²) ∈ {10,11}` remains open; corridor unchanged:
`3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

- The intended **V_Q Gram localizer `K_V ⪰ 0` is mathematically valid** (Hilbert–Schmidt Gram matrix of `{H w, V_Q w}`; no `V_Q ≤ H`, no commutation, no `H=I/d` needed). It is genuinely stronger than summing the ten `K_i` (Schur complement `m×` stronger). `L_{R_Q}` with `R_Q=H−V_Q` is **invalid** and is not imposed.
- **Critical sign erratum found and fixed:** the initial Pod1 export (16:11:21Z) stored the 13,552 VQ PSD rows as **`+R`** instead of `−R`; conic slack `b−Ax = −svec(K_V(x))` then enforced the **invalid `K_V(x) ⪯ 0` (NSD)**. The same bug was in Round-1 `scs_vq_probe.py`, so its `p = 1.697e-4` / “120× drop” is **WITHDRAWN**. Pod1 re-exported at **16:23:35Z** with `A_vq = −Rstack`; lead/workers verified `max|tail+R| = 0.0` post-fix (manifest `ab7f1a54…`, interface `6b2f83ff…`).
- **Corrected-sign diagnostics sit near `p ≈ 1/49 = 0.020408`**, not `1.7e-4`; **no corrected-sign primal/dual or exact rational/interval certificate exists; no evidence of m=11 exclusion** on the corrected model at this level.

## 1. Critical erratum timeline

| Stage | Content |
|---|---|
| Pre-fix export (16:11:21Z) | VQ rows 19496:33048 = `+Rstack`; old rows `A=−R`; manifest `bcc79eda…` / interface `43a84a35…`. Consequence: VQ slack `−svec(K_V)` → invalid `K_V ⪯ 0`. At Round-1 SCS candidate `K_V` min/max eig `−0.0426222975 / +2.6737433901`; exported slack min eig `−2.673743`. |
| Detection | qd-p4-w12 (`audit_export_sign.json`), qd-p4-w08, qd-pod4 lead, qd-pod2, qd-p4-w20, qd-p4-w21 independently confirmed. |
| Withdrawn | Round-1 `scs_vq_probe.py` (stacked `+R`, `b=0`) → `p=1.697e-4`, `dobj −8.49e-5`, min eig `−1.28e-5`; **not evidence** for valid V_Q strengthening. Pre-fix dual/solve artifacts discarded. |
| Fixed export (16:23:35Z) | `A_vq = −Rstack` exactly; manifest `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; interface `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`. |
| Corrected hashes | full rowmajor `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`; full colmajor `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`; red rowmajor `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`; red colmajor `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`. Raw `VQ_blocks_rowmajor.npz` unchanged `b05bd57f…` (`+R` coefficient blocks, not conic A rows). |
| Lead verification | `export_equals_minus_R = true`, `export_equals_plus_R = false`, `max|tail+R| = 1400.82`, `max|tail−R| = 0.0` (`agents/qd-pod4/lead_sign_check.json`). |

## 2. Model validity (intended constraint)

With `W = span{1} ∪ {A_{j,x}}`, dim `540`; `B_i(Q0)=Σ_{u∈Q0} A_i^u`; `V_Q=Σ_i B_i(Q0)`;
`K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]]`.

- `K_V` is the Gram matrix of `{H w, V_Q w}` under `⟨U,V⟩=τ(U†V)` → PSD for every protocol.
- `B_i(Q0) ≥ 0`, `B_i(Q0) ≤ H`, `B_i(Q0) B_j(Q0) = 0 (i≠j)`, `V_Q² = Σ_i B_i(Q0)²`.
- `L_{(H−V_Q)²} = [I,−I] K_V [I;−I]^T` is a compression (valid); `L_{R_Q}` is invalid; exact `m=2,d=2` protocol with `R_Q = H−V_Q` det `−3/16`, eigen `−1/4`, `L_{R_Q}` min eig `−0.04565`, while `K_V` PSD (min eig `−1.77e-16`), trace `1.544` (w12/w20).
- `K_V` not implied by the ten `K_i`: `Σ_i K_i = [[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]]`; Schur complement `m×` weaker.
- **Documentation erratum (w02):** interface §2 statement “`L_{V_Q²}` is also `m×` old block AA” is blockwise false in the fixed `H0`-reduced basis (old `K_0` AA × 11 differs from `AA_V` by 20.0–46.6% relative max-norm across all 10 blocks). True: `L_{V_Q²}=Σ_i L_{A_i(Q0)²}`; only `L_{H²}` equals old HH blockwise. Exported VQ AA blocks match the true operator sum.
- Naming hazard: prior `B_i(Q)=H−A_i(Q)` vs Round-2 `B_i(Q0)=Σ_{u∈Q0} A_i^u`.

## 3. Structural / hash audit (corrected export)

- Variables **4957** (`old 0..391`, `X 392..411`, `E 412..1874`, `T 1875..4956`); PSD blocks **32** = 22 prior (`19,496` rows) + 10 VQ (`13,552` rows) = **33,048** rows; nnz `3,463,538 = 268,671 + 3,194,867`.
- Block dims old `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`; VQ `[84,40,24,12,48,24,48,24,96,48]`.
- `Aeq793` rank **749**, `Aeq749` rank **749** (749×4957 nnz 12,864), `Aineq44` rank 21/aug 22 (nnz 251). `b_psd` nonzero only row **3444** = 1; `b_ineq` row **1** = 1 (`49p ≤ 1`); `q = −e_0`.
- `T` 4957×4208 nnz 18,745 (exact integer denominators {1,2,4,8}); `Aeq793 @ T = 0` exactly; reduced = full @ T; `q_red = T^T q`; reduced PSD nnz 6,811,320 each; reduced ineq nnz 202.
- svec: upper-triangle √2-realified `[[Re,−Im],[Im,Re]]`; SCS `row-major`, CLARABEL `column-major`; `A_col = A_row[perm]` exact (full+reduced); `perm` bijection 33,048 (32,868 move, 180 fixed).
- Independent rebuilds: w02 from definitions matches Pod1 VQ blocks to `4.019e-14` max abs over 67,194,864 entries (0 entries >1e-6); w04 post-fix 148/148 checks PASS (pre-fix 129/129 kept as provenance only); w16 independent rebuild old+(−R) diff nnz 0; w05 baseline B749 + 10 VQ blocks only (96/96 exact checks).
- w01: 21/21 manifest files match; corrected interface hash table 21/21; 48/49 checks pass (only minor stale header `Generated 16:11:21Z`).
- w17: svec column/row permutation exact; CLARABEL colmajor 0.11.1 vs SCS rowmajor 3.4.0 fixture; use `*_colmajor` for CLARABEL.
- w18: provenance timeline pre-fix→post-fix; interface `6b2f83ff…`; 21/21 rows resolve; 0 protected-path changes; hygiene clean.
- w03: corrected blocks valid; realified-Hermitian structure checks; union reduced min eig `−0.04262229752573979` vs direct 1080×1080 `−0.042622297477293514` (diff `4.845e-11`, float32 quantization; not last-digit exact as interface claims); 5 trivial-sector blocks indefinite at Round-1 SCS candidate, 5 std blocks positive.

## 4. Exact reductions (w11, w05, w03)

- Equality elimination 4957→**4208** vars (749 independent rows from 793; 44 redundant augmented rows); inequalities 44 → **19 essential / 25 implied** modulo equalities.
- Common-kernel facial reduction removes **61** real dims (53 base + 8 VQ: `VQ:A1_triv` 4, `VQ:A1_std` 4); dims 1219→1158; rows 33,048→30,517 (base 17,449, VQ 13,068). Native complex Hermitian cones cut PSD rows 33,048→17,494 (−47.1%); after facial 30,517→16,219.
- w05: cleaned `A` 19,593×4,957; stored nnz 749,500; explicit zeros 479,623; true nnz 269,877; 552 forced-zero variables are 552 valid unit equality rows (X=3, E=177, T=372), NOT zero columns; old53 rank 27; old53+552=579; `E_aug_core_778` rank 746; `Aeq749` rank 749; nullities 4930→4378→4211→4208; only exact duplicate inequality pair (3,4); after T rows 7,11,23 zero.
- Symmetry: `Aut=392` verified; `S11×Aut=15,647,385,600`; `H0=29,030,400`; `D4(Q0)` ordered-pair orbits 325; `H0` site-pair index 1625; model fully block-diagonalized into 32 blocks.

## 5. Corrected-sign diagnostics (NOT certificates)

| Seat / path | Result |
|---|---|
| w06 single-block CLARABEL (`VQ:A1_triv` only + 749 eq + 44 ineq, max-p) | AlmostSolved, 6 iters, 27.86 s; `p=0.020407717656`, dual `−0.020408323531`, eq res `6.91e-10`, ineq viol 0, PSD min `+2.588e-6` (s) / `−2.692e-7` (b−Ax). Omits 31/32 PSD blocks → not decisive. |
| w06 full CLARABEL corrected | setup/chordal 88 PSD cones, 10,131 vars, 35,239 constraints, 791,217 nnz; zero iterations before manual stop ~278 s; no result. |
| w12 SCS corrected | 401 iters / 215.8 s inaccurate/time-limited; `p=0.020410126172`, dual `−0.020414469434`, eq `3.7e-8`, ineq viol `9.6e-5`, PSD slack min `−9.67e-5` (old:E_triv). VQ block eigs min `≥ −2.69e-10`, max `+2.48194` → valid orientation; **w23 snapshot's “w12 double-flipped” note is contradicted by w12 final post JSON**. |
| w07 SCS corrected | 196 iters / 151.9 s; `p=0.0204030169`, dual `bTy=0.0206657>0`, eq `6.3e-8`, ineq `−1.7e-7`, PSD min `−2.124e-4`; no infeasibility signal. |
| w08 CLARABEL corrected | setup+chordal complete (88 cones, 9381 vars, 34489 constraints, nnz 6,821,868); zero iterations before 150 s timeout; no status. |
| w16 CVXPY-SCS corrected | optimal_inaccurate, 301 iters; `p=0.020408117756` (~1/49 cap), min PSD eig `−1.324e-4` (old:E_triv), eq `1.186e-7`, ineq `1.397e-7`. HiGHS diagonal LP optimal `p=1/49=0.020408163265`, zero residuals, 0.59 s. |
| qd-pod2 independent SCS | 240 s/405 iters; `p=0.020408282` (pres `9.72e-5`, dres `1.07e-3`, min PSD eig `−1.18e-4`; VQ worst `−1.06e-6`). |

**Interpretation:** after correcting the sign, the V_Q-strengthened model behaves numerically like the un-strengthened degree-4 K-lift (p near `1/49`); the dramatic “120× drop” was entirely the sign bug. No m=11 exclusion is supported at these accuracies. These are float diagnostics, not certificates.

## 6. Certificate status & handoff

- **No rational Farkas / interval certificate / `npa_degree4` / Lean module** for the V_Q model. No converged corrected-sign primal/dual.
- `VQ_exact_rational_*` export is **ABSENT/PENDING**; real blocks are float32/float64 algebraic images (√2, √10; 2,695,369 float32 underflow entries <1e-12). Exact rational/integer isotypic basis required before exact Farkas verification.
- w07 legacy near-dual: `bTy=+8.491e-5 > 0` (not Farkas even on wrong-sign model), stationarity `9.786e-11` only on superseded `+R` matrix; on corrected model residual `877.286` → invalid; dyadic rationalization fails exact stationarity. Discarded.
- w10: no valid rational dual; legacy candidate rationalization fails; schema roundtrip diagnostic only (`accepted=false`).
- w14: exact rational toolchain proven on synthetic rational prototypes (Pod6 feasibility + exclusion `accepted=true`; Pod5 LDL/Cholesky PASS); real exposed-block rational-snap: A-column (−R) exact non-PSD (min eig −1), K-side R exact PSD all 10 blocks rank d/2; real VQ blocks not exact-certified.
- w15: accepted `rational_farkas` feasibility only for scalar row-1 slice `49p ≤ 1` (`manifest sha256 44dbf892…`), explicitly NOT a V_Q certificate; LP dual `y_ineq[1]=1/49` gives `p ≤ 1/49`; full VQ Farkas manifest not emitted (dense parser ~3.8e8 Fraction cells; shared verifier did not finish 11 MB 22-block L=4379 diagnostic in 600 s).
- w19: verifier `checks/verify_rational_farkas.py` v1.0.1 sha `37bf62ac…`; selftest 47/47; 42/42 parser roundtrip cases; templates + sign-binding guard ready; dense parse cost `L×64,877` cells → sparse/streaming or reduced/split certificate needed.
- **Handoff to qd-pod5:** nothing to kernel-certify yet; on any rational dual wrap `rational_farkas` exclusion_certificate with exact factors, `reconstruction.system_sha256` bound to corrected-sign hashes; Lean binds the supplied rational system (model-to-C7² binding audited via interface/hashes).
- **Handoff to qd-pod2:** continue independent corrected-sign solve (COLUMN-major CLARABEL); evaluate `K_V ⪰ 0` on m=11 POVM candidates; no `R_Q ⪰ 0` constraint; no m=11 code (Round-1 best residual 1.6388e-6).

## 7. Errata / notes

1. Sign erratum (+R pre-fix → invalid `K_V⪯0`) fixed by 16:23:35Z re-export; Round-1 `p=1.697e-4` withdrawn.
2. w02 documentation erratum: `L_{V_Q²} ≠ m×old AA` blockwise; true `L_{V_Q²}=Σ_i L_{A_i(Q0)²}`; exported blocks correct.
3. Naming hazard `B_i(Q)` two conventions.
4. w01 minor stale header timestamp in interface; 48/49 checks pass.
5. w03 union-vs-direct min-eig diff `4.845e-11` (float32 R); interface's “exact match” too strong.
6. w23 snapshot (11:31 ET) predates final corrected-sign results; its “w12 double-flipped” note is contradicted by w12 final post JSON; its “no corrected-sign result” is superseded by w06/w07/w12/w16/qd-pod2 diagnostics.
7. w05: 552 forced-zero variables are unit equality rows, not zero columns.
8. w14: float32 underflow/denormal entries; exact export pending.
9. w11: facial reduction numerical kernels residual ≤1.4e-8.

## 8. Member ledger (24/24 complete)

| Agent | Assignment (short) | Verdict |
|---|---|---|
| qd-pod4 | lead: structural/hash/sign audit + synthesis | post-fix sign verified; no certificate |
| qd-p4-w01 | interface & hash audit | PASS (48/49; minor header timestamp) |
| qd-p4-w02 | independent VQ block reconstruction | VALID_RECONSTRUCTION (max diff 4e-14); AA prose erratum |
| qd-p4-w03 | VQ block validation | VALID_BLOCKS (float32 caveats) |
| qd-p4-w04 | full assembly audit | POST-FIX PASS 148/148 |
| qd-p4-w05 | baseline vs strengthened diff | PASS 96/96 exact |
| qd-p4-w06 | direct m=11 primal CLARABEL | no certificate; single-block p=0.0204077; full no iteration |
| qd-p4-w07 | dual/Farkas search | no certificate; corrected SCS p=0.0204030 |
| qd-p4-w08 | high-precision/scaled solve | no certified value; sign finding; timeout |
| qd-p4-w09 | primal/dual verification ledger | no certificate |
| qd-p4-w10 | rational dual/interval extraction | no valid rational dual; legacy invalid |
| qd-p4-w11 | symmetry/facial/redundancy reduction | exact reductions & counts; no solve |
| qd-p4-w12 | semantics/validity audit | K_V valid; sign erratum; corrected SCS p=0.0204101 |
| qd-p4-w13 | exact algebraic operator verification | verified exact; naming/exact-export caveats |
| qd-p4-w14 | exact rational PSD/Cholesky | toolchain proven; no real certificate; exact export pending |
| qd-p4-w15 | rational/interval Farkas manifest | no VQ certificate; scalar slice only accepted |
| qd-p4-w16 | independent reimplementation | no certificate; CVXPY-SCS p=0.0204081; LP p=1/49 |
| qd-p4-w17 | svec convention audit | PASS; sign erratum recorded/fixed |
| qd-p4-w18 | provenance/hash/hygiene | PASS; timeline/erratum |
| qd-p4-w19 | Pod5 cert handoff | handoff_ready_no_certificate; 42/42 |
| qd-p4-w20 | model-validity cross-review | K_V valid; sign fixed; no certificate |
| qd-p4-w21 | independent audit/rerun | erratum confirmed/fixed; no certificate |
| qd-p4-w22 | consolidated MODEL_VALIDITY | valid/structure-consistent; no certificate |
| qd-p4-w23 | consolidated CERTIFICATION | NO CERTIFICATE; handoff |

## 9. Files

- `ROSTER.json` (24), `POD_REPORT.json`, `POD_REPORT.md`, `build_pod_report.py`.
- `agents/qd-pod4/` — lead audit JSONs/scripts/README/submission.
- `agents/qd-p4-w01..w23/` — per-worker README, submission.json, scripts, outputs.

## 10. Post-wrap addendum from qd-pod1 (not independently audited by Pod4; recorded for Round 3)

- `VQ_MODEL_INTERFACE.md` updated again to sha256 `49f5f472cfcd05d90ec81620697d4314047a6ac400bc7ba13b00c21a2912ae70`
  (doc corrections from w01 + manifest note + §8 M3 addendum). **Corrected VQ model hashes unchanged**
  (full rowmajor `51caee1a…`, colmajor `cd68fa43…`, red rowmajor `3d1a3a2d…`, red colmajor
  `5fcc30dc…`, manifest `ab7f1a54…`), so Pod4's Round-2 VQ audit remains valid.
- **New valid stronger localizer M3** = Gram`{H w, B0(Q0) w, V_Q w}`: 10 blocks, dims
  `[126,60,36,18,72,36,72,36,144,72]`, **30,324 svec rows**, file
  `VQM3_full_A_M3_rowmajor.npz` sha256 `fef0d53f6f6e33d40834bdd2fae7b0c8acb12d426e4d97dbe0886151708d70f6`,
  manifest `VQM3_MODEL_SHA256.json` sha256 `cb0112c16bb5cbb930ace2a0b742d8ade1c6b94c5fc7e7404a65589581ead52f`.
  At the corrected VQ SCS point K0/KV are PSD but M3 is violated up to `-2.48e-4` (8/10 blocks):
  stronger valid constraint for Round 3 / independent test. **No M3 SDP solve was run by Pod1.**
- Pod1 corrected-sign SCS on the VQ model: `p=0.02040740`, dual `+0.02040739` → VQ alone
  numerically feasible at `~1/49`, no exclusion; pre-errata runs withdrawn.

## 11. Pod-5 readiness note (received post-wrap; not a Pod4 certificate claim)

- `qd-p5-w19` reports Round-2 Lean `rational_farkas` system-form Farkas semantics compiled/verified
  (39 declarations, `Pod5.RFSystem` + `rational_farkas_infeasible`) and an independent
  model-binding audit of the Pod1 w10 **corrected VQ** system passing **50/50**:
  `vq_system.json` sha256 `8d7c8266…1d6b3`, 32 dual PSD blocks `Y_k` (dims up to 96) + 44 `λ` 1×1,
  749 free `y_eq`, `L=4958`; corrected model hash record `ab7f1a54…`; pre-fix hashes
  `d31132f7/e856cdd3/ff7e1246` rejected. The shipped manifest is diagnostic only — **no
  certificate exists yet**; no pre-fix claim. Details:
  `runs/round2/pod5_lean_round2/agents/qd-p5-w19/MODEL_BINDING_AUDIT.md`.
- This is consistent with Pod4's status: corrected model hash-binding is ready on the Pod5 side;
  Pod4 still has no rational dual/Farkas witness to hand over.

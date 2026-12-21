# Pod 1 Round 2 — V_Q-strengthened degree-4 clique-localizer model (task-41)

| Field | Value |
| :--- | :--- |
| Tree / task | `tree-a7e8c2de89848c9d` / `task-41` |
| Pod | `pod1_quantum_upper_vq` |
| Round | 2 (2026-12-21 campaign) |
| Lead | `qd-pod1` |
| Roster | **24** = 1 lead + 23 workers (`ROSTER.json`) |
| Write scope | `runs/round2/pod1_quantum_upper_vq/` only; no git; no installs; no protected paths |
| Generated | 2026-12-21T17:06:42Z |

## 0. Bottom line (honest outcome)

**No verified `alpha*(C7⊠2) <= 10` certificate; `alpha*(C7⊠2) in {10,11}` remains open.**

- The **corrected-sign V_Q-strengthened** degree-4 clique-localizer model (32 PSD blocks, 33,048 svec rows, 749 eq, 44 ineq, 4,957 vars; 4,208 reduced) is **numerically feasible at m=11 near p=1/49**. Corrected SCS: p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig −6.72e-5 (2001 iters/944 s, time-limited). Pod2 independent p=0.02040828. Hence **the valid V_Q Gram localizer alone does NOT exclude m=11 and no Farkas/dual D≤0 certificate exists for it**.
- **No exact/rational Farkas dual `Y⪰0`**, no `npa_degree4` manifest, no `rational_farkas` exclusion certificate. Exact rational isotypic basis export (w03) is COMPLETE: `model/VQ_exact_rational_*` (manifest sha `784c7ece…59e17a`). CLARABEL on the 33k-row model: 33.6 s setup, 58 s/iter, `NumericalError` at iter 1 (not practical).
- **Sign erratum (critical, caught by Pod2/Pod4):** the first export (~11:11 ET) stored VQ rows as `+R`, enforcing `K_V(x)⪯0` (invalid). Fixed ~11:23 ET: VQ rows `-R`, verified slack `b-Ax=+svec(K_V(x))` exactly. Round-1 `scs_vq_probe` p=1.697e-4 and pre-erratum Round-2 `scs_long1/scs_longF1` are **WITHDRAWN** and moved to `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`.
- **New stronger valid localizer built (M3):** `M3 = Gram{H w, B_0(Q0) w, V_Q w} = [[HH,HA,HA_V],[HA*,AA,AA],[HA_V*,AA,AA_V]]`, 10 blocks, dims `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows. Valid for every protocol (principal compression of the full channel Gram). At the corrected VQ SCS point K0 and K_V are PSD but **M3 is violated in 8/10 blocks up to −2.48e-4**. No M3-augmented SDP solve was run before wrap-up; **primary Round-3 lead**.
- **Gap sub-track:** general strip inequality still OPEN. w19 proved sharp **f(d)=⌊7d/2⌋** for all d (exact integer vectors; d=4 sum 14 extremal), closing the subspace-dimension question. w22 gives corrected trace formulation/obstructions; w18 shows K_V does not imply the strip inequality.

## 1. Model interface and hashes

- `VQ_MODEL_INTERFACE.md` final sha256 `e0b93d1a11eddb64cc75061fee05ba72f2a25497b7e90614e1d940940e4bd434` (erratum, corrected hash table, w01 doc corrections, manifest note 18+3=21 files, §8 M3 addendum).
- `model/VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`.
- Corrected model hashes: `VQ_full_Apsd_rowmajor.npz` `51caee1a…b199b2ad`; `VQ_full_Apsd_colmajor.npz` `cd68fa43…70db8db9`; `VQ_red4208_Apsd_rowmajor.npz` `3d1a3a2d…5a9f8457`; `VQ_red4208_Apsd_colmajor.npz` `5fcc30dc…7b7c1724`; `VQ_full_Aeq749.npz` `c46eabc8…5c81f95e`; `VQ_full_Aineq44.npz` `0c29dca8…17126791`; `VQ_T_4208_float.npz` `a808274e…0365e212`.
- Variables 4,957 (`old 0..391`, `X 392..411`, `E 412..1874`, `T 1875..4956`). PSD blocks 32 = 22 prior (`old:*`, `clique_K:*`) + 10 `VQ:*` dims `[84,40,24,12,48,24,48,24,96,48]`. Total svec rows 33,048 = 19,496 + 13,552. `VQ_full_Apsd_rowmajor.npz` nnz 3,463,538 (old 268,671 + VQ 3,194,867; 0 explicit zeros); reduced 4,208-var Apsd nnz 6,811,320.
- Equality rows: 749 independent from 793 valid augmented rows (old 53 + 552 zero variables + 188 sum rules; rank 749; `Aeq793@T=0` exact with `8T` integer). Inequalities 44 rows rank 21; 19 essential / 25 implied witnesses (Round 1). Exact ranks: combined 766, nullspace 4,191 (w14).
- svec conventions: `*_rowmajor*` = upper-triangle √2 realified, **SCS**; `*_colmajor*` = column-major, **CLARABEL PSDTriangleConeT**; verified `A_colmajor = A_rowmajor[perm]`.
- **M3 addendum files** (`model/VQM3_*`, manifest `VQM3_MODEL_SHA256.json` sha `cb0112c1…81ead52f`): `VQM3_full_A_M3_rowmajor.npz` sha `fef0d53f…51708d70f6` (30,324×4,957, 3,489,193 nnz), dims/labels/validation JSON.

## 2. Validity results (proofs)

- **K_V valid:** `K_V = [[L_H²,L_HV_Q],[L_HV_Q*,L_VQ²]]` is the Gram matrix of `{H w, V_Q w}` under `⟨U,V⟩=τ(U†V)`; H and V_Q=Σ_i B_i(Q0) are self-adjoint; PSD for every protocol; equivalently `L_(cH+dV_Q)²⪰0` for all real c,d (w13 §; w01 audit).
- **Not implied by K_i:** Σ_i K_i = `[[m L_H², L_HV_Q],[L_HV_Q*, L_VQ²]]`, only giving Schur `L_VQ² ⪰ (1/m) L_HV_Q* L_H²^{-1} L_HV_Q`; K_V gives the m-times stronger bound (scalar counterexample K_i⪰0,ΣK_i⪰0, K_V min eig −0.553).
- **Compressions:** `L_VQ²=[0,I]K_V[0;I]^T`, `L_(H−V_Q)²=[I,−I]K_V[I;−I]^T`; they add nothing once K_V is imposed. Only `HH=L_H²` equals the K blocks' HH; `L_VQ²≠m·AA_K0` at coefficient level (w01 correction).
- **M3 valid:** `M3=Gram{Hw,B_0w,V_Qw}` is a principal compression of the channel Gram `G=Gram{Hw,B_0w,…,B_{m-1}w}`; `B_iB_j=0` (i≠j) since Q0 is a clique; every row is a scaled copy of a K0/VQ svec row in the same H0 basis.

## 3. Corrected numerical status (SCS diagnostics only)

| Run | Result | Verdict |
|---|---|---|
| Lead corrected full 4957 + 749 eq (row-major) | p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig −6.72e-5; 2001 iters/944 s | feasible ~1/49; no exclusion |
| w07 reduced 4208 corrected (long) | p=0.02040652, dual bound +0.02040605, gap 4.7e-7, 3551 iters/1852 s; homogeneous cap {p=1} not infeasible (b^T y=+9.75e-7) | consistent; no Farkas witness |
| Pod2 independent corrected | p=0.020408282 ≈1/49, eq 1.65e-7, ineq 5.8e-6, min eig −1.18e-4 | consistent |
| w17 feasibility p=0.001 | solved feasible, min eig −2.65e-7 | VQ model feasible at small p |
| w17 Farkas margin SDP p=0.001 | t_margin≈−5.17e-7 (≈0), all b^T y≥0 | no Farkas cert |
| w08 CLARABEL corrected col-major | 33.6 s setup; 117 s for 1 iter (58 s/iter); NumericalError iter 1, stationarity 7.5e5 | not practical; no dual candidate |
| pre-erratum +R runs | WITHDRAWN (solved invalid K_V⪯0) | not evidence |

## 4. Exact certificate status

**NONE.** No valid dual `Y⪰0` (corrected primal appears feasible at p≈1/49>0; SCS dual bound positive). No `rational_farkas` exclusion manifest, no `npa_degree4` manifest. Tooling: w06 Farkas encoding/selftests, w09 rationalization pipeline, w10 Pod6 packaging/binding, w15 exact PSD up to real dim 96 (selftested only), w03 exact rational isotypic basis COMPLETE (`model/VQ_exact_rational_*`, manifest sha `784c7ece…59e17a`). Pod5/Pod6 ready for Round-3 instantiation.

## 5. Stronger valid localizer M3 — Round-3 lead

- Built: 10 blocks, dims `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows, 3,489,193 nnz; `VQM3_validation_at_corrF1.json`.
- Probe at corrected VQ SCS point (`scs_corrF1_xy.npz`): K_0 PSD (min ~ −1e−14…+1e−8); K_V PSD (min +5.1e−5…+4.9e−4); **M3 negative** in A2_triv −1.01e−4, A2_std −6.8e−7, B1_triv −2.48e−4, B1_std −3.5e−6, B2_triv −2.04e−4, B2_std −1.1e−6, E_triv −2.27e−4, E_std −4.2e−6 (A1 ≈ −5e−10/3e−10 numeric).
- Full channel Gram Schur-complement probe at same x indicates violation (regularized min eig negative: −2.4e−4 at reg 1e−2, −8.6e−2 at reg 1e−3; nullspace component 6.0e−3), numerically delicate due to near-singular E_i.
- **Not solved**: no SCS/CLARABEL run on the M3-augmented (32+10 block) model before wrap-up. Round 3 should append `VQM3_full_A_M3_rowmajor.npz` to the corrected VQ model (row-major; PSD dims `VQM3_psd_dims.npy`, 63,372 total svec rows, nnz 6.95M), run SCS then high-precision/rational.

## 6. Gap sub-track (Round 2)

- **w19**: SHARP THEOREM: f(d)=max sum_i dim V_i = floor(7d/2) for all d>=1 (values 3,7,10,14,17,21,24,28...); proved via dual cycle inequality; exact integer vector attainments d=1..12; d=4 extremal sum14 dims (2,2,2,2,2,2,2); Round-1 SDL counterexample sum13 now exact over Q too; uniform-H subspace route dead with sharp constant floor(7d/2)
- **w20**: projection rank bound sum rank P_b<=3d proved all d; operator bound sum P_b<=3I refuted (exact rational d=7); extensions/counterexample search
- **w21**: numerical PSD strip-local search no T>3; exact T=3 evidence
- **w22**: corrected trace inequality (CTI) equivalent to Local-S; new trace bound Tr(S^b S^{b+1})<=Tr(H^2)/4; exact rational d=2 counterexamples to S^b<=H,V_Q<=H; linear/Fejer/SOS obstructions; K_V scalar w=1 block only Cauchy-Schwarz; general strip OPEN
- **w18**: K_V and scalar trace consequences do NOT imply Gap strip inequality; exact m=11 scalar point ac=b^2 saturated; general strip OPEN
- **w23**: Round-2 audit ledger (see report)
- **Status:** general Gap strip inequality `Tr V_{P_a}≤3` for d≥4 OPEN; no counterexample; no alpha*≤10 claim.

## 7. Retractions / caveats

- SIGN ERRATUM: initial Round-2 VQ export stored +R for VQ rows (enforced -K_V>=0); fixed ~11:23 ET; new hashes; old hashes listed in erratum are invalid.
- Round-1 scs_vq_probe.py p=1.697e-4 WITHDRAWN (solved invalid K_V<=0 model).
- Pre-erratum Round-2 runs scs_long1/scs_longF1 WITHDRAWN and moved to outputs/WITHDRAWN_prerratum/; corrected run scs_corrF1 is the only valid SCS evidence.
- Round-1 lead hypothesis that V_Q Gram localizer is 'the missing constraint' is REFUTED by the corrected-sign solve (model still feasible ~1/49).
- VQ_MODEL_INTERFACE.md doc corrections (w01): L_VQ2 is not m x representative AA block at coefficient level; float64 full-space vs float32 reduced spectrum separated. Interface final sha e0b93d1a...; manifest VQ_MODEL_SHA256 ab7f1a54... unchanged (corrected export).
- SCS is first-order diagnostic only; corrected SCS min PSD eig ~ -6.7e-5 means not certified feasible nor infeasible; conclusion 'appears feasible at ~1/49' is numerical.
- CLARABEL used correct COLUMN-major svec in w08; no solution; earlier lead bench on pre-fix export not used.
- Coefficients in corrected float model are float64/float32 images of exact algebraic numbers (sqrt2, sqrt10); exact rational basis pending.
- 1,523,393 svec nnz is non-structural (Round-1 w11); exact corrected svec support 268,671 old + 3,194,867 VQ.
- alpha*(C7⊠2) in {10,11} unchanged.
- w10 packaged an exact Pod-6 dual-feasibility system from the w03 exact-rational model (vq_system.json sha256 8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3, 76 PSD blocks, L=4958) as a diagnostic template only; w06 flags that its stationarity RHS/normalisation convention (RHS=0 plus last RHS>0) differs from the standard dual-feasibility normalisation (RHS=e_p, tau RHS=0) and omits y_N*c — no certificate depends on it; must be reconciled before any real certificate is packaged.
- Exact rational VQ model (w03) delivered: model/VQ_exact_rational_* manifest sha256 784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a. w04 additionally found 7 valid equality rows (rank 749->756, nullity 4208->4201) not yet merged.

## 8. Seats / deliverables (24)

| seat | agent | assignment | status | dir |
|---:|---|---|---|---|
| 0 | `qd-pod1` | Lead: VQ model export/interface, corrected diagnostics, M3 localizer, reports | complete_honest_negative_with_new_strengthening | `agents/qd-pod1/` |
| 1 | `qd-p1-w01` | VQ model validity/correctness audit; interface doc corrections (K_V Gram proof, non-implication, compressions) | complete | `agents/qd-p1-w01/` |
| 2 | `qd-p1-w02` | Independent first-principles rebuild of the 10 V_Q blocks; sign/slack verification on corrected export | proved (exact finite arithmetic / float64 independent rebuild); all checks PASS; no SDP bo | `agents/qd-p1-w02/` |
| 3 | `qd-p1-w03` | Exact rational/integer VQ-strengthened model in Round-1 w03 isotypic basis (Gaussian-integer congruent blocks) | exact-rational 32-block VQ model export COMPLETE; no SDP solve and no certificate | `agents/qd-p1-w03/` |
| 4 | `qd-p1-w04` | Exact equality system: 793->749 rank, T_4208 exact, search for additional valid identities | computer-assisted (exact arithmetic) | `agents/qd-p1-w04/` |
| 5 | `qd-p1-w05` | Inequality analysis on VQ model: 19 essential / 25 implied witnesses, sound minimal subset | computer-assisted exact rational | `agents/qd-p1-w05/` |
| 6 | `qd-p1-w06` | Exact Farkas formulation + Pod-6 rational_farkas encoding for VQ model + selftests | complete_exact_formulation_and_verifier_selftests_no_certificate | `agents/qd-p1-w06/` |
| 7 | `qd-p1-w07` | Long SCS on corrected VQ model (full and reduced); trajectory + receipts | diagnostic-only, no certificate, no exclusion; honest outcome: corrected-sign VQ model max | `agents/qd-p1-w07/` |
| 8 | `qd-p1-w08` | High-precision CLARABEL (COLUMN-major) on corrected VQ model: timing, conditioning, no solution | diagnostics_only_no_certificate | `agents/qd-p1-w08/` |
| 9 | `qd-p1-w09` | Rationalization/certification pipeline adapted to VQ model (no valid dual candidate) | pipeline_and_adapters_ready_validated_no_valid_dual_no_exact_certificate | `agents/qd-p1-w09/` |
| 10 | `qd-p1-w10` | Pod-6 rational_farkas manifest/system packaging + binding doc + format tests | numerical | `agents/qd-p1-w10/` |
| 11 | `qd-p1-w11` | Independent structural audit of corrected VQ model (hashes, dims, signs, T, ranks) | PASS_WITH_FLAGGED_DISCREPANCIES | `agents/qd-p1-w11/` |
| 12 | `qd-p1-w12` | Calibration of VQ model: K_V PSD on explicit protocols, m=10 feasibility, m=11 honest | numerical | `agents/qd-p1-w12/` |
| 13 | `qd-p1-w13` | VQ semantics proof: K_V validity, exclusion theorem, homogeneous cone, Pod6 binding checklist, sign erratum | proved (written mathematical proof note for VQ semantics) + exact read-only hash/semantics | `agents/qd-p1-w13/` |
| 14 | `qd-p1-w14` | Structure of VQ model: exact ranks, facial reduction, diagonal/invariant dual LP, symmetry/irreducibility | exact ranks/nullspace/trivial-dual + numerical facial reduction, symmetry/irreducibility a | `agents/qd-p1-w14/` |
| 15 | `qd-p1-w15` | Exact rational PSD/factorization tooling for VQ dual blocks (up to real dim 96); no dual to certify | tooling_extended_selftested_candidate_checked_no_certificate | `agents/qd-p1-w15/` |
| 16 | `qd-p1-w16` | Independent red-team audit of corrected VQ artifacts (sign, hashes, validity, hygiene) | complete_honest_negative | `agents/qd-p1-w16/` |
| 17 | `qd-p1-w17` | Independent cross-solver/dual-Farkas feasibility on corrected VQ model (SCS, CLARABEL elastic, Farkas margin) | numerical_diagnostic | `agents/qd-p1-w17/` |
| 18 | `qd-p1-w18` | Gap: whether K_V / V_Q scalar consequences imply Gap strip inequality; exact obstruction | partial/no-proof: K_V and all extracted scalar trace consequences do NOT imply Gap strip i | `agents/qd-p1-w18/` |
| 19 | `qd-p1-w19` | Gap: sharp subspace-dimension constant f(d)=floor(7d/2) proved; exact integer attainments d=1..12 | complete_sharp_theorem | `agents/qd-p1-w19/` |
| 20 | `qd-p1-w20` | Gap: projection rank theorem proof note; operator counterexamples; exact constructions | rank theorem PROVED all d>=1 (exact inertia); operator bound sum P_b<=3I REFUTED (exact ra | `agents/qd-p1-w20/` |
| 21 | `qd-p1-w21` | Gap: numerical counterexample search for strip inequality; negative results + exact T=3 evidence | negative numerical counterexample search + exact rational T=3 witnesses; no strip-local co | `agents/qd-p1-w21/` |
| 22 | `qd-p1-w22` | Gap: corrected trace inequality (CTI), trace bounds, operator/linear-SOS obstructions, VQ scalar limits | partial: corrected trace reformulation (CTI, equivalent to Local-S) + new proved adjacent- | `agents/qd-p1-w22/` |
| 23 | `qd-p1-w23` | Round-2 auditor/evidence ledger: corrected hashes, erratum, per-worker claim audit, overclaim/hygiene | complete_audit_with_incomplete_24_deliverable_snapshot: VQ model audit 5/5 PASS; claim rec | `agents/qd-p1-w23/` |

## 9. Reproduction

From repo root with `CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`: lead scripts `agents/qd-pod1/scripts/{export_vq_model,run_long_scs_full,probe_channel_gram,build_m3_blocks,assemble_round2_report}.py`; see each `agents/<agent>/README.md` for per-seat commands.

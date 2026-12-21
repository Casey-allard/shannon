# c7-v-w5 (Phase 6) — adversarial audit of Pod T (Q~: remaining hard candidates, exact D4/Krawczyk seals, subrank/spectral points, all-T thresholds) + spot checks and prior art

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-83` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope ONLY | `runs/phase6/pod_v_verify/c7-v-w5/` (phase0–5 read-only) |
| Target | `runs/phase6/pod_t_tensor/` — started 15:26 with lead script only; polling |
| Status | live audit |

Role: independent adversarial audit of Pod T = `runs/phase6/pod_t_tensor/`
(Q~ / new exact D4/Krawczyk seals among remaining 9 hard candidates,
subrank/spectral points, all-T thresholds), plus independent spot check of
α(Q_H²)/H3/G_p claims and prior art/novelty. Verify exact rational
certificates/witnesses, Q~ semantics, no Q=3; flag solver/tolerance/overclaim.

Deliverables: README, `submission.json`/`submission.md` (per-candidate
verdicts/receipts), `scripts/`, `outputs/`. Pinned env
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; no git,
no installs, no `__pycache__`; only in-scope writes.

## 1. Carried Phase-5 state (PHASE5_SYNTHESIS, read-only)

- Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`;
  no solution; Pod V Phase-5 ledger 46 entries, 0 solution claims.
- **Pod T Phase 5:** eleven new exact rational `A=B` block-ansatz seals prove
  Q(T)≥4 for P3rec6,8,9,10,11,13,15; E77_2, E77_7, E77_17;
  coordblock_p3_23_ones (independently verified by me via exact Fraction
  contraction; mode_pair [0,2,1] required for block certs; w5 11/11 audit
  matches). E77_17 also Krawczyk64 exact audits accepted (w1/w5/c7-v-w1).
  All hard P3 escape candidates sealed.
  **Remaining certificate-less hard set (9): E77_0, E77_6, E77_10, E77_11,
  E77_13, E77_16, E77_24, E77_28, F567_O34_allones.** Numeric only; max
  maps-only ranks ~51–61 (F567 58–59); residuals ~1e-16 diagnostics only.
  No Q(T)=3, no Q~<θ, no H<θ. w4 extended screen was incomplete (~450/594),
  55 provisional D4-failure flags all low-budget artifacts where refined
  (24/24 dropped to ≤2.17e-10); no confirmed D4 failure; no all-T theorem
  beyond carried ≤6 off-diagonal triples (support ≤13) coordinate-sealed.
  w4 |O|=7 all-T conditional draft was NOT claimed/audited.
- **Pod A Phase 5:** improved proved lower bound
  `G_p(C7) ≥ B(p)=2^{p−1}(5+2^p)` for 0<p≤1 (Rotfel'd–Thompson subadditivity +
  arbitrary-orthogonal-projection pinching on partition {0,2,4,5}⊔{1,3,6} and
  component additivity); `B(p)≥θ(C7)` iff p≥p*=0.1238182048518635…;
  only 0<p<p* open: max(B(p),3.2588407547461085)≤G_p(C7)≤3.5·2^p. No sub-θ
  representation; new open conjecture product top ceil(7d/2) singular values
  of any d-representation ≥1 ⇒ G_p(C7)≥7/2. (To spot-check if time; Block-
  identity Schatten lemma proof from Phase-4 w4 README was rechecked valid.)
- **Pod L Phase 5:** α(Q_H²)∈[21,22]; tested 75 distinct Aut(Q)-orbits of
  size-22 row-fibre patterns: all graph lifts UNSAT, but orbit enumeration
  incomplete ⇒ partial coverage only, not proof α=21. No 22-set found;
  θ-tightness open; one-way implication only.
- **Pod S Phase 5:** H3 for ρ₂: prior C≤5/4 claim not rigorous (ρ₂(Q)≤4.0066
  is numerical SDP residual); exact disjunction ρ₂(Q)≥4.09878 OR H3 with
  C≤5/4 fails. Exact universal lower C≥5/4 from C5²; if ρ₂(Q)=4 then
  C≥21/16=1.3125; numerical C≥1.30820. New size-dependent bound
  ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))ρ₂(G)ρ₂(H) proved (not universal).
  Universal finite H3 open; H3 constant not audited here unless time.
- **Pod E Phase 5:** TRMI/RENYI stationary class s>u1 solved; s=u1 remaining
  entropy/collision floor open; KKT class numerically 0 violations n≤3;
  no certified-global counterexample; global optimality open.

## 2. Audit method for Pod T Phase 6

- Exact D4 maps: for T=diag(1)+O entries, recompute
  D[i,j,k]=Σ_{a,b,c} A[i,a]B[j,b]C[k,c]T[a,b,c] with Python Fraction;
  verify equal I_4 (D4) exactly, with any declared mode_pair applied
  (previous phases: mode_pair [0,2,1] means transpose T to (a,c,b)).
  Compare O to canonical phase2/phase4 hard-candidate supports. Any rational
  maps from coordinate/partial partition scans must be checked likewise.
- Krawczyk64 claims: check candidate/support, maps-only rank64 certificate,
  exact-rational interval audit by w1/w5/Pod V w1 if available; binary64-only
  Krawczyk pass is pending, not exact. Real D4 root ⇒ Q(T)≥4 ⇒ all admissible
  H(T)≥4>θ; finite-tensor only, no Θ(C7) bound.
- Numeric rank/residual: diagnostics only; no rank64 ⇒ no Krawczyk; no Q(T)=3
  from failed LS. Flag solver/tolerance/overclaim and stale summary docs.
- Track any all-T threshold beyond |O|≤6; any new admissible functional H<θ;
  any α(Q_H²)=21/22 proof; H3/G_p updates.

## 3. Prior art / novelty

`outputs/prior_art_phase6.txt` (archive FTS). Carried: Q~ programme prior
W1-TENSOR-03/stage11; tensor subrank/slice rank/flattening entropies classical;
Q_H quotient prior cycle18 S18.1; F2/ρ₂ prior Lasserre-2; VBP prior external;
TRMI/EOH no exact archive hits. No prior exact Q(T)≥4 seals for the remaining
hard tensors found.

## 4. Phase-6 audit log

- 15:26: `runs/phase6/pod_t_tensor/` created with lead script
  `symmetry_automorphisms.py` only; no worker content yet. Prior-art scan run.
  Polling files.

(Further entries appended as Phase-6 Pod T outputs appear.)

## 5. Scripts (to be added)

| script | purpose |
| :--- | :--- |
| `common.py` | carried independent graph/exact arithmetic helpers |
| `prior_art_phase6.py` | archive FTS for phase-6 terms |
| `verify_phase6_maps.py` | (added as content appears) exact D4/Krawczyk/map verifier for new seals |
| `build_submission.py` | builds submission.json/md |

## 6. FINAL Phase-6 audit results (15:34 ET)

**No complete proof; no Q(T)=3; no Q~<θ; no H<θ; corridor unchanged.** Pod T's new symmetry route (mode-swap invariant supports; 64 rows → 40 equation orbits; symmetric ansatz M,M,C =56 vars) produced four more exact Q(T)≥4 seals. I audited the logic and all receipts.

### 6.1 New seals E77_0, E77_10, E77_11, E77_24 — VALID

- Symmetry: w5 `symmetry_reproduction` + w4 `symmetry_check_p6`: all eight E77 remaining (0,6,10,11,13,16,24,28) invariant under swap01; F567 under swap12; S3 mode autos identity+transposition; 64 rows collapse to 40 orbits (16 fixed+24 pairs; 24 duplicates). I checked the ansatz: support swap-invariant and (M⊗M⊗C)T=D4 covers all 64 entries by symmetry; a real symmetric solution gives valid full maps (A,B)=(M,M), C.
- w3 `p6_krawczyk40_all` PASS_ALL_40_DISTINCT_EQUATIONS: E77_0 margin9.993839e-11, E77_10 9.888617e-11, E77_11 9.995604e-11, **E77_24** 9.975826e-11 (fast_rem trial1 residual3.78e-16, 0.3 s). E77_6,E77_13,E77_16,E77_28: RANK40_FOUND_HIGH_RESIDUAL_NO_PASS; F567 fast best rank40 res2.09e-5 no pass.
- w5 exact-rational audits `exact_audit_sym40_{E77_0,10,11}.json/log`: exact ranks J40/J56/Jsel [40,40]; r=1e-10 inclusion all40 distinct equations (covers all64 rows); exact margins 9.99991200956174e-11 / 9.998524162627578e-11 / 9.999934214022232e-11 → **ACCEPT**.
- w1 exact-rational audits `audit_krawczyk40_w3_{E77_0,10,11,E77_24}.json/log`: ACCEPT margins 9.999910682e-11 / 9.998524163e-11 / 9.999931379e-11 / **9.999801811e-11** (E77_24). w5 E77_24 audit not present at final poll; w1 exact audit + w3 certificate valid; pending w5 confirmation. w5 README (finalized before E77_24) says remaining6 including E77_24 pending; update to **remaining5: E77_6, E77_13, E77_16, E77_28, F567_O34_allones**.
- w1 README: at persisted w3 centers E77_0/10/11 the full 64×84 maps-only rank is also 64 ⇒ they additionally satisfy the general submersion criterion (generic Q≥4 on nonempty Zariski-open dense subset of their support strata); symmetric Krawczyk40 alone would only give real existence.
- w2 `symmetric_signed_search_phase6`: explicit rational symmetric M,M,C for **E77_10**, `M_rows` [[0,0,0,0,0,0,1],[0,1,1,0,1,0,0],[0,1,1,1,1,0,0],[0,1,0,0,0,1,-1]], `C_rows` [[1,1,-1/2,0,-1/2,0,0],[0,-1,-1/2,1,-1/2,1,0],[0,-2,-1,1,1,2,0],[0,1,-1/2,0,-1/2,0,0]]. I verified (M,M,C) gives exact D4 over Q; canonical E77_10 support swap01 invariant (outputs/w2_symmetric_E77_10_verify.txt). So E77_10 has explicit map + Krawczyk. w2 found none for other8 in this ansatz.
- Interpretation: Q(T)≥4 ⇒ every admissible H(T)≥4>θ; finite-tensor only, no Θ(C7) bound. No Q(T)=3, no Q~<θ.

### 6.2 Remaining certificate-less set 5 — numeric only

**E77_6, E77_13, E77_16, E77_28, F567_O34_allones.** w1 converged symmetric scan max rank39 for all five (E77_6 9/12 conv,13 9/12,16 11/12,28 8/12,F567 6/10; E77_24 max40). w3 refine rank40 NO PASS best residuals: E77_6 8.829e-6 (5 hits), E77_13 8.380e-7 (8 hits), E77_16 ~1.03e-5 (running), E77_28 2.09e-5, F567 2.09e-5; lead sym probe E77_6 max39,13 rank40 at high residual,16 max39. Numeric only; no rectangular r<40 certificate; no Q=3/no Q~<θ. w1 own E77_0 failed Krawczyk on its seed point — w5 notes early w1 log buggy/superseded; exact audits on w3 point accept; not a refutation.

### 6.3 w4 extended screen complete — 57 provisional flags all false alarms

`extend_screen_full.json`: 594 candidates, **57 flagged** (rms>1e-11, 2 low-budget starts; all alg_p3_*/alg_77_* prod_linear/poly_ijk on size7 blocking supports, nnz14 offdiag7, mod ranks7). `refine_all.json`: 55 refined entries all dropped; max best_rms 2.2022256011127802e-08, most ≤1e-12 (e.g. alg_77_0 6.6e-17, alg_p3_28 1.9e-15, alg_p3_16_prod_linear 2.17e-10); `refine_outliers.json` alg_77_29_poly_ijk→2.849e-16. No confirmed D4 failure, no Q=3 signal; flags are optimizer basin artifacts. `enum_blocking7` incomplete (~≥475 p3], no claim); no |O|=7 all-T theorem. Root PHASE5 bonus F2 slice: w5 `F2_slice_strata_evidence.json` exhaustive over 16384 F2 cyclic-tridiagonal 7×7 diag1 matrices, rank distribution {4:49,5:2226,6:9235,7:4874}, min4 ⇒ all-T Q_F2≥4 on size21 slice strata rel(0,±1). **VALID F2-ONLY structural statement; does NOT imply complex/real Q(T)≥4 or H(T)≥4 (no field lift).**

### 6.4 Pod E boundary counterexample at s=u1,n=3 — VALID (boundary)

Lead urgent cross-check. Definition: u1=1/(2cos(π/7)), W1=I+u1 Adj(C7), W=W1^{⊗3}, n=3; H={x∈F7³: x0+2x1+3x2=0}, p=1/49 on H.
My independent exact Q(u) arithmetic (u³=2u²+u−1): for every x∈F7³, Σ_{y∈H}u^{a(x,y)}/49 equals θ^{-3} exactly, with θ^{-3}=m=(-1/49)+(2/49)u+(4/49)u²; all 343 states match; |H|=49 distinct. θ^{-1}=(1+2u)/7; m float=0.02738429342151753.
Global minimizer: W1 eigenvalues min 7.20e-17 (zero) max 2.109916 ⇒ W1 PSD, W=W1^{⊗3} PSD. Wp=m1 for all states + p≥0 is KKT for the quadratic pᵀWp on the simplex ⇒ global minimizer (Wp residual1.04e-17).
TRMI fails: H=ln49=3.8918202981; Δ=(H+ln m)/3=0.09801154512348405; Iq=3.147748615734456; **nΔ/Iq=0.09341109194701237 <1/8=0.125** (8Δ<Iq/n, margin −0.0315889).
RENYI(3/2) fails: Et=pᵀ(W1^{1.5})^{⊗3}p=0.023292227337196; D32=3.2740858587354964; **8nΔ/D32=0.7184530841448684 <1** (8Δ<D32/n).
Collision/entropy floors fail: qx=(p·p)/m=0.7452506789629328 > θ^{-3/8}=0.6378046665213725; Δ=0.0980115<lnθ/8=0.1499077359475; H=3.89182<(9/8)3lnθ=4.04750887. Matches `71_face_counterexample_exact.txt` numbers. Receipts outputs/pod_e_boundary_counterexample_verify.txt/.json.
**Scope:** s=u1 only (W1 singular PSD boundary). For s>u1 W1 indefinite; no s>u1 counterexample established/claimed by me; not an all-n theorem; does not itself yield strict Θ(C7) upper. It refutes TRMI(1/8)/RENYI(3/2) at the boundary stationary class and is an important correction to any s≥u1/all-stationary proof assumption. Valid counterexample at boundary.

### 6.5 Spot checks

- Pod A G_p: Phase-4 block-identity lemma proof valid; Phase-5 B(p)=2^{p−1}(5+2^p) carried (not independently reproved); p*=.1238182048518635; p<p* and G_p≥H_f open; no subtheta matrix. Pod A phase6 top-k product conjecture tests: w1 d2/d3 minP=1.0; w2 general d1,d2 min product1; lead d2 real/complex min P_top7=1.0 below1 false; w3 families d2–4 done no violation reported; numerically supported, no counterexample, not proof; conjecture open.
- Pod L α(Q_H²)∈[21,22] carried; phase5 tested75 orbits size22 lifts UNSAT but incomplete ⇒ not proof α=21; no22-set; phase6 L not independently audited.
- Pod S H3: carried prior C≤5/4 claim not rigorous (ρ₂(Q)≤4.0066 numeric SDP residual, not exact PSD); exact disjunction ρ₂(Q)≥4.09878 OR H3 C≤5/4 fails; universal C≥5/4 from C5²; if ρ₂(Q)=4 then C≥21/16=1.3125; numerical C≥1.30820; size-dependent bound proved; universal finite H3 open. Not independently audited here. No complete proof.

### 6.6 Prior art / hygiene / bottom line

Q~ programme prior W1-TENSOR-03/stage11; tensor subrank/slice rank/flattening entropies classical; Q_H quotient prior cycle18 S18.1; F2/ρ₂ prior Lasserre-2; VBP prior external; no prior symmetric Krawczyk40 seals for these hard tensors found. Hygiene: w5 README finalized before E77_24 (remaining6→update5); w3 early README/summary stale statuses (updated JSON passes); w1 early E77_0 negative log buggy/superseded by corrected audit; many ResourceWarnings; w4 full screen complete, enum incomplete; lead stray phase5 npy removed; Pod T phase6 root docs absent at final poll (only brief; agents have README/submission). Corridor unchanged; no complete proof; all Q(T)≥4 results finite-tensor only. **Still no Q(T)=3 witness, no Q~<θ, no H<θ; remaining5 numeric only.**

### 6.7 Root PHASE6_RESULTS cross-check (15:34 ET)

Pod T `PHASE6_RESULTS.md`, `BLOCKER.md`, `LEDGER.md` appeared 15:33–15:34 and
match my independent findings: four new symmetric Krawczyk40 seals E77_0,
E77_10, E77_11, E77_24; remaining certificate-less set 5: E77_6, E77_13,
E77_16, E77_28, F567_O34_allones; no Q(T)=3, no Q~<θ, no H<θ. Root lists all
four accepted by Pod V (c7-v-w1) exact-rational audits with margins
≈2.82e-7(E77_0), 2.38e-7(E77_10), 7.67e-8(E77_11), 7.94e-8(E77_24) plus
w1/w5; my polled receipts: w5 exact audits for E77_0/10/11 ACCEPT (~1e-10),
w1 exact audits for all four ACCEPT (~1e-10), including E77_24
9.999801810966952e-11. I did not see a separate w5 E77_24 audit file or
c7-v-w1 phase6 file at my final poll; root's statements are consistent with
w1 exact audit + w3 certificate. Root also reports w1 full 64×84 rank64 at all
four centers; w2 exact symmetric rational E77_10 cert (I verified exact).
Root w4 section: 594 candidates processed, 57 flagged, 55 refined with 51/55
≤1e-11 and max RMS 2.202e-8; no confirmed D4 failure; matches my read.
Root says ALL nine remaining candidates have mode-swap symmetry; I verified
swap invariance for all via w5/w4 logs. Root no all-T beyond ≤6; F2 slice
over F2 only. Pod E boundary counterexample is my separate independent check
(not part of Pod T root).

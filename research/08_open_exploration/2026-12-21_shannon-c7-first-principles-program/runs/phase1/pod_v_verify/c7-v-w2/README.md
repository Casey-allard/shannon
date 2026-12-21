# c7-v-w2 — Phase 1 independent adversarial audit of Pod S (spectral-point / Lasserre-2 closure / corners)

| Field | Value |
| :--- | :--- |
| Worker | c7-v-w2 (Pod V, lead c7-pod-v); phase 1, shared task-57, timeline tree-6be26c8968d658d3 |
| Write scope | ONLY `runs/phase1/pod_v_verify/c7-v-w2/` (phase0 dir read-only; never edit other pods) |
| Target (read-only) | `runs/phase1/pod_s_spectral/` (written concurrently by Pod S) |
| Status | LIVE — phase-0 harness carried over; phase-1 Pod S scan running (see §5 log) |

Campaign root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` (paths below relative to it).

---

## 1. Phase-0 carry-over (what is already settled) and the program correction

Phase 0 (my ledger: `runs/phase0/pod_v_verify/c7-v-w2/submission.json`, 32 entries) found **0 solution claims**, corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`. Key carry-overs:

- **S0 weighted-C5 reduction is NOT A PROOF ROUTE (corrected by Pod V `PV-CORR-WC5-01`, `PHASE0_SYNTHESIS.md` §"Program-level correction", `DIAGNOSIS.md` lines 68–74).** The recorded Step-19 inequalities `Θ(C7)^5 ≥ Θ_w(H6)` and `Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)` put `Θ_w(P*)` on the **lower-bound** side; a strict `C(C5,P)<λ(C5,P)` is an independent open question and gives **no** `Θ(C7)<ϑ(C7)` bound without a new reduction. **Phase-1 watch item:** Pod S's `LEDGER.md`/`CALIBRATION.md` must carry the corrected label; any relapse to "weighted-pentagon gap ⇒ Θ(C7)<θ" is an OVERCLAIM.
- `phi_t` quadratic functional: fully REFUTED (L2 fails for t≠1; L3 fails at t=0.75 and at t=4/7 via `G=C5[K̄2]`, `φ(G)=4`, `φ(G²)≥20>16`).
- `F_2(G)=lim ρ₂(G^{⊠n})^{1/n}` closure theorem (w2) is **CONDITIONAL**: generic Fekete closure valid, but H2 (cohom-monotonicity of ρ₂) and H3 (constant-C strong-product submultiplicativity) OPEN. Forced lower bounds: `C ≥ √5/ρ₂(C5) = 1.118` from C5, and **`C ≥ ρ₂(C5²)/ρ₂(C5)² ≥ α(C5²)/4 = 5/4 = 1.25`** from C5²; n=1 needs C<1.1059, recorded n=4 level-2+ root 3.272087 needs C<1.0569 — incompatible. Only asymptotic `ρ₂(C7^n)^{1/n}` below `θ·(ρ₂(C5)/√5)^{1/n}` can work. This is the main live Pod S obligation in Phase 1.
- Refuted Phase-0 Pod S candidates: leaky theta corner `C_ε` (over-kills C5), angle-threshold corner `C_t` (C3 fails; C5 gate), power-projection corner, Rényi corner entropy, noncommutative Haemers rank (collapses to H_f=7/2), matrix-norm fitting (trivial n or nonmultiplicative), PSD box as spectral point (nonmultiplicative 10>9), pinned `min(F_θ,F_Hf)` (L6b).
- Valid Phase-0 fragments: w5 exact calibration (θ(C5)=√5, G27 α=6/ϑ=9/rank-7 fitting, θ(C7) cubic bracket, α ladder, W32.3), w3 λ anchors, w1 04 dual-λ, w2 window/pullback-LP negative screens, w4 collapse/dichotomy theorems and exact integer rank-10 sign-rank Gram.
- Open Phase-0 conditionals: `F_2` (H2/H3), CB box-rank even-power law (`1+r_+(C7^{2k})≤11^k`), w3 entangled-test-state `B_n` collapse theorem (unproved; partial output).

## 2. Audit rubric (same laws as Phase 0, plus the new lemma)

Let `Abar` be the complement; `hom(A→B)` an adjacency-preserving map; `E_n` edgeless.

| Law | Statement | Test / falsifier |
| :--- | :--- | :--- |
| **L0** | total, finite, representation-independent, `F(K1)=1` | undefined/`≠1` → REFUTED/UNSUPPORTED |
| **L1** | `F(G) ≥ α(G)` for all `G`; testbench `C5:2, C7:3, C5²:5, C7²:10, G27:6`; spectral point also `F(E_n)=n`, `F(K_n)=1` | `F(G)<α(G)` → **REFUTED** |
| **L2** | **cohomomorphism order**: `hom(A→B) ⇒ F(Abar) ≤ F(Bbar)` (equivalently `G ≤_c H` iff `hom(Gbar→Hbar)` ⇒ `F(G)≤F(H)`). **Not** plain hom direction (fails for α: C5→K3, 2>1). | harness hom pairs (see phase0 `02_laws_harness.py`) |
| **L3** | `F(G⊠H) ≤ F(G)F(H)` for all `G,H`; hence `F(G^n)≤F(G)^n`, `Θ(G)≤F(G)` | testbench pairs/squares; α itself fails (C5²: 5>4) |
| **L3b** | `F(G⊔H)=F(G)+F(H)` for spectral points | harness |
| **L4** | rigorous evaluation `F(C7)<ϑ` (exact/rational dual/interval/written proof; not a float SDP alone) | float residual ≈1e-8 is not a proof |
| **L5** | all-`n` closure: a finite-level `UB_n` is **never** a Θ bound; only `L1+L3` all-n (or explicit all-`m` submultiplicative family) gives `Θ≤F` | `finite_level_theta_verdict()` |
| **L6** | spectral-point window/W32.3: `F(C5)∈[√5,5/2]`, `F(C7)F(C7bar)≥7`, `F(C7bar)≤min(F(C5),7/3)`; if `F(C7)<ϑ` then `F(C7bar)>7/F(C7)>ϑ(C7bar)=2.1099162641` | harness |
| **L6b** | complement-surplus consequence (valid for any L1+L3 functional): `F(C7)F(C7bar) ≥ F(C7⊠C7bar) ≥ α(C7⊠C7bar) ≥ 7`; so if `F≤ϑ` pointwise then `F(C7bar)≤ϑ(C7bar)=7/ϑ(C7)` forces `F(C7)≥ϑ(C7)`. Any strict window point needs `F(C7bar)>ϑ(C7bar)`; pointwise-min-below-θ candidates are dead. | e.g. pinned min, any `F≤θ` |
| **L7** | G27 gate: hard `F(G27)≥6`; quality `≤7` (dominates fractional Haemers); `>7` dominated not invalid | `F(G27)<6` → REFUTED |
| **L8** | prior-art dedup: Lovász θ, fractional clique cover/Haemers (3.5/7/2), O_p/α*→3.5, tracial Schatten→θ, Petz–Rényi→≥θ, Vrana log-convex interpolation→geometric mean≥θ, W-01 fractional-Haemers type refinement killed, Lasserre-2/θ-tight constant-degree SOS (`≥θ` or `≥3.2721` per record) | state exact reduction |

Verdict vocabulary (lead ledger compatible): `PROVED_FRAGMENT`, `VALID_FRAGMENT`, `CONDITIONAL`, `UNSUPPORTED`, `OVERCLAIM`, `REFUTED`, `PRIOR_ART`, `OPEN`, `NOT_A_CANDIDATE`.

**Phase-1 focus specifically:**
1. `F_2` Lasserre-2 closure: any proof of H2/H3; any all-`n` level-2 values `ρ₂(C7^n)^{1/n}`; any claimed `F_2(C7)<θ`. Needed for a real bound: **all-`n`** control of `ρ₂(C7^n)` (or a proved constant `C` plus an asymptotic value below `θ` at the rate above). Finite `n=1,2,3,4` values alone (even if each `<θ^n`) are NOT a Θ bound unless submultiplicativity is proved.
2. Any new corner/build: check C1–C4, C5 gate, G27, L1/L2/L3, window.
3. Any claimed proof of `Θ(C7)<θ` or new exact certificate: reproduce exactly; check all laws; if only conditional, say so explicitly.
4. Corrected S0 labelling; no relapse to "weighted-pentagon gap ⇒ Θ(C7)<θ".

## 3. Independent harness/scripts in this scope

Copied read-only from Phase 0 (`scripts/00`–`12` + poller) and extended:

| script | purpose |
| :--- | :--- |
| `00_exact_calibrations.py` | stdlib rigorous calibrations (C5,C7,G27,weighted C5,W32.3) — rerun in phase1 (`outputs/00_*`) |
| `01_milp_and_theta.py` | HiGHS MILP + CLARABEL θ/weighted θ |
| `02_laws_harness.py` | executable law harness + finite-level guard + selftest (passed in phase1) |
| `03_claim_scanner.py`, `04_snapshot_pod_s.py` | Pod S text triage + snapshot/hashes |
| `05`–`12` | phase-0 λ checks, φ_t probe, L3 searches, claim checks, submission builder, exact receipts |
| `20_lasserre2_indep.py` | **NEW phase-1** independent level-2 Lasserre bound `ρ₂(G)` (supports C5,C7,C5²,C7²,C5×C7,K2,K3,P3,C4,E2; `--count`); validates against w2's `ρ₂(C5)=2, ρ₂(C7)=3` |
| `21_verify_pod_s_phase1.py` | **NEW phase-1** claim-by-claim verification of Pod S phase-1 numbers/candidates (filled as content appears) |
| `22_build_submission_p1.py` | **NEW phase-1** builder for `submission.json` |
| `poll_pod_s.sh` | 15 s poller of `runs/phase1/pod_s_spectral/` → `outputs/pod_s_poll.log` |

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

## 4. Candidate ledger (phase 1)

Pod S phase-1 dir had 43 files at mid snapshot 18:34:11Z and ~80+ files at the end. **Final root docs appeared 13:47 EST and were audited** (`P1-FINAL-ROOT-DOCS-AUDIT`): `README.md`, `LEDGER.md` (P1–P21), `BLOCKER.md`, `PHASE1_RESULTS.md`, `POD_REPORT.md/json`, `ROSTER.json`, `lead/submission.md`, plus all worker README/submission files. No `OBJECT.md`/`CALIBRATION.md` at top level in phase 1 (README's listed deliverables do not include them). Machine-readable: `submission.json` (18 entries). Narrative: `submission.md`.

| id | object/claim | verdict |
| :--- | :--- | :--- |
| P1-RHO2-SUPERMULTIPLICATIVITY | lead: `rho_2(G⊠H)>=rho_2(G)rho_2(H)` | PROVED_FRAGMENT (proof audited; product moments checked; strict at C5²: 5>4) |
| P1-RHO2-EXACT-CERTIFICATES | w5: `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(C5^2)=5`, K_n/Kbar_n | PROVED_FRAGMENT (my independent exact Fraction dual/PSD/constraint verification + C5² sandwich) |
| P1-RHO2-CALIBRATION-BASICS | rho_2=alpha on all 208 graphs n<=6, structured to n=15, G27=6; plain/signed/pos coincide | VALID_FRAGMENT (numerical; independent rho_2 matches lead table to 1.1e-9) |
| P1-RHO2-C5SQ-C5XC7-TARGETS | w2 symmetry-reduced targets | VALID_FRAGMENT (C5² exact 5; C5×C7 alpha=7, SCS 6.999997≈7 numeric only) |
| P1-RHO2-C7SQ-VALUE | w3: certified bracket rho₂(C7²)∈[10.006281876,10.014761949] | VALID_FRAGMENT (α=10, θ²=11.0069; w3 SCS 10.01708 above certified UB → inaccurate, not certified) |
| P1-W3-ASYMPTOTICS | w3 root data → θ; Bucket-27 scope check | VALID_FRAGMENT (roots 3, [3.16327,3.16461], [3.24127,3.24322], [3.27440,3.28680]; deficits halve; Aitken 3.31809>θ; Bucket-27 applies to weaker Terwilliger, not automatically rho₂) |
| P1-H2-COHOM-MONOTONICITY | w1: H2 proved by pushforward | PROVED_FRAGMENT (full proof w1 submission §3; my algebra audit confirms; 28,594 pairs n<=6 + structured 0 genuine violations; lead's 1 "violation" = solver error rho_2(K1,5)=4.999949<alpha=5; my CLARABEL 5.00000002) |
| P1-H3-CONSTANT-SUBMULT | H3 `rho_2(G⊠H)<=C rho_2(G)rho_2(H)` | CONDITIONAL/OPEN; exact C>=5/4 (C5² binding), C>=7/6 (C5×C7), C>=10/9 (C7²) |
| P1-F2-CLOSURE-STATUS | `F_2=sup_n rho_2(C7^n)^{1/n}` strict? | CONDITIONAL; exists >=Theta via supermultiplicativity; no all-n value below theta; H3 open; prior Bucket-27 theta-tight citation (Bucket-44/A2(c) nuance) |
| P1-FIXED-LEVEL-CLOSURE-THEORY | w4 T1/T3/T4/T5 | PROVED_FRAGMENT (proofs valid; theta<10/3 rational cert) |
| P1-RHO-OC-ODD-CYCLE-THETA | w4 `rho_OC` | REFUTED (exact `rho_OC(C7)=3<Theta_lo`, `rho_OC(C7^n)=theta^n` n>=2, G27=9>7; closure rate theta) |
| P1-RHO-CLQ-CLIQUE-THETA | w4 `rho_clq` | REFUTED (equals theta on C5,C7,powers,G27) |
| P1-RHO-MIN-HYBRID | w4 `rho_min`, hybrid | REFUTED (T4 θ-tight; no new engine) |
| P1-VSC-CLOSURE-ANALYSIS | w4 VSC recompute | PRIOR_ART (values match record; roots 3,3.30707,3.31751; gaps shrink 46x; finite-level only) |
| P1-W5-CERTIFICATION-ANCHORS | w5 anchors/certs/table | VALID_FRAGMENT |
| P1-W5-AUDIT-RECHECKS | w5 rechecks | VALID_FRAGMENT (confirms artifact; flags w2 SCS under-estimates; lead injective-only pair count 13556 vs 28594) |
| P1-W1-GAP-SEARCH | w1 `rho_2>alpha` search | VALID_FRAGMENT (none found: exhaustive n<=6, named to 15, random n=7..10) |

### Key phase-1 receipts (paths in `outputs/`)

- `20_lasserre2_basics.txt`: my independent `rho_2` on 13 graphs matches lead `lead_rho2_basics.json` (max diff 1.1e-9); `20_lasserre2_C5xC5.txt`: independent SCS `rho_2(C5²)=4.9999125` (below α=5 → solver noise; exact value 5 via `alpha=theta=5` sandwich).
- `21_verify_pod_s_phase1.txt`: 19 checks, 0 failed. Includes K1,5 α=5 artifact proof; H3 lower bounds; w4 inequalities; VSC match.
- `22_verify_exact_rho2_certs.txt`: exact rational LDL-PSD + all dual constraints for C5 (Y00=2) and C7 (Y00=3) PASS; C5² sandwich.
- `submission.md` §3 gives the audited pushforward (H2) and product (supermultiplicativity) arguments and the F_2/H3 status.

### S0 / weighted-C5 correction — final root-doc audit

Phase-0 correction `PV-CORR-WC5-01`: weighted-C5 strict gap is NOT A PROOF ROUTE to `Theta(C7)<theta`. Final Pod S root docs (13:47) carry the corrected substance and **no relapse**:
- `LEDGER.md` P20: "Recorded `C(C5,P)<λ(C5,P)⇒Θ(C7)<θ` remains not established (Step-19 letters/Thm D2 point the other way); not addressed this phase." Status column: "OPEN/AUDIT, unaffected".
- `BLOCKER.md` D: "`C(C5,P)<λ(C5,P) ⇒ Θ(C7)<θ` not established as recorded ... remains open."
- `PHASE1_RESULTS.md` §6.4 / `POD_REPORT.md`: "weighted-C5 reduction audit remains (not addressed this phase)".
No phase-1 file revived weighted-C5 as an upper-bound route; no new weighted-C5 computation/claim. Minor wording note: the label is softer ("OPEN/AUDIT") than the Phase-0 explicit "NOT A PROOF ROUTE", but the mathematics is corrected; not an overclaim.

### Documentation / numerical issues found

1. Phase-1 prose cohom order reversed (`hom Hbar->Gbar`); w1 corrects to `G<=_c H iff hom(Gbar->Hbar)`; literal reversed order gives fake C7→C5 counterexample. 
2. Lead `h2_n6` exhaustive test uses injective maps only → 13556 pairs vs w1 28594 (non-injective allowed); w5 flags; both 0 genuine violations.
3. Solver values below exact α: lead `rho_2(K1,5)=4.999949<5` (sole reported H2 violation; artifact); w2 SCS `rho_2(C5^2)=4.99999992<5`, `rho_2(C5xC7)=6.99999727<7`; w1 SCS below α on Kbar5 etc.; w5 K4 SCS 0.99999929<1. Numerical error only.
4. w4 fixed-level θ-tightness is a prior Bucket-27 citation; **w3 flags (confirmed in my audit) Bucket-27's conditioning proof is for the weaker Terwilliger/k-point hierarchy θ_k, NOT automatically the stronger level-2 Lasserre ρ₂** (θ₃(C7²)=10.259283>ρ₂≈10.01); an extra lift (e.g. ρ₂(G)≥θ(G−N[v])) is unverified. Prior Bucket-44/A2(c) nuance too. Hence w4 `RHO_2 KILLED theta-tight` is an unsupported scope extension; F₂(C7)=θ is plausible evidence, not proved.
5. `rho_2(C7^2)`: w3 relays Stage-41 certified **signed** bracket [10.006281876,10.014761949] (plain rho_2 = Las_2^signed; w3 submission); w3's own symmetry SCS gave 10.0170797579 (optimal_inaccurate, 0.023% above certified UB -> not certified); w2 02b only reports rigorous bracket [10,11.0069] and no completed numeric. w3 supersedes w2 for the sharp bracket.
6. Some files read while being written (w3 outputs partial at 13:39; logs); final Pod S docs may supersede.
7. Final root docs present 13:47 EST and audited. **Wording overclaims**: README/POD_REPORT/LEDGER P5 assert `F_2` "is not a spectral point"/"not a valid spectral point"; PHASE1_RESULTS table says "NO as proved: needs exact strong-product multiplicativity/additivity". Proved: H2 monotone, normalization, supermultiplicativity, F_2 exists >=Theta. NOT proved: that F_2 is not a spectral point (exact multiplicativity and disjoint-union additivity are open; supermultiplicativity does not refute exact multiplicativity). Correct wording: "not proved to be a spectral point". README states `F_2 is θ-tight` unqualified while POD_REPORT/PHASE1_RESULTS correctly label it strong numerical evidence only. BLOCKER §6.1 asks whether H3 is equivalent to bounded d=θ/ρ₂; only sufficient R<=d(G)d(H) is proved. No effect on corridor: no strict all-n bound claimed.

## 5. Poll log

`outputs/pod_s_poll.log` (timestamped; first poller 13:10:35–13:40:35, second restarted 13:40:50 for 25 min). Phase-1 Pod S dir was empty at 13:10:35; first file `lead/scripts/rho2_sdp.py` at 13:11:28; then h2/h3 small, rho2 basics, w1–w5 directories, SUPERMULTIPLICATIVITY.md, w4 READMEs, exact certificates, etc.

# c7-v-w2 — Phase 1 submission: independent adversarial audit of Pod S

**Worker:** `c7-v-w2` (Pod V, lead `c7-pod-v`; shared `task-57`; timeline `tree-6be26c8968d658d3`).
**Target (read-only):** `runs/phase1/pod_s_spectral/` (written concurrently by Pod S; 43 files at mid snapshot 18:34:11Z, more read in place).
**Machine-readable ledger:** `submission.json` (15 audited entries; `audited_candidates` compatible with Pod V `build_ledger.py`).
**Phase-0 carry-over:** `runs/phase0/pod_v_verify/c7-v-w2/` (32 entries; 0 solution claims).

---

## 0. Bottom line

- **No complete proof of `Theta(C7) < theta(C7)` exists in Pod S phase 1; no new exact certificate for a strict upper bound; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= theta(C7)=3.3176672073940954`. **0 solution claims.**
- **New proved fragments (valid, independently checked):**
  1. **Supermultiplicativity of level-2 Lasserre** `rho_2(G boxtimes H) >= rho_2(G) rho_2(H)` (lead proof; audited line by line: product pseudo-distribution `rho(U)=mu(pi_G U) nu(pi_H U)`, Gram vectors `g_{pi_G(S)} tensor h_{pi_H(S)}`). Hence `F_2(G)=sup_n rho_2(G^n)^{1/n}` exists without H3 and `F_2>=Theta`.
  2. **H2 cohomomorphism monotonicity of rho_2** `G<=_c H => rho_2(G)<=rho_2(H)` by pushforward along a cohomomorphism (w1; proof via linear forms `F_h=sum_{g in phi^{-1}(h)} x_g`, `F_h^2=F_h`, `F_hF_{h'}=0` on edges; moment matrix `B M B^T>=0`; objective preserved). My independent audit of the pushforward algebra confirms it. Exhaustive/structured numerical tests agree.
  3. **Exact rational certificates**: `rho_2(C5)=2`, `rho_2(C7)=3` (rational dual PSD + dual constraints; primal rank-one), `rho_2(C5^2)=5` (level nesting `rho_2<=rho_1=theta=5` with `alpha=5`), `rho_2(K_n)=1`, `rho_2(Kbar_n)=n`. I independently verified the C5/C7 dual PSD and constraints with exact Fraction LDL (`scripts/22_verify_exact_rho2_certs.py`).
  4. **Structural closure theory (w4)**: (T1) `F_liminf(G)=liminf rho(G^n)^{1/n}>=Theta` for any `rho>=alpha` (no H2/H3 needed); (T3) relative-gap criterion (strictness needs an exponential absolute deficit `rho(C7^n)<=(c theta)^n` infinitely often); (T4) finite pointwise-min of theta-tight closures is theta-tight; (T5) local redundancy theorem: for `C7^n`, `n>=2`, every permutation-invariant convex relaxation `STAB<=R<=TH` with value `<=theta^n` has uniform optimizer density `<= (theta/7)^2<1/3`, so all odd-cycle and clique inequalities are redundant on powers.
- **Conditional/open:** `F_2` remains **CONDITIONAL/OPEN** — H3 (upper constant-C submultiplicativity) is OPEN; even H2+supermultiplicativity only give a valid all-n upper bound `F_2>=Theta`, not a strict value below theta. Finite evidence: `rho_2(C7)=3` exact, `rho_2(C7^2)` in certified bracket [10.006281876,10.014761949], `rho_2(C7^2)` is now in the relayed certified bracket [10.006281876, 10.014761949] (root [3.163270756,3.164610869]; alpha=10, theta^2=11.0069; Bucket-27 theta_3(C7^2)=10.259283); recorded `Las_2^+` C7^n roots (n=1..4) ~3, ~3.163, ~3.240, ~3.278 rise toward theta with deficits 0.318,0.154,0.078,0.039 (ratios ~0.48,0.51,0.50), Aitken(n=2..4) 3.31809 slightly above theta, geometric fit ratio 0.4993 — no exponential absolute deficit. w4 cites **prior Bucket-27** fixed-level theta-tightness to conclude `F_2(C7)=theta`; **w3 explicitly flags (and my audit confirms) that Bucket-27's conditioning proof is stated for the weaker Terwilliger/k-point hierarchy theta_k, not automatically for the stronger level-2 Lasserre rho_2; an extra conditioning lift (e.g. rho_2(G)>=theta(G-N[v])) is unverified.** Prior Bucket-44/A2(c) records the coupled S3 theta_3 ratio->1 as undecided (root limit theta proved via beta lift for theta_3). So w4's RHO_2 'killed theta-tight independently of H2/H3' is an unsupported scope extension; `F_2(C7)=theta` is a plausible prior-art expectation, not proved.
- **Killed / refuted:** w4's new relaxations `rho_OC` (odd-cycle-closed theta body) and `rho_clq` are exactly `theta`-tight on powers (`rho_OC(C7)=3`, `rho_OC(C7^n)=theta^n` for all `n>=2`; `rho_clq=theta`), pointwise mins/hybrids are dead (T4), VSC remains prior finite-level only (roots 3, 3.30707, 3.31751; gaps shrink 46x; no exponential deficit), w3 plain/signed/pos variants coincide on small graphs, w1 found no graph with `rho_2>alpha`.
- **Corrections to phase-1 prose:** the cohomomorphism order is `G<=_c H iff hom(Gbar->Hbar)` (w1 caught that the phase-1 assignment parenthetical `hom Hbar->Gbar` is reversed; under the reversed order `C7->C5` is a fake counterexample).
- **Numerical caveat found:** solver values can fall **below the exact lower bound alpha** (lead's H2 run: `rho_2(K1,5)=4.999949 < alpha=5`, the sole reported H2 "violation", a solver artifact; w2 SCS: `rho_2(C5^2)=4.99999992<5`, `rho_2(C5xC7)=6.9999973<7`). These are solver errors, not violations; exact/sandwich arguments give the true values. My independent CLARABEL `rho_2(K1,5)=5.00000002` (`>=5`).

## 1. Method (sharing no code with Pod S)

- Reused phase-0 harness in this scope: `00_exact_calibrations.py` (rigorous Fraction intervals; rerun: C5=2, C7=3, G27 theta=9 etc.), `02_laws_harness.py` selftest PASS, `03_claim_scanner.py`, `04_snapshot_pod_s.py`.
- **NEW `20_lasserre2_indep.py`**: independent level-2 Lasserre `rho_2` SDP (basis independent subsets `|S|<=2`, moments `|U|<=4`, vectorized sparse moment-matrix equality). Validated against Pod S lead/w1/w2/w3 on 13+ small graphs (max diff 1.1e-9). Computed independent `rho_2(C5^2)` (SCS 4.9999125, within solver noise of exact 5) and `rho_2(K1,5)` (CLARABEL 5.00000002).
- **NEW `21_verify_pod_s_phase1.py`**: 19 checks, 0 failed — lead basics match; H2 sole "violation" is solver artifact; H3 small ratios; C5² sandwich/level1=theta; w4 theta/odd-cycle/clique inequalities; VSC recompute matches record; w1 table passes.
- **NEW `22_verify_exact_rho2_certs.py`**: exact Fraction verification of w5's rational dual certificates (C5 11x11, C7 22x22: symmetry, exact PSD via rational LDL with pivoting, all dual constraints `<Y,A_U>=-c_U`, `Y00=2/3`, primal rank-one) → PASS.
- **NEW `23_build_submission_p1.py`**: builds `submission.json`.
- Recorded runs: `outputs/00_*`, `02_*`, `20_*`, `21_*`, `22_*`, snapshots, poller log.

## 2. Verdict ledger (see `submission.json` for files/checks per entry)

| id | object/claim | verdict | decisive evidence |
| :--- | :--- | :--- | :--- |
| P1-RHO2-SUPERMULTIPLICATIVITY | lead theorem `rho_2(G⊠H)>=rho_2(G)rho_2(H)` | PROVED_FRAGMENT | proof audited valid; product moments PSD/objective numeric (P3xP4, P4xP4, C5xP3, C5xC5, C5xE2); exact strictness at C5² (5>4) |
| P1-RHO2-EXACT-CERTIFICATES | `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(C5^2)=5`, K_n/Kbar_n | PROVED_FRAGMENT | my exact Fraction re-verification of dual PSD+constraints and primal; C5² sandwich |
| P1-RHO2-CALIBRATION-BASICS | `rho_2=alpha` on 208 graphs n<=6, structured to 15 verts, G27=6, plain/signed/pos coincide | VALID_FRAGMENT | independent rho_2 matches lead 13-graph table (1.1e-9); w1/w3/w5 tables agree; numerical only |
| P1-RHO2-C5SQ-C5XC7-TARGETS | w2 symmetry-reduced SDP targets | VALID_FRAGMENT | C5² exact 5 via α=θ=5; C5×C7 α=7 exact (MILP), SCS 6.99999727≈7 numeric (not certified) |
| P1-RHO2-C7SQ-VALUE | w3: certified bracket rho₂(C7²)∈[10.006281876,10.014761949] | VALID_FRAGMENT | relayed Stage-41 certified primal/dual bracket; α=10, θ²=11.0069; w3 SCS 10.01708 is above certified UB (inaccurate, not certified) |
| P1-W3-ASYMPTOTICS | w3: root data → θ, no exponential deficit; Bucket-27 scope check | VALID_FRAGMENT | signed/plain roots 3, [3.16327,3.16461], [3.24127,3.24322], [3.27440,3.28680]; deficits halve; Aitken 3.31809>θ; w3 explicitly says Bucket-27 does not automatically cover rho₂ |
| P1-H2-COHOM-MONOTONICITY | `rho_2` cohom-monotone (H2) | PROVED_FRAGMENT | w1 pushforward proof (sketch in README/summary; my independent algebra audit confirms); 28,594 pairs n<=6 & structured tests 0 genuine violations; lead's 1 "violation" is solver artifact (K1,5 α=5) |
| P1-H3-CONSTANT-SUBMULT | H3 `rho_2(G⊠H)<=C rho_2(G)rho_2(H)` | CONDITIONAL | OPEN; no proof; ratios ≥1 (supermultiplicativity); exact lower bounds C>=5/4 (C5² binding), C>=7/6 (C5×C7), C>=10/9 (C7²); small-product ratios ~1 |
| P1-F2-CLOSURE-STATUS | `F_2=sup_n rho_2(C7^n)^{1/n}` as strict upper bound | CONDITIONAL | exists & >=Theta (supermult Fekete); no all-n value below theta; H3 open; prior Bucket-27 theta-tight citation (with Bucket-44/A2(c) nuance); no finite-level exponential deficit |
| P1-FIXED-LEVEL-CLOSURE-THEORY | w4 T1/T3/T4/T5 | PROVED_FRAGMENT | proofs audited valid; theta<10/3 rational certificate; exact inequalities checked |
| P1-RHO-OC-ODD-CYCLE-THETA | w4 `rho_OC` | REFUTED | exact `rho_OC(C7)=3<Theta_lo`, `rho_OC(C7^n)=theta^n` n>=2, `rho_OC(G27)=9>7`; closure rate theta; L3 fails (value below Theta_lo) |
| P1-RHO-CLQ-CLIQUE-THETA | w4 `rho_clq` | REFUTED | equals theta on C5,C7,C5²,C7²,G27,powers (uniform theta point feasible: (2θ/7)^n<1) |
| P1-RHO-MIN-HYBRID | w4 `rho_min`, `min(rho_OC,H_f)` | REFUTED | T4 finite-min theorem; hybrid θ-tight on powers; no new engine |
| P1-VSC-CLOSURE-ANALYSIS | w4 VSC recompute | PRIOR_ART | values match record (2,3,5,10.93672207); roots 3,3.30707,3.31751; gaps shrink 46x; finite-level only; no closure proof |
| P1-W5-CERTIFICATION-ANCHORS | w5 anchors/certificates/table checks | VALID_FRAGMENT | exact certs independently verified; solver primal/dual receipts; table checks pass tol 1e-4 |
| P1-W5-AUDIT-RECHECKS | w5 H2 artifact recheck, reproduce findings | VALID_FRAGMENT | confirms E5→K1,5 artifact; flags w2 SCS under-estimates; flags lead injective-only pair count |
| P1-W1-GAP-SEARCH | w1 search `rho_2>alpha` | VALID_FRAGMENT | none found (random n=7..10, structured to n=15, exhaustive n<=6 all equal alpha) |
| P1-FINAL-ROOT-DOCS-AUDIT | final root docs (README, LEDGER P1–P21, BLOCKER, PHASE1_RESULTS, POD_REPORT) | VALID_FRAGMENT | S0 corrected substance carried, no relapse; results consistent with worker receipts; wording overclaims flagged (F₂ not-a-spectral-point unproved; README θ-tight unqualified; d-bounded 'equivalent') |

## 3. Key exact findings and receipts

### 3.1 Supermultiplicativity proof (lead) — valid
Extension by zero rows (`mu(U)=0` for edge-containing U) gives PSD `\tilde M^mu` on all subsets |S|<=2. For a cohomomorphism/product, `rho(U)=mu(pi_G U) nu(pi_H U)`; if U contains an adjacent pair `(u,v),(u',v')` then `u~u'` or (`u=u'` and `v~v'`), forcing an edge in a projection → rho(U)=0. Gram vectors `z_S=g_{pi_G(S)} ⊗ h_{pi_H(S)}` give `<z_S,z_T>=mu(pi_G(S∪T))nu(pi_H(S∪T))=rho(S∪T)` (holds also when projections contain edges: both sides 0, since g/h zero for edge rows). Objective `sum_{(u,v)}rho({(u,v)})=(sum_u mu_u)(sum_v nu_v)`. No gap found. Strictness at C5²: exact `rho_2(C5^2)=5 > 4=rho_2(C5)^2`.

### 3.2 H2 pushforward proof (w1) — valid after audit
For cohomomorphism `phi: G→H` (non-adjacent distinct map to non-adjacent distinct), fibers `phi^{-1}(h)` are cliques in G. Set `F_h=sum_{g in fiber h} x_g` in the degree-4 moment algebra (`x_g^2=x_g`, `x_g x_{g'}=0` on edges): `F_h^2=F_h` (cross terms within a clique fiber vanish) and `F_h F_{h'}=0` when `h~h'` in H (any `g∈fib h`, `g'∈fib h'` are distinct and not non-adjacent in G, by contrapositive of the cohomomorphism property, so adjacent in G → product 0). Define `nu(U)=mu(prod_{h∈U} F_h)` for |U|<=4; then nu(empty)=1; moment matrix N = B M_mu B^T (B rows = coefficient vectors of `prod_{h∈S}F_h` in the degree≤2 basis) is PSD; objective `sum_h nu({h})=sum_g mu({g})=rho_2(G)`. Hence `rho_2(G)<=rho_2(H)`. Valid.

### 3.3 Exact rational certificates (w5; independently re-verified)
`C5`: Y 11x11 symmetric, exact LDL-PSD, 10 dual constraints exact (`<Y,A_U>=-c_U`), `Y00=2`, rank-one primal from independent set {0,2} objective 2 → `rho_2(C5)=2`. `C7`: Y 22x22 symmetric, exact LDL-PSD, 28 dual constraints exact, `Y00=3`, primal {0,2,4} objective 3 → `rho_2(C7)=3`. `C5^2`: `alpha=5` (my exact B&B) `= theta(C5^2)=5`; level nesting `rho_2<=rho_1=theta` gives `rho_2(C5^2)=5`. K_n=1, Kbar_n=n exact proofs in w5 JSON. My independent `rho_2` numerics: C5 2.000000034, C7 2.999999996, C5² SCS 4.9999125 (below α → solver noise; exact value 5), K1,5 CLARABEL 5.00000002.

### 3.4 H2 test artifact and pair-count discrepancy
Lead `h2_n6.json`: 13556 cohom pairs, one "violation" `G=E5 -> H=(6,5)=K1,5`: rho_G=5.000000007, rho_H=4.999949014. `K1,5` has independent set {1,2,3,4,5} ⇒ alpha=5 ⇒ `rho_2(H)>=5`; reported value <alpha is solver error (CLARABEL optimal_inaccurate). The cohom witness [1,2,3,4,5] maps E5 to the 5 leaves (valid). w1's independent exhaustive n<=6 run (non-injective cohomomorphisms allowed; lead's code used injective maps only) tests **28,594** pairs and reports **0 violations** (min margin -1.6e-7); w5 independently rechecked and confirms. Structured/random tests also 0; all tested graphs have `rho_2=alpha` to solver accuracy, so finite H2 tests are effectively alpha-monotonicity; the proof is the pushforward.

### 3.5 H3 and F_2 status
H3 (`rho_2(G⊠H)<=C rho_2(G)rho_2(H)`) is OPEN. Exact lower bounds on a universal C: `C>=rho_2(C5^2)/rho_2(C5)^2=5/4=1.25` (exact; binding), `C>=alpha(C5xC7)/(rho_2(C5)rho_2(C7))=7/6` (alpha(C5xC7)=7 exact MILP), `C>=alpha(C7^2)/rho_2(C7)^2=10/9`. Small products have ratio ~1 (115 pairs n<=4 max ratio 1.000000041). `F_2(G)=sup_n rho_2(G^n)^{1/n}` exists (supermultiplicative Fekete), `F_2>=Theta`; `F_2(C7)` is squeezed by recorded `Las_2^+` data: roots ~3 (n=1, exact rho_2(C7)=3), ~3.162 (n=2, alpha=10 lower; recorded Las_2^+ 10.001-10.011), ~3.24 (n=3, 33.97-34.03), ~3.27 (n=4, 114.63-116.38) vs theta=3.31767 — rising toward theta; deficits shrink ~0.32→0.155→0.079→0.046 (ratios ~0.49,0.51,0.58), consistent with F_2=theta, no exponential absolute deficit. w4 cites prior Bucket-27 (`rho_k(C7^n)/theta^n >=1-O(k(3/7)^n)->1`) to conclude `F_2(C7)=theta`; caveat: prior record Bucket-44/A2(c) flags the coupled `S3 theta_3` **ratio** as undecided, proves only the **root limit** theta via a constant-beta lift for `theta_3`; no `rho_2` lift is supplied in Pod S phase-1 files. So `F_2(C7)<theta` is unproved; `F_2(C7)=theta` is prior-art diagnostic, not independently proved here. Neither gives a solution.

### 3.6 w4 new closures and theory
- `rho_OC(G)=max{sum x: x∈TH(G), x(C)<=(|C|-1)/2 for every odd cycle C}`: exact `rho_OC(C5)=2`, `rho_OC(C7)=3`, `rho_OC(C7^n)=theta(C7)^n` for all n>=2 (upper: subset of TH; lower: uniform theta point density `(theta/7)^n<=(theta/7)^2<1/3` satisfies `Lc<=L/3<=(L-1)/2`), `rho_OC(C5^n)=sqrt5^n` n>=2, `rho_OC(G27)=9`. At n=1 value 3<Theta_lo, so `rho_OC` is not a Theta upper bound; tensor closure rate exactly theta; G27=9>7 fails quality gate. **REFUTED as strict candidate; valid exact negative result.**
- `rho_clq` (clique-closed theta body): `theta` on C5,C7,C5²,C7²,G27,powers because uniform theta density `(theta/7)^n` and clique size `<=2^n`, `(2theta/7)^n<1`; C5: `2sqrt5/5<1`. **Equals theta.**
- T5 local redundancy: `theta<10/3` certified via cubic `p(3)=-8, p(10/3)=13/27, p'>0`; `(theta/7)^2=0.22463<1/3`; all odd-cycle/clique cuts redundant on `C7^n`, n>=2 for any invariant relaxation `STAB<=R<=TH` with value<=theta^n. Valid.
- T4 finite pointwise min: valid; min of theta-tight closures theta-tight; hybrid `min(rho_OC,H_f)` has value `theta^n` for n>=2, 3 at n=1 → rate theta.
- VSC: my recompute check matches recorded values; roots 3, 3.3070715, 3.3175138; relative gaps 0.09575,0.006377,0.0001387 (46x shrink n2->n3); constant-c thresholds: c=3.30 fails n=2,3; c=sqrt(11) passes n=2 fails n=3; no exponential absolute deficit; finite-level only, **not a Theta bound**.

### 3.7 S0 weighted-C5 correction — final root-doc check (no relapse)
Phase-0 Pod V correction `PV-CORR-WC5-01`: weighted-C5 strict gap `C(C5,P)<lambda(C5,P)` is **NOT A PROOF ROUTE** to `Theta(C7)<theta` (Step-19 inequalities put `Theta_w(P*)` on the lower-bound side). Final Pod S root docs (13:47 EST) carry the corrected substance with **no relapse**:
- `LEDGER.md` P20: "Recorded `C(C5,P)<λ(C5,P)⇒Θ(C7)<θ` remains not established (Step-19 letters/Thm D2 point the other way); not addressed this phase." (status OPEN/AUDIT, unaffected).
- `BLOCKER.md` D: "`C(C5,P)<λ(C5,P) ⇒ Θ(C7)<θ` not established as recorded ... remains open."
- `PHASE1_RESULTS.md` §6.4 / `POD_REPORT.md`: weighted-C5 reduction audit remains (not addressed this phase).
No phase-1 file revived weighted-C5 as an upper-bound route; no new weighted-C5 computation/claim. Minor wording: the label is softer ("OPEN/AUDIT") than Phase-0's explicit "NOT A PROOF ROUTE", but the mathematics is corrected; not an overclaim.

## 4. Documentation defects / open audit notes

1. **Cohomomorphism order reversed in phase-1 prose** (w1 README §5, w1 summary direction_note): correct `G<=_c H iff hom(Gbar->Hbar)`; literal `hom(Hbar->Gbar)` would make `C7->C5` a fake counterexample (`rho_2(C7)=3>2=rho_2(C5)`). w1 tested the correct direction.
2. **Lead H2 exhaustive test used injective maps only** (`used[]` in h2_small.py): 13556 pairs vs w1's 28,594 (non-injective cohomomorphisms allowed). w1/w5 flag this. Both report no genuine violations.
3. **Solver values below exact alpha** (must not be read as violations): lead `rho_2(K1,5)=4.999949<5` (the sole reported H2 "violation"); w2 SCS `rho_2(C5^2)=4.99999992<5`, `rho_2(C5xC7)=6.99999727<7` (w5 flags); w1 SCS values below alpha on Kbar5 etc. (max err 5.96e-5); w5 table K4 SCS 0.99999929<1. Numerical solver error only.
4. **w4 fixed-level theta-tightness cited from prior Bucket-27**; prior record's later Bucket-44/A2(c) nuance: coupled S3 `theta_3` ratio→1 undecided, root limit theta proved via beta lift for theta_3; no `rho_2`-specific proof/lift in Pod S phase-1 files. Treat as PRIOR_ART diagnostic.
5. **`rho_2(C7^2)`**: w3 relays the Stage-41 certified **signed** bracket [10.006281876,10.014761949] (plain rho_2 = Las_2^signed). w3's own symmetry SCS gave 10.0170797579 (optimal_inaccurate; 0.023% ABOVE certified UB -> not certified). w2 `02b_target_c7sq.json` reports only rigorous bracket [10,11.0069] and no completed numeric; its invariant/Fourier SDP runs were killed at wrap-up (`w3 process_sample*.txt` are `sample` dumps of hung Python). w3 supersedes w2 for the sharp bracket.
6. **Some Pod S files were read while still being written** (e.g. w3 outputs JSON partial at 13:39; process samples); final values should be re-read in Pod S final docs.
7. **Final Pod S root docs appeared 13:47 EST and were audited** (`README.md`, `LEDGER.md` P1–P21, `BLOCKER.md`, `PHASE1_RESULTS.md`, `POD_REPORT.md/json`, `ROSTER.json`, `lead/submission.md`; no top-level `OBJECT.md`/`CALIBRATION.md` in phase 1). Root docs are honest overall (H2 proved, supermultiplicativity proved, H3 open, θ-tight labelled evidence, corridor unchanged, no unproved all-`n` bound).
8. **Wording overclaims in root docs** (no mathematical Θ bound claimed, but should be corrected in synthesis): (a) README/POD_REPORT/LEDGER P5 state `F_2` "is not a spectral point"/"not a valid spectral point" and PHASE1_RESULTS table "NO as proved" — what is proved is H2 monotonicity, normalization, supermultiplicativity, existence of `F_2>=Theta`; that `F_2` is NOT a spectral point is unproved (needs failure of exact strong-product multiplicativity or disjoint-union additivity; supermultiplicativity does not refute exact multiplicativity). Correct: "not proved to be a spectral point". (b) README says "`F_2` is θ-tight" unqualified; POD_REPORT says "θ-tight by strong numerical evidence" and PHASE1_RESULTS "not plausible ... evidence, not proof" — the qualified version is correct. (c) BLOCKER §6.1 asks whether H3 is "equivalent to d(G)=θ/ρ₂ bounded?" — only sufficient `R<=d(G)d(H)` is proved. (d) w4 closure_ledger RHO_2 "KILLED theta-tight independently of H2/H3" overreaches Bucket-27 scope; w3 explicitly says it covers the weaker Terwilliger hierarchy, not automatically ρ₂; final root LEDGER P16 appropriately downgrades to "KILLED as strict engine (evidence; prior theorem scope)". (e) w2 02b stale vs w3 on C7² bracket (see §4 item 5).

## 5. Files & reproduce

| file | purpose |
| :--- | :--- |
| `README.md` | phase-1 rubric, carry-over, poll log, ledger |
| `submission.json` | 15 audited entries + calibration refs |
| `submission.md` | this narrative |
| `scripts/00…12` | phase-0 harness carried into phase1 scope (re-run in phase1 outputs) |
| `scripts/20_lasserre2_indep.py` | independent level-2 Lasserre SDP (small graphs + C5²/K1,5 checks; `--count`) |
| `scripts/21_verify_pod_s_phase1.py` | 19 independent checks of Pod S phase-1 numbers/claims |
| `scripts/22_verify_exact_rho2_certs.py` | exact Fraction verification of w5 C5/C7 rational dual certificates + C5² sandwich |
| `scripts/23_build_submission_p1.py` | builds `submission.json` |
| `scripts/poll_pod_s.sh` | 15 s poller of phase1 pod_s_spectral → `outputs/pod_s_poll.log` |
| `outputs/20_*`, `21_*`, `22_*` | captured stdout/JSON receipts |
| `outputs/pod_s_snapshot_mid.json` (+ later final snapshot) | evidence snapshots/hashes |
| `outputs/03_claim_scan_*.json` | claim triage scans |

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

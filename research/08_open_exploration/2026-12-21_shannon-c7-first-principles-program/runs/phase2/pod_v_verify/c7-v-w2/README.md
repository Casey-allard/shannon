# c7-v-w2 — Phase 2 independent adversarial audit of Pod S (F_2 closure / Q_H theta-tightness / new closures)

| Field | Value |
| :--- | :--- |
| Worker | c7-v-w2 (Pod V, lead c7-pod-v); phase 2, shared task-63, timeline tree-6be26c8968d658d3 |
| Write scope | ONLY `runs/phase2/pod_v_verify/c7-v-w2/` (phase0/phase1 read-only; never edit other pods) |
| Target (read-only) | `runs/phase2/pod_s_spectral/` (may appear shortly after 13:51) AND any closure/spectral-point claims relevant to Q_H theta-tightness |
| Status | LIVE — phase-2 Pod S dir not present yet at 13:52:29; poller running; Q_H calibration done independently |

Campaign root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program`.

---

## 1. Phase-1 carry-over (settled; do not re-litigate)

- **No solution after Phase 1.** Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`; 0 solution claims.
- **PROVED (Phase-1 Pod S, audited in my `runs/phase1/pod_v_verify/c7-v-w2/`):**
  - H2: `ρ₂` is cohomomorphism-monotone (`G≤_cH ⇔ hom(Ḡ→H̄) ⇒ ρ₂(G)≤ρ₂(H)`) via degree-4 pseudo-distribution pushforward (w1 proof; I audited algebra; 28,594 pairs n≤6, 0 genuine violations).
  - `ρ₂` is **supermultiplicative**: `ρ₂(G⊠H) ≥ ρ₂(G)ρ₂(H)` (lead/w1/w2; proof audited). Hence `F₂(G)=sup_n ρ₂(G^n)^{1/n}` exists (supermultiplicative Fekete), `F₂ ≥ Θ`; `a_n` nondecreasing.
  - Exact rational certificates: `ρ₂(C5)=2`, `ρ₂(C7)=3`, `ρ₂(C5²)=5` (sandwich `α=5≤ρ₂≤ρ₁=θ=5`), `ρ₂(K_n)=1`, `ρ₂(K̄_n)=n`; independently re-verified via exact Fraction dual-PSD/constraints (my phase1 `22_verify_exact_rho2_certs.py`).
  - Closure theory (w4): `F_liminf(G)≥Θ` validity without H2/H3; relative-gap/exponential-absolute-deficit criterion; finite pointwise-min of θ-tight closures is θ-tight; local redundancy theorem (θ<10/3 ⇒ `(θ/7)²<1/3`; odd-cycle/clique cuts redundant on C7^n, n≥2 for invariant `STAB⊆R⊆TH`).
- **OPEN in Phase 1:**
  - **H3** `ρ₂(G⊠H)≤Cρ₂(G)ρ₂(H)`: C=1 false; exact forced `C≥5/4` (C5² binding), `≥7/6` (C5×C7), `≥10/9` (C7²; Stage-41 bracket sharpens to `R(C7,C7)∈[1.11181,1.11275]`); observed sup R=1.25; no proof, no unbounded sequence.
  - **F₂ asymptotics:** `a_n` for C7^n = 3, [3.1632708,3.1646109], [3.2412679,3.2432237], [3.2744019,3.2868001] (n=1..4, Stage-41 certified signed brackets relayed by w3); deficits halve; Aitken overshoots θ; **θ-tight by strong numerical evidence only, NOT proved; `<θ` not plausible; NOT proved =θ.**
  - Bucket-27 fixed-level θ-tightness is stated for the weaker Terwilliger/k-point hierarchy `θ_k` (θ₃(C7²)=10.259283>ρ₂(C7²)≈10.01), **not automatically for plain level-2 Lasserre ρ₂** (w3 scope caveat; w4's `RHO_2 KILLED theta-tight independently of H2/H3` was an overreach). F₂(C7)=θ remains a plausible prior-art expectation, unproved.
- **REFUTED / dead in Phase 1:** `ρ_OC` odd-cycle-closed theta body (exact `ρ_OC(C7)=3<Θ_lo`, `ρ_OC(C7^n)=θ^n` all n≥2, G27=9>7; closure rate θ), `ρ_clq` (=θ), pointwise min/hybrid (θ-tight), VSC closure (prior finite-level only: 2,3,5,10.93672207; roots 3,3.3070715,3.3175138; gaps shrink 46×; no exponential deficit); w1 found no graph with `ρ₂>α` up to n≤15 named/random n≤10 (C7² n=49 does have a gap).
- **Weighted-C5 S0:** corrected Phase-0 `PV-CORR-WC5-01` stands: `C(C5,P)<λ(C5,P) ⇒ Θ(C7)<θ` is **NOT A PROOF ROUTE** (Step-19 inequalities put `Θ_w(P*)` lower-bound side); Phase-1 Pod S LEDGER P20/BLOCKER D carried the corrected substance, no relapse; watch for relapse in Phase 2.
- **Wording overclaims to keep corrected:** F₂ is **not proved** to be a spectral point (exact strong-product multiplicativity and disjoint-union additivity open; supermultiplicativity does not refute exact multiplicativity); F₂ θ-tightness is evidence, not theorem; H3 is not "equivalent" to bounded `d=θ/ρ₂` (only sufficient `R≤d(G)d(H)`).

## 2. Phase-2 targets (from PHASE1_SYNTHESIS)

1. **Equality branch — the 49-vertex quotient `Q_H`.** Eight coset lines `H=<(1,b,c)>`, `bc≡±1 mod 7`, give quotient graphs `Q_H` on `Z7²` (normal Cayley, degree 26) with
   `θ(Q_H)=θ³/7=5.2167547527…`, `α(Q_H)=4`. **If any `Q_H` has `Θ(Q_H)=θ(Q_H)`, then `Θ(C7)=θ`.**
   Pod L Phase 1: eight generators `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`; greedy 16-set in `Q_H^⊠2` lifts to 784-word code in C7^6 (rate 3.036589).
   **My independent calibration (`scripts/30_qh_calibrate.py`, `outputs/30_qh_calibration.txt`):** all 8 Q_H have |S_H|=26, degree 26; Lovász theta SDP `5.216754757` matches `θ³/7=5.21675475274` to 4.3e-9; exact `α(Q_H)=4` (HiGHS MILP optimal for all 8); spectrum max 26; consistent with Pod L.
   **Audit laws for any Q_H claim:** `Θ(Q_H)=lim_n α(Q_H^n)^{1/n}`; lower bounds from explicit codes (`α(Q_H^n)^{1/n}`); an upper bound `Θ(Q_H)<θ(Q_H)` needs an all-n monotone/multiplicative functional evaluated on Q_H; `Θ(Q_H)=θ(Q_H)` needs a proved all-n family with `liminf α(Q_H^n)^{1/n} ≥ θ(Q_H)` (or equivalent). Finite `n=1` (α=4) or a finite code (`16^{1/2}=4` at n=2) is NOT enough; θ itself is only an upper bound (`Θ(Q_H)≤θ(Q_H)`), NOT equality. Also check whether any claimed upper bound `<θ(Q_H)` actually violates `Θ(Q_H)≥?` (e.g. must be ≥4 at least, ≥16^{1/2}=4, and ≥ any certified code rates; also ≥ Θ(C7)? Not necessarily directly). A spectral point/closure that is θ-tight on Q_H gives no strict bound; a new corner must pass C5/G27/window laws.

2. **Strict-upper / closure claims relevant to Q_H:** any new spectral point, corner, closure, H3-type argument, Lasserre-on-Q_H value, weighted-C5/type-adaptive claim, or all-n proof that could decide `Θ(Q_H)=θ(Q_H)` or give a strict Θ(C7) bound. Audit with the rubric below; reproduce exact claims; no finite-level number as a Θ bound.

## 3. Audit rubric (same as Phase 0/1; condensed)

Let `Abar` be complement; `hom(A→B)` adjacency-preserving; `E_n` edgeless.

| Law | Statement | Test / falsifier |
| :--- | :--- | :--- |
| **L0** | total, finite, representation-independent, `F(K1)=1` | undefined/`≠1` → REFUTED/UNSUPPORTED |
| **L1** | `F(G) ≥ α(G)`; testbench C5:2, C7:3, C5²:5, C7²:10, G27:6, **Q_H: α=4**; spectral point `F(E_n)=n`, `F(K_n)=1` | `F(G)<α(G)` → **REFUTED**; `F(Q_H)<4` impossible for a valid upper bound |
| **L2** | **cohomomorphism order**: `hom(A→B) ⇒ F(Abar)≤F(Bbar)` ⇔ (`G≤_cH ⇔ hom(Gbar→Hbar) ⇒ F(G)≤F(H)`). Plain hom direction is wrong for upper bounds. | harness hom pairs |
| **L3** | `F(G⊠H) ≤ F(G)F(H)` for all G,H (⇒ `F(G^n)≤F(G)^n`, `Θ≤F`); spectral point: equality + `⊔`-additivity | testbench pairs/squares; α fails (C5² 5>4); supermultiplicativity is opposite direction |
| **L4** | rigorous `F(C7)<θ` (or `F(Q_H)<θ(Q_H)`): exact/rational dual/interval/written proof; float solve alone insufficient | float residual ~1e-8 not proof |
| **L5** | all-n closure: finite-level `UB_n` NEVER a Θ bound; only all-n submultiplicative/limit theorem or all-n code family | `finite_level_theta_verdict`; Q_H: finite code rate ≠ capacity |
| **L6** | spectral-point window/W32.3: `F(C5)∈[√5,5/2]`, `F(C7)F(C7bar)≥7`, `F(C7bar)≤min(F(C5),7/3)`; strict `F(C7)<θ` forces `F(C7bar)>7/F(C7)>θ(C7bar)=2.1099162641` | harness |
| **L6b** | any L1+L3 functional: `F(C7)F(C7bar)≥7`; if `F≤θ` pointwise then `F(C7bar)≤7/θ` forces `F(C7)≥θ` (pointwise-min-below-θ dead) | pinned/min functionals |
| **L7** | G27: hard `F(G27)≥6`; quality `≤7`; Q_H analog: any valid upper bound must give `F(Q_H)≥4`; quality target `≤θ(Q_H)=5.216755`; if a claimed Θ(Q_H) upper bound is `<5.216755` it must still be ≥ all certified lower bounds on Θ(Q_H) | `F(Q_H)<4` → REFUTED; check against codes |
| **L8** | prior-art dedup: Lovász θ, fractional clique cover/Haemers (3.5/7/2), O_p/α*→3.5, tracial Schatten→θ, Petz–Rényi≥θ, Vrana interpolation→≥θ, W-01 type-refinement killed, Lasserre-2/θ-tight fixed-level (Bucket-27 scope caveat), Q_H as normal Cayley (θ via SDP/spectral LP; equality with Θ is the open question) | state exact reduction |

Verdict vocabulary (lead ledger): `PROVED_FRAGMENT`, `VALID_FRAGMENT`, `CONDITIONAL`, `UNSUPPORTED`, `OVERCLAIM`, `REFUTED`, `PRIOR_ART`, `OPEN`, `NOT_A_CANDIDATE`.

## 4. Scripts in this scope

| script | purpose |
| :--- | :--- |
| `00_exact_calibrations.py`, `02_laws_harness.py`, `03_claim_scanner.py`, `04_snapshot_pod_s.py`, `20_lasserre2_indep.py`, `22_verify_exact_rho2_certs.py` | carried from phase 0/1 (read-only copies; re-runnable here) |
| `poll_pod_s.sh` | 15 s poller of `runs/phase2/pod_s_spectral/` → `outputs/pod_s_poll.log` |
| `30_qh_calibrate.py` | **NEW phase-2**: independent construction + calibration of all 8 Q_H (|S|=26, degree 26, θ SDP vs θ³/7, α MILP, spectrum) |
| further `31+` scripts added as phase-2 Pod S content appears | independent reproductions of Q_H/closure/spectral claims |

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

## 5. Phase-2 candidate ledger (final)

Pod S phase-2 root docs present 14:13 EST: README, LEDGER Q1–Q24, BLOCKER B1–B5, PHASE2_RESULTS, POD_REPORT.md/json, ROSTER; 108 files at snapshot. Machine-readable: `submission.json` (13 entries, 10 doc issues). Narrative: `submission.md`.

| id | object/claim | verdict |
| :--- | :--- | :--- |
| P2-REFLEXIVE-MONOMIALS | lead/w2/w5 reflexive hom-density monomials | REFUTED (exact identity ⇒ f(C7)≥3.5 for F≤5; larger-F LP sub-θ points invalid on disconnected/random graphs + non-monotone) |
| P2-CLOSURE-OTHER-HYPOTHESES | target closure, catalysis, ordinary hom-density, operator norm | REFUTED |
| P2-ASYMMETRIC-CORNER-CLAMBDA | w4 C_λ | REFUTED (λ>0.7033054 for C7<θ vs λ≤1/2 K̄2/C3; W32.3 product kills) |
| P2-TENSOR-ROOT-CORNERS | w4 D_k^A/B | REFUTED as strict engine (value θ; axioms open) |
| P2-SINGLE-CORNER-RIGIDITY | w4 C5 corner enlargement | VALID_FRAGMENT (numerical) |
| P2-ESH-HIERARCHY | w3 ESH k=3,4,5 | VALID_FRAGMENT (C5,C7=α finite-level; C7² k3,4=θ²; k5 incomplete; no closure) |
| P2-INERTIA-BOUNDS | w3/w5 Cvetković | PRIOR_ART (B_n roots→7>θ) |
| P2-THETA-PRIME-TYPE-REFINEMENT | w1 F_{θ′} | CONDITIONAL (finite θ′<θ at H5(U); G27 fail; P1–P4 open; no C7) |
| P2-WEIGHTED-C5-VRANA-OBSTRUCTION | w1 weighted-C5 / W32.3 | VALID_FRAGMENT (S0 maintained) |
| P2-OTHER-BOUNDS-AND-PRIOR-ART | θ′, χ̄_f, H_f, Φ_box, G_p | PRIOR_ART |
| P2-W5-CERTIFICATIONS | w5 suite | VALID_FRAGMENT |
| P2-QH-THETA-TIGHTNESS-PODS | Q_H check + my calibration | NOT_A_CANDIDATE (no Pod S Q_H work; 8 Q_H: degree26, θ=5.216754757, α=4) |
| P2-FINAL-ROOT-DOCS-AUDIT | root docs | VALID_FRAGMENT (S0 ✓, F₂ wording ✓, no late overclaim; minor count/LP-exactness wording) |

### Key exact receipts (this scope)

- `outputs/30_qh_calibration.txt`: 8 Q_H |S|=26, degree 26, θ_SDP 5.216754757 vs θ³/7=5.21675475274 (diff 4.3e-9), α=4 MILP optimal.
- `outputs/31_reflexive_lp_check.txt`: independent lead-9F LP f(C7)=3.5, e same; dual active C6/edgeless.
- `outputs/32_reflexive_extended_check.txt`: all 31 connected F≤5 from scratch; exact identity hom(F,C7)/7=hom(F,C6)/6 for all 31; LP f(C7)=3.5; exact proof f(C7)≥3·7/6=3.5 for monomials valid on C6 and edgeless.
- `outputs/33_theta_prime_type5.txt`: full 120×120 SCS θ=29.99999220, θ′=29.00183860 on H5(U); separation ≈0.998 confirms w1 finite-level θ′<θ.
- `outputs/pod_s_poll.log`: poller (w5 files at 13:54; root docs 14:13). `outputs/pod_s_snapshot_mid.json`/`final.json`.

### Q_H / S0 / F₂ checks
- **Q_H:** grep `Q_H|QH|quotient|coset` in Pod S phase-2 = 0 hits; no Pod S Q_H contribution; calibration above only.
- **S0 weighted-C5:** compliant, no relapse (BLOCKER B4, PHASE2_RESULTS §4/§9.4, w1 §1.3: reduction remains broken/not established; no C7 conclusion).
- **F₂ wording:** root docs avoid Phase-1 overclaims; only "θ-tight rho2 closure"/"numerically θ-tight" as focus/evidence; no spectral-point or θ-tight theorem claim.

### Documentation issues (minor; not overclaims)
1. Root docs "all 38 connected F≤5": wrong count — 31 connected F≤5; 38 = 31 + C6,C7,C8,C9,P6,P7,P8.
2. Root docs/w5 call LP 3.5 numerical not exact; for F≤5 the exact identity makes the bound exact (my 32 + w2).
3. w3 θ(C7²)=11.006930759 is 1.5e-5 above exact θ²=11.006915699 (optimal_inaccurate); ESH probes closer; w5 flags.
4. w1 03c n=7 α row time-limited (α=67 status 1) not exact; w5 flags.
5. Lead notes complement-density normalization slip 0.2/0.32 → correct 2/5,16/25 (w5; root docs corrected).
6. w2 extended LP sub-θ points sqrt10/Θ_lo invalid on disconnected graphs (w5 exact counterexamples) and random connected graphs/monotonicity (w2).
7. ESH k=5 C7² not completed (5061 orbits).

## 6. Poll log

`outputs/pod_s_poll.log`. Phase-2 Pod S dir did not exist 13:51:50–13:53:23; dirs appeared 13:53:59; first file `lead/PHASE2_LEAD_NOTES.md` 13:54:38; worker outputs/READMEs 13:56–14:12; root PHASE2_RESULTS 14:13:06; full root docs incl POD_REPORT 14:13:47; final snapshot `outputs/pod_s_snapshot_final.json` (108 files).

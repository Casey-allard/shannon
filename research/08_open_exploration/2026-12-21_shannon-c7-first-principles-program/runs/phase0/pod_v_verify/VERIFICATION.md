# VERIFICATION — Pod V reproducible harness, receipts, and adversarial verdicts

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Pod:** `pod_v_verify` (lead `c7-pod-v`, workers `c7-v-w1` … `c7-v-w5`; total 6)
**Timeline:** tree-6be26c8968d658d3 · shared task-51 (`solve-pod-v`)
**Date:** 2026-12-21 (phase 0). All Pod V deliverables are under `runs/phase0/pod_v_verify/`.
**Scope discipline:** other pods were read-only; no git, no installs, no protected/old paths, no `__pycache__`; every Python run used
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Machine-readable companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `ROSTER.json`.
All 95 ledger entries are individually keyed to evidence paths in `CLAIM_LEDGER.md`.

---

## 1. Executive verification verdict

1. **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
   **No complete solution (strict branch, equality branch, or collapse theorem) was produced or accepted.**
   `summary.solution_claims = 0` in the ledger. No finite-level number is promoted to a `Theta` bound.
2. **Ledger:** **100 claim entries** — 11 lead-curated syntheses/exact receipts/correction entries + 89 worker-audited candidates
   (w2 = 32 on Pod S, w3 = 13 on Pod T, w4 = 21 on Pod L + Pod E, w5 = 23 on Pod A).
   Canonical classes: `PROVED_FRAGMENT=18`, `VALID_FRAGMENT=23`, `CONDITIONAL=20`, `PRIOR_ART=15`,
   `REFUTED=14`, `OVERCLAIM=8`, `MIXED=2` (raw per-worker wording preserved verbatim in the ledger and in each `c7-v-w*/submission.json`).
3. **No new strict upper bound below `vartheta(C7)` and no new verified lower record above the prior checkpoint.**
   Exact small certifications (alpha(C7^2)=10, G27 alpha=6/vartheta=9/rank-7 bound, exact theta brackets, floor(theta^d))
   were independently reproduced and agree with the record.
4. **Five genuinely live fragments survived adversarial audit** (all conditional, none a Theta solution):
   - **G_p (Pod A w4, new):** Schatten-p block-representation functional. Normalization + strong-product submultiplicativity are proved exactly; no strict sub-theta value (best explicit C7 upper 3.5489 at p=.02 from the clique-partition matrix 3.5*2^p; earlier w2 block 3.5680; p->0 gives H_f=3.5). No archive duplicate found; closest prior W25.3/O_p/fractional Haemers.
   - **Theta_box (Pod A lead):** capacity closure `liminf_n (1+r_+(C7^{boxtimes n}))^{1/n} >= Theta(C7)`; finite n=2 beat `sqrt(11)=3.3166247904<theta` is prior Track H and NOT multiplicative; needs power law `r_+(C7^{2k})<=11^k-1` along a subsequence.
   - **F_2 (Pod S w2):** Lasserre-2 tensor-power closure; generic closure theorem is valid, but H2 cohom-monotonicity and H3 constant-C submultiplicativity are unproved. C5^2 forces `C>=5/4=1.25`, while `n=4` needs `C<1.0569`; only asymptotic `rho_2(C7^n)^{1/n}<theta^n` can work.
   - **Q~ on sound pattern-fitting tensors (Pod T):** the only unsealed tensor functional; structural narrowing proved (>=21 nonzero off-diagonal P3 triples => monomial `<4>` degeneration => H>=4); escape locus is sparse (<=20 nonzero off-diagonal triples); no `Q~(T)<theta` or `>=3.5` bound known. Three inclusion-maximal 77-support sound families exist at order 3, so a P3-only search misses them.
   - **Entropy global-minimizer candidates EOH(9/20,1/2) / TRMI(1/8) (Pod E) and VBP / L* (Pod L):** finite and conditional only; EOH fails at exact strict local KKT minimizers; mixed-LM envelope is an equivalent reformulation; VBP's L* is the equality-branch restatement, with valid Perron/renormalization no-go fragments.
5. **Programme-level diagnosis correction (PV-CORR-WC5-01; root request, audited from primary lines):** the inherited Step-19/Step-21 claim that a strict weighted-C5 gap `C(C5,P)<lambda(C5,P)` implies `Theta(C7)<theta(C7)` is **reversed / not established**. Primary Step-19 lines: `STEP19_BLACKBOARD_SYNTHESIS.md:56` `Theta(C7)^5 >= Theta_w(H6)` (lower bound on Theta(C7)); `:132-133` (and `r3_dual_prover.md:53-54`) `Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)` (weighted-pentagon objects only). The wrong direction appears at `STEP21_SYNTHESIS.md:77,91` (Bridge A `:89-93`), `spectral_synth/README.md:120`, `2026-12-18_weighted-c5-type-adaptive/README.md:103`, and original campaign DIAGNOSIS lines 68-70 (root corrected 13:06). A strict weighted-C5 gap yields only a spectral point separating the weighted blow-up `C5[q]` from theta, NOT a C7 upper bound; the weighted-pentagon gap remains an independent open question (possible lower-bound/C23 route via D2(a)). Pod S S0 and Pod E weighted-C5 corner track must be relabelled **not-a-proof-route**; Pod E TRMI(1/8), EOH(9/20,1/2) and C1/SP/G2 calibrations are **unaffected**. Exact-line receipt: `lead/outputs/weighted_c5_reduction_audit.md`/`.json`.
6. **Root failure causes** are classified in §7: calibration over-kill / wrong law direction, finite-level-only non-submultiplicativity, collapse to closed families, false analytic steps or missing hypotheses, integer/floor obstruction, absent all-n lift, and programme-level diagnosis error.
7. **Pod document status at final snapshot (13:08 EST):** **all five pods delivered complete root sets** (OBJECT/CALIBRATION/BLOCKER/LEDGER/ROSTER/POD_REPORT) by 13:07:32. Pod T's POD_REPORT/ROSTER and Pod E's root docs landed at 13:02–13:03; Pod S's OBJECT/BLOCKER/POD_REPORT and Pod A's POD_REPORT landed at 13:06–13:07, after the w2/w3/w4 worker final polls. Lead spot-checked the late headlines (no corridor movement, consistent with worker audits); the late Pod S POD_REPORT/LEDGER carry the weighted-C5 correction, while Pod S CALIBRATION.md:52-54 remained stale at 13:08 and campaign PLAN.md lines 33-35,49-52 still need relabel. No missing root docs remain.

---

## 2. Environment and reproducibility

| Item | Value |
| :--- | :--- |
| Interpreter (pinned) | `/opt/homebrew/opt/python@3.15/bin/python3` (3.15.0), always `-B -W error` |
| Environment | `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, CPU only |
| Libraries used | stdlib `fractions`/`math`/`itertools`; numpy 2.5.4, scipy 1.18.1 (HiGHS via `scipy.optimize.milp`), cvxpy 1.9.4 + CLARABEL 0.11.1, highspy 1.16.1; **no sympy installed** |
| Write scope | only `runs/phase0/pod_v_verify/**`; other pods read-only |
| Imports / provenance | exact certified corridor `Theta(C7) >= 3.2588407547461085` is **imported** from prior audited C23/d700 records; not re-derived here. Everything marked exact below is re-derived with integer/Fraction/rational-interval arithmetic. |

### Lead runnable scripts and receipts (`lead/`)

| Script | Command (from `pod_v_verify/lead`) | Output | Result |
| :--- | :--- | :--- | :--- |
| `scripts/pod_v_harness.py` | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pod_v_harness.py` | `outputs/calibration_receipt.json` (sha256 of script `b245681341537dc2…`) | `ALL_EXACT_SELFTESTS_PASSED` |
| `scripts/check_pod_l_constants.py` | pinned as above | `outputs/pod_l_constants_audit.json` | `PASS` |
| `scripts/check_msquad47.py` | pinned as above | `outputs/msquad47_counterexample.json` | exact refutation PASS |
| `scripts/archive_fts.py` | pinned as above `<query> <k>` | `outputs/prior_art_scan.txt`, `outputs/prior_art_scan_gp.txt` | read-only FTS recall receipts (note: repo `scripts/archive_search.py` hard-codes `/home/callard/shannon`, unavailable on this macOS checkout, so the same SQLite FTS5 index is queried read-only directly) |
| `scripts/build_ledger.py` | pinned as above (from `pod_v_verify`) | `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md` | assembles curated + worker entries |

Worker harnesses are listed in §5; each worker has `README.md`, `submission.json`, `submission.md`, scripts and captured outputs in its own directory.

---

## 3. Lead exact calibration harness — results

Source: `lead/outputs/calibration_receipt.json` (stdlib `Fraction`/int core; **no floats in proofs**).

### 3.1 Exact graph facts (branch-and-bound / integer elimination)

| Fact | Exact value | Independent witness / check |
| :--- | :--- | :--- |
| `alpha(C5)` | 2 | exact branch-and-bound |
| `alpha(C7)` | 3 | witness `{0,2,4}` |
| `alpha(C7bar)` | 2 | exact branch-and-bound (`alpha` = clique number of C7) |
| `alpha(C5^2)` | 5 | linear code `{(t,2t mod 5)}` zero-conflict; note diagonal `{(t,t)}` is **not** independent |
| `alpha(C7^2)` | 10 | exact branch-and-bound (49 vertices, 0.44 s) |
| `alpha(C7 boxtimes C7bar)` | 7 | exact B&B; diagonal `{(v,v)}` zero-conflict proves `>=7`; implication `F(C7)F(C7bar)>=7` for any upper-bound functional |
| `alpha(G27)` | 6 | 27-line model, six `a_i` witness; exact B&B |
| `omega(G27)` | 3 | exact B&B |
| `rank_Q(I-A_G27)` | 7 | exact Fraction Gaussian elimination; `rank_Q(A)=rank_Q(I+A)=27`; hence Haemers bound `Theta(G27)<=7` |
| C5^4 keyed-flat nonlinear code | 25 = `(sqrt5)^4` | 625 pairs checked zero-conflict |

`G27` is built as 27 lines `a_i,b_i (i<6)`, `c_ij (i<j<6)` with adjacency = intersect; the script self-verifies exact `SRG(27,10,1,5)` (degree 10; adjacent common neighbours 1; non-adjacent 5).
**Brief clarification:** the assignment's `G27 theta=9/alpha=6` means `vartheta(G27)=9` **and** `alpha(G27)=6`; it is **not** a "theta=6" statement. The corridor is `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`. The Schläfli complement has `alpha=3=vartheta` hence `Theta=3`.

### 3.2 Exact algebraic constants (rigorous rational brackets)

| Constant | Exact characterization | Certified bracket / value |
| :--- | :--- | :--- |
| `sqrt(5)` | root of `x^2-5` in (2,3) | 200-bit rational bracket; decimal `2.23606797749978969640917366873127623544…` |
| `vartheta(C7)` | unique root in (3,4) of `x^3+7x^2-49x+49` (`=7c/(1+c)`, `c=cos(pi/7)`) | 200-bit rational bracket; decimal `3.317667207394095392733208298072381371…`; float64 formula differs only by `4.44e-16` (last ulp) |
| `vartheta(C7bar)` | `7/vartheta(C7)` | decimal `2.109916264174742…`; exact algebraic `1+1/c` |
| W32.3 window | any spectral point `F` with `F(C5)=sqrt5`, `F(C7)<vartheta` must have `F(C7bar) in (7/F(C7), sqrt5]` | lower endpoint at `x=theta`: `2.109916264…`; upper `sqrt5` |
| corridor gap | `vartheta(C7) - 3.2588407547461085` | positive exact rational gap; strict |

The cubic identity was re-derived independently: substituting `c=t/(7-t)` into `8c^3-4c^2-4c+1=0` gives `t^3+7t^2-49t+49=0`.

### 3.3 Pod L structural constants independently re-proved (`check_pod_l_constants.py`)

- `p(x)=x^3+7x^2-49x+49`: no rational root among ±1,±7,±49 => irreducible over Q; discriminant `153664=392^2`.
- Three real roots isolated by exact rational sign bisection: negative root in `(-12,-11)` (`-11.591794…`), middle root in `(1,2)` (`1.274127…`), `theta` in `(3,4)` (`3.317667…`).
- **Not Perron:** the Galois conjugate in `(-12,-11)` has modulus `>11>4>theta`, so `theta` is not the spectral radius of any nonnegative integer/rational matrix. Valid no-go for finite-state nonnegative-integer linear transfer towers only.
- `floor(theta^d)` for d=1..10 exact: `3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557`; `theta^d` irrational for all d>=1 (conjugate modulus argument); `theta>7/3`; Pod L's 60-digit truncation consistent with our exact bracket.
- **Fixable Pod L defects found by w4** (not affecting the no-go fragments): Definition 1.5 theta-body omits `0<=x<=1` so `theta_w=+inf` (screen vacuous as written); Lemma 3.4's `floor(theta^d)<=theta^d-1` is false at d=1 (must be `<theta^d`); L* sequence form is tautological and fixed-m existence is strictly stronger; w3 exponent slips; w5 transfer-law direction. See w4 `submission.json` L-04/L-05/L-06/L-12.

### 3.4 Candidate-screen self-tests (`classify_upper_candidate` in harness)

- Valid theta-point values pass; `F(C7)<corridor` fails; `F(C7)F(C7bar)<7` fails; `F(C5^2)>F(C5)^2` fails.
- `F(C5)>sqrt5` is only a **warning** (valid upper bound, not tight): e.g. fractional clique cover 2.5, fractional Haemers 2.5 on C5.
- `F(G27)<6` fails; `F(G27)>9` warns weaker than Lovasz.

---

## 4. Lead independent candidate-specific exact checks

### 4.1 MS-QUAD-47 / `phi_{4/7}` — exact strong-product submultiplicativity refutation

Relevant to Pod S S8 and prior PO-2 (`P2-W22-MS-QUAD-47`). `phi_t(G)=1/min_{x in Delta} x^T(I+tA_G)x`.

`lead/scripts/check_msquad47.py` -> `lead/outputs/msquad47_counterexample.json` (exact `Fraction`, 1023 supports enumerated, 0 singular):

| Object | Exact result |
| :--- | :--- |
| `phi_{4/7}(C5)` | `7/3` (support all 5, uniform) |
| `phi_{4/7}(C7)` | `201/61 = 3.2950819672…` (support `{0,1,2,3,5}`), `< theta` |
| `phi_{4/7}(C7bar)` | `140/61` |
| `G=C5[Kbar_2]` (10 vertices, 20 edges) | `q_{4/7}(G)=1/4` (368 interior stationary supports), `phi(G)=4` |
| `G boxtimes G` | the 20-point set `{((t,f),(2t,g)): t in Z5, f,g in {0,1}}` is exactly independent (0 conflicts) |
| Uniform `x` on that set | `q(G boxtimes G) <= 1/20 < 1/16 = q(G)^2`, so `phi(G boxtimes G)>=20 > 16 = phi(G)^2` (violation factor `>=5/4`) |

**Verdict:** REFUTED. Normalization `phi>=alpha` holds for all `t>=0` (uniform on a maximum independent set gives `m<=1/alpha`); the failure is strong-product submultiplicativity **L3**, which is required for the Theta implication. Co-homomorphism monotonicity L2 also fails (`P6` vs `Kbar_3`, prior PO-2), but L3 failing independently settles the nuance that L2 alone was not needed. Prior `runs/round2/po2_msquad/contrib/p1a-w1/partial_counterexample.json` had noted this; our script re-derived `q(G)=1/4` and the 20-set exactly.

### 4.2 Pod T structural narrowing (independently reproduced by w3)

- Every `P3`-star-fitting 3-tensor with `>=21` nonzero off-diagonal triples (`<=35` zeros of 56) has a coordinate-weight monomial `<4> <=_deg T`, so every ordinary/degeneration-monotone spectral point gives `H(T)>=4`. w3 freshly enumerated exactly `8470` feasible 4-matchings (true-diag histogram `{0:5278,1:2800,2:378,3:14}`), `7952` hyperedges, and HiGHS MILP min hitting set = 36 (LP relax 35); witness weights verified.
- Escape locus therefore needs `>=36` zeros (`<=20` nonzero off-diagonal triples); lead constructed explicit sparse escape support (7 diag + 20 off-diag, 27 nnz, flattening ranks (7,7,7) over Q and primes up to 1000003). No `Q~` bound below theta or below 3.5 is known on any escape tensor.
- **Scope caveats/errata recorded:** (i) `P3`-star is unique maximal only among single-connected-pattern/AND-closed support classes; w3 enumerated **3 inclusion-maximal 77-support sound families** at s=3 (`K3` + two P3 masks: masks `{3,5,7},{3,6,7},{5,6,7}`), so a P3-only search misses them; (ii) sound pattern-fitting (63/77 support) is larger than the literal DIAGNOSIS "zero outside cliques" (49) definition — capacity implication remains valid for any sound connected-pattern tensor, but the root should ratify the definition change; (iii) OBJECT's "(for s>=4 clique pattern has support only on diagonal)" is false (K_s clique support is `7(2^s-1)`: 105 at s=4); (iv) blanket "S30-3C.1 seals every clique-fitting T" overclaims — its certificate uses non-true-diagonal entries and works for dense/all-ones tensors, not all sparse ones; (v) `w4 p3_hitting_set.json` was stale/buggy (greedy Z=all56); root docs correctly use lead's 36.
- `w3`/`w5` check: `T_clique` has F2 subrank certificate `D4<=T_clique` only mod 2; `T_cover` = direct sum of 4 simple tensors, GL-equivalent to `<4>`, so every semiring spectral point gives exactly 4.

### 4.3 Pod A exact checks (w5, lead-verified items)

- `G_p` laws checked in detail by w5; explicit C5 table in `c7-v-w5/outputs/gp_c5_table.json`:
  C5 intervals (w5 final `U_p=2.5*2^p` min with w2 block): p=.02 `[2.2361,2.5349]`, .05 `[2.2361,2.5882]`, .1 `[2.2361,2.6794]`, .2 `[2.2361,2.8717]`, .25 `[2.2361,2.9730]`, .5 `[2.2361,3.5355]`, .75 `[3.3437,4.2045]`, p>=1 exact 5; C5^2 `[5,(2.5*2^p)^2]` passes `5<=G_p(C5^2)<=G_p(C5)^2` all tested p; tensor identity exact. Lower bound `max(sqrt5,5^p)` for p<1.
  C7 explicit upper bounds (w5 final, clique-partition matrix `N=sum_i 1_{P_i}1_{P_i}^T`, `P_i={(i,0),(i+1,1)}`, d=2, all singular values 2): `3.5489 (.02), 3.6234 (.05), 3.7512 (.1), 3.8835 (.15), 4.0204 (.2), 4.1622 (.25), 4.9497 (.5), 5.8863 (.75), exact 7 (p>=1)`; w2 block values slightly worse (`3.5680/.02, 3.8538/.1, 5.6707/.5`); `p->0+` limit `H_f(C7)=3.5`; all `>theta`.
- **Definitional error in Pod A OBJECT §0:** covariant homomorphism monotonicity `G->H => F(G)<=F(H)` is false for upper bounds (hom `C5->K3` gives `2<=1`). Objects' induced-subgraph monotonicity L1.2 is the correct sufficient law; flag to fix wording.
- **Integer obstruction:** an integer-valued valid all-n upper-bound functional has `F(C7)>=ceil(Theta(C7))=4>theta` (using the certified lower bound >3.25884, not merely alpha=3). Pod A lead README shorthand was corrected in OBJECT Lemma A; w5 flagged the README.
- `w1` cyclotomic-integrality MILP reported `M=10,11,12` infeasible on C7^2, contradicting the verified exact 10-code: that MILP relaxation is inconsistent/too strong and cannot prove `alpha<=10`; recorded as bug.
- `w5` exact prior-art/closure probes: fractional Haemers `H_f(C5)=2.5`, `H_f(C7)=3.5`; `F_p` single-matrix family is prior-killed (W25.3/cycle15); free-skew-field Haemers collapses to fractional Haemers; `R_PSD` numerical values C5=3, C7=4 (integer >=4); sign-restricted theta numerically unchanged (`X_ij>=0` on nonedges) and `X_ij<=0` collapses to 1 (invalid).

### 4.4 Pod E / Pod L numeric checks (w4)

- `m1(3/5)=31/101` on C7 with support `{0,1,2,3,5}`, weights `(25,10,10,25,0,31,0)/101` (w4 exhaustive 127-support Fraction KKT re-derivation; lead record agrees).
- weighted C5 `q=(359,19,8,8,348)`: `alpha_w=367`, `alpha_w^2` diagonal code weight `134753`; `theta_w≈367.5885577` numerical SDP; `lambda(C5,p*)≈0.1417522467`.
- `alpha(C7^2)=10` with 980 maximum independent sets (Pod E w4 exact enumeration); exact n=1 phase diagram, EOH counterexamples at local KKT points S62/S65 (`0.3405/0.3584<0.45`), TRMI min ratio `0.14529` (beta=1/7 margin only 0.00243, fails outside window).
- mixed-LM slopes of `k->log Psi_{d,k}` increasing at d=2 (`-0.053435,-0.042503`), d=3,4 finite only; supermultiplicativity via product distributions valid; no strict bound.
- w4 verified zero-conflict sub-records: C7^2 10-word, C7^3 33-word (0/528 conflicts), C7^4 105-word, C7^5 362-word, w2 343-word linear code; these are prior/known intermediate values, not new records.

### 4.5 Programme-level correction — weighted-C5 -> Theta(C7) implication (PV-CORR-WC5-01)

Triggered by Pod S w1's reduction audit and confirmed independently by lead against read-only primary sources (`lead/outputs/weighted_c5_reduction_audit.md`/`.json`):

- **Primary Step-19 lines (valid):** `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md:56` gives the letter inequality `Theta(C7)^5 >= Theta_w(H6)` — a **lower** bound on Theta(C7). `:132-133` (and `blackboard/r3_dual_prover.md:53-54`) gives Theorem D2 `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)` with `P*=C5[359,19,8,8,348]`, `Q=C5[37,19,8,8,26]` — an **upper** bound on weighted-pentagon objects only. `r3_dual_prover.md:167` correctly states the sealing consequence for the weighted pentagon.
- **Reversed / not established lines:** `research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:77,91` (and Bridge A `:89-93`) asserts `Theta(C7) <= Theta_w(H6) <= 322+Theta_w(Q)` and "Thm D2 then gives Theta(C7)<theta directly"; `spectral_synth/README.md:120` says D2 gives `Theta(C7)<theta`; `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md:103` states the same wrong sandwich; original campaign `DIAGNOSIS.md:68-70` called it a recorded theorem (root corrected at 13:06:11). Campaign `PLAN.md:33-35,49-52` still needs relabelling.
- **Consequence:** a strict full-support gap `C(C5,P*)<lambda(C5,P*)` yields only `Theta_w(C5[q])<theta_w(C5[q])` and a spectral point separating the 742-vertex weighted blow-up `C5[q]` from theta. It does NOT imply `Theta(C7)<theta(C7)`; Zuiddam duality cannot produce a C7 window point unless `Theta(C7)<theta` is already known. The weighted-pentagon gap remains an independent open question (a possible lower-bound/C23 route via D2(a)), **not a proof route for the strict C7 upper bound**.
- **Sharper obstruction:** any spectral point `f` pointwise `<=theta` satisfies `f(C7bar)<=theta(C7bar)=7/theta(C7)` and `f(C7)f(C7bar)>=7` (since `C7 boxtimes C7bar` contains an independent 7-set; lead exact `alpha(C7 boxtimes C7bar)=7`), hence `f(C7)=theta(C7)`. A strict point must exceed theta on C7bar (W32.3 complement-sacrifice window).
- **Relabel status at 13:08:** Pod S LEDGER/OBJECT/BLOCKER/POD_REPORT corrected 13:06–13:07, but `pod_s_spectral/CALIBRATION.md:52-54` still has the stale wrong chain and must be fixed; Pod E OBJECT.md:224-231 and POD_REPORT corrected (weighted-C5 track relabelled not-a-proof-route); campaign DIAGNOSIS corrected by root 13:06:11; campaign PLAN.md lines 33-35,49-52 still need relabel. Pod E TRMI(1/8), EOH(9/20,1/2) and C1/SP/G2 calibration/candidates are **unaffected** (still conditional/finite-level only).

---

## 5. Worker verifier/harness inventory

| Worker | Main harness / scripts | Self-tests & exact receipts | Audit target & entries |
| :--- | :--- | :--- | :--- |
| **c7-v-w1** | `c7-v-w1/shannon_calib/` package (`graphs.py`, `exact_search.py`, `interval.py`, `fields.py`, `polynomial.py`, `certificates.py`, `constants.py`, `lawcheck.py`); `scripts/run_all.sh` | `outputs/selftest.txt` `ALL_EXACT_SELFTESTS_PASSED`; `outputs/hashes.json` (`HASHES_AND_HYGIENE_OK`, 21 files sha256; manifest sha256 `0cca3157…812d3`); exact `Q(y)` SDP primal/dual/orthonormal certificates for C5, C7, G27 (`certificates/theta_certificates.json`); lawcheck tests; 9/9 overclaim-detector cases | Calibration harness for all pods; no candidate verdicts |
| **c7-v-w2** | `scripts/00_exact_calibrations.py` … `12_w4_signrank_cert_check.py`, `poll_pod_s.sh`; `02_laws_harness.py` selftest; `03_claim_scanner.py` | `outputs/00` exact Fraction calibrations (alpha C5=2, C5^2=5, C7=3, C7^2=10; theta bracket; 7/theta bracket; G27); `outputs/01` HiGHS/CLARABEL cross-checks; `outputs/11` exact S8 L3 counterexample; final snapshot `pod_s_snapshot_final.json` (76 files) | Pod S: 32 audited entries (2 PROVED, 7 VALID, 4 CONDITIONAL, 9 PRIOR_ART, 9 REFUTED, 1 OVERCLAIM) + calibration defects list; Pod S root OBJECT/BLOCKER/POD_REPORT landed 13:06–13:07 after w2 poll (lead spot-check: no corridor move; POD_REPORT/LEDGER include weighted-C5 correction; CALIBRATION stale) |
| **c7-v-w3** | `auditlib_w3.py`, `calibrate.py`, `lawcheck.py`, `fitting_implication.py`, `addendum_audit.py` | `lawcheck_selftest` PASS (valid rank controls pass; max-flattening-rank additive fails; Frobenius norm fails); `fitting_selftest` PASS; `addendum_audit.out` (soundness random 63-support P3, 0 bad off-diag on 24 C7 / 990 C7^2 triples); fresh 8470 matchings / 7952 hyperedges / hitting set 36 | Pod T: 13 group entries, 9 errata; Pod T root OBJECT/CALIBRATION/BLOCKER/LEDGER audited; POD_REPORT.md/json + ROSTER landed 13:03 after w3 poll (lead headline spot-check: no corridor move, consistent) |
| **c7-v-w4** | `scripts/auditlib.py`, `check_witness.py`, `check_calibration.py`, `check_dissociated.py`, `check_entropy_laws.py`, `AUDIT_RUBRIC.md` | exact theta/floor receipts, theta 90-digit, m1=31/101, alpha values; exact zero-conflict witness checks (C7^2 10, C7^3 33, C7^4 105, C7^5 362, 343 linear); entropy law selftest | Pod L + Pod E: 21 entries (L-01..L-13, E-01..E-08) with errata list; Pod L root docs and Pod E member docs audited; Pod E root docs landed 13:02–13:03 after w4 poll (lead spot-check: same EOH local-KKT caveat, no corridor move, weighted-C5 correction recorded) |
| **c7-v-w5** | `scripts/common.py`, `check_calibration.py`, `check_minrank_fp.py`, `gp_c5_table.py`, prior-art map | `outputs/check_calibration.txt`, `outputs/check_minrank_fp.txt`, `outputs/gp_c5_table.json`; independent exact G_p C5/C5^2 intervals; rank-10 Gram witness; exact minrank F_p calibrations | Pod A: 23 audited entries (final submission incl. H_p, Phi_op/R, U^2 LP screens) + doc errata; Pod A root OBJECT/CALIBRATION/BLOCKER/LEDGER/ROSTER audited |

All five workers produced `README.md`, `submission.json`, `submission.md`, `scripts/`, `outputs/` under `runs/phase0/pod_v_verify/c7-v-w*/`.

---

## 6. Per-pod candidate verdict summary

Full per-candidate laws/checks/gaps are in `CLAIM_LEDGER.md` (100 entries). Headline per pod:

### Pod S (`pod_s_spectral`)
- **S0 weighted-C5 type-adaptive spectral point — CORRECTED, NOT A PROOF ROUTE for C7:** Pod S w1's reduction audit (verified against primary sources; see §4.5 and PV-CORR-WC5-01) shows the recorded Step-19/Step-21 implication `C(C5,P)<lambda => Theta(C7)<theta` is reversed/not established. Primary lines: `Theta(C7)^5 >= Theta_w(H6)` and `Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q)`. A strict weighted-C5 gap gives only a weighted-blow-up spectral point (`Theta_w(C5[q])<theta_w(C5[q])`), not a C7 upper bound; the weighted-pentagon gap is an independent open question (possible lower-bound/C23 route via D2(a)). Pod S LEDGER.md:12 and CALIBRATION.md:52-54 still carried the wrong chain at 13:06 and must be relabelled. Prior W-01 killed fractional-Haemers refinement (`H_f(C5)=5/2 != sqrt5`, `H_f(C5^2)>=21/4`). Lead notices Pod S CALIBRATION lambda mislabels (correct `lambda(C5,P2)=0.7599959553`, `lambda(C5,P*)=0.1417522467`; `.789830` = `H−lambda = lambda(C5bar,P2)`).
- **S8 `phi_t` quadratic:** REFUTED; exact `phi_{4/7}(C7)=201/61`, `phi_{4/7}(C5)=7/3`, `phi_{4/7}(C7bar)=140/61`; strong-product submultiplicativity fails exactly at `G=C5[Kbar2]`: `phi(G)=4`, `phi(G^2)>=20>16`. (Also L2 fails `P6` vs `Kbar3`, and `phi_{0.6}(C7)=101/31=3.2580645<Theta_lo`, impossible for a valid bound.)
- **S9 leaky theta corner:** REFUTED (over-kills C5: `f(C5)<sqrt5` for eps>0).
- **w2 F_2 Lasserre-2 closure:** CONDITIONAL. Generic closure theorem valid (requires H1 normalization, H2 cohom-monotonicity, H3 constant-C submultiplicativity, H4 finite). `rho_2(C5)=2`, `rho_2(C7)=3` numerically at n=1 (not theta); `C>=sqrt5/2=1.118`, stronger `C>=rho_2(C5^2)/rho_2(C5)^2>=5/4=1.25`; `n=4` needs `C<1.0569` for recorded 3.272087 bound -> only asymptotic `rho_2(C7^n)^{1/n}<theta` can work. H2 sampled 201 cohom pairs of 18 graphs (tol 1e-5) only; H3 ratios ~1 on small pairs only. Angle-threshold and power-projection corners REFUTED.
- **w3 entangled-test-state and Renyi-k purity candidates:** CONDITIONAL; no numerics/all-n limit; finite-level only.
- **w4/w2 noncommutative Haemers collapse:** `H_nc^F=H^F`, fractional = `H_f=7/2` on C7 (PRIOR_ART/KILLED); norm-fitting trivial/|V| or nonmultiplicative; integer/half-integer dichotomy PROVED.

### Pod T (`pod_t_tensor`)
- Valid fragment: sound pattern-fitting tensors for connected pattern T (`P3`-star 63, `P4` 189, `P5` 567; also 77-support maximal sound families at s=3); capacity implication valid; integer/cut-rank/cut-integral/slice/partition/CVZ/Strassen sealed (`>=3.5` or `>=4`).
- `T_cover` exact value 4 for every semiring spectral point; `T_clique` sealed `>=4` by S30-3C.1; `T_P3_ones` sealed `>=4` via adapted degeneration; F2 subrank `D4<=T_clique` verified mod 2 only.
- Main new structural claim T-C5 (>=21 nonzero off-diagonal P3 triples -> `<4>` degeneration -> H>=4) independently reproduced; escape locus `<=20` nonzero off-diagonal triples; no Q~ bound.
- Missing lemma ML: sound C7-fitting T with `Q~(T)<theta`, or prove `H(T)>=7/2` for all sound T. Definition-scope/ maximality errata as in §4.2.

### Pod L (`pod_l_lower`)
- VBP framework, weight formula, universality `sup R_m(A)=Theta(C7)`, renormalization monotonicity `R_{mN}(B)<=R_m(A)` (no free tower), row-budget ceiling, Perron non-attainment no-go, `theta^d` irrational floors — valid fragments/taxonomy.
- L* (theta-tight block system) OPEN; existence with varying m is equivalent to the equality branch (m=1 singleton system is tautological `R_1=Theta`); fixed-m existence strictly stronger; no candidate found; paper-layout ceiling `3.305468<theta` unless row count ~289955 (13x).
- Worker w3 analytic theta-dual defect identity + Fourier-defect limit; w2 dissociated `F_7`-linear codes: prior-art duplicate (Step-19 linear thread); rate threshold `delta>=1/(1-log_7 theta)=2.606193906` (not 2.60655), proved density 2.5 gives `7^{3/5}=3.2141`, counting bound 2.807; first open `D_7(5) in {12,13}`.
- Fixable defects listed in §3.3; w4 verified `C7^3=33`, `C7^4=105`, `C7^5=362` witnesses zero-conflict (sub-records only).

### Pod E (`pod_e_entropy`)
- (A) C1/SP/G2 exact n=1,2,3 constants confirmed; all-n hypotheses open. New candidate EOH(9/20,1/2) (global minimizers) passes n=1,2,3 by 0.00216 but FAILS at exact strict local KKT minimizers S62/S65 (0.3405/0.3584<0.45) — only global-minimizer version live; conditional radius 3.3165802608<theta unproved. TRMI(1/8) min ratio 0.14529, beta=1/7 margin 0.00243, finite only, fails outside window. Both honestly labelled candidates; no Theta bound.
- (B) weighted-C5 corner entropy: **NOT A PROOF ROUTE for the strict C7 upper bound** (PV-CORR-WC5-01; even a strict `C(C5,P)<lambda(C5,P)` gives only `Theta_w(C5[q])<theta_w(C5[q])`); no strict gap constructed either. TRMI/EOH C1 candidates unaffected.
- (C) mixed-LM envelope: `Psi_{d1+d2,k1+k2}>=Psi_{d1,k1}Psi_{d2,k2}` (product distributions) and concavity `f=log Theta_mix` valid; conditional affineness under discrete convexity of `k->log Psi_{d,k}` (numerics d=2,3,4) gives `Theta_mix(theta)=theta^{1-theta}Theta^theta`, an equivalent reformulation; no strict gap.
- w5 corner radius lemma `f_C(G)=1/m(C)` valid for tested families; literal VP/TH/QSTAB/FRAC corner placement obstructions; "f hom-monotone" subclaim refuted.

### Pod A (`pod_a_algebraic`)
- L1 box-secant: `alpha<=1+r_+` (Perron-Frobenius) valid; `r_+(C5)=r_+(C7)=2`, `Phi_box=3`; non-submultiplicative `1+r_+(C7^2)>=10>9`; `Theta_box=liminf>=Theta` valid capacity closure; finite n=2 rank-10 PSD sign witness gives `Phi_box(C7^2)<=11`, `sqrt11<theta` gap `1.0424e-3`, prior Track H only; conditional target `r_+(C7^{2k})<=11^k-1` along subsequence OPEN; n=3 rank-41 witness root 3.476>theta.
- G_p (w4) new live candidate: laws proved; explicit upper bounds all >theta (best 3.5489 at p=.02; clique-partition matrix); `p->0+` H_f=3.5; `p>=1` exactly `|V|`; C5 calibration intervals pass; no archive duplicate; next step optimize d>=2 block representations or prove lower bound.
- R_PSD integer submultiplicative `3 (C5), 4 (C7)`, `>=4>theta`; sign-theta collapse numerical; Q-valuation barrier `(q-2)^d` rates 5(C7),3(C5)>theta; free-skew-field Haemers collapse to 3.5; fractional Haemers all fields 3.5; F_p single matrix prior-killed; `G_p` distinct block relaxation.
- w1 entrywise-kernel lemma 4.3 has a proof gap (c_{i0,j0}>0 unjustified) but LP deg<=7 found no counterexample; `Theta_op` overkill; R=limsup open.

---

## 7. Root-cause failure taxonomy

| Root cause | Representative exact instances | Why it cannot close Theta(C7) |
| :--- | :--- | :--- |
| **R1 calibration over-kill / normalization failure** | leaky theta corner (`f(C5)<sqrt5`); power-projection corner (`f(C5)<=1`); nonpos sign theta (`1<alpha`); stable-rank surrogate (`1<3`); `F_root=sqrt7<alpha(C7)` | violates `F>=alpha` or `F(C5)>=sqrt5` before any C7 evaluation |
| **R2 wrong law / non-multiplicative or reversed monotonicity** | MS-QUAD-47 `phi_{4/7}` (L3 fails: `phi(C5[Kbar2])=4`, `phi(G^2)>=20>16`; L2 also fails); covariant hom law in Pod A OBJECT; `F_pin=min(F_theta,F_Hf)`; w5 transfer-law direction; alpha itself (supermultiplicative) | A Theta implication needs normalization AND strong-product submultiplicativity (or a genuine capacity closure). Without L3 a one-letter value `<theta` or a finite-level beat proves nothing |
| **R3 finite-level-only / non-submultiplicative** | box-secant n=2 `sqrt11<theta`; `VSC(C7^2), VSC(C7^3)`; Lasserre/Schrijver level-2 values `rho_2(C7)=3`; finite-type LP; `F_2` closure needs H3 | `alpha(C7^n)^{1/n}` is not monotone; a finite `n` bound only bounds that `n`; constant-C submultiplicativity or a power law is the missing all-n lift |
| **R4 collapse to closed families** | noncommutative Haemers `=H_f=7/2`; unitary norm fitting `=|V|`; cut ranks `>=4`; slice/partition/Strassen/CVZ `>=3.5`; fractional Haemers `7/2` all fields; type-refined fractional Haemers (uniform C5 calibration fails); dissociated linear codes `Theta_lin=7^{3/5}=3.2141`; mixed-LM equivalent reformulation; sign-theta `=theta`; Q-valuation `(q-2)^d>=3^d`; entrywise polynomial/LP `=theta^n` | value is `>=theta` or the object is provably not strict; no new lever |
| **R5 false analytic step / missing hypothesis / quantifier overreach** | VBP L* sequence-form quantifier; w3 exponent slips (`delta_n` decay); EOH local-KKT counterexample; TRMI small margin/fails outside window; F_2 H2/H3 unproved; entrywise-kernel lemma gap; `floor(theta^d)<=theta^d-1` false; theta-body cone missing `x<=1`; P3 "unique maximal" false (77-support families); OBJECT clique support s>=4 false; S30 blanket sealing overclaim | must be fixed before the statement is a theorem; none supplies the missing all-n lift |
| **R6 integer / floor obstruction** | any integer-valued monotone multiplicative valid F has `F(C7)>=ceil(Theta(C7))=4>theta`; minrank/tensor rank/flattening ranks `>=4`; cut integral geometric mean `>=4`; `floor(theta^d)<=theta^d-1` | a strict sub-`theta` C7 value must be genuinely fractional/irrational in `(3.2588407547,3.3176672074)` |
| **R8 programme-level diagnosis error** | inherited weighted-C5 -> C7 strict-branch implication reversed + dropped fifth power (`STEP21_SYNTHESIS.md:77,91`, `spectral_synth/README.md:120`, W-01 README:103, DIAGNOSIS original 68-70); primary Step-19 lines only lower-bound Theta(C7) and upper-bound weighted pentagons | a strict weighted-C5 gap does not bound C7; requires a NEW upper-bound reduction; Pod S S0 and Pod E weighted-C5 track relabelled not-a-proof-route |
| **R7 absent all-n lift / non-attainment** | VBP: renormalization cannot exceed base rate, paper layout ceiling 3.305468<theta, `theta` not Perron so no finite-state nonnegative-integer transfer tower attains it; `Q~` not evaluated on any sparse escape tensor; no `r_+(C7^{2k})<=11^k-1`; no theta-tight block system | the central open gap: no mechanism yet turns finite exact calibration into an all-n strict inequality or matching construction |

---

## 8. Surviving fragments and the sharpened live proof obligations (priority list)

1. **G_p — Schatten-p block representation functional (Pod A w4; newest live candidate).**
   `G_p(G)=inf_{d>=1,M} ||M||_p^p/d`, blocks `M_vv=I_d`, `M_uv=0` on nonedges.
   Laws proved: `alpha<=G_p` (Fan interlacing), `G_p(G boxtimes H)<=G_p(G)G_p(H)` (Kronecker, singular values multiply), `G_p=|V|` for `p>=1`, `G_p->H_f` as `p->0+`.
   **Obligation:** exhibit explicit `d`-representation with `||M||_p^p/d < theta(C7)` at some `p in (0,1)` (currently best explicit 3.5489 at p=.02; d=2 clique-partition block matrix), or prove inf `>=theta` (dual lower bound). Next micro-round: optimize over d=2,3 block matrices with interval certification; check objective numerically with gradient methods; test p in [.01,.1].
2. **Theta_box — box-secant capacity closure (Pod A lead).**
   Proved `alpha<=1+r_+`, `Theta_box=liminf_n(1+r_+(G^n))^{1/n}>=Theta(G)`, non-submultiplicativity of `Phi_box`, finite n=2 prior beat.
   **Obligation:** prove `r_+(C7^{2k})<=11^k-1` along a subsequence (or any `c<theta` with `1+r_+(C7^n)<=c^n` infinitely often). Obstruction: negative×negative = positive under naive Kronecker product; need genuinely new PSD sign-matrix construction for strong powers.
3. **F_2 — Lasserre-2 tensor-power closure (Pod S w2).**
   Generic closure theorem valid; H2 cohom-monotonicity, H3 constant-C submultiplicativity open; C5^2 forces C>=5/4 vs n=4 need C<1.0569.
   **Obligation:** prove/refute H2+H3; or directly prove asymptotic `rho_2(C7^n)^{1/n}<theta` (any limit proof strictly below theta); prior constant-degree SOS collapse to theta/ >=3.2721 warns this may collapse.
4. **Q~ on sound pattern-fitting tensors (Pod T).**
   Only unsealed functional; structural seal for dense P3 (>=21 off-diag); sparse escape `<=20` off-diag; 77-support maximal sound families must be included.
   **Obligation:** compute a certified upper bound `Q~(T)<theta` for a sparse escape C7-fitting tensor (or prove `H(T)>=7/2` for all sound T). Q~ is non-additive; ordinary spectral-point functions all sealed. Root should ratify the sound-pattern-fitting definition change (valid capacity implication; beyond literal zero-outside-cliques wording).
5. **VBP / L* and Fourier defect (Pod L).**
   Valid taxonomy/no-go; L* is the equality branch.
   **Obligation:** exhibit theta-tight block system (equiv. Θ=theta) or a uniform Fourier-defect Booleanity gap; fixing the listed definition/quantifier slips required before citation. Not a strict-branch lever.
6. **Weighted-C5 strict gap — NOT A PROOF ROUTE for the strict C7 upper bound (PV-CORR-WC5-01).**
   The inherited Step-19/Step-21 implication is reversed; the primary lines `Theta(C7)^5>=Theta_w(H6)` and `Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q)` do not bound C7 above. The weighted-pentagon fixed-type gap `C(C5,P)<lambda(C5,P)` remains an independent open question (a possible lower-bound/C23 route via D2(a)). **Obligation if a C7 route is ever wanted:** prove a NEW upper-bound reduction from weighted C5 to C7, or build a new spectral point outside TH whose C7 value is controlled (all attempted corners killed; W32.3 window restricts). Pod E's TRMI/EOH C1 candidates are unaffected.
7. **Entropy global-minimizer floors EOH/TRMI / C1-SP-G2 (Pod E).**
   All-n global-minimizer statements open; EOH fails at local KKT; mixed-LM conditional affine reformulation.
   **Obligation:** prove a global-minimizer overlap/entropy floor on an interval `[s1,s2] subset (u1,1)` plus non-crystallinity (EOH form), or C1 at all global minimizers for all n. Must handle local-KKT failure; purely numerical minimizers are not proofs.
8. **No corridor movement**; all finite-level numbers remain laboratory data. The external lower-bound report (Abdul-Hadi, 16 Dec 2026) and external Vrana–Zuiddang/Mergen results are treated as unverified external reports, not re-certified here.

---

## 9. Prior-art duplicate register (summary; receipt `lead/outputs/prior_art_scan*.txt`)

| Candidate/family | Closest prior record | Status |
| :--- | :--- | :--- |
| Weighted C5 / type-adaptive spectral point | `2026-12-18_weighted-c5-type-adaptive` W-01; Step-19/21 S1/S3; `W6_C1`, `W6_SP` | **implication to C7 corrected: reversed/not established (PV-CORR-WC5-01); NOT A PROOF ROUTE without a new reduction**; weighted-pentagon gap independent open question; type-refined fractional Haemers killed (`H_f(C5)=5/2`) |
| Fractional Haemers / minrank | H_f(C7)=7/2 all fields (cycle21 A21.1); H_f(C5)=5/2; `H_nc=H` | prior-closed |
| Schatten-p single-matrix fitting `F_p`/`Psi_p` | W25.3 (gen17), cycle15 packing `Schatten-p quasi-norm fitting`, W1_SPEC-03 | prior-killed; lead's probe duplicates |
| **G_p block-representation relaxation** | not found in archive FTS (queries: Schatten p norm fitting matrix; nuclear trace norm minrank; block matrix diagonal I_d nonedges); nearest W25.3 d=1, Li quantum O_p, fractional Haemers p->0 | **no exact archive duplicate found; novelty plausible, not externally certified** |
| Box-secant PSD sign-rank / box theta | Track H report 2026-12-19; AG-2, F09-C1/C2; finite n=2 beat prior | prior finite-level; `Theta_box` closure new packaging only |
| Lasserre/Schrijver level-2 / tensor-power closure | constant-degree SOS collapse prior; `VSC` split closure finite-level; `rho_2(C5)=2, rho_2(C7)=3` | finite-level prior; generic closure theorem standard |
| Lasserre/Terwilliger/Schrijver theta' | `theta'=theta` within 7e-10 on C5,C5bar,C7,C7bar,G27; prior campaigns | numeric collapse only |
| Sound pattern-fitting tensors / P3-star 63 / P4 189 | gen1_proposal §3.1 Thm 3; W1-TENSOR-03; Stage-34 Thm 34-T2.2/2.3; Stage-30 S30-3C.1 | live open Q~; structure partly prior; 77-support families new audit note |
| Versioned block products / row-dependent substitution | Abdul-Hadi preprint (external, 16 Dec 2026); Gao/BPZ/Tandon; w1 algebra checks | prior instances; VBP abstraction/renormalization/Perron new formulation |
| Mixed Lovasz–Motzkin / Theta_mix | cycle20/21 UR1+ reports; Step-21 S3 | equivalent reformulation; no gap lever |
| C1/SP/G2 entropy | W6_C1/W6_SP, `2026-12-18_c1-sp-stress-test`, m3-global-certificate | all-n hypotheses open; EOH/TRMI are pod-new candidates but finite/conditional |
| Dissociated/edge-free linear codes | Step-19 linear thread `L1_linear_state.md`, `WORKING_STATE_HISTORY` lines 290-295; Theta_lin=7^{3/5} | prior-art duplicate; threshold delta>=2.606193906 |
| PSD sign-rank / box / R_PSD / Q-valuation / stable rank | Track H; cycle 28; F03; gen17 | prior-closed or integer/rank barriers |

---

## 10. Honesty and residual limitations

- All five pods ultimately delivered complete root sets (late root docs at 13:06–13:07, after worker final polls); worker audits are based on files that existed at their poll times and are snapshotted/hashed where provided. Residual documentation defect: Pod S `CALIBRATION.md:52-54` still states the reversed weighted-C5 implication; campaign `PLAN.md:33-35,49-52` still to relabel.
- Numerical SDP/MILP values (CLARABEL/HiGHS) are explicitly labelled numerical; only exact Fraction/integer/rational-interval checks are treated as proofs. No solver residual is promoted to a theorem.
- Imported certified lower bound `Theta(C7)>=3.2588407547461085` (prior C23/d700 audit) and Lean floor are not independently re-proved in this pod; they are used only as necessary conditions on candidate values.
- G_p novelty is "no archive duplicate found", not an exhaustive external literature claim; external references (Abdul-Hadi, Vrana–Zuiddang, Mergen) are unverified here.
- The harness is a screen plus independent exact check suite; a candidate passing the screen is not thereby proved — every positive fragment in §8 still carries its explicit missing lemma.

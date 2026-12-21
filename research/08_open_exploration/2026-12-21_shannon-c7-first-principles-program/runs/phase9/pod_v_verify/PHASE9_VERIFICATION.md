# PHASE9_VERIFICATION — Pod V independent audit (Phase 9 / goal round 8) — FINAL

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 9 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-95` (`solve-p9-v`)
**Date:** 2026-12-21. All Phase-9 Pod V writes under `runs/phase9/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of the Shannon capacity of C7 exist in Phase-9 material? NO.** Corridor unchanged:

`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

**However, a finite exact theorem is now independently validated: `alpha(Q_H^2)=21` exactly (computer-assisted exact).** This settles the finite Q_H² question only; Q_H theta-tightness `Theta(Q_H)=theta(Q_H)` remains OPEN and **no Theta(C7) upper bound / Shannon capacity proof follows**. Entropy-gap / weak-TRMI remains unproved with no certified-global counterexample.

**Chain verified for alpha(Q_H^2)=21:**
- Lower bound `>=21` carried verified 21-set (210 pairs zero conflicts).
- Upper `<=21`: all size-22 row-fibre patterns eliminated:
  1. entries `m_x<=2` (own MILP `m0∈{3,4}` Infeasible; translation transitivity);
  2. `a=#{x:m_x=2}` max-a MILP `kOptimal max a=3` (four independent runs: Pod L w3 84.9s; lead 91.7s; Pod V w1 own 60.88s; Pod V w5 own 50.55s) ⇒ no `a>=4`;
  3. fixed-histogram `a=1,2,3` W-orbit reps 1,10,198 all `kInfeasible` (Phase8 Pod L; Pod V w5 independent rerun all; Pod V w1 counts/statuses; w3 independently re-solved all 209 with own cuts);
  4. binary `a=0` normalized MILP (49 binary vars, `u0=1,u1=0`, `Σu=22`, 1379 clique rows `Σ_C u<=4`, 6763 exact cuts from normalized known binary orbit images; rows8143, nnz158537) **genuine HiGHS kInfeasible in FOUR independent runs:** Pod L w1 247.424s nodes18038 has_x=false; Pod V w1 own independent rebuild 430.399s nodes16511 has_x=false; Pod V w3 independent rebuild 402.920s nodes17697 has_x=false; Pod V w5 own independent rebuild, 900s budget, 204.55s nodes18038 has_x=false (outputs/audit_binary_a0_milp_long.json/.log). w5's earlier 300s-budget run returned kTimeLimit at300.1s nodes12059 no x—contention/slower, superseded by the finished 204.6s kInfeasible run; not a counterexample.
- Normalization: any binary U size22 has x∈U with x+e1∉U (else U union of e1 7-cycles ⇒7|22 contradiction); translate x→0, e1→(0,1) (translation is Aut(Q)) gives WLOG `u0=1,u1=0`.
- Cuts safe/exhaustive: canonical 90 orbits include 84 binary; raw binary images 22589; normalized distinct images `(u0=1,u1=0)` = **6763**, independently rebuilt by w1 and w5 without w1 code; all size22 binary u0=1,u1=0 clique-valid; all84 orbits have normalized image; a cut `Σ_{i∈im}u_i<=21` excludes only exactly the known support `im` since every binary u has fixed cardinality22. Model/cliques/Aut(Q) (order294) independently verified. Combining all cases ⇒ no size-22 independent set in Q_H²; with 21-set ⇒ **alpha(Q_H²)=21, alpha(G')=20, no 22-set.**
- **Finite-only consequences:** alpha(Q³)>=84, alpha(Q⁴)>=441; Theta(Q_H)>=sqrt21=4.582575694956; lift1029 words C7⁶ rate3.1773805236628263; delta2>=1−21/theta(Q)^2=.2283533875446. theta(Q_H)=5.216754752740535; theta(Q_H²)=27.214530150240957; theta'=Delsarte=theta; **theta-tightness OPEN**, no all-n theta-rate family, no strict multiplicative upper below theta(Q); one-way implication only. **No Theta(C7) bound/corridor movement; no complete proof of Shannon capacity.**

**Ledger: 40 entries, 0 solution claims** = 7 lead-curated + w2 6 + w3 8 + w4 11 + w5 7? (worker integration counts shown in ledger summary): classes `VALID_FRAGMENT=21`, `CONDITIONAL=6`, `PROVED_FRAGMENT=5`, `OPEN=4`, `OVERCLAIM=2`, `PRIOR_ART=2`. See `CLAIM_LEDGER.json` for exact counts/origins.

---

## 1. Entropy-gap / weak-TRMI (Phase-9 audit)

- **No proof of** `H(p)>=(17/16)L_n`, **no proof of any positive linear gap** `H>=L_n+c n` (`c>0`), **no proof** of collision `||p||²<=m_n^{17/16}` (`q_x<=m_n^{1/16}`) or `H>=(2/3)n ln7` for all window global minimizers; **no certified-global counterexample**.
- All 28 known window candidates have `c=Δ=(H−L)/n>0`: min `.0980115451` at u1 hyperplane n3 and H×H n6; Hdef (non-global KKT) `.11969069`; S62 `.13967877`; S65 `.14999845`; p* `.16279020`; n2 S20/n4 S20² `.18153518`. Outside n2 crystals min `c=.069888612` at s=.95 (s=.70 `.070726858`), s=1 codes `c=0`: window/global structure essential. Any `c>0` gives TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 integration; conditional only.
- **PZ second-moment mechanism valid but unproved:** `a=#{i:X_i~Y_i}` under q, `μ=E_q[a]=nΛ`, `E2=E_q[a²]`; `q_x=Pr(a=0)<=1−μ²/E2`. Trivial `a²<=na` gives mean-only `q_x<=1−Λ` (passes 11/16). PZ/two-moment LP bound passes `q_x<=m_n^{1/16}` at 16/16 tested window points. Sufficient unproved lemma `E2<=E²/(1−m^{1/16})` ⇒ collision/H2/H floor ⇒ TRMI(1/16) ⇒ conditional Θ≤3.3141480544. PZ strong-floor bound passes 13/16 (fails p*,S62,S65 as bound though actual qx passes). No universal improved E2 bound proved.
- **p1 E2-threshold "exception" is WRONG:** n1 a∈{0,1} ⇒ a²=a ⇒ `E2=E=.2341130925` exactly; trivial threshold `nE=.2341130925`; PZ `q_x=1−E=.765887<=.927786` passes. w1 JSON `.054809` is degenerate LP-bisection artifact; no p1 exception; root should remove/fix.
- **Support/cap route corrected:** `H(p)<=ln T` always, strict nonuniform (p1 T5 H1.527638<ln5; p2 T21 H2.846534<ln21); support lower bound does not imply entropy lower bound. Cap-defect n3 support49 (36 atoms at m=θ^{-3} + remainder) H=3.607123<floor3.891820 but **NOT in P3/global**; only refutes support≥49+atom-cap sufficiency. Box kernel gives only lower norm bound `||p||²>=5^{-n}`.
- **n=1 exact collision bound proved** (Pod S w4; audit): P1 modes {0,±3}, ρ≤u1; `||p||²<=(1+2u1²)/7=.2308510081057<7^{-2/3}=.2732758832532` margin .042424875; H≥1.52763778>floor1.29727343; p1 attains; n1 only. **Naive degree-2 PSD/SOS obstruction:** M=−I+AᵀHA cannot be PSD since nonzero v∈kerA gives vᵀMv=−||v||²<0; kerA dims 2,24,218. Samples n2/n3/n4 negative coverage only; n3 hyperplane p_H equality `||p||²=1/49`, H=ln49; n4 target corrected `7^{-8/3}=.00557705884`; n4 full face dim1776 unenumerated. Vertex/box structure/numeric rank criterion valid partial; vertex enumeration E w2 825/470 nonexhaustive (missed p2 T21, p_H T49). s>u1 NOT attempted; global-minimizer entropy/TRMI strictly `(u1,.6]` OPEN; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; stationary theorem. Phase-7 conditional weak-TRMI bounds conditional only; linear K⊥ subclass only. H3/G_p/Q~ carried; H3 route dead (exact U1/U2 rho2(Q) certs); universal C open/Paley13 lower C≥1.444393; G_p p≥.1238182048518635 proved, rest open; Q~ remaining5 hard `E77_6,13,16,28,F567` numeric.

---

## 2. Corrections and superseded statuses

1. **Alpha status superseded:** earlier Phase-9 interim "alpha open [21,22], binary a=0 MILP kTimeLimit" is superseded by three genuine independent kInfeasible runs and independent model/cut/normalization validation ⇒ `alpha(Q_H²)=21` exactly finite computer-assisted. No Theta(C7) bound; theta-tightness open. Any earlier description of alpha as open is historical only.
2. **p1 E2-threshold exception wrong** (correct E2=E=.234113; `.054809` LP-bisection artifact); root/w1 JSON should fix/remove.
3. **Support/cap route invalid direction** (`H<=lnT`; cap-defect not a face/global counterexample); box kernel only lower norm bound. Pod E w2 vertex enumeration 825/470 nonexhaustive (missed p2 T21, p_H T49); rank checks numeric; minor saved-minH discrepancies all pass target.
4. **Hygiene:** Pod S lead wrote binary `.npy` files `n3_best_sparse.npy` (Phase9) and Phase8 lead `.npy`s — no-binaries discipline violation; not used as certified claims. Pod E root complete (PHASE9_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod S root complete; Pod L Phase-9 root docs present at final 16:16 snapshot (PHASE9_RESULTS etc.); Pod A/T Phase-9 absent. No Pod V pycache.
5. **No proof of entropy-gap/positive linear gap/collision/H2/H≥(2/3)nln7; no certified-global counterexample.** PZ valid but E2 lemma unproved; n1 exact only; degree-2 PSD/SOS obstruction. No unconditional Θ(C7)<θ; conditional weak-TRMI bounds unchanged conditional. **No complete proof of Theta(C7); corridor unchanged.**

---

## 3. Open obligations after Phase 9

- **Q_H:** theta-tightness `Theta(Q_H)=theta(Q_H)` OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); alpha(Q_H²)=21 is finite only (no 22-set; alpha(G')=20); theta(Q)=5.216754752740535; fractional Haemers only `[sqrt21,6.125]`; theta(G') SDP unsolved; one-way implication only.
- **Entropy/weak TRMI:** prove `H≥(17/16)L_n`, `H≥L_n+c n` c>0, collision `||p||²≤m_n^{17/16}`/`q_x≤m_n^{1/16}`, or `H≥(2/3)n ln7` for all window global minimizers. No proof/no certified-global counterexample; PZ E2 lemma unproved; n1 exact only; nonlinear u1 face and s>u1 global minimizers open; cap-defect not face; any positive c proof implies Θ(C7)<θ conditionally.
- **Carried:** H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved, p<p*/G_p≥H_f/top-k product unproved; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly `(u1,.6]` open. **No complete proof of Shannon capacity; corridor unchanged.**

---

## 4. Worker inventory (Phase 9)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 82 files README/submission/scripts/outputs; updated manifest sha256 `346732d62f080a67850d332b54ef7630a3d844259a0e3d5a3ec350644deccc31` (75 files); ALL_PHASE9_SELFTESTS_PASSED, PHASE9_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Own independent binary a=0 MILP kInfeasible430.399s nodes16511 has_x false; own max-a kOptimal60.88s max3; own entries≤2 MILP infeasible; fixedW counts/status; entropy no proof/no counterexample; PZ 16/16; p1 threshold remark erroneous/corrected |
| **c7-v-w2** | 6 candidates + 6 doc issues, README/submission/scripts/outputs, Pod E snapshot | Entropy no proof/no certified counterexample; PZ valid/unproved; support/cap correction; p1 E2 threshold bug flagged; candidate c table; root honest except p1 error |
| **c7-v-w3** | 8 candidates, README/submission/scripts/outputs | Independently reproduced fixedW all209 kInfeasible with own cuts, max-a kOptimal91.06s max3, binary a=0 independent kInfeasible402.920s nodes17697; accepts alpha(Q²)=21 finite; Pod S entropy no proof/no counterexample; no Theta(C7) proof |
| **c7-v-w4** | 11 candidates, README/submission/scripts/outputs | n=1 exact collision bound proved; degree-2 PSD/SOS obstruction exact; n2/n3 samples negative; no counterexample; no proof for n≥2 |
| **c7-v-w5** | 7 candidates, README/submission/scripts/outputs | Independent max-a kOptimal50.55s max3 + fixedW reruns all kInfeasible; validated Aut294/cliques1379/binary84/normalized cuts6763/model8143; own300s binary run kTimeLimit (slower, not counterexample), accepts w1+w3 kInfeasible; alpha(Q²)=21 finite; entropy no proof/no counterexample; `.npy` hygiene flag |

All five workers delivered README/submission/scripts/outputs. No Pod V `__pycache__`/`.pyc` remained at final check.

# PHASE7_VERIFICATION — Pod V independent audit (Phase 7 / goal round 6)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 7 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-87` (`solve-p7-v`)
**Date:** 2026-12-21. All Phase-7 Pod V writes under `runs/phase7/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof exist in Phase-7 material? NO.**

- Audited Pod E (weak-TRMI constant), Pod S (weak-TRMI conditional theorem, linear K family, entropy floor), Pod L (exact alpha status). Pod A/T phase7 dirs absent.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
- **Ledger: 39 entries, 0 solution claims** = 6 lead-curated + w2 10 + w3 6 + w4 10 + w5 7; w1 exact audits in `P7-W1-REPRO`. Classes: `VALID_FRAGMENT=13`, `CONDITIONAL=12`, `OVERCLAIM=4`, `OPEN=3`, `PROVED_FRAGMENT=3`, `PRIOR_ART=2`, `REFUTED=1`, `OTHER=1`.
- **Weak-TRMI constant claim: VALID CONDITIONAL THEOREM only.** If there exists a fixed `β>0` such that for ALL `n>=1`, ALL global minimizers `p`, and ALL `s∈[u1,3/5]`, `nΔ_n >= β I_q`, then `Theta(C7) <= theta(C7)·exp(−∫_{u1}^{3/5} x_β(s) ds/s) < theta(C7)`. **No positive uniform β is proved** for all global minimizers on the window; **no counterexample-to-all-positive-β** found. Known caps: boundary hyperplane ratio `.09341109195` ⇒ any closed-window uniform β≤`.09341109195`; s=.6 KKT ratio `.11694495` caps all-KKT β≤`.11694495`.
- **Only proved TRMI(1/16) subclass:** linear `K≤F7^n`, every nonzero codeword hits `{3,4}`, `H=K⊥`, p uniform on H at `u1`; polynomial rate bound `k/n<=1/3`; ratio `R>=δ0/lnθ=.08172655709>1/16=.0625`, direct sums attain `.093411091947`. **This class cannot drive ratio→0 and cannot refute any positive β.** Nonlinear u1-face points and s>u1 global minimizers uncontrolled; safe bound for all linear K⊥ is β≤`.08172655709`.
- **Sufficient entropy-floor conjecture:** `H(p)>=(2/3)n ln7` for all window global minimizers ⇒ `Δ>=δ0=.0980115451`, `TRMI(β0=.081726557)` ⇒ conditional Theta≈3.31278<θ. Holds all known window candidates; fails outside window (s=.7 crystal H/n=1.24086); **unproved** for nonuniform u1 face and s>u1 global minimizers.
- **Exact alpha(Q_H²) status: remains rigorous `21<=alpha(Q²)<=22`, exact OPEN `{21,22}`; no 22-set; no valid α≤21 proof.** Known canonical union 90 Aut-orbits all lifts UNSAT; all Phase-7 resumed MILPs/enumerations incomplete (`kTimeLimit`, `completed:false`, new0). No exact improvement. Theta-tightness OPEN; no strict multiplicative upper below theta(Q_H); one-way implication only.
- **TRMI(1/8) remains refuted** at s=u1,n=3 by global minimizer p_H (ratio .0934110919<1/8); all-KKT/SOSC refuted interior by same p_H; p_H non-global for s>u1; no certified-global interior counterexample. H3/G_p/Q~ status carried unchanged.

---

## 1. Detailed audited results

### 1.1 Weak-TRMI(β): conditional theorem, constants, caps (w1,w2,w4,w5 independently)
- Definition `TRMI(β)`: all `n>=1`, all `s∈[u1,3/5]`, all global minimizers p: `nΔ_n(s;p)>=β I_q`, equivalently `R:=nΔ/I_q>=β`.
- **Conditional implication proof (valid):** envelope `d/ds ln m_n(s)=nΛ_n/s` a.e.; `m_n(1)=1/α_n`; integrate `u1..1` gives `(1/n)ln α_n=lnθ−∫_{u1}^1 Λ_n(s)ds/s` (Phase0/1 identity). `m_n(s)>=m_n(u1)=θ^{-n}` ⇒ `L_n/n<=lnθ`; product `m_n<=m1^n` ⇒ `L_n/n>=L1(s)`. Universal `Δ<=F_s(Λ)=h2(Λ)+Λln(2s)`, `I_q/n=L_n/n−Λln(1/s)>=L1−Λln(1/s)`. TRMI ⇒ `G_s(Λ)=F_s(Λ)+βΛln(1/s)>=βL1(s)>0`; `G_s(0)=0`, `G_s` increasing on `[0,2s/(1+2s)]` (`G_s' >= βln(1/s)>0` for s<1), so `Λ>=x_β(s)>0` smaller root. Integrate `(1/n)ln α_n<=lnθ−∫_{u1}^{3/5}x_β(s)ds/s` ⇒ `limsup α_n^{1/n}<=θe^{-Iβ}<θ`; Fekete ⇒ `Theta(C7)<=...<θ`. β=0 gives only θ; any β>0 gives strict; no smallest positive β; bound→θ as β↓0. **Quantifiers essential:** single β independent of n,s; ALL global minimizers (or measurable selection for envelope subgradient); ALL n; all s on positive-measure part of window. KKT/local alone insufficient (Phase6 refuted). β>0 auto-excludes code-supported uniform minimizers (Δ=0,Iq>0), no separate noncrystallinity clause.
- **Conditional only:** TRMI(β) UNPROVED for every β>0; no weak-TRMI proof or counterexample-to-all-positive-β in Pod E/S or our audits. No unconditional Theta bound.
- **Conditional integration constants (rigorous intervals w1 outward-rounded grid64; w2/w5 scipy brentq/Simpson):** β=1/8→3.3093664483; 1/16→3.3141470181 (w1 interval `[3.314146042,3.314148054]`); 1/32→3.3161360626 (interval `[3.316135670,3.316136482]`); .05→3.3149810207 (interval `[3.314980295,3.314981792]`); .081732→3.31277934; .09→3.31216156; .005→3.3174837470 (w1 upper3.31748379); .001→3.3176369970. All `<theta`; conditional on unproved TRMI(β). `m1(s)=(1+s−s²)/(5−s²−s)` for s≤.6<s_A=.618.
- **Caps:** u1 hyperplane global minimizer ratio `.093411091947` ⇒ any closed-window uniform β≤`.09341109195`; s=.6 KKT/SOSC p_H ratio `.11694495` caps all-KKT β≤`.11694495`, uniform KKT over `(u1,.6]` ≤`.0934110919` via limit. Known window global candidates pass β≤`.093411` (hyperplane .093411, p* .145288, S62 .127298, etc). Outside-window s=.7–.95 n2 crystals ratios `.0607–.0616<1/16`, so upper window 3/5 essential.
- **TRMI(1/8) refuted** at s=u1,n=3 exact global minimizer p_H (Phase6): ratio `.0934110919<1/8`, RENI `.718453<1`; all-KKT/SOSC refuted interior by same p_H; p_H not global for s>u1 (exact p1⊗p2 energy lower; §2).

### 1.2 Linear K⊥ family and polynomial rate bound (w1 own proof; w3,w5,w2 verified independently)
- `K≤F7^n` linear dim k; every nonzero codeword has some coordinate in `{3,4}`; `H=K⊥` size `7^{n−k}`; p uniform on H. Fourier p̂=1 on K, 0 outside; `W_{u1}^{⊗n}` eigen product; every nonzero a∈K has zero factor `λ_3=λ_4=0`; constant `λ_0=1+2u1=7/θ` ⇒ `Wp=θ^{-n}1`; W PSD ⇒ exact global minimizer, m=θ^{-n}.
- Formulas `H(p)=(n−k)ln7`; `nΔ=(n−k)ln7−nlnθ`; `I_q/n=Λln u1+lnθ`; n=3,k=1 gives `Iq=3.147748616`, `nΔ=.294034635`, ratio `.093411091947`; direct sums of 3-blocks same ratio.
- **Rate bound `k/n<=1/3`:** generator columns `g_j∈F7^k`; `P(m)=∏_j((m·g_j)²−9)` over F7, degree 2n; `P(0)=(−9)^n≠0`; hit property makes factor zero for m≠0; P vanishes on `F7^k\{0}`. Alon–Füredi: nonzero poly over F7 vanishing on all but one point of `F7^k` has degree ≥`k(q−1)=6k` ⇒ `2n>=6k` ⇒ k≤n/3. Direct sums `K0=span(1,2,3)` in F7³ attain k=n/3 (verified k=1..5).
- **Ratio bound:** `nΔ/n>=δ0=(2/3)ln7−lnθ=.098011545123484>0`; `Iq/n<=lnθ` ⇒ `R>=δ0/lnθ=.081726557091927>1/16=.0625`. Direct sums ratio `.093411091947`. So linear K⊥ family **cannot drive ratio→0** (would need rate `1−lnθ/ln7=.3837>1/3`) and cannot refute any positive β; **protected for β≤.08172655709**. Minimum over ALL K not proved exactly .093411 (non-direct k<n/3 larger H but Iq varies; sampled n6 non-direct dim2 min .0955736; n4/n5 1D .2578/.4358). w2 greedy `n=7,k=3` candidate invalid (4 uncovered messages `(1,6,0),(2,5,0),(5,2,0),(6,1,0)`; rate3/7>1/3 impossible).
- **Nonlinear u1 face** `p∈kerR_n∩Δ` (Fourier support not necessarily a subspace) and **s>u1 global minimizers** NOT covered by polynomial theorem. Samples: n1 7 vertices minR .30938; n2 60 LP vertices min .58015; n3 58 face pts min .70048, 80 mixtures min .12965, 3923 products min .14787; n4 products min .14787; n6 direct sums equality .093411; 17 random 2D subgroups min .0955736; no point R<.093411 known; finite samples not proof.

### 1.3 Sufficient entropy floor and reductions (Pod S w2/w3; w4/w5 audit)
- `H(p)>=(2/3)n ln7` for all window global minimizers ⇒ `Δ>=(2/3)ln7−lnθ=δ0=.0980115451` (using `L_n/n<=lnθ`), and `Iq/n<=lnθ` ⇒ TRMI(β0=.081726557) ⇒ conditional `Theta≈3.31278<θ`. **Holds known candidates:** u1 hyperplane equality `n=3 H=ln49=(2/3)·3ln7`; p1 1.5276/n; p2 1.4233; p1⊗p2 1.4581; products min1.3549; n3 nonlinear face min1.297273 equality; mixtures1.3343; S62 H/n1.32288; p*1.34947; S65; S20 1.3677. **Fails outside window:** s=.7 crystal H/n1.24086, s=.8 1.23379 ⇒ window essential. **Unproved** for nonuniform u1 face and s>u1 global minimizers.
- Pod S w2 reduction valid: KKT `pmax<=m`, `m>=||p||_2^2` ⇒ `H>=L`; `Iq<=L`; `Iq<=H`; `R>=H/L−1`; sufficient `H>=(1+β)L` (β=1/16: `H>=(17/16)L`, equivalently `pmax<=m^{17/16}`). Proved TRMI(1/16) only on u1 uniform-code subclass via rate≤1/3 (R≥.0817266>1/16); full open. Face bound `p_x<=θ^{-n}` ⇒ H≥L ⇒ Δ≥0 only. Polynomial theorem covers only u1 face linear-support distributions; s>u1 minimizers (p*,S62) are not in kerR_n∩Δ.

### 1.4 Exact alpha(Q_H²) status (Pod L; w3/w4/w1/w5 audit)
- **Rigorous interval unchanged:** `21<=alpha(Q²)<=22`, `alpha(G')∈[20,21]`; exact OPEN `{21,22}`; no 22-set found; **no valid α≤21 proof**.
- Known canonical union = **90 Aut(Q)-orbits** (lead `known_union_all.json`, Phase5/6 sources), all lifts UNSAT. Resumed enumerations all incomplete:
  - w3 `resume_from90`: known90 lifts all false max nodes153 time53.1s; MILP cuts10691, `status kTimeLimit`, elapsed85.8s, orbits90 new0 `completed:false`.
  - w4 `phase7_enum_progress`: initial90 total90 cuts10691 `completed:false last_status kTimeLimit` elapsed180.9s interval[21,22] all_new_lifts_unsat true; second run no new.
  - w1 `state_p7`: `completed:false known_total90 new_count0` cutrows10646; second run no new.
  - lead `p7_run/p7_test`: repeated `kTimeLimit` ~21–23s no primal/new; `p7_sym` lex-symmetry seeded90 cuts10691 unfinished; `sample_m22 new=[]`; `mcmc_m22 log steps0 tries145M acc0 new0` buggy/trivial not evidence; w1/w4 C++ dfs/cp scratch outputs empty/incomplete.
- **Transient w3 bug fixed:** first `resume_random_highs.py` on `kTimeLimit` with `col_value=None` treated zero vector as m, logged `NEW orbit total91 m all zeros` and saved bogus `progress_random.json`; script fixed to skip None/invalid; old progress removed. **Do NOT cite orbit91/all-zero**; canonical count remains 90.
- **w5 CSP:** 171 unique known/random feasible size-22 patterns (151 collected +20 fresh random-objective MILPs; shapes 142 binary +20 integer `m_x=2` etc) ALL UNSAT (335601 nodes, 23.7s, max45497) but explicitly **not canonical full orbit coverage** ⇒ not proof α=21.
- Phase-4 upper22 chain independently valid: 1379 cliques; ILP23; all size23 optima 0/1; unique orbit147; all147 no-good cuts INFEASIBLE; hom Q[S0]→Qbar UNSAT nodes23; lower21 verified 21-set. Theta-tightness OPEN; no new strict multiplicative upper below theta(Q); theta=θ'=Delsarte=theta(Q); fractional Haemers only `[sqrt21,6.125]`; no F2(Q)<theta proof; one-way implication only.
- Pod L Phase-7 root docs **absent** at final snapshot (only members/). Stale Phase6 Pod L `PHASE6_RESULTS §2` quoted numerical `rho2<=4.0065661`; superseded by Phase6 Pod S exact `U1/U2` and PHASE6_SYNTHESIS; Phase-7 w2 summary correct. H3 status carried: universal C open/no upper C; rigorous Paley13 `C>=1.44439340876`; w4 U2 `C>=1.30451879097>theta(Q)/4`; H3 cannot give F2(Q)<theta(Q) (route dead). Pod S phase7 adds no H3/closure proof. Pod A/T Phase-7 absent; G_p carried (`p>=.1238182`; p<p*, G_p≥H_f, top-k product unproved; no subθ).

---

## 2. Adversarial corrections register (`P7-CORR-REGISTER`)

1. **p_H tie artifact:** Pod E w4 `global_search.log` claim "numeric p_H ties global at s≈.5552/.5560" is a **numerical artifact**, not a global tie. Exact direct energy with feasible `p1⊗p2` (p2 phase6 n2 minimizers first row; p1 vertex; tensor) is lower than p_H by `1.699e-6` at .5552, `7.361e-6` at .556, `3.668e-5` at .56, `7.572e-5` at .565, `1.174e-4` at .57, `2.090e-4` at .58, `3.117e-4` at .59, `4.256e-4` at .6. p_H NOT global for any s>u1 tested; FISTA missed lower p1⊗p2 basin. Root Pod E PHASE7_RESULTS/LEDGER corrected/qualified tie artifact (root cites gap 1.699e-6); **global-minimizer TRMI on strictly (u1,.6] remains OPEN** (no certified-global interior counterexample/no proof); p_H only KKT there (already refuted).
2. **K-family wording overstates:** rate k≤n/3 gives `nΔ/n>=δ0=.09801154512`, `Iq<=nlnθ` ⇒ ratio `>=δ0/lnθ=.08172655709` for every linear K⊥ point; direct sums attain `.09341109195`; minimum over ALL K not proved exactly .093411 (non-direct k<n/3 larger H but Iq varies; sampled n6 non-direct dim2 min .0955736; n4/n5 1D .2578/.4358). K family protects **β≤.08172655709** (e.g.1/16=.0625); β=.09 not protected by K theorem. Root Pod E PHASE7_RESULTS line37 still has reversed wording "candidates all below .0934110919 and above all other known window ratios" — should be **below ALL known window ratios** (.116945,.127298,.145288); w4 S7-05 similar reversed wording; lead `.08196` typo→`.08172655709`; Pod S root line30/85 "β≤1/16" safe but stronger exact `.08172655709`.
3. **Face-floor scope:** `H>=(2/3)n ln7` for u1-face distributions Fourier-supported in linear K⊆allowed is NOT sufficient by itself for the full-window global-minimizer TRMI target: global minimizers at s>u1 (p*,S62) are NOT in `kerR_n∩Δ`; polynomial method covers only u1-face linear-support distributions; extension to s>u1 needs a separate unproved H-floor on window global minimizers. Face `H>=L` (`p_x<=θ^{-n}`) valid only gives Δ≥0.
4. **w4 structured_subgroups bug fixed:** earlier Phase-7 `structured_subgroups.json` Hq/I/Iq/beta wrong (n3 `.567493`/I7.216 etc) was **fixed** by w4 current 15:44 version: n3 `Iq=3.147749, beta=.093411`; n4 `.278027`; n5 `.391054`; n6 direct sum `.093411`; earlier interim superseded. w4 conditional_integration script assertion-failed initially then later bounds 1/8,1/16,1/32; root Pod E PHASE7_RESULTS does not use w4 conditional numbers; w1/w5 certified. w4 own S7-05/README has reversed above/below-other-ratios wording; Pod S root absent at its cutoff but later complete root exists.
5. **Pod L:** w3 transient all-zero "orbit91" bug (`col_value None` on `kTimeLimit` treated as zero vector) fixed/removed; do NOT cite 91/all-zero; canonical 90. All resumed MILPs `kTimeLimit completed:false`; no 22-set/no upper21; alpha stays [21,22]. Lead dfs/mcmc/lex-sym incomplete/trivial not evidence. Phase6 Pod L `PHASE6_RESULTS §2` stale numerical `rho2<=4.0065661` superseded by Phase6 Pod S exact U1/U2.
6. **Minor:** Pod S w5 boolean artifact `one_plus_2u1_equals_7_over_theta:false` numeric rounding; identity `(1+2u1)θ=7` true. w2 greedy K n7,k3 invalid (4 bad messages); rate>1/3 impossible. Lead Phase7 notes `n*.098223` typo vs `δ0=.09801154512`; actual ratio `.08172655709` correct. No weak-TRMI proof any positive β; no counterexample-to-all-positive-β; no exact ratio<.0934110919; no unconditional Theta<theta bound; no complete proof.
7. **Deliverables:** lead + w1,w2,w3,w4,w5 `submission.json` present; w2 has README.md/submission.json/submission.md (10 candidates) at final; w1,w3,w4,w5 README/submission/scripts/outputs complete. Pod E root complete (PHASE7_RESULTS.json/md, BLOCKER, LEDGER, POD_REPORT, ROSTER, no README); Pod S root complete; Pod L root absent at final; Pod A/T phase7 absent. No Pod V pycache.

---

## 3. Open obligations after Phase 7

- **Weak TRMI(β):** no positive uniform β proved for all n/global minimizers on [u1,3/5]; no counterexample-to-all-positive-β; nonlinear u1 face (H floor) and s>u1 global minimizers uncontrolled; entropy floor `H>=(2/3)nln7` unproved; linear K⊥ only gives β≤.081726557 safe. Any proof of TRMI(β>0) would rigorously imply Θ(C7)<θ via verified conditional integral (quantifiers essential).
- **Exact alpha(Q_H²):** open `{21,22}`; no 22-set; no valid α≤21 proof/completed enumeration (all MILPs kTimeLimit, canonical union 90); theta-tightness open; no strict multiplicative upper below theta(Q); theta(G') SDP/H_f(Q_H) unknown.
- **H3:** universal constant open/no upper C; rigorous lower C≥1.444393 (Paley13), C≥1.3045188 (w4 U2); H3⇒F2(Q)<θ route dead (Phase6).
- **G_p:** proved `p≥p*=.1238182048518635`; `p<p*`, `G_p≥H_f`, top-k singular-product/e^{-d} conjectures open; no subθ witness.
- **Q~:** remaining5 hard `E77_6,E77_13,E77_16,E77_28,F567_O34_allones` numeric; no Q=3/Q~<θ; no `|O|=7` all-T theorem.
- **C7 corridor:** unchanged; no complete proof.

---

## 4. Worker inventory (Phase 7)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 66 files README/submission/scripts/outputs; manifest sha256 `1678141248…` 57 files; ALL_PHASE7_SELFTESTS_PASSED, PHASE7_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Conditional weak-TRMI theorem/constants verified (rigorous intervals); polynomial rate k≤n/3; ratio≥.081726557; Pod L completed:false known90 kTimeLimit; no proof |
| **c7-v-w2** | 10 candidates, README/submission.json/md, scripts, outputs (receipts 81/82 etc) | Exact p_H tie artifact corrected (p1⊗p2 lower); conditional integration verified; K-family proof/statements; face-vs-window scope; no weak-TRMI proof/counterexample |
| **c7-v-w3** | 6 candidates +7 errata, README/submission/scripts/outputs | Pod L known90 all MILPs kTimeLimit completed:false, w3 transient all-zero orbit91 retracted; alpha [21,22] open; K hit-code polynomial/rate bound valid, safe bound .081726557; no proof |
| **c7-v-w4** | 10 candidates, README/submission/scripts/outputs | Weak-TRMI conditional theorem valid; rate k≤n/3 proof; TRMI(1/16) proved only u1 uniform-code subclass; entropy floor open; no weak-TRMI proof; Pod S root absent at its cutoff (later complete) |
| **c7-v-w5** | 7 candidates, README/submission/scripts/outputs | Conditional implication valid; constants/rigorous bounds; linear K rate/ratio; no positive β proof/counterexample; prior art; no proof |

No Pod V `__pycache__`/`.pyc` remained at final check. w2 final submission and README/submission.md arrived before final validation and are integrated.

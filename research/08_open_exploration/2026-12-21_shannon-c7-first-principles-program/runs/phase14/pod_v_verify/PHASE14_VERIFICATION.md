# PHASE14_VERIFICATION — Pod V independent audit (Phase 14 / goal round 13)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 14 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-114` (`solve-p14-v`)
**Date:** 2026-12-21. All Phase-14 Pod V writes under `runs/phase14/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of Shannon capacity of C7 exist in Phase-14 material? NO.** Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

- **Sequential full-row entropy / scalar collision bound:** chain rule, exact φ(C), and R_phi definition independently verified. **R_phi positive at every tested point; minimum +.15249066 at H n3 u1 (c=.05083022); no R_phi≤0 counterexample found.** But **uniform positivity R_phi≥c n>0 remains UNPROVED; no all-n proof**. R2 surrogate positive tested (min +.08125121 at H u1, c2=.02708374) but unproved; simple 1−C bound fails at H (−.03788423). Per-coordinate proof obstructed: at H levels i=2,3 deterministic adjacent C_i=1,φ=0; cost paid at level1. Product/tensor additivity exact. Conditional TRMI/Θ only; no unconditional consequence.
- **m4 Q_H² code claims (G=Q_(1,1,2,3)):** G 343 vertices degree80 edges13720, α(G)=15 exact prior. Product A×A size225 verified zero-conflict (25,200 pairs), lifts to 11025 words in C7⁸. **NO code of size≥226 found; product225 remains best verified.** θ(G²)=θ(G)²=299.548039152 ⇒ α(G²)≤299; Schrijver θ′(G²)=θ(G²) no improvement; row-fibre clique LP321.5625/MILP120s incumbent310 dual320 weak/not tight; inertia/Hoffman useless. **Exact α(G²)∈[225,299] OPEN; no product-optimality proof; no code≥226/248/260/290; ≥300 impossible if θ correct.**
- **No theta-tightness Θ(Q_H)=θ(Q_H) proof/counterexample; no Θ(C7) bound; NO complete proof.**

**Ledger: 37 entries, 0 solution claims** = 6 lead-curated + w2 7 + w3 5 + w4 15 + w5 4 (w1 audits in `P14-W1-REPRO`). Classes `VALID_FRAGMENT=20`, `OPEN=4`, `PROVED_FRAGMENT=5`, `CONDITIONAL=1`, `PRIOR_ART=2`, `REFUTED=2`, `OTHER=1`, `OVERCLAIM=2`. All five worker submissions present and integrated.

---

## 1. Sequential row-entropy / scalar collision details

- Definitions (natural logs at s; p global minimizer; m_n=pᵀ W_s^{⊗n} p; W_xy=s^{a(x,y)}; K_x(y)=p_y W_xy/m_n row-stochastic on support; q(x,y)=p_x K_x(y)): q_i(y_i|x,y_<i) 7-symbol conditional row; chain rule H(Y|X)=Σ_x p_x H(K_x)=Σ_i E H(q_i); H(p)−L_n=H(Y|X)−nΛ_n ln(1/s)=Σ_i E H(q_i)−nΛ_n ln(1/s). C_i=Σ q_i²∈[1/7,1]; φ(C)=min Shannon entropy over Δ₇ with collision C; two-valued minimizers enumerated m≤7,k; φ(1/7)=ln7, φ(.2)=ln5, φ(.5)=ln2, φ(1)=0; φ≥−lnC≥1−C; H(q_i)≥φ(C_i). R_phi=ΣEφ(C_i)−nΛ_n ln(1/s). If R_phi≥c n>0 uniformly ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ (Phase7); no unconditional claim. R2=ΣE[−lnC_i]−target.
- **Tested values (w1/w2/w4/w5 independent agreement):** min R_phi=+.15249066 at H n3 u1: Ephi .60252771, target .45003705, Rphi +.15249066, EH .74407168, gap H−L .29403464, loss .14154397, c=.05083022. H n3 s=.6 +.19729846; H×H n6 +.30498133 (=2R_H); H³ +.45747199; H^{⊗m}=m*.15249066>0; p1 +.32795693; p2 +.43168535; p1² +.65591386; p1³ +.98387080; p1⊗p2 +.75964228; uniform n1/2/3 +.73993289/+1.47986578/+2.21979867; p1⁴+1.31182773;p1⁵+1.639785;p1⁶+1.967742;p2²+.86337070;p2³+1.295056;p1²⊗p2+1.08759921;p1²⊗p2²+1.519285; S62+.40748063; **S65 corrected +.43965000** (m=.02876547253323668,Ephi.70813756,target.26848756,EH.71163395,gap.44999536); p*+.48309750; S20+.35922273; S20²+.71844545; n1 BranchA+.32912720; Kperp n4+.94504581. w2 76 points any_R≤0 false min H u1 (30 n2 LP vertices+10 mixtures,15 n3 LP vertices+8 mixtures); w4 21 rows all positive; w1 19 rows; chain residual ≤2e−15. Note many s=.6 points are local non-global KKT; positivity evidence only, not global certification.
- **R2:** positive tested min H u1 +.08125121 (c2=.02708374); p2 .311469; S62 .287901; S65 .315645; p* .343801; uniform n .703599n; unproved uniformly. **R1=ΣE[1−C_i]−target:** at H u1 = −.03788423 even though true Rphi+.152491 ⇒ 1−C bound too weak, cannot prove.
- **Exact tensor additivity:** q_{p⊗r}=q_p⊗q_r; C_i sequence concatenates; R_phi additive (and R2), verified diffs ~1e−15. Product positivity only; not general proof.
- **Per-coordinate obstruction:** q_i support≤3 (y_i∈{x_i,x_i±1}), C_i≥1/3; −lnC_i≥g(p)=−ln(1−2p+2p²), but g(p)<p ln(1/s) for p>p* (.7629 at u1, .7899 at .6). At H u1 levels i=2,3 deterministic adjacent: E_adj=.254749, E_H=0, C_i=1, φ=0 vs positive target; cost paid at level1 Ephi=.602528. Pointwise/per-coordinate proof impossible; global cross-coordinate/prefix/KKT structure required. No Rphi≤0 counterexample; unproved uniformly; no promotion to TRMI/Θ.

---

## 2. m4 Q_H² code details

- G=Q_H rep(1,1,2,3): 343 vertices, degree80, edges13720 undirected, simple symmetric loopless regular; α(G)=15 exact prior (verified15 witness 0 conflicts). G²=G⊠G: 117649 vertices, degree6400. H=<1,1,2,3> size7,H∩D4={0}; H² order49; preimage of independent set in G² independent in C7⁸ size49m.
- **Product baseline:** A×A size225 in G²; all25200 pairs verified conflict-free by w1/w3/w4/w5; not improved. Lift 49*225=11025 words (105²) verified zero-conflict in C7⁸; targets226→11074,248→12152 not reached. Rates 105^{1/4}=11025^{1/8}=3.201085873 < carried lower3.258840745; no corridor movement.
- **Search negative:** w2 row-fibre ILS ~110s best225 found_gain false full product witness; N_closed(A)=all343; all225 single-removal greedy refills none>225; random destroy-repair k1..8 none; neighbor counts outside A:328 vertices (1:2,2:52,3:115,4:82,5:50,6:19,7:7,8:1). w3 structural: full row15 forces adjacent rows empty (maximal independent dominating); sampled46 maximum IS G: private-neighbor rows form clique, max independent private subset≤1 ⇒ single-row reduction gain≤0 in samples; not exhaustive; no construction>225; no proof product optimal.
- **Upper bounds:** θ(G)=θ′(G)=17.3074561721846 (w4 current corrected; numerical LP not exact certificate); θ(G²)=θ(G)²=299.5480391520896 ⇒ α(G²)≤299. θ′(G²)=θ(G²)=299.548039152 via tensor nonnegative optimal θ′ primal X_G⊗X_G; no Schrijver improvement. Inertia(43705,73944,0), Hoffman20048 weak. α(C7⁸) theta ceiling floorθ⁸=14677 /49→299 same. **Row-fibre relaxation:**14798 maximal cliques of G (sizes7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343; clique number16); scalar m_x∈[0,15], Σ_{x∈C}m_x≤15; LP upper321.5625; HiGHS MILP120s kTimeLimit incumbent sum_m310 (counts0:52,1:272,2:19; scalar incumbent NOT realizable as a code/row-fibre) dual upper320; both above225/299, not tight. Exact α(G²)∈[225,299] OPEN; no product-optimality proof; no theta-tightness proof/counterexample; no code≥226/248/260/290; ≥300 impossible if θ correct.

---

## 3. Corrections / hygiene

- **S65 outlier:** Pod E w4 row Rphi=.42944103,m=.028770445614 is OUTLIER wrong support/weights; correct exact KKT S65 m=.02876547253323668,Rphi=+.43965000,Ephi.70813756,target.26848756,EH.71163395,gap.44999536; w1/w2/w5 agree; root flags w4 row; do not cite. Min remains H u1+.15249066; all-positive unaffected.
- **Transient bugs corrected:** w2 initial `01_rphi_search.json` had wrong sequential values for n≥2 (prefix recursion bug) corrected17:26:41-45 matches pilot/w1/w4; w4 transient `sequential_phi.json` huge Ephi for p2/p1 before correction; w1 initial row audit transient Ephi=inf/target mismatch at17:26:11 corrected17:26:48-59; w5 PTC PASS6/6, pilot within6e−6, grid bounds. Pod S w4 initial draft S_size81/θ′6797.59/19.8 buggy rejected by w5, replaced corrected θ=θ′17.3074561721846; residual S_size field81 vs degree80 typo (81 includes zero coset) not used.
- **Quantifiers:** Positivity tested only; many s=.6 candidates local non-global KKT; w2 “min per n n2 +.35922273 at S20 .6” is local non-global, global-u1 min p2+.43168535; distinguish. Rphi/R2 unproved uniformly; no certified-global counterexample; no TRMI/Θ promotion.
- **Carried:** α(Q_H²)=21 exact finite old Q3 (four independent kInfeasible runs; α(G′)=20; no22-set); m4 phase13 alpha valid (1123=15,0123=14,1122=14,1113=15,1112=15,0112∈{14,15}; non-tight0113=14,0012=10); α(C7⁴)=108 NOT exact/never upper (authority108≤α≤112, Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2≥.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4. H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. True entropy gap/weak TRMI/collision/PZ open/unrefuted; CE positivity refuted Phase11; Fourier-width refuted all n; Gibbs dual upper-bound wrong direction. No Θ(C7) bound/corridor movement (3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954).
- **Pods/hygiene:** Phase14 dirs Pod E/S/V; no Pod A/L/T phase14. Pod E/S roots complete (PHASE14_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); all five Pod V worker submissions present/integrated. Binary hygiene flags: Pod S w2/w3 wrote `.npy/.npz` binary outputs (ind_E_1123_ils.npy,maxsets_sample.npy etc); not used as proof; no Pod V pycache. **NO complete proof.**

---

## 4. Worker inventory (Phase 14)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 98 files README/submission/scripts/outputs; manifest sha256 `a2f65e5a…` 94 files; ALL_PHASE14_SELFTESTS_PASSED, PHASE14_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Own sequential Rphi audit matches pilot; per-coordinate obstruction; m4 Q_H² product225/lift11025/no≥226/α∈[225,299] open; no proof |
| **c7-v-w2** | 7 entries, README/submission/scripts/outputs, Pod E snapshot | Independent chain/φ/pilot; 76-point search all positive min H u1+.15249066; R2 min+.081251, R1 fails H; uniform proof missing; S65 outlier flagged; root honest |
| **c7-v-w3** | 5 candidates, README/submission/scripts/outputs | Pod L phase14 absent; G343v deg80 α15; product225 zero-conflict; lift11025; no code≥226; θ(G²)=299.548⇒α≤299; row-fibre LP/MILP weak; α(G²)[225,299] open; no proof |
| **c7-v-w4** | 15 candidates, README/submission/scripts/outputs | Independent sequential rows/φ matches; all-positive/unproved; S65 outlier excluded; Q_H² product/search/upper audit; no proof |
| **c7-v-w5** | 4 candidates, README/submission/scripts/outputs | Independent sequential check uniform/H/p1 matches; m4 Q_H² baseline/lift/theta; prior art/hygiene; S65 correction; no proof |

All five worker submissions integrated. No Pod V `__pycache__`/`.pyc` remained.

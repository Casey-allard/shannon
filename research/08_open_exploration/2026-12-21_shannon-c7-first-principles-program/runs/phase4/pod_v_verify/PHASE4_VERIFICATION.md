# PHASE4_VERIFICATION — Pod V independent audit (Phase 4 / goal round 3)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 4 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-71` (`solve-p4-v`)
**Date:** 2026-12-21. All Phase-4 Pod V writes under `runs/phase4/pod_v_verify/`; earlier phases and other pods read-only; no git/installs/protected paths; no pycache in Pod V scope; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof exist in Phase-4 material? NO.**

- Audited Phase-4 results of Pod L/Q_H, Pod T/Q~, Pod A/G_p, Pod S/Q_H closure probes, Pod E/TRMI; all five Pod V workers delivered final submissions (w1–w5).
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
- **Ledger: 46 entries, 0 solution claims** = 9 lead-curated (3 anchors/targets + 6 Phase-4 syntheses) + w2 6 + w3 7 + w4 17 + w5 7; w1 exact audits recorded in curated `P4-W1-REPRO`. Classes: `VALID_FRAGMENT=14`, `PROVED_FRAGMENT=8`, `CONDITIONAL=8`, `REFUTED=2`, `OPEN=5`, `PRIOR_ART=3`, `OTHER=2`, `OVERCLAIM=4`.
- **New rigorous finite theorem (Q_H):** `21 <= alpha(Q_H^2) <= 22`, exact open `{21,22}`; `alpha(G') in [20,21]`; no 22-set found.
- **New exact tensor seals (T):** FOUR hard 77-escape tensors — `E77_9_rank(7,7,7)_sz33`, `E77_20_rank(7,7,6)_sz34`, `E77_8_rank(7,7,6)_sz34`, `E77_30_rank(7,7,6)_sz34` — have full 64-equation Krawczyk64 real D4 certificates, independently verified by exact-rational Fraction interval arithmetic (w3 and w1); hence `Q(T)>=4`, `Q~(T)>=4`, `H(T)>=4>theta` for every admissible M1–M3 H. New all-T threshold: every sound P3/77 tensor with ≤6 off-diagonal triples is coordinate-sealed `Q(T)>=4`.
- **New proved analytic theorem (A):** block-identity Schatten lemma `Σσ_i(M)^p >= d n^p` for `0<p<=1` (w4, via Rotfel'd–Thompson subadditivity + phase-averaging pinching) ⇒ `G_p(G)>=n^p` for `0<p<=1`; `n^p` conjecture resolved TRUE on `0<p<=1`. For C7, `G_p(C7)>=7^p`, hence `G_p(C7)>=theta(C7)` for all `p>=ln(theta)/ln7=0.6162986961`. Remaining `p<0.6162986961` and `G_p>=H_f` open. No sub-θ G_p/fractional-Haemers witness.
- **Q_H theta-tightness OPEN; no strict multiplicative upper bound below theta(Q_H).** Only one-way `Theta(Q_H)=theta(Q_H) ⇒ Theta(C7)=theta(C7)` proven (converse not).
- **TRMI(1/8) OPEN**; no all-n proof, no certified-global counterexample in window; Endpoint-MGF sufficient reduction for RENYI(3/2) unproved; K1 n=2 exact rational lower bound replayed.
- **S finite-level only:** `rho2(Q)=4=alpha(Q)` (certified `4<=rho2(Q)<=4.00657<theta(Q)`) and `VSC(Q)<theta(Q)` separate Q at finite level; conditional all-n closure if H3 holds with `C<theta(Q)/4=1.3041886882` (e.g. C=5/4) gives `F2(Q)<=4C<=5<theta(Q)`; H3 open; separates Q only, not C7.
- No finite-level number promoted to a Theta bound. All corrections recorded §2.

---

## 1. Detailed audited results

### 1.1 Q_H — alpha(Q_H²) rigorous [21,22] (Pod L; w1,w2,w3,w4,w5, lead)
- Exact known: all eight Q_H one GL(2,7) class; 49 vertices, 637 edges, 26-regular, Aut order294 rank-11 scheme; `alpha(Q)=4` (735 max 4-sets), `omega=8`, 1379 maximal cliques = 49 size8 + 1330 size7; exact `theta(Q)=theta(C7)^3/7=-35+98y-42y^2` in Q(y) for all 8; `theta(Q²)=theta(Q)^2=27.214530150240957`; `theta'=Delsarte=theta` on Q and Q²; fractional clique cover `49/8=6.125`; complement theta 9.3928.
- **Upper 22 chain (new; independently verified):**
  1. Row-fibre ILP: for independent S in Q², `m_x=|S_x| in {0..4}`, `Σ_{x in C} m_x <= alpha(Q)=4` for every clique C (all 1379); ILP max `Σm_x = 23` (LP 24.5). w1/w2/w3/w4/w5 agree.
  2. Every size-23 row-fibre optimum is 0/1: by vertex-transitivity `m_x>=2` can be moved to `m_0>=2`; MILP with `m_0>=2` max 22 (`m_0>=3→19`, `m_0>=4→16`); w2 49 MILPs show for no x a sum-23 solution with `m_x>=2`; w1 binary `2z<=m`, sum m=23 max sum z=0.
  3. All 0/1 supports of size23 form **one Aut(Q)-orbit of size 147** (Aut order294, stabilizer2; all147 clique-valid). Binary MILP sum z=23 + clique constraints + no-good cuts for all 147 is INFEASIBLE (HiGHS status2; w1 26.9s, w2 28.3s, w5 34.97s; lead/w3 agree). w1 earlier partial 78/orbit78 was an incomplete time-limited enumeration; true 147.
  4. A 0/1 support lifts to a 23-set iff graph homomorphism `Q[S0] -> complement(Q)` exists (`f(x')-f(x) notin S0` on the 128 edges of `Q[S0]`; 23 vertices, 204 triangles, 101 K4s, 22 allowed nonedge differences). Independent exhaustive AC-3/MRV backtracking UNSAT: w1 own code nodes23 0.75s; w2 two orbit reps nodes1128 (97s/152s); w5 nodes173 3.46s; w3 MAC no hom; lead C++ nodes1128. Therefore no 23-set, **alpha(Q²)<=22**.
- **Lower 21:** Phase-3 verified 21-set zero conflicts (210 pairs); explicit lift 1029 words C7⁶ zero conflicts rate 3.1773805236628263 < corridor lower; `Q³` product 84-set rate 4.379519; all-n `Theta(Q)>=sqrt21=4.582575694956`. No 22-set found (w1 ILS 4×150s from 21-set no improvement; w5 min-conflicts non-exhaustive; support MILP timeouts). Exact alpha(Q²) OPEN in {21,22}.
- **No asymptotic promotion:** alpha supermultiplicative; `sqrt22=4.690<theta(Q)=5.216754753`; finite defect `delta2>=1-22/theta(Q)^2=0.1916083108`, `phi2>=0.00421115351` finite only. Best Q-derived lift unchanged 1029 words C7⁶ rate 3.1773805 < corridor lower; threshold `B³/7≈4.9438` not reached.
- Theta-tightness OPEN: no all-n family toward theta(Q); no multiplicative upper bound below theta(Q); `theta(G')` SDP unsolved (K order72, 27 irreps/1672 cols, 6759 edge orbits; bases max err6.36e-14, barrier stalled y~1915); `omega(G')=64`, fractional clique cover≥26.125>26; `alpha(G') in [20,21]`; fractional Haemers only `sqrt21<=Theta(Q)<=H_f<=6.125` (no d/s<5.21675).
- Conditional implication ONE-WAY only: `Theta(Q)=theta(Q) ⇒ Theta(C7)=theta(C7)` via `Theta(C7)>=(7Theta(Q))^{1/3}`; contrapositive `Theta(C7)<theta ⇒ Theta(Q)<=Theta(C7)^3/7<theta(Q)`; converse not proved. Final Pod L root docs correct one-way; no "iff".
- Delsarte parity integer: M=27 timed out 60s then 240s (status1, no infeasibility); M=26 feasible necessary only (45 vars, C sum325=RHS); w2 rebuild true min Fourier over dual reps `+0.085805>=0` (lead reported −25.83 sign/index bug); no bound.
- Lead exact alpha=24 MILP retraction carried (only 98 fibre constraints; 24-set 76 conflicts); `alpha=23,24,27` all excluded by upper22.

### 1.2 Pod T — sparse Q~ (w1, w3; root 14:44 + later audits)
- **Four hard-77 exact seals:** full 64-equation Krawczyk64 (all64 D4 equations, 64×64 maps-only rank, general non-symmetric maps, rational center den1e6, B den1e8):
  - `E77_9_rank(7,7,7)_sz33` (33 offdiag, 40 nnz): w1 exact-rational margin 3.0577018e-7 (R=1e-6); w3 margin 9.556791401e-11 (R=1e-10).
  - `E77_20_rank(7,7,6)_sz34`: w1 3.5806821e-7; w3 9.989350789e-11.
  - `E77_8_rank(7,7,6)_sz34`: w1 4.44709995e-7; w3 9.984913895e-11.
  - `E77_30_rank(7,7,6)_sz34`: w1 4.78762424e-9; w3 9.991614683e-11.
  Strict rational interval Krawczyk inclusion `K(X)⊂int(X)` ⇒ real `(A⊗B⊗C)T=D4` ⇒ `Q(T)>=4` over R/C ⇒ `H(T)>=Q~(T)>=Q(T)>=4>theta` for all admissible M1–M3 H. New exact seals beyond Phase 3 (which had E77 O7 only/others numeric). Remaining 11 hard77 numeric-only: E77_0,2,6,7,10,11,13,16,17,24,28.
- **9 exact P3 certificates** independently verified over Q by w3: coordinate-W exact D4 for P3rec0 (W[1,3,4,6]), rec1 [1,3,5,6], rec5 [1,3,4,6], rec7 [0,2,4,6], rec12 [1,2,4,6], rec14 [0,2,4,6]; persisted exact block A=B maps for rec2 blocks [[0,2],[1],[3,4,6],[5]], rec3 [[0,1,2,4],[3],[5],[6]], rec4 [[0,4],[1,2],[3,6],[5]] (resolves phase-2 unpersisted-maps errata). Remaining hard P3 rec6,8,9,10,11,13,15 numeric only (ranks51–59); O34_allones F567 numeric only (general max rank58–59, sym37–39); no full-rank point.
- **Threshold theorem:** minimum coordinate-blocking set is 7 in both P3 offdiag56 and F357 offdiag70 universes; every sound P3/77 tensor with ≤6 nonzero off-diagonal triples (support≤13) has an unblocked 4-subset W ⇒ coordinate projection `D4<=T` for every tensor on that stratum with nonzero diagonal ⇒ `Q(T)>=4`; sharp at7 (O7 blocks all35 W). Valid for P3 and all three 77 families.
- w4 420-candidate D4-failure screen: numeric diagnostic only (no Q=3 proof, no Q≥4); Rényi flattening entropies α=2,3,5,∞ violate M1 on explicit restriction; Koszul border-rank LB7 does NOT lower-bound subrank Q~; 30+30 new size7 blocking supports ranks(7,7,7); exceptional coordblock_p3_23_ones numeric only.
- No Q(T)=3 witness, no certified Q~(T)<theta, no admissible H(T)<theta, no new tensor/geometric spectral point, no corridor move. ML-P2 open.
- **Erratum:** w2 Phase-4 block-partition scan INVALID (see §2).

### 1.3 Pod A — G_p / fractional Haemers (w4 proof; w5 audit; lead check; root PHASE4_RESULTS)
- **Theorem 4.4 block-identity Schatten lemma — PROVED** (w4 README/submission 14:47:23; analytic proof modulo classical Rotfel'd–Thompson inequality; not proof-assistant formalized):
  - Theorem 4.1 Rotfel'd–Thompson: for concave f with f(0)=0, `Σ f(σ_i(A+B)) <= Σf(σ_i(A))+Σf(σ_i(B))`; for `0<p<=1`, `||A+B||_p^p <= ||A||_p^p+||B||_p^p` (classical Rotfel'd 1969/Thompson 1976).
  - Theorem 4.2 pinching: `P_i` orthogonal rank d summing to I, `E(M)=ΣP_i M P_i`, `ω=e^{2πi/n}`, `Z=Σω^i P_i` unitary; `Z^k M Z^{-k}` block (i,j)=ω^{k(i-j)}M_ij; averaging gives `E(M)=1/n Σ Z^k M Z^{-k}`; iterated Rotfel'd gives `||E(M)||_p^p <= n^{-p} Σ||Z^k M Z^{-k}||_p^p = n^{1-p}||M||_p^p`.
  - Corollary 4.3: if every d×d diagonal block of M is I_d then E(M)=I_{nd}, `||E(M)||_p^p=nd`; hence `nd <= n^{1-p}||M||_p^p` ⇒ `||M||_p^p >= d n^p`.
  - Corollary 4.4: every d-representation has diagonal blocks I_d ⇒ `G_p(G)>=n^p` for `0<p<=1`. **This resolves Phase-2/3 open n^p conjecture TRUE for 0<p<=1** (p≥1: G_p=n). Numerical sanity: w4 subadditivity 30,000 pairs/p, pinching 4000 matrices/setting, 0 violations; w5 read-only rerun identical (`w4_pinching_test_rerun.txt`).
- For C7: `G_p(C7)>=7^p` (0<p<=1); `G_p(C7)<theta(C7)` impossible for `p>=log_7(theta)=0.6162986961`. Combined `3.2588407547461085<=G_p(C7)<=3.5*2^p`; best explicit d2 N7 clique witness `3.5*2^p` (p=.005 3.512151; p=.02 3.548858; p=.1 3.751207; p=.5 4.949747; p=1 7) all >theta. Remaining open `p<0.6162986961` window `[max(7^p,3.2588407547461085),3.5*2^p]`; `G_p>=H_f=3.5` open (7^p→1); no rank≥8 d2 lower bound. No subtheta G_p(C7) witness.
- **Q_H probes:** G_p(Q_H) best explicit exact upper 6.398402 (d3 clique cover19)>theta(Q)=5.216754753; d1 7.068439, d2 6.565911; d3 M not persisted (reproducibility gap); block-circulant/seeded searches 36–48 worse; no subtheta. PSD box: independent rank5 strict Gram witness (U 49×5, diag1±4e-16, 1078 ordered nonedges max −0.0590997<0) ⇒ `r_+(Q_H)<=5`; `r_+(Q_H) in [3,5]`; `Phi_box(Q_H)=1+r_+ in [4,6]>theta(Q)` no strict bound; r4 best max nonedge +0.002254 (w5)/+0.007847 (lead) invalid numeric only, no impossibility proof. Fractional Haemers/minrank: natural I+cA minrank probes F2/F3/F5/F7/F11/F13/F17=49,30,43,35,43,37,43; random symmetric ≥46; circulant49; no fitting rank≤5. Lead `qh_minrank_factor_search` r7/r8 success contradicted by persisted matrices (r7 max nonedge1.137, r8 1.146, diag err ~3-5e-10; stale/mismatched JSON reporting bug; do not cite). w1 F2 minrank1 bug (no allowed-orbit nonzero enforcement; rank1 impossible with support S0 size27). `H_f(Q_H)` unknown `>=sqrt21`.
- w5's earlier "no proof / overclaim" flag on w4 was based on pre-14:47 files; w4 README/submission proof exists and lead algebra audit accepts `PROVED_FRAGMENT`. w5 ledger entry `P4-PINCHING-NP` remains stale OPEN; superseded by curated `P4-RESULT-A`.

### 1.4 Pod S — Q_H closure probes; Pod E — TRMI(1/8)
- Pod S Phase-4 root docs complete (PHASE4_RESULTS, README, BLOCKER, LEDGER, POD_REPORT.json/md, ROSTER). No new all-graph monotone multiplicative functional/closure with certified strict value on Q below theta(Q); no new valid spectral point; monomial candidates with F(Q)=sqrt21 invalid (20–31 α/monotonicity violations); no translation-invariant rank≤4 PSD box witness. **Finite-level local separations:** Lasserre-2 `rho2(Q)=4=alpha(Q)` (primal/dual residual certificate `4<=rho2(Q)<=4.00657<theta(Q)`, gap1.21675); `VSC(Q)=5.07863647` CLARABEL / `5.07863466` SCS `<theta(Q)` gap0.13812 (2.65%). Neither is all-n multiplicative.
- **Conditional all-n closure (Q only):** if open H3 `rho2(G box H)<=C rho2(G)rho2(H)` holds with `C<theta(Q)/rho2(Q)=5.216754753/4=1.3041886882` (in particular C=5/4=1.25), then `F2(Q)=lim rho2(Q^n)^{1/n}` satisfies `Theta(Q)<=F2(Q)<=C rho2(Q)<=5<theta(Q)`; under H3 F2(Q) multiplicative/monotone/normalized (H2 proved); H3 OPEN (observed sup ratio1.25; C5² forces C≥5/4); even granting H3 this separates Q only, not C7. Root PHASE4_RESULTS still lists `alpha(Q^2) in [21,23]` — STALE; authoritative [21,22], alpha(G') in [20,21].
- Pod E Phase-4 root PHASE4_RESULTS/POD_REPORT absent at final snapshot; worker submissions present. Scope TRMI(1/8) only; EOH not revived; weighted-C5 NOT A PROOF ROUTE not revived. No all-n TRMI proof, no certified-global counterexample inside `[u1,3/5]` at n=3/4; no new global certificate.
  - K1 n=2 exact rational lower-bound certificate replayed PASS: `m_K1>=92765173/1000000000=.092765173`, gap to m2=143104/1534511 is .000491897 (0.527%); closes79.5% DNN gap, no global cert. K1 n=3 incomplete; KKT-MILP n=2 four cases timeout 30s no dual bound; K1 H40 crashed KeyError; DNN .10110185 vs candidate .10284841 not ruled out; p*/n2 s<1/n3/n4 no global cert.
  - New **Endpoint-MGF all-n sufficient reduction** (w1, independently recomputed w4): `M_b(p,s,n)<=e^{4H(p)} m_n(s)^{9/2}`, `M_b=q_x+A s^{1/2}+B s^{n/2}`, `A=[n(1-q_x)-nLambda]/(n-1)`, `B=[nLambda-(1-q_x)]/(n-1)`, n≥2; n=1 `M_b=q_x+(1-q_x)s^{1/2}`; `Dconv:=2lnM_b-ln m_n <= 8nDelta` implies RENYI(3/2)⇒TRMI. Unproved all-n; S62 ratio 1.0035219676, S65 1.081157795; fails outside-window n2 crystals/n3≥.62. RENYI(3/2) window min1.1532028558 at p*, S62 1.0043896190, S65 1.0819886889; crystals fail .490878/.492454/.492481. Boundaries: n2 TRMI root .659498565797 (bracket) vs RENYI .658651284049; n3 p* TRMI .61547246 (1e-7) vs RENYI ~.6151; RENYI strictly stronger, fails narrow outside-window intervals where TRMI holds. Local KKT/SOSC scans no violation; no all-n proof.

---

## 2. Adversarial corrections / errata register (also `P4-CORR-REGISTER`)

1. **Pod T w2 phase-4 block-partition scan INVALID** (`screen_phase4.py eval_M` loops over x,y in 0/1 row vectors from `blocks_to_rows`, not vertex indices; all A=B 8400-partition / 60 random general AB negatives unreliable). Direct counterexamples: persisted exact A=B maps for P3rec2/3/4 verify over Q while w2 claimed no block cert. Root Pod T PHASE4_RESULTS item6 repeats invalid negative — must be removed/corrected. w2 coordinate screen (rec0/rec1 Ws exact) and LS residuals remain valid.
2. Pod T root statuses E77_8/E77_30 should be updated ACCEPTED (w1/w3 exact rational Krawczyk64 audits); all four E77_9/20/8/30 sealed Q≥4; remaining11 hard77 numeric.
3. Pod S PHASE4_RESULTS states `alpha(Q^2) in [21,23]` STALE → update `[21,22]`, `alpha(G') in [20,21]`.
4. w1 `qh_rowlp.json` earlier `lp_bound=23` was ILP value (true LP 24.5) mislabel; corrected. w1 partial support enumeration 78/orbit78 incomplete; true one orbit147.
5. Lead Delsarte parity M=26 reported `min_fourier=-25.83` sign/index verification bug; w2 true min `+0.085805>=0` sum325; M=27 timeout no infeasibility; necessary only no bound.
6. Pod A lead `qh_minrank_factor_search` r7/r8 "success_approx true" contradicted by persisted matrices (r7 max nonedge1.137, r8 1.146; success_approx false; stale/mismatched JSON reporting bug) — do not cite. w1 F2 minrank1 bug; w1 Fourier nuclear rank/d=49 not fractional Haemers; w1 log values 4.959–6.613 residual norms not bounds.
7. w4 G_p(Q_H) d3 best6.398402 M not persisted (reproducibility gap; still >theta).
8. w5 flag "w4 block lemma overclaim/no proof" outdated: w4 README/submission proof appeared 14:47:23; lead algebra audit accepts proof as `PROVED_FRAGMENT` using classical Rotfel'd–Thompson + pinching (not proof-assistant formalized). w5 ledger `P4-PINCHING-NP` remains stale OPEN; superseded by `P4-RESULT-A`.
9. w4 candidate S4-01 "Pod S absent" based on earlier snapshot; Pod S root docs complete by final. Pod E root PHASE4_RESULTS/POD_REPORT still absent at final snapshot (worker submissions w1/w2 etc present). Pod A root has PHASE4_RESULTS/ROSTER/STATUS but no POD_REPORT/BLOCKER/LEDGER at final.
10. Hygiene: Pod A worker c7-a-w5 created `__pycache__/qh_core.cpython-315.pyc` at 14:41:23 (reported); no Pod V pycache. Pod T lacks POD_REPORT; root docs PHASE4_RESULTS/BLOCKER/LEDGER/ROSTER present.
11. **n^p conjecture now PROVED true for 0<p<=1** (w4 Theorem 4.4); w5's earlier "OPEN" superseded. G_p(C7)>=theta only for p>=0.6162986961; small p and G_p>=H_f open.
12. Finite local relaxations `rho2(Q)=4`, `VSC(Q)<theta(Q)` are NOT all-n bounds; conditional `F2(Q)<theta(Q)` requires H3 C<1.3041886882. One-way implication only (no iff). Lead exact alpha=24 MILP retraction carried; alpha(Q^2) exact open {21,22}; prior stale [21,24]/[21,23]/[20,27] all superseded.

---

## 3. Open obligations after Phase 4

- **Q_H alpha(Q²):** decide 21 vs 22 (find 22-set or prove none; exhaustive support/hom search closed 23; no 22-set found). Finite only; does not bound Theta(Q) asymptotically.
- **Q_H theta-tightness:** prove Theta(Q)=theta(Q) (all-n code family at rate5.21675) or strict multiplicative upper bound below theta(Q); theta(G') SDP unsolved; H_f(Q_H) unknown; conditional F2(Q)<theta(Q) needs H3 C<1.3041886882.
- **Sparse Q~:** remaining 11 hard77, 7 hard P3, F567 O34 numeric-only; seek Q(T)=3 or Q~<theta or proof Q~>=7/2; full-rank Krawczyk64/exact maps for hard cases.
- **G_p:** G_p(C7)>=theta for p<0.6162986961 unproved; G_p>=H_f=3.5 open; no subtheta G_p(Q_H)/fractional-Haemers witness; fractional Haemers H_f(Q_H) general d open.
- **TRMI(1/8):** all-n proof (RENYI(3/2)/Endpoint-MGF or other) or certified-global counterexample in window; global cert p*/n2 s<1/n3/n4 open; EOH out of scope.
- **C7 corridor:** unchanged; no complete proof exists.

---

## 4. Worker/harness inventory (Phase 4)

| Worker | Deliverables / receipts | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 54 files: README/submission.json/md, shannon_calib, scripts, outputs; hash manifest sha256 `4f03f87c…` 50 files; ALL_PHASE4_SELFTESTS_PASSED, PHASE4_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Full alpha(Q²)≤22 own-code chain accepted; four hard77 Krawczyk64 exact rational audits accepted; baseline Q_H exact; no complete proof |
| **c7-v-w2** | 6 audited entries + 8 doc issues, README/submission, scripts40,41,42,45,51,52, outputs50,51,52 | Upper22 chain independently audited/accepted (own two-rep CSP UNSAT nodes1128); Delsarte M26 sign bug; one-way implication; root honest; no exact alpha/no strict bound |
| **c7-v-w3** | 7 candidates + 10 errata, README/submission, scripts, outputs | Exact rational Krawczyk64 audits for four E77 hard77 tensors; all 9 P3 certs verified; w2 block-scan bug/retraction; threshold theorem logic valid; no Q=3/no complete proof |
| **c7-v-w4** | 17 candidates, README/submission, scripts, outputs | TRMI/RENYI open; Endpoint-MGF reduction derived; K1 n2 replay; boundaries; no global cert; Pod S snapshot earlier absent (later docs present); no proof |
| **c7-v-w5** | 7 candidates, README/submission, scripts, outputs | Independent alpha(Q²)≤22 chain; Q_H box r5 witness, G_p 6.398402>thetaQ, lead r7/r8 contradicted, w1 minrank1 bug; n^p flag outdated (proof later); prior art cycle18 S18.1; no proof |

No Pod V `__pycache__`/`.pyc` remained at final check. All five workers delivered README.md, submission.json, submission.md, scripts/, outputs/.

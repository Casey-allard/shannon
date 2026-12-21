# Prior-art ledger for Pod S (w5 calibration support)

Repo-relative paths; all sources are read-only.  The entries below are diagnostics,
not stop signs: they record which exact relaxation / hidden assumption already
failed, and where the recorded numbers live.

---

## 1. Type-refined fractional-Haemers kill (W-01)

- **Status: closed; logical kill recorded.** `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md:5` (status),
  `:34-37` (uniform-C5 calibration FAILS), `:219-241` (§5 logical kill), `:319-321` (conclusion).
- **Exact failing calibration numbers** (`.../weighted-c5-type-adaptive/README.md:226-228`):
  - `H_f(C5) = 5/2 = 2.5 != sqrt(5) = 5^{1/2}` (n=1),
  - `H_f(C5^2) >= 21/4 = 5.25 != 5` (n=2, record Cycle-21 orbit LP),
  - fractional-clique-cover LP surrogate of `C5^2 = 25/4 = 6.25 != 5`.
- **Consequence** (`.../weighted-c5-type-adaptive/README.md:250,307`): G1 FAIL (exact calibration);
  the relaxation is a valid upper bound (does not over-kill C5) but is not exact at uniform C5,
  so the type-refined fractional-Haemers route is killed as the calibrated type-adaptive candidate.
- **Summary / independent status**: `memory/WORKING_STATE.md:41`; `.../weighted-c5-type-adaptive/README.md:8`
  (Lean `fracHaemers_oddCycle`, `ShannonC7/StructuralBounds.lean:3444`, gives `H_f(C5)=5/2`).
- **Related exact n=2 value**: `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/sift/cycle21_sift.md:20`
  (`C5_sq = 21/4 > 5`), `:21` (`C7_sq = 43/4 > 10.5`).
- **Structural reason**: `H_f` is not a spectral point (it equals `5/2 > sqrt(5)` on C5);
  it is only a valid multiplicative upper bound.  See
  `.../weighted-c5-type-adaptive/README.md:132,139`.

## 2. Uniform-C5 calibration traps

- **G1 is equality-or-above, not just validity**: `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:72`
  ("must not over-kill C5: candidate must give Theta(C5)=sqrt5, or at least c >= sqrt5";
  known points give 2.5 or 2.236).  `:73` G27 gate: `<=7`, not `>=7.31`.
- **Fractional clique cover / fractional Haemers pass validity but fail exact C5**:
  `.../spectral_synth/README.md:41` (values 2.5 on C5, 7/3 on C5bar), `:98` (tensor pullbacks `>= H_f=3.5`).
- **Vrana log-convex/probabilistic-refinement interpolation collapses**:
  `.../spectral_synth/README.md:96` — at a vertex-transitive graph the refinement-maximizing P is
  uniform (Cycle 23 Prop B23.2), so the interpolant's value at C7 is the geometric mean of the
  endpoints; both endpoints are `>= theta`, so no mean/interpolation of known points enters the window.
  Also `.../spectral_synth/README.md:45`, `:52` (strict complement surplus), `:53` (G1-tight case).
- **Uniform corner "minimax collapse"** (Cycle 8 Thm B8.1):
  `research/06_socratic_steps/socratic_step19_blackboard/review/05_c7_new_math_cycle01-19.md:213` —
  any Aut-invariant convex corner has entropy max at uniform; every radial/geometric interpolation
  between TH and VP with lambda>0 violates the product condition on C5^2 and breaks G1;
  any corner beating theta on C7 must be asymmetric (enlarge on C7, shrink on C7bar).
- **Concrete failed uniform-corner candidates** (refutations, not just screens):
  `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md:15`
  — complement-reflection `F_t` has `f_t(C7)<theta(C7)` and passes the scalar window but fails P3
  on `Kbar_2=K_1⊔K_1` and makes `f_t(P_6)<alpha(P_6)` for every `t>0`, so refuted;
  `:19` — induced-perfect-subgraph saturation `C_loc` gives `f_loc(C5)=2<sqrt5`,
  fails the scalar lower bound and C2 explicitly on `C5⊠C5` (independent 5-set mass 5/4>1).
  Prior-art search notes: `.../theory_convex_corner.md:201-208`.
- **Finite-level C5 "deficit" is not a counterexample to G1**: `CE3`/3-point continuous-torus SDP
  dips below sqrt5 at `C5^3`: `C5^3 = 10.914643` (root `2.218213 < sqrt5`), while every fixed-level
  continuous-torus bound is locked asymptotically to `>= vartheta(C7)` by discrete embedding:
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod1_transplant/subteams/g4_hyperbolic_and_torus/r2_p1g4_w4/README.md:8,59`.
  This is a finite-level-only deficit, not a multiplicative spectral-point evaluation.
- **Split-closure calibration trap** (current campaign Pod V audit):
  `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_v_verify/c7-v-w2/README.md:24`
  records `VSC(C5)=2<sqrt5` but `VSC(C5^2)=5>4` — a finite-level split closure is not an all-n bound.
- **Sign-restricted theta hole**: `SPECTRAL_C5_UPPER` etc. also require `f(C7)<=chi_bar_f(C7)=7/2`;
  `.../spectral_synth/README.md:43` and `:51` (`x<=chi_bar_f(C7)=3.5`).
- **Calibration quartet** as stated in the record:
  `.../spectral_synth/README.md:70-76` (G1 C5, G27, W32.3, null/ghost + achievable-rate test).

## 3. Known spectral points: list and why each is >= theta(C7)

Definitions and list:
- `.../spectral_synth/README.md:40-45` (Delta(G) axioms; known points; W32.3 circular function g).
- `.../spectral_synth/README.md:41`:
  - Lovasz `vartheta` at `(x,y)=(3.3176672, 2.1099163)` — the boundary;
  - fractional clique cover `chi_bar_f` at `(3.5, 7/3)` — maximum of the spectrum;
  - fractional Haemers `H_f^F` at `x=3.5`, `y in [2,7/3]` for all characteristics;
  - projective rank at `x=3.5`;
  - Vrana's family between `vartheta` and `chi_bar_f`.
  Every known point has `x >= vartheta`.
- `research/06_socratic_steps/socratic_step21_breakthrough/00_REVIEW/STATE_SYNTHESIS.md:75-76`:
  "Every known spectral point has f(C7) >= vartheta" (empirical over the known list);
  a point with `x<vartheta` must be a genuinely new extreme point (`:76`).
- Screened-out families with exact obstruction:
  `.../spectral_synth/README.md:88-104`:
  - conic/constant-degree SDP/SOS/NPA/quantum-sound sealed (`:90`);
  - linear rank/submodular/partition/projective/oblique/minrank/PSD/minors/permanent sealed (`:91`);
  - local/fixed-k/low-support/entropic sealed (`:92`);
  - Fourier/phase-blind/Galois/2-adic sealed (`:93`);
  - `O_p` locks at fractional clique cover `7/2` on odd cycles (`:94`);
  - tracial Schatten-Lp `>=vartheta` for vertex-transitive, `=vartheta` at p=infinity;
    tracial fractional Haemers `>=3.5`; fixed-level tracial NPA supermultiplicative (`:95`);
  - Vrana log-convex interpolation -> geometric mean `>=vartheta` (`:96`);
  - Korner graph entropy / complementary entropy -> `alpha*(C7)=3.5` (`:97`);
  - clique-supported tensor pullbacks (CVZ/Strassen) `>=H_f=3.5` for all s,b,r (`:98`);
  - zerosumfree/tropical/Gurvits-Sinkhorn/`l_p->l_q` etc. sealed (`:99`);
  - chromatic bridge restatement; spectral-consistency LP gives only `>=chi_bar_f`;
    catalysis cancels; directed/chiral retracts (`:100-102`);
  - list/immersion variants: no multiplicative parameter known (`:103`);
  - asymptotic spectrum distance/graph limits: no explicit point (`:104`).
- Summary of closed families: `memory/WORKING_STATE.md:17`
  ("constant-degree positivity/quantum/SOS converge to vartheta or stay >=3.2721;
  rank/submodular/partition-rank/tensor-cut >=3.5; ...").
- Classical-only spectral gap diagnostic:
  `memory/WORKING_STATE.md:54` — `alpha*(C7)<=floor theta=3`; `alpha*(C7^2)<=11`;
  `H_f^F(C7)=7/2` all fields; "no classical-only candidate passed three gates".

## 4. Tracial / quantum collapses

- **Petz-Renyi continuum is entanglement-assisted and `>=vartheta` on C7**:
  `.../spectral_synth/README.md:25` (new import; `theta <= theta_alpha <= alpha*`; on C7 all in `[vartheta,3.5]`),
  `:83-84` (Theorem A; Prop 3.3 nondecreasing; all members `>=vartheta`; none enters window).
- **Tracial Schatten-Lp `>=vartheta`** on every vertex-transitive graph, `=vartheta` at `p=infty`
  (`.../spectral_synth/README.md:95`); tracial fractional Haemers / tracial von Neumann Haemers
  `>=3.5` on C7 via the non-product submodular wall (Thm CS38-Submod-Wall, Kaplansky parallelogram)
  (`:95`).
- **Tracial NPA fixed level** is strong-product supermultiplicative, so no finite level decides;
  the limit is candidate S2 only (`.../spectral_synth/README.md:95,131-143`).
  On-record Tracial_NC(C7^n): `3.00000000` (n=1), `10.30141420` (n=2), `35.24365683` (n=3);
  roots `3.000000, 3.209582, 3.278639`; Aitken `3.312577` (inside corridor, not a bound);
  n=4 missing (`:136`).
- **Seal table** family 2 includes "submodular valuations (fields, Artinian rings, tracial vN algebras,
  2-quasitraces)" and family 1 includes NPA/quantum-sound (`.../00_REVIEW/STATE_SYNTHESIS.md:58-59`);
  not sealed list includes `Theta_tr`, `Theta*` (`:67`).
- Door ledger: D3 (`Theta_tr(C7) vs vartheta`) is open; zero tracial advantage found at r<=16,20,n<=3
  (`.../00_REVIEW/STATE_SYNTHESIS.md:99`).  D5 (`Theta*` entanglement-assisted vs vartheta) open (`:101`).
- **Fixed-level `Las_2` is supermultiplicative; only the growing limit is open**:
  `.../00_REVIEW/STATE_SYNTHESIS.md:106-108`; `memory/WORKING_STATE.md:22-24` (C1/SP/tracial n=4 stale;
  Rényi-2/quantum-seal stress tests).
- **Monotonicity/Renyi floors on vertices/edge counts**: `.../spectral_synth/README.md:94` (`O_p`),
  `:97` (Korner), `:99`; `memory/WORKING_STATE.md:17`.

## 5. Ordinary / fractional Haemers on C7 (the 3.5 barrier)

- **Exact all-field fractional value**: `H_f^F(C7) = 7/2` for every field characteristic
  (cycle21 A21.1; F13-C2 ledger), and `H_der(C7)=H_f(C7)=7/2`:
  `research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md:23-25,33`.
- **Every field / division ring** (including submodular dimension):
  `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/COMPLIANCE_MATRIX.md:396,410`.
- **Multiplicativity (Bukh-Cox Thm 3)** and exact powers:
  `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w03/README.md:29-30`;
  `:137` gives `minrk_F(C7^{boxtimes k}) >= ceil((7/2)^k)` (13 at k=2, 43 at k=3, 151 at k=4).
- **Ordinary minrank finite values**: `minrk_F(C7) = 4` for the tested fields (explicit 7x7 rank-4
  witness over F5, lower `>=ceil(7/2)=4`): `.../qd-p4-w03/README.md:162`;
  `minrank_F(C7^2)>=12` every field/division ring and `minrank_F(C7^3)>=35` (Lean) / `>=36` (F2 LRAT):
  `.../curvature-asymmetry/notes/theory_combinatorial.md:56`; `memory/WORKING_STATE.md:28,54`.
  All n-th-root sequences start above `(7/2)^n` and converge to `>=7/2`, not below.
- **Slice/partition rank collapse to >=7/2**: `.../curvature-asymmetry/notes/theory_combinatorial.md:56-57`;
  `.../spectral_synth/README.md:98` (every T-fitting s-tensor functional >=H_f=3.5).
- **Lean**: `ShannonC7/StructuralBounds.lean:3444` `fracHaemers_oddCycle`:
  `H_f(C_{2k+1}) = (2k+1)/2` for `2<=k` (all fields); used at `:3813` for k=3.
- **Not a strict-improvement point**: `H_f^F(C7)=7/2 > vartheta(C7)=3.317667`; the gap is 0.182333;
  `.../classical-spectral-point-vs-entanglement/README.md:25,33`.

## 6. Noncommutative rank / free skew fields / operator scaling / convex corners

### Noncommutative rank, noncommutative pencils, free skew fields
- **`F116` noncommutative rank collapses to the Haemers floor**:
  `research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra.md:1,10,15-22`
  (Theorem A28.1(a)): for a noncommutative linear pencil `L(x)` fitting G, `ncrank(L) >= rk_comm(L(a))`;
  if diagonal blocks `L_uu(X) in GL_d(F)`, row-block normalization reduces `L(X)` to a `d`-fold
  commutative Haemers fitting matrix, so `(1/d) rk_F(L(X)) >= H_f^F(G)`; explicit `C7: d=2 -> 7/2`,
  `C5: 5/2`, `C7^2: 49/4=12.25`.  If diagonal blocks are rank-deficient, extract an invertible
  `r_min` minor; `rk/min r_u >= H_f`, whereas dividing by `d` fails G1 (`<sqrt(5)` on C5).
  Non-semisimple `F_p[eps]/(eps^2)` unit-diagonal module rank also `>= minrk_F >=3.5^d`: `:24-40`.
- **Review synthesis**: `research/06_socratic_steps/socratic_step19_blackboard/review/06_c7_new_math_cycle20-38.md:334-335`
  (Thm A28.1: "noncommutative rank / d×d matrix substitutions into fitting pencils reduce to
  d-fold blowup Haemers (>= H_f); dual-number rings ...; nilpotent diagonal C7bar=2<theta(C7bar)
  dies at n=2").
- **Free skew fields**: `research/06_socratic_steps/socratic_step19_blackboard/review/09_stages17-24.md:716`
  (P2 ring minrank; division rings/free skew fields argued);
  `research/02_discovery_stages/stage20/cycle2/wedge_a_c2.md:45` — any commutative R reduces mod a
  maximal ideal to field rank `>=3.5^d`; division rings finite over centre embed in `M_t(K)`;
  **free skew fields are covered by Derksen-Makam blow-ups**; DEAD (rigorous).
  Also `research/02_discovery_stages/stage20/STAGE20_SUMMARY.md:32,56`;
  `research/02_discovery_stages/stage20/cycle2/wedge_b_c2.md:76`;
  `research/04_specialized_attacks/stage25_theta_c7/integration/CYCLE5_GRAND_SYNTHESIS.md:32`.
- **Division-ring / free-skew-field Haemers definitions in the tournament**:
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w20/script.py:692,704`
  (`H_D(G)=min rank_D(M)` over division rings incl. free skew field).
- **Derived fitting systems collapse to block-Haemers 7/2** (F13-C2):
  `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md:327-332`.
- **Noncommutative rank mention in the frontier**: `research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/gen16_phase_d.md:78`;
  `CYCLE28_PLAN.md:28,39`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ncrank_verp2_and_privu1u2.py:8,140`.

### Operator scaling (Gurvits/Kempf-Ness)
- **Strassen symmetric quantum functional under alternating operator scaling**:
  `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/algebra_stage6_report.md:47`
  (calibrated `W -> 1.889882`, `W^{⊗2} -> 3.571652`, `CW_1 -> 2.749459`);
  `:49-56` the universal Kempf-Ness semistability trap: every concise tensor beating `minrk_C(G)`
  under `F_Delta` must lie in the `SL_r^3`-nullcone (Hilbert-Mumford unstable); all `C7`,
  `C7bar` associator/circulant 3-tensors give `F_opt=7.0` (or `6.257325` for rank-5 asymmetric),
  all above `minrk_C(C7)=4`? (actually above the `7/2` floor? values >=6.257>3.5).
  Script: `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.py:7,320,353`.
- Also `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/algebra/verify_cycle29_algebra.py:94`
  (operator scaling whitening); `.../agents/p2-w12/script.py:566` (note operator scaling scales both sides).
- No prior route turns operator scaling into a classical graph spectral point below `vartheta(C7)`;
  it is used for Strassen's tensor quantum functionals whose C7 evaluations are `>=3.5`.

### Convex corners (Vrana framework / entropy functors)
- **Equivalence theorem and axioms**: `.../spectral_synth/README.md:162-171`
  (spectral point <=> convex-corner functor C_f(G) with (C1)-(C4); `log f(G,P)=H_{C_f(G)}`;
  known corners: VP -> fractional clique cover; TH -> Lovasz theta; fractional-Haemers corner -> H_f).
  `:172` calibration trap: FRAC and QSTAB give `max_P H = log 2 -> f(C7)=2 < alpha(C7)=3`,
  violating (C2)/(C4); fast sanity filter.  `:174` no concrete new corner proposed (S4 low priority).
- **Cycle 8 Vrana corners**: `research/06_socratic_steps/socratic_step19_blackboard/review/05_c7_new_math_cycle01-19.md:203,213`
  (Thm B8.1 minimax collapse; radial/geometric interpolations fail product on C5^2 and break G1;
  asymmetric corners required).
- **Curvature-asymmetry campaign concrete attempts (both refuted)**:
  `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md:15-22,42-84,155,201-208`.
  Also `.../README.md:144,226,255` (QSTAB/corner `C_a(H)`, Marton splitting entropy, radius LP candidate).
  `.../notes/theory_audit.md:285,330,354` (one-sided entropy/asymmetric corners; remaining freedom
  is a non-self-dual tensor-compatible corner family; any claimed spectral point must pass Thm 1.2).
- **Tournament audits**:
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w17/README.md:29,64`
  (explicit convex corners survive bare axioms on pairs; tensor product of corners does not distribute);
  `.../pod2_vrana/POD_REPORT.md:170` (Kronecker unique positive bilinear composition; twisted rules killed);
  `.../pod2_vrana/agents/p2-w02/README.md:1-36` (finite poset-closure LP partial functional; not a full spectral point).
- **Older `[GAP-UB2]` gate**: `research/06_socratic_steps/socratic_step19_blackboard/review/08_stages07-16_charters.md:221-223`
  (dual convex corner candidates either COP in disguise or not tensor-closed; `[GAP-UB2]` strict
  tensor-closed convex corner outside matrix/conic/tensor-rank families);
  `research/06_socratic_steps/socratic_step19_blackboard/review/17_top_level_docs_lean_papers.md:419,680`
  (`GAP-UB2` escape; Vrana simplex/convex-corner "polar duality lock", Lean `ConvexCornerAndQuad113Reduction`);
  `research/02_discovery_stages/stage14/seminar/redteam_round1.md:67` (non-matrix convex corner candidates
  tested against W32.3).
- **Minimal axiom barrier (Stage 20)**: `research/02_discovery_stages/stage20/STAGE20_SUMMARY.md:32`
  — any proof of `Theta(C7)<vartheta` needs a classical-only, entanglement-unsound, non-Hilbertian,
  non-algebraic-rank (over any ring), non-entropic asymptotic-spectrum point (A1-A5).

---

## 7. Quick numeric cross-reference used by the w5 helper

| object | exact value | source |
| :--- | :--- | :--- |
| `vartheta(C5)` | `sqrt(5) = 2.2360679774997897` | `spectral_synth/README.md:41`; w5 exact certificates |
| `vartheta(C7)` | `3.3176672073940954` | `memory/WORKING_STATE.md:10,13` |
| `vartheta(C7bar)` | `2.109916264174742... = 7/vartheta(C7)` | `.../spectral_synth/README.md:21,44,58-66` |
| `vartheta(G27)` | `9` | `.../spectral_synth/README.md:73`; w5 exact certificate |
| `H_f^F(C7)` | `7/2 = 3.5` all fields | see §5 |
| `alpha(C5^n)` | `2, 5, 10, 25` (n=1..4) | w5 `exact_calibration.json`; `.../calibration_suite.py:115-132` |
| `alpha(C7^n)` | `3, 10, 33` exact (n=1..3); `C7^4 in [108,114]` | `memory/WORKING_STATE.md:10`; `docs/OPEN_PROBLEMS.md:62`; w5 exact certificates |
| `Theta(C7)` lower | `3.2588407547461085` (audited C23) | `memory/WORKING_STATE.md:10` |
| `Theta(G27)` | `<= 7 < 9 = vartheta(G27)` | `.../calibration_suite.py:47-51,189-191`; w5 exact rank-7 factorization |
| W32.3 window | `y in (7/theta, sqrt5] ≈ (2.109916, 2.236068]` | `.../spectral_synth/README.md:21-24,58-66` |
| known spectral points | all `x >= vartheta(C7)` | `.../spectral_synth/README.md:41`; `STATE_SYNTHESIS.md:75-76` |

**Minor recorded-value discrepancy (rounding direction)**:
`.../spectral_synth/README.md:22,44` and `LEAD_SUMMARY.md:8` state
"if `x<3.265544` then `g_phi(12/5)>2.143594`".  The exact consequence of
`y>7/x` and `7/3 < 12/5 < 5/2` is `g_phi(12/5)>=y>7/x>7/3.265544=875000/408193=2.143593839188815`.
The quoted 6-decimal number 2.143594 is a rounding *up* of that threshold; the strict inequality
`g_phi(12/5)>2.143594` requires `x < 7/2.143594 = 3.2655437550207735`, not `x<3.265544`.
The scale of the window (`y in (2.109916,2.236068]`, `x<3.317667`) is unaffected.

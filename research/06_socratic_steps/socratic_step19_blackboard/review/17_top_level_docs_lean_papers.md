# Digest 17 — top-level docs, Lean formalization, papers, search/, verify/, scripts/, external/, .agents/

Reader partition: everything tracked in the repo outside `research/` (224 tracked files).
Written incrementally; sections 1–8 of the brief are assembled at the end from the running notes below.
Status words (Lean-certified / audited / paper proof / numerical / conjectural) are copied from the source, never upgraded.

---

## RUNNING NOTES (in reading order)

### N1. docs/notes/ORIGINAL_REQUEST.md (2026-11-26)
Owner's initial request: "What is the Shannon capacity of a 7-cycle? Discover the exact proof in lean4 ... solve it exactly or
work to improve both the lower and upper bounds until they meet." Attached the deep-research survey
`7-Cycle_Shannon_Capacity_Formalization.md`.

### N2. docs/archive/README.md
Index of 10 archived root documents (Nov 27 – Dec 9 2026). States that HANDOFF_NEXT_WINDOW.md is *superseded* on
`d8_WLxW55555`, `Las_2+CLQ` on C7^3 and equivariant-cohomology status by docs/RESEARCH_CHRONICLE.md.

### N3. docs/archive/RESEARCH_CHARTER.md (Dec 8 2026) — "Lovász Fourier-Idempotence Defect" charter
- Exact identity (paper proof, one line from Plancherel): with f_1(0)=1, f_1(±1)=1/(2cos(π/7)), f_1(±2)=f_1(±3)=0 on Z_7,
  f_d = product, \hat f_1(k)=1+cos(2πk/7)/cos(π/7) ≥ 0, \hat f_1(0)=7/ϑ, \hat f_1(±3)=0. For any independent S ⊂ C7^d:
  Δ_ϑ(S) := 1 − |S|/ϑ^d = (1/(7^d|S|)) Σ_{ξ∈U_d} \hat f_d(ξ) |\hat 1_S(ξ)|^2 ≥ 0, U_d = {0,1,2,5,6}^d \ {0}.
  Side constraints: Parseval, and Fourier idempotence 1_S*1_S-hat convolution identity.
  Θ=ϑ iff codes can asymptotically banish spectral mass from U_d into {0} ∪ {ξ: some ξ_j=±3}.
  (This is the earliest statement of what Step 19 later calls the Fourier-shell / "dilution" picture — flagged for §7.)
- "Three hard structural constraints": (1) Upper-bound law: any ⊠-submultiplicative UB < ϑ cannot be a ⊗-closed matrix cone;
  not submodular/matrix-rank/entropic (H_f^F = 3.5 every field, "3-line Grassmann submodularity", Stage 23 C2); not Las_1.5
  (cliff collapse ≤0.004% at d=5); not pure Las_2 (non-submultiplicative on C7^3: 34.10 ≤ Las_2(C7^3) ≤ 34.375); not fixed-size
  1-vertex Schrijver conditioning. Complement window: Φ(C5)=√5 ⇒ Φ(C7^c) ∈ (2.109916264, √5].
  (2) Lower-bound law: all bounds above 3.2578 come from one 5D core baseR5 (367 vertices, 91.31% of ϑ^5), asymptotically capped
  at ϑ(H_7)^{1/5} ≈ 3.25932. Full-rank integer lattices 7B^{-1}Z^d cap at 105^{1/4} ≈ 3.20109 (d=5 best 315). Unguided local GPU
  search jams at 3.23–3.24 for d≥6. W55555_367: the 367 code fits in a sheared 5^5 "waveguide" box (3125 vertices).
  (3) Method law: one hypothesis at a time, paper-first, Lean last.
- Closed-state matrix (Wall 39 + Phases 1–3C), each with its evidence file:
  pure baseR5 Subst(k=2,3) (S2a peaks 3.258805, custom Subst(3) ≤ 3.258832, ϑ_w(H_6)^{1/5}=3.259317);
  C5⊠C7^{2..5} catalyzed by baseR5 (Q_0 = 134,753 lock; 12,143 OPT-locked at d=8);
  single full-rank sliver lattices + L1 nudge (1074, 3580, 11036 at d=6,7,8);
  fixed-M Fourier-U_d Kawasaki annealing d=5,6 (locks at 367 / 1109);
  chiral permutation quotients C7^{6,7,8}/G (13 groups, far below records);
  quotiented-B products A⊠(W_66666/Z_5), A⊠(C7^5/Z_5) (1106, 3670, 12111);
  SA_3+3-pt 2^d-cliques+MET (all d≥4, Stage23C2.lean theorem name `thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`);
  FREE_q Las_1.5(C7^5)=401.928, Las_2(C7^3), 1-vtx Schrijver ((3/7)^d decay);
  fractional Haemers / CVZ F^θ 3-tensors / ℓp→ℓq.
- Phase 4A (paused, never resumed in this file): A⊠W_55555 unquotiented: d6 → 1103 (<1109); d7 paused mid-run (3670 warm);
  d8 (390,625 v) "not yet reached". Dual closure probe Z4_H150_152_4D "staged, not yet executed".

### N4. docs/archive/7-Cycle_Shannon_Capacity_Formalization.md (Nov 27 2026; 878 KB of which ~88 KB is text, the rest 357 base64 formula images)
Read in full (text). Formulas are embedded as images, so the prose is readable but many inline values are not recoverable
from text. It is the external "deep research" survey handed in with the original request; nothing in it is a result of this program.
Content by step:
- Step 1: definitions; torus-packing dual (independent sets in C7^d = packings of 2^d cubes in the 7^d torus; volume bound 3.5).
- Step 2: Lovász ϑ(C7) derivation (circulant dual, rank-3 primal on modes ±3; rank-4 dual W = I + A/(2cos(π/7))). Table of
  upper-bound families and why each fails: fractional clique cover 3.5; fractional Haemers 3.5 over every field (Bukh–Cox 2019
  Prop. 4); complement projective rank 3.5; integer minrank ≥ 4; Schrijver ϑ' = ϑ on C7 and not a capacity bound in general (Bi–Tang
  2019 Thm 3: any cone sequence containing PSD and closed under the product has value ≥ ϑ ... ; Sason 2025 Gilbert-32 graph);
  higher SoS "too tight", violates capacity on small graphs. Galois dichotomy: minimal polynomial t^3+7t^2−49t+49, roots
  ≈ −11.591794, 1.274127, 3.317667 with distinct absolute values ⇒ α(C7^d)^{1/d} ≠ ϑ for every d ("either Θ=ϑ and unattained at
  every finite power, or Θ<ϑ"). NOTE: the second positive root 1.2741 that the Step-19 Galois obstruction is built on was already
  in the day-zero survey, used only for finite-power unattainability.
- Step 3: history table of lower bounds 1956–Aug 2026 (3; 10; 33; 343 linear; 108; 350; 367 Polak–Schrijver via circular graph
  C_{382/108}-type orbit, shift (40,123,40,123,40), rounding, + Gurobi 40 words; Itty et al. 134,753 at d=10 via 8 "private
  pairs"; Gao d=200 3.258789; BPZ valid tuples d=200 3.258805; BPZ layered d=500 3.258827985920 (Lean, native_decide);
  Tandon heterogeneous 3.258832620353 unrefereed). Homogeneous recursion peaks at k=40 blocks (d=200) and then declines.
  "A single additional word in dimension 5 (368) would beat every d=500 recursive bound."
- Step 4: asymptotic spectrum duality (Strassen/Zuiddam; Vrana 2021 probabilistic refinement); "if Θ<ϑ there must exist an unknown
  spectral point below 3.3177; every known point is ϑ or ≥3.5". Bohman limit; fraction graphs E_{p/q}; complement
  (ϑ(C7)ϑ(C7^c)=7, Bohman–Holzman 17^{1/4}); quantum: Θ* ≤ ϑ (Beigi; Duan–Severini–Winter); cited preprint arXiv:2610.20775
  (Mghirbi–Douglas, "no Lean verification claimed") claiming a continuum of Petz–Rényi spectral points in the entanglement-assisted
  spectrum. [Reader's caution: this is a literature claim in a generated survey; nothing in my partition verifies it.]
- Step 5: barriers (Alon–Lubetzky deceptive finite powers; non-multiplicativity/non-additivity; unattainability; state-space size)
  and four "near-term milestones": α(C7^4) in 108–115; a 368-word set in C7^5; ≥135,090 in C7^10; a new spectral point or codes → ϑ.
- Step 6: an *uncompiled* single-file Lean blueprint (strongProd, StrongPowV right-nested, LovaszCert with Kronecker product
  closure, rank-4 Fourier SoS certificate for C7, 33-word cube witness by `decide`, ValidTuple/Profile algebra, gaoBase (367,8,367,321),
  bpzBase (367,8,367,322), OpenQuestion_StrictGap). This blueprint is the ancestor of ShannonC7/{Defs,Lovasz,LovaszC7,ValidTuple}.lean.

### N5. docs/archive/PROJECT.md (Nov 29 2026) — milestone spec M1–M9
- Frontier at that date: W2BLower 3.258838151461088 (d=660, J10^{W2B}+J15^{W2B}). Hierarchy Frontier (3.258822357711717, d=220) <
  Portfolio (3.258827798879807, d=220) < Tandon (3.258835618853760, d=620) < ParityPeak (3.258838085571675, d=660) < W2B.
- Finite powers then: α=3,10,33; 108 ≤ α(C7^4) ≤ 114; 367 ≤ α(C7^5) ≤ 399 (conditional 112⇒392, 111⇒388 in FinitePowerUpper.lean);
  α(C7^6) ≥ 1109. Complement: α(C7^c ^5) ≥ 35; 2.036581869953041 ≤ Θ(C7^c) ≤ 1+sec(π/7) at d=140.
- States "unformalized C++/SAT results": n113_solver.cpp exhaustive N=113 refutation ("unformalized α(C7^4) ≤ 112, α(C7^5) ≤ 392");
  CaDiCaL minrk_{F3}(C7^2) ≥ 13; Bukh–Cox analytic minrank corollary (≥13 for k=2, ≥43 for k=3); 49 obstruction-gated evaluations
  with 0 breakthroughs; Barriers B1–B15.
- TCB standard: pure kernel, axioms ⊆ {propext, Classical.choice, Quot.sound}; no sorry/admit/axiom/native_decide.
- Feature inventory F1–F15 and the Lean interface contract (Defs/Fekete/CycleC7/Lovasz/LovaszC7/CubicBounds/Haemers/TrieVerifier/
  Decimal/SmallPowers/ValidTuple/HeteroLayered) with the two formal open-problem Props:
  `OpenQuestion_StrictGap := shannonCapacity (cycleGraph 7) < lovaszThetaC7`, `OpenQuestion_ExactValue := ∃ c, Θ = c` (the second is
  trivially true as stated — it is a placeholder, not a meaningful open problem).

### N6. docs/archive/TEST_INFRA.md, TEST_READY.md (Nov 28) — skimmed fully for structure, no mathematics
Specification of the opaque-box `verify/` suite: 164 E2E tests in 4 tiers (70+70+16+8) + 18 mutation self-tests; `verify/e2e_audit.lean`
imports only `ShannonC7.Main` + Mathlib leaves, re-proves Fekete on textbook definitions (Fin d → Fin 7) and proves
`textbook_eq_project : shannonCapacityTextbook = ShannonC7.shannonCapacity (cycleGraph 7)`, then 52 `#print axioms` checks.
Full `verify_axioms.sh` trust-level-0 replay of AlphaC7Quad takes ~38 min.

### N7. docs/notes/BRIEFING.md, docs/notes/DISPATCH.md (Nov 26) — orchestration state only
Records of the first autonomous run (orchestrator_r1 crashed on quota; r2 recovered). Milestone names then: M1_Core, M2_UpperTheory,
M3_LowerEngine, M4_LowerFrontier, M5_UpperFrontier, M6_Final, E2E_Track. No mathematical content beyond "FrontierLower.lean
3.258822357711717 at d=220".

### N8. docs/notes/progress.md (Nov 27–29) — milestone log of the first (Lean-centred) campaign
Chronology and results (all "pure-kernel Lean" unless marked):
- M6_Final: Main.lean + RESULTS.md; 3605 decls / 567 public theorems, 21 modules.
- Stretch 5A PortfolioLower: "Decoupled Portfolio Free-J Auxiliary Upgrading" (`AuxPartition.upg1FreeJ`), 3-fold/4-fold Γ_6 pullbacks;
  `c7_lower_portfolio`: 3258827798879807/10^15 ≤ Θ(C7), 113-digit witness in C7^220. Failed variants (honest list): LayeredTuple with
  5D b_0 ≤ 7 peaked 3.258724; prodXupg1 LayeredTuple 3.25882689; 3-way prodCore3+Aux3_freeJ 3.25882694; auxB collapse 3.258742;
  Γ_Q^2 exact MIP at d=10 did not beat 134,753; Γ_6^{⊠5} pullbacks no gain.
- Stretch 5B (α(C7^4) ≤ 112/114 feasibility): anchored LP with 4,830 geometric cuts stays at exactly 115.5 (fractional point
  x = ½·1_{R_o} on all 7 slices) — "pure LP/Farkas certificates cannot close N=115 without branching or higher-order cuts";
  CaDiCaL/CP-SAT budgets exhausted; 1,016 canonical 33-set orbits of C7^3 in search/upper/c7_cube_33_orbits.txt.
- M3 Complement: α(C7^c ^5) ≥ 35 (non-orbit code C35); PartGadget (35,1,35,23,7,5) lifted by 8-node DAG to d=140:
  2036581869953041/10^15 ≤ Θ(C7^c), > 17^{1/4} (Bohman–Holzman). Numerical side facts: α(C7^c ^3) = 8 (CP-SAT OPTIMAL);
  α(C7^c ^4) ∈ {17,18} open; d=5: 36..41 open; d=6 best 70 (71..88 open); d=7 best 140 (143..186 open).
- M3 Structural (StructuralBounds.lean): α(C_{2k+1}^2) = k^2+⌊k/2⌋ for all k≥1; frac clique cover 7/2, 7/3; ϑ(C7)ϑ(C7^c)=7;
  Θ(C7)Θ(C7^c) ≤ 7; Q(cos π/7) identities; torus-box packing equivalence; cohomomorphism monotonicity; Rosenfeld blow-up equivalence;
  Gilbert32 (α=4, α(G^2) ≥ 20, ϑ'=4, ϑ=16/3 ⇒ ϑ' not submultiplicative); Haemers27 (minrank ≤ 7 all fields, ϑ=9, Θ ≤ 7 < 9);
  Schläfli27 α=Θ=ϑ=3; Bukh–Cox fractional Haemers of odd cycles = (2k+1)/2 every field.
- M1 TandonLower (d=620): 3258835618853760/10^15 ≤ Θ; C1=27,488, C2=12,839,823, C4=841,760,069,965,664; R155 = S3b(R40,R65,R50);
  K4a(R155^4). Dead ends: full 64,538,880-automorphism 10D T' scan peaked 27,480; exhaustive 7^10-vertex 0/1-tight swap scan on J^+
  found 0 improvements; Γ_Q^{⊠2} exact CP-SAT optimum = 134,689 < 134,753.
- M2 Upper: AlphaC7Quad: α(C7^4) ≤ 114, α(C7^5) ≤ 399 (29,209 lines; N=115 refuted via 1,016 orbits → orbit #206 stabilizer
  contradiction). N=114 and N=113 "hit a genuine combinatorial wall under raw 33-band window-CSP" in this track.
  M2_U1 SDP barrier (numerical): Bose–Mesner ϑ=ϑ'=ϑ^+=N_+=ϑ^d (121.15219320 d=4; 401.94265851 d=5); Las_1+N_++RLT = 115.50000001
  (d=4); S_3-invariant Las_1.5: 10.01049793 (d=2), 34.63807519 (d=3), 119.93944398 (pure d=4), 401.94277612 (d=5 restricted dual UB);
  R_o-anchored Las_1 pinned at 115.000000 on 14/14 runs.
  M2_U3: 23 multi-copy/tensor-spectral candidates through gates G1–G4: 15 FULL_PASS (all ≥ ϑ), 8 FAIL, 0 breakthroughs.
- M5.2 SlicePotentialBarrier (Lean): any cyclic t→t+1 slice-potential proof gives at most p·μ ≥ (p/2)α(G).
- M6.1 ParityPeak d=660; M6.2 MinrankLower (Lean): minrk_F(C7^2) ≥ 12, minrk_F(C7^3) ≥ 35 over every field; F_2-only ≥36 via external
  LRAT (not Lean). M6.3 AsymptoticSpectrumProbe (Lean): ϑ(G[K̄_s]) = sϑ(G); projective rank of C7 ≥ 7/2; ϑ'(C7^d)=ϑ(C7)^d;
  `vrana_vt_simplex_collapse` (Jensen-concave Aut-invariant functionals collapse at uniform distribution). 9/9 probes, 0 below ϑ.
- M7: Pow6Lower α(C7^6) ≥ 1109; J10++ parity-peak d=660: 3258838085571675/10^15.
- M9: W2BLower d=660: 3258838151461088/10^15 (C1=27,488, C2=12,839,823, C3=14,046,885, C4=842,153,256,554,016,
  C5=44,533,437,908,687,626,600,716).

### N9. docs/notes/RESEARCH_BREAKTHROUGHS.md (Nov 29) — tiered record of Wave 1 (Tracks A/B/C) and Wave 2 (W2-A..D, consult_geodesic)
Tier I (Lean): as N8. Tier II (unformalized computation; artifacts live OUTSIDE git under /mnt/nvme2tb/shannon_research and
/mnt/nvme2tb/shannon_wave2, with SHA-256 listed in §5 of the file):
- **N=113 exhaustive refutation** (`n113_solver.cpp`, 1,996 s, all 38 slice profiles, 2,032/2,032 orbit-pair checkpoints,
  total_unresolved = 0) ⇒ α(C7^4) ≤ 112 and α(C7^5) ≤ 392. NOT Lean; never promoted (see §6 below: later docs sometimes write
  only "≤114").  Also α(C5⊠C7)=7 and α(C5⊠C7^4) ≤ 269 < 270 = ⌊ϑ⌋. At N=112: 4 profiles survive with ≤1 33-band, so the
  33-band forcing argument used for N ≥ 113 breaks ("D_max = 7 barrier"); B_5+N_++RLT and restricted Las_1.5 relax to exactly 392.
- d=5 rigidity of PS367: 1,193 heavy-kick restarts, 0 (2,3)-swaps, CP-SAT LNS OPTIMAL at 367 in all tested neighbourhoods; all 40
  Z_7-translation quotients peak at 322; negation quotient 310.
- d=6: non-product quasi-uniform 1,101-set (balanced 153..164 per slice on all 6 axes), LNS-optimal locally.
- 10D exact audit (7^10 vertices): I_10 and J_10^+ (134,753) have 0 (1,2)-swaps; "+20 vertices at same t=5,152 would push d=320
  past 3.2588380602".
- H_7 gadget thresholds: a ≥ 1,181..1,197 (d=6; best 1,109), ≥ 3,849..3,899 (d=7; 3,686), ≥ 12,544..12,706 (d=8; 12,111),
  ≥ 40,879..41,407 (d=9; 39,636). Sparse syndrome searches hit the 7^k linear-code wall.
- minrk_{F3}(C7^2) ≥ 13 (CaDiCaL UNSAT 11 s); minrk_{F2}(C7^3) ≥ 36 (LRAT).
- W2-A d=8 hierarchy: I5⊠I3 = 12,111 (3.2388997) > I4⊠I4 = 11,664 > Cayley–Dickson octonion 10,981 (witness 10,762) > self-dual
  [8,4]_{F7} 9,604 > 600-cell/Hopf/E8/Keller/CA/Kuramoto ≈ 7,0xx–7,6xx (≈ random 7,332). "≥12,723 at d=8 needed to beat compounding".
- W2-B quotient ceilings (unformalized SDP): Γ_fine (41-class B_5 split into 27 X-profiles) ϑ^{1/5} = 3.2604062; Γ_15: 3.2604014.
  Four extensions collapsed (S3b_15 → 3.258723; Γ_15^2/Γ_11^2 → 2.906; Γ_15^3→Γ_15 → 3.25782).
- **W2-C (flag for §7 — excess-face frontier):** "3^d vs 5^d umbrella dichotomy": 3^d is the 3-dim Lovász umbrella of C7^c; 5^d is
  the rank-5^d umbrella of C7^d with **unique dual Z*_d = ϑ^d W_5^{⊗d} − J (rank 5^d − 1)**. The "mixed cross-band orthogonal
  complement" M_mixed has dim 7^d − 5^d − 3^d + 1 ∈ {0,16,192,1696,13440} for d=1..5 and absorbs 63.5–90.9% of Parseval energy.
  D_7≀S_d Bose–Mesner SDP + 2^d-clique RLT + shifted k-fiber + cone-packing cuts collapse to ϑ^d (121.1522, 401.9427). Numerical.
- Tier III analytic barriers (paper-level arguments, mostly one-paragraph, with gate evaluations; "49 gate evals, 0 breakthroughs"):
  * Bukh–Cox corollary: minrk_F(C7^k) ≥ ⌈(7/2)^k⌉ over every field/division algebra (13 at k=2, 43 at k=3).
  * B6 quantum Rényi/Holevo: α<1/2 sandwiched fails gate G1 on C5; α ≥ 1/2 (sandwiched), Petz, Holevo reduce by Sion minimax to
    1/ϑ ⇒ value ≥ ϑ for all tensor powers. (Covers the Mghirbi–Douglas ϑ_α family of N4.)
  * B7 Wang–Duan β(N)/Choi: ≥ 2^{D_max} ≥ ϑ.
  * B8 slice rank/CLP over F_7[Z_7^d]: char 7 ⇒ DFT does not split; min circulant rank 5^d; ST_exp ≥ 4.0 on C7.
  * B9 diagonal-slice minrank (m-tensors ≥ minrk; F_sym ≥ 12, actual 14 on C7^2); CPSD ϑ_{CS+} fails G1 on Gilbert32;
    **"On C7^2 the Lovász primal optimal face has dim > 0 (‖X − X*⊗X*‖_∞ = 0.01146), admitting non-product optima that satisfy all
    Horn/Motzkin–Straus/block-nonnegativity/PPT cuts at value ϑ^2."**
  * B10 partition functions/tropical transfer/fraction limits (I(G,λ) not ⊠-submultiplicative; 1/R_min(C7)=3.8019; Bethe → n/2;
    tropical 7-step trace saturates at 35 vs α=33; ϑ(E_{p/q}) → ϑ(C7) continuously).
  * B11 Körner entropy; B12 Marton (→ 7/2); B13 torus hypercontractivity / Cohn–Elkies (dualises to ϑ'=ϑ; smooth bumps > 3.5);
    B14 TH_r Hilbert-function bounds (TH_2 ≥ 3.3177); B15 NPA level 2 = ϑ, Schur-cb = ϑ (Haagerup),
    "free-prob / determinant relaxations plateau at 3.266129 < 3.317667 (unformalized W2-D gate failure on C5/Gil32)" — i.e. that
    functional goes below ϑ but is invalid (fails gate), not a bound.
  * consult_geodesic: I(G,z) roots all real negative on 8 testbed graphs; all 6 base graphs Ramanujan; **"dim(optimal_face(C7)) = 0
    (unique SDP optimum at d=1), and at d=2 the 132-dimensional optimal face remains flat at ϑ^2"**; "only coupled multi-copy
    Kempf–Ness F_θ(T_k)^{1/k} and product-compatible non-DNN cuts remain genuinely open" (stated open, see §5).
  * Artifact `w2_c_umbrella/logs/algebraic_and_las.json` = "cos(π/7)/ϑ cubic, Galois conjugates, 3D Gram rank" (earliest Galois
    computation; outside git).

### N10. search/lower/M1_SEARCH_NOTES.md and search/lower/LOWER_RESEARCH_REPORT.md (Nov 27–29) — lower-bound Tracks L1–L4, M1, M7, M9
What stands (tier as source states):
- Lean (pure kernel): progression table d=1..660 (3; 10; 33; 108; 367; Itty 134,753; Gao; BPZ v1 3.258805369885465;
  FrontierLower 3.258822357711717 d=220, N_220 113 digits; Portfolio 3.258827798879807; TandonLower 3.258835618853760 d=620;
  ParityPeak 3.258838085571675 d=660; W2B 3.258838151461088 d=660; α(C7^6) ≥ 1109).
- New product algebra (Lean, FrontierLower.lean): `AuxPartition`/`PartGadget` with blocks (B,P0,P1,O,H,V); the six-vertex quotient
  graph Γ_6 = C5 cycle B–H–P0–P1–V–B plus pendant leaf O–B; operators prodStd, prodXupg1, prodXupg2 with exact profile laws
  c_new = d1 c2 + (h1+v1) a2 etc.; `gamma6Pow4_card_le_cycleGraph7_indepNum` (4-fold pullback). Breaks the c_k = 367^k stagnation.
- **Quotient ceilings (numerical SDP, "upper relaxations of the quotient subgraphs, not lower bounds on Θ"):**
  ϑ_w(Γ_6)=367.817754244615 → 3.259316518494; Γ_Q (40 vertices/62 edges, 8 ports, 23 X-signatures) 368.430320307871 → 3.260401413374;
  Γ_15 → 3.2604014145; Γ_fine (41 classes) 368.43302 → 3.2604061902. These are the "ϑ(H_7)^{1/5} ≈ 3.25932 cap" of the charter:
  every bound built from the 367-core through these quotients is ≤ that quotient's weighted ϑ.
- Track L1 (C7^5 direct, numerical/exhaustive-by-code): Polak–Schrijver 367 reproduced with g=(1,7,49,343,109) mod 382,
  sigma=(283,100,283,100,283); C_{108,382}^5 is the unique exact cyclic subgroup with n/k ≤ 3.60 for n∈[365,500] (256-bit set-cover
  enumeration); complete (1,1)-swap manifold from R = exactly 3^5 = 243 labelled 367-codes (b-histogram 5:32, 6:80, 7:80, 8:40, 9:10,
  10:1; 51 Aut classes); 20.6 billion (automorphism, bipartition) pairs: non-PS classes peak at profiles (367,7,367,327) and
  (367,5,367,345); b=9,10 classes admit no non-trivial zero-hit auxiliaries. K_1 = V(C7^5)\N[O_1] (104 vertices) has α=χ_f=45.
  Local CP-SAT optimality at 367 in windows up to 1,382 free vertices ("local only; no global upper bound").
- Track L3 (fraction-graph cyclic subgroups, d=6,7,8,10; 127.7M subgroup evaluations): d=6 best 1,102 (n=1151 after ILS polish);
  d≥7 rank-1 cyclic subgroups far below product (3,216 vs 3,670; 7,876 vs 12,111; 52,675 vs 134,753); "exponential uncovered-shift
  barrier (k−1)(2k/n)^{d−1}".
- Track L4 (C7^4): 22,769 distinct 108-sets found, never 109; all sampled 108-sets have slice histogram (15,15,15,15,16,16,16) on
  every axis. Heuristic only.
- M1 dead ends (exhaustive by code): the 64,538,880-automorphism scan for the 10D twist T' has global optimum 27,480, attained by
  Tandon's T(w) = (2−w1, w3, w0, 2−w2, w4); 7^10 swap scan zero improvements; PortSystem on R_{5,7}/R_9 max |X| 314/313;
  AuxPartition ILS never escapes 322; Γ_Q^{⊠2} CP-SAT OPTIMAL = 134,689 < 134,753; CP-SAT arity-3/4 codes equal S3b/K4a.
  Spec-miner intermediate rates: 3.258833086477685 (d=500), 3.258834209135061 (d=540), 3.258834362237710 (d=560).
Mechanism endings: every item above is "searched/enumerated, nothing better found" (abandoned-by-saturation), except the quotient
ceilings, which are numerical upper relaxations of *that construction family* only.

### N11. search/upper/UPPER_RESEARCH_REPORT.md (Nov 27–28) — finite-power upper bounds and the first obstruction testbed
Lean (pure kernel): α(C7^3)=33 (AlphaC7Cube.lean, 5,684 lines: 49-bit Nat bitmasks; exact 3-orbit classification of the 980
ten-sets of C7^2 under |Aut|=392 [stabilisers 1,1,2]; C1/C2 common-forbidden trees; 4 profile families P1+P3, P2, P4, P5 closed by
clique covers / sparse integer Farkas duals); α(C7^4) ≤ 115 (slice double count) then ≤ 114 (AlphaC7Quad); α(C7^5) ≤ 401 (LovaszCert.pow 5
with q=33177/10000) then ≤ 399; conditional bridge α(C7^4) ≤ k ⇒ α(C7^5) ≤ ⌊7k/2⌋.
Computed (C++/HiGHS, reproducible in search/upper/):
- **Census of 33-sets of C7^3: K_33 = 1,016 Aut-orbits (|Aut|=16,464), 16,672,544 sets, zero 34-sets.** Stabiliser sizes: 1×1,011;
  2×1 (#781); 3×3 (#206,#542,#577); 6×1 (#467). Every 33-set is maximal; 1-swap graph on orbits has 5 components (988,20,6,1,1), two
  rigid orbits (one is #467). Every 33-set has ≥3 ten-bands on all three axes; histogram (3,3,3):190 … (4,4,4):13.
  File: search/upper/c7_cube_33_orbits.txt.
- C7^4 slice-profile taxonomy: N=115: 1 profile; 114: 8; 113: 38; 112: 133. For N ≥ 113 every profile has ≥ 2 exact 33-bands, so
  anchoring on the census is WLOG; at N=112 the balanced profile (16^7) has zero 33-bands ("phase transition").
- 4,095-cut LP: unanchored optimum exactly 115.5 (uniform x ≡ 33/686 satisfies all clique/tube/slab/band cuts); anchored exactly 115.0;
  translate-mixtures LP-infeasible on 955/1,016 orbits yet LP attains 115.0 via non-translate densities.
- This report states "α(C7^4) ≤ 113 and the Evidence Press candidate ≤ 112 remain open and are NOT claimed" (written before the
  Track C `n113_solver.cpp` run recorded in docs/notes/RESEARCH_BREAKTHROUGHS.md; see §6).
Obstruction testbed (search/upper/obstruction_testbed.py; 8 graphs K2, C5, Gilbert32, Haemers27, Schläfli27, C7, C7^c, C7^2; gates
G1 soundness, G2 submultiplicativity on C7^2, G3 f(H27)f(S27) ≥ 27, G4 f(C7)f(C7^c) ≥ 7). 13 functionals; exact endings:
- ϑ' (Schrijver): fails G1 on Gilbert32 (4 < √20); equals ϑ on C7.
- Lasserre level 2: value 2.0 on C5, 3.0 on C7 — not submultiplicative; fails G1, G4.
- min(ϑ, minrank): fails G3 (7·3=21<27).
- Clique 3-tensor support functionals (Sawin–Tao slice-rank LP, Strassen ρ^θ, quantum F_θ): circulant DFT supported on a+b+c≡0;
  on C7 37/49 nonzero entries incl. all diagonal triples ⇒ uniform marginals ⇒ all collapse to n=7 (49 on C7^2 under 5 weightings);
  clique-cover tensor gives 4.0, 2-fold blow-up 3.5.
- ℓp→ℓq norms of dual-fitting B (B_ij = 1 on non-edges): **Kronecker-closed under the OR product, not the strong product**
  (explicit counterexample on C5^2); β_{1.5,3}(C7)=3.155676 < ϑ but β_{1.5,3}(C5)=2.092 < √5 (invalid). For p=q: ‖B‖_{p→p} ≥ ‖B‖_{2→2}
  ≥ λ_max ≥ ϑ (Hölder/Riesz–Thorin), minimum at p=2 equals ϑ.
- Asymmetric γ_2 norm: collapses algebraically to ϑ for every graph (Cauchy–Schwarz on the diagonal forces u_i = v_i).
- **Schatten-p quasi-norm Ψ_p(G) = inf_W Σσ_i(W)^p over primal-fitting W (W_ii=1, W_ij=0 on non-edges), p∈(0,2): stated "provably
  submultiplicative under ⊠" with α ≤ Ψ_p; interpolates real minrank (p→0) and Frobenius². Beats ϑ on Haemers27 (≤7.131 at p=0.01,
  < 9 for p ≤ 0.12) but on C7 lim_{p→0} = minrank_R(C7) = 4 and BFGS minimum 3·2^p+1 > 4 at every tested p.** (A valid
  submultiplicative family strictly below ϑ on some graph; on C7 it is stuck at ≥4. This is the cleanest early instance of the
  "rank-type functional" class Step 19 later closed.)
- Vrana max_P ϑ(G,P): concavity ⇒ uniform P on vertex-transitive C7 ⇒ ϑ.
- Sibson/Petz rank-1 family: increasing in α, infimum at α→0+ is ϑ.
- Primal log-det barrier: 3.2780 < ϑ on C7 at μ=0.01 but below √5 on C5 for every μ>0 (invalid).
- Asymmetric spectral radius ρ(B): not monotone on principal submatrices, invalid; with B ≥ 0 gives 5.0 on C7.
Stated open direction (file §4): "any genuine asymptotic breakthrough must exploit non-monomial / non-product structure across multiple
copies (new asymptotic spectrum points distinct from ϑ and minrank, or multi-copy representation-theoretic SDP hierarchies that
preserve ⊠-submultiplicativity — unlike Lasserre level 2 — and respect Gilbert-32's √20)".

### N12. search/upper/M6_3_UPPER_REPORT.md (Nov 28) — "Strassen asymptotic spectrum & non-rank spectral probes", Phase 1
9 candidates through the 8-graph gates: 7 FULL_PASS (all f(C7) ≥ ϑ), 2 FAIL, 0 breakthroughs. Values on C7: 4-mode quantum Sinkhorn
F on T_cl: 7.0; on T_cc: 4.0; minrk_R k=3 upper 56^{1/3}=3.825862; fractional Haemers over R 3.5; Vrana TH_{0.5} uniform 3.407614;
Wang–Duan Υ = χ̄_f = 3.5; Schrijver dual B≥1 fails G1 on Gilbert32; Szegedy ϑ^+ = ϑ; non-PSD signed spectral norm fails G2
(19.647 > ϑ^2 on C7^2).
Details worth keeping:
- Barrier B1: Z_7-circulant 3-tensor DFT sweep: min rank of flattening 5, min F_{(1/3,1/3,1/3)} = 245^{1/3} = 6.257325.
  Factored rank-4/5 non-diagonal 3-tensor cores do not fit C7 (fit error ≥ 0.00145).
- Bukh–Cox subspace LPs on C7^2: 1-swap 10.75, 2-swap 11.0; on C7^3: 33.5.
- Barrier B2 (Vrana): max_P of exp(E_TH), exp(E_QSTAB), exp(E_{TH_0.5}) all at uniform P on C7 (3.317667, 3.5, 3.407614).
- **Non-vertex-transitive separation (numerical):** on 2·H27 ⊔ 3·S27, TH = 27.0 ≤ H_f ≤ 27.5 while max_P min(TH,H_f) = 26.842031 < 27.0
  ("strict_separation_below_min_sum: true"). I.e. on a non-vertex-transitive disjoint union, the Vrana-refined minimum over two known
  spectral points is strictly below each of them. (Flag §7: an early, working example of the "gadget" phenomenon that Step 19 pursues
  with G_9 and the entropies J, J′ — the gain exists only off vertex-transitive graphs; on C7 itself concavity forces uniform P.)
- CQ Rényi α=1/2 with rank-r encodings: C7 r=4 gives 4.0; r=5 gives sandwiched 3.317668 ≈ ϑ, Petz 4.3318.
- Blow-up: ϑ(C7[K̄_s])/s constant (B3). Multi-letter ξ_NPA(C7^c) = ξ_NPA((C7^2)^c)^{1/2} = 3.5.
- Lean draft of AsymptoticSpectrumProbe (B2, B3, B5, projective-rank) — later built and included in ShannonC7/ (see Lean section).
Stated open (§5 of file): (1) minrk_F(C7^3) at r∈{35,36} over R, C, F3, F5, F7 [later settled the other way by the Bukh–Cox
corollary ≥ 43 over every field, docs/notes/RESEARCH_BREAKTHROUGHS.md §4.1]; (2) non-circulant / non-product rank-r 3- and 4-tensor cores
at k ≥ 2 (B1 only closes Z_7-circulant 3-tensors on C7); (3) sandwiched Rényi α=1/2 on C7^2 unproved analytically [later covered by B6].

### N13. docs/archive/BREAKTHROUGHS.md (Dec 6) — canonical record log through Wave 26 / Stage 10
Tiers: I = Lean pure kernel; II = exact-integer verified outside Lean; III = "analytic & structural obstruction theorems" (in this
file Tier III mixes paper arguments with "exact empirical collapses" — treat each Tier III item as numerical unless a Lean name is given).
- Frontier (Tier I): 3258840066218353/10^15 ≤ Θ(C7) (d=340, Wave26Lower); Θ(C7^c) ≥ 2036699207167477/10^15 (d=140; PartGadget
  (35,1,35,26,5,4)) [note: improves the 2.036581869953041 of N8].
- Milestones after M9: Waves 18–25 → 3258839180620259/10^15 (d=330, block-45 substitution J45_w25); Wave 26 → 3258840066218353/10^15
  (d=340, Vec4 s2aProd chains + asymmetric inp20_s1_w26, zero new tables).
- Finite powers. Tier I: α=3,10,33; 108 ≤ α(C7^4) ≤ 114; 367 ≤ α(C7^5) ≤ 399; ≥1,109 (d=6); ≥12,119 (d=8); ≥39,652 (d=9);
  ≥134,753 (d=10); ≥49,496,279 (d=15); ≥150,928,469 (16); ≥499,837,158 (17); ≥1,638,223,423 (18); ≥5,352,795,852 (19);
  ≥18,184,849,857 (d=20, Wave26). Tier II: α(C7^4) ≤ 112, α(C7^5) ≤ 392 (n113_solver); ≥3,686 (d=7: 10×367+16); ≥12,127 (d=8);
  ≥39,660 (d=9); ≥407,155 (d=11); ≥1,352,834 (d=12); ≥4,450,641 (d=13); ≥14,555,236 (d=14) ("Sprint 4 split-port").
  Mixed products (Tier I, Pow15to19Lower / ContinuousTorusAndCatalytic): α(C7^2⊠C5) = 23 (> 10√5); Θ(C7⊠C7^c) = 7;
  α(C7⊠(C7^c)^2) = 14; α(C7⊠C9) ≥ 13; α(C7^3⊠C5) ≥ 73.
- Tier I obstructions (Lean file : theorem — statement as given):
  1. CubicBounds: `c7_lovasz_unattainable` — α(C7^d)^{1/d} < ϑ for all d ≥ 1 (via positive conjugate in (0,3)).
  2. NonPerronBarrier: `lovaszThetaC7_pow_not_perron`, `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` — a conjugate β < −11,
     so no finite nonnegative integer transfer matrix has ϑ^d as dominant eigenvalue for any d>0. (Flag §7: this is the Lean ancestor of
     the Step-19 Galois obstruction — it already uses the conjugates; it uses the NEGATIVE conjugate −11.59, Step 19 uses the second
     positive root 1.2741.)
  3. ComplementDuality: `complement_duality_bottleneck`, `no_functional_le_lovasz_beats_c7` — any ⊠-submultiplicative F ≥ α beating
     ϑ(C7) must have F(C7^c) > ϑ(C7^c) = 1+sec(π/7).
  4. HigherOrderPartitionRank: clique-tensor slice rank and partition rank ≥ minrk over the algebraic closure, every order m ≥ 2, every
     field (≥4, ≥12, ≥35 on C7, C7^2, C7^3).
  5. SheafAndSFTBarriers: `sheaf_block_psd_lovasz_collapse` (rank-r block-PSD cellular sheaf SDPs ≥ ϑ); `octonion_I3_in_O2_exact`;
     `sft_two_state_perron_le_indepWeight` (2-state delayed-separation SFT spectral radius ≤ α_w(Γ)).
  6. ConicSubmultCollapse (M12–M13): `tensor_closed_copositive_collapse`, `conic_family_collapse_c7_ge_lovasz`;
     `tensor_power_copositive_iff`, `asymmetric_tensor_power_copositive_collapse`,
     `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`: (∀k, M^{⊗k} ∈ COP) ⇒ Sym(M) ∈ PSD or M ∈ NN, for any real M
     (iff PSD ∪ NN when symmetric); explicit A_3 ∈ PSD+NN with A_3⊗A_3 not copositive.
  7. ContinuousTorusAndCatalytic (M15): α_cont(T_7^d; <2) = α(C7^d); Θ(G(7m,2m−1)) = Θ(C7) for all m ("continuous real 7-torus
     equivalence"); the catalytic values above.
- Tier III closures (Sprints 1–5, Stage 10; numerical/analytic mixed) — items relevant to the current frontier:
  * **Las_2(C7^3) orbit ladder (numerical): 34.6907 (m_orb=43) and ≈34.4552 (m_orb=55, SCS gap 1.5e-5; rate 3.2540 < W2-B lower bound,
    hence Las_2 on C7^3 is below ϑ^3 = 36.52 and below what a valid capacity bound could be — i.e. not submultiplicative).**
  * 1-vertex conditioning at d=4: 1 + ϑ(C7^4[N̄(0)]) = 121.152196 > 121.152193 = ϑ^4 ("flips at d=4").
  * (X^{(m)})^{⊗k} lifts trap inside OR-products.
  * 32 Aut(C7^5)-non-isomorphic "polymorphs" of the 367 code via y = circ([0,1,6,4,1])ũ mod 7 (367/367 in {1..6}^5, 327/367 in
    {2..5}^5); G10A builds on poly_001, I7_3686 on poly_003; exhaustive scan of all 47,079,208 projective F_7 hyperplanes on
    G10A_134753: zero_free = 0; PSL_2(7)×⟨−I⟩ gives ≤ 3,543 < 3,686.
  * Fourier "Bragg" spectra of I_4..I_8: <1.9% power in {0,3,4}^d, 38.65–50.28% in single (n_3=1,n_2=0) modes.
  * "cyclotomic Q(ζ_7) Galois invariance", N_+(C7^d) = ϑ^d (d=2,3), nilpotent Jordan blocks (C5: r=2, C7: r=3),
    border rank ≥ slice rank ≥ 13 on C7^2.
  * W32.3 complement window (2.109916, √5] ("circular spectrum triple-crossing necessity lock"); two exhaustive (15,4) contractions.
  * Stage 5/6: GPU engine; 3 new non-isomorphic 367-"crystals"; Walls 1–16 incl. Wall 15 all-fields minrk closure (minrk_{F2}(C7^2)=14,
    minrk_{F2}(C7^3) ≥ 37, Bukh–Cox ⌈3.5^d⌉ universal) and "Theorem 1: no ⊗-closed real matrix family inside COP beats ϑ (without
    convexity)"; Wedderburn B3(1..3) = 3, 10.2596, 35.126 on C7 (C5 B3(3)=10.9125 fails multiplicativity);
    **"Galois Zero-Exclusion": v_I^{(0)}(y) ≠ 1 for all y∉I, all d ≥ 1, "via second Pisot root t_2 = 2.246980"** (a different cubic
    — 2.24698 = 1+2cos(2π/7) — not the ϑ-conjugate 1.2741).
  * Stage 10 "R1": "Four-Fold Structural Lock breaking at n=7" (quadratic residue (−1/5)=+1 vs (−1/7)=−1; Galois degree 2→3 with
    r_2 ≈ 2.24698 > 1 and "ghost" λ_3 ≈ −11.59179; 2-band cavity q_1+q_2 = 0.34929 > q_0 = 0.30142; Rauzy tile); Walls 19–22
    (32 UB no-go classes; all clique m-tensor CVZ; H1–H4+marg d=4: 3.3020 > 3.295; "99.95–99.98% bispectral phase cancellation";
    **"growing binary {0,1} idempotence defect (0.211 → 0.462 from d=4→5)"**; GPU strikes).

### N14. docs/archive/HANDOFF.md (Dec 6–7) — "master handoff" covering sessions through Stage 20 (Walls 1–33)
Read in full. It is a one-paragraph-per-stage map of research/ (other readers own the primaries); items I record because they bear on the
frontier or on the Lean tree, exactly as stated here (verification words are the handoff's):
- Ground truth then: Θ ≥ 3.258840066218353 (Wave 26, Lean); Θ(C7^c) ≥ 2.036699207167477 (Lean); α(C7^4) ∈ 108..112 (C++) / ..114 (Lean).
  Thresholds to beat Wave26 at finite d: d=5: 368; d=6: 1,198; d=7: 3,904; d=8: 12,721; d=9: 41,455; d=10: 135,093; d=15: 49,653,025.
- Stage 7 (Wall 17): partitioning baseR5's frontier into singletons lifts ϑ_w to 368.430322 but warm CP-SAT gives q=2 ub 135,080 <
  135,092 and α(H_705)=367 OPTIMAL; "Poisson-Integer Collapse Theorem" closes a Pisot/mean-defect UB idea
  (Var(P(r_1)) ≤ 0.76588682^d → 0).
- Stage 8 (Wall 18): degree-3 clique tensors T_c fail SOS tensorization (C5 c=0.70 passes d=1, breaks at d=2 via I_5), violate W32.3
  on C7^c; overlapping-neighbourhood Bernoulli((ϑ/7)^d) adversary; adjacent-slice Sep LP (10.50) collapses to 3.5^{1/d}Θ^{(d−1)/d}.
- Stage 10 (Walls 19–22) and Stage 11 (Wall 23: E1≡E2≡E3←E4 unification into (σ, S=B_dσ, V=1−S)∈{0,1}^3; "S3b cubic decay → 3.25882679";
  ϑ(G_conf \ {O}) = N + ϑ(C5,w5)); Stage 11 stage3 (Wall 24: five LB doors all return the W26 fixed point).
- Stage 12 (Wall 25): Plan B Theorems 1A–1D (non-Shannon / Zhang–Yeung / Copy-Lemma polymatroids → χ̄_f = 3.5), 2A–2D (degree ≥2 /
  Pfaffian / Grassmannian evaluators, complex border rank ≥ 3.5^d, Stanley–Reisner), 3A (d=4 box washout d_crit = 6.15),
  4 ("Galois {1,2,3}-complete hyperplanes hitting f_012 = 0% at 7^{d−1}"); **"unified all 4 tracks via the exact λ_{±3}=0
  Parseval–Lovász deficit identity (1D+2D bleed 32.8%/45.0% on 1,109/3,686) and |L|ϑ(Q_L) = ϑ^d"**. Plan A: non-baseR5 crystals
  (d=6: 1,092; d=7: 3,479; d=8: 11,319), continuous-torus det=10 Moiré trap. Plan C: complete 26,908-orbit "108-Atlas" for C7^4;
  N=115 #206 period-2 monodromy; N=112 Case III ((16^7)^4) CP-SAT UNSAT; "5+(d−5) axis law".
- Stage 13 (Wall 26): "Θ_Z(C7) ≥ 29^{1/4}+1 = 3.320596 > ϑ via C5^4 = 29 + 1D affine lift" (an integer/periodic variant exceeding ϑ —
  shows that variant is not bounded by ϑ, not a statement about Θ); POVM α*(C7^2)=10; α_q(C7^3) ≤ 35 < 36 (Q3+K8 = 35.055) but finite
  quantum cones Q3+K_{2^d} break C5^3 and W32.3; "C7 Clique-Port Theorem (b ≥ 2,787)"; G310/G28 gates pruned (K=302, M=103,586).
- Stage 14 (Wall 27): closes {0,±2}^d LP ("Hölder {0,1}-lock"), **"O(d)-moment & Las_m cubic Galois bounds (Theorem 3.1,
  S_3^{⊗(d/3)} 3.324700^d)"**, 9 non-matrix [GAP-UB2] families ("5-Class Impossibility Reduction" + `ValidUB2Functional.iso_invariant`),
  Meyer–Rauzy cut-and-project, [13,8]_7 code gate pruned. Lean skeletons with sorries in research/02_discovery_stages/stage14/lean_proto (NOT ShannonC7).
- Stage 15 (Walls 28A–D): non-O(d)-moment hypercontractivity/LSI/KKL/additive-energy/PFR/U^3 vs adversaries {σ_flat, Bernoulli, S_3,
  p=(0.7,0.1^3)+{±3}^d}; Nussbaum PF (Thm A1), Kubo–Ando/(p,q)-means/free-prob (Thm B3); nonlinear Z_49/GR(49,r) codes (Thm L1-A 441);
  **"exact catalytic ceiling 3^d α(G⊠(C7^c)^d) ≤ 7^d α(G)"**; skeletons with 2 sorries each.
- Stage 16 (Wall 29): "Sum-Free {±3}^d Cubic-Skewness Law" (TTT=PTT=PPT=0); pure non-SAT proof α(C7^3) ≤ 33 (P_6⊠G ≤ 3α(G), odd-cycle
  components); "(B_d f)(z) ≤ 1 kills f_lov^{⊗d} as 1.1588^d".
- Stage 17 (Wall 30): "Chiral–Galois Factorization dual to Rank-3 Restoration"; any 2^d M-normalized box-unimodularity coercivity falls
  to the "Projected-Bernoulli d_peak = 11 turnover" (0.971705^d → 0 past d_* = 12.956); survivors LB-1 (hole-punching trellis,
  34-state, ρ = 3.214468), LB-2 (automaton–catalytic bijection), UB-1 (Door C1''), all three retired in Stages 18–19.
- Stage 18 (Walls 31A–D): UB-1 P_+(C7^d) retired by explicit dual code P6 (|C_6|=49, ρ_+ = 0.9066); **"certified finite-power
  topological beat": explicit R^10 integer SVC (980/980 edges) proves 10 ≤ Φ_Box(C7^2) ≤ 11 < 11.0069 = ϑ^2; Φ_Box(C7^3) ≤ 42 <
  42.875** [Φ_Box = a box/sign-vector-colouring parameter; below ϑ^2 at d=2 only as an integer round-down]; "Super-Lovász COP(α) phase
  diagram": f_2* = 3.313824 at α_* = 0.5583 then "93.5% gap gone → retired"; Viennot P_3/P_4 submultiplicativity vs star refutations.
- Stage 19 (Walls 32/32B/32C): `vt_group_equivariant_collapse` (0 sorry, in lean_proto/Stage19C1.lean); svc(H) ∈ [2^d−1, χ(H)−1];
  "Thm C2.4 kills ALL complex/compact-group phase schemes by d ≤ 4 (min_θ max_{d≤4} cos(dθ) = 0.309017 > 0)"; Thm B5 zero-loss Jensen
  reduces COP(α) to Θ_cat ≤ ϑ; α(C7^c ⊠ C7^2) = 21; k=1 trellis records T_{5,2} (ρ=3.21407033), H_8 (3.21363561).
- Stage 20 (Walls 33A–D): complement record **2.056599295491104 ≤ Θ(C7^c)** (champR8 H_6 + BPZTables, d=6,144) and
  α((C7^c)^{4,6,7,8,10}) ≥ 17, 73, 152, 320, 1280; α(C5⊠(C7^c)^{1..5}) = 4, 9, ≥19(≤20), ≥40, ≥80; 74 ≤ α(C5⊠C7^3) ≤ 80;
  α(C5⊠C7^4) ≥ 236; d=5 ϑ-records orb0_b5 (367.9145), G_11 (368.6799); S2a quadratic port-gain law (M−b)^2+2bM = M^2+b^2.
  Walls: 33A (min-face inversion, minimal A1–A5 axiom barrier), 33B (⊗-stable indep_zero 3-tensor ≥ minrk ≥ 3.5^d; char-7 QR
  polynomials ≥ 4.801^d), 33C (C7^5 port-coherence: 118/126 b=9..16 crystals fail minU ≥ 10 vs baseR5 |Stab|=40, minU=0, b=8),
  33D (height-blind/1-counter/stack PDAs and 1-NT Dyck CFGs ≤ 3.000).
- "Four clean Stage 21 directions" stated open at that time: (1) symmetry-coupled C7^5 or native d∈{6,7,8,10} Realisation with
  |Stab| ≥ 20, minU = 0 at b ≥ 9; (2) complement escalation; (3) "minimal post-Wall-33 UB agenda": **P7 non-invariant svc rate
  (≤ 2.1099 kill-switch)** and **Conj B2.3 (SR(indep_zero) ≥ minrk)**; (4) α(C7^4) ≤ 111 via a compiled pair-anchored solver
  ("10–100× n113_solver budget").
- External references on local disk: OpenAI frontier-math archive at /mnt/nvme2tb/shannon_exact_attack/refs/openai-math/
  (incl. "Euclidean geometry in the asymptotic spectrum of tensors", Nov 24 2026), SpiralCore notes.

### N15. docs/archive/DEAD_ENDS_REGISTRY.md (Dec 7; covers Walls 1–38, i.e. through Stage 23 Cycle 1) — READ IN FULL
Format of the source: two tables (upper-bound families U1–U27 below; lower-bound families L1–L22), each row = mechanism | proof/file |
"exact scope closed" | "what could still escape". I reproduce each row's *closure statement* and its *stated escape hatch* — the
escape hatch is the registry's own description of what the seal does NOT cover. Row labels U#/L# are mine.
Evidence tier: only rows citing a `ShannonC7/*.lean` theorem are Lean-certified; rows citing `research/stageNN/lean_proto/*.lean` are
kernel-checked skeletons outside the certified tree (some with `sorry`s for the open part); everything else is numerical or a paper
argument recorded in a stage report.

**Upper-bound table (§1 of the registry: "≥ 3.317667 or ≥ 3.5 — do not retry twins")**
- U1 ⊗-closed / all-power real copositive matrices. Lean: ConicSubmultCollapse (`conic_family_collapse_c7_ge_lovasz`,
  `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`). Closed: any ⊗-closed K ⊆ COP (no convexity/symmetry/E_2
  assumption); any M with M^{⊗k} ∈ COP for ALL k is PSD (⇒ ≥ϑ) or NN (⇒ ≥3.5). Escape: a non-matrix functional, or M^{⊗k} copositive
  only up to bounded k ("needs non-conic ≥k-limit bridge").
- U2 Las_r^+, SEP/DPS, PPT, CCNR, NPA, O(N), shifted PSD, cellular sheaves, Vrana simplex. Lean: SheafAndSFTBarriers
  (`sheaf_block_psd_lovasz_collapse`), AsymptoticSpectrumProbe (`vrana_vt_simplex_collapse`, `c7_pow_schrijverTheta_eq`),
  UniversalSOSAndTensorBarriers (`tier1a_c7_pow_4q_exact_collapse`); Wall 1. Closed: collapse to ϑ, or ϑ'(C7^d)=ϑ^d, or "lose
  d-asymptotically" (B3(1..3) = 3, 10.26, 35.13 decays 2.8×/dim). Escape: "nonlinear non-conic bounds breaking d-asymptotic relaxation".
  [Reader note: the Las/SEP/PPT/NPA part is NOT a Lean theorem about those hierarchies; the Lean theorems named cover sheaf block-PSD,
  Vrana, Schrijver, and one specific exact collapse.]
- U3 Field-linear minrk_F, Bukh–Cox H_f^F, projective rank ξ_f, CW/slice/partition ranks. Lean: StructuralBounds, MinrankLower,
  HigherOrderPartitionRank, AsymptoticSpectrumProbe. Closed: minrk_F(C7^d) ≥ 3.5^d all d, all F; partition/slice rank (m≥2);
  9·W^{⊗4} catalysts; 4×4×4 tight supports (0/8141); Gurvits-semistable Fano/C7^c 3-tensors (F=7.0). Escape: "non-rank spectral
  point in Δ(G) escaping rk_1 and H_f".
- U4 Octonion outer product / Albert J_3(O) / Clifford Cl(0,6..7). Lean: `octonion_I3_in_O2_exact`. Closed: Cl(0,6) ≅ M_8(R) embeds in
  PSD; ϑ_O ≥ ϑ; J_3(O) fails n≥4 and lacks ⊗. Escape: "non-associative combinatorial obstruction not embedded into inner-product matrices".
- U5 Zerosumfree / nonnegative / tropical / Boolean / discrete Borsuk–Ulam / Cohn–Elkies Fourier LP. Lean: `c7_upper_fracCliqueCover`;
  Wall 3. Closed: collapse to χ̄_f = 3.5 or ϑ' = ϑ^d. Escape: "genuine signed/phase cancellation tied to continuous/atomic non-LP constraint".
- U6 Positive-Gram flatness, smooth k-loop Krein on Δ, sub-exponential Grassmann DPP (Walls 6,7,11). Closed: exp(−ηd) rates swamp
  sub-exponential p; 3-wave/Muirhead Hessians destabilise continuous Δ. Escape: "non-random atomic spectral inequalities".
- U7 Pure-D_2 WH-3, single-vertex Kraft (0.3646 > 0.3098), pointwise Galois/Pisot and shared-vertex Bernoulli (Walls 11,15,17,18).
  Closed: pointwise Poisson((ϑ/7)^d C(d,k)2^k) AND shared-vertex Bernoulli((ϑ/7)^d) (d=4..7) collapse via Var(P_1) ≤ 0.7659^d → 0;
  adjacent-slice LP 10.50. **Failed assumption: that a first-/second-moment (pointwise or pairwise-overlap) statistic of the code
  distinguishes codes from a random measure of the same density.** Escape: "global hard-core non-adjacency across Z_7^d paired with
  odd-cycle spatial coupling across d coordinates simultaneously".
- U8 Euclidean mean-width tensor spectrum and degree-3/4 clique copositive tensors (Walls 2,17,18). Closed: linear field-tensor prices
  ≥ 3.5; clique 3-tensors T_c fail SOS tensorization (pass d=1, break at d=2 via I_5 ⊂ C5^2), drift toward c_ϑ = 0.575291, and violate
  W32.3 on C7^c. Escape: "non-matrix, non-clique-polynomial Φ ∈ Δ(G) escaping linear rank and tensorizing past W32.3".
- U9 Non-Perron finite integer transfer matrices / 2-state SFTs. Lean: NonPerronBarrier, SheafAndSFTBarriers. Closed: no finite
  nonnegative integer matrix has ϑ^d as dominant eigenvalue (β < −11); 2-state SFT ≤ α_w(Γ). Escape (as written): "directly exploits
  non-Perron / Pisot conjugate sign obstruction (UB-1)" — i.e. the registry treats the conjugate-sign fact as a possible *tool*, not a seal.
- U10 Stage 10 UB-2 (Wall 19): 32 invariant classes, bounded-k Φ^{(k)}_{COP,β}, all clique m-tensor CVZ (∀m,r,θ), "9/4 thm:extension".
  Closed: COP_0 = PSD+NN → ϑ (∀k); Φ^{(k)}_{COP,0} = α_k^{1/k}; Schur–Weyl + Bukh–Cox ⇒ Φ_θ^{(m)}(C7) ≥ 3.5; Φ_OL/Φ_A fail
  pullback/⊗-closure. Escape: "abstract [GAP-UB2] dual convex corner outside all matrix, conic and tensor-rank families".
- U11 Stage 10 UB-1 (Wall 20): H1–H4+marginal (d=4), Ψ_HC, 2-arc walk, period-7 orbit, 2D-plaquette quotient. Closed: H1–H3 = ϑ^d;
  H4+marg d=4 ∈ [3.30200, 3.30214] > 3.295 with 3.53× gap decay; others 10.50 / 35.0 / ϑ^4. Escape: "non-quotiented group-element
  odd-7-cycle holonomy without slice symmetry collapse".
- U12 Stage 10 UB-1 (Wall 21): binary (σ,S) bispectral Eq.(4), H(X|Y)/d, 2D-rectangle MP. Closed: 99.95–99.98% destructive phase
  cancellation; tautological with η_d; matches Bernoulli MP bulk. Escape: **"exact {0,1} (σ,S) idempotence coupled with global odd-cycle
  holonomy (continuous p* defect grows 0.211 → 0.462, d=4→5)"**.
- U13 Stage 11 (Wall 23): E1≡E2≡E3←E4, GR_m ≥ 3.5^d, Trap 1/2, S_Ts, Lozanovskii. Closed by a "5-way adversary set"; Tseitin
  S_Ts = (6/7)·3.5^d; Hoffman 0.2109·7^d; Vrana–Sion; 1-vertex branching; Complement-Sacrifice. Escape: "existential non-quadratic
  η_0 > 0 UB-1 separator beating all 5 adversaries simultaneously on paper, or existential [GAP-UB2]".
- U14 Stage 12 (Wall 25): Theorems 1A–1D (polymatroid/Copy-Lemma → χ̄_f), 2A–2D (degree ≥2 evaluators, border rank ≥ 3.5^d,
  IS-vanishing 3-tensors, Stanley–Reisner), 3A (d=4 p* washout for d ≥ 7, d_crit = 6.15), 4 ({1,2,3}-complete hyperplanes).
  Escape: "non-matrix, non-conic, non-rank, non-polymatroidal [GAP-UB2] corner or non-quadratic {0,1} odd-cycle holonomy
  (Θ(C7) = ϑ(C7) remains barrier-consistent)".
- U15 Stage 13 (Wall 26): strict-P_e=0 Γ_4^*, ℓ_p/Orlicz/CAT(0), Cl(G), POVM, Q3+K_{2^d}, Θ_Z ≥ 3.3206, L(d)-Weil/theta lifts,
  unsigned L_4, n_3 ≤ 1 waves. Escape: "single load-bearing sorry (Sub-Thm C): non-quadratic η_0 > 0 bound closing {0,±1} n_3 ≤ 2
  (0.5447^d) and Bernoulli (0.9479^d) without exponential ILP, OR classical [GAP-UB2]".
- U16 Stage 14 (Wall 27): Bohr increment; Void V / m_ξ ≥ 0 (refuted by seed_d5_367) / Starling; {0,±2}^d LP (Hölder {0,1}-lock +
  "Galois Weight Lock", 0.9916^d); **Theorem 3.1: all O(d)-moment Galois identities embed in Las_m** (adversaries C5^4, p=(0.7,0.1^3)
  0.7579^d, S_3^{⊗(d/3)} 3.3247^d); 5-Class [GAP-UB2] reduction. Escape: "non-O(d)-moment Las_m-escaping gap between C7 and I_5^{d/2} /
  S_3^{⊗(d/3)}, or Class-6 [GAP-UB2] corner".
- U17 Stage 15 (Walls 28A–B): hypercontractivity T_ρ, K_7-LSI, KL, KKL, additive energy, PFR, U^3, 7-line; Nussbaum PF (Thm A1);
  (p,q)-means/Kubo–Ando/ReLU/protocols/(2,3,7)/C*/free-prob (Thm B3); SR/Kapranov/GM ideals; Gibbs minimax. Closed by adversaries
  {σ_flat, Bernoulli, S_3, p=(0.7,0.1,0.1,0.1)+{±3}^d} with Δ_Lov = 0. Escape: "exp-order global (σ ≥ 0, S ∈ {0,1}, Δ_Lov ≥ 0)
  coupling, or non-monotone/C*/matrix Class-6 corner" (the two sorries of Stage15UB.lean).
- U18 Stage 16 (Walls 29A–B): single-orbit max_f_non0 ≤ 0.0853 (disproved); G_V ≥ 0 alone (flips at d ≥ 6..9); SA_2+PSD+Bf≤1+slabs
  (38,691 rows, locks at 115.5); 33-orbit cuts; 318×318 C7^3 Las 1.5 (35.0). Advances kept: Sum-Free Cubic-Skewness Law; H_box_def = 0
  on all 8 IS; non-SAT α(C7^3) ≤ 33. Escape: C1' (adding triad, H_box_def=0, B_d f ≤ 1, B_d^T S ≥ 1), C2' non-monotone Class-6.
- U19 Stage 17 (Wall 30A): 2^d M-normalised box-unimodularity coercivities, unsigned hybrid D_opt(C7^3), integrated cubic H3/BNTA,
  Parry-wave GCLP, flat U(1) bundles, F_2-parity Voronoi, real-rootedness, Bethe/Kikuchi. Closed by the "dilute-phase mirage":
  projected Bernoulli peaks at d=11 then decays 0.9717^d. Escape: Survivor UB-1 (un-damped E_{u_1}/E_raw + P_+(C7^d) + axis law).
- U20 Stage 18 (Walls 31A–B): the UB-1 survivor (killed by dual code P6, ρ_+ = 0.9066), T_{β_7} ≡ T_{c_Hess}^{⊗d}, Θ_{COP(α_*)},
  Door C2' bases (Φ_Box), Shearer p_1 / Viennot P_4, P_5 (refuted by stars K_{1,8}, K_{1,9}, K_{1,17}). Escape: "closed in Stage 19".
- U21 Stage 19 (Walls 32, 32B): strict vector colourings svc ∈ [2^d−1, χ−1]; flat R((t)) schemes force k+1 ≥ ϑ; 49×10 Schur
  amplification; all complex/compact-group phase-multiplicative schemes (no-go by d ≤ 4, min_θ max_{d≤4} cos(dθ) = 0.309017);
  COP(α) min-face quadratic bounds (Thm B5, Iso VII, Thm D10A). Escape: "closed in Stage 20 (NCBC)".
- U22 Stage 20 (Walls 33A–B): min-face distance & cubic Boolean bootstrap; P1 channel/list/Körner ≥ χ̄_f; P2 unit-diagonal minrank
  over ANY commutative ring (reduces mod a maximal ideal); P4 C7^c-stiffness; P5 containers; ⊗-stable indep_zero 3-tensor slice rank
  ≥ minrk ≥ 3.5^d; char-7 QR polynomials; NCBC; α(C7^4) ≤ 111 attempts. Also thmA1 (ϑ^d ∉ N), thmA3 Face-Mass p(S) ≤ |S|ϑ^{−d}.
  Escape: narrowed in Stage 21.
- U23 Stage 21 C1 (Walls 34C–D): d=3→4 rigid-band holonomy lift; KCBS_7/CSW contextuality repetition; exponent-corrected ℓ_p
  Birkhoff–James umbrellas ϑ_p (killed on [1.2,3.0] by Bessel calibrators); unrealisable Delsarte product extremal μ*
  (`d3_1_product_extremal_obstruction`: r_2 ≤ 1.604 < 2.247). Also `thmC_A3_sandwich_C7`: 2 ≤ τ ≤ σ ≤ 7/Θ ≤ 2.148004 ("P7 live window
  (2.109916, 2.148004]"); 5 certified maximal non-extendable 32-sets of C7^3; α(C7 * C7) = 9 (co-normal product). Lean: Stage21Records.
- U24 Stage 21 C2 + routing/twistor (Walls 35C–D): P7 (τ(C_n) = 2 < 2.109916 ∀n≥5 — `p7_multilinear_biclique_separation`);
  **Conj B2.3 REFUTED** (`conj_b23_refuted_cay41`: Cay(Z_41,H10)^c, M_22, HS have SR_F = 3 < 4 ≤ minrk_F); universal
  oriented/tournament-zero Haemers ≥ 3.5; polar-corner/AND-tightening/Strassen/all-α Rényi/Boolean NS; entropic OT Φ_EOT (killed by
  S_85/S_150); continuous leaky P_0 Pareto curve (killed by p_t = (1−t)p*^{⊗d} + tδ_0); integer Čech. Escape: **"discrete
  {0,1}-integrality Fourier self-convolution p̂*p̂ = (7^d/M) p̂, non-⊗-stable asymptotic / δ=1 slice rank (SR_F(C7^2) =? 11), or
  non-Perron/non-conic UB tested on 196v/686v/2,401v exact-ϑ waveguide twins"**.
- U25 Stage 22 C1 (Walls 36A–B): `thm_D1_CLQ_MET_SUBGRAPH_all_d_ge_4`: Schrijver + ALL 2^d-cliques + MET + HYP + odd holes +
  non-origin subgraphs (|V|/α ≤ 11.6) + odd antiholes (all k for d ≥ 6; k ≤ 11 at d=4; k ≤ 24 at d=5) = exactly ϑ^d for all d ≥ 4
  (exact Z[cos π/7] certificates d=4..7 + induction; in lean_proto/Stage22C1.lean); QCQ Rényi ≥ ϑ; unsigned Wiener–Khinchin Z_3
  self-convolution passes; Conj B2.3 refuted over all fields; NucNorm ≥ |V|, L_{2k} ≥ 3.5^d, PSDRank(C7) ≥ 4, GeoRank ≥ 3.5^d.
  Escape: **"phase-coherent 3-point bispectrum / {0,1}-idempotence (8.98–11.67 forced cancellation on B_4\{0}; 1.84× → 3.12× → 15.67×
  coherent excess), non-⊗-closed k-vertex conditioned SDP (Las_2 / 2 + max_u ϑ'), and genuinely new non-conic/non-rank
  incidence/polynomial invariants"**.
- U26 Stage 22 C2 (Walls 37A, B, D): exact Q(cos π/7) 3-point SA_3 + 3-pt 2^{4k}-cliques + 3-pt MET = ϑ^{4k}; Thm D1-KCOND: 2-vertex
  conditioned ϑ' on C7^4 > 114.9778 > 112 for all |I| ≤ 2, and 1+ϑ(G\N[0]) = ϑ^4 at d=4; minrk_{F2}(C7^2) = 14; PR_m ≤ 2 iff clique
  cover 2; `thm_D2_odd_cycle_closed_form` NONPSD-QV gives C7: 3.1846 but C7^c: 2.0615 < 2.1099 (fails W32.3).
  Escape: **"non-trivial B_d-irrep 3-point PSD (Las_1.5(C7^4) = 119.5367 < 121.1522, FIXED_q4 s* = −0.003245) → test Las_1.5(C7^5) and
  Las_2(C7^3)"; "W32.3-first real-order non-conic / multiplicative V_S(x) free-energy functionals preserving √5 on C5"**.
- U27 Stage 23 C1 (Walls 38A–D): SA_3 + 3-pt 2^d-cliques + 3-pt MET = ϑ^d for ALL d ≥ 4 (exact, 102.1M cliques at d=5..7);
  **`thm_D23_Ud_lovasz_kernel` (dim = 5^d − 1): U_d (c_3 = 0) dichotomy — FIXED_q_d infeasible (s*(U_4) = −0.000370,
  s*(U_5) ∈ [−0.000099, −0.000089] < 0, 25-block Farkas) yet FREE_q = ϑ^d at d=4,5, "proving c_3 ≥ 1 leakage strictly needed"**;
  2-pt rigidity on Z4_H150_152_4D (ϑ'_clq ≤ 30.1370); quartic PSD minimax collapse; rank-1 SOS fails W32.3; Schatten-p ≥ minrk_C;
  CVZ bidiagonal rank ≥ 6; "exact N(1+2α_7) = −7 asymptotic absorption" (E[W_S^{(2)}] ~ 2.604^d absorbs the single-point Galois norm).
  Escape: **"FREE_q Las_1.5(C7^5) with c_3 = 1 coupling; Midpoint-Fourier Las_2(C7^3) (<34.0) and Las_2(C7^4) (<112?);
  Las_1.5(Z4_H150_152_4D) (<27); non-equivariant cherry-3-tensor F^θ / real-order non-conic W32.3 bounds"**.

**Lower-bound table (§2: "≤ 3.258839 — do not retry twins")**
- L1 Local moves (K ≤ 64), Farkas–Karp holonomy, slice potential, viscous L∞ flows (Lean: SlicePotentialBarrier; Walls 4,8).
  Escape: "global constrained joint search across phases/alphabets".
- L2 Single-lattice L_2-isotropy (d=6..8), rank-1 Korobov (7^d±1), d=9..12 Mahler/LLL cyclotomics/Borsuk 9D (Walls 10,13,14).
  Closed: B_5 (7^5+1 = 44·382) has no d=6..8 twin; Fubini E_δ[Σp_1] = M(3/7)^d + sinc² damping. Escape: "explicitly non-lattice /
  non-product combinatorial constructions".
- L3 Balanced co-graphs, fixed K2/K5/K6 blow-ups, lossless local gadgets |K| ≤ 4 (Wall 9). Escape: "non-trivial global multi-phase /
  refined-alphabet substitution".
- L4 baseR5 shared-S_1 ports (q=2,3), refined >7-letter BPZ sub-alphabets, joint 3-phase SA, cold non-H_705 basins (Walls 12,16,17,18).
  Closed numerically (20.6B moves; q=2 CP-SAT ub 135,080 < 135,092; α(H_705) = 367). Escape: "algebraically co-designed (B,N,A) core
  replacement outside H_705 with high shared boundary OR direct d ≥ 6 algebraic constructions".
- L5 d=6 GPU strike from 1,109; 10D ref367 hole-ϑ; E0K3_744; HE0_2541; full C7^10 ILS (Walls 16–18). Escape: "non-product d ≥ 6
  algebraic constructions (1,198 / 3,904)".
- L6 Stage 10 LB (Wall 22): W_{7,1}, TCAP_6, KQC, Cl(0,6) 3+3 (1195.40 < 1198), Vec16, Rank1B, ±3 Cl(0,6). Escape: "constructive
  algebraic non-lattice prime-d ≥ 7 codes or multi-letter H_705+ catalysis".
- L7 Stage 11 (Wall 23): iterated S3b cubic decay (→ 3.2588267895); 6/7-letter Code capped at 1.1265·367^{68} (3.258897) by .O-dominance
  and N+ϑ(C5,w5); GLC_d; MAQ_d (A^7 = −I). Escape: the five Stage-11-stage-3 doors (all then executed → Wall 24, W26 fixed point).
- L8 Stage 12 (Wall 25): continuous torus MD (det=10/11 Moiré trap), wreath orbits, multi-coset ceilings 1,092/3,479/11,319; d=4
  obstructions. Escape: "non-periodic, non-baseR5 algebraic/combinatorial gluing at prime d ≥ 7 breaking both 1D+2D 5+(d−5) leakage
  (effMult < 4.0) and single-mode condensation (≤ 0.72)".
- L9 Stage 13 (Wall 26): m-OGP, nibble/LLL, Mackey slides, Behrend, shifted LNS, G28/G310 gates. Escape as L8.
- L10 Stage 14 (Wall 27): Meyer–Rauzy cut-and-project (killed by Kemperman + Minkowski 1.8622^p), cyclic orbits, [7,4]_7, [11,6]_7,
  [12,7]_7, [13,8]_7 gate (0 bad=0 solutions in 11.80B GPU evaluations; CP-SAT ub ≤ 0.77551 < 0.81103). Escape as L8.
- L11 Stage 15 (Walls 28C–D): Z_49/GR(49,r) Gray (Thm L1-A), (u, Au+Q(u)) (Thm L2-A), FiberPhaseCode, PSL(2,7)/SL(2,7), Klartag,
  nibble (≤ 2.4715^d), catalytic ceiling, 1RSB, [18,11]_7/[23,14]_7. Escape: "non-polynomial/non-block nonlinear packing (effMult<4.0)
  or deterministic dual-slice family placing Φ-energy inside (5/7)^d".
- L12 Stage 16 (Wall 29C): Fourier-deflated d=6..8 polish, iso bricks, forge5, Sep18 (reaches exactly W26's 3.2588400662).
  Escape: "new d ≥ 9 non-baseR5 catalytic bricks with effMult < 4.0, or growing-d family with limsup > 3.2588400662".
- L13 Stage 17 (Wall 30B): cyclic sparse-carry quotients (≤ 756 ≪ 1,120), asynchronous trellis splits, Z_7-equivariant automata.
- L14 Stage 18 (Walls 31C–D): hole-punch cavities d ≤ 5 (308 < 333, 346 < 357); **k=1 vertex-transitive / abelian-Cayley
  shift-equivariance (∀k ≥ 1: ≤ α^{1/k})**; perfect catalysts; Log-Gaussian, BP, GL_2(F_7), HNF lattice.
- L15 Stage 19 (Wall 32C): all VT group shift-equivariant catalysis (`vt_group_equivariant_collapse`); α(C7^c⊠C7^2) = 21; low-k
  catalytic automata < 3.22; baseR5×H_6 melt 3.258530035; Z_4^d Keller shifts. Escape: "intrinsic multi-letter Realisation at
  d ∈ {6,7,8,10} + realisationCatLift; Keevash template+absorption / infinite-state PDA bypassing NonPerronBarrier".
- L16 Stage 20 (Walls 33C–D): port-coherence wall (118/126 crystals with b=9..16 have minU ≥ 10); baseR5 b=8 optimal for k ≤ 4;
  PDA/CFG suite ≤ 3.000; 6 torus shears.
- L17 Stage 21 C1 (Walls 34A–B): Paley(q^2), Paley(17,29,37,41) catalysts on C7^3 (876..1036 < 1,109) via `dual_clique_cover_pincer`;
  C5⊠C7^3 (1,104); C5⊠C7^5 rigid 134,753; all 399 B_5 subgroup classes with |Stab| ≥ 20 give < 367; `no_z10_indep_367_368_369`;
  all 16,807 double-circulant [10,5]_7 codes cap at 100,842. Lean: Stage21Records.
- L18 Stage 21 C2 + routing (Walls 35A–B): coupled (U,V) C5⊠C7^5; Sep19→C5; Ord-12/Ord-8 LPs; **`no_q8_z8_indep_mod8_c7_pow5`: on
  classes 147,150,151,152, |I| mod 8 ∈ {0..3}, "killing 367 while leaving 368 ≡ 0 mod 8 wide open"**; Clos R ≥ b. New records here:
  d=9: 39,684; d=18: 1,643,048,719; d=19: 5,359,696,580.
- L19 Stage 22 C1 (Wall 36C): slice-chain Ord-8/12 closures (≤ 363); GPU locks; **sheared 5^d box: W_5555 has exact α = 108 by a
  231-box LP (108.96 < 109), W_55555 LP = 380.40 < 401.94**, circulants ≤ 360/359; chiral Frobenius d=6 ≤ 1,064.
- L20 Stage 22 C2 (Wall 37C): `thm_B2_c5_strongProd_le_two_mul_cliqueCover` (α(C5⊠G) ≤ 2χ̄(G)); QRHO5 (m=148); Paley(13)⊠C7^{3,4};
  Sturmian bilayers; F_{7^3}^2 power maps; macro LNS.
- L21 Stage 23 C1 (Wall 38E): "integrality-gap inversion law" (raw LP/ϑ'/sparsity do not predict α; coherent (1,3,6) alignment does);
  W_66666 / full C7^5 rigid at 367; d=6 border-relaxed 1,108; melted 1-port lifts ≤ 3.24. Escape (stated next targets):
  (W_L⊠W_55555)/(Z_3×Z_5) (~26,045 vertices, ϑ' = 12,774 > 12,143); C7^7/Z_7 (117,649 orbits, no −I/D_7); C7^5/Z_5 distinct-367 port
  scan; 5/7-warped Beatty towers.
§3 of the registry ("surviving frontiers post Stage 23 C1"), stated numbers (Tier as given: "pure-kernel promoted in ShannonC7/"):
α(C7^{1..9}) = 3, 10, 33, 108[≤112/114], 367, 1109, 3686, 12143, 39684 [reader: "=" is used loosely — only d ≤ 3 are exact];
d=10: 134,753; d=18: 1,643,048,719; d=19: 5,359,696,580; d=20: 18,184,849,857. Stage 22–23 verified records: K_{7/2}
func-graph ladder d=3..7: 33,108,367,1109,3684; α(W_L⊠W_L) ≥ 1,108; W_L⊠W_5555 ≥ 3,564; W57(1,3,6,6,0,0,0)/Z_7 ≥ 3,320;
**Las_1.5(C7^4) = 119.5367 < 121.1522; Las_2(C7^2) = 10.0086; Las_2(C7^3) knee ≈ 33.4 (dual ≤ 36.3657); Las_1.5(W_196) = 33.8506**;
complement 2.056599295491104 ≤ Θ(C7^c) (Stage20Records.lean).
Three launchpads listed as next: (1) d=8 ≥ 12,144 / d=7 quotient searches; (2) FREE_q Las_1.5(C7^5) with c_3=1, Las_2(C7^3) < 34,
Las_2(C7^4), Las_1.5(Z4); (3) W32.3-first non-conic UB, 5/7-warped Beatty towers, Lean of the all-d SA_3 collapse.

**What the registry does not cover (reader's summary, by its own "escape" column):** (a) anything using exact {0,1}-idempotence /
3-point (bispectral) structure of codes jointly with the Lovász kernel — repeatedly named as the surviving UB direction (U12, U24,
U25, U27); (b) non-⊗-closed conditioned SDPs (Las_2 and Las_1.5 with c_3 ≥ 1 coupling) — open at Dec 7; (c) non-matrix, non-conic,
non-rank, non-polymatroidal spectral points ("[GAP-UB2]"); (d) on the LB side, non-periodic non-baseR5 constructions at d ≥ 6.
The registry predates Stages 23C2–41 and Socratic Steps 1–19; it has no row for Galois-conjugate arguments beyond U7 ("pointwise
Galois/Pisot"), U16 ("O(d)-moment Galois identities embed in Las_m") and U9.

### N16. docs/archive/HANDOFF_NEXT_WINDOW.md (Dec 8) and FINAL_ARCHIVE_SUMMARY.md (Dec 9)
HANDOFF_NEXT_WINDOW (post Stage 23 C2 + Charter Phases 1–4A; "Walls 1–39"):
- Ground truth unchanged (3.258840066218353; finite powers d=1..9: 3,10,33,108(≤114),367,1109,3686,12143,39684).
- Lean prototype OUTSIDE ShannonC7: research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean, "242/242 public theorems verified clean", incl.
  `thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`, `thm_D23C2_one_vtx_schrijver_asymptotic_collapse`,
  `thm_C23C2_fractional_haemers_odd_cycle/anticycle`, `thm_D23C2_pure_las2_non_submult_arithmetic`.
- Closed UB list: (1) all ⊗-closed matrix cones in COP, QCQ, HYP; (2) THETA+SA_3+all 3-pt 2^d-cliques+all 3-pt MET = ϑ^d for all d ≥ 4;
  (3) 1-vertex Schrijver conditioning: 1 + ϑ'(C7^d \ N[0]) ≥ (1 − O((3/7)^d)) ϑ^d (analytic), and FREE_q Las_1.5(C7^5) = 401.928 vs
  ϑ^5 = 401.9427 ("≤ 0.004% gap; 7.59% → 3.81% → 1.33% → ≤ 0.004%" over d=2..5), U_d (c_3=0) collapses to ϑ^d at d=4,5;
  (4) **pure Las_2(C7^3) (M_2(y) ⪰ 0, y ≥ 0) "pinned in [34.10, 34.375333]" — non-submultiplicative because
  Las_2(C7^2)·ϑ = 10.0086·3.3177 = 33.205 < 34.10; "cannot certify α(C7^3)=33 without explicit SA_3/SA_4 cuts"**;
  (5) field-linear/rank/Haemers/3-tensor F^θ over T_3^{edge12} ⊋ T_3^{cherry}/ℓp→ℓq (I_5 breaks p ≤ q; H_2⊗H_2 breaks p > q),
  Galois-norm single-point absorption N(1+2α_7) = −7; (6) W32.3.
- Closed LB list = charter matrix (N3) with detail: ϑ_w(H_6) = ϑ_w(H_7) = 367.817755 (r = 3.25931652); balanced S2a peaks 3.258805370;
  "k3_marg_base beats S3b (3.259179 vs 3.259086) on 15D yet peaks below 3.258805"; custom Subst(3) on (R40,R75,R55) ≤ 3.258831988;
  H_6 has 0 free and 0 one-conflict additions; R170_w26^{2,3,4} over H_6^k OPTIMAL at exactly 3.258840066218353104.
- Staged, not finished: probe_p4a_z4_cpsat.py (Z4_H150_152_4D: 566 v, 21,007 e, 26-IS known, α ≤ 29; proving α ≤ 26 closes classes
  150,152; "ready to run ~2.5 m"); d7/d8 unquotiented W55555 runs. [archive README says these statuses were superseded by
  docs/RESEARCH_CHRONICLE.md; FINAL_ARCHIVE_SUMMARY lists "unquotiented d8_WLxW55555 (12,111)" i.e. no gain.]
- "Genuinely open non-circular frontiers" as of Dec 8: primal — d8_WLxW55555 (needs +33); non-baseR5 algebraic core at d ≥ 7..12
  (observation: ϑ_w(H_6)^{1/5} would rise above 3.260 if weights moved from [359,322,19,26,0,8,8] by −k B, +k H, +k V).
  Dual — Las_2(C7^3)+SA_3/SA_4 below 34.0; and asymptotic non-conic UB which "MUST satisfy W32.3 on toy C5/C7^c before touching C7^d";
  untested avenues named: non-commutative/entanglement-assisted capacities or Tsirelson-type nonlinear Bell inequalities;
  Brascamp–Lieb on Z_7^d; Z_7/D_7-equivariant cohomology of Hom(C7, G^c) / Fadell–Husseini index; **"non-idempotent Fourier leakage
  floor combining Δ_ϑ(S) with {0,1} convolution 1_S ⋆ 1_S strictly outside 2-point SDP cones"**.
FINAL_ARCHIVE_SUMMARY: index of campaigns archived at wrap-up (all in research/, other readers): stage24_direct & charter_p1..p4
("Las_2(C7^3)+SA_3/SA_4+CLQ+OH7 (~33.968 / certified 34.3718)"); asymptotic_dual_attack (12-graph W32.3 harness; chiral d=7 witness 3,430);
boolean_3wave_attack ("exact Hard-Core 3-Wave Annihilation Identity (K_3 − 1)"; "exact F_7^×-linear 1-word Delsarte/MacWilliams LP
collapse through d=25 (0.999995·ϑ^25)"); linear_code_gateway(_v2) (genus-2 MacWilliams LP: G2_unc(7) = 3,291.72, G2_cpl(7) = 2,842.65;
"unconditional Block-Kronecker No-Go theorem"); saturn_geometry_c7 (d=4 packing 105 → 108; 18 non-conic functionals audited);
gen25/gen26 (refutation of R_sat* = 1/4; [13,8]_7 DFS). 14 binary *.qgraph caches (~400 MB) excluded from git.

**Inconsistent Las_2(C7^3) numbers across my partition (all numerical; flag for §6):**
34.6907 (m_orb=43) and ≈34.4552 (m_orb=55) [archive/BREAKTHROUGHS §4.2]; "34.10 ≤ Las_2(C7^3) ≤ 34.375333" [CHARTER, HANDOFF_NEXT_WINDOW];
"knee ≈33.4 (dual ≤ 36.3657)" [DEAD_ENDS_REGISTRY §3]; "~33.968 / certified 34.3718" with SA_3/SA_4+CLQ+OH7 added
[FINAL_ARCHIVE_SUMMARY]; and Lasserre level 2 on C7 itself = 3.0, on C5 = 2.0 [UPPER_RESEARCH_REPORT testbed]. These refer to
different symmetry reductions / added cuts; none is an exact value.

### N17. docs/BREAKTHROUGHS.md (current; curated; last section dated 2026-12-15) — READ IN FULL
Tags used by the source: [Lean 4 Certified] (in ShannonC7/); [Lean 4 Prototype — 0 sorry] (in research/stage*/lean_proto, not promoted);
[Zero-Solver-Trust Audited]; [Audited Analytic/Computational]; §6 only: [Proved — lead-reviewed] ("not yet independent audit").
§1 Records. Θ ≥ 3258840066218353/10^15 (Wave26, d=340) [Lean]; 14-step strict chain `c7_lower_hierarchy_w26` in Main.lean.
  Θ(C7^c) ≥ 2056599295491104/10^15 [Lean, Stage20Records `c7_compl_sandwich_s20`; champR8 profile [319,308,6,6,0,1,1], d=6144].
  Finite ladder [Lean]: 3,10,33 exact; 108..114; 367..399; conditional α(C7^4) ≤ 113 ⇒ α(C7^5) ≤ 395
  (ConvexCornerAndQuad113Reduction.lean); ≥1,109 (6); ≥12,143 (8, Stage21Records); ≥39,684 (9); ≥134,753 (10); 15..17; 18: ≥1,643,048,719;
  19: ≥5,359,696,580; 20: ≥18,184,849,857. Tier II: α(C7^7) ≥ 3,686; α(C7^4) ≤ 112; α(C7^5) ≤ 392; d=11..14.
  Catalytic [Lean]: α(C7^2⊠C5) ≥ 23 > 10√5; α(C7^3⊠C5) ≥ 74; α(C5⊠C7^4) ≥ 236; "general vertex-transitive and Paley quadratic-lift
  theorems for p ∈ {5,13,17,29}" (Stage21Records).
§2 Primal structures. Continuous torus equivalence [Lean]. K_{7/2} function-graph ladder 33,108,367,1109,3684 and α(W_L^2) ≥ 1,108 > 1,089
  [Prototype]. Chiral symmetry breaking at d=7: 3,426 (C7^7/Z_7, 492 orbits) and 3,430 strictly chiral sets; "(1,3,6) wave condensation";
  integrality-gap inversion law [Prototype/Audited]. 4D Euler shear 105→107→108 [Audited]. Exact 5-diagonal theorem: all three 35-vertex
  5-diagonal subgraphs of C7^2 have α = 9, so every 10-set of C7^2 hits ≥ 6 of 7 diagonals; waveguide bounds W_{(1,1,2,2)}({0,4}) ≤ 108,
  H_{(1,1,2,2,3)} ≤ 378 [Prototype].
§3 Barrier theorems.
  3.1 Complement-Sacrifice lock [Lean: ComplementDuality] + W32.3 sharpening [Audited analytic; research/01_spectral_and_upper_atlas/upper_attack_v6/gen24].
  3.2 Asymmetric all-power copositive collapse [Lean].
  3.3 THETA+SA_3+CLQ+MET = ϑ^d ∀d ≥ 4 [Prototype: Stage23C2.lean; base d ∈ {4,5,6,7}, numerical semigroup ⟨4,5,6,7⟩ = {d ≥ 4}].
  3.4 Sublinear Lovász–Schrijver: "Thm S48′ (10-line zero-computer proof): lim N_+^{k(n),sym}(C7^n)^{1/n} = ϑ for every k(n) = o(n)"
      [Audited analytic; research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md]; 1-vertex Schrijver (3/7)^d collapse [Prototype];
      16,564-dim Las_1.5(C7^5) = 401.928 [numerical].
  3.5 Fractional Haemers all fields ("3-line Grassmann submodularity") [Prototype]; "Thm W26.1: every sound ⊠-closed s-tensor support
      (∀s ≥ 2) and all 9 standard 3-tensor asymptotic-spectrum fitting functionals collapse to ≥ H_f = 3.5 by oblique telescoping-
      projection peeling" [Audited analytic]; Conj B2.3 refuted (`conj_b23_refuted_cay41`) [Lean, Stage21C2Records].
  3.6 `p7_multilinear_biclique_separation` [Lean]: equivariant topological chromatic bounds (box complexes, Hom(T,C_n^d),
      Fadell–Husseini) capped at rate ≤ 2 < ϑ(C7^c). [So the "equivariant cohomology" avenue named open in HANDOFF_NEXT_WINDOW is
      listed here as sealed.]
  3.7 "Thm W2-21" Holevo–restricted-invertibility collapse of entangled-ONB stabilisation; "Thm S80(a)" sealing all 1-marginal cones
      ⊇ SEP_m [Audited analytic].
  3.8 Non-Perron barrier [Lean].
§4 Linear codes and Fourier. 4.1 [Lean: LinearPrimeCayley, Thms G13, G15, Cor G15b]: α_lin((C7^c)^d) = 7^{⌊d/3⌋}; Θ_lin(C7^c) = 7^{1/3}
  ≈ 1.912931 < 2.056599 ≤ Θ(C7^c) (`c7_compl_linear_vs_nonlinear_gap`). 4.2 Fourier defect identity; "optimal packings concentrate
  92.0% (d=5) to 99.33% (d=10) of Parseval energy inside the Lovász kernel modes ({±3})"; hard-core 3-wave identity (K_3 − 1), verified
  < 1e-12 up to d=7 [Audited]. 4.3 "Thm G78(c)": equalised 4-triple distribution gives constant negative edge value
  η_eq = −0.094412713344 on C7 vs +0.309017 on C5 [Audited analytic]. 4.4 **Linear-code exact saturation: private-glued active-free codes
  H_{15,4}^{priv_glue}(2,2),(3,3),(2,3) "exactly saturate ϑ(C7)^15 at dual rate R = 4/15 > 1/4" (0 violations over 7.52M coset-codeword
  pairs; max|avg_cos+1| < 5e-14), refuting R_sat* = 1/4 and w_0^{(4)} = 15; 0/61 multi-private gluings at n=12,13,14 saturate**;
  genus-2 MacWilliams LP to d=7; Block-Kronecker no-go; 70/70 edge-free linear codes matroid-indecomposable [Audited].
§5 Instruments (TrieVerifier, Vec4, GPU engine, factor_wmis.cpp, Midpoint-Fourier Las_2 reduction 16.2–29.6×, W32.3 12-graph gate).
§6 Step 19 (2026-12-15), all [Proved — lead-reviewed] unless noted:
  - Theorem R7: every ϑ-tight true relation A⊠L ≤ A⊠R with L,R disjoint unions of strong powers of C7 and A vertex-transitive is
    trivial ⇒ no finite relation in N[C7] certifies Θ=ϑ. Mechanism: second positive root 1.2741 + χ̄_f budget λ = 3.5/ϑ per dimension
    ⇒ Farkas contradiction. Checked: 50-digit margins + independent LP; C5 calibration feasible (K̄_5 ≤ C5^2).
  - R8 (Galois curve) for any finite family of VT graphs with positive real embedding σ: ϑ(C7) ↦ 1.2741. Covers C7^c, C5, G27, Kneser,
    Paley, perfect graphs. R8′: no finite VT certificate of Θ(G)=ϑ(G) whenever ϑ(G) has a real conjugate in (0, ϑ(G)); among odd cycles
    only C3, C5, C9 are "Galois-silent" (verified n ≤ 45, "proved for all n").
  - G0–G4: 42-, 44-, 45-vertex ϑ-cores of C7⊠C7 have χ̄_f = 12 < 12.25, not preorder-equivalent to C7^2, cannot be filled tightly from
    powers of C7; gadgets used linearly and one-sided are eliminable.
  - R9 Galois entropy J(G) = inf D(x‖z); R10 Galois affinity Φ_s(G) = sup Σ x^{1−s} z^s; R11 row-sum lemma for every graph
    ((1/ϑ(H))·1 ∈ TH(H̄)) ⇒ Φ_s multiplicative when one factor is Galois-proportional (all VT graphs are); R12 conditional
    multiplicativity; "remaining finite door: products of two non-proportional gadgets (theta-body curvature, correlated conjugate
    couplings)".
  - Theorem BD: Θ(C7) < ϑ(C7) ⇒ a monotone ϑ-derivation with D(C7) < 0 on all graphs (derivative of a Vrana path); so a first-order
    finite certificate from ϑ-tight relations would prove Θ=ϑ, and R7–R12 show none exists in their classes. Relation to Fritz's
    Vergleichsstellensätze (arXiv:2112.05949, 2003.13835) boundary case "appears open".
  - Branch-B candidate F_c = ϑ^{1−c}(σϑ)^c ("Galois-twisted Lovász"): σϑ(C7) is the Hoffman ratio at the second eigenvalue;
    consistent with every recorded relation for c ≤ 0.018694 (C23 code binding); spectral for some c>0 iff
    α(C7^k) ≤ ϑ^k (1.2741/ϑ)^{ck}.
  - Round 6 [Audited analytic/computational]: B1 (one eigenspace is both S27's ϑ-certificate and G27's rank-7 form −(A−I)/6);
    B1′ (C7 has two non-adjacency classes ⇒ min circulant fitting rank 5); B2.5 (signature-plus-handle functionals ≥ ϑ on C7);
    A2.1 ghost theorem (ϑ-statistics cannot separate C7 from G27); S6-3/S6-8 (finite product-type relation sets blind at the apex;
    M_1(n,C5) = 7·3^{n−1}; "the Stage-34 squeeze relations are false").
  - C9 vs C7: C9 min poly y^3 + 27y^2 − 81y − 243; tight-fill LP feasible; needs 2-dimensional compressions; smallest skeleton:
    C9⊠C9 filled by 6 single vertices, one C9, a 63-vertex piece of C9^3, a 27-vertex piece of C9^4 (χ̄_f margin 20.06 vs 20.25),
    "not yet realised combinatorially". Speculative dichotomy (conjecture): Θ(C_n) = ϑ(C_n) iff n ∈ {3,5,9}.

### N18. docs/RESEARCH_CHRONICLE.md (current; through Step 18) — READ IN FULL
Organised by 8 families; each row: approach | scope | reason closed | tier+source. "Tier I-Proto" = Lean in research/*/lean_proto (not
in certified tree). "Tier III" = analytic argument in a research note (mostly research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md, not Lean).
Exact failed assumption per row (only what is not already in N15/N17):
Family A (SDP/copositive/Lasserre):
- Tier1a (SA_1+PSD+2^d-box), all d=4q: closed at ϑ^{4q} by an explicit Z[cos π/7] Fourier certificate M_4 lifted by tensor powers [Lean:
  UniversalSOSAndTensorBarriers].
- All 2-point clique cuts ϑ_clq, QCQ, HYP, odd holes/antiholes: value drops strictly at d=1,2,3 (3, 10.5, 36.33) then equals ϑ^d for
  every d ≥ 4 [Proto Stage22C1; Tier III "Thm S31(c)"].
- Sublinear N_+^{o(n)} (Thm S48′) and "full 3-point Las_2^{3pt} collapses identically (Thm S37)" [Tier III].
- Pure 4-point Las_2: on the full 159×159 C7^3 reduction lies in [34.10, 34.3753] ⇒ not submultiplicative; "bounded-weight Las_2^+
  snaps to ϑ^m via P_L-leakage conservation (Thm S78–S79)"; Las_2^+(C5^n)^{1/n} → √5 [Proto + Tier III].
- Krivine–Stengle KS_{o(n)} → 3.5 (Touchard–Poisson); KS_2^+ snaps at n ≥ 4; layer-cake CPSD unsound on C5 (2 < √5).
Family B (rank/tensor): Haemers/Bukh–Cox every field incl. catalytic; projective rank, "oblique ξ_f^{obl}"; all ⊠-closed s-tensor supports
  (Thm W26.1; includes T_3^{edge12} ⊋ T_3^{cherry}); OpenAI "family 379" wire-network/Euclidean mean-width tensor prices ≥ 3.5
  via Crofton cut integrals (Thm R-F379); Conj B2.3 false but weakly-fitting 3-tensors violate ⊠-closure (gate G3);
  polynomial/CLP/multiplicity-CLP over F_7^n: non-adaptive bivariate ≥ 3.5^n (Thm G37), adaptive ≥ 5.406 (Thm S43), char-7 and
  P-adic block polynomials lock at 7^{2/3} ≈ 3.6593; Schatten-p ψ_p(C7) ≥ 3.874; quaternionic ϑ_H ≡ ϑ.
Family C (quantum/info): Petz all α, sandwiched α ≥ 1/2 ≥ ϑ (α<1/2 unsound on K̄_2); Wang–Duan, Θ_NS = 3.5; single-party NPA_k all
  levels (tracial and non-tracial) = ϑ; 2-player synchronous α_qc(C5) = 2 < √5 (unsound); all 1-marginal cones ⊇ SEP_m ≥ ϑ (Thm
  S80(a)); PPT_dual not submultiplicative; Vrana simplex/convex corners "polar duality lock" [Lean: ConvexCornerAndQuad113Reduction];
  polymatroids/Copy-Lemma/Zhang–Yeung: "MDS time-sharing satisfies 100% of linear Shannon and non-Shannon inequalities at 3.5 or ϑ".
Family D (topology/geometry): equivariant topology sealed at rate ≤ 2 (p7_multilinear_biclique_separation) — "corrects a stale note in
  archived HANDOFF_NEXT_WINDOW.md that listed Fadell–Husseini as untested"; sheaves; phase schemes; hyperbolic/Lorentz/CAT(0)/Orlicz.
Family E (Fourier/Galois/torus):
- All 2-point continuous-torus and power-spectrum bounds, every n ≥ 4, closed at ϑ: interior PSD witnesses u_*^{(4..7)} lifted via
  ⟨4,5,6,7⟩ satisfy all-order generating-function conservation, box-packing, L^2, fixed-k tube fibres and KL/n ≥ +0.491 at ρ_n = 1
  (Thm W21.2′/W21.3) [Tier III].
- All 3-body continuous-torus box-packing and B_n-symmetrised bispectrum (n=1..5 and n ≥ 42 analytically): saturate via
  γ_box(C7) = 0.9917 < 1 (Thm W22.1′); "B_n-symmetrisation destroys rank-1 granularity" (Thm W22.3′) [Tier III].
  **[Failed assumption: the B_n-symmetrised 3-point object retains the {0,1} structure; it does not. Non-symmetrised 3-point is not
  covered.]**
- **Pure cyclotomic / Galois-norm / (1−ζ_7)-adic congruence + Lovász + Parseval, all d: closed — "A_2-lattice cyclotomic units +
  pure-kernel Parseval padding drive Lovász active LHS to O(0.1655^d) (Thm S42); exact N(1+2α_7) = −7 causes single-point Galois norms
  to be absorbed as 2.604^d ≪ ϑ^d"** [Proto Stage23C1 + Tier III]. (This is the earlier form of "arithmetic at the prime above 7",
  which Step 19 R8 seat α reports closed again; the failed assumption is that a *single-point* norm/congruence constraint on Fourier
  coefficients survives exponential padding.)
- Single-copy "Galois-union graph" G_Gal^{(n)}: lim ϑ(G_Gal^{(n)})^{1/n} ≥ 3.317471 (99.994% of ϑ) [Tier III] — i.e. taking the union
  of the three Galois-conjugate distance graphs lowers ϑ-rate only to 3.317471 (numerical/analytic lower bound on that functional).
  1D tri-shell zero-edge products Farkas-infeasible (Thm W31.4) ⇒ "signed laws like G78(c) must be lifted via global non-factorised
  n-D duals".
- Hypercontractivity single step 6.97; Blichfeldt ≥ 3.5; dilute-phase mirage.
- **Hard-core 3-wave identity: "exact identity S^2 = B*σ^2 verified to < 1e-12, but continuous signed solutions satisfy it on C7^3,
  C7^4 without forcing Δ_ϑ > 0; requires binary {0,1} coupling"** [Tier II].
Family F (linear codes over F_7): Θ_lin(C7^c) = 7^{1/3} [Lean]; 1-word LP → 0.999995·ϑ^25; genus-2; nonnegative edge-free Poisson
  kernels F(0) ≤ Z_1^n (Thm G61); constant-d_0 coset exclusions pinned at w_crit = 0.5260 (Thm G63/G66); H_{15,4}^{priv_glue} saturate
  ϑ^15 at R=4/15; Branch-3: expanders closed by Hoffman (W2-19), reducible by edge-span factorisation (G78(b)), connected by dual-subcode
  projection; **"largely closed except Tier-3 symmetric d_dual ≥ 6; cyclic H_cyc resists coordinate-only duals (LP_coord = 0)"**;
  no edge-free [13,8]_7 found (0/912,029+ extensions) — "no code found past rate 3/5" (search, not a proof).
Family G (primal): as N15 L-rows, plus: unquotiented W_L⊠W_55555 locked at 12,111 (d=8; 300 s 32-thread) — settles the "d8" item
  left open in N16; Euler-shear trails records at d ≥ 5 (338, 1089, 3380).
Family H (finite powers): α(C7^3)=33 [Lean]; "Las_2 + CLQ_3 + CLQ_4 certified 34.3718 (raw_ub 34.0871; 7,794 active cuts), still > 33";
  α(C7^4) 108..114 Lean / ..112 Tier II; W_5555 = 108; α(C7^5) 367..399 Lean / ..392 Tier II; Z4_H150_152_4D 26 ≤ α ≤ 29 (later
  exact 26 in Steps 12–16).
Stage 25 addendum (Cycles 1–9; "100% zero-shared-code audited"): sealed — mixed-base co-homomorphism Φ_T (unsound: Haemers 1979),
  Wang–Duan β, oblique C5⊠H27; fixed-a WrapSlab (dilutes 0.9479^{d−a}); "Thm C4-G2" all multi-term group-orbit and dominated-sum
  Block-Kronecker genus-g duals; five NL-2 nonlinear bridge candidates, all refuted on gate G1 (C5^{2m}) by twisted crystals and
  fibre-switch "Thm C7-S1" crystals (J_4: 0.600 → S_8: 0.360 → S_16: 0.323136); the "entire baseR5/H_6/H_7/G_15/G_44 manifold" on the
  LB side — **with an explicit CORRECTION (Dec 11 forensic audit): that seal applies only to fixed abstract Letter.sep port-monoids;
  blanket retirement of physical 5D-factor expansions was disproved by "Astra6.2" (3.2588407508) and Stage 26 Cycle 19
  (3.2588407516490791)**; convex Meyer windows suffer Brunn–Minkowski 2^m — **but non-convex multi-island windows escape (Thm P19-3)**.
Stage 26 (forensic audit of ~150 stages; Class A = true all-n impossibilities with explicit hidden assumptions; Class B = premature
  over-kills reopened; Class C = arbitrary compute cut-offs reopened). New Class A seals, each with stated scope/escape:
  * 1-point, 1D-line, fixed-r periodic torus Z_7^r × P_3^m, single-/two-centre OA P_3^d-local NONPSD-QV (decay O(d·t_1^{d−w})).
    Escape: E_{(2,2)}-conditioned NONPSD-QV (H_7 + Z_Bridge2), (d−1)-th sine multipoles (0.7530^{d−1} leak), proportional-rank
    r ≥ n/2 coupling.
  * "3-line DNN-impossibility (Thm D21-1)": ⟨X_Lov^{⊗d}, M_{d,k}⟩ ≡ 1, so no PSD+Nonneg dual certifies Ψ_{d,k} < ϑ^d; decoupled
    block-cover floor β_r ≥ ϑ^r (β_1 ≥ (7+ϑ)/3 = 3.4392); every K_2 axis leaks cos²(3π/7) = 0.049516 on the ±3 carrier.
    Escape: non-decoupled multi-axis quantisation.
  * Non-tensor-stable Y_2 moments; unweighted 2-pt Parseval; 1-letter channels. Escape: tensor-stable multi-word functionals.
  * Six more W32.3 families (von Neumann projection norms types I/II/III, tropical fitting, Sym²+PPT, Hausdorff–Young, ϑ-dominated
    semiring envelopes, SEP/DPS_k, Stanley–Reisner, circulant CVZ 3-tensors, Viennot P_n).
  * Untruncated Las_2 (54,538×54,538) + 105,906 CLQ3/4 on C7^3 stays in [33.90, 34.20] > 10ϑ "without degree-6 Las_3 blocks".
  Stage 26 "breakthroughs" (15/15 ALL_PASS each):
  (1) **Lower records Cycles 19–23: 3.258840751649 → … → 3.258840754746108517194270523056 < Θ(C7) at d=700 (C23), 500,650,591
      pairs verified 0 conflicts** — this is the audited (non-Lean) lower bound in CLAUDE.md.
  (2) multi-zone chiral non-Cayley torus windows d=3..7: 30, 107, 367, 1,098, 3,620 (beating linear Cayley ceilings 21, 98, …, 1,029, 3,087).
  (3) H_7 := C7^2 ∪ E_{(2,2)}: α(H_7) = 9, **exact α(H_7⊠C7) = 30 < 33**, α(H_7^2) ≥ 84, H_7 ≤ 10.608794, H_7^{⊠2} ≤ 121.092468;
      "exact rank-12 Z_Bridge2".
  (4) **"First-ever zero-SDP certified beats of ϑ^4, ϑ^5, ϑ^6": exact slice-sum superset P_sup(P_3^6) + m=5 32-pole certify
      α(C7^6) ≤ 1333.507582 < 1333.511977 = ϑ^6; C7^5 ≤ 401.930481; C7^4 ≤ 121.099012; C7^3 ≤ 36.344076; C7^2 ≤ 10.614694**
      — finite-power bounds marginally below ϑ^d with an exponentially vanishing gain (leak 0.753020^{d−1}); no asymptotic content
      (and far weaker than the combinatorial 114/399/…).
Stage 27 (pure-theory seminar): seals B10 (vacuity of ⊗-closed K̄_2-calibrated degree ≥3 copositive cones), **B11 (C_6^{⊠n} radius-2
  immersion barrier: every single-observer / P_5^{⊠n}-local property also holds in bipartite C_6^{⊠n})**, B12 (factorised-bundle
  Haemers wall ≥ 3.5 for Φ_Box), B13 (single-marginal DNN entanglement-coherence collapse 3.6394^n), B14 (pair-configuration
  Z_2-index ≤ 2n); "exact 3-Universe dichotomy (Θ ≤ Θ_tr < ϑ vs Θ < Θ_tr = ϑ vs 11-Law Universe III)"; intermediate target
  Θ(H_7) < ϑ^2 ("Rosetta Stone").
Stages 28–41 table (zero-shared-code dual audits claimed). Items bearing on the frontier:
  * S32: "unconditional all-n Parrilo K_1 collapse (> 0.37146806 ϑ^n, Thm 32-3B.1)"; S33: all-graph K_1 and parity-2 K_2 collapse;
    FULL K_2^* on H_7 (9.0142), C7^2 (10.000004); "contextual Strassen–Fritz duality (33-C1.1)".
  * S34: **random-set ghost G0**; G27^{⊠3} (180.6M-dim): FULL Las_2/NPA_2^{tr} = 356.2378 > 343, Parrilo K_2^* 351.1283, Las_2+P2
    345.0001 — "Haemers-blindness" (these hierarchies do not see Θ(G27) ≤ 7); "universal all-s disconnected slice-rank collapse".
  * S35: **"first Class-A beyond-2-point SDP seal directly on C7^{⊠n} (Thm 35-T1.1: 3-pt → ϑ)"**; α(Q_343^*) = 49.
  * S36: random-container LFIC′ up to 4.607281^n; **"unconditional box-dual floor L ≥ 3.288013 (36-T1.7)"**; retirement of universal
    giant-mode/box/Bohr inverse theorems; "Shannon == ZY98 == Ingleton".
  * S37: literature scavenge (21 arXiv 2024–26 papers + 4 OpenAI-math); **"continuum O_p ∈ Δ(G) (0<p<1), Θ_q(H27) ≤ 7 < 9"**
    [a continuum of spectral points on which H27 evaluates ≤ 7 — value on C7 not stated in this file; flag §7]; exact 34-coefficient
    independence polynomial of C7^3 (33/33 roots real negative).
  * S38: "universal non-product submodularity/tracial/2-quasitrace wall ≥ 3.5^n"; exact signed Las_2(C7^2) = 10.0127612;
    indefinite 4-body Whole-Cube ⊆ Las_2; random-MIS null controls A38-2/A38-3.
  * S39: **Thm T1-6 (T1-OR-SEAL): all OR-supported signed Las_2 primals cap at 3^n (C7) / 7^n (G27)**; ϑ(CORE_5D_MAX_THETA) ≤
    388.105195; "Thm T4-BUT killing all column-clean shears across 100% of Δ_2 via F_0^r·0.853356^{t_0}".
  * S40: erratum A39-1; Las_2^+(G27^4) ≥ 2,137.4268; **"permanent closure of ALL rank-1 contractive ℓ_p (p=2 unique) and ALL
    unitarily invariant oblique idempotents (closing S29-Tracial-Mult)"**; "pr_F̄(T) ≥ 4 on all 18 maximal 4-tensor families of C7";
    empirical Law M3-D1 (d ≥ 4 codes suppress (±3,±3,±3) modes 4–9× below random-MIS nulls); "U-Erasure barrier".
  * S41: "Thms CS41-All-s-PR and CS41-Cross-All-s (conditional on S34 T2.1/T2.2(1))": all ⊠-sound partition-rank invariants and all
    OpenAI Nov-24 R1 crossing sums at every order s ≥ 2 and every characteristic ≥ 3.5 on C7; Thm CS41-G27-Inertia
    α(G27^n) ≤ (7^n+5^n)/2 (⇒ α(G27^4) ≤ 1,513); Chebyshev barrier Ω(7^{n/2}); **"Formal retirement of fixed-level Las_2 for Θ(C7)":
    Las_2^+ and Las_2^{signed} proved supermultiplicative; full 183-block Las_2(C7^4): pos ∈ [114.63044, 116.37658]
    ("finite α(C7^4) ≤ 116 only"); Cor A41-4: L_∞^+(C7) ≥ 3.2721 > C23** [this is the source of the brief's "[3.2721, ϑ]" window:
    the limit of Las_2^+(C7^n)^{1/n} is ≥ 3.2721; whether it is < ϑ is not stated]; C23 is 680/710 = 95.77% captured by two rotated
    Dual-Bohr frames; converged on "Edmonds 3-block basis-minimisation".
Socratic Steps 1–18 table: (1–6) oblique-idempotent OR-power duality Θ(G) ≤ |V| / lim H_f^F(Ḡ^{*n})^{1/n}; **first explicit char-2
  separation Θ(C7^c *6) ≤ 87 < 88.22 = ϑ(C7^c *6)** [for the OR-power of the complement]; char ≠ 2 inverse-box identity Σ_q B_q = 2I_q;
  π-adic quadrature and "L_7 kill"; (7–11) Hopf/Dirac, **real-rootedness of I(C7^{⊠n}, z)**, **all-k Las_k supermultiplicativity
  (Step 8)**, Dual-Bohr frames Y_2..Y_5, Krein–Bessel, exact Krein-projection rational SOS explaining Las_2(G27^3) failure via
  Cov(d,t) < 0, Z[ζ_7] N(det) = 2^6·7^8 char-2 vs char-0 separation; (12–16) Thm A2 border-minrank collapse
  (H_f^C(C̄_{2k+1}^{*n}) border = 2^n); char-2 record Θ(C7^c *8) ≤ 365 < 392.76; **α(Z4_H150_152_4D) = 26 exact**; 16,802-node SLP
  certifying 2 ∈ I_6(M_{G_min}); α_tr(C7^c) < ϑ̄_7 (5-line); (17) Θ_tr(C7) <? ϑ: Chebotarev |supp ĥ| ≥ 5^n floor (Thm 17.2),
  Grassmannian overdetermination; (18) continuous-torus lattice ceiling ≈ 3.21, lattice records d=4: 105, d=6: 1,092;
  **"refuted baseR5's 3.259317 ceiling: 368.4179 ≤ θ(G_710) ≤ 368.7035, G_bridge900 = 368.943"** [i.e. finer uncompressed quotients
  have weighted ϑ above the Γ_6/Γ_fine ceilings of N10; this bounds what that construction family could reach, it is not a code];
  Thm 2C-1 closing fixed-degree Void-W (Void-Schrijver snaps to ϑ^4 at n=4).
Chronicle's "exact handoff into Step 19": dual front unsealed = (a) char ≠ 2 affine pole-excluding bounds on H_f^C(C̄7^{*n}) / ξ_f
  exploiting det(B_7) = 2, or a new non-submodular Φ ∈ Δ(G) inside W32.3; (b) exponential-degree (k ~ 1.055^n) / ≥5^n-support global
  classical void exclusion. Primal front = multi-frame (K ≥ 4 rotated Dual-Bohr frames) and m ≥ 3 unions over G_710/G_bridge900;
  6D non-lattice search from Y_6 = 1,092 (needs ≥ 1,198); aperiodic/probabilistic all-d families. Optional: Θ_lin(C7) < ϑ via
  Edmonds 3-block basis minimisation (11.76% Δ_2 island s < 0.0993 r).

### N19. docs/HANDOFF_CLAUDE_STEP19.md (Dec 15, after Step 18) — READ IN FULL. The seal table, verbatim in substance
§1 ground truth: Lean 3.258840066218353 ≤ Θ ≤ ϑ ("74 files, 20,010 theorems, 0 sorry"); audited C23 d=700: 3.2588407547461085 < Θ;
Lean also: Θ(C7^c) ≥ 2.056599295491104, Θ(C7⊠C7^c)=7, Θ_lin(C7^c) = 7^{1/3}, torus equivalence, NonPerronBarrier.
Thresholds to beat C23: d=5: 368 (C23^5 = 367.55); d=6: 1,198 ("current best 1,118"; Step-18 pure-lattice record 1,092);
d=7: 3,904 (best 3,686); d=8: 12,721; d=10: 135,093.
[Reader: "current best 1,118" at d=6 appears only here in my partition; every other document in my partition gives 1,109 as the best
verified d=6 code (Lean `alpha_c7_pow6_ge_1109`). Possible typo or an un-recorded value — flag §6.]
§2 Calibration quartet: W32.3; G1 (C5^{2m}, incl. "nonlinear keyed-flat C5^4"); G0 (random ghosts) + A38-3 (random-MIS null);
positive control G27 (Θ ≤ 7 < 9; α(G27^n) ≤ (7^n+5^n)/2).
§3A **Seal table: five families, each with "exact hidden assumption that failed"**:
 1. Constant-degree conic/SDP/SOS/quantum-sound. Members: ⊗-closed copositive/PSD cones; ϑ', ϑ^+; 3-pt THETA+SA_3+CLQ+MET
    (Thm 35-T1.1: → ϑ all n); Las_1.5; fixed-level Las_2^+ and Las_2^{signed} (S41 Cor A41-4: L_∞^+(C7) ≥ 3.2721 > C23;
    L_∞^{signed}(G27) ≥ 7.31 > 7; Step 8 all-k Las_k supermultiplicativity; Step 10 Thm 10.5); Parrilo K_1, parity-2 K_2; Whole-Cube
    (PSD and indefinite 4-body); PSD 3-body Wilson loop; single-party NPA_k; abelian and SU(2) phase erasure; univariate fixed-matrix
    Chebyshev SOS (Ω(7^{n/2}) degree); fixed-degree Void-W / Inverse-Box MacroSOS (Step 18 Thm 2C-1: degree-preserving isomorphism to
    vertex Las_k; Void-Schrijver snaps to ϑ^4 at n=4).
    **Failed assumption: "constant degree / quantum-sound convexity (a single qutrit achieves ϑ_7), univariate fixed-matrix SOS, or
    degree-1 affine re-parameterisations (P_x ↔ W_y)".**
    [Reader on scope: for Las_2 the seal is "supermultiplicative, so fixed-level Las_2 at finite n gives no valid asymptotic bound, and
    its rate limit is ≥ 3.2721"; it does NOT say the limit L_∞^+(C7) equals ϑ. Growing-degree hierarchies are not covered.]
 2. Linear rank / submodular / partition-rank / tensor cuts. Members: Haemers and fractional Haemers (3.5 all fields); projective rank;
    all modular/submodular valuations (fields, Artinian/local rings, semifinite tracial vN algebras, normal/AW* 2-quasitraces);
    all rank-1 contractive ℓ_p; all unitarily invariant oblique idempotents; all ⊠-sound partition-rank and OpenAI R1 crossing sums at
    every order s ≥ 2, every characteristic (CS41, conditional on S34 T2.1/T2.2(1) per the chronicle); all-s disconnected slice rank;
    Class #1 CR_{0,2}; entangled k-tensor projective norms; Moreau polar cones; clique subrank; Plücker/Klein quadric; Step 10 Thm 10.2
    (Krein–Bessel rank-1 handle collapse ≥ ϑ), Prop 10.3, Thm 10.6; Step 12 Thm A2 (border-minrank collapse = 2^n); Step 18 Thms
    2A-1, 2A-2 (PSD principal-minor/Gurvits/Schatten-θ ≥ ϑ; diagonal-sign-invariant seminorms ≥ |V|; X_{I,I}=J OR-product trap;
    permanent and S_3-immanant non-submultiplicativity).
    **Failed assumption: "submodularity, Grassmann/partition rank, border/projective closure, PSD fitting matrices, or
    diagonal-sign-invariant norms".**
 3. Local / fixed-k / low-support / entropic / adaptive low-degree polynomials. Members: N_+^{o(n)}; fixed-r torus/OA; C_6 radius-2
    immersion (B11); single-marginal DNN (B13); smeared-slice H_k; polymatroids; cube-smear EPnI; vertex-Bethe/TRW/DJPR/Guerra/Viennot;
    Box-complex cohomology; Step 6 domino holonomy; Step 8 Hubbard–Stratonovich Q_Lov → ϑ, local P_3^{⊠n} shell capacity
    (1.44^n > 1.36^n), "cubic Galois Mahler measure"; Step 17 Thm 17.1 (CPTP dilution), Thm 17.2 (Chebotarev |supp ĥ| ≥ 5^n floor
    "sealing ALL low-dim subspace restrictions"), Kill 17-1; Step 18 Thms 2B-1, 2B-2 (Alon–Füredi deg_{F7} ≥ 2n, CLP ρ_7(1/3) = 6.156,
    generic Hilbert functions, trig LP dim ≫ |I|, exact Lovász isometry).
    **Failed assumption: "local/fixed-order projections that dilute at brick volume p_F = (2ϑ_7/7)^n = 0.9479^n → 0, or < 5^n-support /
    low-degree polynomial methods".**
 4. Phase-blind Fourier / inverse theorems / char-2 oblique. Members: universal giant-mode/Bohr/skewed-box/box-union inverse theorems
    (killed by keyed-flat C5^4); Stage 33 Thm 33-A2.2 (p=6 crater) and KM(37); "leverage explains Law M3-D1"; Steps 2–3, 12 char-2
    collapse (H_f^{F16}(C̄7^{*6}) ≤ 87, n=8: ≤ 365, "proving Ψ^{F16}(C7) ≥ 3.348 > ϑ_7"); Step 5 leading-order π-adic quadrature
    (L_7^m = 1.913^n).
    **Failed assumption: "phase-blindness, fixed-|f̂| ghosts, or char-2 cancellation (det(B_7) = 2 ≡ 0 mod 2)".**
 5. Periodic / pure-lattice / single-frame / local-search primals. Members: NonPerronBarrier.lean; baseR5 compressed H_6 monoid
    (≤ 3.259317); standalone (3,3,3) SA; Step 9 block-triangular sheared Bragg towers (R_cov = 1.36–1.42 ≪ 2.00), wavefield SA traps;
    Step 16 α(Z4_H150_152_4D) = 26 (closing B_5 classes 150,152 at ≤ 363 < 367); Step 18 continuous-torus lattice ceiling (~3.21),
    Laurent Mahler-measure wall (0/2,744 at M(P) ≥ C23), 5/5-axis 7-wrap jamming of I_5(367) (Thm 1B-1), single-frame cavity
    near-perfection (ϑ(H_free) ≤ k + 0.009 on 721-vertex slabs).
    **Failed assumption: "pure lattice periodicity, single-frame local swaps inside hyper-jammed force chains, or 2-frame port scarcity".**
§4 "Present" diagnosis: (i) Stage 29 "Mixed-Stopband Adversary (R = ϑ_7)" matches real C7^5 codes down to Void covariance effective
 rank (3.657 vs 3.689), generic F_7 Hilbert functions and 2-body void correlations; fixed-degree Void-W adds nothing over vertex Las_k;
 Thm 17.2 blocks any < 5^n-support restriction. (ii) Empirically α_tr(C7^n) = α(C7^n) (no tracial advantage found, r ≤ 16,20, n ≤ 3).
 (iii) **char-2 vs char-0 chasm: H_f^{F16}(C̄7^{*8}) ≤ 365 = 2.0907^8 < ϑ̄_7^8 while over C no collapse below ϑ̄_7 is seen**, and
 Thm 16-3A.2 certifies literal 2 ∈ I_6(M_{G_min}) on a 15-vertex graph. (iv) primal: lattices jam ≈3.21; I_5 hyper-jammed; 2-frame
 unions G_710, G_bridge900 have ϑ-rate 3.2606..3.2613 (ϑ(G_710)^2 ≥ 135,732 > 135,093) but 2-frame bridges are scarce ((1,1): 6, (2,1): 2).
§5 "Future" — the unsealed frontier as of Step 18 (i.e. BEFORE the Step 19 Galois work): Avenue 1.1 char ≠ 2 affine pole-excluding
 obstruction placing lim H_f^C(C̄7^{*n})^{1/n} or lim ξ_f(C̄7^{*n})^{1/n} in the W32.3 window (2.109916, √5], or "a true non-CVZ point
 Φ ∈ Δ(G) beating C5⊠G27 < 17.5 as a first test"; Avenue 1.2 exponential-degree (k ~ 1.055^n) or ≥5^n-support classical void
 exclusion on exact {0,1} void indicators W_y = 1 − Σ_{Δ∈{0,1}^n} P_{y+Δ}, or growing-degree deg = cn multivariate SOS (must pass
 G1 keyed-flat C5^4 and G27 < 9 first). Avenue 2: multi-frame K ≥ 4 Dual-Bohr unions / m = 3,4 powers over G_710/G_bridge900
 (question: how does ϑ(∪_{j≤K} I_j)^{1/5} scale with K — towards 3.28..3.31 or plateau?); 6D non-lattice search from Y_6 = 1,092;
 aperiodic growing-dimension families (nibble, template+absorption, multi-scale torus packing). Optional: Θ_lin(C7) < ϑ
 ("Open Lemma T4-DenseV", remaining 11.76% Δ_2 island).
**What this seal table does not contain:** no row about Galois conjugates of ϑ as an obstruction to Θ = ϑ certificates (that is Step 19,
after this file); the only Galois items are "cubic Galois Mahler measure" (family 3) and NonPerronBarrier (family 5), both used against
constructions/local methods. The table has no entry on asymptotic-spectrum points beyond "non-CVZ point" being named as open.

### N20. docs/OPEN_PROBLEMS.md (current; §7 "Step 19 update" dated 2026-12-15) — READ IN FULL
- §1: "both outcomes remain barrier-consistent". §2 pre-flight gate (soundness on C5, C6, C7, C7^c, C7⊠C7^c, H27, S27;
  submultiplicativity; W32.3). The long "sealed" sentence repeats N19's five families; the two open dual shapes (A) char≠2
  pole-excluding bounds exploiting det(B_7)=2 / new non-submodular Φ inside W32.3, (B) exponential-degree / ≥5^n-support void exclusion
  or growing-degree deg = cn multivariate SOS; primal targets as N19; optional Θ_lin(C7) < ϑ.
- §3: three primal avenues (new non-baseR5 cores d ≥ 6; full-torus chiral/soft-potential packings; infinite-state aperiodic families
  "because NonPerronBarrier rules out any finite nonnegative integer transfer matrix attaining ϑ").
- §4 finite-power table: α(C7^4) ∈ 108..114 Lean / ..112 Tier II; C7^3 SDP certificate best 34.3718 (target < 34.0);
  α(C7^5) 367..399 / ..392; Z4_H150_152_4D = 26 exact (closed Step 16); linear [13,8]_7 existence open (0/912,029+ extend;
  "d_max(5) ∈ {12,13}").
- §5 Lean backlog: promote Stage22C1/22C2/23C1/23C2 prototypes; promote Tier II (α(C7^7) ≥ 3,686, α(C7^4) ≤ 112, α(C7^5) ≤ 392,
  d=11..14); formalise W32.3, S48′, W26.1, W2-12/13/15, W2-21, S42, H_{15,4} saturation, genus-2 no-go; "resolve OpenQuestion_StrictGap".
- §6 (Stage 25, Dec 10): UB: "NL-1 / Θ_lin(C7) < ϑ nearly complete" (remaining: higher-moment hole-packing on Thm C9-B2′
  (|Z(M)|/7^d < 0.2175^d) for the 11.76% Δ_2 island; lifting Thm C9-B1A past K=2); "actual nonlinear Θ < ϑ still requires a non-conic
  non-fitting W32.3 functional OR cracking Branch NL-2 (Thm C5-1 binary phase-rigidity / inverse Gowers-U^3 passing gate G1
  J_4, S_8, S_16)".
- §7 (Stage 26 + Stages 31–36 detail). Items not already in N18:
  * Stage 26 lower-record chain: 3.2588400662 → 3.2588407505 → 3.2588407508 → 3.258840751649 → 3.258840751946 → 3.258840752232 →
    3.258840754442 → 3.258840754746 (C23: 258,639,591 side pairs + 242,011,000 terminal pairs; file joint_physical_c23.json).
  * Stage 32: exact identity 0.37146806 = 1/(1+c_*) = 1/|λ_min(G_△)| linking the triangular torus G_△ and the Parrilo K_1 collapse
    (K_1(C7^n; W_s^{⊗n}) > 0.37146806 ϑ^n and ≥ (1−O(1/n)) ϑ^n); "Parrilo K_2 breaks the naive 4-tensor at −0.02688 < 0";
    exact B_3-reduced S_3 3-point SDP on C7^3 = 35.127309; C_n ≥ c_* = 1.69202147; "Prop R32-6" covered-subspace zero-LP bound
    ϑ̄^{m_3−k} ≤ 7^{codim V}(1+|Z_k ∩ V|); universal spectral floor ρ_unif ≥ 0.623490.
  * Stage 33: K_1 collapse on all graphs (> ½·9^n on G27^n); parity-2-only K_2 collapse ("100% of K_2's power lives in parity-0 Sym²
    PSD"); "Lemma R33-5: any 7th K_2^* ghost must exploit the PSD ≠ SOS gap"; FULL K_2^* on H_7: 9.113851 → 9.01421288, on C7^2:
    10.002505 → 10.00000353; **"exact Galois reciprocity γ_2(C7^c) = γ_1(C7) = 0.78485132"**; Strassen–Fritz axioms for the
    "contextual copositive preorder" (Thm 33-C1.1, non-constructive); four caught errors.
  * Stage 34: G0 "[PROVED]" (φ(δ)=0 for δ>0, φ(0) = ln(Θ/ϑ)): positive-conflict flat/near-face lemmas cannot work.
    G27^{⊠3} numbers with tier "[CERTIFIED NUMERIC — very high confidence / PROVED mod 2.2e-14 basis]", later upgraded in Stage 35 to
    "[PROVED — EXACT RATIONAL]" (589/589 big-int PD blocks). **Nuances stated by the source: "> 7 does not prove = 9 on G27 since
    Las_2/9^n falls 0.667 → 0.526 → 0.495, and retiring Level-2 on C7 is heuristic prioritisation rather than yet a Class-A C7 seal."**
    3-pt Terwilliger(G27^2) = 51.5235; NPA_2^{tr}(G27) = 6.0; ξ_tr(C_{2k+1}) = (2k+1)/2.
  * Stage 35: Thm 35-T1.1 ("[PROVED — zero-computer, all-n, Lean-4 ready]"): closed-form flat Lovász matrix
    G_n^flat = r_1^n J + I − H_1^{⊗n} over Z[2cos(π/7)] ⇒ ϑ_2^{3-pt}(C7^n) ≥ 0.591009 ϑ^n for all n ≥ 3. Phase-Erasure Lemma (H4, τ^op):
    Berry phases erased in every fixed-level Hermitian/magnetic/NPA_t^{tr} relaxation (NPA_t^{tr} ≥ Las_t). α(Q_343^*) = 49 exact;
    "full 2,401-vertex C7^5[H_η] remains [OPEN]".
  * Stage 36 four-paradigm verdict: random-container LFIC′; "> 75–350σ Dual-Bohr condensation"; 5^n rank barrier; **box-dual floor
    L ≥ 3.288013 (cyc[3,1,5] = 35.54682)**; all universal giant-mode/skewed-box/box-union/L1-Bohr inverse theorems retired by 2-level
    keyed-flat codes (Thm 36-T3.1 + Lemma A36-1: "Inv(P,τ) ⇔ τ ≥ Θ(C7), zero leverage"); Gram-only umbrella rounding ≤ 3^n; single-box
    capture 100% at d=2..4 and 366/367 at d=5 (R_box ≥ 3.256089); synchronized product 7-bag atlases ≤ 3.0 < 53/16;
    **"Theory 4: pairwise rank-type char-0 polynomials of any degree collapse to ≥ 3.5^n, and cubic Galois amplification is
    double-blocked (Thm 36-T1.4)"**.
    Post-Stage-36 options listed: **(1) "asymptotic large-deviation 4-point (Las_2) exponent on C7^n (S_n ⋉ D_7^n symmetry reduction +
    quadruple-type variational limit) — sole surviving principled, G1-safe, keyed-flattening-immune dual route to strict Θ < ϑ"**
    [status after Stage 41: fixed-level Las_2 "formally retired" as supermultiplicative with L_∞^+ ≥ 3.2721; whether the
    large-deviation limit itself is < ϑ is exactly the brief's open "Lasserre level 2 limit in [3.2721, ϑ]" — no document in my
    partition computes or bounds that limit from above]; (2) box tests; (3) non-box primals; (4) Lean consolidation.
- §7 (second "7", Step 19): Galois obstruction R7/R8/R8′; Theorem BD; Branch B: F_c = ϑ^{1−c}(σϑ)^c "is spectral for some c>0 iff a
  spectral parity-balance code bound holds; any proof must couple at least two Galois orbits (round 7, Γ-4)". Open targets:
  "the parity-balance inequality, via the idempotence of code indicators; first-order certificates in gadget pairs; C9's
  two-dimensional compressions".

### N21. docs/LEAN_VERIFICATION.md + the Lean tree itself (ShannonC7/, 74 tracked .lean files; lakefile.toml; lean-toolchain v4.32.2; Mathlib v4.32.2)
What I checked directly (read-only, no build): `git ls-files ShannonC7 | wc -l` = 74 (59 modules + Main + 15 Tests - matches doc);
occurrences of `theorem|lemma` keyword ≈ 20,066–20,084 (doc says 20,010; consistent up to counting convention);
every occurrence of `sorry` / `native_decide` in the tree is inside a comment/docstring saying "zero sorry"; no `axiom` declarations
found by grep; local `.lake/build` has an .olean for every top-level module (60) and 14 test oleans. I did NOT re-run `lake build` or
`scripts/verify_axioms.sh` (heavy; ~38 min for AlphaC7Quad replay) — the "0 sorry / standard axioms" status is as stated by
docs/LEAN_VERIFICATION.md and docs/notes/progress.md (last recorded full audit there: 17,448 decls, 31 modules, Nov 28; later modules'
audits are asserted in the docs, not re-verified by me).
Read in full: Main.lean (tail + header), ComplementDuality.lean, NonPerronBarrier.lean (statements), and extracted every public theorem
signature of CubicBounds, ConicSubmultCollapse, AsymptoticSpectrumProbe, ConvexCornerAndQuad113Reduction, SheafAndSFTBarriers,
UniversalSOSAndTensorBarriers (headers + key theorems), ContinuousTorusAndCatalytic, LinearPrimeCayley, Stage20/21/21C2 Records (key
theorems). Data/witness files (J10pp, W2BJ10, Wave18Data, AlphaC7Quad, AlphaC7Cube, Tandon*, Wave*) were sampled only.

**Lean-certified main theorems, with statements as they appear in the Lean source** (namespace ShannonC7; G7 := SimpleGraph.cycleGraph 7;
α(·) := indepNum; Θ := shannonCapacity defined as sSup of d-th roots of α(strongPow G d)):
Core
- `shannonCapacity_tendsto`: α(strongPowPi G d)^{1/d} → Θ(G) (Fekete). `c7_shannonCapacity_tendsto`.
- `shannonCapacity_le_of_cert (cert : LovaszCert G β) : Θ(G) ≤ β⁻¹`; `c5_shannonCapacity_eq_sqrt_five`;
  `c7_upper_lovasz : Θ(G7) ≤ lovaszThetaC7` with lovaszThetaC7 := 7cos(π/7)/(1+cos(π/7));
  `c7_compl_upper_lovasz : Θ(G7ᶜ) ≤ 1 + (cos(π/7))⁻¹`; `oddCycle_upper_lovasz` (all k ≥ 1).
- CubicBounds: `cos_pi_div_seven_cubic` (8c³−4c²−4c+1=0); `lovaszThetaC7_cubic` (ϑ³+7ϑ²−49ϑ+49=0); `lovaszThetaC7_gt_three`;
  `lovaszThetaC7_lt_rational`/`c7_upper_rational` (Θ(G7) < 3317667207395/10^12); **`lovaszThetaC7_pow_ne_rat (d>0) (r:ℚ) : ϑ^d ≠ r`**;
  **`c7_lovasz_unattainable (d>0) : α(strongPowPi G7 d)^{1/d} < ϑ`**.
- Haemers: `shannonCapacity_le_haemers_rank`; `haemers_minrank_c7_ge_four`.
Sandwich (Main.lean)
- `c7_shannonCapacity_sandwich : 3258840066218353/10^15 ≤ Θ(G7) ∧ Θ(G7) ≤ lovaszThetaC7` (lower part = `shannon_capacity_c7_lower_w26`,
  Wave26Lower, d=340). Strict hierarchy theorems `c7_lower_hierarchy` … `_w25` (and per-wave `_gt_` lemmas).
- `c7_compl_sandwich_s20 : 2056599295491104/10^15 ≤ Θ(G7ᶜ) ≤ 1 + (cos(π/7))⁻¹`; `c7_compl_lower_s20_strict_improvement`.
- `c7_compl_linear_vs_nonlinear_gap : linearShannonCapacity C7ᶜ = 7^{1/3} ∧ linearShannonCapacity C7ᶜ < Θ(G7ᶜ)`.
- Open-problem Props (definitions, not theorems): `OpenQuestion_StrictGap := Θ(G7) < lovaszThetaC7`;
  `OpenQuestion_ExactValue := ∃ c : ℝ, Θ(G7) = c` (trivially true as written).
Finite powers (all `strongPowPi G7 d`): `alpha_c7_pow1 = 3`; `alpha_c7_pow2 = 10`; `alpha_c7_pow3 = 33` (AlphaC7Cube);
`c7_pow4_sandwich : 108 ≤ α ≤ 114`; `c7_pow5_sandwich : 367 ≤ α ≤ 399`; conditional `alpha_c7_pow5_le_392_of_pow4_le_112`,
`_388_of_pow4_le_111`, `alpha_c7_pow5_le_395_of_pow4_le_113`; lower bounds 6: 1109; 8: 12119 → 12143 (`c7_pow8_lower_s21`);
9: 39652 → 39676 → 39684; 10: 134753; 15: 49496279; 16: 150928469; 17: 499837158; 18: 1638223423 → 1643048719;
19: 5352795852 → 5359696580; 20: 18184254657 → 18184849857 (`c7_pow20_lower_w26`). [No Lean theorem for d=7 (3,686), d=11..14.]
Mixed products: `c7_pow2_prod_c5_lower : 23 ≤ α(G7^2 ⊠ C5)`; `alpha_c5_prod_c7_eq_7`; `alpha_c7_pow3_prod_c5_ge_74`;
`alpha_c5_prod_c7_pow4_ge_236`; `alpha_c5_prod_c7_pow3_le_80_of_pow2_le_23` (conditional); `c7_prod_compl_shannonCapacity_eq_seven :
Θ(G7 ⊠ G7ᶜ) = 7`; `alpha_c7_prod_compl_sq_eq_fourteen`; `alpha_c7_prod_c9_ge_thirteen`; `alpha_c7c_pow2_eq_4`; `alpha_c5_c7c_eq_4`.
Torus/circulant: `circ7m_pow_indepNum_eq (m>0) : α(strongPowPi (circ7m m) d) = α(strongPowPi G7 d)`; `circ7m_shannonCapacity_eq`;
`continuous_torus7_exact_equivalence (d)`: a finite set of points of [0,7)^d pairwise at torus-L∞ distance ≥ 2 ("Torus7Packing") has
size ≤ α(G7^d), with equality attained.
Barriers (exact Lean scope — important for what each seal covers)
- **ComplementDuality.** `SubmultGraphFunctional` = a real functional on ALL finite graphs with val G ≥ α(G) and val(G⊠H) ≤ val G·val H.
  `complement_duality_bottleneck : F(G7) < ϑ(C7) → ϑ(C7ᶜ) < F(G7ᶜ)`; `no_functional_le_lovaszC7Compl_beats_c7`;
  `no_functional_le_lovasz_beats_c7` (if F ≤ lovaszTheta on all nonempty finite graphs then ϑ(C7) ≤ F(G7)). Proof uses only
  α(C7⊠C7ᶜ) ≥ 7 and ϑ(C7)ϑ(C7ᶜ)=7. [The W32.3 upper end "≤ √5" is NOT in Lean; only the lower end is.]
- **NonPerronBarrier.** `lovaszCubicPoly_irreducible` (X³+7X²−49X+49 irreducible over ℚ; proof by no rational root, mod-3 argument);
  `exists_lovaszCubic_root_lt_neg_eleven`; `lovaszCubic_eval₂_int_conj` (any p ∈ ℤ[X] vanishing at ϑ^d vanishes at β^d for every real
  root β of the cubic); `lovaszThetaC7_pow_not_perron`; `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`: for M ∈ M_n(ℤ), if
  charpoly(M)(ϑ^d)=0 then ∃ real μ ≠ ϑ^d, charpoly(M)(μ)=0, ϑ^d < |μ|. [Scope: says ϑ^d is never the Perron root of an integer matrix;
  it says nothing about sequences of matrices whose Perron roots converge to ϑ, nor about growth rates that are not eigenvalues.
  `lovaszCubic_eval₂_int_conj` is a reusable Lean lemma for any Galois-transfer argument: integer polynomial relations at ϑ^d
  transfer to all real conjugates, including the positive one ≈1.2741 — though the positive conjugate itself is not isolated in Lean.]
- **ConicSubmultCollapse.** `tensor_closed_copositive_collapse_matrix`: B symmetric, Z_E2 ⊗ B copositive (Z_E2 = [[1,−1],[−1,1]]) ⇒ B PSD.
  `conic_family_collapse_c7_ge_lovasz`: for a `TensorClosedCopositiveFamily`, any M with M_ii ≤ t, M_ij = 0 on non-edges of C7, and
  M − J in the family ⇒ ϑ(C7) ≤ t. `tensor_power_copositive_iff`: M symmetric: (∀k ≥ 1, M^{⊗k} copositive) ⇔ (M PSD ∨ M ≥ 0 entrywise).
  `asymmetric_tensor_power_copositive_collapse`: any real M: (∀k, M^{⊗k} copositive) ⇒ Sym(M) PSD ∨ M ≥ 0.
  `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`: M_ii ≤ t, M_ij = 0 on non-edges, all Kronecker powers of M − J
  copositive ⇒ ϑ(C7) ≤ t. `a3_psd_plus_nn_copositive`, `a3_kronecker_not_copositive` (witness value −1/3).
  [Scope: certificates of the form "t·(fitting matrix) − J has ALL Kronecker powers copositive". Bounded-k copositivity, non-Kronecker
  product rules, and non-matrix certificates are outside.]
- **AsymptoticSpectrumProbe.** `lovaszTheta_lexIndepBlowup : ϑ(G[K̄_s]) = s·ϑ(G)`; `projRank_c7_ge_seven_halves` (any (d,r) projective
  representation of C7 has d/r ≥ 7/2); `projRank_ge_lovaszTheta`; `pow_schrijverTheta_eq_of_nonneg_primal` (if the Lovász primal
  optimum can be taken entrywise ≥ 0 then ϑ' = ϑ = β^{-d} on all strong powers); `c7_pow_schrijverTheta_eq : ϑ'(G7^d) = ϑ^d`;
  `vrana_vt_simplex_collapse` (G vertex-transitive; Φ concave and Aut-invariant on the simplex ⇒ Φ(P) ≤ Φ(uniform)).
- **UniversalSOSAndTensorBarriers.** `submult_bound_c7_pow_ge_shannonCapacity_pow` (any F: ℕ→ℝ with F(k) ≥ α(G7^k), F(a+b) ≤ F(a)F(b)
  has F(d) ≥ Θ^d; hence `submult_bound_c7_pow2_gt_tier1 : F 2 > 21/2`, `…_sq_ge_108`); `tier1a_c7_pow_4q_exact_collapse` (∀q ≥ 1 there
  is an `IsTier1aFeasible` matrix [symmetric, PSD, entrywise ≥ 0, unit diagonal, zero on non-edges, all 2^k-box clique sums ≤ 1] on
  C7^{4q} with objective exactly ϑ^{4q}); `no_low_degree_clique_tensor` (char 0, order m ≥ 3: no clique tensor has Boolean degree
  ≤ m−2 on a graph with a non-edge); `cwTensor_hasSliceRankLe_three`; `c7[_pow2,_pow3]_no_cwTensor_restriction`.
- **HigherOrderPartitionRank** (names from Main header): `cliqueTensor_partitionRank_ge_minrank_algClosure`,
  `cliqueTensor_sliceRank_ge_minrank_algClosure`, `c7[_pow2|_pow3]_cliqueTensor_partitionRank_ge_{four|twelve|thirtyfive}`.
- **MinrankLower**: `haemers_minrank_c7_pow2_ge_twelve`, `haemers_c7_pow2_exceeds_lovasz`, `haemers_minrank_c7_pow3_ge_thirtyfive`
  (every field; via `sac_refutation_sound`). [The sharper ⌈3.5^k⌉ = 13, 43 and "all d" versions are NOT in ShannonC7.]
- **StructuralBounds** (114 thms): `oddCycle_pow2_indepNum` (α(C_{2k+1}^2) = k²+⌊k/2⌋); `c7_upper_fracCliqueCover` (Θ ≤ 7/2);
  `lovaszThetaC7_mul_compl` (=7); `c7_shannonCapacity_mul_compl_le` (Θ(C7)Θ(C7ᶜ) ≤ 7); `gilbert32_schrijver_fails_submult`;
  `haemers27_haemers_beats_lovasz` (Θ(H27) ≤ 7 < 9 = ϑ); `schlafli27_exact`; `haemers27_schlafli27_gate_g3`; `fracHaemers_oddCycle`,
  `fracHaemers_c7` (= 7/2 every field), `lovaszThetaC7_lt_fracHaemers_c7`; torus-box packing equivalences; `shannonCapacity_mono_cohom`.
- **SlicePotentialBarrier**: `slicePotential_barrier`, `c7_slicePotential_barrier[_pow1..3]`.
- **SheafAndSFTBarriers**: `sheaf_block_psd_lovasz_collapse` (PSD M on V×Fin r, zero blocks on non-adjacent pairs, block traces ≤ r,
  t·M − J⊗I_r PSD ⇒ ϑ(G) ≤ t); `octonion_I3_in_O2_exact`; `sft_two_state_perron_le_indepWeight` (+ row-sum and charpoly variants).
- **ConvexCornerAndQuad113Reduction**: `shiftAvg_mem`, `polarCorner_uniform_mul_le` (n μ ν ≤ 1), `vrana_convex_interp_uniform_ge`,
  `vrana_log_interp_uniform_ge`, `below_lovasz_forces_complement_gt` (pure arithmetic: f<ϑ, f·g ≥ 7 ⇒ g > 7/ϑ),
  `deficit3_two_consecutive_33`, `alpha_c7_pow5_le_395_of_pow4_le_113`.
- **LinearPrimeCayley**: `subspace_vanishing_degree_bound` (W ≤ F_p^n, P(0)≠0, P vanishes on W\{0} ⇒ (p−1)·dim W ≤ deg P);
  `primeCayley_linearIndepNum_le` (≤ p^{⌊|nonedges|·n/(p−1)⌋}); `primeCycleCompl_linearIndepNum_eq` (= p^{⌊2n/(p−1)⌋}, p ≥ 3);
  `c7_compl_linearIndepNum_eq (n) : = 7^{n/3}`; `c7_compl_linearShannonCapacity_eq`; `c5_linearShannonCapacity_eq_sqrt_five`;
  `primeCayley_linearShannonCapacity_mul_compl_le` (Θ_lin(G)Θ_lin(Gᶜ) ≤ p); `cor_g15b_*`.
  [Note: this gives Θ_lin(C7) · Θ_lin(C7ᶜ) ≤ 7 and Θ_lin(C7ᶜ) = 7^{1/3}; it does NOT give Θ_lin(C7); the general bound for C7 itself
  (non-edge set of size 4) is 7^{4/6} = 7^{2/3} ≈ 3.659, weaker than ϑ.]
- **Stage21Records**: **`vt_compl_quad_lift`: H vertex-transitive ⇒ |U₁|·|U₂| ≤ |V(H)|·α(G₁⊠G₂) for independent U₁ ⊂ H⊠G₁,
  U₂ ⊂ Hᶜ⊠G₂; `vt_self_compl_quad_lift`: H vertex-transitive and self-complementary ⇒ α(H⊠G)² ≤ |V(H)|·α(G⊠G)**
  (the Lean form of "vertex-transitive catalysts cannot help"; used for Paley p=5,13,17,29 lifts); `dual_clique_cover_pincer`,
  `paley_pincer_below_1109`; `indepNum_coNormalProd_eq`, `alpha_c7_coNormal_sq_eq_9`; `svc_clique_lower_bound`;
  `thmC_A3_sandwich_C7 : 7/Θ(G7) < 2148005/10^6` (just the lower bound restated); `thmC_C_nonext32` (a maximal 32-set of C7^3);
  `thmC_B1_single_type`, `thmC_B2_local_split` (slice-rank lemmas); `no_z10_indep_mod10_c7_pow5` (rot5- and neg5-invariant independent
  sets of C7^5 have size ≡ 0..3 mod 10), `no_z10_indep_367_368_369`, `no_z5_indep_mod5_c7_pow5`; `d3_1_product_extremal_obstruction`;
  `lpDualMap_mul`, `d2_1a_sip_tensor`.
- **Stage21C2Records**: `no_q8_z8_indep_mod8_c7_pow5` (Q_8- or Z_8-invariant independent sets of C7^5 have size mod 8 ≤ 3 and ≠ 367);
  `tournamentZero_card_le_rank_sq` (M_ii ≠ 0, M_ij M_ji = 0 ⇒ n ≤ rank²), `tournamentZero_universal_lower_bound`,
  `tournamentZero_char2_full_kill`; `renyi_holder_pointwise`, `renyi_zero_clique_cover_bound` (|V|/k ≤ t);
  `conj_b23_refuted_cay41` (for Cay(Z_41,·)ᶜ: every fitting matrix has rank ≥ 4 over every field, yet an explicit independence-zero
  3-tensor of slice rank 3 exists when 2 ≠ 0 …); **`p7_multilinear_biclique_separation (n ≥ 5)`: for nonempty A, B ⊂ V(C_n^d) with
  every a∈A adjacent to every b∈B there is a multilinear function of the circle embedding that is ≥ 1 on A and ≤ −1 on B.**
  [Reader: this is the only Lean content behind the docs' claim "all equivariant-topology / Fadell–Husseini bounds are capped at
  rate ≤ 2" (N17 §3.6, N18 Family D). The Lean theorem is a biclique-separation statement; the step from it to "all equivariant
  cohomological index bounds ≤ 2" is an argument in the research notes, not a Lean theorem. Flag §6.]
- **Stage20Records**: `c7_compl_lower_s20`; `alpha_c7c_pow2_eq_4`; complement ladder (≥17, 73, 152, 320, 1280 at d=4,6,7,8,10);
  `s2a_quadratic_port_gain` (algebraic identity).
- Lower-bound engine: TrieVerifier (`Trie7 d`, `isIndep`, `disjoint` soundness), ValidTuple (`ValidTuple.star`, profile law),
  HeteroLayered (`SepFamily`), LayeredSubstLower (`Letter.sep`, `Subst`, `Code`, `Realisation.multiSubst`, tables S2a, S3b, K4a),
  FrontierLower (`PartGadget`, prodStd/prodXupg1/2, `gamma6Pow4_card_le_cycleGraph7_indepNum`), TandonDataLower (baseR5 trie and
  port weights [359,322,19,26,0,8,8]), Wave18Data (`Vec16` tables), Wave26Lower (`Vec4`).
**Not Lean-certified in ShannonC7 despite being called "Lean" or "Tier I" somewhere in the docs:** everything in
research/stage*/lean_proto (9 zero-sorry prototype files incl. Stage23C2's all-d SA_3 collapse, 1-vertex Schrijver collapse, all-field
fractional-Haemers closed form for complements, G_35 waveguide bounds, chiral 3,426; and 11 scaffold files with 24 sorries);
α(C7^4) ≤ 112; α(C7^7) ≥ 3,686; d=11..14 records; the C23 lower bound 3.2588407547; W32.3 upper end; every Step-19 theorem.

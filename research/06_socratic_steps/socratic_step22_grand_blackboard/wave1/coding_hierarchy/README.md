# Wave 1 seat `coding-hierarchy` — moving-subspace / representation-graph and honeycomb for C₇²  (task-16)

**Seat:** coding-hierarchy · **Date:** 2026-12-16 · **Repo:** wick `/home/callard/shannon` @ 110162c (no commits, CPU only)
**Dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/`
**Read first:** WAVE1_BRIEF, DISPATCH_PLAN §3.2 (II-2), EXTERNAL_FRONTIER_AUDIT (I-list), PROBLEM_ANATOMY_PHYSICS,
cycle16 OPENAI_2026_INSTRUMENTS_REVIEW Instrument 4 + cycle16_scoreboard, STEP21_SYNTHESIS §1–3, STATE_SYNTHESIS §3.
Sources pulled into `src/`: OpenAI ten-proofs (PDF+txt), `MetricCodes.lean`, honeycomb 2608.20287 (html/txt).

## 0. Verdict (one screen)

1. **The exact representation-graph (moving-stabilizer-subspace) bound for C₇² does NOT beat the LP value 11.006916.**
   At the natural sum-kernel point — G = D₇≀S₂, H = Stab_G(0) = C₂≀S₂, W = V₁⊕V₁, f(d)=cos(2πd/7),
   t(x,y)=½(f(d₁)+f(d₂)), s = s_min = 0.3887395330 — every 1-dim stabilizer irrep E gives
   **λmax(J)=1, D_eff(Perron)=49, Perron bound 49, optimized-profile bound 21.975837** (2.00× LP).
2. **Even at n=1 the moving-subspace family does not reach θ(C₇)=3.317667.** A full scan of radial
   W = ⊕ c_k V_k (G=D₇, H=C₂) gives best profile bound **3.384043** (E=sign, c=(0.9583,0.0417,0,0),
   s=0.949062, λ=1, D_eff=7); best E=triv **5.483267**. So the whole-cube analog is a weak spectral bound here.
3. **The untried structure is real but was not bounded.** The correct point stabilizer is **H=C₂≀S₂**, not S₂.
   For H=C₂≀S₂ the pair (D₇≀S₂,H) is Gelfand (all 1-dim E have 0/1 branching) but **non-strong**:
   E = std (2-dim) has dim Hom_H(E,V_ω)=2 for ω=(V1,V2),(V1,V3),(V2,V3) (16 nonzero irreps, max mult 2).
   This is the exact locus where the honeycomb frame-profile (matrix-valued) theorem is needed; its bound was not computed.
4. **C5 G1 (soundness): PASS** — best n=1 W-family bound for C₅ is 2.396946 ≥ √5 (not tight: +7.2%).
   W32.3 / G27 / G0: not run / not applicable (see §5). No running jobs.

## 1. What the actual OpenAI theorem says (and exactly what was instantiated)

* **OpenAI Prop 4.1** (ten-proofs §4.1): X a set, unit vectors ℓ_x ∈ W, t(x,y)=⟨ℓ_x,ℓ_y⟩; rank-d
  orthogonal projections P_x on V with an isometry B:V→W⊗V and B*(ℓ_x⊗u)=√Λ u (u∈im P_x).
  Then for C with t(x,y)≤s (x≠y): **|C| ≤ (1−s)/(Λ−s)·D/d**.
* **OpenAI Thm 4.2**: G transitive, H=Stab(o), E irreducible H-rep (d_E), ambient irreps V_λ with
  **dim Hom_H(E,V_λ)=1**; transition coefficients c_{λν} from coordinate multiplication
  (C*_{λν}(ℓ_x⊗φ_{λ,x}u)=c_{λν}φ_{ν,x}u), p_{λν}=c², p balanced by D_λ; J_{λν}=√(p_{λν}p_{νλ}), Λ=λmax(J);
  bound (1−s)/(d_E(Λ−s))·Σ_λ D_λ. (If multiplicity >1, transitions are operators on multiplicity fibers.)
* **Honeycomb Thm 2.1** (profile-optimized finite form): positive profile w,
  λ_Ω(w)=min_ν Σ_ω p_{ων}w_ω/w_ν, D_eff(w)=(Σw)²/Σ(w_ω²/D_ω),
  bound (1−s)/(d_E(λ−s))·D_eff(w), inf over w.
* **Honeycomb Def 6.3 + Thm 6.4** (frame-profile, arbitrary multiplicity): multiplicity spaces
  M_ω=Hom_H(E,V_ω); parallel isometric intertwiners C_e:V_ν→W⊗V_ω (e:ω→ν), T_e:M_ω→M_ν;
  certificate (F, A_ω:F→M_ω, b_e, λ): Σ A_ω*A_ω=I_F, Σ_{e:t(e)=ν}|b_e|²≤1,
  Σ_{e:t(e)=ν}\bar b_e T_e A_{s(e)}=√λ A_ν; bound (1−s)m/(d_E(λ−s)Δ(A)), Δ=Σ q_ω²/D_ω, q_ω=‖A_ω‖².

**Instantiation used for C₇ⁿ.** X=Z₇ⁿ, G=D₇≀S_n, H=Stab_G(0)=C₂≀S_n; W=W₁^{⊕n},
ℓ_x=(v_{x₁},…,v_{xₙ})/√n ⇒ t(x,y)=½(f(d₁)+f(d₂)) with f(d)=⟨v₀,ρ(d)v₀⟩.
This is the C₇ analogue of the binary whole-cube inner-product coordinate (not a Hamming-distance
coordinate: C₇ adjacency is "all coordinate differences ∈{0,±1}, not all 0"). A threshold s is valid iff
max over non-adjacent differences of t ≤ s < min over adjacent differences; the bound is increasing in s
(λ≤1 by substochasticity), so s=s_min is optimal.
**Structural caveat:** the resulting certificate is a **scalar two-point PSD kernel**
F(x,y)=(t−s)·tr(P_xP_y) (P_x moves with x, but the kernel is scalar); it is NOT a 3-point SDP.
Its only lever is the dimension ratio D_eff/d_E and the spectral gap λ−s.

## 2. Hypothesis cards (template from WAVE1_BRIEF)

### H22-coding-hierarchy-1 — C₇² exact representation-graph bound (D₇≀S₂, W=V₁⊕V₁)   State: refuted (for this ansatz)
**Claim (exact, one sentence):** For C₇² with G=D₇≀S₂, H=C₂≀S₂, W=V₁⊕V₁, f(d)=cos(2πd/7), s=0.3887395330, the
profile-optimized representation-graph bound equals **21.975837** for every 1-dim H-irrep E (Perron 49),
so it cannot beat the LP value 11.006916.
**Type:** exact computation (finite-n upper bound).
**Assumption broken:** "the OpenAI Ch.2 moving-subspace/representation-graph bound (moving irreducible
stabilizer space E_x, d_E>1) is a new θ-beating n-uniform point for C₇" — at this ansatz it is weaker than LP.
**Nearest prior:** cycle16 OPENAI_2026_INSTRUMENTS_REVIEW Instrument 4 (L29–34); cycle16_sift.md
Thm S16.1–S16.2 (2-pt matrix-valued SDP collapses to θⁿ; Choi D/d_E≥θ); ten-proofs §4 Prop 4.1/Thm 4.2,
§2.1–2.2 (whole-cube); honeycomb 2608.20287 Thm 2.1, Thm 6.4.
**Why not sealed:** cycle16 closed 2-pt/3-pt LS₁ SDPs and orthogonal moving-subspace ratios; it never computed
the representation-graph transfer with nontrivial E, the actual stabilizer branching (H=C₂≀S₂), or the
profile/frame optimized theorem. We computed the first exact transfer bound.
**Path to Θ(C₇) (3 lines):** (1) a representation-graph bound <11.0069 at n=2 with a structural profile family
would give a rate candidate; (2) it would need a truncation with λ<1 and D_eff/d_E dropping below θⁿ(λ−s)/(1−s);
(3) here λ=1, D_eff=49 (Perron = full space) and the best profile (single vertex, self-loop p=½, D=4) gives 21.98.
**First test:** exact computation on C₇² over all 4 one-dim E (10 Ω-irreps each), all transitions from all
orthonormal isometric intertwiners; success iff bound < 11.006916; kill criterion: bound ≥ 11.0069.
**Calibration:** W32.3 N/A (no spectral point); G1: C₅ n=1 W-family best 2.396946 ≥√5 (sound, not tight);
G27 and G0 not run (not applicable / out of time); θ(C₇)=3.317667, θ(C₇)²=11.006916; n=1 C₇ best 3.384043 > θ.
**Result / evidence:** λmax(J)=1.000000; D_eff=49.0000; Perron 49; best profile 21.975837
(weights → (V3,V3)+ with self-loop P=0.5, D=4: 0.611260/0.111260·4 = 21.97584);
balance max|D_ωp_{ων}−D_νp_{νω}| = 9.3e-15; t realized to 4.4e-16. Files: `04_n2_graph.py`, `n2_graph_results.json`.

### H22-coding-hierarchy-2 — Honeycomb / matrix-valued transfer at the true stabilizer H=C₂≀S₂   State: raised (structure only)
**Claim (exact, one sentence):** for the C₇² representation graph the true stabilizer H=C₂≀S₂ is non-strong —
E=std (dim 2) has dim Hom_H(E,V_ω)=2 for ω=(V1,V2),(V1,V3),(V2,V3) — so the honeycomb frame-profile theorem
(Thm 6.4) is required and its bound is the untested matrix-valued test.
**Type:** structural lemma + untested n-uniform bound.
**Assumption broken:** the multiplicity-one / strong-Gelfand assumption of scalar moving-projection arguments —
the relevant pair is (D₇≀S₂, C₂≀S₂) and its non-strongness sits in E=std (max mult 2).
**Nearest prior:** cycle16_sift Thm S16.1 (claimed mults 3,4 for the pair "(D₇≀S₂,S₂)"); honeycomb Thm 6.4;
honeycomb §1.1 q-ary extension via C_q≀S_n.
**Why not sealed:** cycle16 used scalar 2-pt/3-pt SDPs and named H=S₂; the multiplicity-2 frame-profile
certificate at the true point stabilizer was not built or evaluated.
**Path to Θ(C₇) (3 lines):** (1) build the E=std frame certificate at n=2 (F, A_ω, b_e, λ); (2) if <11.0069,
lift to an n-uniform two-row D₇-wreath transfer; (3) else close the matrix-valued route at n=2.
**First test:** evaluate the frame-profile bound for E=std at n=2; kill if ≥ 11.006916. NOT DONE.
**Calibration:** not run for this card.
**Result / evidence:** exact branching dims for H=C₂≀S₂ (from `02_n2_repdata.py`, `n2_repdata.json`):
E=triv/sgn/psgn/bsgn: 10 irreps, all mult 1; E=std: 16 irreps, mult 2 on (V1,V2),(V1,V3),(V2,V3), rest 1.
**Novelty correction to cycle16:** the point stabilizer is C₂≀S₂ (C₂=reflection fixing 0 ∈ Z₇), not S₂;
with the true H the pair is Gelfand (n=2) but not strong. The cycle16 "non-strong Gelfand (D₇≀S_n,S_n)"
is about a non-stabilizer subgroup and is not the moving-subspace hypothesis.

## 3. First-test numbers (C₇², W=V₁⊕V₁, s=0.3887395330)

s_min = t(2,0)=t(0,2)=0.3887395330; s_max = t(1,1)=0.6234898019; t(1,0)=0.8117449009.
For E ∈ {triv,sgn,psgn,bsgn}: |Ω|=10, dims {4,4,4,8,8,8,1,4,4,4}. The four transition matrices P are
isomorphic (same numbers, relabelled), hence identical results:

| E (dim) | \|Ω\| | λmax(J) | D_eff Perron | Perron bound | optimised profile bound |
|---|---:|---:|---:|---:|---:|
| triv (1) | 10 | 1.000000 | 49.0000 | 49 | **21.975837** |
| sgn  (1) | 10 | 1.000000 | 49.0000 | 49 | **21.975837** |
| psgn (1) | 10 | 1.000000 | 49.0000 | 49 | **21.975837** |
| bsgn (1) | 10 | 1.000000 | 49.0000 | 49 | **21.975837** |
| LP (θ²)   | —  | —        | —       | —  | **11.006916** |

Sample P rows (E=triv, rows = (triv,V1),(triv,V2),(triv,V3),(V1,V2),(V1,V3),(V2,V3),(triv,triv)+,(V1,V1)+,(V2,V2)+,(V3,V3)+):
- (triv,V1): [0,.25,0,0,0,0,.25,.5,0,0];  (V1,V2): [0,.25,0,0,.25,0,0,.25,.25,0];
- (V3,V3)+: [0,0,0,0,0,.5,0,0,0,.5] (self-loop .5 ⇒ single-vertex profile bound (1−s)/(.5−s)·4 = 21.97584).
Perron profile: λ=1, w=√D (all 10), D_eff=49. Balance holds to 9.3e-15. Full P matrix in `n2_graph_results.json`.

**n=1 C₇ W-scan** (972 valid c on the 4-simplex × profile optimisation, `05_n1_Wscan.py`):
E=triv best c=(0.8333,0.0833,0.0417,0.0417), s=0.803228, λ=1, D_eff=7, Perron 7, **5.483267**;
E=sign best c=(0.9583,0.0417,0,0), s=0.949062, λ=1, D_eff=7, Perron 7, **3.384043**.
θ(C₇)=3.317667 ⇒ best is 2.0% above θ; family does not reach the LP even at n=1.

**C₅ G1 gate** (`06_c5_n1_gate.py`, same W-family, N=12 grid): E=triv 2.888544; E=sign **2.396946** ≥ √5=2.236068 ✓
(sound upper bound; excess 7.2%). No G1 over-kill / no violation.

## 4. Novelty vs prior

- First exact 20-irrep character/branching decomposition of D₇≀S₂ on Z₇² with the **correct point stabilizer**
  H=C₂≀S₂ (20 conjugacy classes, Σd²=392; all irreps verified orthogonal & norm 1; H 5 irreps).
  Confirms non-strong Gelfand (E=std mult 2) and corrects the cycle16 "(D₇≀S_n,S_n)" naming.
- First exact representation-graph bound (OpenAI Prop 4.1/Thm 4.2 + honeycomb Thm 2.1) on C₇²: 21.975837.
- First n=1 scan of the radial W-family for C₇: best 3.384043 (vs θ 3.317667); C₅ best 2.396946.
- Negative result: the moving-subspace / representation-graph family is not a θ-beating n-uniform mechanism
  in the tested ansatz; consistent with (and numerically weaker than) the θ ceiling.
  A useful diagnostic: the C₇ whole-cube analog (W=V₁) gives 5 at n=1 (trivial) — unlike the binary
  whole-cube construction, which improves MRRW1 because B_n/S_n is the Hamming scheme (Krawtchouk tridiagonal
  path). C₇ⁿ has no analogous 2-point distance-coordinate with a spectral gap and small D_eff/d_E here.

## 5. Calibration ledger (required fields)

| gate | status | value / note |
|---|---|---|
| W32.3 window | N/A | no spectral point produced; n=1 best 3.384 > ϑ, so out of window anyway |
| G1 (C₅) | PASS (sound, not tight) | n=1 W-family best 2.396946 ≥ √5=2.236068 |
| G27 positive control | NOT RUN | family tied to cyclic/dihedral graph structure; no G27 instantiation derived |
| G0 / A38-3 null | NOT RUN | no null model computed; no asymptotic claim made |
| α consistency | PASS | α(C₇²)=10 ≤ 11.006916 ≤ 21.975837; α(C₇)=3 ≤ 3.384043 |
| internal exact checks | PASS | all 20 G irreps unitary/orthogonal; t realized to 4.4e-16; balance ≤9.3e-15; λ≤1 |

## 6. What failed, caveats, next steps

- The natural W=V₁⊕V₁ gives λ=1 (untruncated → trivial Perron 49); profile only reaches 21.98.
  At n=1, W=V₁ alone gives 5 (trivial) — the "classical whole-cube" level is trivial for C₇, unlike binary.
- Biggest missing computation: **E=std frame-profile bound** (multiplicity 2; needs Thm 6.4). Could be
  <11.0069 and is the genuinely untried "matrix-valued transfer" test; not evaluated in this sitting.
- Only ONE W was tested at n=2 (W=V₁⊕V₁, sum kernel). The n=1 scan shows strong W-dependence; a broader
  n=2 W-search (e.g. W₁=triv⊕V₁, product kernel) is not done and could conceivably lower 21.98.
- Honeycomb "two-row" full family (all compatible two-row irreps, 3D compatibility region, Følner limit)
  was NOT instantiated. Note the honeycomb's q-ary extension is C_q≀S_n Hamming codes; C₇'s adjacency
  graph is not a Hamming scheme, so the two-row compatibility construction is not automatically available.
- Numbers are float64 (checks at 1e-14); hypotheses checked numerically, not Lean-certified.
- **No n-uniform claim:** a finite n=2 bound <11.0069 would still need an n-uniform profile family.

Next tests for Round 2 (cheapest first): (1) E=std frame-profile certificate at n=2 (small: m_ω∈{1,2},
16 irreps — can use Thm 6.4 with F=ℂ^m); (2) W-search at n=1 for <θ (is there any W reaching θ? our scan
found none); (3) whether the "honeycomb two-row" D₇-wreath transfer exists at all for the cyclic adjacency.

## 7. Files & job status

- `04_n2_graph.py` + `n2_graph_results.json` — core n=2 representation-graph computation (P, λ, bounds).
- `02_n2_repdata.py` + `n2_repdata.json` — D₇≀S₂ irreps (20), H=C₂≀S₂ irreps (5), branching table.
- `05_n1_Wscan.py` + `n1_wscan_summary.json` — n=1 W-family scan.
- `06_c5_n1_gate.py` + `c5_n1_gate_results.json` — C₅ G1 gate.
- `repgraph_lib.py` — D_m irreps, subgroup, Hom, isometry helpers.
- `01_n1_calibration.py` — early n=1 plumbing (m=5 output only; crashed in its optimizer; superseded by 05).
- `03_classchar.py`, `n2_char_table.npy`, `n2_class_sizes.npy` — abandoned class-algebra character-table
  attempt (numerically unreliable clustering; unused).
- `src/` — downloaded sources (ten-proofs PDF/txt, reasoning walkthroughs, MetricCodes.lean,
  honeycomb html/txt; 10 MB).
- **Running jobs: none.** (One earlier 04 run was killed after exhausting memory via a full-SVD nullspace;
  fixed to generator Hom equations + economy SVD. No background job left.)
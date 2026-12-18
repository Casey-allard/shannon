# Step 23 GRAND CONVOCATION — seat `proof_architect` (task-30)

**Seat:** proof_architect · 2026-12-16 · anchor `origin/main 58723bb` · wick CPU only, no commits.
**Read:** STEP23_BRIEF; ROUND7_TRAcial.md; ROUND5/6_SYNTHESIS.md; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; `round6/cross_theory/README.md`; `wave1/spectral_architect/ROUND{3_DEEP,4_FOLLOWUP,5_NOTE}.md`; `round6/{archive_synth,external_lit_synth,wildcard2}/README.md`; `wave1/char7_probe/ROUND{4.md,5_NOTE.md}`; `wave1/coding_hierarchy/ROUND{4_FOLLOWUP,5_NOTE}.md`; `r10_integral_lasserre.md`; `CYCLE21_UR1PP_REPORT.md`; `conjecturer/README.md`.
**Own files (this dir):** `block_trace_fit.py` + `block_trace_fit_results.json`, `lc_random.py`, `lc_random3.py`, `lc_commuting.py`, `lc_pointwise.py`, `dbg_trace.py`.
**Corridor unchanged:** 3.258840066218353 [Lean] ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954. Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. One screen (what changes in the proof bookkeeping)

1. **[Proved] (E′) is a theorem, not a gap.** With the certified U21-2a (r=1) plus the tensor lower bound,
   `(ϑ·α_{d−1})^{1/d} ≤ Ψ_{d,d−1}^{1/d} ≤ ((7/2)·α_{d−1})^{1/d}` and both sides → Θ; so `lim_d (1/d)logΨ_{d,d−1}=logΘ`.
   Hence the mixed-LM sufficient pair reduces to **(L_int) alone**.
2. **[Missing implication] Affineness is an identity, not a bound.** (L_int)+(E′) ⇒ f(θ)=chord_Θ(θ), i.e. only
   `Θ=Θ_mix(1/2)²/ϑ`. It gives no inequality on Θ. The decision tree's U2 is **not a corridor move** unless one adds
   the unstated obligation (UB): ∃θ₀<1: `lim_d h_d(θ₀)<logϑ` (an all-d *upper* bound; none exists).
3. **[Refuted logic] 'Any Θ_lo>3.278704 kills affineness' is false as stated** (ROUND4_SYNTHESIS:8, ROUND5_SYNTHESIS:9,
   cross_theory A27/A23, ROUND5_NOTE:31,96, conjecturer W/§2). It kills only *affineness + exact geometric Aitken*.
   Under affineness the 25-cell data imply only Θ≥3.257866; Θ_lo=3.30 would just give Θ_mix(1/2)=√(ϑΘ)=3.308<ϑ.
4. **[Proved negative] The natural Li-O ansatz 'block trace-norm fitting' is identically 7=|V|** (SDP, r=1..5).
   After Prop 9 (5.48–5.80) the next cheap O(C7) ansatz is also empty; O<ϑ needs non-orthogonal Q_g.
5. **[Numerical] (L_int) is C₇-specific and is back on the cliff at d=7.** At d=6 only the endpoint k=5→6 fails
   (outside (L_int)); at d=7 (L_int) itself needs Ψ₇₆≥4026.3 while the best tensor lower bound is 3786.6 (ratio .9405).
6. **Obligation table** (§1): the exact quantifier form, missing lemma and decisive first test for each live lead.

| id | obligation (exact) | logical type | state at 58723bb |
|---|---|---|---|
| O1 | (L_int): `λ_{d,k}²≥λ_{d,k−1}λ_{d,k+1}` ∀d≥2, ∀1≤k≤d−2 | ∀d∀k (min-level) | d≤6 ok (data); d=7 k=5: needs Ψ₇₆≥4026 vs 3786.6 |
| O1-UB | ∃θ₀∈(0,1): `lim_d (1/d)logΨ_{d,⌊θ₀d⌋}<logϑ` | all-d upper bound | **not named anywhere; no mechanism** |
| O2 | ILas₂(C₇³)=33 vs 34 | finite integer feasibility | open; diagnostic only (no corridor implication) |
| O3 | char-7 M2: H_f^{F7}(C₇²)≤35966/2937 | finite ∃ over F₇ | open; [11.125,12.2458]; cannot alone create a rise |
| O4 | O(C₇)<ϑ via Li (12)/(13) | finite witness (⇑ inf over d) | cheap ansätze die; non-orthogonal Q untested |
| O5 | θ-ceiling (∗₄): ∀q≥0 max_{a∈LP₄} qᵀA_aq ≥ ϑ⁴qᵀD⁻¹q | fixed-d ∀q, no-go | d=2,3 certified; d=4 open (G4 build) |
| O6 | all-d limit template + ledger audit | Fekete/spectral point | §1 O6, §2 |

## 1. The six obligations, stated so a proof can be attempted

### O1 — mixed-LM (H22-015): one missing lemma, one missing bound

Notation (ROUND5_NOTE; CYCLE21_UR1PP_REPORT §2): L=I+u₁A(C₇), u₁=1/(2cos π/7), Q=I+A(C₇),
`M_{d,k}=L^{⊗(d−k)}⊗Q^{⊗k}`, `λ_{d,k}=min_{p∈Δ}pᵀM_{d,k}p`, Ψ_{d,k}=1/λ_{d,k},
`f(θ)=lim_{k/d→θ}(1/d)logΨ_{d,k}` (exists: joint supermultiplicativity, Fekete). Known: f(0)=logϑ;
f(θ)≥(1−θ)logϑ+θlogΘ (tensor: Ψ_{d,k}≥ϑ^{d−k}α_k, lim α_k^{1/k}=Θ); f≤logϑ; Θ≤Θ_mix(θ)≤ϑ for all θ.

**O1a (L_int) [the only missing lemma].** ∀d≥2 ∀k∈{1,…,d−2}: `2logΨ_{d,k} ≥ logΨ_{d,k−1}+logΨ_{d,k+1}`, i.e. λ_{d,k}²≥λ_{d,k−1}λ_{d,k+1}.
**O1b (E′) [Proved here].** Tensor gives Ψ_{d,d−1}≥Ψ_{1,0}Ψ_{d−1,d−1}=ϑα_{d−1}; U21-2a (r=1, G=C₇^{⊠(d−1)}) gives Ψ_{d,d−1}≤(7/2)α_{d−1}.
Hence (ϑα_{d−1})^{1/d}≤Ψ_{d,d−1}^{1/d}≤((7/2)α_{d−1})^{1/d}→Θ; e.g. d=4,5,6 roots 3.23472∈[3.23472,3.27828], 3.26001∈[3.24229,3.27717],
3.26776∈[3.26776,3.29703]. So lim (1/d)logΨ_{d,d−1}=logΘ, and `(E′ false)` is not an exit. ∎
**O1c [consequence].** (L_int) ⇒ with k_d=⌊θ(d−1)⌋: (1/d)logΨ_{d,k_d}≤(1−θ)logϑ+θ(1/d)logΨ_{d,d−1}+O(1/d) → f(θ)≤chord_Θ(θ);
the tensor lower bound f≥chord_Θ closes the sandwich: `f(θ)=(1−θ)logϑ+θlogΘ` ∀θ<1; hence Θ_mix(θ)=ϑ^{1−θ}Θ^θ and Θ=Θ_mix(1/2)²/ϑ.
Only k≤d−1 is used: no k=d input. (The d=6 end-point failure is outside (L_int)'s scope — but see O1e.)

**O1d (UB) [the obligation the decision tree does not name].** Affineness is an equality, not an inequality: it cannot
give Θ<ϑ. One must also prove ∃θ₀∈(0,1), c<ϑ: lim_d h_d(θ₀)≤log c (equivalently Θ_mix(θ₀)≤c<ϑ). Finite-d Ψ are
*lower* bounds on f (h_d≤f); the only all-d upper bound is U21-2a's Θ_mix(θ)≤min(ϑ,(7/2)^{1−θ}Θ^θ) — vacuous for θ≲0.82.
**U2 as currently written is not a route.** Priority: state (UB) or drop U2 from the corridor tree.

**O1e (data; the next number).** d=6 slopes (logΨ): −.05143,−.02344,−.00767,−.00513,−.00329,−.09341 → k=0..5 convex; only
k=5→6 fails (needs Ψ₆₆≥1213.59; best lower 1109). But (L_int) at d=7 re-imposes exactly that cliff at k=5:
Ψ₇₆≥Ψ₇₅²/Ψ₇₄; recorded lower bounds Ψ₇₅≥ϑ²Ψ₅₅=4039.54, Ψ₇₄≥ϑΨ₆₄=4052.83 give requirement Ψ₇₆≥4026.3 while the best
tensor lower bound is Ψ₂₁Ψ₅₅=3786.6 (ratio .9405; also ≤(7/2)³α₄ by U21-2a, so a larger Ψ₇₄ would lower the requirement).
**Decisive first test: compute a better Ψ₇₆ (multistart / blur / tensor at (7,6)).** A value ≥4026 keeps (L_int) alive at d=7;
stuck near 3787 puts (L_int) on the same cliff. Also cheap: test (L_int) on the exact β-staircase family of U21-1.

**O1f (proof methods / dead ends).** [Numerical] Pointwise-in-p log-concavity is FALSE: 157/200 random p violate
(pᵀM₁p)²≥(pᵀM₀p)(pᵀM₂p) at d=2 (`lc_pointwise.py`) ⇒ the proof must use minimisers. [Numerical] (L_int) is not a general
tensor-product law: d=3 random symmetric nonnegative pairs violate in 9/15 (n=2) and 7/15 (n=3) noncommuting, 3–4/8
circulant/commuting trials, while d=2 passed 60/60 (`lc_random*.py`) ⇒ use the specific (L,Q) spectra (L⪰0 with kernel e₃; Q indefinite; row sums
1+2u₁, 3). Candidate lines: a coordinate-surgery/interpolation lemma for the minima; Brascamp–Lieb/Hölder for quadratic
forms on Δ; a transfer/DP on U21-1's shear-compressed staircase; operator-geometric-mean (blocked by indefinite M_{d,k}).

### O2 — ILas₂(C₇³)∈{33,34} (finite integer feasibility; diagnostic only)

**Statement.** y = translation-invariant level-2 Lasserre point on C₇³ (moment matrix Γ(y)⪰0 + the r10 constraints); admissible
iff 343·y_S∈ℤ≥0 ∀|S|≤4; ILas₂(C₇³)=max 343·y_∅ ∈ ℤ. 33=α₃≤ILas₂≤⌊34.029⌋=34. **Quantifiers:** '=34' is ∃ integral
feasible y with objective 34; '=33' is: no such y (UNSAT; an integer separating inequality/Farkas cut). Finite, no limit.
**Closing item:** exact integer feasibility / MILP on the 406 k=3 orbit moments, or rounding+repair from the near-optimum
(34.0375; 371/406 triple moments in (0,1/343)). **First test:** round small moments to 0 and the rest to multiples of 1/343 with
343y_∅=34, check Γ⪰0 (LP), then MILP objective 34. **Corridor logic [Proved]:** either value gives L∞(ILas₂)≥33^{1/3}=3.2075<Θ_lo
(supermultiplicativity), so n=3 cannot raise Θ_lo. The IL door needs (UB-IL) limsup_n ILas₂(C₇^n)^{1/n}<ϑ — all-n, no mechanism.
'Main new door' is a programme, not a gate; ILas₂(C₇³)=33 is evidence about a relaxation, not a bound on Θ.

### O3 — char-7 M2 (finite F₇ construction; n=3 only)

**M2.** ∃ s<d and A_x∈F₇^{s×d}, B_x∈F₇^{d×s} (x∈C₇²) with A_xB_x=I_s and A_xB_y=0 whenever y−x∉{0,±1}², with
d/s≤35966/2937=12.245829 (equiv. H_f^{F7}(C₇²)≤35966/2937 or O_idem^{F7}(C₇²)≤10276/979). **Quantifiers:** finite ∃ over F₇
(plus 7-integrality of the derivation: denominators 2, 979, 2937 are units mod 7). The target is 0.034% *below* the tensor
bound (7/2)²=12.25 (two optimal H_f(C₇)=7/2 reps give s=4,d=49; M2 means e.g. s=4,d=48 or s=8,d=97).
**What it closes.** With M2: O_idem^{F7}(C₇³)≤3·(35966/2937)=36.7375 ⇒ H_f^{F7}(C̄₇³)≥343/36.7375=9.33651 — BELOW the
rise threshold ϑ̄³=9.39281. So M2 cannot create a char-7 rise; it only transfers Step 1's char-0 bound to F₇ ('D1 at n=3
negative'). It is NOT an all-n statement: μ^{F7}(C̄₇)=lim_n H_f^{F7}(C̄₇^{⊠n})^{1/n} still needs all n. Bracket [11.125,12.2458]
(89/8; Lean minrank(C₇²)≥12). **First test:** F₇ fractional-Haemers rep at s=4,d=48 deforming the tensor rep; or Li Prop 8:
Hermitian S in the D₇≀S₂ commutant with rank S / max_g rank(Q_gSQ_g)≤12.2458.

### O4 — Li O(C₇) indefinite-S SDP (the only single-certificate complete-proof shot)

**Definition (Li 2612.15316 (12)/(13)).** O(G)=inf over all finite d, Hermitian S∈M_d, projections Q_g∈M_d
(Q_g²=Q_g=Q_g†, Q_gS Q_g'=0 for g≁g', ‖Q_gSQ_g‖₁≥1 ∀g) of ‖S‖₁. **Quantifier:** inf over unbounded d ⇒ a single finite
feasible (S,{Q_g}) with ‖S‖₁<ϑ is a complete proof (Θ≤Θ*≤O, Thm 7); conversely a fixed-d numerical optimum is not a lower
bound on O(C₇). Negative closure = ∀d,S,Q: ‖S‖₁≥ϑ·max_g‖Q_gSQ_g‖₁ (a dual inequality).
**New negative [Numerical+Proved], `block_trace_fit.py`:** the 'block trace-norm fitting' ansatz — S = Hermitian block
fitting matrix (block size r), Q_g = orthogonal block projectors — after symmetry reduction (block-circulant, F₀ diagonalised)
has SDP optimum exactly **7.0** for r=1..5 (all sign patterns for r≤4). Proof: support d=0,±1 only ⇒
Σ_ω‖F̂(ω)‖₁≥‖Σ_ωF̂(ω)‖₁=7‖F₀‖₁, attained at F₁=0. So 'S=F' is exactly |V| (useless): after Prop 9 (5.48–5.80) the next
cheap ansatz also fails. **What remains (first test):** non-orthogonal Q_g — Q_g = projection onto the cyclic orbit of a rank-r
subspace (Q_g=U^gQ₀U^{−g}), alternate an SDP over S (S=P−N; Q_gSQ_g'=0; trace-norm normalisation via W_g, ‖W_g‖op≤1) with a
manifold search over Q₀ (r=2,3); and the factorised block-fitting ansatz (F=K†SK, Q_g=projector on block columns), still untested.
Calibration: C5 gate O(C5)≥√5; W32.3: O(C₇)<ϑ ⇒ O(C̄₇)>7/ϑ=2.109916. O is incomparable with ϑ (can exceed it): a failed
search is not a negative result.

### O5 — θ-ceiling d=4 (fixed-d no-go statement; not a limit, not a route)

**Statement (∗_d) [Numerical at d=2,3].** Type-LP on d: a∈R^{N_d}, LP_d={a_{i0}=1, a_edge=0, a≥0, φa≥0} (N₃=20, N₄=35);
eigenmatrix G_d, D_ω, A_a=G diag(a) Gᵀ. (∗_d): ∀q∈R_{≥0}^{N_d}: max_{a∈LP_d} qᵀA_a q ≥ ϑ^d qᵀD^{−1}q. A finite sufficient
certificate: ∃λ∈Δ over LP-optimal vertices with M(λ)=Σλ_a(A_a−ϑ^dD^{−1})∈DNN (PSD+entrywise nonneg — CT-A: this is the cone);
d=3: 2-vertex support; d=2: 138 LP vertices, 4-support. **Quantifier/type:** fixed-d ∀q (a finite SDP/DNN proof); all-d
θ-ceiling = ∀d(∗_d), and even that is only a no-go for LP-sharpened scalar-profile families (A34), no statement about Θ.
**First test:** build G₄ from the 35 |·|-orbit intersection numbers (verify commutativity/Gelfand); LP value = ϑ⁴? (if not,
the family is a live bound); then cutting-plane over LP vertices → DNN feasibility. (optimization_architect has d4 files in
flight; not assumed here.) Failure at d=4 ⇒ ∃q≥0 B_sharp(q)<ϑ⁴: a non-DNN copositive witness, still only a d=4 bound.

### O6 — all-d limit claims: template + quantifier audit

- **Fekete [Proved].** α supermultiplicative ⇒ Θ=sup_n α_n^{1/n}=lim. Ψ is joint-supermultiplicative (product test p⊗q):
  Ψ_{d1+d2,k1+k2}≥Ψ_{d1,k1}Ψ_{d2,k2} ⇒ f(θ)=lim_{k/d→θ}(1/d)logΨ_{d,k} exists = sup_d h_d(θ).
- **Upper bound** needs a valid sequence: if α_n≤U_n and U_{n+m}≤U_nU_m then Θ≤lim U_n^{1/n}; a spectral point is
  U_n=f(G^{⊠n}) (multiplicative, normalised, monotone). A finite-n bound (e.g. α₄≤114) never bounds Θ; a finite-n
  construction gives only Θ≥α_n^{1/n} (≤Θ). Lower bound needs all large n; upper bound needs all n or a spectral point.
- **What is proved**: (E′) [§O1b]; f exists; (L_int)⇒affineness; TN4>ϑ⁴⇒L_NC≥a4>ϑ; (EC). **What is not**: (UB); (L_int);
  any all-n ILas/tracial bound; an all-d θ-ceiling.

## 2. Logical audit of the decision tree and the assumption ledger

1. **[Refuted logic] the 3.278704 razor.** See §0.3. Correct content: under affineness, data ⇒ Θ≥3.257866 at (6,5); the data
   are consistent with any Θ∈[3.25884,ϑ]. What Θ_lo>3.278704 refutes is *affineness + exact geometric Aitken* (x_inf=3.298128).
   Correct affineness falsifiers: a counterexample to (L_int) at some (d,k); or an all-d upper bound f(θ)<chord_Θ(θ).
2. **[Missing implication] U2.** (L_int)+(E′)⇒affineness ⇏ Θ<ϑ; add (UB) or demote U2. This is the single largest gap in
   the tree: the only branch that would give a *new value* currently has no inequality at its end.
3. **[Proved] (E′) unconditional** ⇒ remove 'E′ false' as an exit; the pair is (L_int) alone (O1a).
4. **[Retracted gate] TN4≤ϑ⁴** is gone (ROUND7). Only TN4>ϑ⁴ ⇒ L_NC≥a4>ϑ (tracial route dead) is valid; TN4<ϑ⁴ gives
   nothing without an all-n L_NC<ϑ.
5. **[Quantifier] role of the candidates.** O2 (ILas n=3), O3 (char-7 n=3), O5 (θ-ceiling per d) are diagnostic / no-go,
   not corridor moves. O4 (O(C₇)) is the only single-certificate complete-proof shot on the board. O1 needs the extra (UB).
6. **Quantifier order.** (L_int) is ∀d∀k; the d=6 endpoint k=5→6 is technically outside its scope but d=7 re-imposes the same
   inequality (O1e). Do not read 'd=6 outside (L_int)' as safety.
7. **Definitions.** f(θ) is over all sequences k/d→θ; using k_d=⌊θ(d−1)⌋ is enough for the upper bound only when (L_int) holds
   at that d. 'Affineness' must mean f=chord_Θ (endpoint f(1)=logΘ from (E′)), not 'f is linear through the Aitken point'.
8. **Aitken** 3.298128 is a 3-point extrapolation, not a bound (A26 says so; the razor lines contradict it).

### Assumption-ledger audit (ASSUMPTION_LEDGER.md is stale: 25 lines, A1–A18)

- `round6/cross_theory` §2 has A19–A36 which contradict the file: A4 vs A33, A11 vs A32, A12 vs A31, A1 vs 'false in general'.
  A single consolidated ledger v3 is needed (lead).
- Load-bearing and unproven: **A5** exhaustive spectrum list (false after Li; the weaker 'all unlisted candidates sealed' is
  a finite-search claim); **A8** 'only a new spectral point or n-uniform SDP can prove Θ<ϑ' (not a theorem; it does not
  cover (UB)-type all-d QP bounds, so it is inconsistent with U2's status); **A9** 'MR is the only non-convex necessary
  condition' (contradicted by ILas integrality and mixed-LM); A2/A3, A10, A13 are heuristics.
- A17 (integrality wall): softened; ILas is its natural test. A12 (symmetry averaging lossless): fails for the mixed-LM QP
  (for any non-convex state pᵀMp) — the record agrees; it is exact only for linear/SDP objects.
- Add: [Proved] (E′); [Proved neg] block trace-norm fitting=7; [Numerical] (L_int) not a general tensor law;
  [Correction] A26/A27 razor wording.

## 3. New probes (this seat; small, all reproducible from this dir)

- `block_trace_fit.py`: SDP, block-circulant trace-norm fitting ansatz for Li O(C₇): optimum 7.0 for block sizes r=1..4
  (full sign patterns) and r=5 (3 patterns) — trivial (identity); proof by triangle inequality above. **Dead ansatz.**
- `lc_pointwise.py`: pointwise-in-p log-concavity fails (157/200 random p at d=2; 357 violation instances across the 200×2 checks at d=3).
- `lc_random.py` / `lc_random3.py` / `lc_commuting.py`: d=2 no violations (60/60); d=3 violations 9/15 (n=2) and 7/15
  (n=3) noncommuting; 3–4/8 commuting circulant: (L_int) is a C₇-specific minimum-level phenomenon, not a tensor law.
- Arithmetic: E′ intervals (d=4,5,6), implied lower bound under affineness (3.257866), d=6 slopes, d=7 requirement
  (Ψ₆₆ 1213.59; Ψ₇₆ 4026.3 vs 3786.6), block-trace value 7 — all re-derived by script in this session.

## 4. New proof-architecture proposal (Idea level)

- **P1 [Idea] '3-term copositive sandwich for (L_int)'.** DNN is θ-tight on the whole mixed-LM row (CT-A), so (L_int)
  needs a non-DNN object. Proposal: for each (d,k) find an explicit copositive decomposition
  M_{d,k}−t_kJ = P+N+(Horn-type / non-DNN extreme terms), with a 3-term relation t_k²≥t_{k−1}t_{k+1} chosen so that the
  same terms give λ_k²≥λ_{k−1}λ_{k+1}. First test: at (d,k)=(3,1) (or (4,2)) solve a copositive-membership separation
  problem numerically (M−tJ not in DNN; is it in COP?) to see whether a non-DNN ray explains λ; then try to read off a
  parametric family. Kill: if λ values require only DNN-at-θ^{−d}, no such certificate can exist (CT-A).
- **P2 [Idea] 'surgery inequality for minima'.** Pointwise log-concavity fails, so success would be a nonlinear map
  p↦(p₋,p₊) with (pᵀM_kp)²≥(p₋ᵀM_{k−1}p₋)(p₊ᵀM_{k+1}p₊). A natural candidate is coordinate-wise conditioning/resampling
  of the coordinate that crosses the L/Q boundary. First test: for random p at d=2, solve the maximisation of the ratio over
  candidate maps; then test at the minimiser.
- **P3 [Idea] obligation-first ledger.** Every proposed route should register (i) its exact quantifier form, (ii) which
  existing hypothesis it relies on, (iii) the single inequality/all-d statement without which it cannot bound Θ. This
  would have caught the U2 gap and the razor error before they propagated into three documents.

## 5. Cross-pollination

- Read `conjecturer/README.md` (186 lines). We agree on: O(C₇)<θ is the cheapest decisive shot (their F5, my O4);
  (L_int) is the live mixed-LM obstacle; θ-ceiling is a no-go. **Back-correction I would send:** their §2 table and
  W-line use 'any Θ_lo>3.278704 kills affineness' — invalid as stated (§2.1); restate as affineness+Aitken. Their
  P(Θ=3.278704)=.05 is consistent with the missing (UB) we flag.
- Pairs: **optimization_architect** (d4 G4/DNN, ILas MILP, Li O SDP) — my O4 block-trace negative tells their O(C7)
  search to go to non-orthogonal Q_g; my O5 fixes the d4 quantifier. **representation_theorist** (D₇≀S₂ commutant) for
  the O(C7) ansatz; **algebraic_geometer** (theta-rank) for (L_int). No other seat memo was on disk at write time
  (20:5x); would pair with `algebraic_geometer` if it lands.

## 6. Ranked next actions

1. O4: non-orthogonal Q_g / factorised block-fitting SDP search (only complete-proof shot).
2. O1e: compute Ψ₇₆ (d=7,k=6) — the decisive next number for (L_int); then the d=8 analogue.
3. O5 d=4 (in flight) and O2 MILP (in flight): let them answer; then fix the ledgers.
4. Ledger: replace the 3.278704 razor; add (UB) to U2; consolidate ASSUMPTION_LEDGER v3.

Source anchors: ROUND5_NOTE §0(b) (L_int/E′); ROUND4_FOLLOWUP §2 (chord derivation); CYCLE21_UR1PP_REPORT §2
(U21-2a, U21-2b, Hoeffding sandwich); r10_integral_lasserre.md §3 (ILas definition); char7_probe ROUND5_NOTE §1–3
(M2); wildcard2 §1 (Li O(G)); coding_hierarchy ROUND5_NOTE §1–3 (θ-ceiling d=3, (∗)); ROUND7_TRAcial §0–4 (TN4).
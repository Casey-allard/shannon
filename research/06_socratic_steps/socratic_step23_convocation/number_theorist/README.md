# Step 23 Convocation — seat `number_theorist` (task-27)

**Seat:** number_theorist · 2026-12-16 · anchor origin/main `58723bb` · dir `research/06_socratic_steps/socratic_step23_convocation/number_theorist/`
**Read:** STEP23_BRIEF · ROUND7_TRAcial · ROUND5/6_SYNTHESIS · KILL/HYPOTHESIS/ASSUMPTION ledgers · WORKING_STATE tail · `r9_galois_height.md` · `r10_integral_lasserre.md` · `char7_d1/` + `char7_probe/` · `wildcard_translator/` · `EXTERNAL_FRONTIER_AUDIT.md` · cross: `algebraic_geometer/`, `optimization_architect/`, `conjecturer/`, `proof_architect/`.
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. **Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ = 3.3176672073940954.

## 0. One screen

1. **[Numerical, new] Integral Delsarte (IDel): the Delsarte LP plus the integrality of the autocorrelation counts.**
   For a code C ⊂ Z₇ⁿ put N(d)=#{(x,y)∈C²: y−x=d}. Then N(0)=|C|; N(d)=N(−d)∈Z≥0; N(d)=0 on B\{0} (B={−1,0,1}ⁿ);
   N(d)≤|C|; Σ_d N(d)=|C|²; and N̂(ξ)=Σ_d N(d)ζ^{ξ·d}=|Σ_{x∈C}ζ^{ξ·x}|²≥0. Keeping only these constraints (and the integer
   N(d)) gives a valid bound α(C₇ⁿ) ≤ D_int(7,n) ≤ ⌊θⁿ⌋. Computed: **D_int(7,1)=3=α; D_int(7,2)=10=α** — the LP floor at
   n=2 is 11 (θ²=11.0069) and **|C|=11 is infeasible in integers** (HiGHS MILP proved infeasible in 0.11 s; CP-SAT
   confirms INFEASIBLE). n=3 is in §2: LP floor 36; the C=34 MILP is the live computation ⇒ if infeasible, **ILas₂(C₇³)=33**.
2. **[Idea] The integer-Delsarte rate door.** α_n ≤ D_int(7,n) ≤ θⁿ, so limsup D_int(7,n)^{1/n} ∈ [Θ,θ]; a proof that
   limsup < θ would settle Θ<θ. Empirical: D_int(7,2)=10 (rate 3.1623) and D_int(7,3)∈{33,34} (3.2075 / 3.2396) both
   sit strictly below θ; the question is whether the integrality gap is exponentially large (unknown).
3. **[Proved, citable] IDel is a projection of ILas₂.** Any translation-invariant level-2 Lasserre point y gives integer
   N(d)=7ⁿy_{0,d} satisfying exactly the IDel constraints with |C|=Σ_v y_v. Hence ILas₂(C₇ⁿ) ≤ D_int(7,n). So a positive
   IDel answer at n=3 settles the live lead ILas₂(C₇³)∈{33,34} in the negative (value 33) without any symmetry assumption.
4. **[Refuted/analysis] valuation- and height-type spectral points.** The natural valuation weight (Smith–Haemers) is dead
   (wildcard_translator: min over fitting matrices is submultiplicative, F(C₇²)≤14<16=F(C₇)², G1 fails F(C₅)=3). We give the
   general reason (a spectral point must be *exactly* multiplicative; min-over-families is not) and the height analogues that
   fail with it (absolute height is only quasi-multiplicative; Mahler measure is multiplicative for products of polynomials
   but the independence polynomial is not multiplicative under ⊠). No arithmetic spectral point survives; the only live
   arithmetic door on the board is the integrality gap (IDel / ILas₂).
5. **[Idea, no-go] char-7 M2.** The translation-covariant (regular-representation) ansatz is rigid: d=49, *rank 1 per
   character*, tensor s=4 attains 12.25, and s=5 would give 49/5=9.8<α(C₇²)=10 — impossible. So **no translation-covariant
   fractional Haemers rep can beat 12.25**; any M2 proof must break translation covariance. Details §3.

## 1. Constraint map: what a number-theoretic input is allowed to do

- **Fixed-field Liouville barrier** (r9_galois_height, Stage 36 T1.4): an arithmetic input that is only 'a nonzero algebraic
  integer of height e^{O(n)} has norm ≥1' yields relative deficits e^{−O(n)} — invisible to Θ (needs a constant-factor gap).
- **Orbit separability** (K-Γ2/K-Γ4): any condition that is a sum over Galois orbits is blind at exponential scale.
  It must couple ≥2 orbits non-separably (idempotence is the only known such identity).
- **The one arithmetic input that passes the growth test is integrality of configuration counts** (r10, ILas₂): at
  |C|=θⁿ the 3-point average is 0.7453ⁿ→0, so counts are 0/1-ish ('integrality has teeth'). The new point of this seat:
  the growth test already bites at the **2-point** level — the n=2 LP floor 11 has no integer autocorrelation.
- **Consequence:** the surviving arithmetic programme is not a spectral point but a sequence of integer programmes;
  see §2. Everything 'height-like' is either fixed-field (dead) or non-multiplicative (dead).
- Checked external: Hildebrant arXiv:2604.14416 (transfer operators for independent polynomials of *strong cylinders*
  C₇⊠P_d and the C₇² torus; computes I(C₇²,x), α=10, a₁₀=980, cyclotomic factor; spectral radius 7.846 of the 29-state
  cylinder operator). It is a cylinder, not a strong power; its 'Θ(Cₙ)≈ρ(T)^{1/n}' remark is mis-normalised and gives
  nothing for Θ(C₇). No import.

## 2. Card N1 — Integral Delsarte (IDel) and the 2-point projection of ILas₂

**Definition.** D_int(q,n) = max M over N: Z_qⁿ→Z≥0 with (i) N(0)=M, (ii) N(d)=0 for d∈{−1,0,1}ⁿ\{0}, (iii) N(d)=N(−d),
(iv) Σ_d N(d)=M², (v) N(d)≤M, (vi) N̂(ξ)=Σ_d N(d)ζ_q^{ξ·d}≥0 ∀ξ. (q=7 throughout; θ=θ(C₇).)

**Exact claims.** (a) α(C_qⁿ) ≤ D_int(q,n) ≤ θ_qⁿ (the real relaxation is the Delsarte LP = θ_qⁿ). (b) For every
translation-invariant level-2 Lasserre point y (r10), N(d):=7ⁿy_{0,d} satisfies (i)–(vi) with M=Σ_v y_v: (i) x₀²=x₀;
(ii) edge constraint; (iv) Σ_d N(d)=M²; (v) Cauchy–Schwarz on the degree-1 moment matrix (y_{0,d}²≤y_∅²); (vi) N̂(ξ) =
v*M₁v for v_x=ζ^{ξx}, M₁=(y_{x,y})⪰0. Hence **ILas₂(C₇ⁿ) ≤ D_int(7,n) ≤ ⌊θⁿ⌋**. (c) [Proved] If D_int(7,3)=33
then ILas₂(C₇³)=33 (since α₃=33≤ILas₂). [Idea] Conjecture: D_int(7,n)=α(C₇ⁿ) (true n≤3); then θ−Θ is the asymptotic
integrality gap; a proof that limsup D_int(7,n)^{1/n}<θ closes Θ<θ.

**First tests executed (this seat; scripts in this dir).**
- n=1: LP bound 3.3177 → integer ≤3=α (nothing new; D_int(7,1)=3).
- n=2: LP at C=11 is feasible (θ²=11.0069). MILP over 20 integer variables: **C=11 INFEASIBLE** (HiGHS status 2,
  0.11 s; independent CP-SAT with scaled integer coefficients: INFEASIBLE in 0.02 s). C=10 feasible (MILP witness, min N̂>0).
  **D_int(7,2)=10=α(C₇²).** By contrast the LP bound alone stops at floor(θ²)=11.
- n=3: LP at C=34,35,36 all feasible (θ³=36.517). MILP over 158 integer variables (translation classes; not B₃-symmetric),
  Σ_t N_t=561, N_t∈[0,34], 343 Fourier inequalities. **Status (21:03 ET, UNDECIDED — MILP still running, stopped waiting per lead):** HiGHS B&B on C=34 has
  explored ~127k nodes in 515 s of its 600 s limit: no integer point, no infeasibility proof yet (declared undecided). CP-SAT (300 s) = UNKNOWN for
  C=34 and for C=33 (it cannot even find the known C=33 code's N in 300 s ⇒ not informative); simulated annealing (7.6M
  moves) gets violation down to 5.45 but finds no integer point; LP rounding fails (violation ~300). So **D_int(7,3)∈{33,34}
  and ILas₂(C₇³)∈{33,34} remain OPEN for now**; log `nt_il2_2pt_logged.log`. If HiGHS proves C=34 infeasible then, by
  the reduction above, **ILas₂(C₇³)=33**; if it times out the question stays open. (The same computation also settles the
  ILas₂ lead without any B₃-symmetry assumption.)
- C₅ calibration: n=2: D_int=5=α=θ²; n=3: LP floor 11 (θ³=11.18) is LP-feasible; MILP at C=11 did not decide within
  120 s (time limit). So no C₅ contradiction; G1 is safe because IDel is a valid upper bound ≥α.
- C₇ n=4: LP bound at C=121 (floor θ⁴) is feasible (HiGHS, 2401×1160); integer test not run (1160 integer variables).
- Exact-size / subgroup cuts (Tseng–Yu flavour), negative: for a plane H≤Z₇³ (|H|=49, 7 cosets) the counts c_i=|C∩coset|
  give Σ_{d∈H}N(d)=Σ c_i²≥166 (34=6·5+4). The C=34 LP witness already has min plane-sum 296.29, so these cuts do
  not cut the LP. The line case |H|=7 gives only Σ_{d∈H}N(d)≥34 (already N(0)+...≥34). Non-linear integrality is needed.

**Hidden assumption broken.** 'The first-order (Delsarte/two-point) relaxation is exhausted by Fourier positivity.'
An *integer* inner distribution is a non-convex condition invisible to the LP; at n=2 it is exactly what separates the
LP value 11.0069 from α=10. (This is a small concrete instance of ASSUMPTION A17's integrality wall and conjecturer O1.)

**Nearest prior.** r10_integral_lasserre.md (ILas₂ definition, supermultiplicativity, 3-point proxy); archive_synth L2
(ILas₂ proxy: 371/406 triple orbit values in (0,1/343), from an *infeasible* ADMM iterate); H22-003 / Tseng–Yu exact-size
cuts (coset-count cuts on the *type-LP*, a different object); Stage-41 full Las₂ engine. NOT found in archive: integral
autocorrelation / integer inner-distribution constraints (archive_search 'inner distribution integrality', 'autocorrelation',
'exact-size' hits are Tseng–Yu type-LP work only). Prior kills it must respect: Delsarte LP alone = θⁿ (K22 etc.).

**Path to Θ(C₇).** D_int(7,n) is a sequence of finite integer programmes with α_n≤D_int(7,n)≤⌊θⁿ⌋. If one proves
limsup D_int(7,n)^{1/n}<θ, then Θ<θ. A dual route: exhibit a feasible LP dual + integrality rounding (a 'CG-proof')
giving D_int(7,n)≤(θ−ε)ⁿ. Kill criterion: if for all n≤5 the IDel values equal α_n *and* the integer gap stays
subexponential (D_int/θⁿ→1), IDel is only an exact reformulation of α and the door closes. Neither is known.

## 3. Card N2 — char-7 M2: the equivariant ansatz is rigid; a 7-adic construction must break translation covariance

**M2 (char7_probe ROUND5_NOTE).** ∃ s<d, A_x∈F^{s×d}, B_x∈F^{d×s} (x∈C₇²), A_xB_x=I_s, A_xB_y=0 for y−x∉{0,±1}²,
d/s≤35966/2937=12.245829 (i.e. H_f^{F₇}(C₇²)≤12.2458; tube (7/2)²=12.25; lower bound [89/8,12.2458]).

**A no-go for the natural number-theoretic ansatz [Proved, elementary].** Take the translation-covariant
('regular-representation') ansatz A_x=A₀U^x, B_x=U^{−x}B₀ (U the shift on Z₇²). Then M_d:=A₀U^dB₀=(1/49)Σ_ξ ζ^{ξ·d}R_ξ
with R_ξ=a_ξb_ξ *rank 1* (each character has multiplicity 1). The conditions are: R_ξ rank 1 ∀ξ, Σ_ξ R_ξ=I_s,
Σ_ξ ζ^{ξ·d}R_ξ=0 for d∉B. The tensor product of the n=1 optimal (s=2,d=7) rep gives s=4,d=49 ⇒ 12.25. With d=49 fixed
by the regular representation, s=5 would give H_f(C₇²)≤49/5=9.8<α(C₇²)=10, impossible; s≤3 gives ≥16.33. Hence the
translation-covariant family has optimum exactly 12.25 — **it cannot improve the tube**. Any M2 construction must be
non-translation-covariant. (Same conclusion for circulant fitting matrices: char7 probe found F₇ circulant min ranks 15
(n=2) vs char 0 min 7, an anti-drop.)

**Number-theory content / first test for a non-equivariant M2.** (i) The inverse-box operator B=(I+T₁)(I+T₂) has det 4,
so B⁻¹ has coefficients ±1/4: *7-integral* (char7_probe ROUND4). (ii) The char-0 n=1 optimal band rep has entries 1/7,
1/49 (7-adically non-integral), and the char-0 n=2 7-support circulant solution has v_π(c_i)=−4: 7-adic non-integrality is
real but does not lift to a value rise (a char-7 equal object exists at n=2). (iii) F₇[Z₇²]≅F₇[u,v]/(u⁷,v⁷) is local
with 7-step filtration; the only char-7-specific room is non-semisimple (Jordan/box) structure. A concrete finite
attempt: impose the box identity in the associated graded and solve the resulting F₇ rank inequalities (not done).
(iv) Li-route alternative (proof_architect O3): Hermitian S in the D₇≀S₂ commutant with rank ratio≤12.2458.
**Kill criterion:** any candidate d/s must be ≥α(C₇²)=10 (so s=5,d=49 is a contradiction test); a char-7 construction
must also survive the G1-type C₅ analogue and the char-free lower bound 28/3.

## 4. Card N3 — valuation / arithmetic-height spectral points: what survives

**Record (wildcard_translator, refuted).** Smith-valuation weight F_{p,λ}(G)=min_A Σ_j p^{λv_p(d_j(A))}: F(C₇)=4=H(C₇),
F(C₇²)≤14<16=F(C₇)² (non-multiplicative), F(C₅)=3 (G1 fails: above α but below the spectral-point floor), F(G₂₇)=7.
Reading B equals round-8 α-1 β≥(3.5)ⁿ. The adelic ledger (Thm 1.3) is a per-matrix inequality with no (x,y,c) content.
So the *valuation* lead is dead in both signs/readings.
**Structural criterion [Proved].** A spectral point f on graph strong products needs (i) monotone, (ii) exactly
multiplicative f(G⊠H)=f(G)f(H), (iii) f(G)≥α(G). 'Min over fitting matrices of a multiplicative matrix invariant' is
submultiplicative because the fitting class is not closed under the required tensor match-up; rank_F escapes only because
it is *exactly* multiplicative on all matrices and the fitting family is tensor-stable (Haemers). Arithmetic invariants
that are exactly multiplicative: field rank; determinants (and det^{1/n} patterns); Mahler measures of products of
polynomials; absolute Weil heights only up to O(1)/degree (quasi-multiplicative ⇒ additive O(n) error ⇒ useless for Θ).
None of the height/valuation objects is monotone and exactly multiplicative on C₇'s graphs. The only arithmetic object
that passes (i)–(iii) in the record is the *integrality gap* (not a spectral point) — see §2.
**First test that would revive it:** name an arithmetic invariant φ with φ(A⊗B)=φ(A)φ(B) exactly and φ(fitting
matrix)≥...; none found by archive_search ('height inequality tensor', 'adelic product formula', 'Smith normal form
Haemers' all hit the above). Status: [Refuted] as a family at this precision; no candidate.

## 5. Cross-pollination

- **optimization_architect** (task-34): they note ILas₂ is translation-only (B₃ averaging destroys integrality) and leave
  ILas₂(C₇³) undecided; they report naive rounding fails (E grows to 0.5). My IDel is *translation-invariant* (158
  variables = translation classes of non-edge differences; no B₃ symmetry used), so their caveat does not apply: if the
  C=34 MILP is infeasible, ILas₂(C₇³)=33 follows. My local-search rounding also fails at C=34 (violation ~300),
  consistent with their rounding profile. They independently certified θ-ceiling at d=4.
- **algebraic_geometer** (AG-2 flat extension): a realizable measure has integer configuration counts; IDel is the
  first-order shadow of flat extension. AG-1 θ-rank: if τ(C₇ⁿ)≤T infinitely often then Θ=L_T; an IDel proof of
  Θ<θ would force the integer gap, not the SOS degree. Pair to read: AG-2 ↔ IDel.
- **conjecturer**: O1 'integrality, not inequality' and W10 (.65 'first proof uses arithmetic/integrality essentially')
  are the betting-sheet form of §2; IDel makes O1 concrete at n=2. Their θ-minpoly x³+7x²−49x+49 (conjugates
  1.2741, −11.5918) is the number-field input the fixed-field Liouville barrier applies to.
- **proof_architect** O2/O3: O2 (ILas₂ n=3) is exactly what §2 attacks; O3 (char-7 M2) gets the equivariant no-go of §3.
- Cross-read the memo that pairs best with this one: algebraic_geometer (flat-extension ↔ integer moments), then
  optimization_architect (ILas₂ machinery).

## 6. Files (this seat dir)

- `il2_2pt_34.py`, `nt_il2_2pt_logged.py` (n=3 C=34/33 MILP; log `nt_il2_2pt_logged.log`)
- `nt_il2_smalln.py` (n=1,2 MILP: C=3/4, 10/11), `nt_check_n2.py` (n=2 C=11 proof + C=10 witness)
- `nt_cpsat2pt.py` (+`nt_cpsat2pt.log`: CP-SAT cross-check n=3), `nt_cpsat_n2.py` (CP-SAT n=2 C=11)
- `nt_delsarte_cap_test.py` (cap N_d≤|C| does not change LP), `nt_subgroup_cuts.py` (exact-size cuts, negative),
  `nt_il2_round.py` (rounding/local search at C=34 fails), `nt_calib_c5_n4lp.py` + `.log` (C₅ n=3, C₇ n=4 LP)
- `nt_k2vals.py` (B₃ k=2 moments of the Round-6 proxy: 7³y = [4.437,0.023,5.392,...], non-integral)
- `refs/t2564.html|txt` (Hildebrant 2604.14416, read; no import).

**Bottom line.** No corridor move. New: the integer-Delsarte bound (D_int(7,1)=3, D_int(7,2)=10) and its reduction
ILas₂≤D_int; the n=3 C=34 MILP is the live decision (IDel₃=33 ⇔ ILas₂(C₇³)=33); the equivariant no-go for char-7 M2;
and a clean statement that the valuation/height spectral point family is dead.

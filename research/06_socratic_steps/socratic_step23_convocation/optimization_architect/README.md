# Step 23 Convocation — seat `optimization_architect` (task-34)

**Seat:** optimization_architect · 2026-12-16 · anchor `58723bb` · dir `research/06_socratic_steps/socratic_step23_convocation/optimization_architect/`
**Read:** STEP23_BRIEF · ROUND7_TRAcial · ROUND5/6 syntheses · BLACKBOARD · HYPOTHESIS/KILL/ASSUMPTION ledgers · WORKING_STATE tail · `r10_integral_lasserre.md` · Stage-41 M1 C7 engine · Stage-37 Li/O_p report · `conjecturer/README.md` (cross-pollination).
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Corridor unchanged: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. One screen

1. **[Numerical] θ-ceiling at d=4 is certified.** This was live lead U3 (Round 6). The 35-type Delsarte type-LP at d=4 has value **θ⁴ = 121.152193205292** (ratio 1−4.7e−15), and the LP-sharpened scalar moving-subspace ceiling inequality
   (∗₄)  ∀q≥0:  max_{a∈LP} qᵀA_a q ≥ θ⁴ qᵀD⁻¹q
   holds by an explicit **2-vertex DNN (PSD + entrywise-nonneg) certificate**: λ=(0.92457530, 0.07542470), P eigmin −2.8e−12, N min 0, residual 2.7e−12. No LP-vertex enumeration was needed — the "35 types, 2401² matrices" wall of Round 5 was false.
2. **[Numerical, correction] The Round-6 ILas₂ proxy iterate is not feasible.** Its objective N·y₀ = 34.037469 *exceeds* Stage-41's certified upper bound Las₂⁺(C7³) ≤ 34.0290, and its block min eigenvalue is −1.3e−5. The 371/406 reading is still a good proxy, but must be quoted as an infeasible-iterate observation, not an optimum fact.
3. **[Numerical] ILas₂(C7³) ∈ {33,34} is NOT decided here.** §2 gives the first structural reconnaissance (22,671 B₃-orbit variables and their exact meanings; rounding-violation profile; integer-fixing sweep) and the exact program. No verdict.
4. **[Idea] Mechanism cards §3:** (M1) binary-support integral Lasserre; (M2) the *correct* translation-only ILas₂ integer program + the symmetry/quantifier caveat; (M3) all-d θ-ceiling from a finite copositive-certificate template.
5. **Cross-pollination §4:** conjecturer memo (supports its θ-ceiling d4 bet); Stage-37 Fork F-O correction on Li's O_p(C7) (Round-6 W6-1's "untested full SDP" was already largely explored).

## 1. θ-ceiling d=4 — the 35-type eigenmatrix computation

### 1.1 Setup (coding_hierarchy R4/R5 conventions, rebuilt from scratch)
- **Types:** t=(n₀,n₁,n₂,n₃), composition of d counting |coordinate| ∈ {0,1,2,3} (35 at d=4). List in meta4.json; i0=(4,0,0,0); edge types = [14,24,30,33] (n₁>0 with n₂=n₃=0).
- **G (35×35):** normalised character table G[m,t]=K_m(t)/N_m built from `type_lp_beyond/qpsi_lib.build_K(4, exact=True)` over Q(α), α=2cos(2π/7). Checked: G[:,i0]=1, G[i0,:]=1, and the d=3 rebuild reproduces the Stage-22 G3 row set (up to row order) and LP=θ³.
- **D:** D[m]=N_m = #frequencies of type m = dimension of the m-eigenspace (ΣD=2401; D[i0]=1).
- **Type-LP:** max Σ_t a_t s.t. a_i0=1, a_edge=0, a≥0, G a ≥ 0 (rows m≠i0). For q≥0: K(q):=(qG)²∈R³⁵, A_a:=G diag(a) Gᵀ.
- (∗₄): ∀q≥0: max_{a∈LP} qᵀA_a q ≥ θ⁴ qᵀD⁻¹q. With D_eff(q)=1/(qᵀD⁻¹q) this is exactly "D_eff(q)·max_{a∈LP}⟨K(q),a⟩ ≥ θ⁴" — the LP-sharpened scalar moving-subspace family is θ-ceilinged at d=4.

### 1.2 Facts established here
- **[Numerical] LP value = θ⁴.** HiGHS status 0; 121.15219320529138 vs θ⁴=121.15219320529195 (ratio 0.9999999999999953). (d=3 control: 36.5172832691837 = θ³.)
- **[Numerical] DNN certificate for (∗₄).** With S={a⁽⁰⁾, a⁽¹⁴⁾} — a⁽⁰⁾ = Σa LP maximiser, a⁽¹⁴⁾ = LP maximiser for the 15th of 15 random Gaussian objectives (rng seed 0); both are LP-optimal vertices (Σa=θ⁴) and LP-feasible (a_i0=1, a≥0, min Ga ≥ −1.1e−14, a_edge=0; the 13 other random-objective optima are feasible but suboptimal, Σa∈[70.2,116.4]) — and λ=(0.9245753039703208, 0.07542469602967893):
  M := Σᵢ λᵢ (A_{aᵢ} − θ⁴D⁻¹) = P + N,  P⪰0, N≥0 entrywise.
  Tight CLARABEL solve (tol 1e−12): P eigmin −2.80e−12, N min 0, ‖P+N−M‖_max = 2.69e−12, Σλ=1.
  Soundness: for q≥0, 0 ≤ qᵀMq = Σλᵢ(qᵀA_{aᵢ}q−θ⁴qᵀD⁻¹q) ⇒ some aᵢ∈LP has qᵀA_{aᵢ}q ≥ θ⁴qᵀD⁻¹q.
- **[Numerical] independent checks:** 1500 Dirichlet q (α∈{0.3,1,3}/35): min over S of max_a ratio = 141.23 > θ⁴; 11-start Nelder–Mead over q=softmax(z): min ratio 121.1521932052919 = θ⁴, attained at q=e_triv (row i0; G[triv,t]≡1 ⇒ qᵀA_a q=Σa=θ⁴ for LP optima — equality is forced, so no positive margin exists, exactly as at d=3).
- **[Numerical] d=3 sanity of the conventions:** the same build gives LP=θ³, and the same DNN SDP is feasible with a single vertex (λ=1) — a second certificate for (∗₃) under the rebuilt ordering.
- **[Numerical] Round-6 claim "d=4 breaks (35 types, 2401² matrices)" is refuted as an obstruction:** no vertex enumeration and no dense 2401² matrices are needed. *Any* finite S⊂LP admitting λ≥0, Σλ=1 with Σλ(A_a−θ^dD⁻¹)∈PSD+nonneg certifies (∗_d) for **all** q≥0; at d=4 the 15 LP optima of §1.2 already suffice, with support 2 (iteration 0 of the cutting plane).

### 1.3 What this does and does not establish
- [Numerical] The LP-sharpened scalar moving-subspace profile family cannot beat θ at d=4: for all q≥0, B_sharp(q)≥θ⁴. Combined with d=2,3 this extends the θ-ceiling one step past the previous frontier.
- **Not** proved: exact-rational P,N (solver tolerance only); the "raw honeycomb link" c(q)≥LPmax(q) (same caveat as d=2,3: only checked numerically there); the E=std frame-profile family; any direct statement about Θ(C₇).
- Files: d4_build.py (G,D,meta), d4_lp.py (LP), d4_cert_try.py (DNN at iter 0), d4_verify.py (Dirichlet+NM+d3 control), d4_tight_solve.py, d4_final_check.py; arrays G4/N4/meta4/aopt4_sum/d4_cert*/.npy.

## 2. ILas₂(C7³) ∈ {33,34} — first structural reconnaissance (UNDECIDED)

### 2.1 The object and its true size
- Engine n=3: 22,671 B₃-orbit moment variables = 1 (k=1) + 16 (k=2) + 406 (k=3) + 22,248 (k=4); 60 Wedderburn blocks (max dim 159); n_st=159.
- Confirmed by enumeration: k=3 = **all** B₃-orbits of independent triples (15,285 translation classes; 91,710 anchored ordered triples; 406 B₃-orbits = engine count). k=2 = the 16 B₃-orbits of non-edge difference classes (158 classes; the 3 edge orbits are excluded). k=4 = 22,248 B₃-orbits of independent 4-subsets.
- **Symmetry caveat [Proved, definitional].** r10 defines ILas₂ on *translation-invariant* points only ("only translations may be averaged; permutations/signs destroy integrality"). The engine is the B₃-symmetrised subclass: averaging a translation-invariant integral point over B₃ need not stay integral. So the proposed "integer program on the 406 k=3 orbit values" at best decides ILas₂^{B₃}(C7³) ∈ {33,34} — a subclass — not r10's ILas₂. Also |S|≤2k=4 integrality includes the **22,248 k=4 orbit values**, not only the 406 k=3 ones. Proper ILas₂(C7³) has translation orbits: 171 (k=2), 19,437 (k=3), 1,652,145 (k=4) before pruning.
- [Numerical, correction] The Round-6 proxy y is an ADMM iterate with N·y₀=34.0374695, *above* Stage-41's certified Las₂⁺(C7³) ≤ 34.0290: rescaled to c₁=34 its blocks have min eig −1.32e−5 (E:=Σ(−λ)²=2.3e−9). Nearly feasible but NOT a feasible point. Quote the 371/406 count as proxy evidence only.
- Sum-count check at that proxy: Σ_{non-edge pairs}c=562.26 vs C(c₁,2)=562.26; Σ_{IS triples}c=6004.60 vs C(c₁,3)=6004.42 (0.003%). The relaxation optimum is nearly "code-like in total counts" (observation only; not an SDP identity).
- c-scales at the proxy: c₃∈[2e−6,1.986] (unweighted mean .384; weighted .298); all c₄∈[0,0.989]. An integral point therefore needs 0/1-ish sparse supports (c₄ 0/1; c₃ mostly 0/1).

### 2.2 Rounding-violation profile (this sitting)
With c=343·y scaled to c₁=34 (E=Σ_blocks Σ_{λ<0}λ², min eig over all blocks):
| rounding | E | min eig | #neg eig |
|---|---|---|---|
| none (scaled proxy, infeasible) | 2.3e−9 | −1.32e−5 | 466 |
| round k≤2 only | 0.00298 | −0.0386 | 1008 |
| round k≤3 only | 0.211 | −0.130 | 1127 |
| round all | 0.519 | −0.330 | 1040 |
So naive rounding is far from the PSD cone; integrality is a genuine nonlocal constraint (no "round and repair").
An integer-fixing sweep (c₁=34, c₂ rounded, re-optimise k≥3 continuously to minimise E with L-BFGS + exact adjoint gradients via eng.adjoint_A) tests whether the k≤2 data can be completed — result §2.3: it cannot (min eig −0.031).

### 2.3 Integer-fixing sweep (result) and status
- **Test:** fix c₁=34 and c₂ to the rounded proxy integers (4,0,5,2,1,3,6,6,5,2,3,2,3,3,5,2; Σw₂c₂=561=C(34,2)), re-optimise all k≥3 (406+22,248) continuously to minimise E=Σ(−λ)² via L-BFGS-B (200 iters, exact adjoint gradients via eng.adjoint_A, 22654 variables, ~12 min).
- **Result [Numerical]:** E: 0.00298 → 0.00167; min eig: −0.03856 → **−0.03103**; 835 negative eigenvalues remain. So this rounded-c₂ fiber could not be repaired by continuous higher moments — the obstruction is already at the integer 2-point data (not proof: only a local L-BFGS optimum, and only one c₂ rounding was tried).
- **Also tried this sitting:** rebuilt the engine and exact orbit meanings; checked Round-6 proxy feasibility (infeasible: obj 34.0375>34.0290); rounding profile §2.2; orbit weights w₂,w₃; corrected the k=3 orbit enumeration (406=all independent-triple B₃-orbits, 15,285 translation classes).
- **Not decided (honest):** no integer feasible point at 34 found, no proof that none exists. (No MILP/SDP branch-and-bound; no search over other integer c₂ vectors.) ILas₂(C7³) remains {33,34}.
- Runtime note: the sweep modes "fix1" (=duplicate of fix12) and "free3" were stopped when the lead called synthesis (only fix12 saved: il_opt_fix12_y.npy; eval il_eval_fix12.py).

## 3. Mechanism cards (optimization / SDP / proof complexity)

### M1 [Idea] Binary-support integral Lasserre: ILas₂ as a finite mixed-integer SDP
- *Claim:* ILas₂(C7³)≤33 iff no c∈Z_{≥0}^{22,671} (B₃) with c₁=34 and M(c)⪰0. Add z_S∈{0,1}, z_S≤c_S≤343 z_S (or c_S∈{0,1} for k≥3); solve by SDP branch-and-bound.
- *Assumption broken:* "the SDP optimum is in the convex hull of code-moment vectors" — the level-2 relaxation is strictly larger; integrality is the non-convex input (r10 Conj IL: L∞(ILas₂)<θ ⇒ Θ<θ).
- *Nearest prior:* r10 §3 (definition, supermultiplicativity); Round-6 proxy (371/406).
- *First test:* decide ILas₂^{B₃}(C7³) (stabilise c₁=34; branch on the 16 integer c₂'s — a fiber solve over k≥3), then the translation-only problem. Calibration: C₅ (ILas₂(C5²)=5 — perfect code); G₀/G₂₇ controls.
- *Kill:* ILas₂^{B₃}(C7³)=34 (then the n=3 separation fails); or an all-n integral θ-rate point.

### M2 [Idea] Fix the quantifiers: ILas₂ is translation-only; the "406" decision is a subclass problem
- *Claim:* the campaign sentence "ILas₂(C7³)∈{33,34} on the 406 k=3 orbit values" conflates (i) translation-only vs B₃-invariance and (ii) k=3 vs |S|≤4 (k=4: 22,248 B₃-orbits / 1.65M translation orbits).
- *First test:* state both problems explicitly; compute ILas₂^{B₃} first (feasible); only then the full translation-only problem (needs more machinery: translation-orbit variables 19,437 + 1,652,145).
- *Assumption broken:* "permutation/sign averaging is lossless for integral points" (A12: symmetry-lossless fails for ILas₂). *Kill:* an explicit B₃-averaged integral point with non-integral translation moments.

### M3 [Idea] All-d θ-ceiling from a finite copositive template
- *Claim:* at d=2,3,4 the ceiling (∗_d) is certified by a DNN certificate supported on 1–2 LP optima. Conjecture: ∀d there exist λ on ≤c LP optima with Σλ(A_a−θ^dD⁻¹) ∈ PSD+nonneg — an "all-d two-vertex θ-ceiling theorem"; the proof obligation is a uniform algebraic identity for G_d (character table) / LP dual.
- *Assumption broken:* "the θ-ceiling is only a per-d numerical fact". *Nearest prior:* CT-A DNN-θ ceiling for mixed-LM ("one cone, three ceilings"); θ-ceiling d=2,3.
- *First test:* d=5 (56 types): LP=θ⁵? DNN at iter 0? (same script, 3 lines). *Kill:* any d with (∗_d) failing (would open a candidate bound below θ^d).

## 4. Cross-pollination
- **proof_architect memo:** its obligation O5 is exactly (∗₄) at d=4 ("d=2,3 certified; d=4 open (G4 build)") — §1 above supplies the G4 build and [Numerical] certificate: O5 is now numerically closed. Its O2 (ILas₂, "diagnostic only") matches my §2 caveat: the finite decision is a subclass problem (M2), not a corridor move. Its (L_int) d=7 cliff and (E′) theorem are unrelated to §1.
- **conjecturer memo** (read in full): its W-bet "θ-ceiling holds at d=4 (.70)" is now supported [Numerical]; its "S2: first window point not a limit of a fixed-level SDP family" gains the d=4 datum; its O1 "integrality, not inequality" is exactly the ILas₂ axis — M1/M2 are the finite test of that bet. Its W9 (O(C₇)<θ, .20) is the cheapest shot; see the Stage-37 caveat below.
- **algebraic_geometer memo:** its θ-rank τ(n) / flat-extension framing overlaps only indirectly: (∗₄) settles its O5-style d=4 ceiling question for the scalar-profile family, not L₂=lim Las₂^{1/n} (its AG-1 gives L₂∈[3.2721,θ], so τ(n) growth is untouched). Its flat-extension card is the algebraisation of the same integrality obstruction as §2 — a possible language for ILas₂ (moment matrix flat = a representing measure exists).
- **combinatorics_architect memo:** its CA-3 (4-point additive energy) is the same Face-II object as the k=4 block (22,248 B₃-orbits / 1.65M translation orbits) of the n=3 Lasserre; the ILas₂ k=4 integrality condition is a concrete discrete version of the 4-point condition it calls unsealed. **probabilist memo:** the coupling-constant Λ_n(s) route is a different (non-conic) hierarchy of inequalities; no overlap with (∗₄).
- **Stage-37 Fork F-O (archive):** Round-6 W6-1 said "full indefinite-S SDP (12)-(13) untested". Not so: Stage-37 `probe_exact_sdp_o1.py` + the O_p sweep already tested $O_p(C_7)$ over ranks r=1..4, d=5..21, real/complex, PSD/indefinite, p∈[0.1,15] and **locked at 3.5=H_f^ℂ(C7)**; O_p(C5) locks at 2.5; O_p(C̄7) at 7/3. So the "cheapest live shot" is not cheap: the block-pencil (37-P1) nonconvex program is unbounded-dimension and no convex SDP formulation of (12)-(13) exists in the paper. Best pairing: representation_theorist / algebraic_geometer (nonconvex SDP) and proof_architect (exact certificate obligations).
- **number_theorist** (seeded same sitting): its 2-point (Delsarte+integral autocorrelation) ILP at n=3 is the k≤2 shadow of ILas₂; M1/M2 are the full moment lift.
- Archive checks: `archive_search.py` for ILas/Lasserre, θ-ceiling, Chvátal/flat-extension: no prior "integrality-cut Lasserre hierarchy"; the ILas₂ door is r10 only.

## 5. Files (all this dir; CPU only; no commits)
- θ-ceiling d=4: d4_build.py · d4_lp.py · d4_cert_try.py · d4_verify.py · d4_tight_solve.py · d4_final_check.py · d4_cert2_check.py · G3/N3/G4/N4/meta3/meta4/aopt4_sum · d4_cert*.npy (S,λ,P,N)
- ILas₂: probe_n3.py · il_round_probe.py · il_weights3.py · il_k3_orbits.py · il_opt_fix.py (+ outputs) · w2.npy/w3.npy · il_n3_c_proxy.npy · koforb.npy

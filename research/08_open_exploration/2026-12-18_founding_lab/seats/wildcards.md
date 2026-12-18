# WILDCARDS — new-mechanism search beyond the 30 questions

**Seat.** wildcard-scout (task-5, tree-e66fae5b61591497), 2026-12-17.
**Write scope.** this file and `checks/wildcards/` only. No other file touched.
**Corridor (entry, unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ(C₇)=3.3176672073940954.
**Honest status.** I prove no new bound. Below is one promoted candidate mechanism, one conditional
programme, and a screened graveyard. All statements labelled PROVED / CONJECTURAL / REFUTED.

---

## 0. Bottom line

- **Promoted candidate W-1: disjunctive (split) closure of the Lovász theta body.** This is a
  non-conic convex hierarchy not in QUESTIONS.md and not among the mapped SDP/SOS/copositive/
  conic families. Its target is finite-depth exponential separation: ∃k,ε>0 ∀n,
  t_k(C₇^{⊠n}) ≤ (θ−ε)^n ⇒ Θ(C₇)<θ. The smallest live falsifier is the first split closure
  of TH(C₇²): t₁(2), to be compared with θ²=11.0069157, α₂=10, and Las₂(C₇²)^{1/2}≈3.1636.
  I did not solve an SDP; no numeric claim is made.
- **Conditional programme W-2: asymptotic-spectrum-distance graph-limit pinch** (de Boer–
  Buys–Zuiddam 2024/2026). It is genuine recent theory but not yet an inequality; no H_i is
  known, and the finite-sandwich subcase was already used in Cycle 15.
- **Screened and killed/restatement:** Schur-multiplier cb norm (Cycle 29 collapse), Lorentzian
  independence polynomial (Cycle 4 refutation), finite-blocklength meta-converse (collapses
  to 3.5 in its zero-error form), matroid-Hodge/tropical-rank (no inequality found), sofic
  entropy/L² Betti/free probability (no quantitative arrow found; overlaps Q19), and the
  newly connected tensor spectrum (interval, not a new point).

---

## 1. W-1 (PROMOTED) — split / disjunctive closure of the theta body

**Field.** mixed-integer conic optimisation / disjunctive programming / integer-programming
cutting planes (not a relaxation family previously reduced to θ here).

**Formal definition (PROVED well-defined; standard objects).** For a graph G=(V,E), the
Grötschel–Lovász–Schrijver theta body is

    TH(G) = { f∈R^V : ∃ symmetric F∈R^{V×V}, f=diag(F), F_{xy}=0 ∀{x,y}∈E, R(F)⪰0 },
    R(F) = [[1, fᵀ],[f, F]],    max{1ᵀf : f∈TH(G)} = θ(G).

For n≥1 put G_n=C₇^{⊠n}, P_n^0=TH(G_n). A *split* is a pair (π,π₀) with π∈Z^{V(G_n)},
π₀∈Z and the disjunction πᵀx≤π₀ or πᵀx≥π₀+1. Define the split closure

    SC(P) = ⋂_{π,π₀} conv( (P∩{πᵀx≤π₀}) ∪ (P∩{πᵀx≥π₀+1}) ),
    P_n^{k+1} = SC(P_n^k),   t_k(n) = max{1ᵀx : x∈P_n^k},   λ_k = limsup_n t_k(n)^{1/n}.

Every feasible 0/1 stable-set vector of G_n lies in P_n^k (soundness), so α(G_n)≤t_k(n)≤t_0(n)=θ^n.
The t_k(n) are convex relaxation values (non-polyhedral, SDP-based), not spectral points.

**Exact theorem this would prove.** If ∃k≥1 with λ_k<θ(C₇), equivalently

    ∃k≥1 ∃ε>0 ∀n≥1: t_k(C₇^{⊠n}) ≤ (θ(C₇)−ε)^n,

then Θ(C₇) ≤ λ_k < θ(C₇) — the strict branch. (Dimensionless sign: an *upper* bound on a
maximum; no limit interchange is needed: α_n≤t_k(n) for all n plus limsup<θ immediately
gives Θ≤limsup.) The equality branch is not addressed by this object.

**Why it is not a restatement; prior-art screen.**
- NOT in QUESTIONS.md. Closest listed item is §A/§D (nonconvex gap, spectral gap): W-1 is a
  convex outer hierarchy, but not the Delsarte SDP, not fixed-level Lasserre, not a conic
  cone-combination family. No archive/DISCOVERY-LAB card names it.
- It is deliberately *not* the plain split/CG closure of the clique/edge LP: for the stable-set
  formulation that closure coincides with the Chvátal–Gomory closure (the object of the
  existing CG candidate); starting from the non-polyhedral TH(G) is a different object.
- FTS (`checks/wildcards/fts_audit.json`): "split closure" 2 hits (both are unrelated code
  strings), "split cut" 2 false hits, "split rank" 2 false hits, "lift-and-project" 0,
  "disjunctive" AND "stable set" 0; "theta body" AND "split" 11 hits all about other
  theta-body uses (Marton, weighted theta), none about a split closure. So: TH no archive use.
- Nearest known no-go: WALL_AUTOPSY W5 (no completeness theorem for conic families) does not
  apply; W1 (Conj L∞) is an *analogous* open question for Lasserre, not for split closures.

**Smallest falsifier / first decisive test.**
1. Smallest live objective: **compute t₁(2)** = optimum of the first split closure of TH(C₇²)
   (49 variables, 7²=49 vertex slots; symmetries D₇⋊S₂). Compare with θ²=11.0069156990,
   α₂=10, and the recorded Las₂(C₇²) rate (~3.16, value ~10.0086) / Las₃≤10.000025.
   - a drop below θ² is a finite beat (not yet an all-n proof);
   - **t₁(2)=θ²** kills the first level's first test (but not the mechanism for k≥2);
   - the clean kill is a proof that t_k(n)=θ^n for all k,n (the L∞-style obstruction).
2. Cheapest structural sub-test: use only the splits x_v∈{0,1} for one vertex v (fix v by
   vertex-transitivity) and optimise the two branches of TH(C₇²). If even the variable split
   does not lower t₀, the first disjunction is blind; if it lowers, one has a concrete
   disjunctive cut to inspect and try to tensor across n.
3. Soundness check: any computed t_k(C₅²)<5=α₅₂ is an implementation error (a valid relaxation
   cannot go below α); any t_k(C₇)>θ would be impossible (already t₀=θ).

**Behaviour on the calibration graphs.**

| graph | t₀=θ | α | required/sound behaviour | status of W-1 here |
|---|---:|---:|---|---|
| C₅ | √5=2.23607 | 2 | t_k≥2; odd-cycle/CG cut should reach 2 after one round | finite check |
| C₅² | 5 | 5 | t_k=5 for all k (θ=α: no strict gap possible) | cannot over-kill |
| C₇ | θ=3.31767 | 3 | t₀=θ; one split should at best reach 3 | first small check |
| C₇² | 11.0069157 | 10 | target: t₁(2)<θ²; no sound relaxation below 10 | **smallest live falsifier** |
| G₂₇ | θ=9 | 6 | Θ≤7 by Haemers; sound t_k≥6. Blind if t_k=9; strong if t_k≤7 | positive-control test |

*No numeric bucket for t_k is claimed anywhere; the table is the calibration specification.*

**Status.** CONJECTURAL / IDEA. Why plausible: adding integrality-type disjunctions to the
strongest one-round convex body is the canonical integer-programming way to beat an LP/SDP
bound; it is exactly where no θ-tight theorem is known. Why it can fail: fixed-depth split
closures may have rate θ (an L∞-type wall), splitting over exponentially many directions has
no known product/tensor composition law, and t₁(2) may simply equal θ². No claim of novelty
beyond the archive search below.

---

## 2. W-2 (CONDITIONAL PROGRAMME) — asymptotic-spectrum-distance pinch

**Field.** Asymptotic spectrum theory / metric graph limits (de Boer–Buys–Zuiddam,
arXiv:2404.16763v2, 2026).

**Formal definition (from the papers/paper).** Let X be the graph asymptotic spectrum. For graphs G,H
    d(G,H) = sup_{F∈X} |F(G)−F(H)|.
By Lemma 2.8 of the papers/paper, d(G,H)≤a/b is equivalent to the two explicit cohomomorphism
sandwiches E_b⊠G ≲ (E_b⊠H)⊔E_a and E_b⊠H ≲ (E_b⊠G)⊔E_a. Lemma 2.7: G_i→H in d ⇒ Θ(G_i)→Θ(H).

**Exact theorem it would prove.** If we construct explicit finite graphs H_i and numbers ε_i→0
with d(C₇,H_i)≤ε_i, then Θ(C₇)=lim Θ(H_i) (when the limits are known), or from certified
upper/lower bounds u_i,l_i with |u_i−l_i|→0 we get Θ(C₇)=lim u_i=lim l_i. In particular, if
u_i<θ−δ finally, Θ(C₇)<θ; if l_i→θ, Θ(C₇)=θ. Quantifiers: ∃(H_i),∃(ε_i→0): d(C₇,H_i)≤ε_i.

**Why conditional.** This is a framework, not an inequality: no H_i with usable exact capacity
is known. Cycle 15 only produced finite cohomomorphism sandwiches (e.g.
C₇^{⊠2}≤C₅^{⊠2}⊠K̄₃), which is lower/upper bound bookkeeping, not a limit sequence. Archive FTS
"asymptotic spectrum distance": 29 hits, all theory summaries or these finite sandwiches.
Not in QUESTIONS.md. I do not count it as an independent bound-producing mechanism.

**Smallest falsifier.** For any proposed H_i with claimed ε_i: evaluate a known spectral point.
Every candidate must satisfy |θ(C₇)−θ(H_i)|≤ε_i and |H_f(C₇)−H_f(H_i)|≤ε_i (H_f=3.5 all fields;
fractional clique cover ≤3.5 etc.). For example d(C₇,C₅)≥|θ(C₇)−√5|=1.0816 absolutely (so the
log-scale sandwich constant 0.549 of Cycle 15 must not be confused with this absolute d),
d(C₇,C₇²)≥|θ−θ²|=7.689, and d(C₇,G₂₇)≥5.682 from |θ(C₇)−θ(G₂₇)|. A proposed sequence must
beat all of these.

**Behaviour on the known graphs.** C₅ is self (d=0) with Θ=√5; C₇ is the target; C₇² is the
first tensor target; G₂₇ has θ−Θ gap ≥2, so any d-approximation of it must preserve that gap
(a useful stress test for any claimed sandwich). No numeric H_i is produced here.

---

## 3. Screened and killed / restatements (not promoted)

- **Finite-blocklength / hypothesis-testing meta-converse (NOT in QUESTIONS; 0 archive hits).**
  Field: Polyanskiy–Poor–Verdú finite-blocklength converse. Realise C₇ as the confusability
  graph of the edge-incidence channel on Z₇ (outputs y∈Z₇, W(y|x)=1/2 if y∈{x−1,x}). For any
  zero-error code C, its output supports (of size 2ⁿ) are pairwise disjoint. Then with uniform
  input/output Q the ε=0 meta-converse gives M·2ⁿ/7ⁿ≤1, i.e. M≤(7/2)ⁿ — exactly 3.5ⁿ, not θ.
  (EXACT small check: the 10-word C₇² witness has disjoint supports, union 40≤49; see
  calibration_wildcards.json.) The Rényi/information-radius form at order 0 is Dalai's
  representation of θ (arXiv:1301.6339): θ, not below θ. This is a clean restatement/kill,
  not a new bound. `checks/wildcards/fts_audit.json`: "finite blocklength" 0, "meta-converse" 1
  (only a script docstring).
- **Completely bounded Schur-multiplier / Haagerup norm (Cycle 29).** The natural cb/Schur
  fitting parameter has already been computed and collapses (Thm B29.1: Schur cb norm=1 on
  J/I; the non-Hermitian cb and Haagerup norms collapse to the standard Lovász/θ values).
  FTS "Schur multiplier norm" 0, "completely bounded" AND "Schur" 5 hits = the Cycle-29 work.
- **Lorentzian / Hodge-theoretic independence polynomial.** Already refuted in Cycle 4 (the
  homogenized independence polynomial is non-Lorentzian on C5, C7, C7bar at 1). FTS 9 hits.
  Not reopened.
- **Matroid Hodge / Chow ring / Bergman fan / valuated matroid; tropical rank.** Zero relevant
  archive hits ("Chow ring", "Bergman fan", "valuated matroid", "matroid Hodge" all 0).
  I found no inequality turning any of these into an upper bound on α; tropical rank is not
  known submultiplicative here and its literature (tropical curves) is unrelated. Left as a
  genuine blank but not a mechanism.
- **Sofic entropy / mean dimension / L² Betti / free probability.** "sofic entropy" 0, "L2
  Betti" 0, "free probability" only generic/plan mentions. No quantitative arrow to α was
  found; the natural limit-object version overlaps Q19/Q30. Not promoted.
- **Connectedness/contractibility of asymptotic spectra (Vrana–Zuiddam arXiv:2611.34664).**
  This is an interval theorem: {F(C₇):F∈X} is a closed interval; it gives no new point value
  and is an equality-branch structural result only. Verified from abstract; archive has only
  related mentions. Not a mechanism.
- **Rényi point continuum (Mghirbi–Douglas arXiv:2610.20775).** Already audited in the repo:
  θ_α≥θ for every α; on C₅ fills [√5,5/2]. No sub-θ point for C₇. Killed as a new-point hope.
- **Deliberately not revisited (sealed/previous candidate list):** Lovász/Schrijver θ,
  fractional Haemers/projective rank, Delsarte LP/type LP, fixed-level Lasserre,
  θ-ceiling/DNN/copositive, matrix-valued Delsarte and tracial NC (other seats), entropy/
  SDPI/difference entropy (other seat), auxiliary gadgets/complement sacrifice (other seat),
  theta stability/rounding (other seat), and all items of QUESTIONS.md.

---

## 4. Search and verification audit

- **Archive.** Direct SQLite FTS on `memory/ARCHIVE_INDEX.sqlite` (92,406 chunks), script
  `checks/wildcards/fts_audit.py` → `fts_audit.json`; full query/hit/sample table there.
  Query terms included: split closure/cut/rank; lift-and-project; theta body AND split;
  disjunctive AND stable set; asymptotic spectrum distance; finite blocklength; meta-converse;
  sofic entropy; mean dimension; L2 Betti; Schur multiplier norm; completely bounded AND Schur;
  operator space AND independence number; Haagerup; Lorentzian AND independence polynomial;
  Chow ring; Bergman fan; valuated matroid; matroid Hodge; Terwilliger; representation
  stability; invariant theory AND stable; operad; free probability; discrete Ricci; Bakry;
  Ingleton; linear rank inequalities; polynomial method AND multiplicity; higher order Fourier.
  I also ran the earlier term screen (Brascamp, Keller, cube packing, matroid, matching
  polynomial, Tutte, Potts, etc.) and read the relevant field-scout screens/cards; hits above
  were inspected, not counted as novelty.
- **Web (accessed 2026-12-17).** arXiv:2404.16763v2 (de Boer–Buys–Zuiddam, asymptotic
  spectrum distance: Definition 2.4, Lemma 2.7, Lemma 2.8, §3 fraction graphs);
  arXiv:1301.6339 (Dalai, theta/Rényi sphere-packing); arXiv:2611.34664 (Vrana–Zuiddam,
  tensor spectrum connected); arXiv:2612.24294 (finite-blocklength pattern papers/paper, no C₇
  bound); arXiv:2610.20775 (Rényi points); arXiv:2206.03929 (exact theta-body definition).
  Also checked standard split-closure facts (Cook–Kannan–Schrijver; split=CG on stable-set
  edge formulation) and recent arXiv listings for new C₇ upper bounds: none found beyond θ.
- **Local checks.** `checks/wildcards/verify_wildcards.py` (stdlib exact arithmetic):
  exhaustive α(C₅)=2, α(C₇)=3; locally rechecked the 10-word C₇² independent witness from the
  gadget registry; θ(C₇) cubic residual 0.0 at float; θ(C₇²)=11.006915699; θ(C₇bar)=7/θ;
  W32.3 lower window 2.109916264; G₂₇ record θ=9, α=6, Haemers 7; meta-channel support check
  10·4=40≤49. Outputs in `calibration_wildcards.json`. No new numeric bound is claimed; no
  SDP was solved here.

**Bottom line for the whiteboard.** W-1 is the one new all-n candidate I would put on the
board; its first executable question is t₁(C₇²). Everything else in this seat's search is
either a reformulation or already killed.

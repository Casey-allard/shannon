# Blackboard — Dual / Algebra lens, Round 1 (upper bounds on Θ(C₇))

Theorist lens: upper bounds; prove Θ(C₇) < ϑ(C₇) = 3.3176672073940954 with a new mechanism, or prove a new, sharp barrier.
Scripts: `blackboard/dual_algebra/` (`cat_table.py`, `verify_alpha_highs.py`, `cubature_n2.py`). CPU only, scratch left empty.

Notation. ϑ₇ = ϑ(C₇) = 3.3176672, ϑ̄₇ = ϑ(C̄₇) = 7/ϑ₇ = 2.1099163, Δ = the asymptotic spectrum of graphs (Zuiddam): monotone under cohomomorphism, ⊠-multiplicative, ⊔-additive, normalized. **Z** = Zuiddam's duality Θ(X) = min_{φ∈Δ} φ(X). Δ is compact (closed subset of Π_X [α(X), |V(X)|]).

---

## 0. Verdict in five lines

1. **[PROVED] Theorem DA-1 (catalytic characterization).** For any graphs G, H: Θ_cat(G;H) := lim_q Θ(G ⊠ H^{⊠q}) / Θ(H)^q exists. It is non-decreasing in q, and it equals min{φ(G) : φ ∈ Δ, φ(H) = Θ(H)}. Two special cases:
   - H = C̄₇ gives the complement-sacrifice lock (`ComplementDuality.lean`).
   - H = C₅ gives exactly the W32.3 window.
   So **the W32.3 window is non-empty ⟺ Θ_cat(C₇; C₅) < ϑ₇.** This is a statement about a *primal* catalytic capacity.
2. **[PROVED] Barrier DA-2.** Take any f (spectral or not) that is ⊠-submultiplicative on C₇^p ⊠ C₅^q, has f ≥ α there, and satisfies f(C₅) = √5. Then f(C₇) ≥ (α(C₇^p⊠C₅^q)/5^{q/2})^{1/p}. Over spectral points this is sharp (equality in the limit).
3. **[OBSERVATION, calibration bug]** The only known graph with Θ < ϑ is G₂₇, and its only known beater is H_f with H_f(C₅) = 5/2. It is maximally *non*-C₅-tight. Θ_cat(G₂₇; C₅) < 9 is open. So the C₅-tight assumption built into W32.3 has **no positive control**. The search should allow φ(C₅) ∈ (√5, 5/2].
4. **[PROVED + NUMERIC] Avenue (A), circulant branch over ℂ = signed cubature.**
   - A rule with positive weights needs ≥ ϑ̄₇ⁿ nodes. This is a Delsarte argument.
   - Any rule needs ≥ 2ⁿ+1 nodes.
   - Exhaustive search at n=2 finds that **no signed rule with ≤ 6 nodes exists**, so N₂ = 7. There are 6094 seven-node rules containing node 0, most of them signed, but none beats the 7-node subgroup rule.
5. **Decisive next computations:** see §7.
   - (D1) The C₅-catalytic ladder α(C₇^p ⊠ C₅^{2m}) for p ≤ 3, m ≤ 3. Any per-copy rate above 3.25884 proves a new theorem.
   - (D2) Signed cubatures at n = 3 with N ≤ 20 nodes.

---

## 1. The obstruction stack, re-derived

**(S1) Complement lock** [PROVED, archive `ComplementDuality.lean`; re-derived].
- Let f be ⊠-submultiplicative on the pair (C₇, C̄₇) with f(C₇ ⊠ C̄₇) ≥ α(C₇⊠C̄₇) ≥ 7. The diagonal is independent, so f(C₇)·f(C̄₇) ≥ 7.
- This holds for *regularized non-multiplicative* bounds f̃ = lim f(Gⁿ)^{1/n} whenever f is submultiplicative and f ≥ α. Then f̃ is again submultiplicative and f̃ ≥ Θ ≥ α.
- This answers goal 2(a). A non-multiplicative but submultiplicative bound gains nothing structurally: it obeys the same lock.
- *Corollary (sandwich rigidity, 2 lines).* If α ≤ f ≤ ϑ on {G, Ḡ}, G is vertex-transitive, and f(G⊠Ḡ) ≤ f(G)f(Ḡ), then f(G) = ϑ(G).
  - So every refinement of ϑ that is submultiplicative is ϑ itself on vertex-transitive graphs.
  - The only refinements of ϑ that escape are *super*multiplicative ones (Las_k, ϑ′; archive Thm W30.1). For these, regularization needs growing level (sealed at fixed level).

**(S2) Rank lock** [archive `StructuralBounds.lean` + Thm 34-T2.2]. H_f^D(C_{2k+1}) = k+½ = χ̄_f, and H_f^D(C̄_{2k+1}) = (2k+1)/k, for every field and every division ring D.

**(S3) Segment lock** [archive Thm 34-T2.1/2.2].
- On the coordinates (ln φ(C₅), ln φ(C̄₇), ln φ(C₇)), every known point lies on the segment from ϑ to χ̄_f: (ln√5, ln ϑ̄₇, ln ϑ₇) — (ln 2.5, ln 7/3, ln 3.5).
- The ratio ρ(C̄₇/C₅) = ln φ(C̄₇)/ln φ(C₅) is 0.927836 for ϑ and 0.924704 for χ̄_f.

**The exact hidden assumption, stated as one sentence.**
- Every sealed family is either:
  - tight on a catalyst H for which Θ_cat(C₇; H) ≥ ϑ₇ is provable (H = C̄₇: the ϑ-like and conic families sit at ≤ ϑ̄₇ = Θ-type tightness on C̄₇); or
  - "volumetric" on circular graphs, i.e. φ(K_r) = r (all rank / valuation / clique-cover families).
- Theorem DA-1 shows that W32.3 asks the same question for the next catalyst, C₅. Whether C₅ is a "ϑ-forcing catalyst" is open.

---

## 2. Theorem DA-1 — catalytic characterization  [PROVED]

**Theorem DA-1.** Let G, H be graphs and t_H := Θ(H). Define T_q := Θ(G ⊠ H^{⊠q}) / t_H^q.
- (i) T_q = min_{φ∈Δ} φ(G)·(φ(H)/t_H)^q.
- (ii) T_q is non-decreasing in q and bounded by min_{φ(H)=t_H} φ(G).
- (iii) lim_q T_q = Θ_cat(G;H) := min{φ(G) : φ ∈ Δ, φ(H) = t_H}. The minimum is attained.

*Proof.*
- (i) This is Z applied to X = G ⊠ H^{⊠q}, together with multiplicativity.
- (ii) Every φ has φ(H) ≥ t_H, so each term is non-decreasing in q. At least one H-tight φ exists, because Z's minimum is attained; it bounds every T_q.
- (iii) Let φ_q attain T_q. Then (φ_q(H)/t_H)^q ≤ T_q/φ_q(G) ≤ ϑ(G)/1, so φ_q(H) → t_H. By compactness of Δ, a subnet converges to some φ* with φ*(H) = t_H and φ*(G) ≤ lim T_q. The reverse inequality is (ii). ∎

**Corollaries.**
- **(a) W32.3 is a capacity question.** The W32.3 window {φ : φ(C₅)=√5, φ(C₇) < ϑ₇} is non-empty ⟺ Θ_cat(C₇;C₅) < ϑ₇.
  - Moreover Θ(C₇) ≤ Θ_cat(C₇;C₅) ≤ ϑ₇.
  - If Θ(C₇) < Θ_cat(C₇;C₅), then the spectral point that minimizes at C₇ is *not* C₅-tight.
- **(b) The complement lock is the case H = C̄₇.**
  - Θ_cat(C₇;C̄₇) = min{φ(C₇) : φ(C̄₇)=Θ(C̄₇)} ≥ 7/Θ(C̄₇) ≥ ϑ₇.
  - Primal witness: α(C₇ ⊠ C̄₇^{⊠q}) ≥ 7·α(C̄₇^{⊠(q−1)}).
  - Both W32.3 and ComplementDuality are thus one theorem, applied with two catalysts. The complement catalyst *provably* forces ϑ; the C₅ catalyst is undecided.
- **(c) Positive control.**
  - Θ_cat(G₂₇; S₂₇) ≥ 27/Θ(S₂₇) = 9. Hence no Schläfli-tight point beats ϑ on G₂₇. Consistent with H_f(S₂₇) ≥ 27/7 > 3: Haemers sacrifices the complement by exactly its gain, 9/7.
  - Θ_cat(G₂₇; C₅) ∈ [Θ(G₂₇), 9] is **open**. Known finite data push it nowhere near below 9:
    - α(C₅⊠G₂₇) = 13 gives 5.81;
    - α(C₅²⊠G₂₇) ≤ 32 (archive Krein) means catalysis at q=2 gives per-copy ≤ 6.4 < 7.
  - Hence **no graph is known to have a C₅-tight spectral point below ϑ**.
- **(d) Trivial catalysts.** H = K̄_m gives Θ_cat = Θ (every point is tight). H = C₅, G = C₅ gives √5 (Gate G1 consistent).

Prior-art check:
- `archive_search` for "catalytic capacity min over spectral points tight on catalyst", "Theta(G boxtimes H^q) divided Theta(H)^q", "catalytic C_5" and "C_5-tight spectral point unique".
- Hits found:
  - catalytic *upper* functionals Φ̂(G) = inf_H Φ(G⊠H)/Φ(H) (stage30 Beat 1, catalytic blow-up seal; W30.1 amortization no-go; catalytic minrank ≥ 3.5);
  - catalytic *primal records* (α(C₇²⊠C₅) ≥ 23, α(C₅⊠C₇⁴) ≥ 236).
- None identifies W32.3 with a catalytic capacity, or the complement lock with the C̄₇-catalyst case.
- What killed the closest prior item (catalytic Φ̂): it is ≥ 7/Φ(C̄₇), i.e. it was tight on the wrong catalyst. DA-1 instead *classifies* which catalyst forces ϑ.

---

## 3. Barrier DA-2 for the C₅-tight class, and the catalytic table

**Barrier DA-2** [PROVED, 1 line].
- Suppose f is ⊠-submultiplicative on {C₇, C₅, C₇^p⊠C₅^q}, f ≥ α on C₇^p⊠C₅^q, and f(C₅) = √5.
- Then f(C₇)^p · 5^{q/2} ≥ α(C₇^p ⊠ C₅^q).
- By DA-1, sup over (p,q) of the right-hand side (with Θ in place of α) equals Θ_cat(C₇;C₅). So the barrier is sharp.

**Catalytic table** [NUMERIC]
- Method: CP-SAT (`cat_table.py`, box-clique cuts, independence of every witness re-verified).
- The exact cases were re-checked independently with HiGHS edge-MILP (`verify_alpha_highs.py`, zero shared code). It confirms 7, 15 and 23.

| p | q | α(C₇^p ⊠ C₅^q) | ϑ cap | C₅-tight lower bound on φ(C₇) |
|---|---|---|---|---|
| 1 | 1 | **7** (OPT, ×2 solvers) | 7.419 | 3.13050 |
| 2 | 1 | **23** (OPT, ×2 solvers; matches archive) | 24.612 | 3.20717 |
| 1 | 2 | **15** (OPT, ×2 solvers) | 16.588 | **3.00000**: zero one-shot gain |
| 1 | 3 | [35, 47] (240 s) | 37.093 | ≥ 3.13050 |
| 2 | 2 | [50, 72] (240 s) | 55.035 | ≥ 3.16228 |
| archive | | α(C₅⊠C₇³) ≥ 74, α(C₅⊠C₇⁴) ≥ 236 | | 3.2111, 3.2052 |

Reading of the table:
- **[NUMERIC]** α(C₇ ⊠ C₅²) = 15 = α(C₇)·α(C₅²) exactly. A ϑ-perfect C₅² catalyst gives a single C₇ copy **no** gain at all (ϑ allows 16).
- All per-copy C₅-tight rates so far are below 3.25884. So DA-2 does not yet beat the trivial Θ lower bound.
- To beat C23 one needs catalytic codes at ≥ 98.2 % of ϑ, e.g. α(C₇²⊠C₅²) ≥ 54 (ϑ allows 55).

---

## 4. Unconditional target region (W32.3 without the C₅-tightness assumption)

A sub-ϑ point φ, written (a,b,c) = (φ(C₇), φ(C̄₇), φ(C₅)), must satisfy:
- b > 7/a > ϑ̄₇;
- b ≤ min(c, 7/3);
- c ∈ [√5, 5/2];
- a ≥ c (C₅ ≤ C₇, since C₅ ⊂ C̄₇).

By §2(c), the evidence-free part is the face c = √5. The region the positive control actually populates is **c > √5**: Haemers on G₂₇ has c = 5/2.

**[CONJECTURE R, "ϑ is C₅-rigid"].** ϑ is the only spectral point with φ(C₅) = √5. Equivalently, Θ_cat(G;C₅) = ϑ(G) for all G.
- If true, the W32.3 window is empty, and any proof of Θ(C₇)<ϑ₇ must use a point with φ(C₅) > √5.
- Sanity checks:
  - true for every known point (S3);
  - consistent with the two-sided smooth-deformation result (archive Thm 34-T2.1(3): δ_{C₅} = 0).

**Recommended change to the calibration quartet.**
- Replace "Φ(C₅) = √5" in the W32.3 gate with the soundness requirement Φ(C₅) ≥ √5.
- Report the *C₅-defect* ln Φ(C₅) − ln √5.
- Its target band for a sub-ϑ candidate is (0, ln 2.5 − ln √5] = (0, 0.1116], with b ∈ (7/a, min(c, 7/3)].
- A candidate that is C₅-tight is betting on ¬R. It must first show Θ_cat(G₂₇;C₅) < 9 on the positive control.

---

## 5. Torus / circular profile (goal 2b)  [PROVED, verified]

- C₇ = K_{7/2}, and **C̄₇ ≅ K_{7/3}** (via x ↦ 3x). More generally, C̄_{2k+1} ≅ K_{(2k+1)/k} (verified for k = 3, 4 in `cat_table.py`).
- Every question here is therefore about the profile g_φ(r) = φ(K_r) on box-tori (ℝ/rℤ)ⁿ.
  - The diagonal gives the complementary-pair law g(2+1/k)·g(k+½) ≥ 2k+1, with equality for ϑ.
  - W32.3 is the statement g(7/3) ∈ (ϑ̄₇, g(5/2)].
- Archive overlap: the archive's W32.3(a) / W32.5 already use g_φ(r). New here are only the explicit complementary-pair law and its reading through DA-1:
  - the catalyst K_{5/2} = C₅ is the "torus of side 2.5";
  - Θ_cat(K_{7/2}; K_{5/2}) asks whether a 2.5-torus factor can absorb the frustration of the 3.5-torus.
- **(b) as posed (measure / rearrangement / EPI on the torus).**
  - Any inequality that sees only volumes of unions of boxes is χ̄_f-type: g(r) = r. It is volumetric and therefore rank-locked (S2).
  - Any inequality tight on the 2.5-torus at √5 is C₅-tight and falls under DA-1(a).
  - So the torus programme splits exactly along R. No torus inequality can be both volumetric and below ϑ.

---

## 6. Avenue (A), circulant branch over ℂ, as a signed cubature  [PROVED + NUMERIC]

**Proposition DA-3.**
- Take a circulant fitting matrix of C̄₇^{*n}, i.e. M_{xy} = m(x−y) with m(0)≠0 and m = 0 on Q* = {−1,0,1}ⁿ∖0. Its ℂ-rank is |supp m̂|.
- So the circulant minrank N_n equals the minimum number of nodes of a complex-weight cubature on μ₇ⁿ that is exact for zˣ, x ∈ Q.
- Equivalently, N_n = min{N : I_{2ⁿ} ∈ span_ℝ{e_k e_k^*}}, where e_k = ⊗_i (1, ω^{k_i}). (Real weights suffice by conjugation symmetry.)

Bounds:
- (i) **N_n ≥ 2ⁿ+1.** With N = 2ⁿ, D = (V^*V)^{-1} must be diagonal, so the e_k must be pairwise orthogonal. But ⟨e_j,e_k⟩ = Π(1+ω^{d_i}) ≠ 0 because 7 is odd.
- (ii) **Positive weights force N ≥ ϑ̄₇ⁿ.**
  - Put B_{xy} = m(x−y)/7ⁿ. It is PSD with eigenvalues h_k, has trace 1, and vanishes on the edges of C₇^{⊠n}.
  - So 7ⁿh₀ = ⟨J,B⟩ ≤ ϑ₇ⁿ. Translating by a character makes h₀ = max_k h_k ≥ 1/N.
- (iii) Subgroup rules give N_n ≤ 7ⁿ/α_lin(C₇^{⊠n}), and N_{a+b} ≤ N_a N_b.

**Why this matters.**
- If N_n < ϑ̄₇ⁿ for any n, then lim H_f^ℂ(C̄₇^{*n})^{1/n} < ϑ̄₇. Here OR-submultiplicativity holds via the identity cohomomorphism G*H → G⊠H. Then Ψ^ℂ(C₇) > ϑ₇ and avenue (A) over ℂ is dead, as char 2 is.
- By (ii), killing it requires genuinely *signed* cancellation.

**Exhaustive n=2** [NUMERIC] (`cubature_n2.py`; all node sets containing 0, i.e. up to translation symmetry; batched least squares, tolerance 1e-8):
- there is **no exact rule with N ≤ 6**;
- at N = 7 there are **6094** exact rules containing 0. Most are signed and not subgroups, e.g. nodes {(0,0),(0,1),(0,2),(1,0),(2,3),(5,5),(6,1)} with weights (−0.134, −0.677, 0.242, 0.543, 0.242, 0.242, 0.543).
- Hence **N₂ = 7** (rate √7 = 2.646 ≫ ϑ̄₇ = 2.110). Signed complex weights buy many new 7-node rules, but **zero** saving over the positive subgroup rule (L = ⟨(1,2)⟩, Z = L^⊥).
- This is consistent with the archive's char-0 rigidity data (C₅^{*3}: 15; C₅^{*4}: 25 = ϑ⁴).

---

## 7. Decisive next computations

**(D1) C₅-catalytic ladder** (directly settles or sharpens W32.3).
- Compute α(C₇^p ⊠ C₅^{2m}) for (p,m) ∈ {(2,1),(1,2),(3,1),(2,2)}.
  - Exact or certified-UB CP-SAT, seeded from C₅^{2m} perfect codes × C₇^p records.
  - Use the reduction: in C₇ ⊠ X, an independent set is 7 sets S_c ⊂ X with each S_c ∪ S_{c+1} independent.
- Threshold: any per-copy rate (α/5^m)^{1/p} > 3.25884 proves a **new theorem**: *every C₅-tight ⊠-submultiplicative bound is > C23*, and Θ_cat(C₇;C₅) > C23.
  - p=1 needs α(C₇⊠C₅⁴) = 82 (ϑ cap 82.94);
  - p=2, m=1 needs ≥ 54 / 55.
- A flat ladder near 3.0–3.2 is evidence that the W32.3 window is non-empty, i.e. ¬R.

**(D2) Signed cubature, n=3.**
- Search node sets in ℤ₇³ (symmetry: translations × signed permutations) for exact rules with N ≤ 20. The product rule has N = 21.
- Use the Gram criterion G D G = G, with D diagonal, as a fast filter.
- If N₃ = 21 (no saving again), the circulant branch of (A) is "multiplicatively rigid" over ℂ, and (A)'s fate is decided by non-circulant matrices only.
- N₃ ≤ 9 < ϑ̄₇³ = 9.39 would kill (A) over ℂ. But (i) forces N₃ ≥ 9, and the n=2 rigidity makes this very unlikely.

**(D3) Positive-control catalytic test.** Θ_cat(G₂₇;C₅) < 9? Lower-bound catalytic codes α(G₂₇ ⊠ C₅^{2m})/5^m.
- Values > 7 would show C₅-catalysis lifts G₂₇ above its Haemers bound. That is evidence for R.

---

## 8. Calibration quartet

- **W32.3:**
  - DA-1(a) *is* W32.3, recast;
  - DA-1(b) reproduces ComplementDuality;
  - §4 flags that W32.3's C₅-tight premise has no positive control.
- **G1:** DA-1(d) gives Θ_cat(C₅;C₅) = √5. All tables respect α(C₅^{2m}) = 5^m.
- **G0 / A38-3:** not applicable. No upper-bound mechanism is claimed below ϑ; all α values are exact `{0,1}` certificates, verified twice.
- **G₂₇:** DA-1(c) gives Θ_cat(G₂₇;S₂₇) ≥ 9 (Haemers is consistently not S₂₇-tight); Θ_cat(G₂₇;C₅) is open.
- **No claim of Θ(C₇) < ϑ₇ is made.**

# Round 3, dual prover: can the letter route beat 367.549380? The view from the upper side

**Scripts** are in `r3_dual/`:
- `d*` are the computations;
- `v*` are standalone verifiers that share no code with the `d*` scripts.

Every run used CPU only, `-B -W error`, and at most 8 threads. `scratch/` is empty and no binaries were built.

**Tags.**
- [PROVED] means the proof is written here in full.
- [VERIFIED] means re-checked by an independent script, with exact rational certificates where stated.
- [NUMERIC] means a solver output that is not certified.
- [CONJECTURE] means a conjecture.

**Prior-art queries** (`archive_search.py`):
- "weighted pentagon fourth power alpha"
- "alpha_w Q^4 baseR5 core"
- "fractional Haemers weighted blow-up"
- "Vrana family spectral points"
- "pendant additivity spectral point"
- "Schrijver theta prime weighted"
- "weighted C5 Shannon capacity equals theta"
- "blow-up of C5 capacity Lovasz"
- "merged pentagon 367.5886"

What the archive has:
- The unweighted odd-cycle value H_f(C_{2k+1}) = k + ½ (`StructuralBounds.lean`, `fracHaemers_oddCycle`).
- Track H's integral bound minrk(G₆₇₈) ≥ 336.
- The merged pentagon C₅[359,19,8,8,348], appearing only as a primal object (Stage 36 "B1", port_capacity round 2).

Port_capacity round 2 says "fractional Haemers is untested" for pendant-additivity. Track H calls H_f(G₆₇₈) "the only remaining spectral point that could certify ≤ 335.5485". §1 settles both. §2 is new.

---

## 0. Verdict

1. **[PROVED + VERIFIED] Theorem D1: Haemers-type bounds are dead on the whole letter route, over every field.**
   - For every field F, H_f^F equals the fractional clique cover number on every object of the route:

     | Object | H_f^F |
     |---|---|
     | Q | 49 |
     | H₆ | 371 = 322 + 49 |
     | R | 339 |
     | P* (defined in item 2) | 371 |
     | Every weighted pentagon C₅[q] | max(α_w(q), \|q\|/2) |
     | **G₆₇₈** | **339** |
     | **G₇₁₀** | **371** |
| G₇₁₂ (Track M, §7) | ∈ [371, 372] |

   - Hence minrk_F(G₆₇₈) = 339 exactly, over every field. Track H's open item is closed negatively, and its theorem transfers to the quotient in strengthened form.
   - Like ϑ, H_f is exactly pendant-additive on H₆ (371 = 322 + 49). **Both known families of spectral points are blind to pendant mixing.**
2. **[PROVED + VERIFIED] Theorem D2 (pentagon sandwich).** Let P* = C₅[359,19,8,8,348], i.e. N merged into D. Then
   **Θ_w(P\*) ≤ Θ_w(H₆) ≤ 322 + Θ_w(Q)**, and ϑ_w(P*) ∈ [367.5885373, 367.5893002] (exact rational certificates).
   - **(a)** Sealing the letter route, i.e. proving Θ_w(H₆) ≤ 367.549380, is *at least as hard as* proving that an explicit weighted 5-cycle has **Θ < ϑ**, with absolute margin ≥ 0.039157.
     - No known spectral point does that: H_f(P*) = 371 by D1.
     - Sealing also needs strict pendant sub-additivity of at least 0.156, because Θ_w(Q) ≥ √2089.
   - **(b) Conditional lower bound.** If Θ_w = ϑ_w for the single weighted pentagon P*, then **Θ(C₇) ≥ 3.2589102 > C23**.
     - The same holds for G₇₁₀ through P_R = C₅[327,316,8,8,19] ≤ R[w] ≤ G₆₇₈. That gives Θ(C₇) ≥ 3.2589134.
   - So, from the upper side, the letter route (and P1 over G₇₁₀) is **exactly as open as the weighted-pentagon capacity problem**.
3. **[NUMERIC, partly PROVED] α_w(Q⁴) is not closed.**
   - Certified: 4,363,921 ≤ α_w(Q⁴) ≤ ⌊ϑ_w(Q)⁴⌋ ≤ 4,406,924.
   - CP-SAT (30 min, clique + fiber cuts) finds nothing above 2089², and its bound stays at ≈ 4.77M, above ϑ⁴.
   - The natural SDP lifts are blind:
     - ϑ′ = ϑ at m = 2 and m = 3;
     - TH + Q-fiber cuts + lifted fiber cuts still equals ϑ² = 2099.27 at m = 2, against α = 2089.
   - **[PROVED]** α_w(H₆⁴) ≤ Z₄ ≤ **18,185,534,140**, down from 18,233,657,876. So α_w(H₆⁴)^{1/4} ∈ [367.223736, 367.224388].
4. **Item 3 (top relation → asymptotic bound).**
   - By D2, any asymptotic upper bound at or below 367.5494, whether LP, flag-algebra or anything else, specialises to a sub-ϑ theorem for the weighted pentagon P*. This is because every code of P* is a code of H₆.
   - No such bound was found. The ε < 0.3418% deficit statement was not proved either.

---

## 1. Theorem D1: fractional Haemers equals the fractional clique cover on the route

### Lemma (subspace intersection) [PROVED]

**Setup.**
- G[q] is the blow-up of G in which vertex v becomes an independent set of q_v copies.
- Take an (s,d)-representation over a field F: matrices A_x (s×d) and B_x (d×s) with A_xB_x invertible, and A_xB_y = 0 for distinct non-adjacent x, y.
- Let W_v be the sum of the column spaces of B_x over the copies x of v. Then dim W_v = s·q_v.

**Claims.**
- **(i)** If I is independent in G, then {W_v : v ∈ I} is a direct sum. This is the Lean lemma `fracHaemers_sup_finrank_of_indepSet`.
- **(ii)** If u ∉ I, then W_u ∩ ⊕_{v∈I} W_v ⊆ ⊕_{v∈I∩N(u)} W_v.

**Proof of (ii).**
1. Write y = Σ_{copies c} y_c = Σ_{v∈I} Σ_{c′} B_{v,c′}z_{v,c′}.
2. Take v ∈ I∖N(u) and apply A_{v,c′}:
   - y is killed, because v is distinct from u and non-adjacent to it, and the copies of a vertex are independent;
   - every other I-term is killed, because I is independent and the copies are independent.
3. So A_{v,c′}B_{v,c′}z_{v,c′} = 0, hence z_{v,c′} = 0. ∎

**Corollary.** Put x_{uw} := dim(W_u ∩ W_w)/s for edges uw, and t := d/s. Then:
- t ≥ q_u + q(I) − x_{uw} for every independent I with I ∩ N(u) = {w};
- Σ_{u∈K} x_{uw} ≤ q_w for every independent K ⊆ N(w). Indeed, the spaces W_u∩W_w for u ∈ K form a direct sum inside W_w, by (i).

### Two-line certificate [PROVED]

Let a be a vertex with two non-adjacent neighbours b and c, and suppose there are independent sets I_b ∋ a and I_c ∋ a with I_b ∩ N(b) = {a} and I_c ∩ N(c) = {a}. Then

2t ≥ (q_b + q(I_b) − x_{ba}) + (q_c + q(I_c) − x_{ca}) ≥ q_b + q(I_b) + q_c + q(I_c) − q_a.

The certificates used:
- **Weighted pentagon B-A-V-H-D.** Take a = A, b = B, c = V, I_B = {A, H} and I_V = {A, D}. This gives 2t ≥ |q|, so **H_f^F(C₅[q]) ≥ |q|/2 for every weighting**.
  - The fractional clique cover of a weighted odd cycle is max(α_w, |q|/2), because the fractional stable-set polytope of C₅ has only integral vertices and the all-½ vertex.
  - Hence **H_f^F(C₅[q]) = max(α_w(q), |q|/2) = χ̄_f** for every field. This is the weighted generalisation of `fracHaemers_oddCycle` at k = 2.
- **H₆ and R.** Use the same a, b, c with I_V = {A, D, N}. This gives 2t ≥ |w|, so t ≥ 742/2 = **371** for H₆ and 678/2 = **339** for R.
- **Matching upper bounds** come from integral clique covers:
  - Q: BA 15, AV 4, VH 4, HD 4, DB 22 (total 49);
  - H₆: add BN 322 (total 371);
  - R: BN 290, BA 22, AV 4, VH 4, HD 4, DB 15 (total 339).
- So minrk_F = H_f^F = χ̄ = χ̄_f on Q, H₆, R and P*.

### Transfer to G₆₇₈ (Track H) [PROVED + VERIFIED]

1. The atoms of G₇₁₀ are the Venn cells of the 7 raw baseR5 letter sets. Rebuilt in `v1`, their union is exactly the Step-18 `g710_verts.txt` vertex set.
2. The atoms are independent, and non-adjacent atoms span no edge.
3. Merging them gives 6 classes of sizes B 327, A 26, V 5+3, H 5+3, D 19, N 290. Every pair of classes that is non-adjacent in R spans no edge of G₆₇₈.
4. So **G₆₇₈ is a spanning subgraph of R[w]**. Any representation of G₆₇₈ is therefore a representation of R[w], and H_f^F(G₆₇₈) ≥ H_f^F(R[w]) = 339.
5. G₆₇₈ has a perfect matching of 339 edges (HiGHS matching MILP), so χ̄(G₆₇₈) = 339.

Hence **H_f^F(G₆₇₈) = minrk_F(G₆₇₈) = 339 over every field**, and H_f^F(G₇₁₀) = 371 by additivity.

This strengthens Track H's minrk ≥ 336 (one port) to the exact value, fractional and over every field. It sits far above ϑ(G₆₇₈) = ϑ(G₇₁₀) − 32 ∈ [336.5105, 336.5110] (Track M, lead-verified).

**Fractional Haemers can never certify anything below 339 on G₆₇₈, or below 371 on H₆.**

### Pendant-additivity

H_f(H₆) = 371 = 322 + H_f(Q), and H_f(R) = 339 = 290 + 49. Red-team had checked ϑ: ϑ_w(H₆) = 322 + ϑ_w(Q). So the two known non-trivial families are both exactly pendant-additive. That is why neither can see mixing.

### Calibration of the lemma (`v1`, independent cvxpy/CLARABEL implementation)

| Graph | Lemma LP value | Known value |
|---|---|---|
| C₅ | 2.5 | H_f = 2.5 |
| C₇ | 3.5 | H_f, Lean |
| Haemers G₂₇ | **6 ≤ 7** | minrk 7 |

On G₂₇ the lemma does not over-claim. No upper bound below ϑ is asserted anywhere in D1, so Gate G1 and W32.3 are untouched: H_f(C₇) = 3.5 lies outside the window.

---

## 2. Theorem D2: the pentagon sandwich [PROVED + VERIFIED]

### Merging lemma

Let x and y be non-adjacent vertices with N(x) ⊆ N(y). Merge x into y, i.e. give every copy of x the neighbourhood of y. This produces a graph on the **same** blown-up vertex set with more edges. So it lies below G[w] in the cohomomorphism order, and Θ, ϑ and every spectral point can only decrease.

In H₆, N(N) = {B} ⊆ N(D) = {B, H}, and also ⊆ N(A). Hence for every split 0 ≤ s ≤ 322:

C₅[359, 19+s, 8, 8, 348−s] ≤ H₆[w].

The ϑ curve over s (`d4`) is maximised at s = 0, i.e. P* = C₅[359,19,8,8,348]. The certificates (`v2`: rational PD primal and dual in the theta-body form, checked by exact Fraction elimination) give:

| Object | Certified ϑ_w | Threshold | Margin |
|---|---|---|---|
| P* | [367.5885373, 367.5893002] | 367.549380 | ≥ 0.039157 |
| P_R = C₅[327,316,8,8,19] ≤ R[w] ≤ G₆₇₈ (N merged into the 26-letter) | [335.5903412, 335.5904297] | 335.549380 | ≥ 0.040961 |
| Q | ≤ 45.8177642 | — | — |

All other splits have ϑ ≤ threshold, so they carry no information.

### Consequences

- **(a) Sealing ⇒ a weighted pentagon beats Lovász.** Θ_w(H₆) ≤ 367.549380 implies Θ_w(P*) ≤ 367.549380 < ϑ_w(P*).
  - By D1, H_f(P*) = 371. ϑ is ϑ.
  - So **no known spectral point can seal the letter route**. A sealing argument must be a genuinely new upper-bound mechanism that beats ϑ on a weighted 5-cycle by a relative 1.07·10⁻⁴.
  - The same holds for P1 over G₇₁₀: sealing it needs Θ_w(P_R) < ϑ_w(P_R).
  - Separately, Θ_w(Q) ≥ 45.7056 forces any sealing point φ to be pendant-sub-additive: φ(H₆) ≤ 322 + φ(Q) − 0.156.
- **(b) Conditional lower bound** [PROVED implication]. Suppose Θ_w(C₅[q]) = ϑ_w(C₅[q]) at q = (359,19,8,8,348). Then Θ(C₇)⁵ ≥ Θ_w(H₆) ≥ 367.5885373, so **Θ(C₇) ≥ 3.2589102 > 3.2588408 (C23)**.
  - Via P_R and G₇₁₀ = K̄₃₂ ⊔ G₆₇₈: Θ(C₇)⁵ ≥ 32 + 335.5903412, so **Θ(C₇) ≥ 3.2589134**.
- **[CONJECTURE, open both ways] Weighted-pentagon question.** Is Θ_w(C₅[q]) = ϑ_w(C₅[q]) for all q?
  - Lovász settles only q = 1.
  - Small scan (`d6`): 37 primitive weightings in [1,4]⁵ have |q|/2 > α. Exact α(C₅[q]²) = ϑ² holds only where ϑ = α (trivial cases) and at q = 1.
  - The other weightings show gaps at k ≤ 3. Examples:
    - (3,4,3,4,4): ϑ = 8.2471, α₂^{1/2} = 8.0623, α₃^{1/3} = 8.1633;
    - (2,2,2,2,3): ϑ = 5.0905, α₂^{1/2} = 5.0000, α₃^{1/3} = 5.0528.
  - Nothing is decided. This is now **the** question on which the letter route hinges from both sides:
    - if Θ_w(P*) = ϑ_w(P*), the route **beats C23**;
    - a sealing proof **must** show Θ_w(P*) < ϑ_w(P*).

---

## 3. α_w(Q⁴) and α_w(H₆⁴)

- **CP-SAT** (`d2`, 8 workers, 1800 s):
  - Model: 625 binaries, 625 edge-product clique constraints, and all Q¹/Q²/Q³ fiber cuts (Σ_fiber q·x ≤ 45 / 2089 / 94,453).
  - Hint: the product of two Lovász (i, 2i) codes.
  - Sanity: the same model gives Q³ = 94,453 OPTIMAL in 1 s.
  - Q⁴: final status FEASIBLE, best = **4,363,921 = 2089²** (no mixing gain found), bound **4,764,205** at 1800 s. The bound is still far above ϑ⁴. The code was re-checked by `v3`: 25 words, 0 confusable pairs.
- **SDP lifts** (`d5`, CLARABEL):

  | Value | m = 2 | m = 3 |
  |---|---|---|
  | ϑ | 2099.2666 | 96,183.68 |
  | ϑ′ (with X ≥ 0) | 2099.2666 | 96,183.68 |
  | TH + Q-fiber cuts | 2099.2668 | — |
  | + lifted (Sherali–Adams) fiber cuts | 2099.2666 | — |
  | True α_w | 2089 | 94,453 |

  - **[NUMERIC]** The level-1 lifts cannot see the weighted-pentagon gap even at m = 2. This is the computational face of D2(a).
  - The LP side is no better: clique + fiber cuts allow 49·α(Q³) ≈ 4.63M.
- **Certified bounds** (`v2`):
  - **4,363,921 ≤ α_w(Q⁴) ≤ ⌊ϑ_w(Q)⁴⌋ ≤ 4,406,924**;
  - by PP-UB, **α_w(H₆⁴) ≤ Z₄ ≤ 18,185,534,140**, so α_w(H₆⁴) ∈ [18,185,404,993 (Track P, verified), 18,185,534,140].
- **Effect on OSL(Q³).** OSL(Q³) remains undecided.
  - Even granting β(Q³) ≥ 2089², the relative deficit bound is ≤ 1 − 2089²/4,406,924 = 0.98%, which is not below 0.3418%.
  - ε-OSL at level 3 needs α_w(Q⁴) ≤ 4,378,887 together with a B-compatible code. Neither is available.

---

## 4. The coordinator's item 3

- **An LP / flag bound on mixed codes below 322 + Θ_w(Q), or ≤ 367.5494?**
  - Every code of P*^m is a code of H₆^m. So such a bound would bound Θ_w(P*), and at ≤ 367.5494 it would be a weighted-pentagon sub-ϑ theorem (D2a).
  - The top-relation obstruction is a statement about the *efficiency of constructions*, such as the Lovász-pair skeletons. To become an upper bound it would have to hold for every code of the pentagon P*, where there is no pendant at all, only the D-class enlarged by 322.
  - At the finite level the obvious relaxations are already shown to be blind:
    - the LP gives ≥ 49·α(Q³) at m = 4;
    - the SDP lifts equal ϑ^m at m = 2, 3.
  - No such bound exists in hand. [Not proved either way.]
- **ε < 0.3418% deficit.** Not proved. The known data are:
  - exact OSL at levels ≤ 2 for baseR5;
  - the level-3 test needs α_w(Q⁴), which stays open (§3).
- **What is new for the board.**
  - (1) Both known families of spectral points are exactly pendant-additive on H₆ (D1). Any sealing tool is a new spectral point, strictly pendant-sub-additive by ≥ 0.156 *and* strictly below ϑ on P*.
  - (2) Primal redirect: a code family for the 5-letter weighted pentagon P* (or P_R) at 99.989% (or 99.988%) of ϑ would beat C23 by itself, with no pendant bookkeeping. Track P's best H₆ rate is 367.4156 = 99.89% of ϑ(H₆).

---

## 5. Calibration quartet

| Gate | Status |
|---|---|
| G1 / C₅ | D1 reproduces H_f(C₅) = 2.5, the correct (non-tight) value. Every weighted C₅[q] gets max(α, \|q\|/2) ≥ ϑ_w. Nothing is asserted below ϑ, so C₅^{2m} (keyed-flat C₅⁴ included) is not over-killed. |
| W32.3 | H_f(C₇) = 3.5 lies outside the window; nothing is claimed inside it. |
| G₂₇ | The lemma LP gives 6 ≤ minrk 7 < 9: no over-claim. |
| G0 / A38-3 | Not applicable. No code claims; the only code used, 2089² on Q⁴, is a {0,1} set re-checked by `v3`. |

**No upper bound on Θ(C₇) below ϑ is claimed.**

## 6. Verification ledger

| Claim | Primary | Independent check |
|---|---|---|
| H_f = χ̄_f on Q / H₆ / R / P* | `d1` (scipy-HiGHS LP + dual extraction) | `v1`: exact Fraction certificates + integral covers; separate cvxpy/CLARABEL LP; calibrations C₅/C₇/G₂₇ |
| H_f(G₆₇₈) = 339 | `v1` atoms from raw baseR5 letter sets, separation, R-pattern, perfect matching (HiGHS) | Agrees with Track H (minrk ≥ 336) and χ̄_f = 339 (Track H fact 4) |
| ϑ of P*, P_R, Q, H₆ | `d4` (CLARABEL and SCS) | `v2`: exact rational PD primal/dual certificates |
| α_w(Q⁴) ≥ 2089², CP-SAT bound | `d2` (internal pairwise re-check) | `v3`: standalone word check |
| Small-pentagon scan | `d6` (CP-SAT optimal + CLARABEL) | [NUMERIC] only |
| G₇₁₂ items (§7) | `d7` (own atom rebuild from raw vertices, LPs, CP-SAT image search) | `v4`: G₇₁₀ ⊆ G₇₁₂ vertex sets |

Files:
- `r3_dual/v1_out.txt`, `v2_out.txt`, `d5_out.txt`, `d4_theta_merges.json`, `d2_q4_run1.log`, `d2_q4_best.txt`;
- `d7_out.txt`, `d7_g712.json`, `v4_out.txt`;
- scripts `d1`, `d2`, `d4`, `d5`, `d6`, `d7`, `v1`, `v2`, `v3`, `v4`.

---

## 7. Coordinator request: G₇₁₂ and its 27-atom quotient (Track M)

The quotient was rebuilt independently in `d7`, from `track_m/frames/U_closure_k2.txt` and the atom lists in `track_m/m3/atomq_g712_m2.json`:
- 27 atoms; every atom is independent;
- a quotient edge exists iff some G₇₁₂ edge exists between the atoms, giving 40 edges;
- so G₇₁₂ is a spanning subgraph of Quot[w];
- α_w(Quot) = 367;
- two triangles, (0,7,9) and (0,21,22), are created by the bridges.

**Fractional Haemers / minrank** [PROVED + VERIFIED]:
- `v4`: G₇₁₀ ⊆ G₇₁₂ as vertex sets, hence as an induced subgraph. So H_f^F(G₇₁₂) ≥ H_f^F(G₇₁₀) = 371 by D1.
- χ̄_f(G₇₁₂) = 372, by an LP over its 2020 maximal cliques of size 2 and 3, with no K₄.
- Hence **371 ≤ H_f^F(G₇₁₂) ≤ 372 for every field**, far above ϑ(G₇₁₂) ≤ 368.8905.
- The reduced lemma LP run directly on the 27-atom quotient gives only ≥ 368, because the triangles break the two-line certificate there. Monotonicity from G₇₁₀ is the stronger route.
- **Localising to the port closure therefore does not help Haemers.** It is χ̄_f-locked on every set in the family (G₆₇₈, G₇₁₀, G₇₁₂).

**Pentagon sandwich on G₇₁₂** [PROVED for the images listed; the search is NUMERIC]:
- An image is a homomorphism of the kept atoms to C₅ (deleted atoms allowed), with merged class weights.
- `d7` searched over 12 placements of the heavy atoms, with a gradient-linearised CP-SAT over the 21 unit atoms.
- The best image is again **P_R = C₅[327,316,8,8,19]**: 32 + ϑ = 367.5903616 > 367.549380.
- Next best:

  | Image | 32 + ϑ |
  |---|---|
  | C₅[332,332,3,3,3] | 367.5159 |
  | C₅[327,309,8,8,26] | 367.4518 |

- The two bridges add nothing to the best pentagon image: their triangles force deletions.
- So for G₇₁₂, as for G₇₁₀:
  - Θ(G₇₁₂) ≥ 32 + Θ_w(P_R);
  - sealing P1 over G₇₁₂ needs Θ_w(P_R) < ϑ_w(P_R);
  - the weighted-pentagon conjecture at P_R would already give Θ(C₇) ≥ 3.2589134.
- Track M reports a square of 134,753 = OPT on the 27-atom quotient. This is consistent: every integer quantity sits at the letter optimum, while the ϑ excess is carried by a weighted pentagon whose capacity-versus-ϑ status is exactly the open question.

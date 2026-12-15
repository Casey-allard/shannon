# R3 literature scout: Shannon capacity of the weighted pentagon C₅[q]

Target: P* = C₅[359, 19, 8, 8, 348] in cyclic order. ϑ_w(P*) = 367.58856. Exact codes reach 99.87% of ϑ at m = 3.
Scout date: 2026-12-15. Sources were read directly (arXiv PDFs and HTML, publisher abstracts) unless a line says otherwise.
Tags: **[KNOWN, cite]** = proved in the cited work. **[OPEN, cite]** = the cited work says it is open, or no result exists and a recent work lists it as unsolved. **[UNCLEAR]** = not settled by what I could read. **[DERIVED]** = my own short deduction from known results. It is not in the literature; check it independently.

---

## 0. Bottom line

**The most decisive result is an open problem.** The capacity with given type, C(C₅, P), is **not known for any non-uniform P with full support**. Equivalently, the complementary graph entropy H̄(C₅, P) = H(P) − C(C₅, P) (Marton 1993) is not known either. Two recent sources say this explicitly:

- **Tuncel, Nayak, Koulgi, Rose, "On complementary graph entropy"**, IEEE Trans. Inf. Theory 55(6), June 2009, pp. 2537–2546. Quote: "To date, the only known cases where this can be accomplished is i) when G is perfect … and ii) when G = C₅ … and P = U, the uniform distribution."
- **Charpenay, Le Treust, Roumy, "Complementary Graph Entropy, AND Product, and Disjoint Union of Graphs"**, ISIT 2023, arXiv:2305.01459. Quote: "It has no single-letter formula, except for perfect graphs, for the pentagon graph with uniform distribution G₅, and for their disjoint union." Their journal-length follow-up, arXiv:2407.02281 (v3, Nov 2025; HAL hal-05401169, Dec 2026), adds products C₅ ∧ G with G perfect. That case still uses the **uniform** law on C₅.

Combined with Vrana's exact reduction (§1), this means:

> **Θ(C₅[q]) = ϑ(C₅[q]) is known only for uniform q, and for degenerate q where the weighted-ϑ optimum lives on an induced P₄ (then Θ = ϑ = α_w). For every non-uniform q whose ϑ-optimal type has full support, P* included, the question is open.**

**[OPEN]** I found no paper, 1979–2026, that gives an upper bound strictly below ϑ for any weighted or blown-up odd cycle. I also found none that computes Θ of a non-vertex-transitive weighted C₅.

---

## 1. Θ vs ϑ on blow-ups, lexicographic products and G-joins

### 1a. Vrana's G-join theorem gives the reduction exactly — [KNOWN, Vrana]

**P. Vrana, "Probabilistic refinement of the asymptotic spectrum of graphs"**, arXiv:1903.01857; Combinatorica 41 (2021) 873–904, doi:10.1007/s00493-020-4324-5.

- **Thm 1.1.** Every spectral point f has a probabilistic refinement f(G, P), and F = log f(G, ·) is concave in P. Also f(G) = max_P f(G, P).
- **Prop 4.1.** Θ(G, P) = min over spectral points f of f(G, P). This is the type-class form of Zuiddam's duality.
- **Def 3.8 and Prop 3.10 (G-join, i.e. non-uniform substitution G∘(H_v)).** For every spectral point:
  log Θ(G, P_G) + Σ_v P_G(v) F(H_v, P_v) ≤ F(G∘(H_v), P) ≤ F(G, P_G) + Σ_v P_G(v) F(H_v, P_v).
  - With H_v = K̄_{q_v} we have F(K̄_q, ·) = H(·) for every f. The two sides then coincide for Θ.
  - **[DERIVED, a one-line corollary]** C(C₅[q], P) = C(C₅, P_G) + Σ_v P_G(v) H(P_v). Hence **log Θ(C₅[q]) = max_p [C(C₅; p) + Σ p_i log q_i]**. This is exactly the team's formula, and it is now a citable theorem.
- **§4.4, property (L): f(G∘H) = f(G) f(H).**
  - "All known elements of Δ(G) are multiplicative with respect to the lexicographic product": ϑ (Knuth 1994, §21), χ̄_f, ξ̄_f (Cubitt et al. 2014, Thm 27), and H_f^F (Bukh–Cox's proof).
  - Prop 4.4: (L) holds iff F(G∘(H_v), P) = F(G, P_G) + Σ P_G(v) F(H_v, P_v).
  - So for every known spectral point, **log f(C₅[q]) = max_p [F(C₅, p) + Σ p_i log q_i]**.
  - Open in Vrana: whether (L) holds for every spectral point. If it does, Θ(G⊠H) = Θ(G∘H) for all G, H.
- **What this settles:** the weighted problem is exactly the fixed-type problem, on both the primal side and every known dual side.
- **What it does not settle:** the value of C(C₅, p) itself.

### 1b. Sason's lexicographic-product paper — [KNOWN, Sason 2026]

**I. Sason, "Shannon Capacity and Related Graph Invariants for Lexicographic Products"**, arXiv:2608.06573 (v5, 31 Aug 2026). Also in Entropy/MDPI per PMC13605312 (Sep 2026).

- **Thm 4:** ϑ(G∘H) = ϑ(G) ϑ(H).
- **Thm 6:** Θ(G)Θ(H) ≤ Θ(G∘H) ≤ Θ(G⊠H) ≤ ϑ(G)ϑ(H). If Θ = ϑ for both factors, then Θ(G∘H) = ϑ(G)ϑ(H).
  - With H = K̄_n this gives Θ(C₅[K̄_n]) = n√5 **(uniform blow-up only)**.
- Lexicographic products can be strictly supermultiplicative, e.g. Schläfli ∘ complement.
- **Open problem (145):** is there a pair G, H with max Θ(G∘H) < Θ(G⊠H)?
- **Does not treat** non-uniform substitution, weighted ϑ, or fixed types.
- **Status for non-uniform q:** the theorem gives only Θ(C₅[q]) ≥ [trivial bounds]. **[OPEN]**

### 1c. Classical facts — [KNOWN]

- **Knuth, "The sandwich theorem"**, Electron. J. Combin. 1 (1994), §21: ϑ of a substitution equals the weighted ϑ with weights ϑ(H_v). So ϑ(C₅[q]) = ϑ_w(C₅, q).
- **Lovász 1979**, IEEE-IT 25, 1–7, Thm 12: a vertex-transitive self-complementary graph on n vertices has Θ = √n.
  - The tightness mechanism needs vertex-transitivity, through ϑ(G)ϑ(Ḡ) = n.
  - C₅[q] with non-uniform q is not vertex-transitive, so the mechanism does not transfer.
- **Computing Θ of a non-vertex-transitive weighted C₅:** no paper found. **[OPEN / no literature]**

---

## 2. Marton 1993 and follow-ups

### 2a. Marton — [KNOWN, Marton]

**K. Marton, "On the Shannon capacity of probabilistic graphs"**, J. Combin. Theory Ser. B 57(2) (1993) 183–195, doi:10.1006/jctb.1993.1015. I read the abstract; the theorems below come via Vrana, the Simonyi survey and Sharifi's thesis arXiv:1311.5632, because the publisher PDF was bot-blocked.

- **Definition.** λ(G, P) = μ(G, P) = min over orthonormal representations (u, c) of Σ_i P_i log 1/(u_i·c)². In Vrana's convex-corner form this is the entropy with respect to the theta body TH(Ḡ).
- **Results:**
  - C(G, P) ≤ λ(G, P).
  - max_P λ(G, P) = log ϑ(G).
  - λ is additive over products of distributions and over two graph products.
  - Subadditive under graph union (Lemma 2).
  - **λ(G, P) + λ(Ḡ, P) = H(P) for every graph and every P** (Thm 2, as quoted by Vrana §4.6–4.7: "every graph strongly splits log ϑ").
  - H̄(G, P) + C(G, P) = H(P).
  - λ(Ḡ, P) ≤ H_K(G, P) (Körner graph entropy), with equality for all P iff G is perfect.
- **Not settled:** whether C = λ for any imperfect (G, P) other than vertex-transitive self-complementary G with uniform P. Marton gives no computation for C₅ at non-uniform P.

### 2b. Is C(C₅, P) known for non-uniform P? — [OPEN]

See §0: Tuncel et al. 2009 and Charpenay–Le Treust–Roumy 2023/2024–25.

- **Simonyi, "Perfect graphs and graph entropy. An updated survey"**, in *Perfect Graphs* (Ramírez Alfonsín & Reed, eds.), Wiley 2001, pp. 293–328 (renyi.hu/~simonyi/perfhgp.pdf), §7: "while we have a simple formula for H(G, P) … no such formula is known for C(G, P)". Marton's μ is presented as the bound.
- **Csiszár, Körner, Lovász, Marton, Simonyi, "Entropy splitting for antiblocking corners and perfect graphs"**, Combinatorica 10 (1990) 27–40.
  - H(G, P) + H(Ḡ, P) = H(P) for all P iff G is perfect.
  - Entropy with respect to a convex corner.
  - Quote: "no non-asymptotic formula is known for H̄(G, p) in general; indeed, such a formula would imply a formula for graph capacity."
- **Csiszár & Körner**, *Information Theory: Coding Theorems for DMS*, 2nd ed., CUP 2011, Ch. 11, eq. (11.2): C₀(G) = max_P C(G, P). The type capacity itself goes back to **Csiszár–Körner, Z. Wahrsch. verw. Geb. 57 (1981) 87–101**.
- **Körner–Orlitsky, "Zero-error information theory"**, IEEE-IT 44(6) (1998) 2207–2229. Survey; general background.
- **Known sandwich, valid for every P** — [KNOWN, Körner/Marton/CKLMS]:
  H(P) − H_K(C₅, P) ≤ C(C₅, P) ≤ λ(C₅, P) ≤ H_K(C̄₅, P) = log χ̄_f(C₅, P).
  - The left end maximises to log α_w(C₅, q) = log 367 for P*.
  - The right end maximises to log χ̄_f,w = log 371 for P*.

### 2c. Related open pentagon problem: ρ-capacity — [OPEN, Hu–Shayevitz]

- **S. Hu, O. Shayevitz, "The ρ-capacity of a graph"**, IEEE-IT 63(4) (2017) 2241–2253. Problem 1(ii) asks for C_ρ(C₅), which is open. This is another rate-constrained pentagon problem that Lovász-type umbrella bounds do not resolve.
  - Caveat: it concerns clustered codes for one noiseless and one noisy receiver, not K̄-blow-ups. It is a parallel problem, not the same one.
- **G. Mergen, "The Pentagon Has No Free Lunch in Zero-Error Broadcasting"** (preprint, 5 Dec 2026, gokhanmergen.com; AI-agent-produced; Lean-checked; **not peer reviewed**) claims ρ*(C₅) = 0. Even so, the curve C_ρ(C₅) is still open. **[UNCLEAR]**
- Low relevance, same author, same caveat: Mergen, "Disproof of edge-union subadditivity for complementary graph entropy" (Dec 2026). Its example uses C₅-based graphs on (Z/5)³ with the uniform law.

---

## 3. Upper bounds strictly below ϑ, and constructions for weighted pentagons

### 3a. Sub-ϑ upper bounds for any weighted odd cycle — [OPEN; none found]

**The duality fact that governs this** [KNOWN, Vrana Prop 4.1 + Thm 1.1; DERIVED specialisation]:

- Θ(C₅[q]) < ϑ(C₅[q]) holds iff some spectral point f has F(C₅, p*) < λ(C₅, p*) at the ϑ-optimal type p*.
- The maximiser is unique if the objective is strictly concave.
- At uniform p, every spectral point satisfies F ≥ λ, because C(C₅, U) = λ(C₅, U) = log√5.

**Known spectral points, as they bear on this:**

| Spectral point | Source | Relation to ϑ | Can it beat ϑ on C₅[q]? |
|---|---|---|---|
| ϑ | Lovász 1979 | — | — |
| χ̄_f | Shannon; refinement = Körner entropy of the complement | ≥ ϑ on all graphs, hence pointwise in refinement | No |
| ξ̄_f (complement of fractional orthogonal/projective rank) | Cubitt, Mančinska, Roberson, Severini, Stahlke, Winter, IEEE-IT 60 (2014) 7330 | ≥ ϑ on all graphs, hence pointwise in refinement | No |
| H_f^F, fractional Haemers over every field F | **Bukh–Cox, "On a fractional version of Haemers' bound"**, IEEE-IT 65 (2019) 3340–3348, arXiv:1802.00476 (Prop 4: H_f^F(C₅) = 5/2) | Incomparable with ϑ in general | Its refinement on C₅ at non-uniform P is **not computed in the literature** **[UNCLEAR]**. The team's Thm D1 (H_f = χ̄_f here) would rule it out. |
| Vrana's convex combinations F_λ = (1−λ)F₀ + λF₁ | Vrana 2019, Prop 4.5 | — | Only beat both parents on joins of mismatched graphs. If both parents are ≥ λ pointwise at p*, they cannot beat ϑ. |

- The Vrana–Zuiddam "interpolation" of **arXiv:2611.34664**, "The asymptotic spectrum of tensors is connected" (Nov 2026), "matches the interpolation of Vrana (2019)" on graphs. It gives no new graph spectral point below ϑ.
- **Hu, Tamo, Shayevitz, "A bound on the Shannon capacity via a linear programming variation"**, SIAM J. Discrete Math. 32 (2018) 2229–2241, arXiv:1804.05529. This bound can beat both ϑ and Haemers on specific graphs. Vrana re-derives its Cor. 2 from log-convexity. It has not been evaluated on weighted C₅ or on C₅ blow-ups. **[UNCLEAR, cheap to test]**
- **Bi–Tang, "On upper bounding Shannon capacity of graph through generalized conic programming"**, Optim. Lett. 13 (2019) 1313–1323. Studies whether SOS/conic strengthenings of ϑ remain bounds on Θ. Abstract only read; no weighted C₅ content. **[UNCLEAR]**
- **Conclusion:** there is no published Θ_w < ϑ_w for any weighted C₅. A sub-ϑ bound for P* must be a spectral point whose type-refinement at p* is below Marton's λ. It must therefore be type- or weight-adaptive (consistent with the team's Lemma 3.2b). **[OPEN]**

### 3b. Lower-bound constructions beyond products of Lovász's code — [KNOWN constructions, but for C₇ powers]

- **Itty, Rosin, Carstensen, Reichman, "Improved lower bounds for the Shannon capacity of odd cycles"**, arXiv:2607.21517 (Jul 2026).
  - α(C₇^⊠10) ≥ 134753.
  - **[DERIVED check]** 134753 = Σ_i q_i q_{2i mod 5} for q = (359, 19, 8, 8, 348). That is exactly the **Lovász diagonal code {(i, 2i)} on P***. It also equals the team's CP-SAT optimum α_w(P*²) = 134,753. So P*² is attained by the pentagon "umbrella-diagonal" code lifted to weights.
  - Validity of that code in C₅[q]^⊠2: if i ~ j then 2i and 2j are non-adjacent; if i = j, the blow-up index separates the words.
- **Y. Gao, "A recursive construction improving the lower bound on the Shannon capacity of C₇"**, arXiv:2607.27869 (Jul 2026).
  - Private-pair / gadget product lemma. Θ(C₇) ≥ 3.258789153908…
  - §6: balanced continuations of the recursion do **not** improve further; the ratio is monotone non-increasing.
- **Buys, Polak, Zuiddam, "Lean-verified lower bounds for the Shannon capacity of odd cycles"**, arXiv:2607.29681 (31 Jul 2026).
  - Valid tuples with profile Π = (|I|, |S|, |X|, |X∖(N[f₀S] ∪ N[f₁S])|).
  - Bilinear ⋆-product: (a₁,b₁,c₁,d₁)⋆(a₂,b₂,c₂,d₂) = ((a₁−b₁)(a₂−b₂) + c₁b₂ + b₁c₂, d₁b₂ + b₁d₂, c₁c₂, d₁d₂ + (c₁−d₁)(c₂−d₂)).
  - C₇ base profile (367, 8, 367, 322) at d = 5 gives Θ(C₇) ≥ 3.258805369885 at d = 200, Lean-formalised.
  - Example 1 recovers C₅'s 5 = α(C₅²) from profile (2, 1, 2, 0).
  - **[DERIVED interpretation, team to verify]** The ⋆ recursion is a 4-type weighted product, a finite "letter-type" code family. The base numbers 367/8/322 are the same blobs as in P*'s sandwich. These are the best published lower-bound constructions of this weighted kind, and they sit below the team's C23 checkpoint 3.2588407547.
- **Polak, Schrijver, "New lower bound on the Shannon capacity of C₇ from circular graphs"**, Inform. Process. Lett. 143 (2019) 37–40, arXiv:1808.07438: α(C₇^⊠5) ≥ 367.
- **No paper gives a construction for a weighted C₅ that beats the concave hull of** {uniform Lovász code, perfect-P₄ faces}. **[OPEN]**

---

## 4. Recent asymptotic-spectrum work, 2015–2026

| Work | Main content | Relevance to weighted C₅ |
|---|---|---|
| **J. Zuiddam, "The asymptotic spectrum of graphs and the Shannon capacity"**, Combinatorica 39 (2019) 1173–1184, arXiv:1807.00169 | Θ(G) = min over the spectrum Δ(G) of f(G). Spectral points: ϑ, χ̄_f, ξ̄_f, H_f^F. | Unweighted. Applies to C₅[q] as an ordinary graph. **[KNOWN]** |
| **P. Vrana** 2019/2021 (§1a) | Weighted/probabilistic spectral points. Bijection Δ(G) ↔ concave functions F(G, P) with (P1)–(P4). Convex-corner form (Thm 5.10). Θ(G, P) = min_f f(G, P). | Settles the formula; does not settle the value. **[KNOWN]** |
| **A. Wigderson, J. Zuiddam, "Asymptotic spectra: theory, applications and extensions"**, Bull. AMS 63(2) (2026) 199–331, doi:10.1090/bull/1880 | Survey | No weighted-C₅ result found in excerpts. **[UNCLEAR, not read in full]** |
| **D. de Boer, P. Buys, J. Zuiddam, "The asymptotic spectrum distance, graph limits, and the Shannon capacity"**, arXiv:2404.16763 (v2, Jun 2026; Eurocomb 2025) | Spectrum distance; continuity of Θ and ϑ along circulant ("fraction") graph sequences; best odd-cycle constructions recovered as orbit constructions. | No weighted-C₅ result. Possibly useful as a tool, since q ↦ Θ(C₅[q]) can be studied by spectrum-distance continuity. **[KNOWN tools / OPEN target]** |
| **B. Bukh, C. Cox** (§3a) | Fractional Haemers bound | Value on C₅ is 5/2 > √5. Weighted/type refinement not computed. |
| **A. Schrijver, "On the Shannon capacity of sums and products of graphs"**, Indag. Math. 34 (2023) 37–41; independently Wigderson–Zuiddam | Θ(G⊔H) > Θ(G) + Θ(H) ⇔ Θ(G⊠H) > Θ(G)Θ(H) | Tangential |
| **N. Lavi, I. Sason, "Advances in the Shannon capacity of graphs"**, AIMS Math. 11 (2026) 2747–2796, doi:10.3934/math.2026111 | q-Kneser, tadpoles, graph polynomials | No weighted pentagon |
| **"Shannon capacity of blow-ups"** as a named topic | Search returned only Sason 2026 (uniform/identical inner factor) and Vrana's G-join | Nothing on non-uniform substitution beyond Vrana. **[OPEN]** |

---

## 5. Consequences for the blackboard — [DERIVED; each needs independent verification]

1. **Exact equivalences.**
   - Θ(P*) = ϑ_w(P*) ⇔ C(C₅, p*) = λ(C₅, p*) at the ϑ-optimal type p*.
   - p* has full support, because ϑ_w = 367.589 > α_w = 367.
   - p* is non-uniform. λ(C₅, ·) is differentiable in the interior (unique minimiser in the convex-corner formula). A uniform p* would force q ∝ (1, 1, 1, 1, 1).
   - So P* sits squarely in the open regime of §0.
2. **A splitting criterion.** Marton gives λ(C₅, P) + λ(C₅, σ_*P) = H(P), with σ: i ↦ 2i the isomorphism C̄₅ → C₅. Since C ≤ λ:
   - C(C₅, P) + C(C₅, σ_*P) = H(P) ⇒ C = λ at both P and σ_*P.
   - Θ(C₅[q]) = ϑ for **all** q ⇔ the type-wise "Lovász diagonal inequality" C(C₅, P) + C(C₅, σ_*P) ≥ H(P) holds for all P.
   - The diagonal code gives only C(C₅^⊠2, Q_σ) ≥ H(P), where Q_σ is the law of (i, σ(i)). That is the m = 2 bound and the number 134753 above. Splitting it into the two marginals is exactly the step that is not known.
3. **Time-sharing is strictly weaker than λ.** C(C₅, ·) is concave (Vrana P1: a minimum of concave functions). The known points are uniform and the P₄ faces, where perfectness gives C = λ.
   - Their concave hull lies **strictly** below λ off those points: λ = H_{TH} is not affine on any segment from U to a face point, because the minimisers differ.
   - So "products of Lovász's code plus perfect P₄ codes" cannot reach ϑ for P*. This matches the observed 99.87% plateau.
   - Reaching ϑ would need codes whose type-capacity beats the concave hull. No published construction does that for C₅.
4. **Dual route.** Any successful sub-ϑ certificate for P* is equivalent to the first-ever proof that C(C₅, P) < λ(C₅, P) for some P. That would resolve, negatively, a question open since Marton 1993 and Körner–Longo 1973 in the complementary-graph-entropy language. Treat it as a major result, not a routine computation.
5. **Cheap untested checks** (literature gap, not prior art):
   - the Hu–Tamo–Shayevitz LP bound on P*;
   - H_f^F type refinements on C₅^⊠n[T_p] for small n and F ∈ {F₂, F₃, R}.
   - Neither appears anywhere in the literature for weighted C₅.

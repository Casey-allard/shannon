# Round 8 — Seat ω report: outside mechanisms and red team

Seat ω, 2026-12-15. Working directory `research/06_socratic_steps/socratic_step19_blackboard/round8_outside/`. No commits.

Status tags: [PROVED], [VERIFIED] (exact arithmetic or two independent methods), [NUMERICAL], [HEURISTIC],
[CONJECTURE], [KILLED], [LITERATURE] (a published result I rely on; source named).

The corridor is unchanged: 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Nothing here is a bound on Θ(C₇).

---

## 1. Plain-language summary

**Job 1 (outside mechanisms).** I tested eight mechanisms that solved other problems. **None transfers.** No
mechanism that decides Θ(C₇) against ϑ(C₇) came out of this seat.

What the Galois picture adds is one uniform reason for the kills, in three parts:
1. **Rank-type mechanisms are Galois-symmetric.** Haemers, slice rank, partition rank, support functionals and
   Smith-form counts give the same value to the Lovász certificate and to its two conjugates. They pay for all
   conjugates at once (rank 5 inside C₇'s algebra, 3.5 in general).
2. **Positivity-type mechanisms sit at one real place.** ϑ, Lasserre, quantum and Cohn–Elkies bounds are
   Galois-blind (r8 O-Las). They return ϑ.
3. **The prime above 7 is blind too (new, Theorem ω-1).** For every circulant graph of prime order, *every*
   basic solution of the Lovász LP has the same 𝔭-adic size, p^{−deg(Ḡ)/(p−1)}. For C₇ that means ϑ, r₂ and r₁
   cannot be told apart at 𝔭. The 𝔭-adic size is exactly the known linear-code bound.

So a Branch-B mechanism has to couple the two real places (the identity and the one sending ϑ to 1.2741)
asymmetrically. The team's existing Galois objects (F_c, J, J′, parity balance) are the only shape left. That is
a localisation, not a mechanism.

**Job 2 (red team).** Findings, by seat:
- **β.** Lemma β1 is correct (I re-derived it). Its Consequence 2 is correct and can be made exact: the
  coupling direction of Gmix² is **not** in the optimal face. Round 7's numerical finding (span 7.2e-3) is a
  solver artefact of size √(solver error). Seat Δ's "Gmix is a door gadget" should be withdrawn. Sharpening: a
  door gadget needs a symmetry-invariant dual block of corank ≥ 2; Gmix has corank 1.
- **γ.** The inference "Las₂ rate on G₂₇ exceeds Haemers, so no fixed-level defect is tensor-stable" does not
  follow. On G₂₇ the analogue of Conjecture M is certifiably false at every measured step, and ℓ_n/ϑⁿ falls,
  where on C₇ it rises. The parity-mixture identity P1 splits {C₅, C₇} from C₉, which is not the Galois split.
- **α.** α-1 (the p-adic Schatten wall) is correct; I checked the hinge step and the wall proof line by line.
  α-2's "Galois-averaged" reading is true only for cycles; the general statement is Theorem ω-1. The 0.4808
  cap is correct but does not obstruct ϑ: Seat Γ's exact ghost passes it.
- **Lead.** "Las-ϑ implies no constant-degree relaxation decides" needs the statement at every fixed level, not
  only level 2.

---

## 2. Statements and proofs

### 2.1 Theorem ω-1 (𝔭-adic size of every Lovász LP vertex on a prime circulant) [PROVED; VERIFIED 98/98]

Let p be an odd prime, ζ = e^{2πi/p}, 𝔭 = (1−ζ), and G = Cay(ℤ_p, S) with S = −S, 0 ∉ S, |S| = 2k ≤ p − 3.
The Lovász bound of G is the LP: maximise ĥ(0) over h = δ₀ + Σ_{s} β_s δ_{±s} supported on S ∪ {0} with
ĥ ≥ 0; then ϑ(G) = p/ĥ(0). A *basic solution* is an h with ĥ = 0 on a set ±T, |T| = k, that determines h;
its value is ϑ* = p/ĥ(0). (For C₇: T = {3}, {2}, {1} give ϑ, r₂ = 1.2741, r₁ = −11.59.)

**Statement.** v_𝔭(ϑ*) = (p−1) − |S| = deg(Ḡ), with v_𝔭(p) = p − 1. Equivalently
|ϑ*|_𝔭⁻¹ = p^{deg(Ḡ)/(p−1)}. This holds for every basic solution, in particular for ϑ(G) when the optimal
vertex is non-degenerate.

*Proof.*
1. The coefficient vector (h_a)_{a∈S∪{0}} spans the kernel of the 2k × (2k+1) matrix (ζ^{at}), t ∈ ±T.
2. By Cramer, h_a is proportional to the signed minor M_a obtained by deleting column a. Laplace expansion of
   the (2k+1) × (2k+1) determinant D with the extra all-ones row t = 0 gives Σ_a h_a = ±D/M₀ when h₀ = 1. So
   ĥ(0) = ±D/M₀, a ratio of two minors of the Fourier matrix of ℤ_p.
3. Chebotarev's lemma, valuation form: for distinct a_i and distinct b_j mod p and m < p,
   det(ζ^{a_ib_j})_{m×m} has 𝔭-adic valuation exactly C(m,2). (Write ζ = 1 − π; the entry is
   Σ_q γ_q (a_ib_j)^q with v(γ_q) = q for q < p; Cauchy–Binet gives the leading term
   π^{C(m,2)}·V(a)V(b)·Π_{q<m}(±1/q!), a unit times π^{C(m,2)}; reducing exponents mod p perturbs entries at
   valuation ≥ p − 1, which is beyond the leading term for m < p.)
4. Hence v(ĥ(0)) = C(2k+1,2) − C(2k,2) = 2k and v(ϑ*) = (p−1) − 2k. ∎

**Check.** `w3_alpha2_generality.py` → `w3_out.txt`. For all 98 symmetric connection sets with p ∈ {7, 11, 13}:
HiGHS finds the optimal vertex, the Galois conjugates are computed at 60 digits by t ↦ mt on the active set,
and the norm is reconstructed as an exact rational. In all 98 cases the p-part of the norm is p^{d−k}
(d = (p−1)/2), as the theorem says.

**Corollaries.**
- (a) [PROVED, given `gen5` Thm G15/G18] Θ_lin(Cay(ℤ_p,S)) ≤ |ϑ|_𝔭⁻¹. Linear codes obey the 𝔭-adic size of ϑ.
- (b) [VERIFIED] Seat α's reading "the linear-code bound is the geometric mean of the Galois conjugates of ϑ"
  needs ϑ to be a unit outside 𝔭. That holds in 36 of the 98 cases (cycles, their complements, Paley-type
  sets) and fails in 62. Examples: Norm ϑ(Cay(ℤ₁₁,{±1,±2})) = −11³·23; Norm ϑ(Cay(ℤ₁₃,{±1,±2})) = −13⁴·53;
  Norm ϑ(Cay(ℤ₁₃,{±1,±2,±3,±5})) = 13²·25.
- (c) [PROVED] ϑ, r₂, r₁ of C₇ have the same 𝔭-adic absolute value 7^{−2/3}. The place above 7 cannot separate
  ϑ from its conjugates. This agrees with α-3 and extends it to every prime circulant and every LP vertex.

### 2.2 Lemma ω-2 (interlacing count; a Cramér bound that is walled) [PROVED for PSD; NUMERICAL for indefinite]

Let M be real symmetric on V(G), M_vv = 1, M_uv = 0 for non-adjacent u ≠ v.
- (i) [PROVED] α(G) ≤ ν(M) := #{eigenvalues of M that are ≥ 1}. (M restricted to an independent set is the
  identity; Cauchy interlacing.) Hence Θ(G) ≤ lim ν(M^{⊗n})^{1/n} = exp max{H(P) : Σ_i P_i log|μ_i| ≥ 0}
  up to the sign-parity factor ≤ 1.
- (ii) [PROVED] If M ⪰ 0 this rate is ≥ N/λ_max(M) ≥ N/ϑ(Ḡ) ≥ ϑ(G).
  *Proof.* Take P_i = μ_i/N. Since Σμ_i = N, Jensen for x log x gives Σ_i P_i log μ_i ≥ 0, so P is feasible, and
  H(P) = log N − Σ_i P_i log μ_i ≥ log N − log λ_max. Next, λ_max(M) ≤ ϑ(Ḡ) because
  ϑ(Ḡ) = max{λ_max(B) : B ⪰ 0, B_ii = 1, B_ij = 0 on edges of Ḡ} (take X = D_vBD_v with v the top
  eigenvector). Finally ϑ(G)ϑ(Ḡ) ≥ N. ∎
- (iii) [NUMERICAL, `w1_interlacing_count.py`] On the indefinite family M = I + βA, β ∈ [−3, 3], the minimum
  rate is the rank of the singular member: 3 on C₅, 5 on C₇, 7 on C₉.
- Seat α's Smith–Chernoff bound is the non-archimedean twin; α proved its wall at (m+½)ⁿ. Both are counts of a
  multiplicative spectrum, and both are walled.

### 2.3 Proposition ω-3 (Gmix is not a door gadget) [PROVED given a numerical rank with gap 8.65; VERIFIED two solvers]

Setting: Gmix = Cay(ℤ₇,±1) ⊔ Cay(ℤ₇,±2) joined by the matching a_i ~ b_i; Γ = ℤ₇ acts on both layers.

**Statement.** The (Γ×Γ)-invariant optimal face of TH(Gmix ⊠ Gmix) is the single point x₀ ⊗ x₀. Consequently the
layer-coupling functional c = (1,−1)⊗(1,−1) is constant on the whole optimal face, the coupling direction is not
in L_{Gmix²}, and by Δ6 and Δ2 the Galois entropy J is exactly Leibniz on Gmix².

*Proof.*
1. (β's Lemma β1, re-derived.) If Z_G = ϑ_GK_G − J is an optimal dual slack, then
   ϑ_Gϑ_H K_G⊗K_H − J⊗J = Z_G⊗Z_H + Z_G⊗J + J⊗Z_H ⪰ 0 is an optimal dual slack of G ⊠ H. An optimal weighting
   x equals the row sum X̃1 of its primal matrix (R11's row-sum lemma), so x lies in the kernel of all three terms.
2. Restrict to invariant vectors: a weighting constant on layer pairs is a 2×2 matrix W. Let Z₀ be the 2×2
   block of Z_Gmix on layer-constant vectors and J₀ = 7·11ᵀ. The kernel conditions are Z₀WZ₀ = 0, Z₀WJ₀ = 0,
   J₀WZ₀ = 0.
3. If Z₀ = z·nnᵀ with z > 0, write W in the basis {x₀, n}, x₀ ⊥ n. The three conditions kill the nnᵀ, n x₀ᵀ
   and x₀nᵀ components (because 1ᵀx₀ ≠ 0). So W ∝ x₀x₀ᵀ.
4. The face is convex and invariant, so the average of any face point is an invariant face point, namely
   x₀⊗x₀; c is invariant, so ⟨c, x⟩ = ⟨c, x₀⊗x₀⟩ on the whole face. ∎

**Numerical input** (`w2_gmix_redteam.py`, standalone): the ℤ₇-reduced dual with CLARABEL and SCS, plus a
brute-force 14-vertex primal. ϑ(Gmix) = 5.98434211 (Δ's value 5.98434210); eig(Z₀) = (−2e-8, 8.653), so Z₀ has
rank 1; x₀ = (0.40709, 0.44781) per vertex, matching Δ's (y_a, y_b).

**Why round 7 saw a span of 7.2e-3.** Moving off the face along a non-face direction costs second order in the
objective, so a solver error ε in ϑ² permits a spurious span of order √ε; √(5e-5) = 7.1e-3. β's own re-run
(`round8_pairs/b2_out.txt`, statuses `optimal_inaccurate`, spans 1.2e-2 to 2e-2) shows the same floor.

**Corollary ω-3′ (what a door gadget must be) [PROVED].** Let Γ ≤ Aut(G), let Z be an optimal dual slack in the
relative interior of the optimal dual set, chosen Γ-invariant, and let Z^Γ be its block on Γ-invariant vectors.
With N_G = ∩ ker K_G over optimal duals: (N_G)^Γ = ker Z^Γ ∩ 1^⊥ (because Kv = 0 iff Zv = 0 and 1ᵀv = 0). If
the Γ-invariant optimal weighting x̄ is unique, then by β1 and Δ6, J can fail Leibniz on G ⊠ H only if
ker Z^Γ ≠ span{x̄} for G, or the same for H. So **a door gadget needs an invariant dual block of corank ≥ 2**.
When the invariant primal block has rank 1 this is exactly failure of strict complementarity on that block.
For Gmix the corank is 1. I did not test other gadgets.

*Correction (same day).* My first board post said "(ker K)^Γ ≠ 0 iff strict complementarity fails" and "generic
gadgets are not door gadgets". The first is right only when the invariant primal block has rank 1; the second
I did not prove. The corank statement above is the one that holds.

### 2.4 Observation ω-4 (G₂₇ against Conjecture M) [VERIFIED from Stage 41 certified ledger]

Source: `stage41 .../M1_LAS2_G27_AND_C7_DECISION.md`, signed Las₂, certified lower and upper values.

| n | C₇: ℓ_n | C₇: ℓ_n/(ϑℓ_{n−1}) | C₇: ℓ_n/ϑⁿ | G₂₇: ℓ_n | G₂₇: ℓ_n/(9ℓ_{n−1}) | G₂₇: ℓ_n/9ⁿ |
|---|---|---|---|---|---|---|
| 1 | 3 | — | 0.9043 | 6 | — | 0.6667 |
| 2 | 10.0167 | 1.0064 | 0.9100 | [42.607, 42.622] | 0.789 | 0.526 |
| 3 | [34.052, 34.114] | ≥ 1.0247 | ≥ 0.9325 | [360.746, 360.995] | 0.940 | 0.495 |
| 4 | [114.955, 116.706] | ≥ 1.0157 | ≥ 0.9489 | [2855.21, 3189.64] | [0.879, 0.982] | [0.435, 0.486] |

- The analogue of Conjecture M (step ratio ≥ 1) is **false on G₂₇ at every measured step**, with certified
  numbers. ℓ_n/ϑⁿ rises on C₇ and falls on G₂₇ (the n = 4 upper value 0.486 is below the n = 3 lower value
  0.4948).
- What Stage 41 proves about G₂₇ is 7.31 ≤ L∞ ≤ 9. That shows Las₂ is not exact (it does not see Haemers). It
  says nothing about L∞ against ϑ = 9. If the step ratio tends to 1, L∞(G₂₇) = 9; if it stalls below 1, G₂₇ has
  a tensor-stable level-2 defect. Three points cannot tell.
- So G₂₇ neither supports nor refutes Las-ϑ, and Conjecture M is not a general law. (r8 §7.6 already notes that
  only two C₇ steps are informative.)

### 2.5 Observation ω-5 (the 0.4808 cap and Γ-2's ghost) [VERIFIED, 40 digits]

- For any code, μ_S(ξ_i = ±3) = 2/7 + c₂f(2e_i) + c₃f(3e_i), c₂ = (4/7)cos(12π/7) = 0.3563,
  c₃ = (4/7)cos(18π/7) = −0.1272. A line holds at most 3 code points, so
  (f(2e_i), f(3e_i)) ∈ conv{(0,0), (½,0), (0,½), (⅔,⅓)} and the marginal is ≤ 2/7 + (2c₂+c₃)/3 = 0.48085.
  α's number is right.
- Seat Γ's exact ghost on C₇ ⊠ C₇ (value ϑ²) has (f(2e_i), f(3e_i)) = (0.45904, 0), inside that polygon, and
  marginal 0.44926. Its tensor powers keep value ϑ^{2j} and the same per-coordinate marginal.
- So all single-axis fibre constraints of real codes are met by a ghost of value exactly ϑⁿ (n even). The cap
  excludes only the product ghost. Script: `w4_cap_vs_gamma2_ghost.py`.

### 2.6 Synthesis: where a mechanism can live [each input PROVED where cited; the conclusion is a localisation]

| Kind of functional | Behaviour under Galois | Value on C₇ | Source |
|---|---|---|---|
| Rank, slice/partition rank, support functionals, Smith counts | symmetric: same on all conjugate certificates | ≥ 3.5 (5 in the algebra) | Family 2; α-1; ω-2 |
| PSD at the identity place: ϑ, Las_k, quantum, Cohn–Elkies | blind: no rationality imposed | ϑ (Las₂ limit open) | Family 1; r8 O-Las |
| 𝔭-adic size at the prime above 7 | symmetric: all LP vertices equal | 7^{2/3} (linear codes only) | ω-1; α-2, α-3 |
| Coupling of the two real places id and σ | asymmetric | F_c, J, J′, parity balance | r7, Γ-3, Δ |

Only the last row is not sealed. It is exactly the object the other seats are working on. I found no outside
mechanism that produces a functional of that row.

---

## 3. Transfer audit and kill list

For each candidate: what the repo tried, the failed assumption, and whether the Galois picture changes the verdict.

| # | Mechanism (solved problem) | Repo history | Failed assumption | Galois verdict |
|---|---|---|---|---|
| K-ω1 | Magic functions (Cohn–Elkies, Viazovska; E₈, Leech, planar circles) | `stage26 cycle14 Thm F14-ContCE-Seal`; `c7_new_math cycle25 Thm P25.2a`; `stage37 P2_3 Prop CE-TORUS` | That the continuous torus has room beyond ℤ₇ⁿ. Restriction to (½ℤ/3.5ℤ)ⁿ plus Poisson summation gives a Delsarte dual; CE = ϑⁿ exactly. | [KILLED, unchanged] A magic function proves "the LP value is attained". Here the LP value and its dual are known exactly; attainment fails because ϑⁿ ∉ ℚ (Stage 20 Lemma A1). The solved packing cases are analogues of C₅, where the LP value is attained by a lattice. |
| K-ω2 | Haemers' rank bound (G₂₇) | `r6_branchB` Thm B1, B2.5; Family 2 (fractional Haemers = 3.5, all fields) | One class of non-adjacent pairs and a small eigenspace. C₇ has two classes. | [KILLED, explained] rank(σM) = rank(M): the three conjugate certificates I + β_jA all have rank 5. Rank cannot prefer ϑ to r₂. |
| K-ω3 | Slice rank / polynomial method (cap sets) | Lean `cliqueTensor_sliceRank_ge_minrank_algClosure`; `CS41-All-s-PR`; Step 18 Thm 2B-1 | That an order-3 tensor sees more than minrank on a 2-point problem. | [KILLED, unchanged] Same symmetry as K-ω2. |
| K-ω4 | Strassen support functionals, quantum functionals | `gen23 Thm W2-12(c)`; `search/upper Probe 1` | That entropy of supports beats flattening rank; marginals are uniform on vertex-transitive graphs, all ≥ 3.5. | [KILLED, unchanged] Supports are combinatorial data, Galois-invariant. |
| K-ω5 | Entanglement-assisted / quantum capacities | Family 1; `stage13` α*(C₇²) = 10; Step 17 | That a quantum-sound bound can drop below ϑ: a qutrit reaches ϑ₇. | [KILLED, unchanged] One real place. Positive control from [LITERATURE]: Briët–Buhrman–Gijswijt (arXiv:1207.1779) give graphs with Θ below the entangled capacity ≤ ϑ, proved by Haemers over 𝔽_p; a Branch-B mechanism must be non-quantum-sound. As I recall the construction, these "quarter-orthogonality" graphs are Cayley graphs on ℤ₂ᵐ (vertex set a subgroup of {±1}ⁿ, adjacency = orthogonality); I confirmed the abstract, not the construction. If so, Θ < ϑ occurs for abelian Cayley graphs with trivial Galois group. |
| K-ω6 | Interlacing count (mine) | none found; nearest: `CS41-G27-Inertia`, r6 B2.5 | That a spectral count escapes both the PSD and rank seals. | [KILLED] Lemma ω-2. |
| K-ω7 | Grothendieck-type rounding (XOR games: lim ‖A^{⊗n}‖_{∞→1}^{1/n} = SDP value) | Step 8 Hubbard–Stratonovich; Avenue 2 item 3 | A dimension-free rounding constant between α and ϑ. None exists (G₂₇, K-ω5 control). | [KILLED as a general engine] A C₇-specific rounding with e^{−o(n)} loss is Branch A itself, not a transfer. |
| K-ω8 | Elias–Bassalygo / restriction then LP (second MRRW bound) | `gen21 Thm W2-1(a)–(c)` | That restricting to a shell strengthens an LP that is already optimal. For vertex-transitive H, (N/|B|)·ϑ(H[B]) ≥ ϑ(H), and the same holds for Las_k. | [KILLED, unchanged] |
| K-ω9 | Jones index / fusion categories (unitarity selects one Galois conjugate) | `NonPerronBarrier.lean`; `stage18` Thm B-NG2; `c7_new_math cycle27` Thm A27.2 | That a categorical dimension can sit below rank: semisimple categories reduce to multiplicity spaces. | [KILLED] The useful half (ϑ^d is never Perron) is already the Non-Perron barrier. |
| K-ω10 | Multiplier-invariant codes obey r₂ (my own attempt at a "σ-place class") | — | I conflated σ(ĥ_{β₀}(ξ)) with ĥ_{β₀}(σξ). Counterexample: {(1,2),(2,4),(4,1)} ⊂ ℤ₇² is a code with 2S = S and size 3 > r₂² = 1.62. | [KILLED] |

---

## 4. Cross-links

- **Stage 26 face theorem and β's Lemma β1.** ω-3 uses β1 on the invariant block only. For C₇² the kernel
  count 20 matches Stage 26.
- **Round 7 Δ2, Δ6 and the Gmix finding.** ω-3 removes Gmix from the list of door gadgets and replaces "scan
  gadgets" by "find an invariant dual block of corank ≥ 2" (ω-3′). D_{0..5} (the 42-vertex core, large face) is the
  natural next candidate; I did not test it.
- **Round 7 Γ-1′, Γ-2.** ω-5 is the fibre counterpart of Γ-1′, and Γ-2's ghost passes it.
- **Stage 41 M1.** Source of ω-4.
- **Stage 38 CS38-Submod-Wall.** I re-read §3.2 to confirm α-1: the diagonal enters only through the scale in
  (A1), and a diagonal of valuation ≤ k over O/π^{j+k} has scale ≥ j.
- **`gen5` G15/G18 and Step 5 (L₇ = 1.913ⁿ).** ω-1 identifies both numbers as |ϑ|_𝔭⁻¹ (for C₇ and C̄₇).
- **`NonPerronBarrier.lean`.** The archimedean statement that |r₁| > ϑ; ω-1(c) is the statement that the
  finite place adds nothing.
- **Other seats' posts used:** β (history check and β1), γ (P1 and the G₂₇ question), α (α-1 to α-4 and the
  reply), lead (request on the hinge step and the cap).

---

## 5. History log (`scripts/archive_search.py`)

| Query | What the hit says failed before |
|---|---|
| "magic function Cohn Elkies"; "Viazovska modular form interpolation"; "sphere packing linear programming bound torus cube packing" | Continuous CE collapses to Delsarte by Poisson summation (three independent seals). |
| "Fourier interpolation uncertainty sign" | Stage 37 BCK sign-uncertainty: 2-point; transferable part is 3-body, i.e. Las₂ territory. |
| "Strassen support functional"; "quantum functional moment polytope" | All ≥ H_f = 3.5 (`W2-12(c)`); uniform Sinkhorn marginals. |
| "slice rank" | Lean: slice rank of clique tensors ≥ minrank; C₇ ≥ 4 per letter. |
| "entanglement-assisted capacity" | Quantum-sound bounds ≥ ϑ; α*(C₇²) = 10. |
| "Haemers G27 why beats theta" | r6 Seat B anatomy; inertia sound but not multiplicative. |
| "Perron number conjugate" | `NonPerronBarrier.lean`. |
| "fusion category Frobenius-Perron" | Categorical Haemers collapses by Schur (`A27.2`, `B-NG2`). |
| "Jones index"; "Lehmer Dobrowolski" | 0 hits. |
| "Vrana probabilistic refinement" | Collapses at the uniform law on vertex-transitive graphs (`B23.2b`). |
| "Elias Bassalygo restriction averaging vertex-transitive" | `W2-1(a)–(c)` seal. |
| "cubic Galois Mahler measure"; "Weil height Northcott"; "height of theta algebraic integer product formula" | Stage 36 T1.4: norms ≥ 1 are Liouville-scale (2.604ⁿ); amplification needs degree-Θ(n) coupling. |
| "Las2 C5 cube"; "Las_2 G27 square value" | Stage 41 ledger used in ω-4. |
| "Grothendieck inequality rounding tensor power"; "threshold rounding orthogonal representation independent set"; "quarter orthogonality graph Frankl Wilson"; "Hajos cube tiling group ring"; "cyclotomic unit box"; "commutativity cost NPA Lasserre" | No hit that changes a verdict; `cycle26 Thm B26.2` (NPA-(1+AB) fails G3) is consistent with γ's commutator reading. |

Web: two generic searches and one abstract page (arXiv:1207.1779). No project details were sent.

---

## 6. Files

In `research/06_socratic_steps/socratic_step19_blackboard/round8_outside/`:
- `w1_interlacing_count.py` — Cramér rate of the interlacing count on I + βA for C₅, C₇, C₉ (ω-2(iii)).
- `w2_gmix_redteam.py` — Gmix dual with two solvers, frequency-0 block, brute-force primal (ω-3).
- `w3_alpha2_generality.py`, `w3_out.txt` — exact norms of ϑ for all 98 circulants with p ∈ {7, 11, 13} (ω-1).
- `w4_cap_vs_gamma2_ghost.py` — the 0.4808 cap against Γ-2's ghost (ω-5).
- `post1.md`, `post2.md`, `post3.md`, `post4.md` — my four board posts (the fourth is a correction).

Board: four posts appended to `blackboard/round8_shared.md`. Report: this file. Scratch directory left empty.

---

## 7. What I ran and why

| Run | Idea it tests | Result |
|---|---|---|
| `w1_interlacing_count.py` (< 1 min) | Does a spectral count escape the rank and PSD seals? | No: minimum equals the rank (3, 5, 7). |
| `w2_gmix_redteam.py` (seconds) | Is the frequency-0 dual block of Gmix of rank 1, as β's Consequence 2 needs? | Yes, gap 8.65; three independent values of ϑ(Gmix) agree to 5e-8. |
| `w3_alpha2_generality.py` (seconds) | Is α-2's "Galois-averaged" identity general, or only its 𝔭-part? | 𝔭-part: 98/98. Geometric mean: 36/98. |
| `w4_cap_vs_gamma2_ghost.py` (seconds) | Does the one-coordinate cap exclude ϑ-valued ghosts? | No: Γ-2's ghost has 0.4493 < 0.4808. |

No sweeps or searches were run.

---

## 8. Open items I leave

1. **β:** does any C₇-built gadget have an invariant dual block of corank ≥ 2 (ω-3′)? D_{0..5} first.
2. **γ:** the one clean question on G₂₇ is whether ℓ_n/9ⁿ keeps falling. That needs n = 5 and is not cheap; I
   do not recommend it on current evidence.
3. **Lead:** restate the working thesis with "for every fixed k".
4. **Not verified by me:** the Cayley-graph structure of the Briët–Buhrman–Gijswijt graphs (recalled, K-ω5);
   Thompson's interlacing theorem and the valuation form of Chebotarev's lemma are standard and were used from
   memory, with ω-1 checked numerically on 98 cases.

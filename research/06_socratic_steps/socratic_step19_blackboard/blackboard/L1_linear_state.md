# L1 — The linear question Θ_lin(C₇) < ϑ: where it stands (2026-12-16)

Sources read: Stage 39 T4 dossier; Stage 40 Move 4; Stage 41 Move 4; Steps 12–16; the docs/OPEN_PROBLEMS item 3. Notes are in `review/LEAD_READ_NOTES.md` under "Linear thread".

## 1. What is already proved (project)
- **3-block normal form** (Edmonds; Stage 25 D8-2, Stage 31 S31-2A.1): H = [I_r | M | B₃], M edge-free.
- **Bochner hole packing**, ϑ̄^{m₃} ≤ ϑ′(G(M)). The target ϑ′(G(M)) ≤ (F₀−ε)^r, with F₀ = ϑ²/7, would prove Θ_lin < ϑ.
- **Basis-free Core-Sum identity** (Step 12; re-derived here): |H| = ϑ^d / (1 + Σ_Core(H^⊥)).
- **Closed regions:** 88.24% of Δ₂ (S26-C13); block-diagonal matrices (T4-2, giving rate ≤ 7^{3/5}); every matrix with ≥ δt clean column blocks (T4-BUT); aligned dense columns (M4-AlignedDenseV).
- **Open (T4-DenseV):** dense-V low-rank shears and general matrices with ℰ₂ ≥ 1.
- **Stage 41 caveat:** single-basis extremisers reach 0.9787 F₀ at r = 6 and the ratio is rising. A single-basis proof may be impossible. Every extremiser collapses under Edmonds re-pairing, mostly to exactly ϑ̄^{r/2}, so the live target is min over bases (Stage 41 §4.2; Steps 12–16).
- **Empirical:** no linear code has been found above rate 7^{3/5} = 3.2141 (chronicle Family F). Gen 8 already used 7^{3/5} as a threshold. There is no edge-free [13,8]₇ among 912,029+ [12,7] extensions.

## 2. New this session: the linear capacity is a weighted Davenport constant
H = ker P with P an r×n full-rank matrix whose columns are g_i ∈ ℤ₇^r. H is edge-free exactly when g₁…gₙ has **no nonempty ±1-weighted zero subsum**. So

  α_lin(C₇ⁿ) = 7^{n − r_min(n)},  n_max(r) = D_±(ℤ₇^r) − 1,  Θ_lin(C₇) = 7^{1 − 1/δ}, δ := lim D_±(ℤ₇^r)/r.

D_± is the *plus-minus weighted Davenport constant* (Adhikari–Grynkiewicz–Sun; Marchan–Ordaz–Schmid, arXiv 1308.3316). For ℤ₇^r that literature has only 2r+1 ≤ D_± ≤ ⌊r log₂7⌋+1 ≈ 2.807r+1, with exact values for r ≤ 2. No link to Shannon capacity or ϑ was found in one search; **a proper literature check is still needed**.

Verified (`verify/v_lin_davenport.py`, `-W error`, exhaustive DFS plus 60-digit arithmetic):
- **Lovász ⇒ D_±(ℤ_p^r) ≤ ⌊r / (1 − log_p ϑ(C_p))⌋ + 1.** For p = 7 this is ≈ 2.606r, better than 2.807r.
- **p = 5:** D_±(ℤ₅^r) = 2r + 1 exactly for every r (lower bound 2r+1; upper bound from Θ(C₅) = √5).
- **p = 7:** D_±(ℤ₇^r) = ⌊5r/2⌋ + 1 exactly for **r = 1, 2, 3, 4, 6, 8**. The lower bound comes from direct sums of [5,3]₇ (columns (1,0),(0,1),(1,2),(1,4),(3,1)) and [2,1]₇; the upper bound from Lovász. The exhaustive search confirms r = 1, 2 independently.
- **First open cases:** r = 5, where D_± ∈ {13, 14} ⟺ "does an edge-free [13,8]₇ exist?" (the project's open d_max(5) question); and r = 7 (D_± ∈ {18, 19}).

**Conjecture L (sharp form of the empirical ceiling):** D_±(ℤ₇^r) = ⌊5r/2⌋ + 1 for all r. Equivalently α_lin(C₇ⁿ) = 7^{⌊3n/5⌋} and Θ_lin(C₇) = 7^{3/5} = 3.2141. This is the C₇ analogue of the proved Θ_lin(C̄₇) = 7^{1/3} (G13). It implies Θ_lin < ϑ with room to spare, and it would put linear codes strictly below the nonlinear record 3.2588.

## 3. What this does and does not do
- It turns an internal question into a standard problem of additive combinatorics. The outside literature (polynomial method, Olson-type group-ring arguments, Kneser/Cauchy–Davenport sumset growth) now applies, and our Lovász and code results feed back new exact values.
- It does not by itself prove Θ_lin < ϑ. That needs δ < 2.606 for all r.
- Quick check of the simplest outside tool: the group-ring argument (∏(2 − X^{g} − X^{−g}) = ±X^{·}∏(1−X^{g})² together with nilpotency of the augmentation ideal, index r(p−1)+1) only gives δ ≤ 3. That is weaker than counting, so it is not the route.

## 4. Proposed attack, in order
1. **Literature check (cheap, could settle things).** Perez-Lavin's 2019 thesis on D_± of finite abelian groups, Balachandran et al. (EJC 2019), and the Grynkiewicz/Schmid line. Is any asymptotic D_±(ℤ_p^r) ≤ c·r with c < log₂p known, especially c < 2.606 for p = 7? If yes, Θ_lin < ϑ follows at once. If not, the exact values above are new to that field.
2. **Sumset-growth route to δ < 2.606.** Write Σₖ for the ±-subsums of the first k terms. Zero-sum-freeness says g_{k+1} ∉ Σₖ and Σ_{k+1} = Σₖ + {−g, 0, g}. Fibre by fibre over the cosets of ⟨g_{k+1}⟩ (size 7), Cauchy–Davenport adds ≥ 2 per non-full fibre. Tracking how fibres fill up gives a potential-function bound on n. Lovász corresponds to one fractional relaxation of this growth; the question is whether the integral, coset-structured growth beats it.
   - Prior work to build on: Cauchy–Davenport is already used in Stage 25 A1.0, Step 12 B3 and Step 15 15.3.
   - Test case: r = 5 (n = 13).
3. **Decide r = 5 exactly** with an exhaustive search in this form: WLOG the first 5 terms are a basis; ±-sumsets as bitsets over 16,807; symmetry by signed permutations and ordering. It is a finite, decisive test of Conjecture L, not a lower-bound trophy. The project's earlier [13,8] searches were heuristic.

## 5. Literature check (2026-12-16): negative
Searched the following:
- the plus-minus weighted Davenport constant: Marchan–Ordaz–Schmid 1308.3316; Marchan–Ordaz–Santos–Schmid 1407.1966 (coding links, but ±1 weights only for p = 3, where they equal full weights); Adhikari–Grynkiewicz–Sun 1003.2186; Balachandran–Mazumdar 1807.04112 / 1912.07509; recent Davenport papers through 2026-11;
- dissociated sets and distinct subset sums: Lev–Yuster 1005.0155; Shkredov; Cambie–Gao–Kim–Liu 2308.03748;
- limited-magnitude error codes: Ahlswede et al. cs/0607132; Kovačević 1706.04540; Deppe–Lebedev 2010.14257, which only notes that one case is Shannon's zero-error problem;
- Hegedűs 1801.06384, whose bound gives only |H| ≤ 5ⁿ here.

None gives D_±(ℤ_p^r) ≤ c·r with c < log₂p, and none links D_± to ϑ or Shannon capacity. So **for p = 7 the best known asymptotic bound is our Lovász one, 2.606r, and the exact values in §2 (r = 1, 2, 3, 4, 6, 8; and D_±(ℤ₅^r) = 2r+1) appear new to that literature.** This is not proof of novelty; a specialist (e.g. W. Schmid) would know.

Two further equivalent names. "Edge-free" ⟺ "all 2ⁿ subset sums distinct" (dissociated), because differences of 0/1 vectors are exactly the −1/0/1 vectors. It is also ⟺ "the linear code detects every error of magnitude ≤ 1 in every position".

## 6. Lovász in this language, and why Fourier certificates stop there
- Let ν_g = δ₀ + t₁(δ_g + δ_{−g}), with t₁ = 1/(2cos π/7), and μ = ν_{g₁} ∗ … ∗ ν_{gₙ}.
- Dissociated ⟹ μ(0) = 1. Moreover μ̂ = ∏(1 + 2t₁cos(2π⟨ξ, g_i⟩/7)) ≥ 0. Hence 1 = μ(0) ≥ μ̂(0)/7^r = ϑ̄ⁿ/7^r, which is Lovász. Writing out Σ_ξ μ̂(ξ) = 7^r is the Step 12 Core-Sum identity.
- Block certificates: f on T₁^k with f(0) = 1 and f̂ ≥ 0, used tensorially. Their best value is ϑ(C̄₇^{⊠k}) = ϑ̄^k, so there is no gain. Signs of f off 0 are irrelevant, so Schrijver-type refinements also give nothing.
- **Any improvement must use the fact that the frequencies ⟨ξ, g_i⟩ come from an r-dimensional subspace.** That is exactly the project's hole-graph / Edmonds-basis programme (Stage 31 onwards).

## 7. Sumset-growth test (`verify/v_lin_sumset_growth.py`): the per-step Kneser route is dead
- Random greedy maximal sequences reach the conjectured n = 5r/2 for r = 2, 3, 4 (5, 7 and 10 are attained).
- Growth of Sₖ is about ×3 per step until Sₖ nears 7^r, then drops as low as ×1.001 during the final filling.
- Slow steps are almost never periodic: 33 of 479 had a nonzero Kneser stabiliser.
- So per-step growth bounds (Cauchy–Davenport per fibre, Kneser) cannot beat Lovász. The constraint lives in the end state.
- With A the 2ⁿ subset sums, we need |A − A| ≤ 7^r. Lovász allows |A − A|/|A| down to (ϑ̄/2)ⁿ = 1.055ⁿ; Conjecture L says it is ≥ (7^{2/5}/2)ⁿ = 1.089ⁿ.
- **This is a doubling problem for dissociated Hilbert cubes at exponential doubling.** It is the same object as Stage 29 Open Lemma S29-B2-Main (Branch-I PFR reduced to almost-injective mod-7 subset-sum maps). PFR-type theorems handle polynomial doubling, not exponential, which is why that lemma stayed open.

## 8. Edmonds route: what it must prove, and the r = 5 test
- **Theorem B1 (Step 12) on any coordinate set S:** |W| ≤ |W_S| · ϑ(C₇^S/W_S) · ϑ^{n−|S|}.
  - With S an Edmonds 2-block (|S| = 2r, |W_S| = 7^r) this is ϑ̄^{m₃} ≤ ϑ(G_S).
  - The Edmonds target "min over S of ϑ(G_S) < ϑ̄^{⌊r/2⌋+1}" is therefore exactly m₃ ≤ ⌊r/2⌋, i.e. **Conjecture L**.
  - The published Edmonds minima all give m₃ ≤ ⌊r/2⌋ after integer rounding:
    - S41-11: m₃ ≤ 2, exact;
    - trkC2_187: 3, exact;
    - th_219: 3.05 → 3;
    - th219fam_r8: 4.39 and 4.65 → 4.
- **First case Lovász does not settle: r = 5**, i.e. the [13,8]₇ question.
- **Dual Core-Sum objective.** For a 5-dim V ≤ 𝔽₇^13, Σ_Core(V) ≥ τ = 7⁵/ϑ̄^13 − 1 = 0.023393, with equality iff V^⊥ is an edge-free [13,8]₇ code.
  - **Not new:** this is Gen 9 G29(a)'s "c(W₅) = 0.0233927635" target, and their SA reached 0.1258.
  - `verify/v_lin_coresum_search.py` (SA, 6 runs × 6,000 moves):
    - **Calibration:** it finds [10,6]₇ (τ = 0.373219) and [12,7]₇ (τ = 1.159273) exactly in 5/6 runs each.
    - **On [13,8]:** best 0.2116 (G29: 0.1258), never near τ.
  - The calibration is the only new element. It shows the objective reliably finds codes that exist, which makes the [13,8] gap more credible. **It is evidence, not proof.**
- **Prior reductions of [13,8] to read before any exhaustive attempt:**
  - Gen 9–11: G29 (MacWilliams [24, 264] / Wei profile), G30 (exhaustive (6,3) orbits, zero (6,3) in (13,8)), G31 (d₁ ≥ 5, d₂ ≥ 8), G34 (3-group rigidity: only 432 "3×3+4 (4,2,2)" pairs remain);
  - Stage 25 C9-A1 (d₁ ≥ 6, d₂ ≥ 9, d₃ ≥ 10);
  - gen26 3-slab / arithmetic-diamond DFS (0 / 912,029+ [12,7] extensions);
  - OPEN_PROBLEMS: d_max(5) ∈ {12, 13}.

## 9. The [13,8] reductions, read (2026-12-16), and the cost of finishing
**Correction to §8:** G34 does not reduce existence to 432 cases. It is an **automorphism** result. A hypothetical [13,8] code has no automorphism of prime order 2, 5, 7, 11, 13, nor of order 3 with 1, 2 or 4 cycles. Only the 3×3+4 type, dimensions (4,2,2), 432 plane pairs in 9 orbits, is undecided. So symmetric constructions cannot work; the existence search is not made smaller.

**What is proved about a hypothetical [13,8]₇** (V = the 5-dim dual):
- d₁(V) ∈ {6,7,8}, d₂ ∈ {9,10}, d₃ ∈ {10,11}, d₄ = 12, d₅ = 13. Stage 25 C9-A1 proved d₁ ≥ 6 via a classification of (8,4) multisets in PG(3,7) plus 10.2 billion linker pairs.
- Column form: at most 7 of the 13 parity columns lie in any hyperplane; at most 4 in any codim-2 subspace; at most 3 in any plane; no two columns parallel.
- G29: MacWilliams range [24, 264]; G30: zero (6,3) subcodes; G31: d₁ ≥ 5, d₂ ≥ 8 (superseded).

**gen25/26 exact search** (`gen26_.../track2_aniso_and_13_8/sidon_13_8_diamond_prune.cpp`). It is the dissociated-sequence formulation. **So the computational side of my §2 framing is also not new; only the link to the D_± literature is.**
- Audited by the lead and judged sound:
  - basis WLOG;
  - signed-permutation symmetry breaking (c₁ is an orbit representative, c₂ is minimal under Stab(c₁), later columns have increasing index);
  - pruning thresholds 20 and 6 are below the true needs of 26 and 8, so they are lossless;
  - the depth-6 "diamond" test is exactly the extension condition.
- **The earlier run was stopped by a 240 s cap**, with 463/27,943 branches done and 0 hits. Those were the high-orbit branches, which are cheap.
- **Lead's timing of a random sample** (unmodified search, branches shuffled; 30 threads, 9 min):
  - 9 of 39 started branches finished, taking 0.7 to 518 s;
  - the other 30 were still running after 540 s.
  - So the typical branch costs well over 500 thread-seconds, and the full run is **at least ~10 days on 30 threads, likely more** (heavy tail).
  - **Not the ~4 h first guessed.**
- **To make an exhaustive proof feasible, add lossless pruning first:**
  - (a) the proved column-incidence bounds above (≤ 7 per hyperplane, ≤ 4 per codim-2, ≤ 3 per plane, none parallel), checked incrementally;
  - (b) the exact need counts 26 / 80 / 242 at depths 5 / 4 / 3;
  - (c) stronger canonicity (orderly generation under the full stabiliser, not only for c₂).
  - Then re-time a random sample before committing days of CPU.
  - Using (a) makes the result depend on Stage 25 C9-A1 and C8-A1, which would need independent re-verification.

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

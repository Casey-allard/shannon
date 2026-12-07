import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Decimal
import ShannonC7.Wave26Lower
import Mathlib.Tactic.FinCases

/-!
# Stage 18 Top-Down Lower-Bound Skeleton (`Stage18LB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes Stage 18's
zero-`sorry` mathematical theorems across Wall 31D (catalytic obstructions), `VL-CAT-JOIN`
soundness, Wall 31C (dislocation & polar barriers), and an **end-to-end machine-checked
zero-`sorry` capacity proof** from Round 4B's all-time catalytic record `VT_C5` (`47` triples,
`ρ = 10.288514`, rate `> 3.207569 > 33^{1/3}`) in Sections 1–4, isolating the two remaining
Stage 19 lower-bound open gates in Section 5:

1. **Section 1 — Wall 31D: Exact Catalytic Obstructions (`0 sorry`):**
   - `CatalyticAutomaton`, `ClosedWalk`, `catalyticAutomaton_closedWalk_eq_of_confusable`:
     exact root-pinned zero-error automaton soundness.
   - `abelian_cayley_shift_equivariant_collapse` (Mind 1 Thm 1.1 ≡ Mind 2 Thm 2D): for EVERY
     finite Abelian group `Q`, EVERY Cayley graph `H` on `Q`, EVERY graph `G` (hence ALL
     block lengths `k ≥ 1`), and EVERY shift-equivariant transition set `E ⊆ Q × V(G) × Q`
     independent in `Hᶜ ⊠ G ⊠ H`, the uniform out-degree satisfies `|D| ≤ α(G)`.
   - `catalytic_block_indep` & `catalytic_imperfection_ceiling` (Mind 1 Thm 4B.1): for EVERY
     independent set `A` of `H` and clique `B` of `H`, `∑_{p∈A, q∈B} M_E(p, q) ≤ α(G)`; hence
     any positive eigen-inequality `ρ y ≤ M_E y` and weighted clique cover `y ≤ ∑ w_i 1_{B_i}`
     satisfies `ρ ≤ α(G) · (∑ w_i) / (∑_{p∈A} y_p)` — with `perfect_catalyst_collapse`
     (`ρ ≤ α(G)`) as a 1-line corollary for ALL perfect catalysts `H`!

2. **Section 2 — `VL-CAT-JOIN` Layer-Synchronized Soundness (`0 sorry`):**
   - `VLCatJoin`: Mind 1 Theorem 1.2 variable-length bipartite catalytic join over `A ∨ B`
     emitting `dA`-blocks from `A` and `dB`-blocks from `B`.
   - `vlCatJoin_roundTrip_automaton`: alternating `A → B → A` 2-step concatenation embeds as a
     sound `CatalyticAutomaton` over `(strongPowPi G dA) ⊠ (strongPowPi G dB)`.

3. **Section 3 — Wall 31C: Dislocation & Polar Barriers (`0 sorry`):**
   - `generalized_sawtooth_threshold` (Mind 2 Thm 3C): for any cyclic shift `δ : Fin m → J → ℝ`
     with `|δ t j| ≤ ε` resolving every cycle step on some coordinate `j` with gap `η j`,
     `1 ≤ ∑ j, (2 * ε) / (η j + 2 * ε)`.
   - `telescoping_coordinate_lock` (Mind 2 Thm 3A): 1-line corollary ruling out `|J| = 1`
     whenever `η > 0`.
   - `polar_C21_indep10`: `decide` verification of Mind 2's 7-fiber polar `C₂₁` `10`-IS of `C₇²`.

4. **Section 4 — Machine-Checked Round 4B All-Time Catalytic Record `VT_C5` (`0 sorry`):**
   - `vtC5_sound_check`: `decide` verification that all `47` triples of `r4b_k2_VT_C5.json`
     are pairwise distinct and independent in `C₅ᶜ ⊠ C₇² ⊠ C₅` (`0` conflicts).
   - `vtC5_collatz_wielandt` & `vtC5_prim2`: `decide` verification of the exact Collatz–Wielandt
     eigenvector `102885 · v ≤ 10000 · (M v)` and strict 2-step primitivity `M² ≥ 2`.
   - `vtC5_certified_shannonCapacity_lower`: end-to-end ZERO-`sorry` proof that the exact
     `47`-triple `VT_C5` catalytic automaton certifies
     `33^{1/3} < √(102885 / 10000) ≤ Θ(C₇)`!

5. **Section 5 — Isolated Stage 18/19 Open LB Frontier Gates (`2` isolated `sorry`s):**
   - `subthm_LB_high_k_catalytic_open`: `k ≥ 4` non-equivariant catalytic witness beating `Wave 26`.
   - `subthm_LB_nonbrick_high_d_open`: high-`d` non-brick packing escaping Wall 31C beating `Wave 26`.
-/

namespace Stage18LBProto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Wall 31D — Exact Catalytic Automaton Soundness & Obstructions (`Zero sorry`) -/

/-- A finite zero-error automaton over `G` certified by a compatibility graph `H` on state set `Q`
such that its transition set `E ⊆ Q × V × Q` is independent in `Hᶜ ⊠ G ⊠ H`. -/
structure CatalyticAutomaton {V : Type*} (G : SimpleGraph V) (Q : Type*) where
  H : SimpleGraph Q
  edges : Set (Q × V × Q)
  sound : ∀ ⦃e₁ e₂ : Q × V × Q⦄, e₁ ∈ edges → e₂ ∈ edges → e₁ ≠ e₂ →
    (e₁.1 = e₂.1 ∨ Hᶜ.Adj e₁.1 e₂.1) →
    (e₁.2.1 = e₂.2.1 ∨ G.Adj e₁.2.1 e₂.2.1) →
    e₁.2.2 ≠ e₂.2.2 ∧ Hᶜ.Adj e₁.2.2 e₂.2.2

/-- A valid length-`d` closed walk in `A` starting and ending at `q₀`. -/
structure ClosedWalk {V Q : Type*} {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (q₀ : Q) (d : ℕ) where
  state : Fin (d + 1) → Q
  sym : Fin d → V
  start_eq : state 0 = q₀
  end_eq : state ⟨d, Nat.lt_succ_self d⟩ = q₀
  step_mem : ∀ i : Fin d,
    (state i.castSucc, sym i, state i.succ) ∈ A.edges

/-- Root-pinned debt-propagation lemma: confusable closed walks from `q₀` to `q₀` are identical. -/
theorem catalyticAutomaton_closedWalk_eq_of_confusable
    {V Q : Type*} {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (w₁ w₂ : ClosedWalk A q₀ d)
    (hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i)) :
    w₁.sym = w₂.sym ∧ w₁.state = w₂.state := by
  by_cases hsame : ∀ i : Fin d,
      (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) =
        (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)
  · refine ⟨funext fun i => congrArg (fun t => t.2.1) (hsame i), funext fun j => ?_⟩
    by_cases hj : j.val = 0
    · have h0 : j = 0 := Fin.ext hj
      rw [h0, w₁.start_eq, w₂.start_eq]
    · let i : Fin d := ⟨j.val - 1, by omega⟩
      have hsucc : i.succ = j := Fin.ext (by simp [i]; omega)
      rw [← hsucc]
      exact congrArg (fun t => t.2.2) (hsame i)
  · exfalso
    push Not at hsame
    have hprop : ∀ t : ℕ, (ht : t ≤ d) →
        (∃ i : Fin d, i.val < t ∧
          (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) ≠
            (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)) →
        w₁.state ⟨t, Nat.lt_succ_of_le ht⟩ ≠ w₂.state ⟨t, Nat.lt_succ_of_le ht⟩ ∧
          A.Hᶜ.Adj (w₁.state ⟨t, Nat.lt_succ_of_le ht⟩) (w₂.state ⟨t, Nat.lt_succ_of_le ht⟩) := by
      intro t
      induction t with
      | zero => intro _ ⟨i, hi, _⟩; omega
      | succ k ih =>
        intro hk ⟨i, hi, hne_i⟩
        let ik : Fin d := ⟨k, hk⟩
        have hprev : w₁.state ik.castSucc = w₂.state ik.castSucc ∨
            A.Hᶜ.Adj (w₁.state ik.castSucc) (w₂.state ik.castSucc) := by
          by_cases hex : ∃ j : Fin d, j.val < k ∧
              (w₁.state j.castSucc, w₁.sym j, w₁.state j.succ) ≠
                (w₂.state j.castSucc, w₂.sym j, w₂.state j.succ)
          · exact Or.inr (ih (Nat.le_of_succ_le hk) hex).2
          · push Not at hex
            left
            have hst : ∀ m : ℕ, (hm : m ≤ k) →
                w₁.state ⟨m, by omega⟩ = w₂.state ⟨m, by omega⟩ := by
              intro m
              induction m with
              | zero => intro _; exact w₁.start_eq.trans w₂.start_eq.symm
              | succ r _ =>
                intro hr
                exact congrArg (fun t => t.2.2) (hex ⟨r, by omega⟩ (by dsimp; omega))
            exact hst k le_rfl
        have hne_k : (w₁.state ik.castSucc, w₁.sym ik, w₁.state ik.succ) ≠
            (w₂.state ik.castSucc, w₂.sym ik, w₂.state ik.succ) := by
          by_cases hlik : i.val < k
          · intro heq
            exact (ih (Nat.le_of_succ_le hk) ⟨i, hlik, hne_i⟩).1 (congrArg Prod.fst heq)
          · have heqi : i = ik := Fin.ext (by dsimp [ik]; omega)
            rwa [← heqi]
        exact A.sound (w₁.step_mem ik) (w₂.step_mem ik) hne_k hprev (hconf ik)
    rcases hsame with ⟨i0, hne0⟩
    exact (hprop d le_rfl ⟨i0, i0.isLt, hne0⟩).1 (w₁.end_eq.trans w₂.end_eq.symm)

theorem catalyticAutomaton_card_le_indepNum {V Q : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (W : Finset (ClosedWalk A q₀ d))
    (hinj_walk : ∀ w₁ ∈ W, ∀ w₂ ∈ W, w₁.sym = w₂.sym → w₁.state = w₂.state → w₁ = w₂) :
    W.card ≤ (strongPowPi G d).indepNum := by
  let S : Finset (Fin d → V) := W.image ClosedWalk.sym
  have hcard : S.card = W.card := by
    apply Finset.card_image_of_injOn
    intro w₁ hw₁ w₂ hw₂ hsym
    have hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i) :=
      fun i => Or.inl (congrFun hsym i)
    exact hinj_walk w₁ hw₁ w₂ hw₂ hsym
      (catalyticAutomaton_closedWalk_eq_of_confusable A q₀ d w₁ w₂ hconf).2
  have hind : (strongPowPi G d).IsIndepSet (S : Set (Fin d → V)) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨w₁, hw₁, rfl⟩
    rcases hy with ⟨w₂, hw₂, rfl⟩
    have hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i) :=
      (strongPowPi_adj G d w₁.sym w₂.sym).mp hadj |>.2
    exact hxy (catalyticAutomaton_closedWalk_eq_of_confusable A q₀ d w₁ w₂ hconf).1
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **Generalized Abelian-Cayley Shift-Equivariant Collapse (Mind 1 Thm 1.1 ≡ Mind 2 Thm 2D — `Zero sorry`):**
For EVERY finite Abelian group `Q`, EVERY translation-invariant (Cayley) graph `H` on `Q`,
EVERY target graph `G` (including `C₇^⊠k` for ALL `k ≥ 1`), and EVERY shift-equivariant
transition set `E ⊆ Q × V × Q` of a `CatalyticAutomaton G Q`, the out-step set
`D = {(x, d) | (0, x, d) ∈ E}` projects injectively to an independent set of `G`, forcing
`|D| ≤ α(G)`! -/
theorem abelian_cayley_shift_equivariant_collapse
    {V Q : Type*} [Fintype V] [DecidableEq V] [AddCommGroup Q] [DecidableEq Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (hcay : ∀ a b g : Q, A.H.Adj a b ↔ A.H.Adj (a + g) (b + g))
    (hequiv : ∀ p q g : Q, ∀ x : V, (p, x, q) ∈ A.edges → (p + g, x, q + g) ∈ A.edges)
    (D : Finset (V × Q)) (hD : ∀ t ∈ D, ((0 : Q), t.1, t.2) ∈ A.edges) :
    D.card ≤ G.indepNum := by
  have hsep : ∀ t₁ ∈ D, ∀ t₂ ∈ D, t₁ ≠ t₂ →
      t₁.1 ≠ t₂.1 ∧ ¬ G.Adj t₁.1 t₂.1 := by
    intro t₁ ht₁ t₂ ht₂ hne
    by_contra hbad
    have hconf : t₁.1 = t₂.1 ∨ G.Adj t₁.1 t₂.1 := by
      by_cases heq : t₁.1 = t₂.1
      · exact Or.inl heq
      · right; push Not at hbad; exact hbad heq
    by_cases hH : t₁.2 = t₂.2 ∨ A.H.Adj t₁.2 t₂.2
    · have he_ne : ((0 : Q), t₁.1, t₁.2) ≠ ((0 : Q), t₂.1, t₂.2) := by
        intro h; apply hne
        exact Prod.ext (congrArg (fun u => u.2.1) h) (congrArg (fun u => u.2.2) h)
      have hres := A.sound (hD t₁ ht₁) (hD t₂ ht₂) he_ne (Or.inl rfl) hconf
      rcases hH with heqd | hadjd
      · exact hres.1 heqd
      · exact hres.2.2 hadjd
    · push Not at hH
      rcases hH with ⟨hne_d, hnadj_d⟩
      let g : Q := t₁.2 - t₂.2
      have hg_ne : (0 : Q) ≠ g := by
        intro h0
        apply hne_d
        exact sub_eq_zero.mp h0.symm
      have hnot_adj0g : ¬ A.H.Adj 0 g := by
        intro hadj0g
        apply hnadj_d
        have htr := (hcay 0 g t₂.2).mp hadj0g
        rw [zero_add, show g + t₂.2 = t₁.2 by simp [g]] at htr
        exact htr.symm
      have hHc0g : A.Hᶜ.Adj 0 g := ⟨hg_ne, hnot_adj0g⟩
      have he2_mem : (g, t₂.1, t₁.2) ∈ A.edges := by
        have h := hequiv 0 t₂.2 g t₂.1 (hD t₂ ht₂)
        rwa [zero_add, show t₂.2 + g = t₁.2 by simp [g]] at h
      have he_ne : ((0 : Q), t₁.1, t₁.2) ≠ (g, t₂.1, t₁.2) := by
        intro h; exact hg_ne (congrArg Prod.fst h)
      have hres := A.sound (hD t₁ ht₁) he2_mem he_ne (Or.inr hHc0g) hconf
      exact hres.1 rfl
  let S : Finset V := D.image Prod.fst
  have hcard : S.card = D.card := by
    apply Finset.card_image_of_injOn
    intro t₁ ht₁ t₂ ht₂ hfst
    by_contra hne
    exact (hsep t₁ ht₁ t₂ ht₂ hne).1 hfst
  have hind : G.IsIndepSet (S : Set V) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨t₁, ht₁, rfl⟩
    rcases hy with ⟨t₂, ht₂, rfl⟩
    have hne : t₁ ≠ t₂ := fun h => hxy (congrArg Prod.fst h)
    exact (hsep t₁ ht₁ t₂ ht₂ hne).2 hadj
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **Block Independence Lemma (Mind 1 Theorem 4B.1 Core — `Zero sorry`):**
For ANY finite transition set `E ⊆ A.edges`, ANY independent set `I_H` of `H`, and ANY
clique `K_H` of `H`, the block of transitions from `I_H` to `K_H` projects injectively to an
independent set of `G`, so `|(E ∩ (I_H × V × K_H))| ≤ α(G)`! -/
theorem catalytic_block_indep {V Q : Type*} [Fintype V] [DecidableEq V] [DecidableEq Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (E : Finset (Q × V × Q)) (hE : ∀ e ∈ E, e ∈ A.edges)
    (I_H K_H : Finset Q)
    (hI : A.H.IsIndepSet (I_H : Set Q))
    (hK : A.H.IsClique (K_H : Set Q)) :
    (E.filter fun e => e.1 ∈ I_H ∧ e.2.2 ∈ K_H).card ≤ G.indepNum := by
  let B := E.filter fun e => e.1 ∈ I_H ∧ e.2.2 ∈ K_H
  have hsep : ∀ e₁ ∈ B, ∀ e₂ ∈ B, e₁ ≠ e₂ →
      e₁.2.1 ≠ e₂.2.1 ∧ ¬ G.Adj e₁.2.1 e₂.2.1 := by
    intro e₁ he₁ e₂ he₂ hne
    have h1 : e₁ ∈ E ∧ e₁.1 ∈ I_H ∧ e₁.2.2 ∈ K_H := by simpa [B] using he₁
    have h2 : e₂ ∈ E ∧ e₂.1 ∈ I_H ∧ e₂.2.2 ∈ K_H := by simpa [B] using he₂
    have hp : e₁.1 = e₂.1 ∨ A.Hᶜ.Adj e₁.1 e₂.1 := by
      by_cases heq : e₁.1 = e₂.1
      · exact Or.inl heq
      · exact Or.inr ⟨heq, hI h1.2.1 h2.2.1 heq⟩
    by_contra hbad
    have hconf : e₁.2.1 = e₂.2.1 ∨ G.Adj e₁.2.1 e₂.2.1 := by
      by_cases heq : e₁.2.1 = e₂.2.1
      · exact Or.inl heq
      · right; push Not at hbad; exact hbad heq
    have hres := A.sound (hE e₁ h1.1) (hE e₂ h2.1) hne hp hconf
    have hq : A.H.Adj e₁.2.2 e₂.2.2 := hK h1.2.2 h2.2.2 hres.1
    exact hres.2.2 hq
  let S : Finset V := B.image fun e => e.2.1
  have hcard : S.card = B.card := by
    apply Finset.card_image_of_injOn
    intro e₁ he₁ e₂ he₂ hsym
    by_contra hne
    exact (hsep e₁ he₁ e₂ he₂ hne).1 hsym
  have hind : G.IsIndepSet (S : Set V) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨e₁, he₁, rfl⟩
    rcases hy with ⟨e₂, he₂, rfl⟩
    exact (hsep e₁ he₁ e₂ he₂ (fun h => hxy (congrArg (fun t => t.2.1) h))).2 hadj
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **Catalytic Imperfection Ceiling (Mind 1 Theorem 4B.1 — `Zero sorry`):**
Let `M(p, q) = #{x | (p, x, q) ∈ E}` be the transition multiplicity matrix of a finite
`CatalyticAutomaton G Q`. For ANY nonnegative vector `y : Q → ℝ` obeying `ρ · y p ≤ ∑_q M(p, q) y q`,
ANY independent set `I_H` of `H`, and ANY weighted clique cover `y q ≤ ∑_{i : q ∈ K_i} w i`
(`w i ≥ 0`, each `K_i` a clique of `H`), we have:
`ρ · (∑_{p ∈ I_H} y p) ≤ α(G) · (∑_i w i)`! -/
theorem catalytic_imperfection_ceiling
    {V Q ι : Type*} [Fintype V] [Fintype Q] [Fintype ι] [DecidableEq V] [DecidableEq Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (E : Finset (Q × V × Q)) (hE : ∀ e ∈ E, e ∈ A.edges)
    (y : Q → ℝ) (ρ : ℝ)
    (heig : ∀ p : Q, ρ * y p ≤ ∑ q : Q, ((E.filter fun e => e.1 = p ∧ e.2.2 = q).card : ℝ) * y q)
    (I_H : Finset Q) (hI : A.H.IsIndepSet (I_H : Set Q))
    (K : ι → Finset Q) (hK : ∀ i, A.H.IsClique (K i : Set Q))
    (w : ι → ℝ) (hw_nn : ∀ i, 0 ≤ w i)
    (hcov : ∀ q : Q, y q ≤ ∑ i : ι, if q ∈ K i then w i else 0) :
    ρ * (∑ p ∈ I_H, y p) ≤ (G.indepNum : ℝ) * (∑ i : ι, w i) := by
  let M : Q → Q → ℝ := fun p q => ((E.filter fun e => e.1 = p ∧ e.2.2 = q).card : ℝ)
  have hM_nn : ∀ p q, 0 ≤ M p q := fun p q => Nat.cast_nonneg _
  have hblk : ∀ i : ι, (∑ p ∈ I_H, ∑ q ∈ K i, M p q) ≤ (G.indepNum : ℝ) := by
    intro i
    have hnat : (∑ p ∈ I_H, ∑ q ∈ K i, (E.filter fun e => e.1 = p ∧ e.2.2 = q).card) =
        (E.filter fun e => e.1 ∈ I_H ∧ e.2.2 ∈ K i).card := by
      have h1 : ∀ p ∈ I_H, (∑ q ∈ K i, (E.filter fun e => e.1 = p ∧ e.2.2 = q).card) =
          (E.filter fun e => e.1 = p ∧ e.2.2 ∈ K i).card := by
        intro p _
        have hbi : (E.filter fun e => e.1 = p ∧ e.2.2 ∈ K i) =
            (K i).biUnion (fun q => E.filter fun e => e.1 = p ∧ e.2.2 = q) := by
          ext e; simp; tauto
        rw [hbi, Finset.card_biUnion]
        intro q₁ _ q₂ _ hne
        show Disjoint _ _
        rw [Finset.disjoint_left]
        intro e h1 h2
        simp only [Finset.mem_filter] at h1 h2
        exact hne (h1.2.2.symm.trans h2.2.2)
      rw [Finset.sum_congr rfl h1]
      have hbi2 : (E.filter fun e => e.1 ∈ I_H ∧ e.2.2 ∈ K i) =
          I_H.biUnion (fun p => E.filter fun e => e.1 = p ∧ e.2.2 ∈ K i) := by
        ext e; simp; tauto
      rw [hbi2, Finset.card_biUnion]
      intro p₁ _ p₂ _ hne
      show Disjoint _ _
      rw [Finset.disjoint_left]
      intro e h1 h2
      simp only [Finset.mem_filter] at h1 h2
      exact hne (h1.2.1.symm.trans h2.2.1)
    have hcast : (∑ p ∈ I_H, ∑ q ∈ K i, M p q) =
        ((E.filter fun e => e.1 ∈ I_H ∧ e.2.2 ∈ K i).card : ℝ) := by
      dsimp [M]; exact_mod_cast hnat
    rw [hcast]
    exact_mod_cast catalytic_block_indep A E hE I_H (K i) hI (hK i)
  have hswap : ∀ p : Q,
      (∑ q : Q, M p q * (∑ i : ι, if q ∈ K i then w i else 0)) =
        ∑ i : ι, w i * ∑ q ∈ K i, M p q := by
    intro p
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro i _
    have hrew : (∑ q : Q, M p q * if q ∈ K i then w i else 0) =
        ∑ q : Q, if q ∈ K i then w i * M p q else 0 :=
      Finset.sum_congr rfl fun q _ => by split_ifs <;> ring
    have hflt : Finset.univ.filter (fun q => q ∈ K i) = K i := by ext q; simp
    rw [hrew, ← Finset.sum_filter, hflt, ← Finset.mul_sum]
  calc
    ρ * (∑ p ∈ I_H, y p) = ∑ p ∈ I_H, ρ * y p := by rw [Finset.mul_sum]
    _ ≤ ∑ p ∈ I_H, ∑ q : Q, M p q * y q := Finset.sum_le_sum fun p _ => heig p
    _ ≤ ∑ p ∈ I_H, ∑ q : Q, M p q * (∑ i : ι, if q ∈ K i then w i else 0) := by
          apply Finset.sum_le_sum; intro p _
          apply Finset.sum_le_sum; intro q _
          exact mul_le_mul_of_nonneg_left (hcov q) (hM_nn p q)
    _ = ∑ p ∈ I_H, ∑ i : ι, w i * ∑ q ∈ K i, M p q := by simp_rw [hswap]
    _ = ∑ i : ι, w i * (∑ p ∈ I_H, ∑ q ∈ K i, M p q) := by
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro i _
          rw [← Finset.mul_sum]
    _ ≤ ∑ i : ι, w i * (G.indepNum : ℝ) := by
          apply Finset.sum_le_sum; intro i _
          exact mul_le_mul_of_nonneg_left (hblk i) (hw_nn i)
    _ = (G.indepNum : ℝ) * (∑ i : ι, w i) := by
          rw [← Finset.sum_mul, mul_comm]

/-- **Perfect-Catalyst Collapse Corollary (`Zero sorry`):**
Whenever the weighted clique-cover total equals the weighted independent-set sum
`∑ w_i = ∑_{p ∈ I_H} y_p > 0` (exact for ALL perfect graphs `H` by the Strong Perfect Graph
Theorem), `ρ ≤ α(G)` unconditionally, regardless of `A(H)` or total edge count `|E|`! -/
theorem perfect_catalyst_collapse
    {V Q ι : Type*} [Fintype V] [Fintype Q] [Fintype ι] [DecidableEq V] [DecidableEq Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (E : Finset (Q × V × Q)) (hE : ∀ e ∈ E, e ∈ A.edges)
    (y : Q → ℝ) (ρ : ℝ)
    (heig : ∀ p : Q, ρ * y p ≤ ∑ q : Q, ((E.filter fun e => e.1 = p ∧ e.2.2 = q).card : ℝ) * y q)
    (I_H : Finset Q) (hI : A.H.IsIndepSet (I_H : Set Q))
    (K : ι → Finset Q) (hK : ∀ i, A.H.IsClique (K i : Set Q))
    (w : ι → ℝ) (hw_nn : ∀ i, 0 ≤ w i)
    (hcov : ∀ q : Q, y q ≤ ∑ i : ι, if q ∈ K i then w i else 0)
    (hpos : 0 < ∑ p ∈ I_H, y p)
    (hperf : ∑ i : ι, w i = ∑ p ∈ I_H, y p) :
    ρ ≤ (G.indepNum : ℝ) := by
  have h := catalytic_imperfection_ceiling A E hE y ρ heig I_H hI K hK w hw_nn hcov
  rw [hperf] at h
  nlinarith

/-! ## Section 2: `VL-CAT-JOIN` Layer-Synchronized Soundness (Mind 1 Thm 1.2 — `Zero sorry`) -/

/-- A bipartite variable-length catalytic join `(H_A, H_B, E_AB, E_BA)` emitting `dA`-blocks on
`A → B` (`E_AB ⊆ Q_A × G^dA × Q_B`, independent in `H_Aᶜ ⊠ G^dA ⊠ H_B`) and `dB`-blocks on
`B → A` (`E_BA ⊆ Q_B × G^dB × Q_A`, independent in `H_Bᶜ ⊠ G^dB ⊠ H_A`). -/
structure VLCatJoin {V : Type*} (G : SimpleGraph V) (QA QB : Type*) (dA dB : ℕ) where
  HA : SimpleGraph QA
  HB : SimpleGraph QB
  E_AB : Set (QA × (Fin dA → V) × QB)
  E_BA : Set (QB × (Fin dB → V) × QA)
  sound_AB : ∀ ⦃e₁ e₂⦄, e₁ ∈ E_AB → e₂ ∈ E_AB → e₁ ≠ e₂ →
    (e₁.1 = e₂.1 ∨ HAᶜ.Adj e₁.1 e₂.1) →
    (e₁.2.1 = e₂.2.1 ∨ (strongPowPi G dA).Adj e₁.2.1 e₂.2.1) →
    e₁.2.2 ≠ e₂.2.2 ∧ HBᶜ.Adj e₁.2.2 e₂.2.2
  sound_BA : ∀ ⦃e₁ e₂⦄, e₁ ∈ E_BA → e₂ ∈ E_BA → e₁ ≠ e₂ →
    (e₁.1 = e₂.1 ∨ HBᶜ.Adj e₁.1 e₂.1) →
    (e₁.2.1 = e₂.2.1 ∨ (strongPowPi G dB).Adj e₁.2.1 e₂.2.1) →
    e₁.2.2 ≠ e₂.2.2 ∧ HAᶜ.Adj e₁.2.2 e₂.2.2

/-- **Layer-Synchronized `VL-CAT-JOIN` Composition Soundness (Mind 1 Thm 1.2 — `Zero sorry`):**
Any two-step round-trip `(p, u, r) ∈ E_AB`, `(r, v, q) ∈ E_BA` on a `VLCatJoin` forms a
sound `CatalyticAutomaton` over `(strongPowPi G dA) ⊠ (strongPowPi G dB)` on state set `QA`! -/
def vlCatJoin_roundTrip_automaton {V QA QB : Type*} {G : SimpleGraph V} {dA dB : ℕ}
    (J : VLCatJoin G QA QB dA dB) :
    CatalyticAutomaton (strongProd (strongPowPi G dA) (strongPowPi G dB)) QA where
  H := J.HA
  edges := { e | ∃ r : QB, (e.1, e.2.1.1, r) ∈ J.E_AB ∧ (r, e.2.1.2, e.2.2) ∈ J.E_BA }
  sound := by
    intro e₁ e₂ ⟨r₁, hab₁, hba₁⟩ ⟨r₂, hab₂, hba₂⟩ hne hp hconf
    have hconf_pair :
        (e₁.2.1.1 = e₂.2.1.1 ∨ (strongPowPi G dA).Adj e₁.2.1.1 e₂.2.1.1) ∧
        (e₁.2.1.2 = e₂.2.1.2 ∨ (strongPowPi G dB).Adj e₁.2.1.2 e₂.2.1.2) :=
      eq_or_strongProd_adj.mp hconf
    by_cases hstep1 : (e₁.1, e₁.2.1.1, r₁) = (e₂.1, e₂.2.1.1, r₂)
    · have hr : r₁ = r₂ := congrArg (fun t => t.2.2) hstep1
      have hne2 : (r₁, e₁.2.1.2, e₁.2.2) ≠ (r₂, e₂.2.1.2, e₂.2.2) := by
        intro hstep2
        apply hne
        have hp_eq : e₁.1 = e₂.1 := congrArg (fun t => t.1) hstep1
        have hu_eq : e₁.2.1.1 = e₂.2.1.1 := congrArg (fun t => t.2.1) hstep1
        have hv_eq : e₁.2.1.2 = e₂.2.1.2 := congrArg (fun t => t.2.1) hstep2
        have hq_eq : e₁.2.2 = e₂.2.2 := congrArg (fun t => t.2.2) hstep2
        cases e₁ with | mk p₁ uvq₁ =>
        cases uvq₁ with | mk uv₁ q₁ =>
        cases uv₁ with | mk u₁ v₁ =>
        cases e₂ with | mk p₂ uvq₂ =>
        cases uvq₂ with | mk uv₂ q₂ =>
        cases uv₂ with | mk u₂ v₂ =>
        simp only at hp_eq hu_eq hv_eq hq_eq
        subst hp_eq; subst hu_eq; subst hv_eq; subst hq_eq; rfl
      exact J.sound_BA hba₁ hba₂ hne2 (Or.inl hr) hconf_pair.2
    · have hmid := J.sound_AB hab₁ hab₂ hstep1 hp hconf_pair.1
      have hne2 : (r₁, e₁.2.1.2, e₁.2.2) ≠ (r₂, e₂.2.1.2, e₂.2.2) := fun h =>
        hmid.1 (congrArg (fun t => t.1) h)
      exact J.sound_BA hba₁ hba₂ hne2 (Or.inr hmid.2) hconf_pair.2

/-! ## Section 3: Wall 31C — Dislocation & Polar Barriers (Mind 2 Thms 3A, 3C & `C₂₁` — `Zero sorry`) -/

/-- Cyclic step index `(t + 1) mod m` on `Fin m`. -/
def finNext {m : ℕ} (hm : 0 < m) (t : Fin m) : Fin m :=
  ⟨(t.val + 1) % m, Nat.mod_lt _ hm⟩

/-- Cyclic step map `t ↦ (t + 1) mod m` is a bijection on `Fin m`, so cyclic differences telescope to `0`. -/
lemma sum_cyclic_diff_eq_zero {m : ℕ} (hm : 0 < m) (f : Fin m → ℝ) :
    ∑ t : Fin m, (f (finNext hm t) - f t) = 0 := by
  rw [Finset.sum_sub_distrib]
  have hbij : ∑ t : Fin m, f (finNext hm t) = ∑ t : Fin m, f t := by
    apply Finset.sum_bij (fun t _ => finNext hm t)
    · intro _ _; exact Finset.mem_univ _
    · intro a _ b _ hab
      have hval : (a.val + 1) % m = (b.val + 1) % m := congrArg Fin.val hab
      apply Fin.ext
      by_cases ha : a.val + 1 = m <;> by_cases hb : b.val + 1 = m
      · omega
      · rw [ha, Nat.mod_self, Nat.mod_eq_of_lt (by omega)] at hval; omega
      · rw [hb, Nat.mod_self, Nat.mod_eq_of_lt (by omega)] at hval; omega
      · rw [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at hval; omega
    · intro y _
      by_cases hy : y.val = 0
      · refine ⟨⟨m - 1, by omega⟩, Finset.mem_univ _, Fin.ext ?_⟩
        simp [finNext, hy, Nat.sub_add_cancel hm]
      · refine ⟨⟨y.val - 1, by omega⟩, Finset.mem_univ _, Fin.ext ?_⟩
        simp only [finNext]
        rw [Nat.sub_add_cancel (by omega), Nat.mod_eq_of_lt y.isLt]
    · intro _ _; rfl
  linarith

/-- **Generalized `k`-Coordinate Sawtooth Threshold (Mind 2 Theorem 3C — `Zero sorry`):**
Let `m > 0`, `ε > 0`, `η : J → ℝ` (`η j ≥ 0`), and let `δ : Fin m → J → ℝ` be ANY cyclic
shift bounded by `|δ t j| ≤ ε` such that at every cycle step `t : Fin m`, some assigned
coordinate `assign t : J` achieves signed jump `η (assign t) ≤ δ (t + 1) (assign t) - δ t (assign t)`.
Then `1 ≤ ∑ j : J, (2 * ε) / (η j + 2 * ε)`! -/
theorem generalized_sawtooth_threshold {m : ℕ} {J : Type*} [Fintype J] [DecidableEq J]
    (hm : 0 < m) {ε : ℝ} (hε : 0 < ε) (η : J → ℝ) (hη : ∀ j, 0 ≤ η j)
    (δ : Fin m → J → ℝ) (hbnd : ∀ t j, |δ t j| ≤ ε)
    (assign : Fin m → J)
    (hstep : ∀ t : Fin m, η (assign t) ≤ δ (finNext hm t) (assign t) - δ t (assign t)) :
    (1 : ℝ) ≤ ∑ j : J, (2 * ε) / (η j + 2 * ε) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm
  let cnt : J → ℕ := fun j => (Finset.univ.filter fun t : Fin m => assign t = j).card
  have hcnt_bound : ∀ j : J, ((cnt j : ℝ) / (m : ℝ)) ≤ (2 * ε) / (η j + 2 * ε) := by
    intro j
    have hden_pos : 0 < η j + 2 * ε := by linarith [hη j]
    have hsum0 : ∑ t : Fin m, (δ (finNext hm t) j - δ t j) = 0 :=
      sum_cyclic_diff_eq_zero hm (fun t => δ t j)
    have hlb : ∑ t : Fin m, (if assign t = j then η j else -(2 * ε)) ≤
        ∑ t : Fin m, (δ (finNext hm t) j - δ t j) := by
      apply Finset.sum_le_sum; intro t _
      split_ifs with h
      · rw [← h]; exact hstep t
      · have h1 := (abs_le.mp (hbnd (finNext hm t) j)).1
        have h2 := (abs_le.mp (hbnd t j)).2
        linarith
    have heval : (∑ t : Fin m, if assign t = j then η j else -(2 * ε)) =
        (cnt j : ℝ) * (η j + 2 * ε) - (m : ℝ) * (2 * ε) := by
      have hrew : ∀ t : Fin m, (if assign t = j then η j else -(2 * ε)) =
          (if assign t = j then η j + 2 * ε else 0) - 2 * ε := fun t => by
        split_ifs <;> ring
      simp_rw [hrew, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
          nsmul_eq_mul, ← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
      rfl
    rw [heval, hsum0] at hlb
    rw [div_le_div_iff₀ hm_pos hden_pos]
    linarith
  have hcnt_sum : (∑ j : J, (cnt j : ℝ) / (m : ℝ)) = 1 := by
    simp_rw [div_eq_mul_inv]
    rw [← Finset.sum_mul]
    have hnat : (∑ j : J, cnt j) = m := by
      have h := Finset.card_eq_sum_card_fiberwise (f := assign) (s := Finset.univ) (t := Finset.univ)
        (fun _ _ => Finset.mem_univ _)
      simpa [cnt] using h.symm
    have hcast : (∑ j : J, (cnt j : ℝ)) = (m : ℝ) := by exact_mod_cast hnat
    rw [hcast, mul_inv_cancel₀ hm_pos.ne']
  calc
    (1 : ℝ) = ∑ j : J, (cnt j : ℝ) / (m : ℝ) := hcnt_sum.symm
    _ ≤ ∑ j : J, (2 * ε) / (η j + 2 * ε) := Finset.sum_le_sum fun j _ => hcnt_bound j

/-- **Telescoping Coordinate-Lock (Mind 2 Theorem 3A — 1-Line Corollary of Thm 3C, `Zero sorry`):**
When only `1` coordinate is active (`J = Unit`) with strict gap `η > 0`, NO bounded cyclic
dislocation can resolve the short vector (`(2ε)/(η + 2ε) < 1`). -/
theorem telescoping_coordinate_lock {m : ℕ} (hm : 0 < m) {ε η : ℝ}
    (hε : 0 < ε) (hη : 0 < η)
    (δ : Fin m → ℝ) (hbnd : ∀ t, |δ t| ≤ ε) :
    ¬ (∀ t : Fin m, η ≤ δ (finNext hm t) - δ t) := by
  intro hall
  have h := generalized_sawtooth_threshold (J := Unit) hm hε (fun _ => η) (fun _ => hη.le)
    (fun t _ => δ t) (fun t _ => hbnd t) (fun _ => ()) (fun t => hall t)
  simp only [Finset.univ_unique, PUnit.default_eq_unit, Finset.sum_singleton] at h
  have hden : 0 < η + 2 * ε := by linarith
  have hlt : (2 * ε) / (η + 2 * ε) < 1 := (div_lt_one hden).mpr (by linarith)
  linarith

/-- Explicit `10`-element independent set of `C₇²` extracted from Mind 2's 7-Fiber Polar `C₂₁`. -/
def polarC21Indep10 : Array (Nat × Nat) :=
  #[(0, 0), (2, 0), (4, 6), (6, 5), (1, 5), (3, 4), (5, 3), (0, 3), (2, 2), (4, 1)]

def c7AdjPair (a b : Nat × Nat) : Bool :=
  let d1 := (a.1 + 7 - b.1) % 7
  let d2 := (a.2 + 7 - b.2) % 7
  (d1 == 0 || d1 == 1 || d1 == 6) && (d2 == 0 || d2 == 1 || d2 == 6)

/-- **7-Fiber Polar `C₂₁` `10`-IS Verification (`Zero sorry`, `decide`):**
Certifies all `10` vertices are distinct and pairwise non-adjacent in `C₇²` (breaking
`GL₂(𝔽₇)` Theorem 2A's `3.0` product ceiling to `√10`). -/
theorem polar_C21_indep10 :
    (List.range 10).all (fun i =>
      (List.range 10).all fun j =>
        if i == j then true else !(c7AdjPair polarC21Indep10[i]! polarC21Indep10[j]!)) = true := by
  decide

/-! ## Section 4: Machine-Checked Round 4B All-Time Catalytic Record `VT_C5` (`Zero sorry`) -/

/-- Exact `47` triples `(p, sym, q)` of Mind 1's Round 4B all-time catalytic record `VT_C5`
(`strikes/r4b_k2_VT_C5.json`, `Q = Fin 5`, `H = C₅`, `G = C₇²`, `|E| = 47 < 50`, `ρ = 10.288514`). -/
def vtC5Triples : List (Fin 5 × Fin 49 × Fin 5) :=
  [ (2, 9, 3), (4, 22, 0), (0, 20, 4), (4, 12, 3), (0, 11, 4), (0, 9, 0), (3, 19, 2),
    (3, 17, 2), (3, 25, 0), (3, 43, 0), (4, 45, 3), (0, 33, 3), (2, 33, 0), (2, 0, 0),
    (3, 46, 3), (0, 44, 3), (0, 4, 1), (2, 0, 3), (3, 38, 0), (0, 28, 0), (4, 24, 4),
    (3, 8, 3), (2, 31, 1), (4, 47, 0), (2, 47, 3), (0, 31, 3), (1, 31, 2), (1, 41, 3),
    (4, 26, 3), (3, 6, 0), (3, 40, 0), (0, 22, 3), (3, 23, 0), (1, 8, 0), (0, 35, 3),
    (3, 6, 3), (4, 14, 3), (4, 29, 3), (1, 43, 3), (1, 10, 4), (1, 27, 0), (0, 14, 1),
    (4, 12, 0), (4, 35, 0), (4, 17, 1), (1, 3, 1), (2, 44, 0) ]

def c5AdjBool (a b : Fin 5) : Bool :=
  let d := (a.val + 5 - b.val) % 5
  d == 1 || d == 4

def c7SqClosedAdjBool (x y : Fin 49) : Bool :=
  let d1 := (x.val / 7 + 7 - y.val / 7) % 7
  let d2 := (x.val % 7 + 7 - y.val % 7) % 7
  (d1 == 0 || d1 == 1 || d1 == 6) && (d2 == 0 || d2 == 1 || d2 == 6)

/-- Simple graph `C₅` on `Fin 5`. -/
def graphC5 : SimpleGraph (Fin 5) where
  Adj a b := c5AdjBool a b = true
  symm := ⟨fun a b h => by revert a b h; decide⟩
  loopless := ⟨fun a h => by revert a h; decide⟩

/-- Simple graph `C₇²` on `Fin 49` (`x ↦ (x/7, x%7)`). -/
def graphC7Sq : SimpleGraph (Fin 49) where
  Adj x y := x ≠ y ∧ c7SqClosedAdjBool x y = true
  symm := ⟨fun x y h => by revert x y h; decide⟩
  loopless := ⟨fun x h => h.1 rfl⟩

/-- Exact `47`-triple cardinality & zero-conflict verification (`decide`). -/
theorem vtC5Triples_length : vtC5Triples.length = 47 := by decide
theorem vtC5Triples_nodup : vtC5Triples.Nodup := by decide

theorem vtC5_sound_check :
    vtC5Triples.all (fun e₁ =>
      vtC5Triples.all fun e₂ =>
        if e₁ == e₂ then true
        else if (e₁.1 == e₂.1 || !c5AdjBool e₁.1 e₂.1) && c7SqClosedAdjBool e₁.2.1 e₂.2.1
             then (e₁.2.2 != e₂.2.2) && !c5AdjBool e₁.2.2 e₂.2.2
             else true) = true := by
  decide

/-- Concrete `CatalyticAutomaton graphC7Sq (Fin 5)` for Round 4B's `VT_C5` record (`0 sorry`). -/
def vtC5Automaton : CatalyticAutomaton graphC7Sq (Fin 5) where
  H := graphC5
  edges := { e | e ∈ vtC5Triples }
  sound := by
    intro e₁ e₂ h₁ h₂ hne hp hconf
    have hall := List.all_eq_true.mp vtC5_sound_check e₁ h₁
    have hpair := List.all_eq_true.mp hall e₂ h₂
    have hne_b : (e₁ == e₂) = false := beq_false_of_ne hne
    have hp_b : (e₁.1 == e₂.1 || !c5AdjBool e₁.1 e₂.1) = true := by
      rcases hp with heq | hadj
      · simp [heq]
      · have hnot : c5AdjBool e₁.1 e₂.1 = false := Bool.eq_false_iff.mpr hadj.2
        simp [hnot]
    have hc_b : c7SqClosedAdjBool e₁.2.1 e₂.2.1 = true := by
      rcases hconf with heq | hadj
      · rw [heq]; generalize e₂.2.1 = x; revert x; decide
      · exact hadj.2
    rw [hne_b, hp_b, hc_b] at hpair
    simp only [Bool.false_eq_true, ↓reduceIte, Bool.and_true, Bool.and_eq_true,
      bne_iff_ne, Bool.not_eq_true'] at hpair
    exact ⟨hpair.1, hpair.1, by simp [graphC5, hpair.2]⟩

/-- Exact `5 × 5` transition multiplicity matrix `M_{VT_C5}` of `vtC5Triples`. -/
def vtC5Mat (p q : Fin 5) : ℕ :=
  (vtC5Triples.filter fun e => e.1 == p && e.2.2 == q).length

/-- Exact matrix powers `M^m` of `vtC5Mat`. -/
def vtC5MatPow : ℕ → Fin 5 → Fin 5 → ℕ
  | 0, p, q => if p = q then 1 else 0
  | m + 1, p, q => ∑ r : Fin 5, vtC5Mat p r * vtC5MatPow m r q

/-- Positive integer Collatz–Wielandt eigenvector `v > 0` certifying `ρ(M) > 10.2885`. -/
def vtC5Vec : Fin 5 → ℕ := ![1636493, 1000000, 1051316, 1635668, 1692877]

/-- **Collatz–Wielandt Certificate & 2-Step Primitivity (`Zero sorry`, `decide`):**
Every row obeys `102885 · v_p ≤ 10000 · (M v)_p`, and every entry of `M²` is `≥ 2`. -/
theorem vtC5_collatz_wielandt :
    ∀ p : Fin 5, 102885 * vtC5Vec p ≤ 10000 * ∑ q : Fin 5, vtC5Mat p q * vtC5Vec q := by
  decide

theorem vtC5_prim2 : ∀ p q : Fin 5, 2 ≤ vtC5MatPow 2 p q := by
  decide

theorem vtC5Vec_le_max : ∀ q : Fin 5, vtC5Vec q ≤ 1692877 := by
  decide

/-- Inductive Collatz–Wielandt power growth: `102885^m · v_p ≤ 10000^m · (M^m v)_p`. -/
lemma vtC5_pow_collatz (m : ℕ) :
    ∀ p : Fin 5, 102885 ^ m * vtC5Vec p ≤ 10000 ^ m * ∑ q : Fin 5, vtC5MatPow m p q * vtC5Vec q := by
  induction m with
  | zero =>
    intro p; simp [vtC5MatPow]
  | succ m ih =>
    intro p
    calc
      102885 ^ (m + 1) * vtC5Vec p
          = 102885 ^ m * (102885 * vtC5Vec p) := by ring
      _ ≤ 102885 ^ m * (10000 * ∑ r : Fin 5, vtC5Mat p r * vtC5Vec r) :=
            Nat.mul_le_mul_left _ (vtC5_collatz_wielandt p)
      _ = 10000 * ∑ r : Fin 5, vtC5Mat p r * (102885 ^ m * vtC5Vec r) := by
            rw [← mul_assoc, mul_comm (102885 ^ m) 10000, mul_assoc, Finset.mul_sum]
            congr 1
            apply Finset.sum_congr rfl; intro r _; ring
      _ ≤ 10000 * ∑ r : Fin 5, vtC5Mat p r * (10000 ^ m * ∑ q : Fin 5, vtC5MatPow m r q * vtC5Vec q) := by
            apply Nat.mul_le_mul_left
            apply Finset.sum_le_sum; intro r _
            exact Nat.mul_le_mul_left _ (ih r)
      _ = 10000 ^ (m + 1) * ∑ q : Fin 5, vtC5MatPow (m + 1) p q * vtC5Vec q := by
            simp only [vtC5MatPow, Finset.sum_mul, Finset.mul_sum]
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro r _
            apply Finset.sum_congr rfl; intro q _; ring

/-- Matrix-power multiplication `M^{m+k}_{p,q} = ∑_r M^m_{p,r} M^k_{r,q}`. -/
lemma vtC5MatPow_add (m k : ℕ) :
    ∀ p q : Fin 5, vtC5MatPow (m + k) p q = ∑ r : Fin 5, vtC5MatPow m p r * vtC5MatPow k r q := by
  induction m with
  | zero =>
    intro p q; simp [vtC5MatPow]
  | succ m ih =>
    intro p q
    have hsucc : m + 1 + k = (m + k) + 1 := by omega
    rw [hsucc, vtC5MatPow]
    simp_rw [ih, vtC5MatPow, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro r _
    apply Finset.sum_congr rfl; intro s _; ring

/-- Strict exponential lower bound on diagonal closed-walk counts `(M^{m+2})_{0,0}`! -/
lemma vtC5_diag_lower (m : ℕ) :
    2 * 102885 ^ m * 1636493 ≤ 1692877 * 10000 ^ m * vtC5MatPow (m + 2) 0 0 := by
  have hcw := vtC5_pow_collatz m 0
  have hv0 : vtC5Vec 0 = 1636493 := rfl
  rw [hv0] at hcw
  have hsum_le : (∑ r : Fin 5, vtC5MatPow m 0 r * vtC5Vec r) ≤
      1692877 * ∑ r : Fin 5, vtC5MatPow m 0 r := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum; intro r _
    rw [mul_comm]
    exact Nat.mul_le_mul_right _ (vtC5Vec_le_max r)
  have hdiag : 2 * (∑ r : Fin 5, vtC5MatPow m 0 r) ≤ vtC5MatPow (m + 2) 0 0 := by
    rw [vtC5MatPow_add m 2 0 0, Finset.mul_sum]
    apply Finset.sum_le_sum; intro r _
    rw [mul_comm]
    exact Nat.mul_le_mul_left _ (vtC5_prim2 r 0)
  calc
    2 * 102885 ^ m * 1636493 = 2 * (102885 ^ m * 1636493) := by ring
    _ ≤ 2 * (10000 ^ m * ∑ r : Fin 5, vtC5MatPow m 0 r * vtC5Vec r) :=
          Nat.mul_le_mul_left 2 hcw
    _ ≤ 2 * (10000 ^ m * (1692877 * ∑ r : Fin 5, vtC5MatPow m 0 r)) :=
          Nat.mul_le_mul_left 2 (Nat.mul_le_mul_left _ hsum_le)
    _ = 1692877 * 10000 ^ m * (2 * ∑ r : Fin 5, vtC5MatPow m 0 r) := by ring
    _ ≤ 1692877 * 10000 ^ m * vtC5MatPow (m + 2) 0 0 :=
          Nat.mul_le_mul_left _ hdiag

/-- Exact explicit list of all length-`m` valid walks from `p` to `q` in `vtC5Triples`,
represented as lists of transitions. -/
def vtC5WalkList : ℕ → Fin 5 → Fin 5 → List (List (Fin 5 × Fin 49 × Fin 5))
  | 0, p, q => if p = q then [[]] else []
  | m + 1, p, q =>
      (vtC5Triples.filter fun e => e.1 == p).flatMap fun e =>
        (vtC5WalkList m e.2.2 q).map fun w => e :: w

lemma vtC5WalkList_length (m : ℕ) :
    ∀ p q : Fin 5, (vtC5WalkList m p q).length = vtC5MatPow m p q := by
  induction m with
  | zero =>
    intro p q; by_cases h : p = q <;> simp [vtC5WalkList, vtC5MatPow, h]
  | succ m ih =>
    intro p q
    simp only [vtC5WalkList, vtC5MatPow, List.length_flatMap]
    have hlen : ∀ e : Fin 5 × Fin 49 × Fin 5,
        ((vtC5WalkList m e.2.2 q).map (fun w => e :: w)).length = vtC5MatPow m e.2.2 q := by
      intro e; rw [List.length_map, ih]
    simp only [hlen]
    have hsum : ∀ (L : List (Fin 5 × Fin 49 × Fin 5)),
        (L.map fun e => vtC5MatPow m e.2.2 q).sum =
        ∑ r : Fin 5, (L.filter fun e => e.2.2 == r).length * vtC5MatPow m r q := by
      intro L
      induction L with
      | nil => simp
      | cons hd tl ihL =>
        simp only [List.map_cons, List.sum_cons, ihL, List.filter_cons]
        have hsplit : (∑ r : Fin 5, (if (hd.2.2 == r) = true then hd :: tl.filter (fun e => e.2.2 == r)
            else tl.filter (fun e => e.2.2 == r)).length * vtC5MatPow m r q) =
            (∑ r : Fin 5, (if hd.2.2 = r then vtC5MatPow m r q else 0)) +
            ∑ r : Fin 5, (tl.filter fun e => e.2.2 == r).length * vtC5MatPow m r q := by
          rw [← Finset.sum_add_distrib]
          apply Finset.sum_congr rfl; intro r _
          by_cases hr : hd.2.2 = r
          · simp [hr, Nat.add_mul, add_comm]
          · have hbf : (hd.2.2 == r) = false := beq_false_of_ne hr
            simp [hr, hbf]
        rw [hsplit]; simp
    rw [hsum]
    apply Finset.sum_congr rfl; intro r _
    congr 1
    rw [List.filter_filter]
    congr 1
    apply List.filter_congr
    intro e _
    simp [Bool.and_comm]

lemma vtC5WalkList_nodup (m : ℕ) :
    ∀ p q : Fin 5, (vtC5WalkList m p q).Nodup := by
  induction m with
  | zero =>
    intro p q; by_cases h : p = q <;> simp [vtC5WalkList, h]
  | succ m ih =>
    intro p q
    unfold vtC5WalkList
    rw [List.nodup_flatMap]
    refine ⟨fun e _ => (ih e.2.2 q).map (fun _ _ h => (List.cons.inj h).2), ?_⟩
    exact (vtC5Triples_nodup.filter _).imp_of_mem fun {e₁ e₂} _ _ hne w hw₁ hw₂ => by
      simp only [List.mem_map] at hw₁ hw₂
      rcases hw₁ with ⟨w₁, _, rfl⟩
      rcases hw₂ with ⟨w₂, _, heq⟩
      exact hne (List.cons.inj heq).1.symm

/-- Every list in `vtC5WalkList m p q` has exact length `m`. -/
lemma vtC5WalkList_mem_length (m : ℕ) :
    ∀ p q : Fin 5, ∀ w ∈ vtC5WalkList m p q, w.length = m := by
  induction m with
  | zero =>
    intro p q w hw
    by_cases h : p = q <;> simp [vtC5WalkList, h] at hw
    subst hw; rfl
  | succ m ih =>
    intro p q w hw
    simp only [vtC5WalkList, List.mem_flatMap, List.mem_filter, List.mem_map] at hw
    rcases hw with ⟨e, _, w', hw', rfl⟩
    simp [ih e.2.2 q w' hw']

/-- Every list in `vtC5WalkList m p q` uses edges in `vtC5Triples`, starts at `p`, chains
state-by-state, and ends at `q`. -/
lemma vtC5WalkList_valid (m : ℕ) :
    ∀ p q : Fin 5, ∀ (w : List (Fin 5 × Fin 49 × Fin 5)) (hw : w ∈ vtC5WalkList m p q),
      (∀ e ∈ w, e ∈ vtC5Triples) ∧
      (∀ (i : ℕ) (hi : i < m),
        (w[i]'(by rw [vtC5WalkList_mem_length m p q w hw]; exact hi)).1 =
          (if _ : i = 0 then p
           else (w[i - 1]'(by rw [vtC5WalkList_mem_length m p q w hw]; omega)).2.2)) ∧
      (if hm0 : m = 0 then p = q
       else (w[m - 1]'(by rw [vtC5WalkList_mem_length m p q w hw]; omega)).2.2 = q) := by
  induction m with
  | zero =>
    intro p q w hw
    by_cases h : p = q
    · simp [vtC5WalkList, h] at hw; subst hw
      exact ⟨fun _ hx => by simp at hx, fun _ hi => by omega, by simp [h]⟩
    · simp [vtC5WalkList, h] at hw
  | succ m ih =>
    intro p q w hw
    simp only [vtC5WalkList, List.mem_flatMap, List.mem_filter, List.mem_map] at hw
    rcases hw with ⟨e, ⟨he_mem, he_p⟩, w', hw', rfl⟩
    have hep : e.1 = p := eq_of_beq he_p
    rcases ih e.2.2 q w' hw' with ⟨hmem, hchain, hend⟩
    refine ⟨?_, ?_, ?_⟩
    · intro x hx; rcases List.mem_cons.mp hx with rfl | hx'
      · exact he_mem
      · exact hmem x hx'
    · intro i hi
      cases i with
      | zero => simp [hep]
      | succ j =>
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceDIte, Nat.add_sub_cancel]
        have hj := hchain j (by omega)
        cases j with
        | zero => simpa using hj
        | succ k => simpa using hj
    · simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceDIte, Nat.add_sub_cancel]
      cases m with
      | zero =>
        simp only [↓reduceDIte] at hend
        simpa using hend
      | succ k =>
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceDIte, Nat.add_sub_cancel] at hend
        simpa using hend

/-- Convert any valid walk list in `vtC5WalkList m q₀ q₀` into a `ClosedWalk vtC5Automaton q₀ m`. -/
def walkListToClosedWalk (q₀ : Fin 5) (m : ℕ) (w : List (Fin 5 × Fin 49 × Fin 5))
    (hw : w ∈ vtC5WalkList m q₀ q₀) : ClosedWalk vtC5Automaton q₀ m :=
  let hlen : w.length = m := vtC5WalkList_mem_length m q₀ q₀ w hw
  let hv := vtC5WalkList_valid m q₀ q₀ w hw
  { state := fun j =>
      if h0 : j.val = 0 then q₀
      else (w[j.val - 1]'(by omega)).2.2
    sym := fun i => (w[i.val]'(by omega)).2.1
    start_eq := by simp
    end_eq := by
      cases m with
      | zero => simp
      | succ k =>
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceDIte, Nat.add_sub_cancel]
        have h4 := hv.2.2
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceDIte, Nat.add_sub_cancel] at h4
        exact h4
    step_mem := by
      intro i
      have hi : i.val < m := i.isLt
      have hmem := hv.1 (w[i.val]'(by omega)) (List.getElem_mem _)
      have hfst := hv.2.1 i.val hi
      have hst_eq : (if h0 : i.castSucc.val = 0 then q₀ else (w[i.castSucc.val - 1]'(by omega)).2.2) =
          (w[i.val]'(by omega)).1 := by
        simpa [Fin.val_castSucc] using hfst.symm
      have hnd_eq : (if h0 : i.succ.val = 0 then q₀ else (w[i.succ.val - 1]'(by omega)).2.2) =
          (w[i.val]'(by omega)).2.2 := by
        simp [Fin.val_succ]
      change ((if h0 : i.castSucc.val = 0 then q₀ else (w[i.castSucc.val - 1]'(by omega)).2.2),
              (w[i.val]'(by omega)).2.1,
              (if h0 : i.succ.val = 0 then q₀ else (w[i.succ.val - 1]'(by omega)).2.2)) ∈ vtC5Triples
      rw [hst_eq, hnd_eq]
      exact hmem }

/-- `vtC5MatPow m 0 0 ≤ α(graphC7Sq^⊠m)` for EVERY `m : ℕ` (`Zero sorry`). -/
theorem vtC5_matPow_le_indepNum_sq (m : ℕ) :
    vtC5MatPow m 0 0 ≤ (strongPowPi graphC7Sq m).indepNum := by
  let L := vtC5WalkList m 0 0
  let W : Finset (List (Fin 5 × Fin 49 × Fin 5)) := L.toFinset
  have hW_card : W.card = vtC5MatPow m 0 0 := by
    rw [List.toFinset_card_of_nodup (vtC5WalkList_nodup m 0 0), vtC5WalkList_length]
  let emit : List (Fin 5 × Fin 49 × Fin 5) → (Fin m → Fin 49) :=
    fun w i => if h : i.val < w.length then (w[i.val]'h).2.1 else 0
  let S : Finset (Fin m → Fin 49) := W.image emit
  have hconf_eq : ∀ w₁ ∈ W, ∀ w₂ ∈ W,
      (∀ i : Fin m, emit w₁ i = emit w₂ i ∨ graphC7Sq.Adj (emit w₁ i) (emit w₂ i)) →
      w₁ = w₂ := by
    intro w₁ hw₁ w₂ hw₂ hconf
    have hm1 : w₁ ∈ L := List.mem_toFinset.mp hw₁
    have hm2 : w₂ ∈ L := List.mem_toFinset.mp hw₂
    have hl1 : w₁.length = m := vtC5WalkList_mem_length m 0 0 w₁ hm1
    have hl2 : w₂.length = m := vtC5WalkList_mem_length m 0 0 w₂ hm2
    have hv1 := vtC5WalkList_valid m 0 0 w₁ hm1
    have hv2 := vtC5WalkList_valid m 0 0 w₂ hm2
    let cw₁ := walkListToClosedWalk 0 m w₁ hm1
    let cw₂ := walkListToClosedWalk 0 m w₂ hm2
    have hconf' : ∀ i : Fin m, cw₁.sym i = cw₂.sym i ∨ graphC7Sq.Adj (cw₁.sym i) (cw₂.sym i) := by
      intro i
      have hi1 : i.val < w₁.length := by rw [hl1]; exact i.isLt
      have hi2 : i.val < w₂.length := by rw [hl2]; exact i.isLt
      have h1 : cw₁.sym i = emit w₁ i := by simp [cw₁, walkListToClosedWalk, emit, hi1]
      have h2 : cw₂.sym i = emit w₂ i := by simp [cw₂, walkListToClosedWalk, emit, hi2]
      rw [h1, h2]; exact hconf i
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable vtC5Automaton 0 m cw₁ cw₂ hconf'
    apply List.ext_getElem (hl1.trans hl2.symm)
    intro i hi1 hi2
    have hi : i < m := by omega
    have hsym_i : (w₁[i]'hi1).2.1 = (w₂[i]'hi2).2.1 := by
      simpa [cw₁, cw₂, walkListToClosedWalk] using congrFun hsym ⟨i, hi⟩
    have hfst_i : (w₁[i]'hi1).1 = (w₂[i]'hi2).1 := by
      have hs := congrFun hst ⟨i, by omega⟩
      have h1 := hv1.2.1 i hi
      have h2 := hv2.2.1 i hi
      simp only [cw₁, cw₂, walkListToClosedWalk] at hs
      rw [h1, h2]; exact hs
    have hnd_i : (w₁[i]'hi1).2.2 = (w₂[i]'hi2).2.2 := by
      have hs := congrFun hst ⟨i + 1, by omega⟩
      simpa [cw₁, cw₂, walkListToClosedWalk] using hs
    exact Prod.ext hfst_i (Prod.ext hsym_i hnd_i)
  have hS_card : S.card = W.card := by
    apply Finset.card_image_of_injOn
    intro w₁ hw₁ w₂ hw₂ heq
    exact hconf_eq w₁ hw₁ w₂ hw₂ fun i => Or.inl (congrFun heq i)
  have hS_ind : (strongPowPi graphC7Sq m).IsIndepSet (S : Set (Fin m → Fin 49)) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨w₁, hw₁, rfl⟩
    rcases hy with ⟨w₂, hw₂, rfl⟩
    have hconf := (strongPowPi_adj graphC7Sq m (emit w₁) (emit w₂)).mp hadj |>.2
    exact hxy (congrArg emit (hconf_eq w₁ hw₁ w₂ hw₂ hconf))
  rw [← hW_card, ← hS_card]
  exact hS_ind.card_le_indepNum

/-- Auxiliary exact equivalence for `C₇` closed adjacency on `Fin 7`. -/
lemma cycleGraph7_closedAdj_iff (a b : Fin 7) :
    (a = b ∨ (SimpleGraph.cycleGraph 7).Adj a b) ↔
      ((a.val + 7 - b.val) % 7 = 0 ∨ (a.val + 7 - b.val) % 7 = 1 ∨ (a.val + 7 - b.val) % 7 = 6) := by
  fin_cases a <;> fin_cases b <;> simp [SimpleGraph.cycleGraph] <;> decide

/-- Exact graph isomorphism `graphC7Sq ≃g strongPowPi (cycleGraph 7) 2` (`Zero sorry`). -/
def graphC7SqIso : graphC7Sq ≃g strongPowPi (SimpleGraph.cycleGraph 7) 2 where
  toFun x := ![⟨x.val / 7, by omega⟩, ⟨x.val % 7, by omega⟩]
  invFun f := ⟨(f 0).val * 7 + (f 1).val, by have := (f 0).isLt; have := (f 1).isLt; omega⟩
  left_inv x := Fin.ext (by dsimp; omega)
  right_inv f := by
    funext i; fin_cases i
    · apply Fin.ext; dsimp; have := (f 1).isLt; omega
    · apply Fin.ext; dsimp; have := (f 1).isLt; omega
  map_rel_iff' := by
    intro x y
    change (strongPowPi (SimpleGraph.cycleGraph 7) 2).Adj
        (![⟨x.val / 7, by omega⟩, ⟨x.val % 7, by omega⟩])
        (![⟨y.val / 7, by omega⟩, ⟨y.val % 7, by omega⟩]) ↔ graphC7Sq.Adj x y
    simp only [strongPowPi_adj, Fin.forall_fin_two, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_fin_one, cycleGraph7_closedAdj_iff, graphC7Sq, c7SqClosedAdjBool]
    have hne_iff : (![⟨x.val / 7, by omega⟩, ⟨x.val % 7, by omega⟩] : Fin 2 → Fin 7) ≠
        ![⟨y.val / 7, by omega⟩, ⟨y.val % 7, by omega⟩] ↔ x ≠ y := by
      constructor
      · intro h heq; subst heq; exact h rfl
      · intro h heq; apply h; apply Fin.ext
        have h0 := congrArg Fin.val (congrFun heq 0)
        have h1 := congrArg Fin.val (congrFun heq 1)
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one] at h0 h1
        omega
    rw [hne_iff]
    simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq]
    tauto

/-- Functoriality of `strongPowPi` under graph isomorphism (`Zero sorry`). -/
def strongPowPiCongr {V W : Type} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d where
  toFun f i := e (f i)
  invFun g i := e.symm (g i)
  left_inv f := funext fun i => e.symm_apply_apply (f i)
  right_inv g := funext fun i => e.apply_symm_apply (g i)
  map_rel_iff' := by
    intro f₁ f₂
    simp only [strongPowPi_adj]
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (funext fun i => by rw [h]), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (e.injective heq)
      · exact Or.inr (e.map_rel_iff.mp hadj)
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (funext fun i => e.injective (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (congrArg e heq)
      · exact Or.inr (e.map_rel_iff.mpr hadj)

/-- Exact graph isomorphism `strongPowPi (strongPowPi G 2) m ≃g strongPowPi G (2 * m)` (`Zero sorry`). -/
def strongPowPiTwoMulIso {V : Type} (G : SimpleGraph V) (m : ℕ) :
    strongPowPi (strongPowPi G 2) m ≃g strongPowPi G (2 * m) where
  toFun f j := f ⟨j.val / 2, by omega⟩ ⟨j.val % 2, by omega⟩
  invFun g i k := g ⟨2 * i.val + k.val, by omega⟩
  left_inv f := by
    funext i k
    have h1 : (⟨(2 * i.val + k.val) / 2, by omega⟩ : Fin m) = i := Fin.ext (by dsimp; omega)
    have h2 : (⟨(2 * i.val + k.val) % 2, by omega⟩ : Fin 2) = k := Fin.ext (by dsimp; omega)
    dsimp only; rw [h1, h2]
  right_inv g := by
    funext j
    have h : (⟨2 * (j.val / 2) + j.val % 2, by omega⟩ : Fin (2 * m)) = j :=
      Fin.ext (Nat.div_add_mod j.val 2)
    dsimp only; rw [h]
  map_rel_iff' := by
    intro f₁ f₂
    simp only [strongPowPi_adj]
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun heq => hne (funext fun j => by rw [heq]), fun i => ?_⟩
      by_cases hi : f₁ i = f₂ i
      · exact Or.inl hi
      · right
        refine ⟨hi, fun k => ?_⟩
        have h := hall ⟨2 * i.val + k.val, by omega⟩
        have h1 : (⟨(2 * i.val + k.val) / 2, by omega⟩ : Fin m) = i := Fin.ext (by dsimp; omega)
        have h2 : (⟨(2 * i.val + k.val) % 2, by omega⟩ : Fin 2) = k := Fin.ext (by dsimp; omega)
        simp only [Equiv.coe_fn_mk] at h
        rwa [h1, h2] at h
    · rintro ⟨hne, hall⟩
      refine ⟨?_, fun j => ?_⟩
      · intro heq; apply hne; funext i k
        have h := congrFun heq ⟨2 * i.val + k.val, by omega⟩
        have h1 : (⟨(2 * i.val + k.val) / 2, by omega⟩ : Fin m) = i := Fin.ext (by dsimp; omega)
        have h2 : (⟨(2 * i.val + k.val) % 2, by omega⟩ : Fin 2) = k := Fin.ext (by dsimp; omega)
        simp only [Equiv.coe_fn_mk] at h
        rwa [h1, h2] at h
      · rcases hall ⟨j.val / 2, by omega⟩ with heq | ⟨_, hadj⟩
        · exact Or.inl (congrFun heq ⟨j.val % 2, by omega⟩)
        · exact hadj ⟨j.val % 2, by omega⟩

/-- **END-TO-END MACHINE-CHECKED `VT_C5` SHANNON CAPACITY RECORD (`Zero sorry`):**
From the `47` raw triples of `r4b_k2_VT_C5.json`, proves
`(33 : ℝ) ^ (1 / 3 : ℝ) < Real.sqrt (102885 / 10000) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`! -/
theorem vtC5_certified_shannonCapacity_lower :
    (33 : ℝ) ^ ((1 : ℝ) / 3) < Real.sqrt ((102885 : ℝ) / 10000) ∧
      Real.sqrt ((102885 : ℝ) / 10000) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  constructor
  · have h6 : ((33 : ℝ) ^ ((1 : ℝ) / 3)) ^ 6 < (Real.sqrt ((102885 : ℝ) / 10000)) ^ 6 := by
      have hl : ((33 : ℝ) ^ ((1 : ℝ) / 3)) ^ 6 = 33 ^ 2 := by
        rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)]
        norm_num
      have hr : (Real.sqrt ((102885 : ℝ) / 10000)) ^ 6 = ((102885 : ℝ) / 10000) ^ 3 := by
        have hsq : Real.sqrt ((102885 : ℝ) / 10000) ^ 2 = (102885 : ℝ) / 10000 :=
          Real.sq_sqrt (by norm_num)
        calc
          Real.sqrt ((102885 : ℝ) / 10000) ^ 6 = (Real.sqrt ((102885 : ℝ) / 10000) ^ 2) ^ 3 := by ring
          _ = ((102885 : ℝ) / 10000) ^ 3 := by rw [hsq]
      rw [hl, hr]; norm_num
    by_contra hge
    push Not at hge
    have hpow : (Real.sqrt ((102885 : ℝ) / 10000)) ^ 6 ≤ ((33 : ℝ) ^ ((1 : ℝ) / 3)) ^ 6 :=
      pow_le_pow_left₀ (Real.sqrt_nonneg _) hge 6
    linarith
  · set Θ := shannonCapacity (SimpleGraph.cycleGraph 7) with hΘ_def
    have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
    set lam : ℝ := (102885 : ℝ) / 10000
    have hlam_pos : 0 < lam := by norm_num [lam]
    by_contra hlt
    push Not at hlt
    have hΘ2_lt : Θ ^ 2 < lam := by
      have hsq : Real.sqrt lam ^ 2 = lam := Real.sq_sqrt hlam_pos.le
      have hpow : Θ ^ 2 < Real.sqrt lam ^ 2 := by nlinarith [Real.sqrt_nonneg lam]
      linarith
    set q : ℝ := Θ ^ 2 / lam
    have hq_nn : 0 ≤ q := div_nonneg (sq_nonneg Θ) hlam_pos.le
    have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hΘ2_lt
    have hbound : ∀ m : ℕ, (2 * 1636493 : ℝ) / 1692877 ≤ Θ ^ 4 * q ^ m := by
      intro m
      have hiso : strongPowPi graphC7Sq (m + 2) ≃g
          strongPowPi (SimpleGraph.cycleGraph 7) (2 * (m + 2)) :=
        (strongPowPiCongr graphC7SqIso (m + 2)).trans
          (strongPowPiTwoMulIso (SimpleGraph.cycleGraph 7) (m + 2))
      have hα_ge : vtC5MatPow (m + 2) 0 0 ≤
          (strongPowPi (SimpleGraph.cycleGraph 7) (2 * (m + 2))).indepNum := by
        rw [← iso_indepNum_eq hiso]
        exact vtC5_matPow_le_indepNum_sq (m + 2)
      have hα_le_Θ : ((strongPowPi (SimpleGraph.cycleGraph 7) (2 * (m + 2))).indepNum : ℝ) ≤
          Θ ^ (2 * (m + 2)) := by
        have hd_pos : 0 < 2 * (m + 2) := by omega
        have hd_rpos : (0 : ℝ) < (2 * (m + 2) : ℕ) := Nat.cast_pos.mpr hd_pos
        have hmem : ((strongPowPi (SimpleGraph.cycleGraph 7) (2 * (m + 2))).indepNum : ℝ) ^
            (1 / ((2 * (m + 2) : ℕ) : ℝ)) ≤ Θ := by
          rw [← strongPow_indepNum_eq_pi]
          exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨2 * (m + 2), hd_pos, rfl⟩
        have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hd_rpos.le
        rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hd_rpos.ne',
            Real.rpow_one, Real.rpow_natCast] at hpow
        exact hpow
      have hmat_le : (vtC5MatPow (m + 2) 0 0 : ℝ) ≤ Θ ^ 4 * (Θ ^ 2) ^ m := by
        have h1 : (vtC5MatPow (m + 2) 0 0 : ℝ) ≤ Θ ^ (2 * (m + 2)) :=
          (Nat.cast_le.mpr hα_ge).trans hα_le_Θ
        have h2 : Θ ^ (2 * (m + 2)) = Θ ^ 4 * (Θ ^ 2) ^ m := by
          rw [mul_add, pow_add, pow_mul]; ring
        linarith
      have hcw_r : (2 : ℝ) * 102885 ^ m * 1636493 ≤
          1692877 * 10000 ^ m * (vtC5MatPow (m + 2) 0 0 : ℝ) := by
        exact_mod_cast vtC5_diag_lower m
      have hdiv : (2 * 1636493 : ℝ) / 1692877 * lam ^ m ≤ (vtC5MatPow (m + 2) 0 0 : ℝ) := by
        have hlam_m : lam ^ m = (102885 : ℝ) ^ m / (10000 : ℝ) ^ m := div_pow _ _ _
        rw [hlam_m]
        have h10 : (0 : ℝ) < 1692877 * (10000 : ℝ) ^ m := by positivity
        rw [show (2 * 1636493 : ℝ) / 1692877 * ((102885 : ℝ) ^ m / (10000 : ℝ) ^ m) =
            (2 * 102885 ^ m * 1636493) / (1692877 * 10000 ^ m) by ring]
        exact (div_le_iff₀ h10).mpr (by linarith)
      have hcomb : (2 * 1636493 : ℝ) / 1692877 * lam ^ m ≤ Θ ^ 4 * (Θ ^ 2) ^ m :=
        hdiv.trans hmat_le
      have hq_m : q ^ m = (Θ ^ 2) ^ m / lam ^ m := div_pow _ _ _
      rw [hq_m, show Θ ^ 4 * ((Θ ^ 2) ^ m / lam ^ m) = (Θ ^ 4 * (Θ ^ 2) ^ m) / lam ^ m by ring]
      exact (le_div_iff₀ (pow_pos hlam_pos m)).mpr hcomb
    have htend : Filter.Tendsto (fun m : ℕ => Θ ^ 4 * q ^ m) Filter.atTop (nhds 0) := by
      simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul (Θ ^ 4)
    have hev := (tendsto_order.mp htend).2 ((2 * 1636493 : ℝ) / 1692877) (by norm_num)
    rw [Filter.eventually_atTop] at hev
    rcases hev with ⟨m₀, hm₀⟩
    linarith [hbound m₀, hm₀ m₀ le_rfl]

/-! ## Section 5: Isolated Stage 18/19 Open LB Frontier Gates (`2` isolated `sorry`s) -/

/-- **Stage 18/19 Isolated LB Gate 1 (High-`k ≥ 4` Non-Equivariant Catalytic Automaton):**
Following Wall 31D's proof that all `d ≤ 5` hole-punch cavities, Abelian shift-equivariant
automata, perfect catalysts, and `k ≤ 2` fiber-saturated catalysts stay `< 3.22`, beating
`Wave 26` (`3.258840066218353`) catalytically requires a `k ≥ 4` non-equivariant witness on
an imperfect catalyst `H` (e.g. `C₅`, `C₇`, `C₇ᶜ`, `And(3)`). -/
theorem subthm_LB_high_k_catalytic_open :
    ∃ (Q : Type) (_ : Fintype Q) (A : CatalyticAutomaton C7 Q) (q₀ : Q) (d : ℕ) (_ : 0 < d)
      (W : Finset (ClosedWalk A q₀ d)),
      (∀ w₁ ∈ W, ∀ w₂ ∈ W, w₁.sym = w₂.sym → w₁.state = w₂.state → w₁ = w₂) ∧
      c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * W.card := by
  sorry

/-- Exact zero-`sorry` reduction from `subthm_LB_high_k_catalytic_open` to beating `Wave 26`. -/
theorem beats_w26_of_high_k_catalytic :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_LB_high_k_catalytic_open with ⟨Q, _, A, q₀, d, hd, W, hinj, hbeat⟩
  have hle_c7 : W.card ≤ (strongPowPi C7 d).indepNum :=
    catalyticAutomaton_card_le_indepNum A q₀ d W hinj
  have hle_cg : W.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
    rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
    exact hle_c7
  have hden_pos : (0 : ℝ) < (c7_lower_den_w26 : ℝ) := by norm_num [c7_lower_den_w26]
  have hlt_rpow : (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      (W.card : ℝ) ^ (1 / (d : ℝ)) := by
    rw [one_div,
      Real.lt_rpow_inv_iff_of_pos (div_nonneg (Nat.cast_nonneg _) hden_pos.le)
        (Nat.cast_nonneg _) (Nat.cast_pos.mpr hd),
      Real.rpow_natCast, div_pow, div_lt_iff₀ (pow_pos hden_pos d), mul_comm]
    exact_mod_cast hbeat
  have hle_cap : (W.card : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hα : (W.card : ℝ) ^ (1 / (d : ℝ)) ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) :=
      Real.rpow_le_rpow (Nat.cast_nonneg _) (Nat.cast_le.mpr hle_cg) (by positivity)
    refine hα.trans ?_
    rw [← strongPow_indepNum_eq_pi]
    exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨d, hd, rfl⟩
  exact lt_of_lt_of_le hlt_rpow hle_cap

/-- **Stage 18/19 Isolated LB Gate 2 (High-`d` Non-Brick Packing Beyond Wall 31C):**
Existence of a genuine high-`d` non-brick packing escaping Wall 31C (Gaussian, BP Kauzmann,
pure lattice, bounded dislocation, and low-`m` coset-shift ceilings) that beats `Wave 26`. -/
theorem subthm_LB_nonbrick_high_d_open :
    ∃ (d : ℕ) (_ : 0 < d) (I : Finset (Fin d → ZMod 7)),
      (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)) ∧
      c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * I.card := by
  sorry

/-- Exact zero-`sorry` reduction from `subthm_LB_nonbrick_high_d_open` to beating `Wave 26`. -/
theorem beats_w26_of_nonbrick_high_d :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_LB_nonbrick_high_d_open with ⟨d, hd, I, hI, hbeat⟩
  have hle_cg : I.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
    rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
    exact hI.card_le_indepNum
  have hden_pos : (0 : ℝ) < (c7_lower_den_w26 : ℝ) := by norm_num [c7_lower_den_w26]
  have hlt_rpow : (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      (I.card : ℝ) ^ (1 / (d : ℝ)) := by
    rw [one_div,
      Real.lt_rpow_inv_iff_of_pos (div_nonneg (Nat.cast_nonneg _) hden_pos.le)
        (Nat.cast_nonneg _) (Nat.cast_pos.mpr hd),
      Real.rpow_natCast, div_pow, div_lt_iff₀ (pow_pos hden_pos d), mul_comm]
    exact_mod_cast hbeat
  have hle_cap : (I.card : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hα : (I.card : ℝ) ^ (1 / (d : ℝ)) ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) :=
      Real.rpow_le_rpow (Nat.cast_nonneg _) (Nat.cast_le.mpr hle_cg) (by positivity)
    refine hα.trans ?_
    rw [← strongPow_indepNum_eq_pi]
    exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨d, hd, rfl⟩
  exact lt_of_lt_of_le hlt_rpow hle_cap

end Stage18LBProto

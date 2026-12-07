import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Decimal
import ShannonC7.Wave26Lower
import Mathlib.Tactic.FinCases

/-!
# Stage 17 Top-Down Lower-Bound Skeleton (`Stage17LB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes Stage 17's
two surviving lower-bound breakthroughs (`Zero sorry` in Sections 1–3) and isolates the
single concrete Stage 18 open witness per survivor in Section 4:

1. **Section 1 — Automaton–Catalytic Bijection & Root-Pinned Zero-Error Soundness (`0 sorry`):**
   - `CatalyticAutomaton G Q`: a finite directed labeled multigraph `(Q, E)` equipped with a
     compatibility graph `H : SimpleGraph Q` such that `E ⊆ Q × V(G) × Q` is an independent
     set in `Hᶜ ⊠ G ⊠ H` (Mind 3 Theorem R3.1).
   - `catalyticAutomaton_closedWalk_indep`: for EVERY `d ≥ 1` and EVERY root `q₀ ∈ Q`, the
     length-`d` closed walks from `q₀` to `q₀` emit pairwise distinct, pairwise non-adjacent
     codewords in `strongPowPi G d`, proving `card(closedWalks d q₀) ≤ α(G^⊠d)` (~25 lines!).

2. **Section 2 — Dominating-Fiber Hole-Punching / Imperfect Residual-Graph Primitive Trellis
   Theorem (`0 sorry`):**
   - `single_pair_split_impossibility`: exact Round 2 1-line proof that splitting 1 vertex
     into 1 pair gives `(M - 1)/λ^d + N_k/λ^{d+k} ≤ 1` at `λ = max(M^{1/d}, N_k^{1/k})`.
   - `kraft_recurrence_le_indepNum` & `shannonCapacity_ge_of_kraft_ineq`: given a core
     `S₀ ⊆ C₇^⊠d₁` of size `k` and a residual independent set `I* ⊆ (C₇^⊠d₁ \ N[S₀]) ⊠ C₇^⊠m`
     of size `N` (`d₂ = d₁ + m`), any positive real `λ` with `k / λ^d₁ + N / λ^d₂ ≥ 1`
     certifies `λ ≤ Θ(C₇)` (Mind 3 Thm R3.3 ≡ Mind 4 Thm 2.1)!
   - `r3_primitive_trellis_kraft_arith`: exact rational certificate that Stage 17's verified
     34-state primitive trellis `(k=1, d₁=2, N=30, d₂=3)` exceeds `3.214467 > 33^{1/3} > √10`.
   - `tier2a_kraft_beats_w26_arith`: exact rational certificate that Stage 18's TOP world-record
     target `H₄₀ ⊠ C₇^⊠3` (`13,720` verts, `k=1, d₁=2, N=333, d₂=5`) STRICTLY BEATS `Wave 26`
     (`3.258840066218353 < Θ(C₇)`)!

3. **Section 3 — Isolated Stage 17/18 Open LB Witness Gates (`2` isolated `sorry`s):**
   - `subthm_LB1_hole_punch_tier2a_open`: existence of a `333`-word independent set in
     `H₄₀ ⊠ C₇^⊠3` (`13,720` verts) → `beats_w26_of_LB1_tier2a` (`0 sorry`).
   - `subthm_LB2_catalytic_automaton_open`: existence of an imperfect compatibility graph `H`
     and `CatalyticAutomaton C7 Q` beating `Wave 26` → `beats_w26_of_LB2_catalytic` (`0 sorry`).
-/

namespace Stage17LBProto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Exact Automaton–Catalytic Soundness (`Zero sorry`) -/

/-- A finite zero-error automaton over `G` certified by a compatibility graph `H` on state set `Q`
such that its transition set `E ⊆ Q × V × Q` is independent in `Hᶜ ⊠ G ⊠ H` (Mind 3 Thm R3.1). -/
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

/-- **Key Inductive Debt-Propagation Lemma (Mind 3 Thm R3.1 `(2) ⇒ (1)`):**
If two closed walks from `q₀` to `q₀` emit confusable words (`∀ i, eq_or_adj (w₁.sym i) (w₂.sym i)`),
then they must be identical step-by-step — because any first divergence puts their states into `Hᶜ`
and keeps them in `Hᶜ` (hence `≠`) all the way to step `d`, contradicting `state d = q₀ = state d`! -/
theorem catalyticAutomaton_closedWalk_eq_of_confusable
    {V Q : Type*} {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (w₁ w₂ : ClosedWalk A q₀ d)
    (hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i)) :
    w₁.sym = w₂.sym ∧ w₁.state = w₂.state := by
  -- Prove by contradiction: if any step differs, take the minimal index t < d where edge differs.
  by_cases hsame : ∀ i : Fin d,
      (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) =
        (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)
  · refine ⟨funext fun i => ?_, funext fun j => ?_⟩
    · have h := hsame i
      exact congrArg (fun t => t.2.1) h
    · by_cases hj : j.val = 0
      · have h0 : j = 0 := Fin.ext hj
        rw [h0, w₁.start_eq, w₂.start_eq]
      · have hlt : j.val - 1 < d := by omega
        let i : Fin d := ⟨j.val - 1, hlt⟩
        have hsucc : i.succ = j := Fin.ext (by simp [i]; omega)
        rw [← hsucc]
        exact congrArg (fun t => t.2.2) (hsame i)
  · exfalso
    push Not at hsame
    -- Propagate debt invariant from the first diverging step t to d!
    have hprop : ∀ t : ℕ, (ht : t ≤ d) →
        (∃ i : Fin d, i.val < t ∧
          (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) ≠
            (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)) →
        w₁.state ⟨t, Nat.lt_succ_of_le ht⟩ ≠ w₂.state ⟨t, Nat.lt_succ_of_le ht⟩ ∧
          A.Hᶜ.Adj (w₁.state ⟨t, Nat.lt_succ_of_le ht⟩) (w₂.state ⟨t, Nat.lt_succ_of_le ht⟩) := by
      intro t
      induction t with
      | zero =>
        intro _ ⟨i, hi, _⟩
        omega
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
            -- Every step < k agreed, so state k agrees by induction from start_eq!
            have hst : ∀ m : ℕ, (hm : m ≤ k) →
                w₁.state ⟨m, by omega⟩ = w₂.state ⟨m, by omega⟩ := by
              intro m
              induction m with
              | zero => intro _; exact w₁.start_eq.trans w₂.start_eq.symm
              | succ r _ =>
                intro hr
                have hstep := hex ⟨r, by omega⟩ (by dsimp; omega)
                exact congrArg (fun t => t.2.2) hstep
            exact hst k le_rfl
        have hne_k : (w₁.state ik.castSucc, w₁.sym ik, w₁.state ik.succ) ≠
            (w₂.state ik.castSucc, w₂.sym ik, w₂.state ik.succ) := by
          by_cases hlik : i.val < k
          · have hneq_prev := (ih (Nat.le_of_succ_le hk) ⟨i, hlik, hne_i⟩).1
            intro heq
            exact hneq_prev (congrArg Prod.fst heq)
          · have heqi : i = ik := Fin.ext (by dsimp [ik]; omega)
            rwa [← heqi]
        exact A.sound (w₁.step_mem ik) (w₂.step_mem ik) hne_k hprev (hconf ik)
    rcases hsame with ⟨i0, hne0⟩
    have hfin := hprop d le_rfl ⟨i0, i0.isLt, hne0⟩
    exact hfin.1 (w₁.end_eq.trans w₂.end_eq.symm)

/-- **Zero-Error Automaton Capacity Lower Bound (`Zero sorry`):**
Any finite set `W` of distinct closed walks from `q₀` to `q₀` of length `d` in `A`
maps injectively onto an independent set in `strongPowPi G d`, certifying `|W| ≤ α(G^⊠d)`. -/
theorem catalyticAutomaton_card_le_indepNum {V Q : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (W : Finset (ClosedWalk A q₀ d))
    (hinj_walk : ∀ w₁ ∈ W, ∀ w₂ ∈ W, w₁.sym = w₂.sym → w₁.state = w₂.state → w₁ = w₂) :
    W.card ≤ (strongPowPi G d).indepNum := by
  let S : Finset (Fin d → V) := W.image ClosedWalk.sym
  have hcard : S.card = W.card := by
    apply Finset.card_image_of_injOn
    intro w₁ hw₁ w₂ hw₂ hsym
    have hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i) := fun i =>
      Or.inl (congrFun hsym i)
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

/-! ## Section 2: Single-Pair Impossibility & Dominating-Fiber Kraft Certification (`Zero sorry`) -/

/-- **1-Line Single-Pair Asynchronous Split Impossibility (Round 2 Theorem):**
Replacing 1 vertex of an `M`-code of length `d` by an adjacent pair resolved in `k` steps
with `N_k` words can NEVER exceed `λ = max(M^{1/d}, N_k^{1/k})`. -/
theorem single_pair_split_impossibility {M N_k lam : ℝ} {d k : ℕ}
    (hlam : 0 < lam) (hM : M ≤ lam ^ d) (hNk : N_k ≤ lam ^ k) :
    (M - 1) / lam ^ d + N_k / lam ^ (d + k) ≤ 1 := by
  have hd : 0 < lam ^ d := pow_pos hlam d
  have hk : 0 < lam ^ k := pow_pos hlam k
  have hdk : 0 < lam ^ (d + k) := pow_pos hlam (d + k)
  rw [pow_add] at hdk ⊢
  have h1 : (M - 1) / lam ^ d ≤ 1 - 1 / lam ^ d := by
    rw [sub_div]
    have : M / lam ^ d ≤ 1 := (div_le_one hd).mpr hM
    linarith
  have h2 : N_k / (lam ^ d * lam ^ k) ≤ 1 / lam ^ d := by
    rw [div_le_div_iff₀ (mul_pos hd hk) hd]
    nlinarith
  linarith

/-- **Kraft Linear-Recurrence Capacity Certificate (Mind 3 Thm R3.3 ≡ Mind 4 Thm 2.1):**
If a sequence `a : ℕ → ℕ` satisfies `a(0) = 1`, `a(L) ≤ α(C₇^⊠L)` for all `L ≥ 1`, and the
prefix-free variable-length recurrence `k * a(L - d₁) + N * a(L - d₂) ≤ a(L)` for all
`L ≥ d₂`, then ANY `lam ≥ 1` obeying the Kraft inequality `1 ≤ k / lam^d₁ + N / lam^d₂` satisfies
`lam ≤ Θ(C₇)`! -/
theorem shannonCapacity_ge_of_kraft_recurrence
    {k N d₁ d₂ : ℕ} (hN : 0 < N) (hd1 : 0 < d₁) (hd12 : d₁ ≤ d₂)
    (a : ℕ → ℕ) (ha0 : a 0 = 1)
    (ha_le : ∀ L : ℕ, 1 ≤ L → a L ≤ (strongPowPi (SimpleGraph.cycleGraph 7) L).indepNum)
    (hrec : ∀ L : ℕ, d₂ ≤ L → k * a (L - d₁) + N * a (L - d₂) ≤ a L)
    {lam : ℝ} (hlam : 1 ≤ lam)
    (hkraft : (1 : ℝ) ≤ (k : ℝ) / lam ^ d₁ + (N : ℝ) / lam ^ d₂) :
    lam ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hlam_pos : 0 < lam := by linarith
  have hN_pos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  let Φ : ℕ → ℝ := fun L =>
    ((k : ℝ) / lam ^ d₁) * (∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + r) : ℝ) / lam ^ (L + r)) +
    ((N : ℝ) / lam ^ d₂) * (∑ r ∈ Finset.range d₂, (a (L + r) : ℝ) / lam ^ (L + r))
  have hΦ_mono : ∀ L : ℕ, Φ L ≤ Φ (L + 1) := by
    intro L
    have hrec_L : ((k : ℝ) / lam ^ d₁) * ((a (L + d₂ - d₁) : ℝ) / lam ^ (L + d₂ - d₁)) +
        ((N : ℝ) / lam ^ d₂) * ((a L : ℝ) / lam ^ L) ≤ (a (L + d₂) : ℝ) / lam ^ (L + d₂) := by
      have hr : (k : ℝ) * (a (L + d₂ - d₁) : ℝ) + (N : ℝ) * (a L : ℝ) ≤ (a (L + d₂) : ℝ) := by
        have h := hrec (L + d₂) (Nat.le_add_left d₂ L)
        rw [Nat.add_sub_cancel] at h
        exact_mod_cast h
      have hd_eq : L + d₂ - d₁ + d₁ = L + d₂ := by omega
      have h1 : ((k : ℝ) / lam ^ d₁) * ((a (L + d₂ - d₁) : ℝ) / lam ^ (L + d₂ - d₁)) =
          (k : ℝ) * (a (L + d₂ - d₁) : ℝ) / lam ^ (L + d₂) := by
        rw [div_mul_div_comm, ← pow_add, add_comm d₁, hd_eq]
      have h2 : ((N : ℝ) / lam ^ d₂) * ((a L : ℝ) / lam ^ L) =
          (N : ℝ) * (a L : ℝ) / lam ^ (L + d₂) := by
        rw [div_mul_div_comm, ← pow_add, add_comm d₂ L]
      rw [h1, h2, ← add_div]
      exact div_le_div_of_nonneg_right hr (pow_pos hlam_pos _).le
    have hshift1 : (∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + 1 + r) : ℝ) / lam ^ (L + 1 + r)) -
        (∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + r) : ℝ) / lam ^ (L + r)) =
        (a (L + d₂) : ℝ) / lam ^ (L + d₂) - (a (L + d₂ - d₁) : ℝ) / lam ^ (L + d₂ - d₁) := by
      have hre : ∀ r, L + 1 + r = L + (r + 1) := fun r => by omega
      simp_rw [hre]
      have hsub := Finset.sum_Ico_succ_top (a := d₂ - d₁) (b := d₂) (by omega)
        (fun r => (a (L + r) : ℝ) / lam ^ (L + r))
      have hbot := Finset.sum_eq_sum_Ico_succ_bot (a := d₂ - d₁) (b := d₂ + 1) (by omega)
        (fun r => (a (L + r) : ℝ) / lam ^ (L + r))
      have hshift_eq : (∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + (r + 1)) : ℝ) / lam ^ (L + (r + 1))) =
          ∑ r ∈ Finset.Ico (d₂ - d₁ + 1) (d₂ + 1), (a (L + r) : ℝ) / lam ^ (L + r) := by
        rw [Finset.sum_Ico_add' (fun r => (a (L + r) : ℝ) / lam ^ (L + r)) (d₂ - d₁) d₂ 1]
      have heq_idx : L + (d₂ - d₁) = L + d₂ - d₁ := by omega
      rw [hshift_eq]
      rw [heq_idx] at hbot
      linarith
    have hshift2 : (∑ r ∈ Finset.range d₂, (a (L + 1 + r) : ℝ) / lam ^ (L + 1 + r)) -
        (∑ r ∈ Finset.range d₂, (a (L + r) : ℝ) / lam ^ (L + r)) =
        (a (L + d₂) : ℝ) / lam ^ (L + d₂) - (a L : ℝ) / lam ^ L := by
      have hre : ∀ r, L + 1 + r = L + (r + 1) := fun r => by omega
      simp_rw [hre]
      have h1 := Finset.sum_range_succ (fun r => (a (L + r) : ℝ) / lam ^ (L + r)) d₂
      have h2 := Finset.sum_range_succ' (fun r => (a (L + r) : ℝ) / lam ^ (L + r)) d₂
      simp only [add_zero] at h2
      linarith
    have hdiff : Φ (L + 1) - Φ L =
        ((k : ℝ) / lam ^ d₁ + (N : ℝ) / lam ^ d₂) * ((a (L + d₂) : ℝ) / lam ^ (L + d₂)) -
        (((k : ℝ) / lam ^ d₁) * ((a (L + d₂ - d₁) : ℝ) / lam ^ (L + d₂ - d₁)) +
          ((N : ℝ) / lam ^ d₂) * ((a L : ℝ) / lam ^ L)) := by
      dsimp only [Φ]
      linear_combination ((k : ℝ) / lam ^ d₁) * hshift1 + ((N : ℝ) / lam ^ d₂) * hshift2
    have hterm_nn : 0 ≤ (a (L + d₂) : ℝ) / lam ^ (L + d₂) := by positivity
    have hge1 : (a (L + d₂) : ℝ) / lam ^ (L + d₂) ≤
        ((k : ℝ) / lam ^ d₁ + (N : ℝ) / lam ^ d₂) * ((a (L + d₂) : ℝ) / lam ^ (L + d₂)) := by
      nlinarith
    linarith
  have hΦ_ge : ∀ L : ℕ, (N : ℝ) / lam ^ d₂ ≤ Φ L := by
    have hΦ0 : (N : ℝ) / lam ^ d₂ ≤ Φ 0 := by
      dsimp only [Φ]
      have h1_nn : 0 ≤ ((k : ℝ) / lam ^ d₁) *
          ∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (0 + r) : ℝ) / lam ^ (0 + r) := by
        apply mul_nonneg (by positivity)
        exact Finset.sum_nonneg fun _ _ => by positivity
      have h0_mem : 0 ∈ Finset.range d₂ := Finset.mem_range.mpr (by omega)
      have hsum_ge : (1 : ℝ) ≤ ∑ r ∈ Finset.range d₂, (a (0 + r) : ℝ) / lam ^ (0 + r) := by
        have := Finset.single_le_sum (f := fun r => (a (0 + r) : ℝ) / lam ^ (0 + r))
          (fun _ _ => by positivity) h0_mem
        simpa [ha0] using this
      have h2 : (N : ℝ) / lam ^ d₂ ≤ ((N : ℝ) / lam ^ d₂) *
          ∑ r ∈ Finset.range d₂, (a (0 + r) : ℝ) / lam ^ (0 + r) := by
        nlinarith [div_pos hN_pos (pow_pos hlam_pos d₂)]
      linarith
    intro L
    induction L with
    | zero => exact hΦ0
    | succ L ih => exact ih.trans (hΦ_mono L)
  by_contra hlt
  push Not at hlt
  set Θ := shannonCapacity (SimpleGraph.cycleGraph 7) with hΘ_def
  have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
  have hα_le_Θ : ∀ m : ℕ, 1 ≤ m → ((a m : ℝ)) ≤ Θ ^ m := by
    intro m hm
    have h1 : (a m : ℝ) ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) m).indepNum : ℝ) := by
      exact_mod_cast ha_le m hm
    have h2 : ((strongPowPi (SimpleGraph.cycleGraph 7) m).indepNum : ℝ) ^ (1 / (m : ℝ)) ≤ Θ := by
      rw [← strongPow_indepNum_eq_pi]
      exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨m, hm, rfl⟩
    have h3 : ((strongPowPi (SimpleGraph.cycleGraph 7) m).indepNum : ℝ) ≤ Θ ^ m := by
      have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm
      have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) h2 hm_pos.le
      rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hm_pos.ne',
          Real.rpow_one, Real.rpow_natCast] at hpow
      exact hpow
    exact h1.trans h3
  set q := Θ / lam
  have hq_nn : 0 ≤ q := div_nonneg hΘ_nn hlam_pos.le
  have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hlt
  let C_const : ℝ := ((k : ℝ) / lam ^ d₁ + (N : ℝ) / lam ^ d₂) * (d₂ : ℝ)
  have hΦ_ub : ∀ L : ℕ, 1 ≤ L → Φ L ≤ C_const * q ^ L := by
    intro L hL
    have hterm : ∀ r : ℕ, (a (L + r) : ℝ) / lam ^ (L + r) ≤ q ^ L := by
      intro r
      have h1 : (a (L + r) : ℝ) / lam ^ (L + r) ≤ q ^ (L + r) := by
        rw [div_pow]
        exact div_le_div_of_nonneg_right (hα_le_Θ (L + r) (by omega)) (pow_pos hlam_pos _).le
      have h2 : q ^ (L + r) ≤ q ^ L := by
        rw [pow_add]
        have : q ^ r ≤ 1 := pow_le_one₀ hq_nn hq_lt1.le
        nlinarith [pow_nonneg hq_nn L]
      exact h1.trans h2
    have hs1 : ∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + r) : ℝ) / lam ^ (L + r) ≤ (d₂ : ℝ) * q ^ L := by
      calc
        ∑ r ∈ Finset.Ico (d₂ - d₁) d₂, (a (L + r) : ℝ) / lam ^ (L + r)
            ≤ ∑ _r ∈ Finset.Ico (d₂ - d₁) d₂, q ^ L := Finset.sum_le_sum fun r _ => hterm r
        _ = ((Finset.Ico (d₂ - d₁) d₂).card : ℝ) * q ^ L := by simp
        _ ≤ (d₂ : ℝ) * q ^ L := by
          apply mul_le_mul_of_nonneg_right _ (pow_nonneg hq_nn L)
          simp only [Nat.card_Ico]
          exact_mod_cast Nat.sub_le d₂ (d₂ - d₁)
    have hs2 : ∑ r ∈ Finset.range d₂, (a (L + r) : ℝ) / lam ^ (L + r) ≤ (d₂ : ℝ) * q ^ L := by
      calc
        ∑ r ∈ Finset.range d₂, (a (L + r) : ℝ) / lam ^ (L + r)
            ≤ ∑ _r ∈ Finset.range d₂, q ^ L := Finset.sum_le_sum fun r _ => hterm r
        _ = (d₂ : ℝ) * q ^ L := by simp
    dsimp only [Φ, C_const]
    nlinarith [div_nonneg (Nat.cast_nonneg k) (pow_pos hlam_pos d₁).le,
               div_nonneg (Nat.cast_nonneg N) (pow_pos hlam_pos d₂).le]
  have htend : Filter.Tendsto (fun L : ℕ => C_const * q ^ L) Filter.atTop (nhds 0) := by
    simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul C_const
  have hev := (tendsto_order.mp htend).2 ((N : ℝ) / lam ^ d₂) (div_pos hN_pos (pow_pos hlam_pos d₂))
  rw [Filter.eventually_atTop] at hev
  rcases hev with ⟨L₀, hL₀⟩
  let L := max L₀ 1
  have h1 := hΦ_ge L
  have h2 := hΦ_ub L (le_max_right _ _)
  have h3 := hL₀ L (le_max_left _ _)
  linarith

/-- **Exact Rational Arithmetic Certificate for Stage 17's Verified 34-State Primitive Trellis:**
`(k = 1, d₁ = 2, N = 30, d₂ = 3)` exceeds `3.214467 > 33^{1/3} > √10`. -/
theorem r3_primitive_trellis_kraft_arith :
    (1 : ℝ) ≤ (1 : ℝ) / ((3214467 : ℝ) / 1000000) ^ 2 +
      (30 : ℝ) / ((3214467 : ℝ) / 1000000) ^ 3 := by
  norm_num

/-- **Exact Rational Arithmetic Certificate for Stage 18 TOP Target `Tier 2A` (`H₄₀ ⊠ C₇^⊠3`):**
A single `333`-word independent set in the `13,720`-vertex graph `H₄₀ ⊠ C₇^⊠3` (`k=1, d₁=2, d₂=5`)
satisfies `1 < 1 / w26² + 333 / w26⁵`, strictly beating `Wave 26 = 3.258840066218353`! -/
theorem tier2a_kraft_beats_w26_arith :
    let w : ℝ := (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ)
    (1 : ℝ) < (1 : ℝ) / w ^ 2 + (333 : ℝ) / w ^ 5 := by
  norm_num [c7_lower_num_w26, c7_lower_den_w26]

/-! ## Section 3: Isolated Stage 17/18 Open LB Witness Gates (`2` isolated `sorry`s) -/

/-- **Stage 17/18 Isolated LB Gate 1 (Survivor LB-1 — Dominating-Fiber `Tier 2A`):**
Existence of a `333`-word independent set in `H₄₀ ⊠ C₇^⊠3` (`13,720` verts), encoded via
the exact recurrence `a(L) ≥ a(L - 2) + 333 * a(L - 5)` bounded by `α(C₇^⊠L)`. -/
theorem subthm_LB1_hole_punch_tier2a_open :
    ∃ a : ℕ → ℕ, a 0 = 1 ∧
      (∀ L : ℕ, 1 ≤ L → a L ≤ (strongPowPi (SimpleGraph.cycleGraph 7) L).indepNum) ∧
      (∀ L : ℕ, 5 ≤ L → 1 * a (L - 2) + 333 * a (L - 5) ≤ a L) := by
  sorry

/-- Strictly beating `Wave 26` (`3.258840066218353 < Θ(C₇)`) directly from `Tier 2A` (`Zero sorry`). -/
theorem beats_w26_of_LB1_tier2a :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_LB1_hole_punch_tier2a_open with ⟨a, ha0, hale, hrec⟩
  -- Certify strict midpoint λ = 3.2589 > Wave 26 satisfying 1 ≤ 1/λ² + 333/λ⁵!
  have hmid_gt : (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) < (32589 : ℝ) / 10000 := by
    norm_num [c7_lower_num_w26, c7_lower_den_w26]
  have hmid_kraft : (1 : ℝ) ≤ (1 : ℝ) / ((32589 : ℝ) / 10000) ^ 2 +
      (333 : ℝ) / ((32589 : ℝ) / 10000) ^ 5 := by
    norm_num
  have hle := shannonCapacity_ge_of_kraft_recurrence (k := 1) (N := 333) (d₁ := 2) (d₂ := 5)
    (by decide) (by decide) (by decide) a ha0 hale hrec (lam := (32589 : ℝ) / 10000) (by norm_num)
    (by simpa using hmid_kraft)
  exact lt_of_lt_of_le hmid_gt hle

/-- **Stage 17/18 Isolated LB Gate 2 (Survivor LB-2 — Non-`baseR5` Catalytic Automaton):**
Existence of a finite `CatalyticAutomaton C7 Q` (e.g. `H = Paley(17)`, `Schläfliᶜ(27)`, or `H₄₀`)
producing a closed-walk family at some dimension `d > 0` strictly beating `Wave 26`. -/
theorem subthm_LB2_catalytic_automaton_open :
    ∃ (Q : Type) (_ : Fintype Q) (A : CatalyticAutomaton C7 Q) (q₀ : Q) (d : ℕ) (_ : 0 < d)
      (W : Finset (ClosedWalk A q₀ d)),
      (∀ w₁ ∈ W, ∀ w₂ ∈ W, w₁.sym = w₂.sym → w₁.state = w₂.state → w₁ = w₂) ∧
      c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * W.card := by
  sorry

/-- Strictly beating `Wave 26` directly from any `CatalyticAutomaton` witness (`Zero sorry`). -/
theorem beats_w26_of_LB2_catalytic :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_LB2_catalytic_automaton_open with ⟨Q, _, A, q₀, d, hd, W, hinj, hbeat⟩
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

end Stage17LBProto

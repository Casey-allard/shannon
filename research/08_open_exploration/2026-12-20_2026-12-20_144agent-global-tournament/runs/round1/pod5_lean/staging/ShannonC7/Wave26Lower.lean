/-
  Pure-kernel Lean 4 certification of Wave 26 (`d = 340` asymptotic lower bound and upgraded
  `d = 20` finite-power record), using ZERO new trie tables and ZERO new `Vec16` tables:
    * `18184849857 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum`
      (upgrading `C2(R10A, R10A.sigma)` from `Pow20Lower`'s `18,184,254,657` to
      `C21(R10A, baseR5, baseR5)`, `+595,200` vertices),
    * `3258840066218353 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`
      (`d = 340`, `+885598094 / 10^15` = `284.34x` Wave 25's gain), via:
      - Associative-commutative 4-state `Vec4` signature monoid (`idx30Of4`) on `s2aProd`
        chains of `baseR5` (`R20_p -> R25_p -> R30_p -> R35_p -> R40_p -> R45_p`),
      - Slot 0 (`R40_w26`, `d = 40`): `+baseR5` chain from `inp15_JJ_JJ_w2b` with 3-factor `C21`
        independent sets `J20_w26`, `J25_w26`, `J30_w24`, `J35_w26`,
      - Slot 1 (`R75_w26`, `d = 75`): `R20L_w24 -> R30L_w24 -> R45L_w24` tower using asymmetric
        `inp20_s1_w26` (`JH = J20_w26`, `JV = R20L_w24.P (.A ∪ .D) / .N`), `J30_w24`, `J45_w25`,
        and upgraded right factor `G30_w26` (`d = 30`),
      - Slot 2 (`R55_w26`, `d = 55`): `+baseR5` chain from `inp15_20_w2b` (`J40_w26`, `J45_p_w26`)
        paired with `R10A.sigma`.
-/
import ShannonC7.Wave25Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data W2BJ15Data ParityPeakData Wave18Data

/-! ### Section 1: Generic `Vec4`, `sigR`, `s2aProd` Associativity, and 5D/10D/15D Bridges -/

private structure Vec4 where
  v0 : ℕ
  v1 : ℕ
  v2 : ℕ
  v3 : ℕ
  deriving DecidableEq

private def Vec4.eval (d : Vec4) (g : ℕ → ℕ) : ℕ :=
  d.v0 * g 0 + d.v1 * g 1 + d.v2 * g 2 + d.v3 * g 3

private def Vec4.conv (a b : Vec4) : Vec4 where
  v0 := a.v0 * (b.v0 + b.v1 + b.v2 + b.v3) + (a.v1 + a.v2 + a.v3) * b.v0
  v1 := a.v1 * b.v2 + a.v2 * b.v1
  v2 := a.v1 * b.v1 + a.v2 * b.v2
  v3 := (a.v1 + a.v2) * b.v3 + a.v3 * (b.v1 + b.v2 + b.v3)

private def Vec4.avoid (a : Vec4) : ℕ := a.v0 + a.v1

private theorem idx30Of4_eval_table :
    J10ppData.idx30Of4 0 0 = 0 ∧ J10ppData.idx30Of4 0 1 = 0 ∧
    J10ppData.idx30Of4 0 2 = 0 ∧ J10ppData.idx30Of4 0 3 = 0 ∧
    J10ppData.idx30Of4 1 0 = 0 ∧ J10ppData.idx30Of4 1 1 = 2 ∧
    J10ppData.idx30Of4 1 2 = 1 ∧ J10ppData.idx30Of4 1 3 = 3 ∧
    J10ppData.idx30Of4 2 0 = 0 ∧ J10ppData.idx30Of4 2 1 = 1 ∧
    J10ppData.idx30Of4 2 2 = 2 ∧ J10ppData.idx30Of4 2 3 = 3 ∧
    J10ppData.idx30Of4 3 0 = 0 ∧ J10ppData.idx30Of4 3 1 = 3 ∧
    J10ppData.idx30Of4 3 2 = 3 ∧ J10ppData.idx30Of4 3 3 = 3 := by
  decide

private theorem Vec4.eval_conv (a b : Vec4) (g : ℕ → ℕ) :
    (a.conv b).eval g = a.eval (fun u => b.eval (fun v => g (J10ppData.idx30Of4 u v))) := by
  have ht := idx30Of4_eval_table
  simp only [Vec4.eval, Vec4.conv, ht.1, ht.2.1, ht.2.2.1, ht.2.2.2.1,
    ht.2.2.2.2.1, ht.2.2.2.2.2.1, ht.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.1,
    ht.2.2.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.2.2.2.2.1,
    ht.2.2.2.2.2.2.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
    ht.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1, ht.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2]
  ring

private theorem Vec4.eval_avoid (a : Vec4) :
    a.eval (fun s => if s < 2 then 1 else 0) = a.avoid := by
  simp [Vec4.eval, Vec4.avoid]

open Classical in
private noncomputable def sigR {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7 d))
    (x : Fin d → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 d) (R.P .N) x then 2 else 0) +
  (if inNbr (strongPowPi C7 d) (R.P .A ∪ R.P .D) x then 1 else 0)

open Classical in
private theorem sigR_lt {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7 d))
    (x : Fin d → ZMod 7) : sigR R x < 4 := by
  dsimp only [sigR]; split_ifs <;> omega

open Classical in
private theorem sigR_not_inNbr_N {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7 d))
    (x : Fin d → ZMod 7) :
    (if ¬inNbr (strongPowPi C7 d) (R.P .N) x then 1 else 0) =
      if sigR R x < 2 then 1 else 0 := by
  dsimp only [sigR]
  by_cases hN : inNbr (strongPowPi C7 d) (R.P .N) x <;>
    by_cases hAD : inNbr (strongPowPi C7 d) (R.P .A ∪ R.P .D) x <;>
    simp [hN, hAD]

open Classical in
private theorem not_inNbr_of_sigR_eq {d : ℕ}
    {R₁ R₂ : Realisation Letter Letter.sep (strongPowPi C7 d)}
    (hsig : ∀ x, sigR R₁ x = sigR R₂ x) (x : Fin d → ZMod 7) :
    ¬inNbr (strongPowPi C7 d) (R₁.P .N) x ↔ ¬inNbr (strongPowPi C7 d) (R₂.P .N) x := by
  have h1 := sigR_not_inNbr_N R₁ x
  have h2 := sigR_not_inNbr_N R₂ x
  rw [hsig x] at h1
  have hEq : (if ¬inNbr (strongPowPi C7 d) (R₁.P .N) x then (1 : ℕ) else 0) =
      (if ¬inNbr (strongPowPi C7 d) (R₂.P .N) x then 1 else 0) := h1.trans h2.symm
  by_cases a : ¬inNbr (strongPowPi C7 d) (R₁.P .N) x <;>
    by_cases b : ¬inNbr (strongPowPi C7 d) (R₂.P .N) x <;>
    simp [a, b] at hEq ⊢

open Classical in
private theorem sigR_congr {d : ℕ} {R₁ R₂ : Realisation Letter Letter.sep (strongPowPi C7 d)}
    (hN : R₁.P .N = R₂.P .N) (hAD : R₁.P .A ∪ R₁.P .D = R₂.P .A ∪ R₂.P .D)
    (x : Fin d → ZMod 7) :
    sigR R₁ x = sigR R₂ x := by
  simp only [sigR, hN, hAD]

open Classical in
private theorem sigR_sigma {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7 d))
    (x : Fin d → ZMod 7) :
    sigR R.sigma x = sigR R x := by
  apply sigR_congr
  · exact sigma_P_eq R .N
  · rw [sigma_P_eq, sigma_P_eq]; exact Finset.union_comm _ _

private theorem idx30Of4_sig_bits (aN aAD bN bAD : Prop)
    [Decidable aN] [Decidable aAD] [Decidable bN] [Decidable bAD] :
    J10ppData.idx30Of4
      ((if aN then 2 else 0) + (if aAD then 1 else 0))
      ((if bN then 2 else 0) + (if bAD then 1 else 0)) =
      (if (aN ∧ bN) ∨ (aAD ∧ bAD) then 2 else 0) +
      (if (aAD ∧ bN) ∨ (aN ∧ bAD) then 1 else 0) := by
  by_cases haN : aN <;> by_cases haAD : aAD <;> by_cases hbN : bN <;> by_cases hbAD : bAD <;>
    simp [J10ppData.idx30Of4, haN, haAD, hbN, hbAD]

open Classical in
private theorem sigR_s2aProd {dL dR : ℕ}
    (R_L : Realisation Letter Letter.sep (strongPowPi C7 dL))
    (R_R : Realisation Letter Letter.sep (strongPowPi C7 dR))
    (z : Fin dL → ZMod 7) (x : Fin dR → ZMod 7) :
    sigR (s2aProd R_L R_R) ((strongProdIsoAdd C7 dL dR) (z, x)) =
      J10ppData.idx30Of4 (sigR R_L z) (sigR R_R x) := by
  have hP := R10_P_map_prodSet R_L R_R
  have hN : inNbr (strongPowPi C7 (dL + dR)) ((s2aProd R_L R_R).P .N) ((strongProdIsoAdd C7 dL dR) (z, x)) ↔
      (inNbr (strongPowPi C7 dL) (R_L.P .N) z ∧ inNbr (strongPowPi C7 dR) (R_R.P .N) x) ∨
      (inNbr (strongPowPi C7 dL) (R_L.P .A ∪ R_L.P .D) z ∧ inNbr (strongPowPi C7 dR) (R_R.P .A ∪ R_R.P .D) x) := by
    rw [hP.1, inNbr_union, inNbr_prodSet, inNbr_prodSet]
  have hAD_eq : (s2aProd R_L R_R).P .A ∪ (s2aProd R_L R_R).P .D =
      prodSet (R_L.P .A ∪ R_L.P .D) (R_R.P .N) ∪ prodSet (R_L.P .N) (R_R.P .A ∪ R_R.P .D) := by
    rw [hP.2.1, hP.2.2]
    have hswap : prodSet (R_L.P .A) (R_R.P .N) ∪ prodSet (R_L.P .N) (R_R.P .D) ∪
        (prodSet (R_L.P .D) (R_R.P .N) ∪ prodSet (R_L.P .N) (R_R.P .A)) =
        (prodSet (R_L.P .A) (R_R.P .N) ∪ prodSet (R_L.P .D) (R_R.P .N)) ∪
        (prodSet (R_L.P .N) (R_R.P .A) ∪ prodSet (R_L.P .N) (R_R.P .D)) := by
      ext w; simp only [Finset.mem_union]; tauto
    rw [hswap, ← prodSet_union_left, ← prodSet_union_right]
  have hAD : inNbr (strongPowPi C7 (dL + dR)) ((s2aProd R_L R_R).P .A ∪ (s2aProd R_L R_R).P .D)
        ((strongProdIsoAdd C7 dL dR) (z, x)) ↔
      (inNbr (strongPowPi C7 dL) (R_L.P .A ∪ R_L.P .D) z ∧ inNbr (strongPowPi C7 dR) (R_R.P .N) x) ∨
      (inNbr (strongPowPi C7 dL) (R_L.P .N) z ∧ inNbr (strongPowPi C7 dR) (R_R.P .A ∪ R_R.P .D) x) := by
    rw [hAD_eq, inNbr_union, inNbr_prodSet, inNbr_prodSet]
  dsimp only [sigR]
  rw [ite_congr (propext hN) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hAD) (fun _ => rfl) (fun _ => rfl)]
  exact (idx30Of4_sig_bits _ _ _ _).symm

open Classical in
private theorem eval_sigR_prodSet {dL dR : ℕ}
    {R_L : Realisation Letter Letter.sep (strongPowPi C7 dL)}
    {R_R : Realisation Letter Letter.sep (strongPowPi C7 dR)}
    {A : Finset (Fin dL → ZMod 7)} {B : Finset (Fin dR → ZMod 7)}
    {vA vB : Vec4}
    (hA : ∀ g : ℕ → ℕ, ∑ z ∈ A, g (sigR R_L z) = vA.eval g)
    (hB : ∀ g : ℕ → ℕ, ∑ x ∈ B, g (sigR R_R x) = vB.eval g)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A B, g (sigR (s2aProd R_L R_R) w) = (vA.conv vB).eval g := by
  rw [Vec4.eval_conv, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z : Fin dL → ZMod 7,
      ∑ x ∈ B, g (sigR (s2aProd R_L R_R) ((strongProdIsoAdd C7 dL dR).toEquiv (z, x))) =
        vB.eval (fun v => g (J10ppData.idx30Of4 (sigR R_L z) v)) := by
    intro z
    have hinner : ∀ x : Fin dR → ZMod 7,
        g (sigR (s2aProd R_L R_R) ((strongProdIsoAdd C7 dL dR).toEquiv (z, x))) =
          g (J10ppData.idx30Of4 (sigR R_L z) (sigR R_R x)) := by
      intro x; exact congrArg g (sigR_s2aProd R_L R_R z x)
    simp_rw [hinner]
    exact hB fun v => g (J10ppData.idx30Of4 (sigR R_L z) v)
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact hA fun u => vB.eval fun v => g (J10ppData.idx30Of4 u v)

open Classical in
private theorem sigR_s2aProd_congr_left {dL dR : ℕ}
    {L₁ L₂ : Realisation Letter Letter.sep (strongPowPi C7 dL)}
    (hsig : ∀ z, sigR L₁ z = sigR L₂ z)
    (R_R : Realisation Letter Letter.sep (strongPowPi C7 dR)) (w : Fin (dL + dR) → ZMod 7) :
    sigR (s2aProd L₁ R_R) w = sigR (s2aProd L₂ R_R) w := by
  obtain ⟨⟨z, x⟩, rfl⟩ := (strongProdIsoAdd C7 dL dR).toEquiv.surjective w
  change sigR (s2aProd L₁ R_R) ((strongProdIsoAdd C7 dL dR) (z, x)) =
    sigR (s2aProd L₂ R_R) ((strongProdIsoAdd C7 dL dR) (z, x))
  rw [sigR_s2aProd, sigR_s2aProd, hsig z]

open Classical in
private theorem sigR_s2aProd_congr_right {dL dR : ℕ}
    (R_L : Realisation Letter Letter.sep (strongPowPi C7 dL))
    {R₁ R₂ : Realisation Letter Letter.sep (strongPowPi C7 dR)}
    (hsig : ∀ x, sigR R₁ x = sigR R₂ x)
    (w : Fin (dL + dR) → ZMod 7) :
    sigR (s2aProd R_L R₁) w = sigR (s2aProd R_L R₂) w := by
  obtain ⟨⟨z, x⟩, rfl⟩ := (strongProdIsoAdd C7 dL dR).toEquiv.surjective w
  change sigR (s2aProd R_L R₁) ((strongProdIsoAdd C7 dL dR) (z, x)) =
    sigR (s2aProd R_L R₂) ((strongProdIsoAdd C7 dL dR) (z, x))
  rw [sigR_s2aProd, sigR_s2aProd, hsig x]

private def strongPowPiCast_w26 {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi C7 d₁ ≃g strongPowPi C7 d₂ where
  toEquiv := Equiv.piCongrLeft' (fun _ => ZMod 7) (Fin.castOrderIso h).toEquiv
  map_rel_iff' := by
    intro x y
    simp only [strongPowPi_adj, ne_eq, Equiv.piCongrLeft'_apply]
    constructor
    · rintro ⟨hne, hadj⟩
      refine ⟨fun heq => hne (by subst heq; rfl), fun i => ?_⟩
      simpa [Fin.castOrderIso] using hadj ((Fin.castOrderIso h) i)
    · rintro ⟨hne, hadj⟩
      refine ⟨fun heq => hne ?_, fun j => ?_⟩
      · ext i; simpa using congrFun heq ((Fin.castOrderIso h) i)
      · exact hadj ((Fin.castOrderIso h).symm j)

private theorem strongPowPiCast_rfl {d : ℕ} (h : d = d) (x : Fin d → ZMod 7) :
    strongPowPiCast_w26 h x = x := by
  ext i; rfl

private theorem strongProdIsoAdd_assoc_cast (d₁ d₂ d₃ : ℕ)
    (x : Fin d₁ → ZMod 7) (y : Fin d₂ → ZMod 7) (z : Fin d₃ → ZMod 7) :
    strongPowPiCast_w26 (Nat.add_assoc d₁ d₂ d₃)
      (strongProdIsoAdd C7 (d₁ + d₂) d₃ (strongProdIsoAdd C7 d₁ d₂ (x, y), z)) =
    strongProdIsoAdd C7 d₁ (d₂ + d₃) (x, strongProdIsoAdd C7 d₂ d₃ (y, z)) := by
  ext k
  change Fin.append (Fin.append x y) z ((Fin.castOrderIso (Nat.add_assoc d₁ d₂ d₃)).symm k) =
    Fin.append x (Fin.append y z) k
  have hcast : ∀ i : Fin (d₁ + (d₂ + d₃)),
      (Fin.castOrderIso (Nat.add_assoc d₁ d₂ d₃)).symm i =
        Fin.cast (Nat.add_assoc d₁ d₂ d₃).symm i := fun _ => rfl
  rw [hcast k]
  rcases Nat.lt_or_ge k.val d₁ with hk1 | hk1
  · have h1 : Fin.cast (Nat.add_assoc d₁ d₂ d₃).symm k =
        Fin.castAdd d₃ (Fin.castAdd d₂ ⟨k.val, hk1⟩) := by
      ext; rfl
    have h2 : k = Fin.castAdd (d₂ + d₃) ⟨k.val, hk1⟩ := by ext; rfl
    rw [h1, Fin.append_left, Fin.append_left]
    conv_rhs => rw [h2, Fin.append_left]
  · rcases Nat.lt_or_ge k.val (d₁ + d₂) with hk2 | hk2
    · have hk_sub : k.val - d₁ < d₂ := by omega
      have h1 : Fin.cast (Nat.add_assoc d₁ d₂ d₃).symm k =
          Fin.castAdd d₃ (Fin.natAdd d₁ ⟨k.val - d₁, hk_sub⟩) := by
        ext; simp; omega
      have hk_sub' : k.val - d₁ < d₂ + d₃ := by omega
      have h2 : k = Fin.natAdd d₁ ⟨k.val - d₁, hk_sub'⟩ := by
        ext; simp; omega
      have h3 : (⟨k.val - d₁, hk_sub'⟩ : Fin (d₂ + d₃)) = Fin.castAdd d₃ ⟨k.val - d₁, hk_sub⟩ := by
        ext; rfl
      rw [h1, Fin.append_left, Fin.append_right]
      conv_rhs => rw [h2, Fin.append_right, h3, Fin.append_left]
    · have hk_sub : k.val - (d₁ + d₂) < d₃ := by omega
      have h1 : Fin.cast (Nat.add_assoc d₁ d₂ d₃).symm k =
          Fin.natAdd (d₁ + d₂) ⟨k.val - (d₁ + d₂), hk_sub⟩ := by
        ext; simp; omega
      have hk_sub' : k.val - d₁ < d₂ + d₃ := by omega
      have h2 : k = Fin.natAdd d₁ ⟨k.val - d₁, hk_sub'⟩ := by
        ext; simp; omega
      have h3 : (⟨k.val - d₁, hk_sub'⟩ : Fin (d₂ + d₃)) = Fin.natAdd d₂ ⟨k.val - (d₁ + d₂), hk_sub⟩ := by
        ext; simp; omega
      rw [h1, Fin.append_right]
      conv_rhs => rw [h2, Fin.append_right, h3, Fin.append_right]

private theorem idx30Of4_assoc_sig {a b c : ℕ} (ha : a < 4) (hb : b < 4) (hc : c < 4) :
    J10ppData.idx30Of4 (J10ppData.idx30Of4 a b) c =
      J10ppData.idx30Of4 a (J10ppData.idx30Of4 b c) := by
  rcases (by omega : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3) with rfl | rfl | rfl | rfl <;>
  rcases (by omega : b = 0 ∨ b = 1 ∨ b = 2 ∨ b = 3) with rfl | rfl | rfl | rfl <;>
  rcases (by omega : c = 0 ∨ c = 1 ∨ c = 2 ∨ c = 3) with rfl | rfl | rfl | rfl <;>
  decide

open Classical in
private theorem sigR_s2aProd_assoc_cast {d₁ d₂ d₃ : ℕ}
    (R₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (R₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (R₃ : Realisation Letter Letter.sep (strongPowPi C7 d₃))
    (w : Fin ((d₁ + d₂) + d₃) → ZMod 7) :
    sigR (s2aProd (s2aProd R₁ R₂) R₃) w =
      sigR (s2aProd R₁ (s2aProd R₂ R₃)) (strongPowPiCast_w26 (Nat.add_assoc d₁ d₂ d₃) w) := by
  obtain ⟨⟨xy, z⟩, rfl⟩ := (strongProdIsoAdd C7 (d₁ + d₂) d₃).toEquiv.surjective w
  obtain ⟨⟨x, y⟩, rfl⟩ := (strongProdIsoAdd C7 d₁ d₂).toEquiv.surjective xy
  change sigR (s2aProd (s2aProd R₁ R₂) R₃)
      ((strongProdIsoAdd C7 (d₁ + d₂) d₃) ((strongProdIsoAdd C7 d₁ d₂) (x, y), z)) =
    sigR (s2aProd R₁ (s2aProd R₂ R₃))
      (strongPowPiCast_w26 (Nat.add_assoc d₁ d₂ d₃)
        ((strongProdIsoAdd C7 (d₁ + d₂) d₃) ((strongProdIsoAdd C7 d₁ d₂) (x, y), z)))
  rw [strongProdIsoAdd_assoc_cast d₁ d₂ d₃ x y z]
  rw [sigR_s2aProd, sigR_s2aProd, sigR_s2aProd, sigR_s2aProd]
  exact idx30Of4_assoc_sig (sigR_lt R₁ x) (sigR_lt R₂ y) (sigR_lt R₃ z)

/-! #### Base `Vec4` Bridge 1: 5D `baseR5` under `T4_pi_iso` -/

private def vec4_R5_T4 : Letter → Vec4
  | .B => ⟨0, 39, 320, 0⟩
  | .N => ⟨0, 0, 206, 116⟩
  | .A => ⟨0, 0, 4, 15⟩
  | .D => ⟨0, 0, 0, 26⟩
  | .O => ⟨0, 6, 2, 0⟩
  | .H => ⟨0, 6, 2, 0⟩
  | .V => ⟨0, 6, 2, 0⟩

private def proj5To4 (s : ℕ) : ℕ :=
  (((s >>> 2) &&& 1) <<< 1) ||| (((s >>> 1) &&& 1) ||| (s &&& 1))

private theorem sigR_baseR5_eq_proj5 (x : Fin 5 → ZMod 7) :
    sigR baseR5 x = proj5To4 (sig5_3Pi x) := by
  classical
  have hb := baseR5_P_eq
  have hAD : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [hb.2.2.1, hb.2.2.2.1, ← piSet5_X15_eq]
  have h1 : inNbr (strongPowPi C7 5) (piSet5 tX15) x ↔
      inNbr (strongPowPi C7 5) (piSet5 tXH5) x ∨ inNbr (strongPowPi C7 5) (piSet5 tXV5) x := by
    rw [piSet5_X15_eq, inNbr_union]; tauto
  dsimp only [sigR, sig5_3Pi, proj5To4]
  rw [hb.2.1, hAD, ite_congr (propext h1) (fun _ => rfl) (fun _ => rfl)]
  by_cases cN : inNbr (strongPowPi C7 5) (piSet5 tX05) x <;>
    by_cases cH : inNbr (strongPowPi C7 5) (piSet5 tXH5) x <;>
    by_cases cV : inNbr (strongPowPi C7 5) (piSet5 tXV5) x <;>
    simp [cN, cH, cV]

private theorem proj5To4_table :
    proj5To4 0 = 0 ∧ proj5To4 1 = 1 ∧ proj5To4 2 = 1 ∧ proj5To4 3 = 1 ∧
    proj5To4 4 = 2 ∧ proj5To4 5 = 3 ∧ proj5To4 6 = 3 ∧ proj5To4 7 = 3 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

private theorem eval_dist5_proj5 (v : Vec16) (v4 : Vec4)
    (hv : vec16Eval v (fun s => if proj5To4 s = 0 then 1 else 0) = v4.v0 ∧
          vec16Eval v (fun s => if proj5To4 s = 1 then 1 else 0) = v4.v1 ∧
          vec16Eval v (fun s => if proj5To4 s = 2 then 1 else 0) = v4.v2 ∧
          vec16Eval v (fun s => if proj5To4 s = 3 then 1 else 0) = v4.v3 ∧
          v.v8 = 0 ∧ v.v9 = 0 ∧ v.v10 = 0 ∧ v.v11 = 0 ∧
          v.v12 = 0 ∧ v.v13 = 0 ∧ v.v14 = 0 ∧ v.v15 = 0)
    (g : ℕ → ℕ) :
    vec16Eval v (fun s => g (proj5To4 s)) = v4.eval g := by
  rcases hv with ⟨h0, h1, h2, h3, h8, h9, h10, h11, h12, h13, h14, h15⟩
  rcases proj5To4_table with ⟨p0, p1, p2, p3, p4, p5, p6, p7⟩
  simp only [vec16Eval, h8, h9, h10, h11, h12, h13, h14, h15, zero_mul, add_zero,
    p0, p1, p2, p3, p4, p5, p6, p7] at h0 h1 h2 h3 ⊢
  norm_num at h0 h1 h2 h3
  simp only [Vec4.eval, ← h0, ← h1, ← h2, ← h3]
  ring

private theorem sum_T4_baseR5_sigR (l : Letter) (g : ℕ → ℕ) :
    ∑ x ∈ Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (baseR5.P l), g (sigR baseR5 x) =
      (vec4_R5_T4 l).eval g := by
  have hb := baseR5_P_eq
  rw [Finset.sum_congr rfl fun x _ => congrArg g (sigR_baseR5_eq_proj5 x)]
  cases l
  · rw [hb.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tB5) =
        (piSet5 tB5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4B5_map_ok t4B5_card_eq,
      ← eval_dist5_3List_pi t4B5 (fun s => g (proj5To4 s)), d5_T4_B5_val_eq]
    exact eval_dist5_proj5 d5_T4_B5_val (vec4_R5_T4 .B) (by decide) g
  · rw [hb.2.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) =
        (piSet5 tX05).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4X05_map_ok t4X05_card_eq,
      ← eval_dist5_3List_pi t4X05 (fun s => g (proj5To4 s)), d5_T4_X05_val_eq]
    exact eval_dist5_proj5 d5_T4_X05_val (vec4_R5_T4 .N) (by decide) g
  · rw [hb.2.2.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) =
        (piSet5 tXV5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq,
      ← eval_dist5_3List_pi t4XV5 (fun s => g (proj5To4 s)), d5_T4_XV5_val_eq]
    exact eval_dist5_proj5 d5_T4_XV5_val (vec4_R5_T4 .A) (by decide) g
  · rw [hb.2.2.2.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) =
        (piSet5 tXH5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq,
      ← eval_dist5_3List_pi t4XH5 (fun s => g (proj5To4 s)), d5_T4_XH5_val_eq]
    exact eval_dist5_proj5 d5_T4_XH5_val (vec4_R5_T4 .D) (by decide) g
  · rw [hb.2.2.2.2.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tS5) =
        (piSet5 tS5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4S5_map_ok t4S5_card_eq,
      ← eval_dist5_3List_pi t4S5 (fun s => g (proj5To4 s)), d5_T4_S5_val_eq]
    exact eval_dist5_proj5 d5_T4_S5_val (vec4_R5_T4 .O) (by decide) g
  · rw [hb.2.2.2.2.2.1, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) =
        (piSet5 tPH5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq,
      ← eval_dist5_3List_pi t4PH5 (fun s => g (proj5To4 s)), d5_T4_PH5_val_eq]
    exact eval_dist5_proj5 d5_T4_PH5_val (vec4_R5_T4 .H) (by decide) g
  · rw [hb.2.2.2.2.2.2, show Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) =
        (piSet5 tPV5).map T4_pi_iso.toEquiv.toEmbedding from rfl,
      piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq,
      ← eval_dist5_3List_pi t4PV5 (fun s => g (proj5To4 s)), d5_T4_PV5_val_eq]
    exact eval_dist5_proj5 d5_T4_PV5_val (vec4_R5_T4 .V) (by decide) g

/-! #### Base `Vec4` Bridge 2: 10D `R10A` under `T10_T4_pi_iso` -/

private def vec4_R10A_T4 : Letter → Vec4
  | .B => ⟨0, 25008, 103937, 656⟩
  | .N => ⟨0, 0, 42452, 63257⟩
  | .A => ⟨0, 0, 0, 16744⟩
  | .D => ⟨0, 0, 1648, 10588⟩
  | .O => ⟨0, 2472, 824, 1856⟩
  | .H => ⟨0, 2472, 824, 1856⟩
  | .V => ⟨0, 2472, 824, 1856⟩

private theorem sigR_R10A_eq (z : Fin 10 → ZMod 7) :
    sigR R10A z = (sig10Pi_w2b z >>> 2) &&& 3 := by
  classical
  dsimp only [sigR, sig10Pi_w2b]
  rw [R10A_N_eq_R10_N, R10_N_eq_X0_10, R10A_AD_eq, R10_AD_eq_X1_10]
  by_cases c3 : inNbr (strongPowPi C7 10) X0_10 z <;>
    by_cases c2 : inNbr (strongPowPi C7 10) X1_10 z <;>
    by_cases c1 : inNbr (strongPowPi C7 10) J10w2b_out z <;>
    by_cases c0 : inNbr (strongPowPi C7 10) J10w2b_in z <;>
    simp [c3, c2, c1, c0]

private theorem projU_table :
    (0 >>> 2 &&& 3) = 0 ∧ (1 >>> 2 &&& 3) = 0 ∧ (2 >>> 2 &&& 3) = 0 ∧ (3 >>> 2 &&& 3) = 0 ∧
    (4 >>> 2 &&& 3) = 1 ∧ (5 >>> 2 &&& 3) = 1 ∧ (6 >>> 2 &&& 3) = 1 ∧ (7 >>> 2 &&& 3) = 1 ∧
    (8 >>> 2 &&& 3) = 2 ∧ (9 >>> 2 &&& 3) = 2 ∧ (10 >>> 2 &&& 3) = 2 ∧ (11 >>> 2 &&& 3) = 2 ∧
    (12 >>> 2 &&& 3) = 3 ∧ (13 >>> 2 &&& 3) = 3 ∧ (14 >>> 2 &&& 3) = 3 ∧ (15 >>> 2 &&& 3) = 3 :=
  by decide

private theorem eval_vec16_projU (v : Vec16) (v4 : Vec4)
    (hv : vec16Eval v (fun s => if (s >>> 2) &&& 3 = 0 then 1 else 0) = v4.v0 ∧
          vec16Eval v (fun s => if (s >>> 2) &&& 3 = 1 then 1 else 0) = v4.v1 ∧
          vec16Eval v (fun s => if (s >>> 2) &&& 3 = 2 then 1 else 0) = v4.v2 ∧
          vec16Eval v (fun s => if (s >>> 2) &&& 3 = 3 then 1 else 0) = v4.v3)
    (g : ℕ → ℕ) :
    vec16Eval v (fun s => g ((s >>> 2) &&& 3)) = v4.eval g := by
  rcases hv with ⟨h0, h1, h2, h3⟩
  rcases projU_table with ⟨u0, u1, u2, u3, u4, u5, u6, u7, u8, u9, u10, u11, u12, u13, u14, u15⟩
  simp only [vec16Eval, u0, u1, u2, u3, u4, u5, u6, u7, u8, u9, u10, u11, u12, u13, u14, u15] at h0 h1 h2 h3 ⊢
  norm_num at h0 h1 h2 h3
  simp only [Vec4.eval, ← h0, ← h1, ← h2, ← h3]
  ring

private theorem sum_T10_T4_R10A_sigR (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P l), g (sigR R10A z) =
      (vec4_R10A_T4 l).eval g := by
  rw [Finset.sum_congr rfl fun z _ => congrArg g (sigR_R10A_eq z)]
  cases l
  · rw [sum_T10A_T4_w2b_P_B (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_N (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_A (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_D (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_O (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_H (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g
  · rw [sum_T10A_T4_w2b_P_V (fun s => g ((s >>> 2) &&& 3))]; exact eval_vec16_projU _ _ (by decide) g

/-! #### Base `Vec4` Bridge 3: 15D `R15_JJ_w2b` under `T15_444_pi_iso` -/

private def vec4_R15JJ_444 : Letter → Vec4
  | .B => ⟨0, 12075879, 34241744, 672816⟩
  | .N => ⟨0, 2564, 8754132, 26518562⟩
  | .A => ⟨0, 0, 0, 8180458⟩
  | .D => ⟨0, 3036, 510072, 5464919⟩
  | .O => ⟨0, 763944, 254648, 1486024⟩
  | .H => ⟨0, 763944, 254648, 1486024⟩
  | .V => ⟨0, 763944, 254648, 1486024⟩

private theorem sigR_R15AX_eq (w : Fin 15 → ZMod 7) :
    sigR R15_AX w = (sig15Pi_w2b w >>> 2) &&& 3 := by
  classical
  dsimp only [sigR, sig15Pi_w2b]
  by_cases c3 : inNbr (strongPowPi C7 15) (R15_AX.P .N) w <;>
    by_cases c2 : inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) w <;>
    by_cases c1 : inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) w <;>
    by_cases c0 : inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) w <;>
    simp [c3, c2, c1, c0]

private theorem sum_T15_444_R15JJ_sigR (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P l), g (sigR R15_AX w) =
      (vec4_R15JJ_444 l).eval g := by
  rw [Finset.sum_congr rfl fun w _ => congrArg g (sigR_R15AX_eq w),
      sum_T15_JJ_444_P l (fun s => g ((s >>> 2) &&& 3))]
  cases l <;> exact eval_vec16_projU _ _ (by decide) g

private theorem sum_sigma_bridge {d : ℕ} (e : strongPowPi C7 d ≃g strongPowPi C7 d)
    (F T : Realisation Letter Letter.sep (strongPowPi C7 d)) (vF : Letter → Vec4)
    (hF : ∀ l g, ∑ x ∈ Finset.map e.toRelEmbedding.toEmbedding (F.P l), g (sigR T x) = (vF l).eval g)
    (l : Letter) (g : ℕ → ℕ) :
    ∑ x ∈ Finset.map e.toRelEmbedding.toEmbedding (F.sigma.P l), g (sigR T x) =
      (vF (Letter.sigma l)).eval g := by
  change ∑ x ∈ Finset.map e.toRelEmbedding.toEmbedding (F.P (Letter.sigma.symm l)), g (sigR T x) = _
  have hs : Letter.sigma.symm l = Letter.sigma l := by cases l <;> rfl
  rw [hs]; exact hF (Letter.sigma l) g

/-! ### Section 2: Generic `C21List` Builder and `J20`, `J25`, `J35`, `J40`, `J45_p` Certifications -/

private def blockC21 {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (w : Letter × Letter × Letter) : Finset (Fin ((d₀ + d₁) + d₂) → ZMod 7) :=
  prodSet (prodSet (Finset.map e₀.toRelEmbedding.toEmbedding (F₀.P w.1))
                   (Finset.map e₁.toRelEmbedding.toEmbedding (F₁.P w.2.1)))
          (Finset.map e₂.toRelEmbedding.toEmbedding (F₂.P w.2.2))

private theorem blockC21_indep {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (w : Letter × Letter × Letter) :
    (strongPowPi C7 ((d₀ + d₁) + d₂)).IsIndepSet (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ w : Set _) := by
  rw [blockC21, prodSet_def]
  refine isIndepSet_map_iso (strongProdIsoAdd C7 (d₀ + d₁) d₂)
    (isIndepSet_strongProd ?_ (isIndepSet_map_iso e₂ (F₂.hindep w.2.2)))
  rw [prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 d₀ d₁)
    (isIndepSet_strongProd (isIndepSet_map_iso e₀ (F₀.hindep w.1)) (isIndepSet_map_iso e₁ (F₁.hindep w.2.1)))

private theorem map_relEmb_sep {d : ℕ} (e : strongPowPi C7 d ≃g strongPowPi C7 d)
    {A B : Finset (Fin d → ZMod 7)} (h : Sep (strongPowPi C7 d) A B) :
    Sep (strongPowPi C7 d) (Finset.map e.toRelEmbedding.toEmbedding A)
      (Finset.map e.toRelEmbedding.toEmbedding B) := by
  have heq : ∀ S : Finset (Fin d → ZMod 7),
      Finset.map e.toRelEmbedding.toEmbedding S = S.map e.toEquiv.toEmbedding := fun _ => rfl
  rw [heq, heq]
  intro x hx y hy hc
  rcases Finset.mem_map.mp hx with ⟨a, ha, rfl⟩
  rcases Finset.mem_map.mp hy with ⟨b, hb, rfl⟩
  exact h a ha b hb (hc.imp (fun he => e.injective he) (fun hadj => e.map_adj_iff.mp hadj))

private theorem blockC21_sep {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep (strongPowPi C7 ((d₀ + d₁) + d₂))
      (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ u) (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ v) := by
  dsimp only [word3Sep, blockC21] at h ⊢
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact prodSet_sep (Or.inl (prodSet_sep (Or.inl (map_relEmb_sep e₀ (F₀.hsep u.1 v.1 h1)))))
    · exact prodSet_sep (Or.inl (prodSet_sep (Or.inr (map_relEmb_sep e₁ (F₁.hsep u.2.1 v.2.1 h2)))))
  · exact prodSet_sep (Or.inr (map_relEmb_sep e₂ (F₂.hsep u.2.2 v.2.2 h3)))

private theorem blockC21_card {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (w : Letter × Letter × Letter) :
    (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ w).card = F₀.w w.1 * F₁.w w.2.1 * F₂.w w.2.2 := by
  rw [blockC21, prodSet_card, prodSet_card, Finset.card_map, Finset.card_map, Finset.card_map]
  rfl

private theorem biUnion_C21_indep {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (l : List (Letter × Letter × Letter)) (hs : c21PairwiseSep l = true) :
    (strongPowPi C7 ((d₀ + d₁) + d₂)).IsIndepSet
      ((l.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂)) : Set _) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (blockC21_indep F₀ F₁ F₂ e₀ e₁ e₂ u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact blockC21_sep F₀ F₁ F₂ e₀ e₁ e₂ (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_C21_card {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (l : List (Letter × Letter × Letter)) (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂)).card =
      (l.map fun w => F₀.w w.1 * F₁.w w.2.1 * F₂.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 ((d₀ + d₁) + d₂))
        (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ u) (rest.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂)) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact blockC21_sep F₀ F₁ F₂ e₀ e₁ e₂ (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        blockC21_card, ih hs.2, List.map_cons, List.sum_cons]

open Classical in
private theorem biUnion_C21_avoid_sum {d₀ d₁ d₂ : ℕ}
    (F₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (F₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (F₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (e₀ : strongPowPi C7 d₀ ≃g strongPowPi C7 d₀)
    (e₁ : strongPowPi C7 d₁ ≃g strongPowPi C7 d₁)
    (e₂ : strongPowPi C7 d₂ ≃g strongPowPi C7 d₂)
    (T₀ : Realisation Letter Letter.sep (strongPowPi C7 d₀))
    (T₁ : Realisation Letter Letter.sep (strongPowPi C7 d₁))
    (T₂ : Realisation Letter Letter.sep (strongPowPi C7 d₂))
    (v₀ v₁ v₂ : Letter → Vec4)
    (hv₀ : ∀ l g, ∑ x ∈ Finset.map e₀.toRelEmbedding.toEmbedding (F₀.P l), g (sigR T₀ x) = (v₀ l).eval g)
    (hv₁ : ∀ l g, ∑ x ∈ Finset.map e₁.toRelEmbedding.toEmbedding (F₁.P l), g (sigR T₁ x) = (v₁ l).eval g)
    (hv₂ : ∀ l g, ∑ x ∈ Finset.map e₂.toRelEmbedding.toEmbedding (F₂.P l), g (sigR T₂ x) = (v₂ l).eval g)
    (R_target : Realisation Letter Letter.sep (strongPowPi C7 ((d₀ + d₁) + d₂)))
    (hsig : ∀ x, sigR R_target x = sigR (s2aProd (s2aProd T₀ T₁) T₂) x)
    (l : List (Letter × Letter × Letter)) (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂) |>.filter
        fun x => ¬inNbr (strongPowPi C7 ((d₀ + d₁) + d₂)) (R_target.P .N) x).card =
      (l.map fun w => (((v₀ w.1).conv (v₁ w.2.1)).conv (v₂ w.2.2)).avoid).sum := by
  have heval_blk : ∀ w : Letter × Letter × Letter,
      ∑ x ∈ blockC21 F₀ F₁ F₂ e₀ e₁ e₂ w,
        (if ¬inNbr (strongPowPi C7 ((d₀ + d₁) + d₂)) (R_target.P .N) x then 1 else 0) =
      (((v₀ w.1).conv (v₁ w.2.1)).conv (v₂ w.2.2)).avoid := by
    intro w
    have hfn : (fun x => if ¬inNbr (strongPowPi C7 ((d₀ + d₁) + d₂)) (R_target.P .N) x then 1 else 0) =
        fun x => if sigR (s2aProd (s2aProd T₀ T₁) T₂) x < 2 then 1 else 0 := by
      funext x; rw [sigR_not_inNbr_N, hsig x]
    rw [hfn, blockC21]
    have h01 : ∀ g, ∑ z ∈ prodSet (Finset.map e₀.toRelEmbedding.toEmbedding (F₀.P w.1))
        (Finset.map e₁.toRelEmbedding.toEmbedding (F₁.P w.2.1)), g (sigR (s2aProd T₀ T₁) z) =
        ((v₀ w.1).conv (v₁ w.2.1)).eval g :=
      eval_sigR_prodSet (hv₀ w.1) (hv₁ w.2.1)
    exact (eval_sigR_prodSet h01 (hv₂ w.2.2) (fun s => if s < 2 then 1 else 0)).trans (Vec4.eval_avoid _)
  have hsum : ∀ ls : List (Letter × Letter × Letter), c21PairwiseSep ls = true →
      ∑ x ∈ ls.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂),
        (if ¬inNbr (strongPowPi C7 ((d₀ + d₁) + d₂)) (R_target.P .N) x then 1 else 0) =
      (ls.map fun w => (((v₀ w.1).conv (v₁ w.2.1)).conv (v₂ w.2.2)).avoid).sum := by
    intro ls hls
    induction ls with
    | nil => simp
    | cons u rest ih =>
      simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hls
      have hsep : Sep (strongPowPi C7 ((d₀ + d₁) + d₂))
          (blockC21 F₀ F₁ F₂ e₀ e₁ e₂ u) (rest.toFinset.biUnion (blockC21 F₀ F₁ F₂ e₀ e₁ e₂)) := by
        intro x hx y hy
        rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
        exact blockC21_sep F₀ F₁ F₂ e₀ e₁ e₂ (hls.1 v (List.mem_toFinset.mp hv)) x hx y hyv
      rw [List.toFinset_cons, Finset.biUnion_insert, Finset.sum_union hsep.disjoint,
          heval_blk u, ih hls.2, List.map_cons, List.sum_cons]
  rw [Finset.card_filter, hsum l hs]

private def c21CardSum (w₀ w₁ w₂ : Letter → ℕ) : ℕ :=
  (C21List.map fun w => w₀ w.1 * w₁ w.2.1 * w₂ w.2.2).sum

private def c21AvoidSum (v₀ v₁ v₂ : Letter → Vec4) : ℕ :=
  (C21List.map fun w => (((v₀ w.1).conv (v₁ w.2.1)).conv (v₂ w.2.2)).avoid).sum

private def mkW_R5 : Letter → ℕ
  | .B => 359 | .N => 322 | .A => 19 | .D => 26 | .O => 8 | .H => 8 | .V => 8

private def mkW_R10A : Letter → ℕ
  | .B => 129601 | .N => 105709 | .A => 16744 | .D => 12236 | .O => 5152 | .H => 5152 | .V => 5152

private def mkW_R15JJ : Letter → ℕ
  | .B => 46990439 | .N => 35275258 | .A => 8180458 | .D => 5978027
  | .O => 2504616 | .H => 2504616 | .V => 2504616

private theorem baseR5_w_fn (l : Letter) : baseR5.w l = mkW_R5 l := by
  have h := baseR5_w
  cases l <;> simp [mkW_R5, h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2.1, h.2.2.2.2.2.2]

private theorem R10A_w_fn (l : Letter) : R10A.w l = mkW_R10A l := by
  have h := R10A_w
  cases l <;> simp [mkW_R10A, h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2.1, h.2.2.2.2.2.2]

private theorem R10A_sigma_w_fn (l : Letter) : R10A.sigma.w l = mkW_R10A (Letter.sigma l) := by
  change R10A.w (Letter.sigma.symm l) = _
  have hs : Letter.sigma.symm l = Letter.sigma l := by cases l <;> rfl
  rw [hs, R10A_w_fn]

private theorem R15JJ_w_fn (l : Letter) : R15_JJ_w2b.w l = mkW_R15JJ l := by
  have h := R15_JJ_w2b_w
  cases l <;> simp [mkW_R15JJ, h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2.1, h.2.2.2.2.2.2]

private theorem R15JJ_sigma_w_fn (l : Letter) : R15_JJ_w2b.sigma.w l = mkW_R15JJ (Letter.sigma l) := by
  change R15_JJ_w2b.w (Letter.sigma.symm l) = _
  have hs : Letter.sigma.symm l = Letter.sigma l := by cases l <;> rfl
  rw [hs, R15JJ_w_fn]

/-! #### Ladder Targets `R20_p`, `R25_p`, `R30_p`, `R35_p`, `R40_p`, `R45_p` and `sigR` Congruences -/

@[irreducible] noncomputable def R20_p : Realisation Letter Letter.sep (strongPowPi C7 20) :=
  s2aProd R15_AX baseR5

theorem R20_p_def : R20_p = s2aProd R15_AX baseR5 := by unfold R20_p; rfl

theorem R20_p_w :
    R20_p.w .B = 17094983041 ∧ R20_p.w .N = 12014233081 ∧
    R20_p.w .A = 3539982992 ∧ R20_p.w .D = 2586910648 ∧
    R20_p.w .O = 1089225536 ∧ R20_p.w .H = 1089225536 ∧ R20_p.w .V = 1089225536 := by
  have hw := w_s2aProd R15_AX baseR5
  have hL := R15_AX_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R20_p_def]; exact hw

@[irreducible] noncomputable def R25_p : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  s2aProd R20_p baseR5

theorem R25_p_def : R25_p = s2aProd R20_p baseR5 := by unfold R25_p; rfl

theorem R25_p_w :
    R25_p.w .B = 6235129209959 ∧ R25_p.w .N = 4144293265882 ∧
    R25_p.w .A = 1452244583530 ∧ R25_p.w .D = 1061255657195 ∧
    R25_p.w .O = 446844487240 ∧ R25_p.w .H = 446844487240 ∧ R25_p.w .V = 446844487240 := by
  have hw := w_s2aProd R20_p baseR5
  have hL := R20_p_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R25_p_def]; exact hw

@[irreducible] noncomputable def R30_p : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R25_p baseR5

theorem R30_p_def : R30_p = s2aProd R25_p baseR5 := by unfold R30_p; rfl

theorem R30_p_w :
    R30_p.w .B = 2278627390226881 ∧ R30_p.w .N = 1447569942446629 ∧
    R30_p.w .A = 575374380809592 ∧ R30_p.w .D = 420465893668548 ∧
    R30_p.w .O = 177038271018336 ∧ R30_p.w .H = 177038271018336 ∧ R30_p.w .V = 177038271018336 := by
  have hw := w_s2aProd R25_p baseR5
  have hL := R25_p_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R30_p_def]; exact hw

@[irreducible] noncomputable def R35_p : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  s2aProd R30_p baseR5

theorem R35_p_def : R35_p = s2aProd R30_p baseR5 := by unfold R35_p; rfl

theorem R35_p_w :
    R35_p.w .B = 833960677483100519 ∧ R35_p.w .N = 510930333819330838 ∧
    R35_p.w .A = 222907369124300978 ∧ R35_p.w .D = 162893846667758407 ∧
    R35_p.w .O = 68586882807477224 ∧ R35_p.w .H = 68586882807477224 ∧ R35_p.w .V = 68586882807477224 := by
  have hw := w_s2aProd R30_p baseR5
  have hL := R30_p_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R35_p_def]; exact hw

@[irreducible] noncomputable def R40_p : Realisation Letter Letter.sep (strongPowPi C7 40) :=
  s2aProd R35_p baseR5

theorem R40_p_def : R40_p = s2aProd R35_p baseR5 := by unfold R40_p; rfl

theorem R40_p_w :
    R40_p.w .B = 305564702669106036481 ∧ R40_p.w .N = 181880622200467202161 ∧
    R40_p.w .A = 85060361537327516704 ∧ R40_p.w .D = 62159494969585492976 ∧
    R40_p.w .O = 26172418934562312832 ∧ R40_p.w .H = 26172418934562312832 ∧
    R40_p.w .V = 26172418934562312832 := by
  have hw := w_s2aProd R35_p baseR5
  have hL := R35_p_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R40_p_def]; exact hw

@[irreducible] noncomputable def R45_p : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R40_p baseR5

theorem R45_p_def : R45_p = s2aProd R40_p baseR5 := by unfold R45_p; rfl

theorem R45_p_w :
    R45_p.w .B = 112053245962319675251559 ∧ R45_p.w .N = 65190453891361524531442 ∧
    R45_p.w .A = 32118332592231607634874 ∧ R45_p.w .D = 23471089202015405579331 ∧
    R45_p.w .O = 9882563874532802349192 ∧ R45_p.w .H = 9882563874532802349192 ∧
    R45_p.w .V = 9882563874532802349192 := by
  have hw := w_s2aProd R40_p baseR5
  have hL := R40_p_w; have hR := baseR5_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R45_p_def]; exact hw

open Classical in
private theorem sigR_R10A_eq_5x5 (x : Fin 10 → ZMod 7) :
    sigR (s2aProd baseR5 baseR5) x = sigR R10A x := by
  apply sigR_congr
  · rw [← R10_def]; exact R10A_N_eq_R10_N.symm
  · rw [← R10_def]; exact R10A_AD_eq.symm

open Classical in
private theorem sigR_R20p_eq_20 (x : Fin 20 → ZMod 7) :
    sigR R20_p x = sigR (s2aProd (s2aProd R10A baseR5) baseR5) x := by
  rw [R20_p_def, R15_AX_def]

open Classical in
private theorem sigR_R20L_eq_R20p (x : Fin 20 → ZMod 7) :
    sigR R20L_w24 x = sigR R20_p x := by
  rw [sigR_R20p_eq_20, R20L_w24_def]
  have ha := sigR_s2aProd_assoc_cast R10A baseR5 baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha]
  exact sigR_s2aProd_congr_right R10A (fun y => (sigR_sigma R10A y).trans (sigR_R10A_eq_5x5 y).symm) x

open Classical in
private theorem sigR_R25p_eq_25 (x : Fin 25 → ZMod 7) :
    sigR R25_p x = sigR (s2aProd (s2aProd R10A baseR5) R10A) x := by
  rw [R25_p_def, R20_p_def]
  have ha := sigR_s2aProd_assoc_cast R15_AX baseR5 baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha, R15_AX_def]
  exact sigR_s2aProd_congr_right (s2aProd R10A baseR5) sigR_R10A_eq_5x5 x

open Classical in
private theorem sigR_R30p_eq_R30L (x : Fin 30 → ZMod 7) :
    sigR R30_p x = sigR R30L_w24 x := by
  rw [R30_p_def, R25_p_def, R30L_w24_def]
  have ha := sigR_s2aProd_assoc_cast R20_p baseR5 baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha]
  have h1 : sigR (s2aProd R20_p (s2aProd baseR5 baseR5)) x =
      sigR (s2aProd R20_p R10A.sigma) x :=
    sigR_s2aProd_congr_right R20_p (fun y => (sigR_R10A_eq_5x5 y).trans (sigR_sigma R10A y).symm) x
  rw [h1]
  exact sigR_s2aProd_congr_left (fun y => (sigR_R20L_eq_R20p y).symm) R10A.sigma x

open Classical in
private theorem sigR_R35p_eq_35 (x : Fin 35 → ZMod 7) :
    sigR R35_p x = sigR (s2aProd (s2aProd R15_AX R10A) R10A) x := by
  rw [R35_p_def, R30_p_def]
  have ha := sigR_s2aProd_assoc_cast R25_p baseR5 baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha]
  have h1 := sigR_s2aProd_congr_right R25_p sigR_R10A_eq_5x5 x
  have h2 := sigR_s2aProd_congr_left sigR_R25p_eq_25 R10A x
  rw [h1, h2, R15_AX_def]

open Classical in
private theorem sigR_R40p_eq_40 (x : Fin 40 → ZMod 7) :
    sigR R40_p x = sigR (s2aProd (s2aProd R15_AX R10A) R15_AX) x := by
  rw [R40_p_def]
  have h1 := sigR_s2aProd_congr_left sigR_R35p_eq_35 baseR5 x
  rw [h1]
  have ha := sigR_s2aProd_assoc_cast (s2aProd R15_AX R10A) R10A baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha, R15_AX_def]

open Classical in
private theorem sigR_R30p_eq_15x15 (x : Fin 30 → ZMod 7) :
    sigR R30_p x = sigR (s2aProd R15_AX R15_AX) x := by
  rw [R30_p_def]
  have h1 := sigR_s2aProd_congr_left sigR_R25p_eq_25 baseR5 x
  rw [h1]
  have ha := sigR_s2aProd_assoc_cast (s2aProd R10A baseR5) R10A baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha, R15_AX_def]

open Classical in
private theorem sigR_R40p_eq_30x10 (x : Fin 40 → ZMod 7) :
    sigR R40_p x = sigR (s2aProd R30_p R10A) x := by
  rw [R40_p_def, R35_p_def]
  have ha := sigR_s2aProd_assoc_cast R30_p baseR5 baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha]
  exact sigR_s2aProd_congr_right R30_p sigR_R10A_eq_5x5 x

open Classical in
private theorem sigR_R45p_eq_45 (x : Fin 45 → ZMod 7) :
    sigR R45_p x = sigR (s2aProd (s2aProd R15_AX R15_AX) R15_AX) x := by
  rw [R45_p_def]
  have h1 := sigR_s2aProd_congr_left sigR_R40p_eq_30x10 baseR5 x
  rw [h1]
  have ha := sigR_s2aProd_assoc_cast R30_p R10A baseR5 x
  rw [strongPowPiCast_rfl] at ha
  rw [ha, ← R15_AX_def]
  exact sigR_s2aProd_congr_left sigR_R30p_eq_15x15 R15_AX x

/-! #### Instantiation 1: `J20_w26` (`18,184,849,857`) & `alpha_c7_pow20_ge_18184849857` -/

@[irreducible] def J20_w26 : Finset (Fin 20 → ZMod 7) :=
  C21List.toFinset.biUnion (blockC21 R10A baseR5 baseR5 T10_T4_pi_iso T4_pi_iso T4_pi_iso)

theorem J20_w26_def :
    J20_w26 = C21List.toFinset.biUnion (blockC21 R10A baseR5 baseR5 T10_T4_pi_iso T4_pi_iso T4_pi_iso) := by
  unfold J20_w26; rfl

theorem J20_w26_indep : (strongPowPi C7 20).IsIndepSet (J20_w26 : Set (Fin 20 → ZMod 7)) := by
  rw [J20_w26_def]
  exact biUnion_C21_indep R10A baseR5 baseR5 T10_T4_pi_iso T4_pi_iso T4_pi_iso C21List C21List_sep_ok

private theorem J20_w26_card_sum_val : c21CardSum mkW_R10A mkW_R5 mkW_R5 = 18184849857 := by rfl

theorem J20_w26_card : J20_w26.card = 18184849857 := by
  rw [J20_w26_def, biUnion_C21_card _ _ _ _ _ _ C21List C21List_sep_ok]
  have hmap : (C21List.map fun w => R10A.w w.1 * baseR5.w w.2.1 * baseR5.w w.2.2).sum =
      c21CardSum mkW_R10A mkW_R5 mkW_R5 :=
    congrArg List.sum (List.map_congr_left fun w _ => by rw [R10A_w_fn w.1, baseR5_w_fn w.2.1, baseR5_w_fn w.2.2])
  rw [hmap, J20_w26_card_sum_val]

theorem alpha_c7_pow20_ge_18184849857 :
    18184849857 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum := by
  have hiso : strongPowPi C7 20 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 20 :=
    (strongPowEquivPi C7 20).symm.trans
      ((strongPowCongr c7IsoCycleGraph 20).trans (strongPowEquivPi (SimpleGraph.cycleGraph 7) 20))
  have hind := isIndepSet_map_iso hiso J20_w26_indep
  have hcard : (J20_w26.map hiso.toEquiv.toEmbedding).card = 18184849857 := by
    rw [Finset.card_map, J20_w26_card]
  exact hcard ▸ hind.card_le_indepNum

theorem alpha_c7_pow20_w26_gt_pow20 : (18184254657 : ℕ) < 18184849857 := by decide

open Classical in
noncomputable def J20_w26_out : Finset (Fin 20 → ZMod 7) :=
  J20_w26.filter fun w => ¬inNbr (strongPowPi C7 20) (R20_p.P .N) w

open Classical in
@[irreducible] noncomputable def J20_w26_in : Finset (Fin 20 → ZMod 7) :=
  J20_w26 \ J20_w26_out

open Classical in
theorem J20_w26_out_indep : (strongPowPi C7 20).IsIndepSet (J20_w26_out : Set (Fin 20 → ZMod 7)) :=
  isIndepSet_subset J20_w26_indep (Finset.filter_subset _ _)

open Classical in
theorem J20_w26_in_indep : (strongPowPi C7 20).IsIndepSet (J20_w26_in : Set (Fin 20 → ZMod 7)) := by
  unfold J20_w26_in; exact isIndepSet_subset J20_w26_indep Finset.sdiff_subset

open Classical in
theorem J20_w26_out_sep_in : Sep (strongPowPi C7 20) J20_w26_out J20_w26_in := by
  unfold J20_w26_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J20_w26_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J20_w26_out_sep_R20pN : Sep (strongPowPi C7 20) J20_w26_out (R20_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

open Classical in
theorem J20_w26_out_sep_R20LN : Sep (strongPowPi C7 20) J20_w26_out (R20L_w24.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw
  exact (not_inNbr_of_sigR_eq sigR_R20L_eq_R20p w).mpr (Finset.mem_filter.mp hw).2

private theorem J20_w26_avoid_val : c21AvoidSum vec4_R10A_T4 vec4_R5_T4 vec4_R5_T4 = 5417458344 := by rfl

open Classical in
theorem J20_w26_out_card : J20_w26_out.card = 5417458344 := by
  rw [J20_w26_out, J20_w26_def,
      biUnion_C21_avoid_sum R10A baseR5 baseR5 T10_T4_pi_iso T4_pi_iso T4_pi_iso
        R10A baseR5 baseR5 vec4_R10A_T4 vec4_R5_T4 vec4_R5_T4
        sum_T10_T4_R10A_sigR sum_T4_baseR5_sigR sum_T4_baseR5_sigR
        R20_p sigR_R20p_eq_20 C21List C21List_sep_ok]
  exact J20_w26_avoid_val

theorem J20_w26_in_card : J20_w26_in.card = 12767391513 := by
  classical
  unfold J20_w26_in
  rw [Finset.card_sdiff_of_subset (by rw [J20_w26_out]; exact Finset.filter_subset _ _),
      J20_w26_card, J20_w26_out_card]

/-! #### Instantiation 2: `J25_w26` (`6,682,409,489,071`, `out = 2,168,581,262,535`) -/

@[irreducible] def J25_w26 : Finset (Fin 25 → ZMod 7) :=
  C21List.toFinset.biUnion (blockC21 R10A baseR5 R10A.sigma T10_T4_pi_iso T4_pi_iso T10_T4_pi_iso)

theorem J25_w26_def :
    J25_w26 = C21List.toFinset.biUnion (blockC21 R10A baseR5 R10A.sigma T10_T4_pi_iso T4_pi_iso T10_T4_pi_iso) := by
  unfold J25_w26; rfl

theorem J25_w26_indep : (strongPowPi C7 25).IsIndepSet (J25_w26 : Set (Fin 25 → ZMod 7)) := by
  rw [J25_w26_def]
  exact biUnion_C21_indep R10A baseR5 R10A.sigma T10_T4_pi_iso T4_pi_iso T10_T4_pi_iso C21List C21List_sep_ok

private theorem J25_w26_card_sum_val :
    c21CardSum mkW_R10A mkW_R5 (fun l => mkW_R10A (Letter.sigma l)) = 6682409489071 := by rfl

theorem J25_w26_card : J25_w26.card = 6682409489071 := by
  rw [J25_w26_def, biUnion_C21_card _ _ _ _ _ _ C21List C21List_sep_ok]
  have hmap : (C21List.map fun w => R10A.w w.1 * baseR5.w w.2.1 * R10A.sigma.w w.2.2).sum =
      c21CardSum mkW_R10A mkW_R5 (fun l => mkW_R10A (Letter.sigma l)) :=
    congrArg List.sum (List.map_congr_left fun w _ => by
      rw [R10A_w_fn w.1, baseR5_w_fn w.2.1, R10A_sigma_w_fn w.2.2])
  rw [hmap, J25_w26_card_sum_val]

open Classical in
noncomputable def J25_w26_out : Finset (Fin 25 → ZMod 7) :=
  J25_w26.filter fun w => ¬inNbr (strongPowPi C7 25) (R25_p.P .N) w

open Classical in
@[irreducible] noncomputable def J25_w26_in : Finset (Fin 25 → ZMod 7) :=
  J25_w26 \ J25_w26_out

open Classical in
theorem J25_w26_out_indep : (strongPowPi C7 25).IsIndepSet (J25_w26_out : Set (Fin 25 → ZMod 7)) :=
  isIndepSet_subset J25_w26_indep (Finset.filter_subset _ _)

open Classical in
theorem J25_w26_in_indep : (strongPowPi C7 25).IsIndepSet (J25_w26_in : Set (Fin 25 → ZMod 7)) := by
  unfold J25_w26_in; exact isIndepSet_subset J25_w26_indep Finset.sdiff_subset

open Classical in
theorem J25_w26_out_sep_in : Sep (strongPowPi C7 25) J25_w26_out J25_w26_in := by
  unfold J25_w26_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J25_w26_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J25_w26_out_sep_R25pN : Sep (strongPowPi C7 25) J25_w26_out (R25_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem J25_w26_avoid_val :
    c21AvoidSum vec4_R10A_T4 vec4_R5_T4 (fun l => vec4_R10A_T4 (Letter.sigma l)) = 2168581262535 := by rfl

open Classical in
theorem J25_w26_out_card : J25_w26_out.card = 2168581262535 := by
  rw [J25_w26_out, J25_w26_def,
      biUnion_C21_avoid_sum R10A baseR5 R10A.sigma T10_T4_pi_iso T4_pi_iso T10_T4_pi_iso
        R10A baseR5 R10A vec4_R10A_T4 vec4_R5_T4 (fun l => vec4_R10A_T4 (Letter.sigma l))
        sum_T10_T4_R10A_sigR sum_T4_baseR5_sigR
        (sum_sigma_bridge T10_T4_pi_iso R10A R10A vec4_R10A_T4 sum_T10_T4_R10A_sigR)
        R25_p sigR_R25p_eq_25 C21List C21List_sep_ok]
  exact J25_w26_avoid_val

theorem J25_w26_in_card : J25_w26_in.card = 4513828226536 := by
  classical
  unfold J25_w26_in
  rw [Finset.card_sdiff_of_subset (by rw [J25_w26_out]; exact Finset.filter_subset _ _),
      J25_w26_card, J25_w26_out_card]

/-! #### `J30_w24` Reuse on `R30_p` (`sigR R30_p = sigR R30L_w24`) -/

open Classical in
theorem J30_w24_out_sep_R30pN : Sep (strongPowPi C7 30) J30_w24_out (R30_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw
  have hL : ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) w :=
    (sep_iff_not_inNbr.mp J30_w24_out_sep_R30LN) w hw
  exact (not_inNbr_of_sigR_eq sigR_R30p_eq_R30L w).mpr hL

/-! #### Instantiation 3: `J35_w26` (`902,702,618,694,905,167`, `out = 319,815,425,606,940,743`) -/

@[irreducible] def J35_w26 : Finset (Fin 35 → ZMod 7) :=
  C21List.toFinset.biUnion (blockC21 R15_JJ_w2b R10A.sigma R10A.sigma T15_444_pi_iso T10_T4_pi_iso T10_T4_pi_iso)

theorem J35_w26_def :
    J35_w26 = C21List.toFinset.biUnion
      (blockC21 R15_JJ_w2b R10A.sigma R10A.sigma T15_444_pi_iso T10_T4_pi_iso T10_T4_pi_iso) := by
  unfold J35_w26; rfl

theorem J35_w26_indep : (strongPowPi C7 35).IsIndepSet (J35_w26 : Set (Fin 35 → ZMod 7)) := by
  rw [J35_w26_def]
  exact biUnion_C21_indep R15_JJ_w2b R10A.sigma R10A.sigma T15_444_pi_iso T10_T4_pi_iso T10_T4_pi_iso C21List C21List_sep_ok

private theorem J35_w26_card_sum_val :
    c21CardSum mkW_R15JJ (fun l => mkW_R10A (Letter.sigma l)) (fun l => mkW_R10A (Letter.sigma l)) =
      902702618694905167 := by rfl

theorem J35_w26_card : J35_w26.card = 902702618694905167 := by
  rw [J35_w26_def, biUnion_C21_card _ _ _ _ _ _ C21List C21List_sep_ok]
  have hmap : (C21List.map fun w => R15_JJ_w2b.w w.1 * R10A.sigma.w w.2.1 * R10A.sigma.w w.2.2).sum =
      c21CardSum mkW_R15JJ (fun l => mkW_R10A (Letter.sigma l)) (fun l => mkW_R10A (Letter.sigma l)) :=
    congrArg List.sum (List.map_congr_left fun w _ => by
      rw [R15JJ_w_fn w.1, R10A_sigma_w_fn w.2.1, R10A_sigma_w_fn w.2.2])
  rw [hmap, J35_w26_card_sum_val]

open Classical in
noncomputable def J35_w26_out : Finset (Fin 35 → ZMod 7) :=
  J35_w26.filter fun w => ¬inNbr (strongPowPi C7 35) (R35_p.P .N) w

open Classical in
@[irreducible] noncomputable def J35_w26_in : Finset (Fin 35 → ZMod 7) :=
  J35_w26 \ J35_w26_out

open Classical in
theorem J35_w26_out_indep : (strongPowPi C7 35).IsIndepSet (J35_w26_out : Set (Fin 35 → ZMod 7)) :=
  isIndepSet_subset J35_w26_indep (Finset.filter_subset _ _)

open Classical in
theorem J35_w26_in_indep : (strongPowPi C7 35).IsIndepSet (J35_w26_in : Set (Fin 35 → ZMod 7)) := by
  unfold J35_w26_in; exact isIndepSet_subset J35_w26_indep Finset.sdiff_subset

open Classical in
theorem J35_w26_out_sep_in : Sep (strongPowPi C7 35) J35_w26_out J35_w26_in := by
  unfold J35_w26_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J35_w26_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J35_w26_out_sep_R35pN : Sep (strongPowPi C7 35) J35_w26_out (R35_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem J35_w26_avoid_val :
    c21AvoidSum vec4_R15JJ_444 (fun l => vec4_R10A_T4 (Letter.sigma l))
      (fun l => vec4_R10A_T4 (Letter.sigma l)) = 319815425606940743 := by rfl

open Classical in
theorem J35_w26_out_card : J35_w26_out.card = 319815425606940743 := by
  rw [J35_w26_out, J35_w26_def,
      biUnion_C21_avoid_sum R15_JJ_w2b R10A.sigma R10A.sigma T15_444_pi_iso T10_T4_pi_iso T10_T4_pi_iso
        R15_AX R10A R10A vec4_R15JJ_444 (fun l => vec4_R10A_T4 (Letter.sigma l))
        (fun l => vec4_R10A_T4 (Letter.sigma l))
        sum_T15_444_R15JJ_sigR
        (sum_sigma_bridge T10_T4_pi_iso R10A R10A vec4_R10A_T4 sum_T10_T4_R10A_sigR)
        (sum_sigma_bridge T10_T4_pi_iso R10A R10A vec4_R10A_T4 sum_T10_T4_R10A_sigR)
        R35_p sigR_R35p_eq_35 C21List C21List_sep_ok]
  exact J35_w26_avoid_val

theorem J35_w26_in_card : J35_w26_in.card = 582887193087964424 := by
  classical
  unfold J35_w26_in
  rw [Finset.card_sdiff_of_subset (by rw [J35_w26_out]; exact Finset.filter_subset _ _),
      J35_w26_card, J35_w26_out_card]

/-! #### Instantiation 4: `J40_w26` (`331,817,978,848,716,312,193`, `out = 119,862,784,795,595,905,616`) -/

@[irreducible] def J40_w26 : Finset (Fin 40 → ZMod 7) :=
  C21List.toFinset.biUnion (blockC21 R15_JJ_w2b R10A.sigma R15_JJ_w2b.sigma T15_444_pi_iso T10_T4_pi_iso T15_444_pi_iso)

theorem J40_w26_def :
    J40_w26 = C21List.toFinset.biUnion
      (blockC21 R15_JJ_w2b R10A.sigma R15_JJ_w2b.sigma T15_444_pi_iso T10_T4_pi_iso T15_444_pi_iso) := by
  unfold J40_w26; rfl

theorem J40_w26_indep : (strongPowPi C7 40).IsIndepSet (J40_w26 : Set (Fin 40 → ZMod 7)) := by
  rw [J40_w26_def]
  exact biUnion_C21_indep R15_JJ_w2b R10A.sigma R15_JJ_w2b.sigma T15_444_pi_iso T10_T4_pi_iso T15_444_pi_iso
    C21List C21List_sep_ok

private theorem J40_w26_card_sum_val :
    c21CardSum mkW_R15JJ (fun l => mkW_R10A (Letter.sigma l)) (fun l => mkW_R15JJ (Letter.sigma l)) =
      331817978848716312193 := by rfl

theorem J40_w26_card : J40_w26.card = 331817978848716312193 := by
  rw [J40_w26_def, biUnion_C21_card _ _ _ _ _ _ C21List C21List_sep_ok]
  have hmap : (C21List.map fun w => R15_JJ_w2b.w w.1 * R10A.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2).sum =
      c21CardSum mkW_R15JJ (fun l => mkW_R10A (Letter.sigma l)) (fun l => mkW_R15JJ (Letter.sigma l)) :=
    congrArg List.sum (List.map_congr_left fun w _ => by
      rw [R15JJ_w_fn w.1, R10A_sigma_w_fn w.2.1, R15JJ_sigma_w_fn w.2.2])
  rw [hmap, J40_w26_card_sum_val]

open Classical in
noncomputable def J40_w26_out : Finset (Fin 40 → ZMod 7) :=
  J40_w26.filter fun w => ¬inNbr (strongPowPi C7 40) (R40_p.P .N) w

open Classical in
@[irreducible] noncomputable def J40_w26_in : Finset (Fin 40 → ZMod 7) :=
  J40_w26 \ J40_w26_out

open Classical in
theorem J40_w26_out_indep : (strongPowPi C7 40).IsIndepSet (J40_w26_out : Set (Fin 40 → ZMod 7)) :=
  isIndepSet_subset J40_w26_indep (Finset.filter_subset _ _)

open Classical in
theorem J40_w26_in_indep : (strongPowPi C7 40).IsIndepSet (J40_w26_in : Set (Fin 40 → ZMod 7)) := by
  unfold J40_w26_in; exact isIndepSet_subset J40_w26_indep Finset.sdiff_subset

open Classical in
theorem J40_w26_out_sep_in : Sep (strongPowPi C7 40) J40_w26_out J40_w26_in := by
  unfold J40_w26_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J40_w26_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J40_w26_out_sep_R40pN : Sep (strongPowPi C7 40) J40_w26_out (R40_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem J40_w26_avoid_val :
    c21AvoidSum vec4_R15JJ_444 (fun l => vec4_R10A_T4 (Letter.sigma l))
      (fun l => vec4_R15JJ_444 (Letter.sigma l)) = 119862784795595905616 := by rfl

open Classical in
theorem J40_w26_out_card : J40_w26_out.card = 119862784795595905616 := by
  rw [J40_w26_out, J40_w26_def,
      biUnion_C21_avoid_sum R15_JJ_w2b R10A.sigma R15_JJ_w2b.sigma
        T15_444_pi_iso T10_T4_pi_iso T15_444_pi_iso
        R15_AX R10A R15_AX vec4_R15JJ_444 (fun l => vec4_R10A_T4 (Letter.sigma l))
        (fun l => vec4_R15JJ_444 (Letter.sigma l))
        sum_T15_444_R15JJ_sigR
        (sum_sigma_bridge T10_T4_pi_iso R10A R10A vec4_R10A_T4 sum_T10_T4_R10A_sigR)
        (sum_sigma_bridge T15_444_pi_iso R15_JJ_w2b R15_AX vec4_R15JJ_444 sum_T15_444_R15JJ_sigR)
        R40_p sigR_R40p_eq_40 C21List C21List_sep_ok]
  exact J40_w26_avoid_val

theorem J40_w26_in_card : J40_w26_in.card = 211955194053120406577 := by
  classical
  unfold J40_w26_in
  rw [Finset.card_sdiff_of_subset (by rw [J40_w26_out]; exact Finset.filter_subset _ _),
      J40_w26_card, J40_w26_out_card]

/-! #### Instantiation 5: `J45_p_w26` (`121,977,107,319,906,017,802,671`, `out = 44,469,199,701,243,452,198,295`) -/

@[irreducible] def J45_p_w26 : Finset (Fin 45 → ZMod 7) :=
  C21List.toFinset.biUnion (blockC21 R15_JJ_w2b R15_JJ_w2b.sigma R15_JJ_w2b.sigma
    T15_444_pi_iso T15_444_pi_iso T15_444_pi_iso)

theorem J45_p_w26_def :
    J45_p_w26 = C21List.toFinset.biUnion (blockC21 R15_JJ_w2b R15_JJ_w2b.sigma R15_JJ_w2b.sigma
      T15_444_pi_iso T15_444_pi_iso T15_444_pi_iso) := by
  unfold J45_p_w26; rfl

theorem J45_p_w26_indep : (strongPowPi C7 45).IsIndepSet (J45_p_w26 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_p_w26_def]
  exact biUnion_C21_indep R15_JJ_w2b R15_JJ_w2b.sigma R15_JJ_w2b.sigma
    T15_444_pi_iso T15_444_pi_iso T15_444_pi_iso C21List C21List_sep_ok

private theorem J45_p_w26_card_sum_val :
    c21CardSum mkW_R15JJ (fun l => mkW_R15JJ (Letter.sigma l)) (fun l => mkW_R15JJ (Letter.sigma l)) =
      121977107319906017802671 := by rfl

theorem J45_p_w26_card : J45_p_w26.card = 121977107319906017802671 := by
  rw [J45_p_w26_def, biUnion_C21_card _ _ _ _ _ _ C21List C21List_sep_ok]
  have hmap : (C21List.map fun w => R15_JJ_w2b.w w.1 * R15_JJ_w2b.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2).sum =
      c21CardSum mkW_R15JJ (fun l => mkW_R15JJ (Letter.sigma l)) (fun l => mkW_R15JJ (Letter.sigma l)) :=
    congrArg List.sum (List.map_congr_left fun w _ => by
      rw [R15JJ_w_fn w.1, R15JJ_sigma_w_fn w.2.1, R15JJ_sigma_w_fn w.2.2])
  rw [hmap, J45_p_w26_card_sum_val]

open Classical in
noncomputable def J45_p_w26_out : Finset (Fin 45 → ZMod 7) :=
  J45_p_w26.filter fun w => ¬inNbr (strongPowPi C7 45) (R45_p.P .N) w

open Classical in
@[irreducible] noncomputable def J45_p_w26_in : Finset (Fin 45 → ZMod 7) :=
  J45_p_w26 \ J45_p_w26_out

open Classical in
theorem J45_p_w26_out_indep : (strongPowPi C7 45).IsIndepSet (J45_p_w26_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_p_w26_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_p_w26_in_indep : (strongPowPi C7 45).IsIndepSet (J45_p_w26_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_p_w26_in; exact isIndepSet_subset J45_p_w26_indep Finset.sdiff_subset

open Classical in
theorem J45_p_w26_out_sep_in : Sep (strongPowPi C7 45) J45_p_w26_out J45_p_w26_in := by
  unfold J45_p_w26_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_p_w26_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_p_w26_out_sep_R45pN : Sep (strongPowPi C7 45) J45_p_w26_out (R45_p.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem J45_p_w26_avoid_val :
    c21AvoidSum vec4_R15JJ_444 (fun l => vec4_R15JJ_444 (Letter.sigma l))
      (fun l => vec4_R15JJ_444 (Letter.sigma l)) = 44469199701243452198295 := by rfl

open Classical in
theorem J45_p_w26_out_card : J45_p_w26_out.card = 44469199701243452198295 := by
  rw [J45_p_w26_out, J45_p_w26_def,
      biUnion_C21_avoid_sum R15_JJ_w2b R15_JJ_w2b.sigma R15_JJ_w2b.sigma
        T15_444_pi_iso T15_444_pi_iso T15_444_pi_iso
        R15_AX R15_AX R15_AX vec4_R15JJ_444 (fun l => vec4_R15JJ_444 (Letter.sigma l))
        (fun l => vec4_R15JJ_444 (Letter.sigma l))
        sum_T15_444_R15JJ_sigR
        (sum_sigma_bridge T15_444_pi_iso R15_JJ_w2b R15_AX vec4_R15JJ_444 sum_T15_444_R15JJ_sigR)
        (sum_sigma_bridge T15_444_pi_iso R15_JJ_w2b R15_AX vec4_R15JJ_444 sum_T15_444_R15JJ_sigR)
        R45_p sigR_R45p_eq_45 C21List C21List_sep_ok]
  exact J45_p_w26_avoid_val

theorem J45_p_w26_in_card : J45_p_w26_in.card = 77507907618662565604376 := by
  classical
  unfold J45_p_w26_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_p_w26_out]; exact Finset.filter_subset _ _),
      J45_p_w26_card, J45_p_w26_out_card]

/-! ### Section 3: The `+ baseR5` Pumping Ladder (`R40_w26`, `G30_w26`, `R55_w26`) -/

private theorem hetGao_OHV_eq_s2aProd {dL dR : ℕ}
    (R_L : Realisation Letter Letter.sep (strongPowPi C7 dL))
    (R_R : Realisation Letter Letter.sep (strongPowPi C7 dR))
    (inp : HetLeftInput R_L) :
    (R_L.hetGao R_R inp).P .O = (s2aProd R_L R_R).P .O ∧
    (R_L.hetGao R_R inp).P .H = (s2aProd R_L R_R).P .H ∧
    (R_L.hetGao R_R inp).P .V = (s2aProd R_L R_R).P .V := by
  simp [s2aProd, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, s2aFam]

-- Chain A (Slot 0): starts from `inp15_JJ_JJ_w2b`

@[irreducible] noncomputable def sb20_A_w26 : Realisation Letter Letter.sep (strongPowPi C7 20) :=
  R15_AX.hetGao baseR5 inp15_JJ_JJ_w2b

theorem sb20_A_w26_def : sb20_A_w26 = R15_AX.hetGao baseR5 inp15_JJ_JJ_w2b := by unfold sb20_A_w26; rfl

theorem sb20_A_w26_OHV_eq :
    sb20_A_w26.P .O = R20_p.P .O ∧ sb20_A_w26.P .H = R20_p.P .H ∧ sb20_A_w26.P .V = R20_p.P .V := by
  rw [sb20_A_w26_def, R20_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

theorem sb20_A_w26_w :
    sb20_A_w26.w .B = 17094983041 ∧ sb20_A_w26.w .N = 11936572036 ∧
    sb20_A_w26.w .A = 3587090442 ∧ sb20_A_w26.w .D = 2621335323 ∧
    sb20_A_w26.w .O = 1089225536 ∧ sb20_A_w26.w .H = 1089225536 ∧ sb20_A_w26.w .V = 1089225536 := by
  have hw := w_hetGao R15_AX baseR5 inp15_JJ_JJ_w2b
  have hL := R15_AX_w; have hR := baseR5_w; have hjj := R15_JJ_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_JJ_JJ_w2b_fields
  have cN : inp15_JJ_JJ_w2b.J0_N.card = 35275258 := by rw [fN]; exact hjj.2.1
  have cA : inp15_JJ_JJ_w2b.J0_A.card = 8180458 := by rw [fA]; exact hjj.2.2.1
  have cD : inp15_JJ_JJ_w2b.J0_D.card = 5978027 := by rw [fD]; exact hjj.2.2.2.1
  have cHo : inp15_JJ_JJ_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
  have cHi : inp15_JJ_JJ_w2b.JH_in.card = 36653191 := by rw [fHi]; exact J15_w2b_in_card
  have cVo : inp15_JJ_JJ_w2b.JV_out.card = 12843088 := by rw [fVo]; exact J15_w2b_out_card
  have cVi : inp15_JJ_JJ_w2b.JV_in.card = 36653191 := by rw [fVi]; exact J15_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb20_A_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp20_A_w26 : HetLeftInput R20_p :=
  HetLeftInput.ofSiblingAndParts R20_p sb20_A_w26
    sb20_A_w26_OHV_eq.1 sb20_A_w26_OHV_eq.2.1 sb20_A_w26_OHV_eq.2.2
    J20_w26_out J20_w26_in J20_w26_out J20_w26_in
    J20_w26_out_indep J20_w26_in_indep J20_w26_out_sep_in J20_w26_out_sep_R20pN
    J20_w26_out_indep J20_w26_in_indep J20_w26_out_sep_in J20_w26_out_sep_R20pN

open Classical in
theorem inp20_A_w26_fields :
    inp20_A_w26.J0_N = sb20_A_w26.P .N ∧ inp20_A_w26.J0_A = sb20_A_w26.P .A ∧
    inp20_A_w26.J0_D = sb20_A_w26.P .D ∧ inp20_A_w26.JH_out = J20_w26_out ∧
    inp20_A_w26.JH_in = J20_w26_in ∧ inp20_A_w26.JV_out = J20_w26_out ∧
    inp20_A_w26.JV_in = J20_w26_in := by
  unfold inp20_A_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb25_A_w26 : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  R20_p.hetGao baseR5 inp20_A_w26

open Classical in
theorem sb25_A_w26_def : sb25_A_w26 = R20_p.hetGao baseR5 inp20_A_w26 := by unfold sb25_A_w26; rfl

open Classical in
theorem sb25_A_w26_OHV_eq :
    sb25_A_w26.P .O = R25_p.P .O ∧ sb25_A_w26.P .H = R25_p.P .H ∧ sb25_A_w26.P .V = R25_p.P .V := by
  rw [sb25_A_w26_def, R25_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb25_A_w26_w :
    sb25_A_w26.w .B = 6235129209959 ∧ sb25_A_w26.w .N = 4087361821072 ∧
    sb25_A_w26.w .A = 1486995301662 ∧ sb25_A_w26.w .D = 1086650412753 ∧
    sb25_A_w26.w .O = 446844487240 ∧ sb25_A_w26.w .H = 446844487240 ∧ sb25_A_w26.w .V = 446844487240 := by
  have hw := w_hetGao R20_p baseR5 inp20_A_w26
  have hL := R20_p_w; have hR := baseR5_w; have hs := sb20_A_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp20_A_w26_fields
  have cN : inp20_A_w26.J0_N.card = 11936572036 := by rw [fN]; exact hs.2.1
  have cA : inp20_A_w26.J0_A.card = 3587090442 := by rw [fA]; exact hs.2.2.1
  have cD : inp20_A_w26.J0_D.card = 2621335323 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp20_A_w26.JH_out.card = 5417458344 := by rw [fHo]; exact J20_w26_out_card
  have cHi : inp20_A_w26.JH_in.card = 12767391513 := by rw [fHi]; exact J20_w26_in_card
  have cVo : inp20_A_w26.JV_out.card = 5417458344 := by rw [fVo]; exact J20_w26_out_card
  have cVi : inp20_A_w26.JV_in.card = 12767391513 := by rw [fVi]; exact J20_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb25_A_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp25_A_w26 : HetLeftInput R25_p :=
  HetLeftInput.ofSiblingAndParts R25_p sb25_A_w26
    sb25_A_w26_OHV_eq.1 sb25_A_w26_OHV_eq.2.1 sb25_A_w26_OHV_eq.2.2
    J25_w26_out J25_w26_in J25_w26_out J25_w26_in
    J25_w26_out_indep J25_w26_in_indep J25_w26_out_sep_in J25_w26_out_sep_R25pN
    J25_w26_out_indep J25_w26_in_indep J25_w26_out_sep_in J25_w26_out_sep_R25pN

open Classical in
theorem inp25_A_w26_fields :
    inp25_A_w26.J0_N = sb25_A_w26.P .N ∧ inp25_A_w26.J0_A = sb25_A_w26.P .A ∧
    inp25_A_w26.J0_D = sb25_A_w26.P .D ∧ inp25_A_w26.JH_out = J25_w26_out ∧
    inp25_A_w26.JH_in = J25_w26_in ∧ inp25_A_w26.JV_out = J25_w26_out ∧
    inp25_A_w26.JV_in = J25_w26_in := by
  unfold inp25_A_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb30_A_w26 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R25_p.hetGao baseR5 inp25_A_w26

open Classical in
theorem sb30_A_w26_def : sb30_A_w26 = R25_p.hetGao baseR5 inp25_A_w26 := by unfold sb30_A_w26; rfl

open Classical in
theorem sb30_A_w26_OHV_eq :
    sb30_A_w26.P .O = R30_p.P .O ∧ sb30_A_w26.P .H = R30_p.P .H ∧ sb30_A_w26.P .V = R30_p.P .V := by
  rw [sb30_A_w26_def, R30_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb30_A_w26_w :
    sb30_A_w26.w .B = 2278627390226881 ∧ sb30_A_w26.w .N = 1413716663199259 ∧
    sb30_A_w26.w .A = 596172021025100 ∧ sb30_A_w26.w .D = 435664169210650 ∧
    sb30_A_w26.w .O = 177038271018336 ∧ sb30_A_w26.w .H = 177038271018336 ∧ sb30_A_w26.w .V = 177038271018336 := by
  have hw := w_hetGao R25_p baseR5 inp25_A_w26
  have hL := R25_p_w; have hR := baseR5_w; have hs := sb25_A_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp25_A_w26_fields
  have cN : inp25_A_w26.J0_N.card = 4087361821072 := by rw [fN]; exact hs.2.1
  have cA : inp25_A_w26.J0_A.card = 1486995301662 := by rw [fA]; exact hs.2.2.1
  have cD : inp25_A_w26.J0_D.card = 1086650412753 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp25_A_w26.JH_out.card = 2168581262535 := by rw [fHo]; exact J25_w26_out_card
  have cHi : inp25_A_w26.JH_in.card = 4513828226536 := by rw [fHi]; exact J25_w26_in_card
  have cVo : inp25_A_w26.JV_out.card = 2168581262535 := by rw [fVo]; exact J25_w26_out_card
  have cVi : inp25_A_w26.JV_in.card = 4513828226536 := by rw [fVi]; exact J25_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb30_A_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_A_w26 : HetLeftInput R30_p :=
  HetLeftInput.ofSiblingAndParts R30_p sb30_A_w26
    sb30_A_w26_OHV_eq.1 sb30_A_w26_OHV_eq.2.1 sb30_A_w26_OHV_eq.2.2
    J30_w24_out J30_w24_in J30_w24_out J30_w24_in
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30pN
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30pN

open Classical in
theorem inp30_A_w26_fields :
    inp30_A_w26.J0_N = sb30_A_w26.P .N ∧ inp30_A_w26.J0_A = sb30_A_w26.P .A ∧
    inp30_A_w26.J0_D = sb30_A_w26.P .D ∧ inp30_A_w26.JH_out = J30_w24_out ∧
    inp30_A_w26.JH_in = J30_w24_in ∧ inp30_A_w26.JV_out = J30_w24_out ∧
    inp30_A_w26.JV_in = J30_w24_in := by
  unfold inp30_A_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb35_A_w26 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30_p.hetGao baseR5 inp30_A_w26

open Classical in
theorem sb35_A_w26_def : sb35_A_w26 = R30_p.hetGao baseR5 inp30_A_w26 := by unfold sb35_A_w26; rfl

open Classical in
theorem sb35_A_w26_OHV_eq :
    sb35_A_w26.P .O = R35_p.P .O ∧ sb35_A_w26.P .H = R35_p.P .H ∧ sb35_A_w26.P .V = R35_p.P .V := by
  rw [sb35_A_w26_def, R35_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb35_A_w26_w :
    sb35_A_w26.w .B = 833960677483100519 ∧ sb35_A_w26.w .N = 493079441781195718 ∧
    sb35_A_w26.w .A = 233946074712922962 ∧ sb35_A_w26.w .D = 170960593059443703 ∧
    sb35_A_w26.w .O = 68586882807477224 ∧ sb35_A_w26.w .H = 68586882807477224 ∧
    sb35_A_w26.w .V = 68586882807477224 := by
  have hw := w_hetGao R30_p baseR5 inp30_A_w26
  have hL := R30_p_w; have hR := baseR5_w; have hs := sb30_A_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_A_w26_fields
  have cN : inp30_A_w26.J0_N.card = 1413716663199259 := by rw [fN]; exact hs.2.1
  have cA : inp30_A_w26.J0_A.card = 596172021025100 := by rw [fA]; exact hs.2.2.1
  have cD : inp30_A_w26.J0_D.card = 435664169210650 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp30_A_w26.JH_out.card = 841392805134096 := by rw [fHo]; exact J30_w24_out_card
  have cHi : inp30_A_w26.JH_in.card = 1614564767032337 := by rw [fHi]; exact J30_w24_in_card
  have cVo : inp30_A_w26.JV_out.card = 841392805134096 := by rw [fVo]; exact J30_w24_out_card
  have cVi : inp30_A_w26.JV_in.card = 1614564767032337 := by rw [fVi]; exact J30_w24_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb35_A_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp35_A_w26 : HetLeftInput R35_p :=
  HetLeftInput.ofSiblingAndParts R35_p sb35_A_w26
    sb35_A_w26_OHV_eq.1 sb35_A_w26_OHV_eq.2.1 sb35_A_w26_OHV_eq.2.2
    J35_w26_out J35_w26_in J35_w26_out J35_w26_in
    J35_w26_out_indep J35_w26_in_indep J35_w26_out_sep_in J35_w26_out_sep_R35pN
    J35_w26_out_indep J35_w26_in_indep J35_w26_out_sep_in J35_w26_out_sep_R35pN

open Classical in
theorem inp35_A_w26_fields :
    inp35_A_w26.J0_N = sb35_A_w26.P .N ∧ inp35_A_w26.J0_A = sb35_A_w26.P .A ∧
    inp35_A_w26.J0_D = sb35_A_w26.P .D ∧ inp35_A_w26.JH_out = J35_w26_out ∧
    inp35_A_w26.JH_in = J35_w26_in ∧ inp35_A_w26.JV_out = J35_w26_out ∧
    inp35_A_w26.JV_in = J35_w26_in := by
  unfold inp35_A_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def R40_w26 : Realisation Letter Letter.sep (strongPowPi C7 40) :=
  R35_p.hetGao baseR5 inp35_A_w26

open Classical in
theorem R40_w26_def : R40_w26 = R35_p.hetGao baseR5 inp35_A_w26 := by unfold R40_w26; rfl

open Classical in
theorem R40_w26_w :
    R40_w26.w .B = 305564702669106036481 ∧ R40_w26.w .N = 173163274405857354631 ∧
    R40_w26.w .A = 90485703077848268788 ∧ R40_w26.w .D = 66124167633812196422 ∧
    R40_w26.w .O = 26172418934562312832 ∧ R40_w26.w .H = 26172418934562312832 ∧
    R40_w26.w .V = 26172418934562312832 := by
  have hw := w_hetGao R35_p baseR5 inp35_A_w26
  have hL := R35_p_w; have hR := baseR5_w; have hs := sb35_A_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp35_A_w26_fields
  have cN : inp35_A_w26.J0_N.card = 493079441781195718 := by rw [fN]; exact hs.2.1
  have cA : inp35_A_w26.J0_A.card = 233946074712922962 := by rw [fA]; exact hs.2.2.1
  have cD : inp35_A_w26.J0_D.card = 170960593059443703 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp35_A_w26.JH_out.card = 319815425606940743 := by rw [fHo]; exact J35_w26_out_card
  have cHi : inp35_A_w26.JH_in.card = 582887193087964424 := by rw [fHi]; exact J35_w26_in_card
  have cVo : inp35_A_w26.JV_out.card = 319815425606940743 := by rw [fVo]; exact J35_w26_out_card
  have cVi : inp35_A_w26.JV_in.card = 582887193087964424 := by rw [fVi]; exact J35_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R40_w26_def]; exact hw

-- Chain B (`G30_w26` and Slot 2 `R55_w26`): starts from `inp15_20_w2b`

@[irreducible] noncomputable def sb20_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 20) :=
  R15_AX.hetGao baseR5 inp15_20_w2b

theorem sb20_B_w26_def : sb20_B_w26 = R15_AX.hetGao baseR5 inp15_20_w2b := by unfold sb20_B_w26; rfl

theorem sb20_B_w26_OHV_eq :
    sb20_B_w26.P .O = R20_p.P .O ∧ sb20_B_w26.P .H = R20_p.P .H ∧ sb20_B_w26.P .V = R20_p.P .V := by
  rw [sb20_B_w26_def, R20_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

theorem sb20_B_w26_w :
    sb20_B_w26.w .B = 17094983041 ∧ sb20_B_w26.w .N = 11945700092 ∧
    sb20_B_w26.w .A = 3587090442 ∧ sb20_B_w26.w .D = 2611815715 ∧
    sb20_B_w26.w .O = 1089225536 ∧ sb20_B_w26.w .H = 1089225536 ∧ sb20_B_w26.w .V = 1089225536 := by
  have hw := w_hetGao R15_AX baseR5 inp15_20_w2b
  have hL := R15_AX_w; have hR := baseR5_w; have hah := R15_Ahet_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_20_w2b_fields
  have cN : inp15_20_w2b.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
  have cA : inp15_20_w2b.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
  have cD : inp15_20_w2b.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
  have cHo : inp15_20_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
  have cHi : inp15_20_w2b.JH_in.card = 36653191 := by rw [fHi]; exact J15_w2b_in_card
  have cVo : inp15_20_w2b.JV_out.card = 12843088 := by rw [fVo]; exact J15_w2b_out_card
  have cVi : inp15_20_w2b.JV_in.card = 36653191 := by rw [fVi]; exact J15_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb20_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp20_B_w26 : HetLeftInput R20_p :=
  HetLeftInput.ofSiblingAndParts R20_p sb20_B_w26
    sb20_B_w26_OHV_eq.1 sb20_B_w26_OHV_eq.2.1 sb20_B_w26_OHV_eq.2.2
    J20_w26_out J20_w26_in J20_w26_out J20_w26_in
    J20_w26_out_indep J20_w26_in_indep J20_w26_out_sep_in J20_w26_out_sep_R20pN
    J20_w26_out_indep J20_w26_in_indep J20_w26_out_sep_in J20_w26_out_sep_R20pN

open Classical in
theorem inp20_B_w26_fields :
    inp20_B_w26.J0_N = sb20_B_w26.P .N ∧ inp20_B_w26.J0_A = sb20_B_w26.P .A ∧
    inp20_B_w26.J0_D = sb20_B_w26.P .D ∧ inp20_B_w26.JH_out = J20_w26_out ∧
    inp20_B_w26.JH_in = J20_w26_in ∧ inp20_B_w26.JV_out = J20_w26_out ∧
    inp20_B_w26.JV_in = J20_w26_in := by
  unfold inp20_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb25_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  R20_p.hetGao baseR5 inp20_B_w26

open Classical in
theorem sb25_B_w26_def : sb25_B_w26 = R20_p.hetGao baseR5 inp20_B_w26 := by unfold sb25_B_w26; rfl

open Classical in
theorem sb25_B_w26_OHV_eq :
    sb25_B_w26.P .O = R25_p.P .O ∧ sb25_B_w26.P .H = R25_p.P .H ∧ sb25_B_w26.P .V = R25_p.P .V := by
  rw [sb25_B_w26_def, R25_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb25_B_w26_w :
    sb25_B_w26.w .B = 6235129209959 ∧ sb25_B_w26.w .N = 4090301055104 ∧
    sb25_B_w26.w .A = 1486995301662 ∧ sb25_B_w26.w .D = 1083585098977 ∧
    sb25_B_w26.w .O = 446844487240 ∧ sb25_B_w26.w .H = 446844487240 ∧ sb25_B_w26.w .V = 446844487240 := by
  have hw := w_hetGao R20_p baseR5 inp20_B_w26
  have hL := R20_p_w; have hR := baseR5_w; have hs := sb20_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp20_B_w26_fields
  have cN : inp20_B_w26.J0_N.card = 11945700092 := by rw [fN]; exact hs.2.1
  have cA : inp20_B_w26.J0_A.card = 3587090442 := by rw [fA]; exact hs.2.2.1
  have cD : inp20_B_w26.J0_D.card = 2611815715 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp20_B_w26.JH_out.card = 5417458344 := by rw [fHo]; exact J20_w26_out_card
  have cHi : inp20_B_w26.JH_in.card = 12767391513 := by rw [fHi]; exact J20_w26_in_card
  have cVo : inp20_B_w26.JV_out.card = 5417458344 := by rw [fVo]; exact J20_w26_out_card
  have cVi : inp20_B_w26.JV_in.card = 12767391513 := by rw [fVi]; exact J20_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb25_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp25_B_w26 : HetLeftInput R25_p :=
  HetLeftInput.ofSiblingAndParts R25_p sb25_B_w26
    sb25_B_w26_OHV_eq.1 sb25_B_w26_OHV_eq.2.1 sb25_B_w26_OHV_eq.2.2
    J25_w26_out J25_w26_in J25_w26_out J25_w26_in
    J25_w26_out_indep J25_w26_in_indep J25_w26_out_sep_in J25_w26_out_sep_R25pN
    J25_w26_out_indep J25_w26_in_indep J25_w26_out_sep_in J25_w26_out_sep_R25pN

open Classical in
theorem inp25_B_w26_fields :
    inp25_B_w26.J0_N = sb25_B_w26.P .N ∧ inp25_B_w26.J0_A = sb25_B_w26.P .A ∧
    inp25_B_w26.J0_D = sb25_B_w26.P .D ∧ inp25_B_w26.JH_out = J25_w26_out ∧
    inp25_B_w26.JH_in = J25_w26_in ∧ inp25_B_w26.JV_out = J25_w26_out ∧
    inp25_B_w26.JV_in = J25_w26_in := by
  unfold inp25_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb30_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R25_p.hetGao baseR5 inp25_B_w26

open Classical in
theorem sb30_B_w26_def : sb30_B_w26 = R25_p.hetGao baseR5 inp25_B_w26 := by unfold sb30_B_w26; rfl

open Classical in
theorem sb30_B_w26_OHV_eq :
    sb30_B_w26.P .O = R30_p.P .O ∧ sb30_B_w26.P .H = R30_p.P .H ∧ sb30_B_w26.P .V = R30_p.P .V := by
  rw [sb30_B_w26_def, R30_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb30_B_w26_w :
    sb30_B_w26.w .B = 2278627390226881 ∧ sb30_B_w26.w .N = 1414663096557563 ∧
    sb30_B_w26.w .A = 596172021025100 ∧ sb30_B_w26.w .D = 434677138174778 ∧
    sb30_B_w26.w .O = 177038271018336 ∧ sb30_B_w26.w .H = 177038271018336 ∧
    sb30_B_w26.w .V = 177038271018336 := by
  have hw := w_hetGao R25_p baseR5 inp25_B_w26
  have hL := R25_p_w; have hR := baseR5_w; have hs := sb25_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp25_B_w26_fields
  have cN : inp25_B_w26.J0_N.card = 4090301055104 := by rw [fN]; exact hs.2.1
  have cA : inp25_B_w26.J0_A.card = 1486995301662 := by rw [fA]; exact hs.2.2.1
  have cD : inp25_B_w26.J0_D.card = 1083585098977 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp25_B_w26.JH_out.card = 2168581262535 := by rw [fHo]; exact J25_w26_out_card
  have cHi : inp25_B_w26.JH_in.card = 4513828226536 := by rw [fHi]; exact J25_w26_in_card
  have cVo : inp25_B_w26.JV_out.card = 2168581262535 := by rw [fVo]; exact J25_w26_out_card
  have cVi : inp25_B_w26.JV_in.card = 4513828226536 := by rw [fVi]; exact J25_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb30_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def G30_w26 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  sb30_B_w26.sigma

open Classical in
theorem G30_w26_def : G30_w26 = sb30_B_w26.sigma := by unfold G30_w26; rfl

open Classical in
theorem G30_w26_w :
    G30_w26.w .B = 2278627390226881 ∧ G30_w26.w .N = 1414663096557563 ∧
    G30_w26.w .A = 434677138174778 ∧ G30_w26.w .D = 596172021025100 ∧
    G30_w26.w .O = 177038271018336 ∧ G30_w26.w .H = 177038271018336 ∧ G30_w26.w .V = 177038271018336 := by
  have hw := sb30_B_w26_w
  rw [G30_w26_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp30_B_w26 : HetLeftInput R30_p :=
  HetLeftInput.ofSiblingAndParts R30_p sb30_B_w26
    sb30_B_w26_OHV_eq.1 sb30_B_w26_OHV_eq.2.1 sb30_B_w26_OHV_eq.2.2
    J30_w24_out J30_w24_in J30_w24_out J30_w24_in
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30pN
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30pN

open Classical in
theorem inp30_B_w26_fields :
    inp30_B_w26.J0_N = sb30_B_w26.P .N ∧ inp30_B_w26.J0_A = sb30_B_w26.P .A ∧
    inp30_B_w26.J0_D = sb30_B_w26.P .D ∧ inp30_B_w26.JH_out = J30_w24_out ∧
    inp30_B_w26.JH_in = J30_w24_in ∧ inp30_B_w26.JV_out = J30_w24_out ∧
    inp30_B_w26.JV_in = J30_w24_in := by
  unfold inp30_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb35_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30_p.hetGao baseR5 inp30_B_w26

open Classical in
theorem sb35_B_w26_def : sb35_B_w26 = R30_p.hetGao baseR5 inp30_B_w26 := by unfold sb35_B_w26; rfl

open Classical in
theorem sb35_B_w26_OHV_eq :
    sb35_B_w26.P .O = R35_p.P .O ∧ sb35_B_w26.P .H = R35_p.P .H ∧ sb35_B_w26.P .V = R35_p.P .V := by
  rw [sb35_B_w26_def, R35_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb35_B_w26_w :
    sb35_B_w26.w .B = 833960677483100519 ∧ sb35_B_w26.w .N = 493384193322569606 ∧
    sb35_B_w26.w .A = 233946074712922962 ∧ sb35_B_w26.w .D = 170642769065892919 ∧
    sb35_B_w26.w .O = 68586882807477224 ∧ sb35_B_w26.w .H = 68586882807477224 ∧
    sb35_B_w26.w .V = 68586882807477224 := by
  have hw := w_hetGao R30_p baseR5 inp30_B_w26
  have hL := R30_p_w; have hR := baseR5_w; have hs := sb30_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_B_w26_fields
  have cN : inp30_B_w26.J0_N.card = 1414663096557563 := by rw [fN]; exact hs.2.1
  have cA : inp30_B_w26.J0_A.card = 596172021025100 := by rw [fA]; exact hs.2.2.1
  have cD : inp30_B_w26.J0_D.card = 434677138174778 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp30_B_w26.JH_out.card = 841392805134096 := by rw [fHo]; exact J30_w24_out_card
  have cHi : inp30_B_w26.JH_in.card = 1614564767032337 := by rw [fHi]; exact J30_w24_in_card
  have cVo : inp30_B_w26.JV_out.card = 841392805134096 := by rw [fVo]; exact J30_w24_out_card
  have cVi : inp30_B_w26.JV_in.card = 1614564767032337 := by rw [fVi]; exact J30_w24_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb35_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp35_B_w26 : HetLeftInput R35_p :=
  HetLeftInput.ofSiblingAndParts R35_p sb35_B_w26
    sb35_B_w26_OHV_eq.1 sb35_B_w26_OHV_eq.2.1 sb35_B_w26_OHV_eq.2.2
    J35_w26_out J35_w26_in J35_w26_out J35_w26_in
    J35_w26_out_indep J35_w26_in_indep J35_w26_out_sep_in J35_w26_out_sep_R35pN
    J35_w26_out_indep J35_w26_in_indep J35_w26_out_sep_in J35_w26_out_sep_R35pN

open Classical in
theorem inp35_B_w26_fields :
    inp35_B_w26.J0_N = sb35_B_w26.P .N ∧ inp35_B_w26.J0_A = sb35_B_w26.P .A ∧
    inp35_B_w26.J0_D = sb35_B_w26.P .D ∧ inp35_B_w26.JH_out = J35_w26_out ∧
    inp35_B_w26.JH_in = J35_w26_in ∧ inp35_B_w26.JV_out = J35_w26_out ∧
    inp35_B_w26.JV_in = J35_w26_in := by
  unfold inp35_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb40_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 40) :=
  R35_p.hetGao baseR5 inp35_B_w26

open Classical in
theorem sb40_B_w26_def : sb40_B_w26 = R35_p.hetGao baseR5 inp35_B_w26 := by unfold sb40_B_w26; rfl

open Classical in
theorem sb40_B_w26_OHV_eq :
    sb40_B_w26.P .O = R40_p.P .O ∧ sb40_B_w26.P .H = R40_p.P .H ∧ sb40_B_w26.P .V = R40_p.P .V := by
  rw [sb40_B_w26_def, R40_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb40_B_w26_w :
    sb40_B_w26.w .B = 305564702669106036481 ∧ sb40_B_w26.w .N = 173261404402179746567 ∧
    sb40_B_w26.w .A = 90485703077848268788 ∧ sb40_B_w26.w .D = 66021828307888843974 ∧
    sb40_B_w26.w .O = 26172418934562312832 ∧ sb40_B_w26.w .H = 26172418934562312832 ∧
    sb40_B_w26.w .V = 26172418934562312832 := by
  have hw := w_hetGao R35_p baseR5 inp35_B_w26
  have hL := R35_p_w; have hR := baseR5_w; have hs := sb35_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp35_B_w26_fields
  have cN : inp35_B_w26.J0_N.card = 493384193322569606 := by rw [fN]; exact hs.2.1
  have cA : inp35_B_w26.J0_A.card = 233946074712922962 := by rw [fA]; exact hs.2.2.1
  have cD : inp35_B_w26.J0_D.card = 170642769065892919 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp35_B_w26.JH_out.card = 319815425606940743 := by rw [fHo]; exact J35_w26_out_card
  have cHi : inp35_B_w26.JH_in.card = 582887193087964424 := by rw [fHi]; exact J35_w26_in_card
  have cVo : inp35_B_w26.JV_out.card = 319815425606940743 := by rw [fVo]; exact J35_w26_out_card
  have cVi : inp35_B_w26.JV_in.card = 582887193087964424 := by rw [fVi]; exact J35_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb40_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp40_B_w26 : HetLeftInput R40_p :=
  HetLeftInput.ofSiblingAndParts R40_p sb40_B_w26
    sb40_B_w26_OHV_eq.1 sb40_B_w26_OHV_eq.2.1 sb40_B_w26_OHV_eq.2.2
    J40_w26_out J40_w26_in J40_w26_out J40_w26_in
    J40_w26_out_indep J40_w26_in_indep J40_w26_out_sep_in J40_w26_out_sep_R40pN
    J40_w26_out_indep J40_w26_in_indep J40_w26_out_sep_in J40_w26_out_sep_R40pN

open Classical in
theorem inp40_B_w26_fields :
    inp40_B_w26.J0_N = sb40_B_w26.P .N ∧ inp40_B_w26.J0_A = sb40_B_w26.P .A ∧
    inp40_B_w26.J0_D = sb40_B_w26.P .D ∧ inp40_B_w26.JH_out = J40_w26_out ∧
    inp40_B_w26.JH_in = J40_w26_in ∧ inp40_B_w26.JV_out = J40_w26_out ∧
    inp40_B_w26.JV_in = J40_w26_in := by
  unfold inp40_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb45_B_w26 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R40_p.hetGao baseR5 inp40_B_w26

open Classical in
theorem sb45_B_w26_def : sb45_B_w26 = R40_p.hetGao baseR5 inp40_B_w26 := by unfold sb45_B_w26; rfl

open Classical in
theorem sb45_B_w26_OHV_eq :
    sb45_B_w26.P .O = R45_p.P .O ∧ sb45_B_w26.P .H = R45_p.P .H ∧ sb45_B_w26.P .V = R45_p.P .V := by
  rw [sb45_B_w26_def, R45_p_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb45_B_w26_w :
    sb45_B_w26.w .B = 112053245962319675251559 ∧ sb45_B_w26.w .N = 61183997533303694147294 ∧
    sb45_B_w26.w .A = 34647231436448273120738 ∧ sb45_B_w26.w .D = 25286177402149495484591 ∧
    sb45_B_w26.w .O = 9882563874532802349192 ∧ sb45_B_w26.w .H = 9882563874532802349192 ∧
    sb45_B_w26.w .V = 9882563874532802349192 := by
  have hw := w_hetGao R40_p baseR5 inp40_B_w26
  have hL := R40_p_w; have hR := baseR5_w; have hs := sb40_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp40_B_w26_fields
  have cN : inp40_B_w26.J0_N.card = 173261404402179746567 := by rw [fN]; exact hs.2.1
  have cA : inp40_B_w26.J0_A.card = 90485703077848268788 := by rw [fA]; exact hs.2.2.1
  have cD : inp40_B_w26.J0_D.card = 66021828307888843974 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp40_B_w26.JH_out.card = 119862784795595905616 := by rw [fHo]; exact J40_w26_out_card
  have cHi : inp40_B_w26.JH_in.card = 211955194053120406577 := by rw [fHi]; exact J40_w26_in_card
  have cVo : inp40_B_w26.JV_out.card = 119862784795595905616 := by rw [fVo]; exact J40_w26_out_card
  have cVi : inp40_B_w26.JV_in.card = 211955194053120406577 := by rw [fVi]; exact J40_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb45_B_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp45_B_w26 : HetLeftInput R45_p :=
  HetLeftInput.ofSiblingAndParts R45_p sb45_B_w26
    sb45_B_w26_OHV_eq.1 sb45_B_w26_OHV_eq.2.1 sb45_B_w26_OHV_eq.2.2
    J45_p_w26_out J45_p_w26_in J45_p_w26_out J45_p_w26_in
    J45_p_w26_out_indep J45_p_w26_in_indep J45_p_w26_out_sep_in J45_p_w26_out_sep_R45pN
    J45_p_w26_out_indep J45_p_w26_in_indep J45_p_w26_out_sep_in J45_p_w26_out_sep_R45pN

open Classical in
theorem inp45_B_w26_fields :
    inp45_B_w26.J0_N = sb45_B_w26.P .N ∧ inp45_B_w26.J0_A = sb45_B_w26.P .A ∧
    inp45_B_w26.J0_D = sb45_B_w26.P .D ∧ inp45_B_w26.JH_out = J45_p_w26_out ∧
    inp45_B_w26.JH_in = J45_p_w26_in ∧ inp45_B_w26.JV_out = J45_p_w26_out ∧
    inp45_B_w26.JV_in = J45_p_w26_in := by
  unfold inp45_B_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def R55_w26 : Realisation Letter Letter.sep (strongPowPi C7 55) :=
  (R45_p.hetGao R10A.sigma inp45_B_w26).sigma

open Classical in
theorem R55_w26_def : R55_w26 = (R45_p.hetGao R10A.sigma inp45_B_w26).sigma := by unfold R55_w26; rfl

open Classical in
theorem R55_w26_w :
    R55_w26.w .B = 15095006132130513456436466279 ∧
    R55_w26.w .N = 7756416602590035449322890546 ∧
    R55_w26.w .A = 3621363284625776170915774755 ∧
    R55_w26.w .D = 4960316593082396501799764986 ∧
    R55_w26.w .O = 1380537163061282577916726312 ∧
    R55_w26.w .H = 1380537163061282577916726312 ∧
    R55_w26.w .V = 1380537163061282577916726312 := by
  have hw := w_hetGao R45_p R10A.sigma inp45_B_w26
  have hL := R45_p_w; have hR := R10A_sigma_w; have hs := sb45_B_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_B_w26_fields
  have cN : inp45_B_w26.J0_N.card = 61183997533303694147294 := by rw [fN]; exact hs.2.1
  have cA : inp45_B_w26.J0_A.card = 34647231436448273120738 := by rw [fA]; exact hs.2.2.1
  have cD : inp45_B_w26.J0_D.card = 25286177402149495484591 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp45_B_w26.JH_out.card = 44469199701243452198295 := by rw [fHo]; exact J45_p_w26_out_card
  have cHi : inp45_B_w26.JH_in.card = 77507907618662565604376 := by rw [fHi]; exact J45_p_w26_in_card
  have cVo : inp45_B_w26.JV_out.card = 44469199701243452198295 := by rw [fVo]; exact J45_p_w26_out_card
  have cVi : inp45_B_w26.JV_in.card = 77507907618662565604376 := by rw [fVi]; exact J45_p_w26_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R55_w26_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

/-! ### Section 4: Slot 1 (`R75_w26`, `d = 75`) via Asymmetric `inp20_s1_w26` and `G30_w26` -/

@[irreducible] private def R20L_AD_w26 : Finset (Fin 20 → ZMod 7) :=
  R20L_w24.P .A ∪ R20L_w24.P .D

private theorem R20L_AD_w26_def : R20L_AD_w26 = R20L_w24.P .A ∪ R20L_w24.P .D := by
  unfold R20L_AD_w26; rfl

private theorem R20L_AD_w26_sep_AD :
    Sep (strongPowPi C7 20) (R20L_w24.P .A) (R20L_w24.P .D) :=
  R20L_w24.hsep .A .D rfl

private theorem R20L_AD_w26_disj :
    Disjoint (R20L_w24.P .A) (R20L_w24.P .D) :=
  R20L_AD_w26_sep_AD.disjoint

private theorem R20L_AD_indep_w26 :
    (strongPowPi C7 20).IsIndepSet (R20L_AD_w26 : Set _) := by
  rw [R20L_AD_w26_def]
  exact isIndepSet_union_of_sep (R20L_w24.hindep .A) (R20L_w24.hindep .D) R20L_AD_w26_sep_AD

private theorem R20L_AD_sep_N_w26 :
    Sep (strongPowPi C7 20) R20L_AD_w26 (R20L_w24.P .N) := by
  rw [R20L_AD_w26_def]
  exact Sep.union_left (R20L_w24.hsep .A .N rfl) (R20L_w24.hsep .D .N rfl)

private theorem R20L_AD_w26_card : R20L_AD_w26.card = 6126893640 := by
  rw [R20L_AD_w26_def, Finset.card_union_of_disjoint R20L_AD_w26_disj]
  have hA : (R20L_w24.P .A).card = 3539982992 := R20L_w24_w.2.2.1
  have hD : (R20L_w24.P .D).card = 2586910648 := R20L_w24_w.2.2.2.1
  rw [hA, hD]

open Classical in
@[irreducible] noncomputable def inp20_s1_w26 : HetLeftInput R20L_w24 :=
  HetLeftInput.ofSiblingAndParts R20L_w24 sb20_w24
    sb20_w24_OHV_eq.1 sb20_w24_OHV_eq.2.1 sb20_w24_OHV_eq.2.2
    J20_w26_out J20_w26_in R20L_AD_w26 (R20L_w24.P .N)
    J20_w26_out_indep J20_w26_in_indep J20_w26_out_sep_in J20_w26_out_sep_R20LN
    R20L_AD_indep_w26 (R20L_w24.hindep .N) R20L_AD_sep_N_w26 R20L_AD_sep_N_w26

open Classical in
theorem inp20_s1_w26_fields :
    inp20_s1_w26.J0_N = sb20_w24.P .N ∧ inp20_s1_w26.J0_A = sb20_w24.P .A ∧
    inp20_s1_w26.J0_D = sb20_w24.P .D ∧ inp20_s1_w26.JH_out = J20_w26_out ∧
    inp20_s1_w26.JH_in = J20_w26_in ∧ inp20_s1_w26.JV_out = R20L_AD_w26 ∧
    inp20_s1_w26.JV_in = R20L_w24.P .N := by
  unfold inp20_s1_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb30_s1_w26 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R20L_w24.hetGao R10A.sigma inp20_s1_w26

open Classical in
theorem sb30_s1_w26_def : sb30_s1_w26 = R20L_w24.hetGao R10A.sigma inp20_s1_w26 := by unfold sb30_s1_w26; rfl

open Classical in
theorem sb30_s1_w26_OHV_eq :
    sb30_s1_w26.P .O = R30L_w24.P .O ∧ sb30_s1_w26.P .H = R30L_w24.P .H ∧ sb30_s1_w26.P .V = R30L_w24.P .V := by
  rw [sb30_s1_w26_def, R30L_w24_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb30_s1_w26_w :
    sb30_s1_w26.w .B = 2278664381177281 ∧ sb30_s1_w26.w .N = 1433050330538373 ∧
    sb30_s1_w26.w .A = 590739372362776 ∧ sb30_s1_w26.w .D = 420465893668548 ∧
    sb30_s1_w26.w .O = 177038271018336 ∧ sb30_s1_w26.w .H = 177038271018336 ∧
    sb30_s1_w26.w .V = 177038271018336 := by
  have hw := w_hetGao R20L_w24 R10A.sigma inp20_s1_w26
  have hL := R20L_w24_w; have hR := R10A_sigma_w; have hs := sb20_w24_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp20_s1_w26_fields
  have cN : inp20_s1_w26.J0_N.card = 11989251033 := by rw [fN]; exact hs.2.1
  have cA : inp20_s1_w26.J0_A.card = 3566036656 := by rw [fA]; exact hs.2.2.1
  have cD : inp20_s1_w26.J0_D.card = 2586910648 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp20_s1_w26.JH_out.card = 5417458344 := by rw [fHo]; exact J20_w26_out_card
  have cHi : inp20_s1_w26.JH_in.card = 12767391513 := by rw [fHi]; exact J20_w26_in_card
  have cVo : inp20_s1_w26.JV_out.card = 6126893640 := by rw [fVo]; exact R20L_AD_w26_card
  have cVi : inp20_s1_w26.JV_in.card = 12014233081 := by rw [fVi]; exact hL.2.1
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb30_s1_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_s1_w26 : HetLeftInput R30L_w24 :=
  HetLeftInput.ofSiblingAndParts R30L_w24 sb30_s1_w26
    sb30_s1_w26_OHV_eq.1 sb30_s1_w26_OHV_eq.2.1 sb30_s1_w26_OHV_eq.2.2
    J30_w24_out J30_w24_in J30_w24_out J30_w24_in
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30LN
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30LN

open Classical in
theorem inp30_s1_w26_fields :
    inp30_s1_w26.J0_N = sb30_s1_w26.P .N ∧ inp30_s1_w26.J0_A = sb30_s1_w26.P .A ∧
    inp30_s1_w26.J0_D = sb30_s1_w26.P .D ∧ inp30_s1_w26.JH_out = J30_w24_out ∧
    inp30_s1_w26.JH_in = J30_w24_in ∧ inp30_s1_w26.JV_out = J30_w24_out ∧
    inp30_s1_w26.JV_in = J30_w24_in := by
  unfold inp30_s1_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def sb45_s1_w26 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w24.hetGao R15_Ahet_w2b.sigma inp30_s1_w26

open Classical in
theorem sb45_s1_w26_def : sb45_s1_w26 = R30L_w24.hetGao R15_Ahet_w2b.sigma inp30_s1_w26 := by
  unfold sb45_s1_w26; rfl

open Classical in
theorem sb45_s1_w26_OHV_eq :
    sb45_s1_w26.P .O = R45L_w24.P .O ∧ sb45_s1_w26.P .H = R45L_w24.P .H ∧ sb45_s1_w26.P .V = R45L_w24.P .V := by
  rw [sb45_s1_w26_def, R45L_w24_def]; exact hetGao_OHV_eq_s2aProd _ _ _

open Classical in
theorem sb45_s1_w26_w :
    sb45_s1_w26.w .B = 112070996835280771006055 ∧ sb45_s1_w26.w .N = 62479816721204525063454 ∧
    sb45_s1_w26.w .A = 34063109315570550440602 ∧ sb45_s1_w26.w .D = 24448141024307789632119 ∧
    sb45_s1_w26.w .O = 9875696205923459059080 ∧ sb45_s1_w26.w .H = 9875696205923459059080 ∧
    sb45_s1_w26.w .V = 9875696205923459059080 := by
  have hw := w_hetGao R30L_w24 R15_Ahet_w2b.sigma inp30_s1_w26
  have hL := R30L_w24_w; have hR := R15_Ahet_w2b_sigma_w; have hs := sb30_s1_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_s1_w26_fields
  have cN : inp30_s1_w26.J0_N.card = 1433050330538373 := by rw [fN]; exact hs.2.1
  have cA : inp30_s1_w26.J0_A.card = 590739372362776 := by rw [fA]; exact hs.2.2.1
  have cD : inp30_s1_w26.J0_D.card = 420465893668548 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp30_s1_w26.JH_out.card = 841392805134096 := by rw [fHo]; exact J30_w24_out_card
  have cHi : inp30_s1_w26.JH_in.card = 1614564767032337 := by rw [fHi]; exact J30_w24_in_card
  have cVo : inp30_s1_w26.JV_out.card = 841392805134096 := by rw [fVo]; exact J30_w24_out_card
  have cVi : inp30_s1_w26.JV_in.card = 1614564767032337 := by rw [fVi]; exact J30_w24_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb45_s1_w26_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp45_s1_w26 : HetLeftInput R45L_w24 :=
  HetLeftInput.ofSiblingAndParts R45L_w24 sb45_s1_w26
    sb45_s1_w26_OHV_eq.1 sb45_s1_w26_OHV_eq.2.1 sb45_s1_w26_OHV_eq.2.2
    J45_w25_out J45_w25_in J45_w25_out J45_w25_in
    J45_w25_out_indep J45_w25_in_indep J45_w25_out_sep_in J45_w25_out_sep_R45LN
    J45_w25_out_indep J45_w25_in_indep J45_w25_out_sep_in J45_w25_out_sep_R45LN

open Classical in
theorem inp45_s1_w26_fields :
    inp45_s1_w26.J0_N = sb45_s1_w26.P .N ∧ inp45_s1_w26.J0_A = sb45_s1_w26.P .A ∧
    inp45_s1_w26.J0_D = sb45_s1_w26.P .D ∧ inp45_s1_w26.JH_out = J45_w25_out ∧
    inp45_s1_w26.JH_in = J45_w25_in ∧ inp45_s1_w26.JV_out = J45_w25_out ∧
    inp45_s1_w26.JV_in = J45_w25_in := by
  unfold inp45_s1_w26; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def R75_w26 : Realisation Letter Letter.sep (strongPowPi C7 75) :=
  (R45L_w24.hetGao G30_w26 inp45_s1_w26).sigma

open Classical in
theorem R75_w26_def : R75_w26 = (R45L_w24.hetGao G30_w26 inp45_s1_w26).sigma := by unfold R75_w26; rfl

open Classical in
theorem R75_w26_w :
    R75_w26.w .B = 275393380062379167515397396275745368759 ∧
    R75_w26.w .N = 134268205017348437979723829051990313366 ∧
    R75_w26.w .A = 68260236504875820949185434962533571071 ∧
    R75_w26.w .D = 94373154584569393168771671947248531226 ∧
    R75_w26.w .O = 25509179255762471292038591454462328344 ∧
    R75_w26.w .H = 25509179255762471292038591454462328344 ∧
    R75_w26.w .V = 25509179255762471292038591454462328344 := by
  have hw := w_hetGao R45L_w24 G30_w26 inp45_s1_w26
  have hL := R45L_w24_w; have hR := G30_w26_w; have hs := sb45_s1_w26_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_s1_w26_fields
  have cN : inp45_s1_w26.J0_N.card = 62479816721204525063454 := by rw [fN]; exact hs.2.1
  have cA : inp45_s1_w26.J0_A.card = 34063109315570550440602 := by rw [fA]; exact hs.2.2.1
  have cD : inp45_s1_w26.J0_D.card = 24448141024307789632119 := by rw [fD]; exact hs.2.2.2.1
  have cHo : inp45_s1_w26.JH_out.card = 44507301201847525884338 := by rw [fHo]; exact J45_w25_out_card
  have cHi : inp45_s1_w26.JH_in.card = 77469806118058491918333 := by rw [fHi]; exact J45_w25_in_card
  have cVo : inp45_s1_w26.JV_out.card = 44507301201847525884338 := by rw [fVo]; exact J45_w25_out_card
  have cVi : inp45_s1_w26.JV_in.card = 77469806118058491918333 := by rw [fVi]; exact J45_w25_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R75_w26_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

/-! ### Section 5: `R170_w26` (`S₃b`), `m340Card_w26`, and Certified Main Bounds (`3.258840066218353`) -/

private def e170_w26 : Fin 3 → ℕ := ![40, 75, 55]

private theorem sum_e170_w26 : (∑ i : Fin 3, e170_w26 i) = 170 := by decide

open Classical in
private noncomputable def R3_170_w26 :
    ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e170_w26 i))
  | ⟨0, _⟩ => R40_w26
  | ⟨1, _⟩ => R75_w26
  | ⟨2, _⟩ => R55_w26

open Classical in
@[irreducible] noncomputable def R170_w26 : Realisation Letter Letter.sep (strongPowPi C7 170) :=
  (Realisation.multiSubst e170_w26 R3_170_w26 BPZTables.S3b).mapIso (strongPowPiCast_w26 sum_e170_w26)

open Classical in
theorem R170_w26_def :
    R170_w26 = (Realisation.multiSubst e170_w26 R3_170_w26 BPZTables.S3b).mapIso (strongPowPiCast_w26 sum_e170_w26) := by
  unfold R170_w26; rfl

open Classical in
theorem R170_w26_w :
    R170_w26.w .B = 1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473 ∧
    R170_w26.w .N = 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308 ∧
    R170_w26.w .A = 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545 ∧
    R170_w26.w .D = 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996 ∧
    R170_w26.w .O = 0 ∧
    R170_w26.w .H = 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544 ∧
    R170_w26.w .V = 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544 := by
  have hw40 := R40_w26_w
  have hw75 := R75_w26_w
  have hw55 := R55_w26_w
  have h40_fn : ∀ l, (R3_170_w26 0).w l = match l with
      | .B => 305564702669106036481 | .N => 173163274405857354631
      | .A => 90485703077848268788 | .D => 66124167633812196422
      | .O => 26172418934562312832 | .H => 26172418934562312832 | .V => 26172418934562312832 := by
    intro l; change R40_w26.w l = _; cases l <;>
      simp [hw40.1, hw40.2.1, hw40.2.2.1, hw40.2.2.2.1, hw40.2.2.2.2.1, hw40.2.2.2.2.2.1, hw40.2.2.2.2.2.2]
  have h75_fn : ∀ l, (R3_170_w26 1).w l = match l with
      | .B => 275393380062379167515397396275745368759
      | .N => 134268205017348437979723829051990313366
      | .A => 68260236504875820949185434962533571071
      | .D => 94373154584569393168771671947248531226
      | .O => 25509179255762471292038591454462328344
      | .H => 25509179255762471292038591454462328344
      | .V => 25509179255762471292038591454462328344 := by
    intro l; change R75_w26.w l = _; cases l <;>
      simp [hw75.1, hw75.2.1, hw75.2.2.1, hw75.2.2.2.1, hw75.2.2.2.2.1, hw75.2.2.2.2.2.1, hw75.2.2.2.2.2.2]
  have h55_fn : ∀ l, (R3_170_w26 2).w l = match l with
      | .B => 15095006132130513456436466279 | .N => 7756416602590035449322890546
      | .A => 3621363284625776170915774755 | .D => 4960316593082396501799764986
      | .O => 1380537163061282577916726312 | .H => 1380537163061282577916726312
      | .V => 1380537163061282577916726312 := by
    intro l; change R55_w26.w l = _; cases l <;>
      simp [hw55.1, hw55.2.1, hw55.2.2.1, hw55.2.2.2.1, hw55.2.2.2.2.1, hw55.2.2.2.2.2.1, hw55.2.2.2.2.2.2]
  have hprod : ∀ a : Letter, R170_w26.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_170_w26 0).w (x 0) * (R3_170_w26 1).w (x 1) * (R3_170_w26 2).w (x 2)).sum := by
    intro a
    rw [R170_w26_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e170_w26 R3_170_w26 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h40_fn, h75_fn, h55_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e340_w26 : Fin 2 → ℕ := fun _ => 170

private theorem sum_e340_w26 : (∑ i : Fin 2, e340_w26 i) = 340 := by decide

def m340Card_w26 : ℕ :=
  2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441

open Classical in
theorem m340Card_w26_le_pi : m340Card_w26 ≤ (strongPowPi C7 340).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e340_w26 (fun _ => R170_w26) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R170_w26.w (x i)).sum = m340Card_w26 := by
    have hr := R170_w26_w
    have hr_fn : ∀ l, R170_w26.w l = match l with
        | .B => 1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473
        | .N => 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308
        | .A => 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545
        | .D => 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996
        | .O => 0
        | .H => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544
        | .V => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R170_w26.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473
          | .N => 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308
          | .A => 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545
          | .D => 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996
          | .O => 0
          | .H => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544
          | .V => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544
          ) * (match x 1 with
          | .B => 1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473
          | .N => 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308
          | .A => 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545
          | .D => 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996
          | .O => 0
          | .H => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544
          | .V => 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m340Card_w26]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w26 sum_e340_w26)))

theorem c7_lower_w26_card :
    m340Card_w26 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 340).indepNum :=
  m340Card_w26_le_pi

def c7_lower_num_w26 : ℕ := 3258840066218353
def c7_lower_den_w26 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w26_pow_le :
    c7_lower_num_w26 ^ 340 ≤ c7_lower_den_w26 ^ 340 * m340Card_w26 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w26 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m340Card_w26 ≤ (strongPow (SimpleGraph.cycleGraph 7) 340).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 340]; exact m340Card_w26_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w26_pow_le

set_option exponentiation.threshold 4096 in
theorem c7_lower_w26_sharp :
    c7_lower_den_w26 ^ 340 * m340Card_w26 < (c7_lower_num_w26 + 1) ^ 340 :=
  Nat.le_of_ble_eq_true rfl

theorem c7_lower_w26_gt_w25 :
    (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) <
      (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) := by
  norm_num [c7_lower_num_w25, c7_lower_den_w25, c7_lower_num_w26, c7_lower_den_w26]

theorem c7_lower_w26_tight :
    (3258840066218353 : ℝ) / (1000000000000000 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) < (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ∧
    c7_lower_den_w26 ^ 340 * m340Card_w26 < (c7_lower_num_w26 + 1) ^ 340 :=
  ⟨shannon_capacity_c7_lower_w26, c7_lower_w26_gt_w25, c7_lower_w26_sharp⟩

end ShannonC7

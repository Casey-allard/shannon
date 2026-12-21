import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.Haemers
import ShannonC7.CubicBounds
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.Free
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-!
# Universal Haemers Minrank Lower Bounds via Pure-Kernel SAC Certificates

This module certifies universal (arbitrary-field `[Field F]`) Haemers minrank lower bounds
for the 2nd and 3rd strong powers of `C₇`:
- `minrk_F(C₇^⊠2) ≥ 12` (exceeding `ϑ(C₇)² ≈ 11.0069`) via backward-cone-pruned
  Singleton Arc Consistency (SAC) refutation of `r = 11` (`18` shaves, `343` rules),
- `minrk_F(C₇^⊠3) ≥ 35` via backward-cone-pruned SAC refutation of `r = 34`
  (`28` shaves, `1,025` rules, fixing the `verify_bundle.py:636` `v[wj, c] = 1` typo to
  the sound `neForceU0` rule `u[wi, c] = 1`).

All algebraic normalization holds over every field `F`, and all finite SAC traces are
verified purely in the Lean 4 kernel (`decide`), independent of `AlphaC7Quad.lean`,
`AlphaC7Cube.lean`, and `FinitePowerUpper.lean`.
-/

namespace ShannonC7

/-! ## 1. Graph Isomorphism Invariance and Computable `C₇` Non-Adjacency -/

theorem IsFittingMatrix.comap_iso {V W F : Type*} [Zero F]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H)
    {M : Matrix W W F} (hM : IsFittingMatrix H M) :
    IsFittingMatrix G (M.submatrix e.toEquiv e.toEquiv) where
  diag_ne_zero := fun i => hM.diag_ne_zero (e.toEquiv i)
  nonadj_zero := fun i j hij hnadj =>
    hM.nonadj_zero (e.toEquiv i) (e.toEquiv j)
      (e.toEquiv.injective.ne hij) (mt e.map_adj_iff.mp hnadj)

theorem rank_ge_of_iso {V W F : Type*} [Fintype V] [Fintype W] [Field F]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H)
    {M : Matrix W W F} (hM : IsFittingMatrix H M) {k : ℕ}
    (hbound : ∀ N : Matrix V V F, IsFittingMatrix G N → k ≤ N.rank) :
    k ≤ M.rank := by
  have hN := hbound (M.submatrix e.toEquiv e.toEquiv) (hM.comap_iso e)
  rwa [Matrix.rank_submatrix] at hN

def pullGraph {V W : Type*} (e : V ≃ W) (H : SimpleGraph W) : SimpleGraph V where
  Adj x y := H.Adj (e x) (e y)
  symm := ⟨fun _ _ h => (H.adj_comm _ _).mp h⟩
  loopless := ⟨fun _ h => H.ne_of_adj h rfl⟩

def pullGraphIso {V W : Type*} (e : V ≃ W) (H : SimpleGraph W) :
    pullGraph e H ≃g H where
  toEquiv := e
  map_rel_iff' := Iff.rfl

def strongPowPi2IsoProd {V : Type*} (G : SimpleGraph V) :
    strongPowPi G 2 ≃g (G ⊠ G) where
  toEquiv :=
    { toFun := fun f => (f 0, f 1)
      invFun := fun p i => if i = 0 then p.1 else p.2
      left_inv := fun f => by
        ext i
        fin_cases i <;> rfl
      right_inv := fun _ => rfl }
  map_rel_iff' := by
    intro f g
    simp only [Equiv.coe_fn_mk, strongProd_adj, strongPowPi_adj, Fin.forall_fin_two]
    constructor
    · rintro ⟨hne, h0, h1⟩
      exact ⟨fun h => hne (Prod.ext (congrFun h 0) (congrFun h 1)), h0, h1⟩
    · rintro ⟨hne, h0, h1⟩
      refine ⟨fun h => hne (funext fun i => ?_), h0, h1⟩
      fin_cases i
      · exact congrArg Prod.fst h
      · exact congrArg Prod.snd h

def fin49EquivProd7 : Fin 49 ≃ Fin 7 × Fin 7 where
  toFun i :=
    (⟨i.val / 7, Nat.div_lt_of_lt_mul i.isLt⟩, ⟨i.val % 7, Nat.mod_lt _ (by decide)⟩)
  invFun p := ⟨p.1.val * 7 + p.2.val, by
    have h1 := p.1.isLt
    have h2 := p.2.isLt
    omega⟩
  left_inv i := Fin.ext (by
    have hi := i.isLt
    simp only
    omega)
  right_inv p := by
    rcases p with ⟨⟨a, ha⟩, ⟨b, hb⟩⟩
    ext <;> simp only <;> omega

def fin343EquivPi3 : Fin 343 ≃ (Fin 3 → Fin 7) where
  toFun i k :=
    if k.val = 0 then ⟨i.val / 49, by have hi := i.isLt; omega⟩
    else if k.val = 1 then ⟨(i.val / 7) % 7, Nat.mod_lt _ (by decide)⟩
    else ⟨i.val % 7, Nat.mod_lt _ (by decide)⟩
  invFun f := ⟨(f 0).val * 49 + (f 1).val * 7 + (f 2).val, by
    have h0 := (f 0).isLt
    have h1 := (f 1).isLt
    have h2 := (f 2).isLt
    omega⟩
  left_inv i := Fin.ext (by
    have hi := i.isLt
    simp
    omega)
  right_inv f := by
    ext k
    have h0 := (f 0).isLt
    have h1 := (f 1).isLt
    have h2 := (f 2).isLt
    fin_cases k <;> simp <;> omega

def c7NonAdjCoord (a b : ℕ) : Bool :=
  let d := (a % 7 + 7 - b % 7) % 7
  decide (2 ≤ d ∧ d ≤ 5)

private theorem c7NonAdjCoord_sound_aux :
    ∀ a b : Fin 7, c7NonAdjCoord a.val b.val = true →
      a ≠ b ∧ ¬ (SimpleGraph.cycleGraph 7).Adj a b := by
  decide

theorem c7NonAdjCoord_sound {a b : Fin 7}
    (h : c7NonAdjCoord a.val b.val = true) :
    a ≠ b ∧ ¬ (SimpleGraph.cycleGraph 7).Adj a b :=
  c7NonAdjCoord_sound_aux a b h

def c7Pow2NonAdjNat (x y : ℕ) : Bool :=
  c7NonAdjCoord (x / 7) (y / 7) || c7NonAdjCoord (x % 7) (y % 7)

theorem c7Pow2NonAdjNat_sound {x y : Fin 49}
    (h : c7Pow2NonAdjNat x.val y.val = true) :
    x ≠ y ∧
      ¬ (pullGraph fin49EquivProd7 (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7)).Adj x y := by
  simp only [c7Pow2NonAdjNat, Bool.or_eq_true] at h
  rcases h with h1 | h2
  · have h1' :
        c7NonAdjCoord (fin49EquivProd7 x).1.val (fin49EquivProd7 y).1.val = true := h1
    obtain ⟨hne1, hn1⟩ := c7NonAdjCoord_sound h1'
    refine ⟨fun hxy => hne1 (by subst hxy; rfl), ?_⟩
    rintro ⟨_, hG1, _⟩
    exact hG1.elim hne1 hn1
  · have h2' :
        c7NonAdjCoord (fin49EquivProd7 x).2.val (fin49EquivProd7 y).2.val = true := h2
    obtain ⟨hne2, hn2⟩ := c7NonAdjCoord_sound h2'
    refine ⟨fun hxy => hne2 (by subst hxy; rfl), ?_⟩
    rintro ⟨_, _, hG2⟩
    exact hG2.elim hne2 hn2

def c7Pow3NonAdjNat (x y : ℕ) : Bool :=
  c7NonAdjCoord (x / 49) (y / 49) ||
    c7NonAdjCoord ((x / 7) % 7) ((y / 7) % 7) ||
    c7NonAdjCoord (x % 7) (y % 7)

theorem c7Pow3NonAdjNat_sound {x y : Fin 343}
    (h : c7Pow3NonAdjNat x.val y.val = true) :
    x ≠ y ∧
      ¬ (pullGraph fin343EquivPi3 (strongPowPi (SimpleGraph.cycleGraph 7) 3)).Adj x y := by
  simp only [c7Pow3NonAdjNat, Bool.or_eq_true] at h
  rcases h with (h0 | h1) | h2
  · have h0' :
        c7NonAdjCoord (fin343EquivPi3 x 0).val (fin343EquivPi3 y 0).val = true := h0
    obtain ⟨hne0, hn0⟩ := c7NonAdjCoord_sound h0'
    refine ⟨fun hxy => hne0 (by subst hxy; rfl), ?_⟩
    rintro ⟨_, hG⟩
    exact (hG 0).elim hne0 hn0
  · have h1' :
        c7NonAdjCoord (fin343EquivPi3 x 1).val (fin343EquivPi3 y 1).val = true := h1
    obtain ⟨hne1, hn1⟩ := c7NonAdjCoord_sound h1'
    refine ⟨fun hxy => hne1 (by subst hxy; rfl), ?_⟩
    rintro ⟨_, hG⟩
    exact (hG 1).elim hne1 hn1
  · have h2' :
        c7NonAdjCoord (fin343EquivPi3 x 2).val (fin343EquivPi3 y 2).val = true := h2
    obtain ⟨hne2, hn2⟩ := c7NonAdjCoord_sound h2'
    refine ⟨fun hxy => hne2 (by subst hxy; rfl), ?_⟩
    rintro ⟨_, hG⟩
    exact (hG 2).elim hne2 hn2

/-! ## 2. Universal Algebraic Normalization over Any `[Field F]` -/

section AlgebraicNormalization

noncomputable section

theorem exists_normalized_factorization_of_fitting
    {N m r : ℕ} (hmr : m ≤ r) {F : Type*} [Field F]
    {G : SimpleGraph (Fin N)} {M : Matrix (Fin N) (Fin N) F}
    (hM : IsFittingMatrix G M) (hr : M.rank ≤ r)
    (I : Fin m → Fin N) (hI_inj : Function.Injective I)
    (hI_indep : ∀ a b : Fin m, a ≠ b → ¬ G.Adj (I a) (I b)) :
    ∃ U V : Fin N → Fin r → F,
      (∀ x : Fin N, (∑ c : Fin r, U x c * V x c) ≠ 0) ∧
      (∀ x y : Fin N, x ≠ y → ¬ G.Adj x y → (∑ c : Fin r, U x c * V y c) = 0) ∧
      (∀ (w : Fin N) (a : Fin m), w ≠ I a → ¬ G.Adj w (I a) →
        U w ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ = 0 ∧
        V w ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ = 0) := by
  classical
  obtain ⟨L, R, hLR⟩ := exists_mul_eq_of_rank M
  let u₀ : Fin N → Fin r → F := fun x c =>
    if hc : c.val < M.rank then L x ⟨c.val, hc⟩ else 0
  let v₀ : Fin N → Fin r → F := fun y c =>
    if hc : c.val < M.rank then R ⟨c.val, hc⟩ y else 0
  have huv₀ : ∀ x y : Fin N, u₀ x ⬝ᵥ v₀ y = M x y := by
    intro x y
    have hsplit : r = M.rank + (r - M.rank) := (Nat.add_sub_of_le hr).symm
    change (∑ c : Fin r, u₀ x c * v₀ y c) = M x y
    rw [← Fin.sum_congr' (fun c : Fin r => u₀ x c * v₀ y c) hsplit.symm]
    rw [Fin.sum_univ_add]
    have hleft :
        (∑ i : Fin M.rank, u₀ x ((Fin.castAdd (r - M.rank) i).cast hsplit.symm) *
          v₀ y ((Fin.castAdd (r - M.rank) i).cast hsplit.symm)) = M x y := by
      have hentry : M x y = (L * R) x y := by rw [hLR]
      rw [hentry, Matrix.mul_apply]
      refine Finset.sum_congr rfl fun i _ => ?_
      simp [u₀, v₀, i.isLt]
    have hright :
        (∑ j : Fin (r - M.rank), u₀ x ((Fin.natAdd M.rank j).cast hsplit.symm) *
          v₀ y ((Fin.natAdd M.rank j).cast hsplit.symm)) = 0 := by
      refine Finset.sum_eq_zero fun j _ => ?_
      have hnot : ¬ (M.rank + j.val < M.rank) := by omega
      simp [u₀, v₀, hnot]
    rw [hleft, hright, add_zero]
  let T : (Fin r → F) →ₗ[F] (Fin m → F) :=
    { toFun := fun w a => (M (I a) (I a))⁻¹ * (u₀ (I a) ⬝ᵥ w)
      map_add' := fun w₁ w₂ => by
        ext a
        simp [dotProduct_add, mul_add]
      map_smul' := fun c w => by
        ext a
        simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, dotProduct_smul]
        ring }
  let S : (Fin m → F) →ₗ[F] (Fin r → F) :=
    { toFun := fun z => ∑ a : Fin m, z a • v₀ (I a)
      map_add' := fun z₁ z₂ => by
        simp only [Pi.add_apply, add_smul, Finset.sum_add_distrib]
      map_smul' := fun c z => by
        simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.smul_sum, smul_smul] }
  have hT_basis : ∀ b : Fin m, T (v₀ (I b)) = Pi.single b 1 := by
    intro b
    ext a
    simp only [T, LinearMap.coe_mk, AddHom.coe_mk, huv₀]
    by_cases hab : a = b
    · subst hab
      simp [inv_mul_cancel₀ (hM.diag_ne_zero (I a))]
    · have hne : I a ≠ I b := hI_inj.ne hab
      have hnadj : ¬ G.Adj (I a) (I b) := hI_indep a b hab
      simp [hM.nonadj_zero (I a) (I b) hne hnadj, Pi.single_eq_of_ne hab]
  have hTS : ∀ z : Fin m → F, T (S z) = z := by
    intro z
    calc T (S z)
        = ∑ a : Fin m, z a • T (v₀ (I a)) := by
            simp only [S, LinearMap.coe_mk, AddHom.coe_mk, map_sum, map_smul]
      _ = ∑ a : Fin m, z a • Pi.single a (1 : F) := by
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [hT_basis a]
      _ = z := by
            ext b
            simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.single_apply,
              mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
  have hS_single : ∀ a : Fin m, S (Pi.single a 1) = v₀ (I a) := by
    intro a
    simp only [S, LinearMap.coe_mk, AddHom.coe_mk]
    rw [Finset.sum_eq_single a]
    · simp
    · intro b _ hba
      simp [Pi.single_eq_of_ne hba]
    · intro ha
      exact absurd (Finset.mem_univ a) ha
  let K := LinearMap.ker T
  let φ : (Fin r → F) ≃ₗ[F] (Fin m → F) × K :=
    { toFun := fun w =>
        (T w, ⟨w - S (T w), by rw [LinearMap.mem_ker, map_sub, hTS, sub_self]⟩)
      invFun := fun p => S p.1 + p.2.1
      left_inv := fun w => by simp
      right_inv := fun ⟨z, ⟨k, hk⟩⟩ => by
        have hk0 : T k = 0 := LinearMap.mem_ker.mp hk
        have hTzk : T (S z + k) = z := by rw [map_add, hTS, hk0, add_zero]
        refine Prod.ext hTzk (Subtype.ext ?_)
        change S z + k - S (T (S z + k)) = k
        rw [hTzk, add_sub_cancel_left]
      map_add' := fun x y => by
        refine Prod.ext (map_add T x y) (Subtype.ext ?_)
        simp only [Prod.snd_add, Submodule.coe_add, map_add, sub_eq_add_neg]
        abel
      map_smul' := fun c x => by
        refine Prod.ext (map_smul T c x) (Subtype.ext ?_)
        simp [map_smul, smul_sub] }
  have hfin_eq : Module.finrank F K = r - m := by
    have hprod := φ.finrank_eq
    rw [Module.finrank_prod, Module.finrank_fin_fun, Module.finrank_fin_fun] at hprod
    omega
  let ψ : K ≃ₗ[F] (Fin (r - m) → F) :=
    LinearEquiv.ofFinrankEq K (Fin (r - m) → F) (by rw [hfin_eq, Module.finrank_fin_fun])
  let splitEquiv : ((Fin m → F) × (Fin (r - m) → F)) ≃ₗ[F] (Fin r → F) :=
    { toFun := fun p c =>
        if hc : c.val < m then p.1 ⟨c.val, hc⟩ else p.2 ⟨c.val - m, by omega⟩
      invFun := fun f =>
        (fun a => f ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩,
         fun b => f ⟨m + b.val, by omega⟩)
      left_inv := fun ⟨x, y⟩ => by
        refine Prod.ext (funext fun a => ?_) (funext fun b => ?_)
        · simp [a.isLt]
        · have hnot : ¬ (m + b.val < m) := by omega
          simp [hnot]
      right_inv := fun f => by
        ext c
        have hc_lt : c.val < r := c.isLt
        by_cases hc : c.val < m
        · simp [hc]
        · have heq : (⟨m + (c.val - m), by omega⟩ : Fin r) = c := Fin.ext (by dsimp; omega)
          simp [hc, heq]
      map_add' := fun p₁ p₂ => by
        ext c
        by_cases hc : c.val < m <;> simp [hc]
      map_smul' := fun a p => by
        ext c
        by_cases hc : c.val < m <;> simp [hc] }
  obtain ⟨e, he_def⟩ : ∃ e : (Fin r → F) ≃ₗ[F] (Fin r → F),
      e = (φ.trans (LinearEquiv.prodCongr (LinearEquiv.refl F (Fin m → F)) ψ)).trans splitEquiv :=
    ⟨_, rfl⟩
  have he_v : ∀ a : Fin m,
      e (v₀ (I a)) = Pi.single ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ 1 := by
    intro a
    rw [he_def]
    have hφ : φ (v₀ (I a)) = (Pi.single a 1, 0) := by
      have h1 := hT_basis a
      have h2 := hS_single a
      refine Prod.ext h1 (Subtype.ext ?_)
      change v₀ (I a) - S (T (v₀ (I a))) = 0
      rw [h1, h2, sub_self]
    have hψ :
        (LinearEquiv.prodCongr (LinearEquiv.refl F (Fin m → F)) ψ) (Pi.single a 1, 0) =
          (Pi.single a 1, 0) := by
      refine Prod.ext rfl (map_zero ψ)
    change splitEquiv ((LinearEquiv.prodCongr (LinearEquiv.refl F (Fin m → F)) ψ) (φ (v₀ (I a)))) = _
    rw [hφ, hψ]
    ext c
    by_cases hc : c.val < m
    · simp only [splitEquiv, LinearEquiv.coe_mk, LinearMap.coe_mk, AddHom.coe_mk, hc, ↓reduceDIte,
        Pi.single_apply, Fin.ext_iff]
    · have hne : c ≠ ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ := by
        intro h
        have hval := congrArg Fin.val h
        dsimp at hval
        have ha := a.isLt
        omega
      simp [splitEquiv, hc, Pi.single_eq_of_ne hne]
  let U : Fin N → Fin r → F := fun x c => u₀ x ⬝ᵥ e.symm (Pi.single c 1)
  let V : Fin N → Fin r → F := fun y c => e (v₀ y) c
  have hUV : ∀ x y : Fin N, (∑ c : Fin r, U x c * V y c) = M x y := by
    intro x y
    have hsum_single : (∑ c : Fin r, (e (v₀ y) c) • Pi.single c (1 : F)) = e (v₀ y) := by
      ext j
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.single_apply,
        mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
    calc (∑ c : Fin r, U x c * V y c)
        = ∑ c : Fin r, (e (v₀ y) c) • (u₀ x ⬝ᵥ e.symm (Pi.single c 1)) := by
            refine Finset.sum_congr rfl fun c _ => ?_
            simp only [U, V, smul_eq_mul, mul_comm]
      _ = ∑ c : Fin r, u₀ x ⬝ᵥ e.symm ((e (v₀ y) c) • Pi.single c 1) := by
            refine Finset.sum_congr rfl fun c _ => ?_
            rw [e.symm.map_smul, dotProduct_smul]
      _ = u₀ x ⬝ᵥ e.symm (∑ c : Fin r, (e (v₀ y) c) • Pi.single c 1) := by
            rw [← dotProduct_sum]
            exact congrArg (u₀ x ⬝ᵥ ·) (map_sum e.symm _ _).symm
      _ = u₀ x ⬝ᵥ v₀ y := by
            rw [hsum_single, e.symm_apply_apply]
      _ = M x y := huv₀ x y
  have hU_I : ∀ (a : Fin m) (c : Fin r),
      U (I a) c = if c = ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ then M (I a) (I a) else 0 := by
    intro a c
    by_cases hc : c.val < m
    · let b : Fin m := ⟨c.val, hc⟩
      have hcb : c = ⟨b.val, lt_of_lt_of_le b.isLt hmr⟩ := Fin.ext rfl
      have he_symm : e.symm (Pi.single c 1) = v₀ (I b) := by
        rw [hcb, ← he_v b, e.symm_apply_apply]
      have hUab : U (I a) c = M (I a) (I b) := by
        simp only [U, he_symm, huv₀]
      by_cases hab : a = b
      · subst hab
        rw [← hcb, hUab, if_pos rfl]
      · have hne : c ≠ ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ := by
          intro h
          apply hab
          exact Fin.ext (congrArg Fin.val h).symm
        rw [if_neg hne, hUab]
        exact hM.nonadj_zero (I a) (I b) (hI_inj.ne hab) (hI_indep a b hab)
    · have hne : c ≠ ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩ := by
        intro h
        have ha := a.isLt
        have hval := congrArg Fin.val h
        dsimp at hval
        omega
      rw [if_neg hne]
      have hsplit_symm : (splitEquiv.symm (Pi.single c 1)).1 = 0 := by
        ext j
        have hlt : j.val < m := j.isLt
        have hne' : (⟨j.val, lt_of_lt_of_le hlt hmr⟩ : Fin r) ≠ c := by
          intro h
          have hval := congrArg Fin.val h
          dsimp at hval
          omega
        simp [splitEquiv, Pi.single_eq_of_ne hne']
      have hker : e.symm (Pi.single c 1) ∈ K := by
        have he_symm_eq : e.symm (Pi.single c 1) =
            φ.symm (0, ψ.symm (splitEquiv.symm (Pi.single c 1)).2) := by
          rw [he_def]
          change φ.symm ((LinearEquiv.prodCongr (LinearEquiv.refl F (Fin m → F)) ψ).symm
            (splitEquiv.symm (Pi.single c 1))) = _
          congr 1
          refine Prod.ext ?_ rfl
          simpa using hsplit_symm
        rw [he_symm_eq]
        have h0 : φ.symm (0, ψ.symm (splitEquiv.symm (Pi.single c 1)).2) =
            (ψ.symm (splitEquiv.symm (Pi.single c 1)).2).1 := by
          simp [φ]
        rw [h0]
        exact (ψ.symm (splitEquiv.symm (Pi.single c 1)).2).2
      have hTa : T (e.symm (Pi.single c 1)) a = 0 := by
        rw [LinearMap.mem_ker.mp hker]
        rfl
      simp only [T, LinearMap.coe_mk, AddHom.coe_mk] at hTa
      exact (mul_eq_zero.mp hTa).resolve_left (inv_ne_zero (hM.diag_ne_zero (I a)))
  refine ⟨U, V, ?_, ?_, ?_⟩
  · intro x
    rw [hUV]
    exact hM.diag_ne_zero x
  · intro x y hxy hnadj
    rw [hUV]
    exact hM.nonadj_zero x y hxy hnadj
  · intro w a hw hnw
    constructor
    · have h0 : (∑ c : Fin r, U w c * V (I a) c) = 0 := by
        rw [hUV]
        exact hM.nonadj_zero w (I a) hw hnw
      rw [Finset.sum_eq_single ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩] at h0
      · simpa [V, he_v a] using h0
      · intro c _ hc
        simp [V, he_v a, Pi.single_eq_of_ne hc]
      · intro ha
        exact absurd (Finset.mem_univ _) ha
    · have h0 : (∑ c : Fin r, U (I a) c * V w c) = 0 := by
        rw [hUV]
        exact hM.nonadj_zero (I a) w hw.symm (fun hadj => hnw hadj.symm)
      rw [Finset.sum_eq_single ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩] at h0
      · rw [hU_I a ⟨a.val, lt_of_lt_of_le a.isLt hmr⟩, if_pos rfl] at h0
        exact (mul_eq_zero.mp h0).resolve_left (hM.diag_ne_zero (I a))
      · intro c _ hc
        rw [hU_I a c, if_neg hc, zero_mul]
      · intro ha
        exact absurd (Finset.mem_univ _) ha

end

end AlgebraicNormalization

/-! ## 3. Computable `Tree512` + 4-Bitmask SAC Trace Verifier -/

structure Node8 (α : Type) where
  c0 : α
  c1 : α
  c2 : α
  c3 : α
  c4 : α
  c5 : α
  c6 : α
  c7 : α
  deriving DecidableEq

def get8Fin {α : Type} (n : Node8 α) (i : Fin 8) : α :=
  match i with
  | 0 => n.c0
  | 1 => n.c1
  | 2 => n.c2
  | 3 => n.c3
  | 4 => n.c4
  | 5 => n.c5
  | 6 => n.c6
  | 7 => n.c7

def set8Fin {α : Type} (n : Node8 α) (i : Fin 8) (v : α) : Node8 α :=
  match i with
  | 0 => { n with c0 := v }
  | 1 => { n with c1 := v }
  | 2 => { n with c2 := v }
  | 3 => { n with c3 := v }
  | 4 => { n with c4 := v }
  | 5 => { n with c5 := v }
  | 6 => { n with c6 := v }
  | 7 => { n with c7 := v }

theorem get8Fin_set8Fin_eq {α : Type} (n : Node8 α) (i : Fin 8) (v : α) :
    get8Fin (set8Fin n i v) i = v := by
  fin_cases i <;> rfl

theorem get8Fin_set8Fin_ne {α : Type} (n : Node8 α) {i j : Fin 8} (v : α) (hne : i ≠ j) :
    get8Fin (set8Fin n i v) j = get8Fin n j := by
  fin_cases i <;> fin_cases j <;> first | exact absurd rfl hne | rfl

def get8 {α : Type} (n : Node8 α) (i : ℕ) : α :=
  get8Fin n ⟨i % 8, Nat.mod_lt i (by decide)⟩

def set8 {α : Type} (n : Node8 α) (i : ℕ) (v : α) : Node8 α :=
  set8Fin n ⟨i % 8, Nat.mod_lt i (by decide)⟩ v

def map8 {α β : Type} (f : α → β) (n : Node8 α) : Node8 β :=
  ⟨f n.c0, f n.c1, f n.c2, f n.c3, f n.c4, f n.c5, f n.c6, f n.c7⟩

theorem get8_set8_eq {α : Type} (n : Node8 α) (i : ℕ) (v : α) :
    get8 (set8 n i v) i = v :=
  get8Fin_set8Fin_eq n ⟨i % 8, Nat.mod_lt i (by decide)⟩ v

theorem get8_set8_ne {α : Type} (n : Node8 α) {i j : ℕ} (v : α) (hne : i % 8 ≠ j % 8) :
    get8 (set8 n i v) j = get8 n j :=
  get8Fin_set8Fin_ne n v (Fin.ne_of_val_ne hne)

theorem get8_map8 {α β : Type} (f : α → β) (n : Node8 α) (i : ℕ) :
    get8 (map8 f n) i = f (get8 n i) := by
  have hfin : ∀ k : Fin 8, get8Fin (map8 f n) k = f (get8Fin n k) := fun k => by
    fin_cases k <;> rfl
  exact hfin ⟨i % 8, Nat.mod_lt i (by decide)⟩

abbrev Tree512 (α : Type) := Node8 (Node8 (Node8 α))

def get512 {α : Type} (t : Tree512 α) (i : ℕ) : α :=
  get8 (get8 (get8 t (i / 64)) ((i / 8) % 8)) (i % 8)

def set512 {α : Type} (t : Tree512 α) (i : ℕ) (v : α) : Tree512 α :=
  let i0 := i / 64
  let i1 := (i / 8) % 8
  let i2 := i % 8
  let n1 := get8 t i0
  let n2 := get8 n1 i1
  set8 t i0 (set8 n1 i1 (set8 n2 i2 v))

def map512 {α β : Type} (f : α → β) (t : Tree512 α) : Tree512 β :=
  map8 (map8 (map8 f)) t

theorem get512_map512 {α β : Type} (f : α → β) (t : Tree512 α) (i : ℕ) :
    get512 (map512 f t) i = f (get512 t i) := by
  simp only [get512, map512, get8_map8]

theorem get512_set512_eq {α : Type} (t : Tree512 α) (i : ℕ) (v : α) :
    get512 (set512 t i v) i = v := by
  simp only [get512, set512, get8_set8_eq]

theorem get512_set512_ne {α : Type} (t : Tree512 α) {i j : ℕ}
    (hi : i < 512) (hj : j < 512) (hne : i ≠ j) (v : α) :
    get512 (set512 t i v) j = get512 t j := by
  simp only [get512, set512]
  by_cases h0 : (i / 64) % 8 = (j / 64) % 8
  · have h0' : i / 64 = j / 64 := by omega
    rw [← h0', get8_set8_eq]
    by_cases h1 : ((i / 8) % 8) % 8 = ((j / 8) % 8) % 8
    · have h1' : (i / 8) % 8 = (j / 8) % 8 := by omega
      rw [← h1', get8_set8_eq]
      have h2 : (i % 8) % 8 ≠ (j % 8) % 8 := by omega
      exact get8_set8_ne _ v h2
    · rw [get8_set8_ne _ _ h1]
  · rw [get8_set8_ne _ _ h0]

structure RowState where
  uZ  : ℕ
  uNZ : ℕ
  vZ  : ℕ
  vNZ : ℕ
  deriving DecidableEq

abbrev SacState := Tree512 RowState

inductive ContraStep where
  | diagEmpty (wi : ℕ)
  | neContra (wi wj c0 : ℕ)
  deriving DecidableEq

inductive UnitStep where
  | diagUnit (wi c0 : ℕ)
  | neForceV0 (wi wj c0 : ℕ)
  | neForceU0 (wi wj c0 : ℕ)
  | neForceBoth1 (wi wj d co : ℕ)
  deriving DecidableEq

inductive SacTrace where
  | contra (s : ContraStep)
  | block (units : List UnitStep) (next : SacTrace)
  | shave (isU : Bool) (wi c0 : ℕ) (testZero : Bool) (branch rest : SacTrace)
  deriving DecidableEq

def allLt (n : ℕ) (p : ℕ → Bool) : Bool :=
  match n with
  | 0 => true
  | k + 1 => p k && allLt k p

theorem allLt_iff {n : ℕ} {p : ℕ → Bool} :
    allLt n p = true ↔ ∀ i : ℕ, i < n → p i = true := by
  induction n with
  | zero => simp [allLt]
  | succ k ih =>
    simp only [allLt, Bool.and_eq_true, ih]
    constructor
    · rintro ⟨hk, hlt⟩ i hi
      rcases Nat.lt_succ_iff_lt_or_eq.mp hi with hi' | rfl
      · exact hlt i hi'
      · exact hk
    · intro h
      exact ⟨h k (Nat.lt_succ_self k), fun i hi => h i (Nat.lt_succ_of_lt hi)⟩

def hasBit (x c : ℕ) : Bool :=
  (x / 2 ^ c) % 2 == 1

theorem hasBit_eq_testBit (x c : ℕ) : hasBit x c = x.testBit c := by
  rw [Bool.eq_iff_iff]
  simp only [hasBit, Nat.testBit_eq_decide_div_mod_eq, beq_iff_eq, decide_eq_true_eq]

def candMask (allMask uZ vZ : ℕ) : ℕ :=
  allMask - (allMask &&& (uZ ||| vZ))

theorem testBit_candMask (r uZ vZ c : ℕ) :
    (candMask (2 ^ r - 1) uZ vZ).testBit c =
      (decide (c < r) && !(uZ.testBit c || vZ.testBit c)) := by
  have hle : (2 ^ r - 1) &&& (uZ ||| vZ) ≤ 2 ^ r - 1 := Nat.and_le_left
  have hlt : (2 ^ r - 1) &&& (uZ ||| vZ) < 2 ^ r :=
    Nat.lt_of_le_of_lt hle (Nat.sub_lt (Nat.two_pow_pos r) Nat.one_pos)
  have hsub : candMask (2 ^ r - 1) uZ vZ = 2 ^ r - (((2 ^ r - 1) &&& (uZ ||| vZ)) + 1) := by
    simp only [candMask]
    omega
  rw [hsub, Nat.testBit_two_pow_sub_succ hlt]
  simp only [Nat.testBit_and, Nat.testBit_two_pow_sub_one, Nat.testBit_or]
  by_cases hcr : c < r <;> simp [hcr]

def checkInit (n_rem m : ℕ) (initMasks : Tree512 ℕ) (nonadjI : ℕ → ℕ → Bool) : Bool :=
  allLt n_rem fun wi =>
    let mask := get512 initMasks wi
    decide (mask < 2 ^ m) &&
      allLt m fun a => !(hasBit mask a) || nonadjI wi a

def initState (initMasks : Tree512 ℕ) : SacState :=
  map512 (fun m => ⟨m, 0, m, 0⟩) initMasks

def verifyContra (r n_rem allMask : ℕ) (nonadj : ℕ → ℕ → Bool) (st : SacState)
    (step : ContraStep) : Bool :=
  match step with
  | .diagEmpty wi =>
      decide (wi < n_rem) &&
      let rs := get512 st wi
      (candMask allMask rs.uZ rs.vZ == 0)
  | .neContra wi wj c0 =>
      decide (wi < n_rem) && decide (wj < n_rem) && nonadj wi wj && decide (c0 < r) &&
      let rwi := get512 st wi
      let rwj := get512 st wj
      (candMask allMask rwi.uZ rwj.vZ == 2 ^ c0) &&
      hasBit rwi.uNZ c0 && hasBit rwj.vNZ c0

def applyUnit (r n_rem allMask : ℕ) (nonadj : ℕ → ℕ → Bool) (st : SacState)
    (step : UnitStep) : Option SacState :=
  match step with
  | .diagUnit wi c0 =>
      if wi < n_rem && c0 < r &&
          candMask allMask (get512 st wi).uZ (get512 st wi).vZ == 2 ^ c0 then
        let rs := get512 st wi
        let bit := 2 ^ c0
        some (set512 st wi { rs with uNZ := rs.uNZ ||| bit, vNZ := rs.vNZ ||| bit })
      else none
  | .neForceV0 wi wj c0 =>
      if wi < n_rem && wj < n_rem && nonadj wi wj && c0 < r &&
          candMask allMask (get512 st wi).uZ (get512 st wj).vZ == 2 ^ c0 &&
          hasBit (get512 st wi).uNZ c0 then
        let rwj := get512 st wj
        some (set512 st wj { rwj with vZ := rwj.vZ ||| 2 ^ c0 })
      else none
  | .neForceU0 wi wj c0 =>
      if wi < n_rem && wj < n_rem && nonadj wi wj && c0 < r &&
          candMask allMask (get512 st wi).uZ (get512 st wj).vZ == 2 ^ c0 &&
          hasBit (get512 st wj).vNZ c0 then
        let rwi := get512 st wi
        some (set512 st wi { rwi with uZ := rwi.uZ ||| 2 ^ c0 })
      else none
  | .neForceBoth1 wi wj d co =>
      if wi < n_rem && wj < n_rem && nonadj wi wj && d < r && co < r && d != co &&
          candMask allMask (get512 st wi).uZ (get512 st wj).vZ == (2 ^ d ||| 2 ^ co) &&
          hasBit (get512 st wi).uNZ d && hasBit (get512 st wj).vNZ d then
        let rwi := get512 st wi
        let bit := 2 ^ co
        let st1 := set512 st wi { rwi with uNZ := rwi.uNZ ||| bit }
        let rwj1 := get512 st1 wj
        some (set512 st1 wj { rwj1 with vNZ := rwj1.vNZ ||| bit })
      else none

def applyUnits (r n_rem allMask : ℕ) (nonadj : ℕ → ℕ → Bool) (st : SacState) :
    List UnitStep → Option SacState
  | [] => some st
  | u :: us =>
      match applyUnit r n_rem allMask nonadj st u with
      | some st' => applyUnits r n_rem allMask nonadj st' us
      | none => none

def setBitRow (st : SacState) (isU : Bool) (wi c0 : ℕ) (setZero : Bool) : SacState :=
  let rs := get512 st wi
  let bit := 2 ^ c0
  let rs' :=
    if isU then
      if setZero then { rs with uZ := rs.uZ ||| bit } else { rs with uNZ := rs.uNZ ||| bit }
    else
      if setZero then { rs with vZ := rs.vZ ||| bit } else { rs with vNZ := rs.vNZ ||| bit }
  set512 st wi rs'

def verifyTraceAux (r n_rem allMask : ℕ) (nonadj : ℕ → ℕ → Bool)
    (st : SacState) (tr : SacTrace) : Bool :=
  match tr with
  | .contra s => verifyContra r n_rem allMask nonadj st s
  | .block units next =>
      match applyUnits r n_rem allMask nonadj st units with
      | some st' => verifyTraceAux r n_rem allMask nonadj st' next
      | none => false
  | .shave isU wi c0 testZero branch rest =>
      if wi < n_rem && c0 < r then
        let stBranch := setBitRow st isU wi c0 testZero
        if verifyTraceAux r n_rem allMask nonadj stBranch branch then
          let stRest := setBitRow st isU wi c0 (!testZero)
          verifyTraceAux r n_rem allMask nonadj stRest rest
        else false
      else false

def verifyTrace (r n_rem : ℕ) (nonadj : ℕ → ℕ → Bool) (st : SacState) (tr : SacTrace) : Bool :=
  verifyTraceAux r n_rem (2 ^ r - 1) nonadj st tr

section SacSoundness

private def rowCompat {r : ℕ} {F : Type*} [Zero F] (u v : Fin r → F) (rs : RowState) : Prop :=
  ∀ c : Fin r,
    (rs.uZ.testBit c.val = true → u c = 0) ∧
    (rs.uNZ.testBit c.val = true → u c ≠ 0) ∧
    (rs.vZ.testBit c.val = true → v c = 0) ∧
    (rs.vNZ.testBit c.val = true → v c ≠ 0)

private def stateCompat {N r n_rem : ℕ} {F : Type*} [Zero F]
    (U V : Fin N → Fin r → F) (rem : Fin n_rem → Fin N) (st : SacState) : Prop :=
  ∀ wi : Fin n_rem, rowCompat (U (rem wi)) (V (rem wi)) (get512 st wi.val)

private lemma rowCompat_or_uZ {r : ℕ} {F : Type*} [Zero F] {u v : Fin r → F} {rs : RowState}
    (h : rowCompat u v rs) {c0 : ℕ} (hc0 : c0 < r) (hu0 : u ⟨c0, hc0⟩ = 0) :
    rowCompat u v { rs with uZ := rs.uZ ||| 2 ^ c0 } := by
  intro c
  rcases h c with ⟨h1, h2, h3, h4⟩
  refine ⟨?_, h2, h3, h4⟩
  intro hbit
  simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hbit
  rcases hbit with hbit | heq
  · exact h1 hbit
  · have hceq : c = ⟨c0, hc0⟩ := Fin.ext heq.symm
    simpa [hceq] using hu0

private lemma rowCompat_or_uNZ {r : ℕ} {F : Type*} [Zero F] {u v : Fin r → F} {rs : RowState}
    (h : rowCompat u v rs) {c0 : ℕ} (hc0 : c0 < r) (hu0 : u ⟨c0, hc0⟩ ≠ 0) :
    rowCompat u v { rs with uNZ := rs.uNZ ||| 2 ^ c0 } := by
  intro c
  rcases h c with ⟨h1, h2, h3, h4⟩
  refine ⟨h1, ?_, h3, h4⟩
  intro hbit
  simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hbit
  rcases hbit with hbit | heq
  · exact h2 hbit
  · have hceq : c = ⟨c0, hc0⟩ := Fin.ext heq.symm
    simpa [hceq] using hu0

private lemma rowCompat_or_vZ {r : ℕ} {F : Type*} [Zero F] {u v : Fin r → F} {rs : RowState}
    (h : rowCompat u v rs) {c0 : ℕ} (hc0 : c0 < r) (hv0 : v ⟨c0, hc0⟩ = 0) :
    rowCompat u v { rs with vZ := rs.vZ ||| 2 ^ c0 } := by
  intro c
  rcases h c with ⟨h1, h2, h3, h4⟩
  refine ⟨h1, h2, ?_, h4⟩
  intro hbit
  simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hbit
  rcases hbit with hbit | heq
  · exact h3 hbit
  · have hceq : c = ⟨c0, hc0⟩ := Fin.ext heq.symm
    simpa [hceq] using hv0

private lemma rowCompat_or_vNZ {r : ℕ} {F : Type*} [Zero F] {u v : Fin r → F} {rs : RowState}
    (h : rowCompat u v rs) {c0 : ℕ} (hc0 : c0 < r) (hv0 : v ⟨c0, hc0⟩ ≠ 0) :
    rowCompat u v { rs with vNZ := rs.vNZ ||| 2 ^ c0 } := by
  intro c
  rcases h c with ⟨h1, h2, h3, h4⟩
  refine ⟨h1, h2, h3, ?_⟩
  intro hbit
  simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hbit
  rcases hbit with hbit | heq
  · exact h4 hbit
  · have hceq : c = ⟨c0, hc0⟩ := Fin.ext heq.symm
    simpa [hceq] using hv0

private lemma prod_zero_of_candMask_false {r : ℕ} {F : Type*} [MulZeroClass F]
    {u v : Fin r → F} {uZ vZ : ℕ}
    (hu : ∀ c : Fin r, uZ.testBit c.val = true → u c = 0)
    (hv : ∀ c : Fin r, vZ.testBit c.val = true → v c = 0)
    (c : Fin r) (hfalse : (candMask (2 ^ r - 1) uZ vZ).testBit c.val = false) :
    u c * v c = 0 := by
  rw [testBit_candMask, decide_eq_true c.isLt, Bool.true_and, Bool.not_eq_false',
    Bool.or_eq_true] at hfalse
  rcases hfalse with h1 | h2
  · rw [hu c h1, zero_mul]
  · rw [hv c h2, mul_zero]

private lemma sum_eq_zero_of_candMask_zero {r : ℕ} {F : Type*} [Semiring F]
    {u v : Fin r → F} {uZ vZ : ℕ}
    (hu : ∀ c : Fin r, uZ.testBit c.val = true → u c = 0)
    (hv : ∀ c : Fin r, vZ.testBit c.val = true → v c = 0)
    (hmask : candMask (2 ^ r - 1) uZ vZ = 0) :
    (∑ c : Fin r, u c * v c) = 0 := by
  refine Finset.sum_eq_zero fun c _ => ?_
  refine prod_zero_of_candMask_false hu hv c ?_
  rw [hmask, Nat.zero_testBit]

private lemma sum_eq_single_of_candMask_pow {r : ℕ} {F : Type*} [Semiring F]
    {u v : Fin r → F} {uZ vZ c0 : ℕ} (hc0 : c0 < r)
    (hu : ∀ c : Fin r, uZ.testBit c.val = true → u c = 0)
    (hv : ∀ c : Fin r, vZ.testBit c.val = true → v c = 0)
    (hmask : candMask (2 ^ r - 1) uZ vZ = 2 ^ c0) :
    (∑ c : Fin r, u c * v c) = u ⟨c0, hc0⟩ * v ⟨c0, hc0⟩ := by
  rw [Finset.sum_eq_single ⟨c0, hc0⟩]
  · intro c _ hne
    refine prod_zero_of_candMask_false hu hv c ?_
    rw [hmask]
    exact Nat.testBit_two_pow_of_ne (fun h => hne (Fin.ext h.symm))
  · intro hmem
    exact absurd (Finset.mem_univ _) hmem

private lemma sum_eq_pair_of_candMask_or {r : ℕ} {F : Type*} [Semiring F]
    {u v : Fin r → F} {uZ vZ d co : ℕ} (hd : d < r) (hco : co < r) (hne : d ≠ co)
    (hu : ∀ c : Fin r, uZ.testBit c.val = true → u c = 0)
    (hv : ∀ c : Fin r, vZ.testBit c.val = true → v c = 0)
    (hmask : candMask (2 ^ r - 1) uZ vZ = (2 ^ d ||| 2 ^ co)) :
    (∑ c : Fin r, u c * v c) =
      u ⟨d, hd⟩ * v ⟨d, hd⟩ + u ⟨co, hco⟩ * v ⟨co, hco⟩ := by
  have hsub :
      ∑ c : Fin r, u c * v c =
        ∑ c ∈ ({⟨d, hd⟩, ⟨co, hco⟩} : Finset (Fin r)), u c * v c := by
    refine (Finset.sum_subset (Finset.subset_univ _) ?_).symm
    intro c _ hcmem
    simp only [Finset.mem_insert, Finset.mem_singleton, Fin.ext_iff, not_or] at hcmem
    refine prod_zero_of_candMask_false hu hv c ?_
    rw [hmask, Nat.testBit_or, Nat.testBit_two_pow_of_ne (Ne.symm hcmem.1),
      Nat.testBit_two_pow_of_ne (Ne.symm hcmem.2), Bool.false_or]
  rw [hsub, Finset.sum_pair (fun h => hne (congrArg Fin.val h))]

private lemma verifyContra_sound
    {N r n_rem : ℕ} (_hnrem : n_rem ≤ 512) {F : Type*} [Field F]
    {G : SimpleGraph (Fin N)}
    (U V : Fin N → Fin r → F)
    (h_diag : ∀ x : Fin N, (∑ c : Fin r, U x c * V x c) ≠ 0)
    (h_nonadj : ∀ x y : Fin N, x ≠ y → ¬ G.Adj x y → (∑ c : Fin r, U x c * V y c) = 0)
    (rem : Fin n_rem → Fin N)
    (nonadj : ℕ → ℕ → Bool)
    (hnonadj : ∀ wi wj : Fin n_rem, nonadj wi.val wj.val = true →
      rem wi ≠ rem wj ∧ ¬ G.Adj (rem wi) (rem wj))
    {st : SacState} (hst : stateCompat U V rem st)
    {step : ContraStep}
    (hstep : verifyContra r n_rem (2 ^ r - 1) nonadj st step = true) :
    False := by
  cases step with
  | diagEmpty wi =>
      simp only [verifyContra, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hstep
      rcases hstep with ⟨hwi, hmask⟩
      have hrow := hst ⟨wi, hwi⟩
      have h0 := sum_eq_zero_of_candMask_zero
        (fun c hc => (hrow c).1 hc) (fun c hc => (hrow c).2.2.1 hc) hmask
      exact h_diag (rem ⟨wi, hwi⟩) h0
  | neContra wi wj c0 =>
      simp only [verifyContra, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq,
        hasBit_eq_testBit, and_assoc] at hstep
      rcases hstep with ⟨hwi, hwj, hna, hc0, hmask, huNZ, hvNZ⟩
      have hi := hst ⟨wi, hwi⟩
      have hj := hst ⟨wj, hwj⟩
      obtain ⟨hne, hGna⟩ := hnonadj ⟨wi, hwi⟩ ⟨wj, hwj⟩ hna
      have hsum : (∑ c : Fin r, U (rem ⟨wi, hwi⟩) c * V (rem ⟨wj, hwj⟩) c) = 0 :=
        h_nonadj (rem ⟨wi, hwi⟩) (rem ⟨wj, hwj⟩) hne hGna
      rw [sum_eq_single_of_candMask_pow hc0
        (fun c hc => (hi c).1 hc) (fun c hc => (hj c).2.2.1 hc) hmask] at hsum
      have hu0 : U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ ≠ 0 := (hi ⟨c0, hc0⟩).2.1 huNZ
      have hv0 : V (rem ⟨wj, hwj⟩) ⟨c0, hc0⟩ ≠ 0 := (hj ⟨c0, hc0⟩).2.2.2 hvNZ
      exact mul_ne_zero hu0 hv0 hsum

private lemma applyUnit_sound
    {N r n_rem : ℕ} (hnrem : n_rem ≤ 512) {F : Type*} [Field F]
    {G : SimpleGraph (Fin N)}
    (U V : Fin N → Fin r → F)
    (h_diag : ∀ x : Fin N, (∑ c : Fin r, U x c * V x c) ≠ 0)
    (h_nonadj : ∀ x y : Fin N, x ≠ y → ¬ G.Adj x y → (∑ c : Fin r, U x c * V y c) = 0)
    (rem : Fin n_rem → Fin N)
    (nonadj : ℕ → ℕ → Bool)
    (hnonadj : ∀ wi wj : Fin n_rem, nonadj wi.val wj.val = true →
      rem wi ≠ rem wj ∧ ¬ G.Adj (rem wi) (rem wj))
    {st st' : SacState} (hst : stateCompat U V rem st)
    {step : UnitStep}
    (hstep : applyUnit r n_rem (2 ^ r - 1) nonadj st step = some st') :
    stateCompat U V rem st' := by
  cases step with
  | diagUnit wi c0 =>
      simp only [applyUnit, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq, and_assoc] at hstep
      split_ifs at hstep with hcond
      rcases hcond with ⟨hwi, hc0, hmask⟩
      injection hstep with hst_eq
      subst hst_eq
      have hrow := hst ⟨wi, hwi⟩
      have hsum : (∑ c : Fin r, U (rem ⟨wi, hwi⟩) c * V (rem ⟨wi, hwi⟩) c) =
          U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ * V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ :=
        sum_eq_single_of_candMask_pow hc0
          (fun c hc => (hrow c).1 hc) (fun c hc => (hrow c).2.2.1 hc) hmask
      have hmul_ne : U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ * V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ ≠ 0 := by
        rw [← hsum]
        exact h_diag (rem ⟨wi, hwi⟩)
      have hu_ne : U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ ≠ 0 := left_ne_zero_of_mul hmul_ne
      have hv_ne : V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ ≠ 0 := right_ne_zero_of_mul hmul_ne
      intro k
      by_cases hk : wi = k.val
      · have hk_eq : k = ⟨wi, hwi⟩ := Fin.ext hk.symm
        subst hk_eq
        rw [get512_set512_eq]
        exact rowCompat_or_vNZ (rowCompat_or_uNZ hrow hc0 hu_ne) hc0 hv_ne
      · rw [get512_set512_ne _ (lt_of_lt_of_le hwi hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
        exact hst k
  | neForceV0 wi wj c0 =>
      simp only [applyUnit, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq,
        hasBit_eq_testBit, and_assoc] at hstep
      split_ifs at hstep with hcond
      rcases hcond with ⟨hwi, hwj, hna, hc0, hcm, huNZ⟩
      injection hstep with hst_eq
      subst hst_eq
      have hi := hst ⟨wi, hwi⟩
      have hj := hst ⟨wj, hwj⟩
      obtain ⟨hne, hGna⟩ := hnonadj ⟨wi, hwi⟩ ⟨wj, hwj⟩ hna
      have hsum : (∑ c : Fin r, U (rem ⟨wi, hwi⟩) c * V (rem ⟨wj, hwj⟩) c) = 0 :=
        h_nonadj (rem ⟨wi, hwi⟩) (rem ⟨wj, hwj⟩) hne hGna
      rw [sum_eq_single_of_candMask_pow hc0
        (fun c hc => (hi c).1 hc) (fun c hc => (hj c).2.2.1 hc) hcm] at hsum
      have hu_ne : U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ ≠ 0 := (hi ⟨c0, hc0⟩).2.1 huNZ
      have hv0 : V (rem ⟨wj, hwj⟩) ⟨c0, hc0⟩ = 0 :=
        (mul_eq_zero.mp hsum).resolve_left hu_ne
      intro k
      by_cases hk : wj = k.val
      · have hk_eq : k = ⟨wj, hwj⟩ := Fin.ext hk.symm
        subst hk_eq
        rw [get512_set512_eq]
        exact rowCompat_or_vZ hj hc0 hv0
      · rw [get512_set512_ne _ (lt_of_lt_of_le hwj hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
        exact hst k
  | neForceU0 wi wj c0 =>
      simp only [applyUnit, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq,
        hasBit_eq_testBit, and_assoc] at hstep
      split_ifs at hstep with hcond
      rcases hcond with ⟨hwi, hwj, hna, hc0, hcm, hvNZ⟩
      injection hstep with hst_eq
      subst hst_eq
      have hi := hst ⟨wi, hwi⟩
      have hj := hst ⟨wj, hwj⟩
      obtain ⟨hne, hGna⟩ := hnonadj ⟨wi, hwi⟩ ⟨wj, hwj⟩ hna
      have hsum : (∑ c : Fin r, U (rem ⟨wi, hwi⟩) c * V (rem ⟨wj, hwj⟩) c) = 0 :=
        h_nonadj (rem ⟨wi, hwi⟩) (rem ⟨wj, hwj⟩) hne hGna
      rw [sum_eq_single_of_candMask_pow hc0
        (fun c hc => (hi c).1 hc) (fun c hc => (hj c).2.2.1 hc) hcm] at hsum
      have hv_ne : V (rem ⟨wj, hwj⟩) ⟨c0, hc0⟩ ≠ 0 := (hj ⟨c0, hc0⟩).2.2.2 hvNZ
      have hu0 : U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ = 0 :=
        (mul_eq_zero.mp hsum).resolve_right hv_ne
      intro k
      by_cases hk : wi = k.val
      · have hk_eq : k = ⟨wi, hwi⟩ := Fin.ext hk.symm
        subst hk_eq
        rw [get512_set512_eq]
        exact rowCompat_or_uZ hi hc0 hu0
      · rw [get512_set512_ne _ (lt_of_lt_of_le hwi hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
        exact hst k
  | neForceBoth1 wi wj d co =>
      simp only [applyUnit, Bool.and_eq_true, decide_eq_true_eq, bne_iff_ne, beq_iff_eq,
        hasBit_eq_testBit, and_assoc] at hstep
      split_ifs at hstep with hcond
      rcases hcond with ⟨hwi, hwj, hna, hd, hco, hdco, hcm, huNZ, hvNZ⟩
      injection hstep with hst_eq
      subst hst_eq
      have hi := hst ⟨wi, hwi⟩
      have hj := hst ⟨wj, hwj⟩
      obtain ⟨hne, hGna⟩ := hnonadj ⟨wi, hwi⟩ ⟨wj, hwj⟩ hna
      have hsum : (∑ c : Fin r, U (rem ⟨wi, hwi⟩) c * V (rem ⟨wj, hwj⟩) c) = 0 :=
        h_nonadj (rem ⟨wi, hwi⟩) (rem ⟨wj, hwj⟩) hne hGna
      rw [sum_eq_pair_of_candMask_or hd hco hdco
        (fun c hc => (hi c).1 hc) (fun c hc => (hj c).2.2.1 hc) hcm] at hsum
      have hud_ne : U (rem ⟨wi, hwi⟩) ⟨d, hd⟩ ≠ 0 := (hi ⟨d, hd⟩).2.1 huNZ
      have hvd_ne : V (rem ⟨wj, hwj⟩) ⟨d, hd⟩ ≠ 0 := (hj ⟨d, hd⟩).2.2.2 hvNZ
      have hprod_ne :
          U (rem ⟨wi, hwi⟩) ⟨co, hco⟩ * V (rem ⟨wj, hwj⟩) ⟨co, hco⟩ ≠ 0 := by
        intro h0
        rw [h0, add_zero] at hsum
        exact mul_ne_zero hud_ne hvd_ne hsum
      have hu_co : U (rem ⟨wi, hwi⟩) ⟨co, hco⟩ ≠ 0 := left_ne_zero_of_mul hprod_ne
      have hv_co : V (rem ⟨wj, hwj⟩) ⟨co, hco⟩ ≠ 0 := right_ne_zero_of_mul hprod_ne
      have hst1 : stateCompat U V rem
          (set512 st wi { get512 st wi with uNZ := (get512 st wi).uNZ ||| 2 ^ co }) := by
        intro k
        by_cases hk : wi = k.val
        · have hk_eq : k = ⟨wi, hwi⟩ := Fin.ext hk.symm
          subst hk_eq
          rw [get512_set512_eq]
          exact rowCompat_or_uNZ hi hco hu_co
        · rw [get512_set512_ne _ (lt_of_lt_of_le hwi hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
          exact hst k
      intro k
      by_cases hk : wj = k.val
      · have hk_eq : k = ⟨wj, hwj⟩ := Fin.ext hk.symm
        subst hk_eq
        rw [get512_set512_eq]
        exact rowCompat_or_vNZ (hst1 ⟨wj, hwj⟩) hco hv_co
      · rw [get512_set512_ne _ (lt_of_lt_of_le hwj hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
        exact hst1 k

private lemma applyUnits_sound
    {N r n_rem : ℕ} (hnrem : n_rem ≤ 512) {F : Type*} [Field F]
    {G : SimpleGraph (Fin N)}
    (U V : Fin N → Fin r → F)
    (h_diag : ∀ x : Fin N, (∑ c : Fin r, U x c * V x c) ≠ 0)
    (h_nonadj : ∀ x y : Fin N, x ≠ y → ¬ G.Adj x y → (∑ c : Fin r, U x c * V y c) = 0)
    (rem : Fin n_rem → Fin N)
    (nonadj : ℕ → ℕ → Bool)
    (hnonadj : ∀ wi wj : Fin n_rem, nonadj wi.val wj.val = true →
      rem wi ≠ rem wj ∧ ¬ G.Adj (rem wi) (rem wj))
    {units : List UnitStep} {st st' : SacState} (hst : stateCompat U V rem st)
    (hunits : applyUnits r n_rem (2 ^ r - 1) nonadj st units = some st') :
    stateCompat U V rem st' := by
  induction units generalizing st with
  | nil =>
      simp only [applyUnits] at hunits
      injection hunits with heq
      rwa [← heq]
  | cons u us ih =>
      simp only [applyUnits] at hunits
      cases hu : applyUnit r n_rem (2 ^ r - 1) nonadj st u with
      | none =>
          rw [hu] at hunits
          cases hunits
      | some st1 =>
          rw [hu] at hunits
          exact ih (applyUnit_sound hnrem U V h_diag h_nonadj rem nonadj hnonadj hst hu) hunits

private lemma setBitRow_sound_true
    {N r n_rem : ℕ} (hnrem : n_rem ≤ 512) {F : Type*} [Zero F]
    (U V : Fin N → Fin r → F) (rem : Fin n_rem → Fin N)
    {st : SacState} (hst : stateCompat U V rem st)
    (isU : Bool) {wi c0 : ℕ} (hwi : wi < n_rem) (hc0 : c0 < r) (setZero : Bool)
    (hval : if setZero then
      (if isU then U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ else V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩) = 0
      else
      (if isU then U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ else V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩) ≠ 0) :
    stateCompat U V rem (setBitRow st isU wi c0 setZero) := by
  intro k
  by_cases hk : wi = k.val
  · have hk_eq : k = ⟨wi, hwi⟩ := Fin.ext hk.symm
    subst hk_eq
    simp only [setBitRow]
    cases isU <;> cases setZero <;> simp only [Bool.false_eq_true, ↓reduceIte] at hval ⊢ <;>
      rw [get512_set512_eq]
    · exact rowCompat_or_vNZ (hst ⟨wi, hwi⟩) hc0 hval
    · exact rowCompat_or_vZ (hst ⟨wi, hwi⟩) hc0 hval
    · exact rowCompat_or_uNZ (hst ⟨wi, hwi⟩) hc0 hval
    · exact rowCompat_or_uZ (hst ⟨wi, hwi⟩) hc0 hval
  · simp only [setBitRow]
    rw [get512_set512_ne _ (lt_of_lt_of_le hwi hnrem) (lt_of_lt_of_le k.isLt hnrem) hk]
    exact hst k

private lemma verifyTraceAux_sound
    {N r n_rem : ℕ} (hnrem : n_rem ≤ 512) {F : Type*} [Field F]
    {G : SimpleGraph (Fin N)}
    (U V : Fin N → Fin r → F)
    (h_diag : ∀ x : Fin N, (∑ c : Fin r, U x c * V x c) ≠ 0)
    (h_nonadj : ∀ x y : Fin N, x ≠ y → ¬ G.Adj x y → (∑ c : Fin r, U x c * V y c) = 0)
    (rem : Fin n_rem → Fin N)
    (nonadj : ℕ → ℕ → Bool)
    (hnonadj : ∀ wi wj : Fin n_rem, nonadj wi.val wj.val = true →
      rem wi ≠ rem wj ∧ ¬ G.Adj (rem wi) (rem wj))
    (tr : SacTrace) {st : SacState} (hst : stateCompat U V rem st)
    (htr : verifyTraceAux r n_rem (2 ^ r - 1) nonadj st tr = true) :
    False := by
  induction tr generalizing st with
  | contra s =>
      exact verifyContra_sound hnrem U V h_diag h_nonadj rem nonadj hnonadj hst htr
  | block units next ih =>
      simp only [verifyTraceAux] at htr
      cases hu : applyUnits r n_rem (2 ^ r - 1) nonadj st units with
      | none =>
          rw [hu] at htr
          cases htr
      | some st' =>
          rw [hu] at htr
          exact ih (applyUnits_sound hnrem U V h_diag h_nonadj rem nonadj hnonadj hst hu) htr
  | shave isU wi c0 testZero branch rest ih_b ih_r =>
      simp only [verifyTraceAux, Bool.and_eq_true, decide_eq_true_eq] at htr
      split_ifs at htr with hcond hb
      rcases hcond with ⟨hwi, hc0⟩
      by_cases hzero :
          (if isU then U (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩ else V (rem ⟨wi, hwi⟩) ⟨c0, hc0⟩) = 0
      · cases testZero
        · refine ih_r (setBitRow_sound_true hnrem U V rem hst isU hwi hc0 true ?_) htr
          simpa using hzero
        · refine ih_b (setBitRow_sound_true hnrem U V rem hst isU hwi hc0 true ?_) hb
          simpa using hzero
      · cases testZero
        · refine ih_b (setBitRow_sound_true hnrem U V rem hst isU hwi hc0 false ?_) hb
          simpa using hzero
        · refine ih_r (setBitRow_sound_true hnrem U V rem hst isU hwi hc0 false ?_) htr
          simpa using hzero

theorem sac_refutation_sound
    {N m r n_rem : ℕ} (hmr : m ≤ r) (hnrem : n_rem ≤ 512)
    {F : Type*} [Field F] {G : SimpleGraph (Fin N)} {M : Matrix (Fin N) (Fin N) F}
    (hM : IsFittingMatrix G M) (hr : M.rank ≤ r)
    (I : Fin m → Fin N) (hI_inj : Function.Injective I)
    (hI_indep : ∀ a b : Fin m, a ≠ b → ¬ G.Adj (I a) (I b))
    (rem : Fin n_rem → Fin N)
    (nonadj : ℕ → ℕ → Bool)
    (hnonadj : ∀ wi wj : Fin n_rem, nonadj wi.val wj.val = true →
      rem wi ≠ rem wj ∧ ¬ G.Adj (rem wi) (rem wj))
    (nonadjI : ℕ → ℕ → Bool)
    (hnonadjI : ∀ (wi : Fin n_rem) (a : Fin m), nonadjI wi.val a.val = true →
      rem wi ≠ I a ∧ ¬ G.Adj (rem wi) (I a))
    (initMasks : Tree512 ℕ)
    (hinit : checkInit n_rem m initMasks nonadjI = true)
    (tr : SacTrace)
    (htr : verifyTrace r n_rem nonadj (initState initMasks) tr = true) :
    False := by
  obtain ⟨U, V, h_diag, h_nonadj, h_init_uv⟩ :=
    exists_normalized_factorization_of_fitting hmr hM hr I hI_inj hI_indep
  have hst0 : stateCompat U V rem (initState initMasks) := by
    intro wi
    simp only [initState, get512_map512]
    have hrow_init :
        (get512 initMasks wi.val) < 2 ^ m ∧
          ∀ a : ℕ, a < m →
            (!(hasBit (get512 initMasks wi.val) a) || nonadjI wi.val a) = true := by
      simp only [checkInit, allLt_iff, Bool.and_eq_true, decide_eq_true_eq] at hinit
      exact hinit wi.val wi.isLt
    intro c
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro hbit
      have h2pow : 2 ^ c.val ≤ get512 initMasks wi.val := Nat.ge_two_pow_of_testBit hbit
      have hlt_pow : 2 ^ c.val < 2 ^ m := lt_of_le_of_lt h2pow hrow_init.1
      have hcm : c.val < m := by
        by_contra hge
        have hle : 2 ^ m ≤ 2 ^ c.val := Nat.pow_le_pow_right (by decide) (Nat.le_of_not_lt hge)
        omega
      have hna := hrow_init.2 c.val hcm
      rw [hasBit_eq_testBit, hbit] at hna
      simp only [Bool.not_true, Bool.false_or] at hna
      obtain ⟨hne, hGna⟩ := hnonadjI wi ⟨c.val, hcm⟩ hna
      exact (h_init_uv (rem wi) ⟨c.val, hcm⟩ hne hGna).1
    · intro hbit
      rw [Nat.zero_testBit] at hbit
      exact absurd hbit (by decide)
    · intro hbit
      have h2pow : 2 ^ c.val ≤ get512 initMasks wi.val := Nat.ge_two_pow_of_testBit hbit
      have hlt_pow : 2 ^ c.val < 2 ^ m := lt_of_le_of_lt h2pow hrow_init.1
      have hcm : c.val < m := by
        by_contra hge
        have hle : 2 ^ m ≤ 2 ^ c.val := Nat.pow_le_pow_right (by decide) (Nat.le_of_not_lt hge)
        omega
      have hna := hrow_init.2 c.val hcm
      rw [hasBit_eq_testBit, hbit] at hna
      simp only [Bool.not_true, Bool.false_or] at hna
      obtain ⟨hne, hGna⟩ := hnonadjI wi ⟨c.val, hcm⟩ hna
      exact (h_init_uv (rem wi) ⟨c.val, hcm⟩ hne hGna).2
    · intro hbit
      rw [Nat.zero_testBit] at hbit
      exact absurd hbit (by decide)
  exact verifyTraceAux_sound hnrem U V h_diag h_nonadj rem nonadj hnonadj tr hst0 htr

end SacSoundness

/-! ## 4. Certified Pure-Kernel SAC Refutations and Universal Minrank Theorems -/

-- Auto-generated by emit_sac_lean.py (pure data, zero axioms/tactics)

private def k2ITree : Tree512 Nat :=
⟨
    ⟨
      ⟨4, 8, 13, 17, 26, 28, 30, 39⟩,
      ⟨43, 48, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k2RemTree : Tree512 Nat :=
⟨
    ⟨
      ⟨0, 1, 2, 3, 5, 6, 7, 9⟩,
      ⟨10, 11, 12, 14, 15, 16, 18, 19⟩,
      ⟨20, 21, 22, 23, 24, 25, 27, 29⟩,
      ⟨31, 32, 33, 34, 35, 36, 37, 38⟩,
      ⟨40, 41, 42, 44, 45, 46, 47, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k2InitMasks : Tree512 Nat :=
⟨
    ⟨
      ⟨249, 765, 765, 1022, 506, 507, 1017, 1013⟩,
      ⟨1014, 1014, 1018, 1017, 1021, 1013, 999, 1003⟩,
      ⟨1003, 991, 927, 951, 951, 999, 975, 927⟩,
      ⟨831, 879, 879, 975, 223, 671, 703, 831⟩,
      ⟨383, 479, 255, 767, 894, 894, 382, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k2Trace : SacTrace :=
  (.shave true 1 10 false
    (.block [
        .neForceV0 1 3 10, .neForceV0 1 4 10, .neForceV0 1 8 10, .neForceV0 1 15 10, .neForceV0 1 16 10, .neForceV0 1 17 10,
        .neForceV0 1 21 10, .neForceV0 1 25 10, .neForceV0 1 33 10, .neForceV0 1 36 10, .diagUnit 3 0, .diagUnit 17 5,
        .neForceU0 4 3 0, .neForceU0 33 17 5, .diagUnit 33 9, .neForceU0 4 33 9, .diagUnit 4 2, .neForceU0 15 4 2,
        .neForceU0 16 4 2, .diagUnit 15 4, .diagUnit 16 4, .neForceU0 21 16 4, .neForceU0 25 15 4, .diagUnit 21 3,
        .diagUnit 25 7, .neForceU0 8 21 3, .neForceU0 36 25 7, .diagUnit 8 0, .diagUnit 36 0
      ]
      (.contra (.neContra 8 36 0))
    )
    (.shave true 2 10 false
      (.block [
          .neForceV0 2 5 10, .neForceV0 2 9 10, .neForceV0 2 15 10, .neForceV0 2 16 10, .neForceV0 2 17 10, .neForceV0 2 21 10,
          .neForceV0 2 25 10, .neForceV0 2 33 10, .neForceV0 2 37 10, .diagUnit 17 5, .neForceU0 33 17 5, .diagUnit 33 9,
          .neForceU0 5 33 9, .diagUnit 5 2, .neForceU0 15 5 2, .neForceU0 16 5 2, .diagUnit 15 4, .diagUnit 16 4,
          .neForceU0 21 16 4, .neForceU0 25 15 4, .diagUnit 21 3, .diagUnit 25 7, .neForceU0 9 21 3, .neForceU0 37 25 7,
          .diagUnit 9 0, .diagUnit 37 0
        ]
        (.contra (.neContra 9 37 0))
      )
      (.shave true 3 0 true
        (.block [
            .diagUnit 3 10, .neForceU0 12 3 10, .neForceU0 17 3 10, .neForceU0 24 3 10, .neForceU0 28 3 10, .neForceU0 29 3 10,
            .neForceU0 32 3 10, .diagUnit 12 1, .diagUnit 17 5, .neForceU0 1 12 1, .neForceU0 28 17 5, .neForceU0 29 17 5,
            .diagUnit 1 8, .neForceU0 28 1 8, .neForceU0 29 1 8, .diagUnit 28 9, .diagUnit 29 6, .neForceU0 24 29 6,
            .neForceU0 32 28 9, .diagUnit 24 7, .diagUnit 32 7
          ]
          (.contra (.neContra 24 32 7))
        )
        (.shave true 3 10 false
          (.block [
              .neForceV0 3 1 10, .neForceV0 3 12 10, .neForceV0 3 17 10, .neForceV0 3 24 10, .neForceV0 3 28 10, .neForceV0 3 29 10,
              .neForceV0 3 32 10, .diagUnit 12 1, .diagUnit 17 5, .neForceU0 1 12 1, .neForceU0 28 17 5, .neForceU0 29 17 5,
              .diagUnit 1 8, .neForceU0 28 1 8, .neForceU0 29 1 8, .diagUnit 28 9, .diagUnit 29 6, .neForceU0 24 29 6,
              .neForceU0 32 28 9, .diagUnit 24 7, .diagUnit 32 7
            ]
            (.contra (.neContra 24 32 7))
          )
          (.block [
              .diagUnit 3 0, .neForceV0 3 38 0
            ]
            (.shave true 4 0 false
              (.block [
                  .neForceBoth1 4 3 0 10, .neForceV0 4 35 10, .neForceU0 12 3 10, .neForceU0 17 3 10, .neForceU0 24 3 10, .neForceU0 28 3 10,
                  .neForceU0 29 3 10, .neForceU0 32 3 10, .diagUnit 12 1, .diagUnit 17 5, .diagUnit 35 8, .neForceU0 1 12 1,
                  .neForceU0 28 17 5, .neForceU0 28 35 8, .neForceU0 29 17 5, .diagUnit 1 8, .diagUnit 28 9, .neForceU0 29 1 8,
                  .neForceU0 32 28 9, .diagUnit 29 6, .diagUnit 32 7, .neForceU0 24 29 6, .neForceU0 24 32 7
                ]
                (.contra (.diagEmpty 24))
              )
              (.shave true 4 10 false
                (.block [
                    .neForceV0 4 1 10, .neForceV0 4 8 10, .neForceV0 4 12 10, .neForceV0 4 17 10, .neForceV0 4 19 10, .neForceV0 4 24 10,
                    .neForceV0 4 29 10, .neForceV0 4 36 10, .diagUnit 12 1, .diagUnit 17 5, .neForceU0 1 12 1, .neForceU0 29 17 5,
                    .diagUnit 1 8, .neForceU0 29 1 8, .diagUnit 29 6, .neForceU0 19 29 6, .neForceU0 24 29 6, .diagUnit 19 3,
                    .diagUnit 24 7, .neForceU0 8 19 3, .neForceU0 36 24 7, .diagUnit 8 0, .diagUnit 36 0
                  ]
                  (.contra (.neContra 8 36 0))
                )
                (.shave true 6 10 false
                  (.block [
                      .neForceV0 6 3 10, .neForceV0 6 17 10, .neForceV0 6 25 10, .neForceV0 6 28 10, .neForceV0 6 35 10, .neForceV0 6 38 10,
                      .neForceU0 38 3 0, .diagUnit 17 5, .diagUnit 35 8, .neForceU0 28 17 5, .neForceU0 28 35 8, .diagUnit 28 9,
                      .neForceU0 4 28 9, .neForceU0 38 28 9, .diagUnit 4 2, .diagUnit 38 7, .neForceV0 4 15 2, .neForceV0 6 15 10,
                      .neForceU0 25 38 7, .diagUnit 15 4, .diagUnit 25 4
                    ]
                    (.contra (.neContra 15 25 4))
                  )
                  (.shave true 7 10 false
                    (.block [
                        .neForceV0 7 4 10, .neForceV0 7 15 10, .neForceV0 7 17 10, .neForceV0 7 25 10, .neForceV0 7 28 10, .neForceV0 7 35 10,
                        .neForceV0 7 38 10, .diagUnit 17 5, .diagUnit 35 8, .neForceU0 28 17 5, .neForceU0 28 35 8, .diagUnit 28 9,
                        .neForceU0 4 28 9, .neForceU0 38 28 9, .diagUnit 4 2, .diagUnit 38 7, .neForceU0 15 4 2, .neForceU0 25 38 7,
                        .diagUnit 15 4, .diagUnit 25 4
                      ]
                      (.contra (.neContra 15 25 4))
                    )
                    (.shave true 10 0 false
                      (.block [
                          .neForceBoth1 10 3 0 10, .neForceV0 10 35 10, .neForceU0 12 3 10, .neForceU0 17 3 10, .neForceU0 28 3 10, .diagUnit 12 1,
                          .diagUnit 17 5, .diagUnit 35 8, .neForceU0 0 3 10, .neForceU0 0 12 1, .neForceU0 0 35 8, .neForceU0 28 17 5,
                          .neForceU0 28 35 8, .diagUnit 28 9, .neForceU0 0 28 9, .neForceU0 4 28 9, .diagUnit 0 2, .diagUnit 4 2
                        ]
                        (.contra (.neContra 0 4 2))
                      )
                      (.shave true 10 2 true
                        (.block [
                            .diagUnit 10 10, .neForceV0 10 0 10, .neForceV0 10 12 10, .neForceV0 10 28 10, .neForceV0 10 35 10, .neForceU0 12 10 10,
                            .neForceU0 17 10 10, .neForceU0 28 10 10, .neForceU0 35 10 10, .diagUnit 12 1, .diagUnit 17 5, .diagUnit 35 8,
                            .neForceU0 0 12 1, .neForceU0 0 35 8, .neForceU0 28 17 5, .neForceU0 28 35 8, .diagUnit 28 9, .neForceU0 0 28 9,
                            .neForceU0 4 28 9, .diagUnit 0 2, .diagUnit 4 2
                          ]
                          (.contra (.neContra 4 0 2))
                        )
                        (.shave true 10 10 false
                          (.block [
                              .neForceV0 10 12 10, .neForceV0 10 17 10, .neForceV0 10 28 10, .neForceV0 10 35 10, .diagUnit 12 1, .diagUnit 17 5,
                              .diagUnit 35 8, .neForceU0 0 12 1, .neForceU0 0 35 8, .neForceU0 28 17 5, .neForceU0 28 35 8, .diagUnit 28 9,
                              .neForceU0 0 28 9, .neForceU0 4 28 9, .diagUnit 4 2, .neForceV0 4 0 2, .neForceV0 10 0 10
                            ]
                            (.contra (.diagEmpty 0))
                          )
                          (.block [
                              .diagUnit 10 2, .neForceU0 6 10 2, .neForceV0 10 0 2, .neForceV0 10 11 2, .diagUnit 6 1, .neForceU0 2 6 1,
                              .neForceV0 6 2 1, .neForceV0 6 7 1, .neForceU0 7 6 1, .diagUnit 2 8, .diagUnit 7 3, .neForceV0 2 0 8,
                              .neForceV0 2 30 8, .neForceV0 7 14 3, .neForceV0 7 19 3
                            ]
                            (.shave true 11 1 true
                              (.block [
                                  .diagUnit 11 10, .neForceV0 11 2 10, .neForceV0 11 7 10, .neForceU0 19 7 3, .neForceU0 19 11 10, .neForceU0 30 2 8,
                                  .neForceU0 30 11 10, .diagUnit 19 6, .diagUnit 30 6
                                ]
                                (.contra (.neContra 19 30 6))
                              )
                              (.shave true 11 2 false
                                (.block [
                                    .neForceBoth1 11 10 2 10, .neForceU0 19 10 10, .neForceU0 30 10 10, .diagUnit 19 6, .diagUnit 30 6, .neForceU0 19 7 3
                                  ]
                                  (.contra (.neContra 19 30 6))
                                )
                                (.shave true 11 10 false
                                  (.block [
                                      .neForceV0 11 2 10, .neForceV0 11 7 10, .neForceV0 11 19 10, .neForceV0 11 30 10, .neForceU0 19 7 3, .neForceU0 30 2 8,
                                      .diagUnit 19 6, .diagUnit 30 6
                                    ]
                                    (.contra (.neContra 19 30 6))
                                  )
                                  (.block [
                                      .diagUnit 11 1, .neForceU0 1 11 1, .neForceV0 11 0 1, .diagUnit 1 8
                                    ]
                                    (.shave true 14 3 false
                                      (.block [
                                          .neForceBoth1 14 7 3 10, .neForceV0 14 19 10, .neForceV0 14 30 10, .neForceU0 30 7 10, .diagUnit 19 6, .diagUnit 30 6
                                        ]
                                        (.contra (.neContra 19 30 6))
                                      )
                                      (.shave true 14 10 false
                                        (.block [
                                            .neForceV0 14 1 10, .neForceV0 14 7 10, .neForceV0 14 19 10, .neForceV0 14 30 10, .neForceU0 19 7 3, .neForceU0 30 1 8,
                                            .diagUnit 19 6, .diagUnit 30 6
                                          ]
                                          (.contra (.neContra 19 30 6))
                                        )
                                        (.block [
                                            .diagUnit 14 4
                                          ]
                                          (.shave true 16 4 false
                                            (.block [
                                                .neForceBoth1 16 14 4 10, .neForceU0 19 14 10, .neForceU0 30 14 10, .diagUnit 19 6, .diagUnit 30 6, .neForceU0 19 7 3
                                              ]
                                              (.contra (.neContra 19 30 6))
                                            )
                                            (.shave true 16 10 false
                                              (.block [
                                                  .neForceV0 16 1 10, .neForceV0 16 7 10, .neForceV0 16 19 10, .neForceV0 16 30 10, .neForceU0 19 7 3, .neForceU0 30 1 8,
                                                  .diagUnit 19 6, .diagUnit 30 6
                                                ]
                                                (.contra (.neContra 19 30 6))
                                              )
                                              (.block [
                                                  .diagUnit 16 2, .neForceU0 4 16 2, .diagUnit 4 9, .neForceV0 4 0 9, .diagUnit 0 10, .neForceU0 17 0 10,
                                                  .neForceU0 28 0 10, .neForceU0 28 1 8, .neForceU0 28 4 9, .diagUnit 17 5, .diagUnit 28 5
                                                ]
                                                (.contra (.neContra 17 28 5))
                                              )
                                            )
                                          )
                                        )
                                      )
                                    )
                                  )
                                )
                              )
                            )
                          )
                        )
                      )
                    )
                  )
                )
              )
            )
          )
        )
      )
    )
  )

private def k3ITree : Tree512 Nat :=
⟨
    ⟨
      ⟨7, 25, 29, 43, 60, 65, 83, 97⟩,
      ⟨100, 118, 130, 135, 144, 147, 165, 169⟩,
      ⟨182, 201, 205, 223, 227, 236, 241, 252⟩,
      ⟨263, 274, 288, 297, 299, 310, 321, 332⟩,
      ⟨335, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k3RemTree : Tree512 Nat :=
⟨
    ⟨
      ⟨0, 1, 2, 3, 4, 5, 6, 8⟩,
      ⟨9, 10, 11, 12, 13, 14, 15, 16⟩,
      ⟨17, 18, 19, 20, 21, 22, 23, 24⟩,
      ⟨26, 27, 28, 30, 31, 32, 33, 34⟩,
      ⟨35, 36, 37, 38, 39, 40, 41, 42⟩,
      ⟨44, 45, 46, 47, 48, 49, 50, 51⟩,
      ⟨52, 53, 54, 55, 56, 57, 58, 59⟩,
      ⟨61, 62, 63, 64, 66, 67, 68, 69⟩⟩,
    ⟨
      ⟨70, 71, 72, 73, 74, 75, 76, 77⟩,
      ⟨78, 79, 80, 81, 82, 84, 85, 86⟩,
      ⟨87, 88, 89, 90, 91, 92, 93, 94⟩,
      ⟨95, 96, 98, 99, 101, 102, 103, 104⟩,
      ⟨105, 106, 107, 108, 109, 110, 111, 112⟩,
      ⟨113, 114, 115, 116, 117, 119, 120, 121⟩,
      ⟨122, 123, 124, 125, 126, 127, 128, 129⟩,
      ⟨131, 132, 133, 134, 136, 137, 138, 139⟩⟩,
    ⟨
      ⟨140, 141, 142, 143, 145, 146, 148, 149⟩,
      ⟨150, 151, 152, 153, 154, 155, 156, 157⟩,
      ⟨158, 159, 160, 161, 162, 163, 164, 166⟩,
      ⟨167, 168, 170, 171, 172, 173, 174, 175⟩,
      ⟨176, 177, 178, 179, 180, 181, 183, 184⟩,
      ⟨185, 186, 187, 188, 189, 190, 191, 192⟩,
      ⟨193, 194, 195, 196, 197, 198, 199, 200⟩,
      ⟨202, 203, 204, 206, 207, 208, 209, 210⟩⟩,
    ⟨
      ⟨211, 212, 213, 214, 215, 216, 217, 218⟩,
      ⟨219, 220, 221, 222, 224, 225, 226, 228⟩,
      ⟨229, 230, 231, 232, 233, 234, 235, 237⟩,
      ⟨238, 239, 240, 242, 243, 244, 245, 246⟩,
      ⟨247, 248, 249, 250, 251, 253, 254, 255⟩,
      ⟨256, 257, 258, 259, 260, 261, 262, 264⟩,
      ⟨265, 266, 267, 268, 269, 270, 271, 272⟩,
      ⟨273, 275, 276, 277, 278, 279, 280, 281⟩⟩,
    ⟨
      ⟨282, 283, 284, 285, 286, 287, 289, 290⟩,
      ⟨291, 292, 293, 294, 295, 296, 298, 300⟩,
      ⟨301, 302, 303, 304, 305, 306, 307, 308⟩,
      ⟨309, 311, 312, 313, 314, 315, 316, 317⟩,
      ⟨318, 319, 320, 322, 323, 324, 325, 326⟩,
      ⟨327, 328, 329, 330, 331, 333, 334, 336⟩,
      ⟨337, 338, 339, 340, 341, 342, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k3InitMasks : Tree512 Nat :=
⟨
    ⟨
      ⟨8589934454, 8589934582, 8455716855, 8455716847, 8187281391, 8321498991, 8321499006, 8053063646⟩,
      ⟨7918845919, 7918845903, 8187281391, 8321499119, 8321499134, 7516192766, 8053063646, 8053063647⟩,
      ⟨8053063629, 8589934573, 7516192749, 7516192766, 7516192699, 8053063643, 8053063643, 8053063645⟩,
      ⟨7516192701, 7516192703, 3221225403, 6442450939, 6442450941, 6442450941, 3221225405, 3221225407⟩,
      ⟨4294967091, 8589934579, 6442450931, 6442450943, 6442450943, 4294967103, 4294967103, 4294967159⟩,
      ⟨6308233207, 6308233215, 6039797759, 4026531711, 4026531711, 8589934454, 8589934326, 8589934327⟩,
      ⟨8589930223, 8589930479, 8589930351, 8589934462, 8589934078, 8589934302, 8589934303, 8589934287⟩,
      ⟨8589934063, 8589934078, 8589934078, 8589934558, 8589934541, 8589934573, 8589934061, 8589934078⟩⟩,
    ⟨
      ⟨8589934011, 8589934555, 8589934555, 8589933533, 8589933565, 8589932989, 8589934015, 8589934523⟩,
      ⟨8589932539, 8589932539, 8589931517, 8589933565, 8589933501, 8589934387, 8589932531, 8589932531⟩,
      ⟨8589927423, 8589929471, 8589929279, 8589934399, 8589934455, 8589932279, 8589932279, 8589928191⟩,
      ⟨8589930495, 8589930367, 8589926271, 8589926143, 8589930223, 8589930479, 8589930351, 8589926271⟩,
      ⟨8589925887, 8589926111, 8589934303, 8589917903, 8589918191, 8589917679, 8589925887, 8589901311⟩,
      ⟨8589901791, 8589901791, 8589918159, 8589918191, 8589917679, 8589901247, 8589901791, 8589901791⟩,
      ⟨8589917151, 8589917183, 8589916607, 8589934015, 8589836223, 8589834239, 8589899775, 8589931519⟩,
      ⟨8589933503, 8589868991, 8589868863, 8589867007, 8589927423, 8589929471, 8589929279, 8589868863⟩⟩,
    ⟨
      ⟨8589860735, 8589858559, 8589932287, 8589928191, 8589930367, 8589860735, 8589663999, 8585477887⟩,
      ⟨8585473791, 8585605119, 8589799423, 8589795327, 8589925887, 8589663999, 8589672191, 8589655807⟩,
      ⟨8589787135, 8589786623, 8589794815, 8589377023, 8589639679, 8589639679, 8589656063, 8589393407⟩,
      ⟨8589409791, 8589377023, 8588853247, 8588868607, 8588868607, 8589392383, 8589409791, 8589311999⟩,
      ⟨8589834239, 8588851199, 8588882943, 8586787839, 8587312127, 8587247615, 8589867007, 8584689663⟩,
      ⟨8584684543, 8582589439, 8587832319, 8587771903, 8589860863, 8589858559, 8585737983, 8585733887⟩,
      ⟨8583507967, 8587702271, 8587632639, 8514428927, 8514166783, 8518369279, 8585478143, 8585609215⟩,
      ⟨8581406719, 8581537791, 8581275647, 8572878847, 8573009919, 8573009919, 8581406719, 8580988927⟩⟩,
    ⟨
      ⟨8581251071, 8589639679, 8572878847, 8573140991, 8572616703, 8581021695, 8555823103, 8556347391⟩,
      ⟨8555298815, 8572092415, 8572092415, 8572616703, 8555757567, 8556281855, 8555298815, 8586788863⟩,
      ⟨8587313151, 8587247615, 8489205759, 8489205759, 8484028415, 8584691711, 8582594559, 8587771903⟩,
      ⟨8522751999, 8522751999, 8518631423, 8583512063, 8587706367, 8587632639, 8514437119, 8514174975⟩,
      ⟨8384151551, 8451260415, 8182956031, 8321368063, 8312979455, 8044412927, 7918583807, 7901806591⟩,
      ⟨8170373119, 8304590847, 8312979455, 7507279871, 8044412927, 8052801535, 8036024319, 7498891263⟩,
      ⟨7507279871, 7482114047, 8019509247, 8018460671, 8035237887, 8572108799, 7498891263, 7515668479⟩,
      ⟨3187146751, 6407847935, 6441402367, 6439305215, 3218604031, 3218604031, 4194303999, 8489271295⟩⟩,
    ⟨
      ⟨6336544767, 6437208063, 6435110911, 4292870143, 4292870143, 4227858431, 6236930047, 6304038911⟩,
      ⟨6033375231, 4024303615, 4024303615, 8514437110, 8514437110, 8388607991, 8187281407, 8313110526⟩,
      ⟨8581545982, 8044675070, 7918845951, 7902068735, 8170504191, 8304721919, 8313110526, 7507804158⟩,
      ⟨8044675070, 8036286461, 8573157373, 7499415549, 7507804158, 7482638331, 8019509243, 8019509243⟩,
      ⟨8036286461, 8573157373, 7499415549, 3187671035, 8556380155, 6408896507, 6442450941, 6442450941⟩,
      ⟨3221225469, 3221225471, 4194303987, 8489271283, 6341787635, 6442450943, 4294967295, 4227858423⟩,
      ⟨8522825719, 6241124343, 6308233215, 6039797759, 4026531839, 4026531839, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩,
    ⟨
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩,
      ⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩⟩

private def k3Trace : SacTrace :=
  (.shave true 11 33 false
    (.block [
        .neForceV0 11 24 33, .neForceV0 11 27 33, .neForceV0 11 35 33, .neForceV0 11 36 33, .neForceV0 11 71 33, .neForceV0 11 74 33,
        .neForceV0 11 103 33, .neForceV0 11 120 33, .neForceV0 11 151 33, .neForceV0 11 154 33, .neForceV0 11 155 33, .neForceV0 11 162 33,
        .neForceV0 11 247 33, .neForceV0 11 250 33, .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31,
        .diagUnit 27 2, .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 154 250 20, .neForceU0 155 250 20, .neForceU0 162 250 20,
        .diagUnit 71 6, .diagUnit 154 15, .neForceU0 24 71 6, .neForceU0 103 154 15, .neForceU0 120 71 6, .diagUnit 103 9,
        .diagUnit 120 10, .neForceU0 74 120 10, .neForceU0 151 103 9, .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14,
        .diagUnit 162 11, .neForceU0 74 162 11, .neForceU0 151 155 14, .diagUnit 74 1, .diagUnit 151 19, .neForceU0 24 74 1,
        .neForceU0 247 151 19, .diagUnit 24 30, .diagUnit 247 30
      ]
      (.contra (.neContra 24 247 30))
    )
    (.shave true 12 33 false
      (.block [
          .neForceV0 12 17 33, .neForceV0 12 27 33, .neForceV0 12 35 33, .neForceV0 12 36 33, .neForceV0 12 71 33, .neForceV0 12 74 33,
          .neForceV0 12 100 33, .neForceV0 12 120 33, .neForceV0 12 155 33, .neForceV0 12 162 33, .neForceV0 12 250 33, .diagUnit 35 31,
          .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 250 20, .neForceU0 71 27 2,
          .neForceU0 155 250 20, .neForceU0 162 250 20, .diagUnit 71 6, .neForceU0 120 71 6, .diagUnit 120 10, .neForceU0 74 120 10,
          .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14, .diagUnit 162 11, .neForceU0 74 162 11, .neForceU0 100 155 14,
          .diagUnit 74 1, .diagUnit 100 4, .neForceU0 17 74 1, .neForceU0 17 100 4
        ]
        (.contra (.diagEmpty 17))
      )
      (.shave true 15 33 false
        (.block [
            .neForceV0 15 11 33, .neForceV0 15 27 33, .neForceV0 15 35 33, .neForceV0 15 36 33, .neForceV0 15 71 33, .neForceV0 15 88 33,
            .neForceV0 15 100 33, .neForceV0 15 120 33, .neForceV0 15 138 33, .neForceV0 15 155 33, .neForceV0 15 227 33, .neForceV0 15 250 33,
            .diagUnit 35 31, .diagUnit 36 31, .diagUnit 88 12, .neForceU0 27 36 31, .neForceU0 138 88 12, .neForceU0 250 35 31,
            .diagUnit 27 2, .diagUnit 138 17, .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 227 138 17,
            .diagUnit 71 6, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 120 71 6, .diagUnit 11 4, .diagUnit 120 10,
            .neForceU0 100 11 4, .neForceU0 155 120 10, .diagUnit 100 14, .diagUnit 155 14
          ]
          (.contra (.neContra 100 155 14))
        )
        (.shave true 17 33 false
          (.block [
              .neForceV0 17 27 33, .neForceV0 17 35 33, .neForceV0 17 36 33, .neForceV0 17 71 33, .neForceV0 17 88 33, .neForceV0 17 120 33,
              .neForceV0 17 138 33, .neForceV0 17 155 33, .neForceV0 17 227 33, .neForceV0 17 250 33, .diagUnit 35 31, .diagUnit 36 31,
              .diagUnit 88 12, .neForceU0 27 36 31, .neForceU0 138 88 12, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 138 17,
              .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 227 138 17, .diagUnit 71 6, .diagUnit 227 28,
              .neForceU0 11 227 28, .neForceU0 120 71 6, .diagUnit 11 4, .diagUnit 120 10, .neForceV0 11 100 4, .neForceV0 17 100 33,
              .neForceU0 155 120 10, .diagUnit 100 14, .diagUnit 155 14
            ]
            (.contra (.neContra 100 155 14))
          )
          (.shave true 24 33 false
            (.block [
                .neForceV0 24 11 33, .neForceV0 24 12 33, .neForceV0 24 35 33, .neForceV0 24 59 33, .neForceV0 24 88 33, .neForceV0 24 101 33,
                .neForceV0 24 103 33, .neForceV0 24 106 33, .neForceV0 24 138 33, .neForceV0 24 154 33, .neForceV0 24 227 33, .neForceV0 24 250 33,
                .diagUnit 35 31, .diagUnit 88 12, .neForceU0 138 88 12, .neForceU0 250 35 31, .diagUnit 138 17, .diagUnit 250 20,
                .neForceU0 154 250 20, .neForceU0 227 138 17, .diagUnit 154 15, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28,
                .neForceU0 103 154 15, .diagUnit 11 4, .diagUnit 12 0, .diagUnit 103 9, .neForceU0 59 12 0, .neForceU0 101 11 4,
                .neForceU0 101 103 9, .neForceU0 106 11 4, .diagUnit 59 5, .diagUnit 101 14, .neForceU0 106 59 5, .neForceU0 106 101 14
              ]
              (.contra (.diagEmpty 106))
            )
            (.shave true 27 33 false
              (.block [
                  .neForceV0 27 11 33, .neForceV0 27 12 33, .neForceV0 27 55 33, .neForceV0 27 59 33, .neForceV0 27 88 33, .neForceV0 27 91 33,
                  .neForceV0 27 137 33, .neForceV0 27 138 33, .neForceV0 27 139 33, .neForceV0 27 218 33, .neForceV0 27 227 33, .neForceV0 27 261 33,
                  .neForceV0 27 302 33, .diagUnit 88 12, .diagUnit 302 32, .neForceU0 137 88 12, .neForceU0 138 88 12, .neForceU0 261 302 32,
                  .diagUnit 138 17, .diagUnit 261 26, .neForceU0 218 261 26, .neForceU0 227 138 17, .diagUnit 218 22, .diagUnit 227 28,
                  .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 137 218 22, .diagUnit 11 4, .diagUnit 12 0, .diagUnit 137 17,
                  .neForceU0 55 11 4, .neForceU0 59 12 0, .neForceU0 139 137 17, .diagUnit 59 5, .diagUnit 139 13, .neForceU0 55 59 5,
                  .neForceU0 91 139 13, .diagUnit 55 8, .diagUnit 91 8
                ]
                (.contra (.neContra 55 91 8))
              )
              (.shave true 48 33 false
                (.block [
                    .neForceV0 48 27 33, .neForceV0 48 35 33, .neForceV0 48 36 33, .neForceV0 48 71 33, .neForceV0 48 74 33, .neForceV0 48 103 33,
                    .neForceV0 48 120 33, .neForceV0 48 151 33, .neForceV0 48 154 33, .neForceV0 48 155 33, .neForceV0 48 162 33, .neForceV0 48 247 33,
                    .neForceV0 48 250 33, .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2,
                    .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 154 250 20, .neForceU0 155 250 20, .neForceU0 162 250 20, .diagUnit 71 6,
                    .diagUnit 154 15, .neForceU0 24 71 6, .neForceU0 103 154 15, .neForceU0 120 71 6, .diagUnit 103 9, .diagUnit 120 10,
                    .neForceU0 74 120 10, .neForceU0 151 103 9, .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14, .diagUnit 162 11,
                    .neForceU0 74 162 11, .neForceU0 151 155 14, .diagUnit 74 1, .diagUnit 151 19, .neForceU0 24 74 1, .neForceU0 247 151 19,
                    .diagUnit 24 30, .diagUnit 247 30
                  ]
                  (.contra (.neContra 24 247 30))
                )
                (.shave true 49 33 false
                  (.block [
                      .neForceV0 49 27 33, .neForceV0 49 35 33, .neForceV0 49 36 33, .neForceV0 49 71 33, .neForceV0 49 74 33, .neForceV0 49 103 33,
                      .neForceV0 49 120 33, .neForceV0 49 151 33, .neForceV0 49 154 33, .neForceV0 49 155 33, .neForceV0 49 162 33, .neForceV0 49 247 33,
                      .neForceV0 49 250 33, .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2,
                      .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 154 250 20, .neForceU0 155 250 20, .neForceU0 162 250 20, .diagUnit 71 6,
                      .diagUnit 154 15, .neForceU0 24 71 6, .neForceU0 103 154 15, .neForceU0 120 71 6, .diagUnit 103 9, .diagUnit 120 10,
                      .neForceU0 74 120 10, .neForceU0 151 103 9, .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14, .diagUnit 162 11,
                      .neForceU0 74 162 11, .neForceU0 151 155 14, .diagUnit 74 1, .diagUnit 151 19, .neForceU0 24 74 1, .neForceU0 247 151 19,
                      .diagUnit 24 30, .diagUnit 247 30
                    ]
                    (.contra (.neContra 24 247 30))
                  )
                  (.shave true 55 33 false
                    (.block [
                        .neForceV0 55 27 33, .neForceV0 55 35 33, .neForceV0 55 36 33, .neForceV0 55 71 33, .neForceV0 55 88 33, .neForceV0 55 103 33,
                        .neForceV0 55 120 33, .neForceV0 55 138 33, .neForceV0 55 154 33, .neForceV0 55 155 33, .neForceV0 55 227 33, .neForceV0 55 250 33,
                        .diagUnit 35 31, .diagUnit 36 31, .diagUnit 88 12, .neForceU0 27 36 31, .neForceU0 138 88 12, .neForceU0 250 35 31,
                        .diagUnit 27 2, .diagUnit 138 17, .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 154 250 20, .neForceU0 155 250 20,
                        .neForceU0 227 138 17, .diagUnit 71 6, .diagUnit 154 15, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 103 154 15,
                        .neForceU0 120 71 6, .diagUnit 11 4, .diagUnit 103 9, .diagUnit 120 10, .neForceV0 11 101 4, .neForceV0 55 101 33,
                        .neForceU0 101 103 9, .neForceU0 155 120 10, .diagUnit 101 14, .diagUnit 155 14
                      ]
                      (.contra (.neContra 101 155 14))
                    )
                    (.shave true 56 33 false
                      (.block [
                          .neForceV0 56 59 33, .neForceV0 56 88 33, .neForceV0 56 91 33, .neForceV0 56 137 33, .neForceV0 56 138 33, .neForceV0 56 139 33,
                          .neForceV0 56 218 33, .neForceV0 56 227 33, .neForceV0 56 261 33, .neForceV0 56 302 33, .diagUnit 88 12, .diagUnit 302 32,
                          .neForceU0 137 88 12, .neForceU0 138 88 12, .neForceU0 261 302 32, .diagUnit 138 17, .diagUnit 261 26, .neForceU0 218 261 26,
                          .neForceU0 227 138 17, .diagUnit 218 22, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 137 218 22,
                          .diagUnit 11 4, .diagUnit 12 0, .diagUnit 137 17, .neForceV0 12 59 0, .neForceU0 55 11 4, .neForceU0 139 137 17,
                          .diagUnit 59 5, .diagUnit 139 13, .neForceU0 55 59 5, .neForceU0 91 139 13, .diagUnit 55 8, .diagUnit 91 8
                        ]
                        (.contra (.neContra 55 91 8))
                      )
                      (.shave true 59 33 false
                        (.block [
                            .neForceV0 59 11 33, .neForceV0 59 27 33, .neForceV0 59 35 33, .neForceV0 59 36 33, .neForceV0 59 71 33, .neForceV0 59 88 33,
                            .neForceV0 59 100 33, .neForceV0 59 120 33, .neForceV0 59 138 33, .neForceV0 59 155 33, .neForceV0 59 227 33, .neForceV0 59 250 33,
                            .diagUnit 35 31, .diagUnit 36 31, .diagUnit 88 12, .neForceU0 27 36 31, .neForceU0 138 88 12, .neForceU0 250 35 31,
                            .diagUnit 27 2, .diagUnit 138 17, .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 227 138 17,
                            .diagUnit 71 6, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 120 71 6, .diagUnit 11 4, .diagUnit 120 10,
                            .neForceU0 100 11 4, .neForceU0 155 120 10, .diagUnit 100 14, .diagUnit 155 14
                          ]
                          (.contra (.neContra 100 155 14))
                        )
                        (.shave true 71 33 false
                          (.block [
                              .neForceV0 71 11 33, .neForceV0 71 35 33, .neForceV0 71 59 33, .neForceV0 71 88 33, .neForceV0 71 101 33, .neForceV0 71 103 33,
                              .neForceV0 71 106 33, .neForceV0 71 138 33, .neForceV0 71 154 33, .neForceV0 71 227 33, .neForceV0 71 250 33, .diagUnit 35 31,
                              .diagUnit 88 12, .neForceU0 138 88 12, .neForceU0 250 35 31, .diagUnit 138 17, .diagUnit 250 20, .neForceU0 154 250 20,
                              .neForceU0 227 138 17, .diagUnit 154 15, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 103 154 15,
                              .diagUnit 11 4, .diagUnit 12 0, .diagUnit 103 9, .neForceU0 59 12 0, .neForceU0 101 11 4, .neForceU0 101 103 9,
                              .neForceU0 106 11 4, .diagUnit 59 5, .diagUnit 101 14, .neForceU0 106 59 5, .neForceU0 106 101 14
                            ]
                            (.contra (.diagEmpty 106))
                          )
                          (.shave true 74 33 false
                            (.block [
                                .neForceV0 74 88 33, .neForceV0 74 91 33, .neForceV0 74 137 33, .neForceV0 74 138 33, .neForceV0 74 139 33, .neForceV0 74 218 33,
                                .neForceV0 74 227 33, .neForceV0 74 261 33, .neForceV0 74 302 33, .diagUnit 88 12, .diagUnit 302 32, .neForceU0 137 88 12,
                                .neForceU0 138 88 12, .neForceU0 261 302 32, .diagUnit 138 17, .diagUnit 261 26, .neForceU0 218 261 26, .neForceU0 227 138 17,
                                .diagUnit 218 22, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 137 218 22, .diagUnit 11 4,
                                .diagUnit 12 0, .diagUnit 137 17, .neForceU0 55 11 4, .neForceU0 59 12 0, .neForceU0 139 137 17, .diagUnit 59 5,
                                .diagUnit 139 13, .neForceU0 55 59 5, .neForceU0 91 139 13, .diagUnit 55 8, .diagUnit 91 8
                              ]
                              (.contra (.neContra 55 91 8))
                            )
                            (.shave true 88 33 false
                              (.block [
                                  .neForceV0 88 71 33, .neForceV0 88 97 33, .neForceV0 88 119 33, .neForceV0 88 120 33, .neForceV0 88 130 33, .neForceV0 88 139 33,
                                  .neForceV0 88 141 33, .neForceV0 88 183 33, .neForceV0 88 218 33, .neForceV0 88 237 33, .neForceV0 88 261 33, .neForceV0 88 301 33,
                                  .neForceV0 88 302 33, .diagUnit 301 31, .diagUnit 302 32, .neForceU0 27 301 31, .neForceU0 261 302 32, .diagUnit 27 2,
                                  .diagUnit 261 26, .neForceU0 71 27 2, .neForceU0 218 261 26, .diagUnit 71 6, .diagUnit 218 22, .neForceU0 120 71 6,
                                  .neForceU0 183 218 22, .diagUnit 120 10, .diagUnit 183 17, .neForceU0 119 120 10, .neForceU0 139 183 17, .diagUnit 119 11,
                                  .diagUnit 139 13, .neForceU0 97 139 13, .neForceU0 130 119 11, .neForceU0 141 139 13, .diagUnit 130 8, .neForceU0 97 130 8,
                                  .neForceU0 141 130 8, .diagUnit 97 5, .diagUnit 141 18, .neForceU0 15 97 5, .neForceU0 237 141 18, .diagUnit 15 29,
                                  .diagUnit 237 29
                                ]
                                (.contra (.neContra 15 237 29))
                              )
                              (.block [
                                  .diagUnit 88 12, .neForceV0 88 138 12
                                ]
                                (.shave true 91 33 false
                                  (.block [
                                      .neForceV0 91 11 33, .neForceV0 91 36 33, .neForceV0 91 59 33, .neForceV0 91 71 33, .neForceV0 91 100 33, .neForceV0 91 112 33,
                                      .neForceV0 91 120 33, .neForceV0 91 138 33, .neForceV0 91 227 33, .diagUnit 36 31, .diagUnit 138 17, .neForceU0 27 36 31,
                                      .neForceU0 227 138 17, .diagUnit 27 2, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 71 27 2,
                                      .diagUnit 11 4, .diagUnit 12 0, .diagUnit 71 6, .neForceU0 59 12 0, .neForceU0 100 11 4, .neForceU0 120 71 6,
                                      .diagUnit 59 5, .diagUnit 100 14, .diagUnit 120 10, .neForceU0 112 59 5, .neForceU0 112 100 14, .neForceU0 112 120 10
                                    ]
                                    (.contra (.diagEmpty 112))
                                  )
                                  (.shave true 93 33 false
                                    (.block [
                                        .neForceV0 93 35 33, .neForceV0 93 36 33, .neForceV0 93 71 33, .neForceV0 93 103 33, .neForceV0 93 120 33, .neForceV0 93 151 33,
                                        .neForceV0 93 154 33, .neForceV0 93 155 33, .neForceV0 93 162 33, .neForceV0 93 247 33, .neForceV0 93 250 33, .diagUnit 35 31,
                                        .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 250 20, .neForceU0 71 27 2,
                                        .neForceU0 154 250 20, .neForceU0 155 250 20, .neForceU0 162 250 20, .diagUnit 71 6, .diagUnit 154 15, .neForceU0 24 71 6,
                                        .neForceU0 103 154 15, .neForceU0 120 71 6, .diagUnit 103 9, .diagUnit 120 10, .neForceU0 74 120 10, .neForceU0 151 103 9,
                                        .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14, .diagUnit 162 11, .neForceU0 74 162 11, .neForceU0 151 155 14,
                                        .diagUnit 74 1, .diagUnit 151 19, .neForceU0 24 74 1, .neForceU0 247 151 19, .diagUnit 24 30, .diagUnit 247 30
                                      ]
                                      (.contra (.neContra 24 247 30))
                                    )
                                    (.shave true 100 33 false
                                      (.block [
                                          .neForceV0 100 35 33, .neForceV0 100 36 33, .neForceV0 100 71 33, .neForceV0 100 80 33, .neForceV0 100 103 33, .neForceV0 100 120 33,
                                          .neForceV0 100 139 33, .neForceV0 100 154 33, .neForceV0 100 162 33, .neForceV0 100 183 33, .neForceV0 100 218 33, .neForceV0 100 250 33,
                                          .neForceV0 100 261 33, .neForceV0 100 302 33, .diagUnit 35 31, .diagUnit 36 31, .diagUnit 302 32, .neForceU0 27 36 31,
                                          .neForceU0 250 35 31, .neForceU0 261 302 32, .diagUnit 27 2, .diagUnit 250 20, .diagUnit 261 26, .neForceU0 71 27 2,
                                          .neForceU0 154 250 20, .neForceU0 162 250 20, .neForceU0 218 261 26, .diagUnit 71 6, .diagUnit 154 15, .diagUnit 218 22,
                                          .neForceU0 103 154 15, .neForceU0 120 71 6, .neForceU0 183 218 22, .diagUnit 103 9, .diagUnit 120 10, .diagUnit 183 17,
                                          .neForceU0 56 103 9, .neForceU0 80 120 10, .neForceU0 139 183 17, .neForceU0 162 120 10, .diagUnit 56 4, .diagUnit 139 13,
                                          .diagUnit 162 11, .neForceU0 48 56 4, .neForceU0 80 162 11, .neForceU0 91 139 13, .diagUnit 80 12, .diagUnit 91 8,
                                          .neForceU0 48 80 12, .neForceU0 48 91 8
                                        ]
                                        (.contra (.diagEmpty 48))
                                      )
                                      (.shave true 101 33 false
                                        (.block [
                                            .neForceV0 101 35 33, .neForceV0 101 36 33, .neForceV0 101 71 33, .neForceV0 101 80 33, .neForceV0 101 120 33, .neForceV0 101 162 33,
                                            .neForceV0 101 250 33, .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2,
                                            .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 162 250 20, .diagUnit 71 6, .neForceU0 120 71 6, .diagUnit 120 10,
                                            .neForceU0 74 120 10, .neForceU0 80 120 10, .neForceU0 162 120 10, .diagUnit 162 11, .neForceU0 74 162 11, .neForceU0 80 162 11,
                                            .diagUnit 74 1, .diagUnit 80 12, .neForceU0 17 74 1, .neForceU0 49 80 12, .diagUnit 17 4, .diagUnit 49 4
                                          ]
                                          (.contra (.neContra 17 49 4))
                                        )
                                        (.shave true 103 33 false
                                          (.block [
                                              .neForceV0 103 36 33, .neForceV0 103 71 33, .neForceV0 103 100 33, .neForceV0 103 112 33, .neForceV0 103 120 33, .neForceV0 103 138 33,
                                              .neForceV0 103 227 33, .diagUnit 36 31, .diagUnit 138 17, .neForceU0 27 36 31, .neForceU0 227 138 17, .diagUnit 27 2,
                                              .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 71 27 2, .diagUnit 11 4, .diagUnit 12 0,
                                              .diagUnit 71 6, .neForceU0 59 12 0, .neForceU0 100 11 4, .neForceU0 120 71 6, .diagUnit 59 5, .diagUnit 100 14,
                                              .diagUnit 120 10, .neForceV0 59 112 5, .neForceU0 112 100 14, .neForceU0 112 120 10
                                            ]
                                            (.contra (.diagEmpty 112))
                                          )
                                          (.shave true 106 33 false
                                            (.block [
                                                .neForceV0 106 35 33, .neForceV0 106 36 33, .neForceV0 106 71 33, .neForceV0 106 80 33, .neForceV0 106 120 33, .neForceV0 106 138 33,
                                                .neForceV0 106 162 33, .neForceV0 106 227 33, .neForceV0 106 250 33, .diagUnit 35 31, .diagUnit 36 31, .diagUnit 138 17,
                                                .neForceU0 27 36 31, .neForceU0 227 138 17, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 227 28, .diagUnit 250 20,
                                                .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 71 27 2, .neForceU0 162 250 20, .diagUnit 11 4, .diagUnit 12 0,
                                                .diagUnit 71 6, .neForceV0 11 93 4, .neForceU0 59 12 0, .neForceU0 93 11 4, .neForceU0 100 11 4, .neForceV0 106 93 33,
                                                .neForceU0 120 71 6, .diagUnit 59 5, .diagUnit 93 12, .diagUnit 100 14, .diagUnit 120 10, .neForceV0 59 112 5,
                                                .neForceU0 80 93 12, .neForceU0 80 120 10, .neForceV0 100 112 14, .neForceU0 112 120 10, .neForceU0 162 120 10, .diagUnit 80 11,
                                                .diagUnit 112 33, .diagUnit 162 11, .neForceU0 80 112 33
                                              ]
                                              (.contra (.neContra 80 162 11))
                                            )
                                            (.shave true 112 33 false
                                              (.block [
                                                  .neForceV0 112 88 33, .neForceV0 112 137 33, .neForceV0 112 138 33, .neForceV0 112 139 33, .neForceV0 112 218 33, .neForceV0 112 227 33,
                                                  .neForceV0 112 261 33, .neForceV0 112 302 33, .diagUnit 138 17, .diagUnit 302 32, .neForceU0 137 88 12, .neForceU0 227 138 17,
                                                  .neForceU0 261 302 32, .diagUnit 227 28, .diagUnit 261 26, .neForceU0 11 227 28, .neForceU0 12 227 28, .neForceU0 218 261 26,
                                                  .diagUnit 11 4, .diagUnit 12 0, .diagUnit 218 22, .neForceU0 55 11 4, .neForceU0 59 12 0, .neForceU0 137 218 22,
                                                  .diagUnit 59 5, .diagUnit 137 17, .neForceU0 55 59 5, .neForceU0 139 137 17, .diagUnit 55 8, .diagUnit 139 13,
                                                  .neForceU0 91 55 8, .neForceU0 91 139 13
                                                ]
                                                (.contra (.diagEmpty 91))
                                              )
                                              (.shave true 120 33 false
                                                (.block [
                                                    .neForceV0 120 35 33, .neForceV0 120 138 33, .neForceV0 120 154 33, .neForceV0 120 227 33, .neForceV0 120 250 33, .diagUnit 35 31,
                                                    .diagUnit 138 17, .neForceU0 227 138 17, .neForceU0 250 35 31, .diagUnit 227 28, .diagUnit 250 20, .neForceU0 11 227 28,
                                                    .neForceU0 12 227 28, .neForceU0 154 250 20, .diagUnit 11 4, .diagUnit 12 0, .diagUnit 154 15, .neForceU0 59 12 0,
                                                    .neForceU0 101 11 4, .neForceU0 103 154 15, .neForceU0 106 11 4, .diagUnit 59 5, .diagUnit 103 9, .neForceU0 101 103 9,
                                                    .neForceU0 106 59 5, .diagUnit 101 14, .diagUnit 106 14
                                                  ]
                                                  (.contra (.neContra 101 106 14))
                                                )
                                                (.shave true 125 33 false
                                                  (.block [
                                                      .neForceV0 125 35 33, .neForceV0 125 36 33, .neForceV0 125 227 33, .neForceV0 125 250 33, .diagUnit 35 31, .diagUnit 36 31,
                                                      .neForceU0 27 36 31, .neForceV0 125 138 33, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 138 17, .diagUnit 250 20,
                                                      .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 227 138 17, .diagUnit 71 6, .diagUnit 227 28, .neForceU0 11 227 28,
                                                      .neForceU0 120 71 6, .diagUnit 11 4, .diagUnit 120 10, .neForceU0 100 11 4, .neForceV0 120 155 10, .neForceV0 125 155 33,
                                                      .diagUnit 100 14, .diagUnit 155 14
                                                    ]
                                                    (.contra (.neContra 100 155 14))
                                                  )
                                                  (.shave true 137 33 false
                                                    (.block [
                                                        .neForceV0 137 35 33, .neForceV0 137 36 33, .neForceV0 137 120 33, .neForceV0 137 155 33, .neForceV0 137 162 33, .neForceV0 137 250 33,
                                                        .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31, .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 250 20,
                                                        .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 162 250 20, .diagUnit 71 6, .neForceU0 120 71 6, .diagUnit 120 10,
                                                        .neForceU0 74 120 10, .neForceU0 155 120 10, .neForceU0 162 120 10, .diagUnit 155 14, .diagUnit 162 11, .neForceU0 74 162 11,
                                                        .neForceU0 100 155 14, .diagUnit 74 1, .diagUnit 100 4, .neForceU0 17 74 1, .neForceU0 17 100 4
                                                      ]
                                                      (.contra (.diagEmpty 17))
                                                    )
                                                    (.block [
                                                        .neForceU0 137 88 12
                                                      ]
                                                      (.shave true 138 33 false
                                                        (.block [
                                                            .neForceV0 138 35 33, .neForceV0 138 36 33, .neForceV0 138 120 33, .neForceV0 138 155 33, .neForceV0 138 218 33, .neForceV0 138 250 33,
                                                            .neForceV0 138 261 33, .neForceV0 138 302 33, .diagUnit 35 31, .diagUnit 36 31, .diagUnit 302 32, .neForceU0 27 36 31,
                                                            .neForceU0 250 35 31, .neForceU0 261 302 32, .diagUnit 27 2, .diagUnit 250 20, .diagUnit 261 26, .neForceU0 71 27 2,
                                                            .neForceU0 155 250 20, .neForceU0 218 261 26, .diagUnit 71 6, .diagUnit 218 22, .neForceU0 120 71 6, .neForceU0 137 218 22,
                                                            .diagUnit 120 10, .diagUnit 137 17, .neForceV0 137 227 17, .neForceV0 138 227 33, .neForceU0 155 120 10, .diagUnit 155 14,
                                                            .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 100 155 14, .diagUnit 11 4, .diagUnit 100 4
                                                          ]
                                                          (.contra (.neContra 11 100 4))
                                                        )
                                                        (.block [
                                                            .diagUnit 138 17, .neForceU0 138 88 12, .neForceV0 138 227 17
                                                          ]
                                                          (.shave true 155 33 false
                                                            (.block [
                                                                .neForceV0 155 36 33, .neForceV0 155 227 33, .diagUnit 36 31, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28,
                                                                .neForceU0 27 36 31, .diagUnit 11 4, .diagUnit 12 0, .diagUnit 27 2, .neForceU0 59 12 0, .neForceU0 71 27 2,
                                                                .neForceU0 100 11 4, .diagUnit 59 5, .diagUnit 71 6, .diagUnit 100 14, .neForceU0 112 59 5, .neForceU0 112 100 14,
                                                                .neForceU0 120 71 6, .diagUnit 112 10, .diagUnit 120 10
                                                              ]
                                                              (.contra (.neContra 112 120 10))
                                                            )
                                                            (.shave true 162 33 false
                                                              (.block [
                                                                  .neForceV0 162 36 33, .neForceV0 162 227 33, .diagUnit 36 31, .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28,
                                                                  .neForceU0 27 36 31, .diagUnit 11 4, .diagUnit 12 0, .diagUnit 27 2, .neForceU0 59 12 0, .neForceU0 71 27 2,
                                                                  .neForceU0 100 11 4, .diagUnit 59 5, .diagUnit 71 6, .diagUnit 100 14, .neForceU0 112 59 5, .neForceU0 112 100 14,
                                                                  .neForceU0 120 71 6, .diagUnit 112 10, .diagUnit 120 10
                                                                ]
                                                                (.contra (.neContra 112 120 10))
                                                              )
                                                              (.shave true 227 33 false
                                                                (.block [
                                                                    .neForceV0 227 35 33, .neForceV0 227 36 33, .neForceV0 227 250 33, .diagUnit 35 31, .diagUnit 36 31, .neForceU0 27 36 31,
                                                                    .neForceU0 250 35 31, .diagUnit 27 2, .diagUnit 250 20, .neForceU0 71 27 2, .neForceU0 155 250 20, .neForceU0 162 250 20,
                                                                    .diagUnit 71 6, .neForceU0 120 71 6, .diagUnit 120 10, .neForceU0 74 120 10, .neForceU0 155 120 10, .neForceU0 162 120 10,
                                                                    .diagUnit 155 14, .diagUnit 162 11, .neForceU0 74 162 11, .neForceU0 100 155 14, .diagUnit 74 1, .diagUnit 100 4,
                                                                    .neForceU0 17 74 1, .neForceU0 17 100 4
                                                                  ]
                                                                  (.contra (.diagEmpty 17))
                                                                )
                                                                (.block [
                                                                    .diagUnit 227 28, .neForceU0 11 227 28, .neForceU0 12 227 28, .diagUnit 11 4, .diagUnit 12 0, .neForceU0 59 12 0,
                                                                    .neForceU0 93 11 4, .neForceU0 100 11 4, .diagUnit 59 5, .diagUnit 93 12, .diagUnit 100 14, .neForceU0 112 59 5,
                                                                    .neForceU0 112 100 14, .neForceU0 125 93 12, .diagUnit 112 10, .diagUnit 125 10
                                                                  ]
                                                                  (.contra (.neContra 112 125 10))
                                                                )
                                                              )
                                                            )
                                                          )
                                                        )
                                                      )
                                                    )
                                                  )
                                                )
                                              )
                                            )
                                          )
                                        )
                                      )
                                    )
                                  )
                                )
                              )
                            )
                          )
                        )
                      )
                    )
                  )
                )
              )
            )
          )
        )
      )
    )
  )

private theorem k2_I_bounds :
    allLt 10 (fun a => decide (get512 k2ITree a < 49)) = true := by
  decide

private theorem k2_rem_bounds :
    allLt 39 (fun wi => decide (get512 k2RemTree wi < 49)) = true := by
  decide

private theorem k2_I_indep :
    allLt 10 (fun a => allLt a (fun b =>
      c7Pow2NonAdjNat (get512 k2ITree a) (get512 k2ITree b))) = true := by
  decide

private theorem k2_checkInit_ok :
    checkInit 39 10 k2InitMasks
      (fun wi a => c7Pow2NonAdjNat (get512 k2RemTree wi) (get512 k2ITree a)) = true := by
  decide

private theorem k2_verifyTrace_ok :
    verifyTrace 11 39
      (fun wi wj => c7Pow2NonAdjNat (get512 k2RemTree wi) (get512 k2RemTree wj))
      (initState k2InitMasks) k2Trace = true := by
  decide

private theorem k2_fin49_rank_ge_twelve {F : Type*} [Field F]
    (M : Matrix (Fin 49) (Fin 49) F)
    (hM : IsFittingMatrix
      (pullGraph fin49EquivProd7 (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7)) M) :
    12 ≤ M.rank := by
  by_contra hlt
  have hr : M.rank ≤ 11 := by omega
  have hI_b : ∀ a : Fin 10, get512 k2ITree a.val < 49 := fun a =>
    decide_eq_true_eq.mp (allLt_iff.mp k2_I_bounds a.val a.isLt)
  have hrem_b : ∀ wi : Fin 39, get512 k2RemTree wi.val < 49 := fun wi =>
    decide_eq_true_eq.mp (allLt_iff.mp k2_rem_bounds wi.val wi.isLt)
  let I : Fin 10 → Fin 49 := fun a => ⟨get512 k2ITree a.val, hI_b a⟩
  let rem : Fin 39 → Fin 49 := fun wi => ⟨get512 k2RemTree wi.val, hrem_b wi⟩
  have hI_pair : ∀ a b : Fin 10, a < b →
      I a ≠ I b ∧
        ¬ (pullGraph fin49EquivProd7 (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7)).Adj
          (I a) (I b) := by
    intro a b hab
    have h1 := allLt_iff.mp k2_I_indep b.val b.isLt
    have h2 := allLt_iff.mp h1 a.val hab
    have hs := c7Pow2NonAdjNat_sound (x := I b) (y := I a) h2
    exact ⟨hs.1.symm, fun hadj => hs.2 hadj.symm⟩
  have hI_inj : Function.Injective I := by
    intro a b hab
    rcases lt_trichotomy a b with hlt' | rfl | hgt
    · exact absurd hab (hI_pair a b hlt').1
    · rfl
    · exact absurd hab.symm (hI_pair b a hgt).1
  have hI_indep : ∀ a b : Fin 10, a ≠ b →
      ¬ (pullGraph fin49EquivProd7 (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7)).Adj
        (I a) (I b) := by
    intro a b hab
    rcases lt_or_gt_of_ne hab with hlt' | hgt
    · exact (hI_pair a b hlt').2
    · exact fun hadj => (hI_pair b a hgt).2 hadj.symm
  exact sac_refutation_sound (hmr := by decide) (hnrem := by decide) hM hr I hI_inj hI_indep rem
    (fun wi wj => c7Pow2NonAdjNat (get512 k2RemTree wi) (get512 k2RemTree wj))
    (fun wi wj h => c7Pow2NonAdjNat_sound (x := rem wi) (y := rem wj) h)
    (fun wi a => c7Pow2NonAdjNat (get512 k2RemTree wi) (get512 k2ITree a))
    (fun wi a h => c7Pow2NonAdjNat_sound (x := rem wi) (y := I a) h)
    k2InitMasks k2_checkInit_ok k2Trace k2_verifyTrace_ok

/-- Universal Haemers minrank lower bound on `(cycleGraph 7) ⊠ (cycleGraph 7)`:
every fitting matrix over any field `F` has rank at least `12`. -/
theorem haemers_minrank_c7_sq_ge_twelve {F : Type*} [Field F]
    (M : Matrix (Fin 7 × Fin 7) (Fin 7 × Fin 7) F)
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7) M) :
    12 ≤ M.rank :=
  rank_ge_of_iso (pullGraphIso fin49EquivProd7 _) hM k2_fin49_rank_ge_twelve

/-- Universal Haemers minrank lower bound on `strongPowPi (cycleGraph 7) 2`:
every fitting matrix over any field `F` has rank at least `12`. -/
theorem haemers_minrank_c7_pow2_ge_twelve {F : Type*} [Field F]
    (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    12 ≤ M.rank :=
  rank_ge_of_iso (strongPowPi2IsoProd (SimpleGraph.cycleGraph 7)).symm hM
    haemers_minrank_c7_sq_ge_twelve

/-- Universal Haemers minrank lower bound on `strongPow (cycleGraph 7) 2`:
every fitting matrix over any field `F` has rank at least `12`. -/
theorem haemers_minrank_c7_strongPow2_ge_twelve {F : Type*} [Field F]
    (M : Matrix (StrongPowV (Fin 7) 2) (StrongPowV (Fin 7) 2) F)
    (hM : IsFittingMatrix (strongPow (SimpleGraph.cycleGraph 7) 2) M) :
    12 ≤ M.rank :=
  rank_ge_of_iso (strongPowEquivPi (SimpleGraph.cycleGraph 7) 2).symm hM
    haemers_minrank_c7_pow2_ge_twelve

/-- Universal Haemers minrank lower bound on `C7 ⊠ C7` (`ZMod 7`): `12 ≤ M.rank`. -/
theorem haemers_minrank_c7_zmod_sq_ge_twelve {F : Type*} [Field F]
    (M : Matrix (ZMod 7 × ZMod 7) (ZMod 7 × ZMod 7) F)
    (hM : IsFittingMatrix (C7 ⊠ C7) M) :
    12 ≤ M.rank :=
  rank_ge_of_iso (strongProdCongr c7IsoCycleGraph c7IsoCycleGraph).symm hM
    haemers_minrank_c7_sq_ge_twelve

/-- Universal Haemers minrank lower bound on `strongPow C7 2` (`ZMod 7`): `12 ≤ M.rank`. -/
theorem haemers_minrank_c7_zmod_strongPow2_ge_twelve {F : Type*} [Field F]
    (M : Matrix (StrongPowV (ZMod 7) 2) (StrongPowV (ZMod 7) 2) F)
    (hM : IsFittingMatrix (strongPow C7 2) M) :
    12 ≤ M.rank :=
  rank_ge_of_iso (strongPowCongr c7IsoCycleGraph 2).symm hM
    haemers_minrank_c7_strongPow2_ge_twelve

/-- Every fitting matrix of `C₇^⊠2` over any field `F` strictly exceeds `ϑ(C₇)²`. -/
theorem haemers_c7_pow2_exceeds_lovasz {F : Type*} [Field F]
    (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    lovaszThetaC7 ^ 2 < (M.rank : ℝ) := by
  have h12 : (12 : ℝ) ≤ (M.rank : ℝ) := by
    exact_mod_cast haemers_minrank_c7_pow2_ge_twelve M hM
  have hlt : lovaszThetaC7 < (3317667207395 : ℝ) / 1000000000000 :=
    lovaszThetaC7_lt_rational
  have hpos : 0 ≤ lovaszThetaC7 := by
    linarith [lovaszThetaC7_gt_three]
  have hsq : lovaszThetaC7 ^ 2 < ((3317667207395 : ℝ) / 1000000000000) ^ 2 := by
    nlinarith
  have hnum : ((3317667207395 : ℝ) / 1000000000000) ^ 2 < (12 : ℝ) := by
    norm_num
  exact hsq.trans (hnum.trans_le h12)

private theorem k3_I_bounds :
    allLt 33 (fun a => decide (get512 k3ITree a < 343)) = true := by
  decide

set_option maxRecDepth 8192 in
private theorem k3_rem_bounds :
    allLt 310 (fun wi => decide (get512 k3RemTree wi < 343)) = true := by
  decide

private theorem k3_I_indep :
    allLt 33 (fun a => allLt a (fun b =>
      c7Pow3NonAdjNat (get512 k3ITree a) (get512 k3ITree b))) = true := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
private theorem k3_checkInit_ok :
    checkInit 310 33 k3InitMasks
      (fun wi a => c7Pow3NonAdjNat (get512 k3RemTree wi) (get512 k3ITree a)) = true := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
private theorem k3_verifyTrace_ok :
    verifyTrace 34 310
      (fun wi wj => c7Pow3NonAdjNat (get512 k3RemTree wi) (get512 k3RemTree wj))
      (initState k3InitMasks) k3Trace = true := by
  decide

private theorem k3_fin343_rank_ge_thirtyfive {F : Type*} [Field F]
    (M : Matrix (Fin 343) (Fin 343) F)
    (hM : IsFittingMatrix
      (pullGraph fin343EquivPi3 (strongPowPi (SimpleGraph.cycleGraph 7) 3)) M) :
    35 ≤ M.rank := by
  by_contra hlt
  have hr : M.rank ≤ 34 := by omega
  have hI_b : ∀ a : Fin 33, get512 k3ITree a.val < 343 := fun a =>
    decide_eq_true_eq.mp (allLt_iff.mp k3_I_bounds a.val a.isLt)
  have hrem_b : ∀ wi : Fin 310, get512 k3RemTree wi.val < 343 := fun wi =>
    decide_eq_true_eq.mp (allLt_iff.mp k3_rem_bounds wi.val wi.isLt)
  let I : Fin 33 → Fin 343 := fun a => ⟨get512 k3ITree a.val, hI_b a⟩
  let rem : Fin 310 → Fin 343 := fun wi => ⟨get512 k3RemTree wi.val, hrem_b wi⟩
  have hI_pair : ∀ a b : Fin 33, a < b →
      I a ≠ I b ∧
        ¬ (pullGraph fin343EquivPi3 (strongPowPi (SimpleGraph.cycleGraph 7) 3)).Adj
          (I a) (I b) := by
    intro a b hab
    have h1 := allLt_iff.mp k3_I_indep b.val b.isLt
    have h2 := allLt_iff.mp h1 a.val hab
    have hs := c7Pow3NonAdjNat_sound (x := I b) (y := I a) h2
    exact ⟨hs.1.symm, fun hadj => hs.2 hadj.symm⟩
  have hI_inj : Function.Injective I := by
    intro a b hab
    rcases lt_trichotomy a b with hlt' | rfl | hgt
    · exact absurd hab (hI_pair a b hlt').1
    · rfl
    · exact absurd hab.symm (hI_pair b a hgt).1
  have hI_indep : ∀ a b : Fin 33, a ≠ b →
      ¬ (pullGraph fin343EquivPi3 (strongPowPi (SimpleGraph.cycleGraph 7) 3)).Adj
        (I a) (I b) := by
    intro a b hab
    rcases lt_or_gt_of_ne hab with hlt' | hgt
    · exact (hI_pair a b hlt').2
    · exact fun hadj => (hI_pair b a hgt).2 hadj.symm
  exact sac_refutation_sound (hmr := by decide) (hnrem := by decide) hM hr I hI_inj hI_indep rem
    (fun wi wj => c7Pow3NonAdjNat (get512 k3RemTree wi) (get512 k3RemTree wj))
    (fun wi wj h => c7Pow3NonAdjNat_sound (x := rem wi) (y := rem wj) h)
    (fun wi a => c7Pow3NonAdjNat (get512 k3RemTree wi) (get512 k3ITree a))
    (fun wi a h => c7Pow3NonAdjNat_sound (x := rem wi) (y := I a) h)
    k3InitMasks k3_checkInit_ok k3Trace k3_verifyTrace_ok

/-- Universal Haemers minrank lower bound on `strongPowPi (cycleGraph 7) 3`:
every fitting matrix over any field `F` has rank at least `35`. -/
theorem haemers_minrank_c7_pow3_ge_thirtyfive {F : Type*} [Field F]
    (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  rank_ge_of_iso (pullGraphIso fin343EquivPi3 _) hM k3_fin343_rank_ge_thirtyfive

/-- Universal Haemers minrank lower bound on `strongPow (cycleGraph 7) 3`:
every fitting matrix over any field `F` has rank at least `35`. -/
theorem haemers_minrank_c7_strongPow3_ge_thirtyfive {F : Type*} [Field F]
    (M : Matrix (StrongPowV (Fin 7) 3) (StrongPowV (Fin 7) 3) F)
    (hM : IsFittingMatrix (strongPow (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  rank_ge_of_iso (strongPowEquivPi (SimpleGraph.cycleGraph 7) 3).symm hM
    haemers_minrank_c7_pow3_ge_thirtyfive

/-- Universal Haemers minrank lower bound on `strongPow C7 3` (`ZMod 7`): `35 ≤ M.rank`. -/
theorem haemers_minrank_c7_zmod_strongPow3_ge_thirtyfive {F : Type*} [Field F]
    (M : Matrix (StrongPowV (ZMod 7) 3) (StrongPowV (ZMod 7) 3) F)
    (hM : IsFittingMatrix (strongPow C7 3) M) :
    35 ≤ M.rank :=
  rank_ge_of_iso (strongPowCongr c7IsoCycleGraph 3).symm hM
    haemers_minrank_c7_strongPow3_ge_thirtyfive

end ShannonC7

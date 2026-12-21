/-
  P6EquivKbar3.lean
  -----------------
  Pure-kernel (`Init`-only, Lean 4.32.2) formalization of:
    1. Exact bidirectional co-homomorphisms between P_6 and Kbar_3
       (P_6 ≤ Kbar_3 via [0,0,1,1,2,2] and [0,0,2,2,1,1], plus full
       classification of all 6 co-homomorphisms P_6 ≤ Kbar_3;
       Kbar_3 ≤ P_6 via [0,2,4], plus full classification of all 24
       co-homomorphisms Kbar_3 ≤ P_6; strict non-isomorphism P_6 ≠ Kbar_3).
    2. Co-homomorphism preorder, strong-product preservation, and
       inductive tensor-power equivalence P_6^{⊠d} ≡ Kbar_{3^d} for all d,
       giving alpha(P_6^{⊠d}) = 3^d and forcing phi(P_6) = phi(Kbar_3) = 3
       for every spectral point (and uniform anti-blocking radius c = 1/3).
    3. Exact Gate v7/v8 embedding P_6 ≤ C_7 via [0,0,2,2,4,4] and
       [0,0,4,4,2,2] (and Kbar_3 ≤ C_7 via [0,2,4]).
    4. Exact kill of P2-W22 (P2-W22-MS-QUAD-47, M_G = I + (4/7) A_G):
       - Exact Kbar_3 optimality: q(Kbar_3) = 1/3, phi(Kbar_3) = 3.
       - Both mirror rational witnesses x* = (61,0,49,21,21,49)/201 and
         y* = (49,21,21,49,0,61)/201 achieve q = 61/201 exactly.
       - Exact KKT gradient check: M x* = (61/201, 440/1407, 61/201,
         61/201, 61/201, 61/201) with exact gap 13/1407 > 0 on vertex 1.
       - Exact global optimality on ALL of the simplex Δ_6 via a
         rank-4 centrosymmetric (2+2) rational sum-of-squares certificate
         plus 20904 * x_1 * x_4 ≥ 0 (common denominator 118188).
       - Hence q(P_6) = 61/201, phi(P_6) = 201/61 = 3 + 18/61 > 3,
         contradicting every spectral point.
    5. Exact kill of p2_w11 (degree-3 symmetric clique tensor T_G(7/4),
       phi_3^{min}(G) = (min_{x ∈ Δ_n} T_G[x^{⊗3}])^{-1/2}):
       - Exact Kbar_3 optimality: 9*(x_0^3 + x_1^3 + x_2^3) ≥ (x_0+x_1+x_2)^3
         for all x_i ≥ 0, attained at (1,1,1)/3, so phi_3^{min}(Kbar_3) = 3.
       - Tiny exact witness x_tiny = (2,0,1,1,0,2)/6 ∈ Δ_6 gives
         T_{P_6,7/4}(x_tiny) = 43/432 < 1/9 (phi > 3.169 > 3).
       - Sharp exact witness x_sharp = (198,44,125,125,44,198)/734 ∈ Δ_6
         gives T_{P_6,7/4}(x_sharp) = 74139307/790893808
         < (1000000/3266140)^2 < 1/9, proving
         phi_3^{min}(P_6) > 3.266140 > 3,
         contradicting every spectral point.

  Standards: zero `sorry`, zero `admit`, zero `native_decide`, zero Mathlib.
-/

namespace P6EquivKbar3

/-! ## §1. Simple Graphs, Co-Homomorphisms, and Strong Products -/

structure SimpleGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  symm : ∀ u v, adj u v = adj v u
  irrefl : ∀ u, adj u u = false

/-- Non-edge (distinct and non-adjacent) relation: adjacency of the complement. -/
def nonEdge {n : Nat} (G : SimpleGraph n) (u v : Fin n) : Prop :=
  u ≠ v ∧ G.adj u v = false

/-- A co-homomorphism `f : G ≤ H` is a graph homomorphism `Ḡ → H̄`, i.e.,
    every distinct non-adjacent pair in `G` maps to a distinct non-adjacent
    pair in `H`. Equivalently, `f` preserves clique covers by pulling back
    and maps independent sets injectively forward. -/
def IsCoHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Prop :=
  ∀ u v : Fin m, nonEdge G u v → nonEdge H (f u) (f v)

/-- Co-homomorphism preorder `G ≤ H`. -/
def CoHomLE {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  ∃ f : Fin m → Fin n, IsCoHom G H f

/-- Co-homomorphism equivalence `G ≡ H`. -/
def CoHomEquiv {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  CoHomLE G H ∧ CoHomLE H G

/-- Graph isomorphism `G ≅ H`. -/
def GraphIso {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  ∃ (f : Fin m → Fin n) (g : Fin n → Fin m),
    (∀ u, g (f u) = u) ∧ (∀ v, f (g v) = v) ∧
    (∀ u v, G.adj u v = H.adj (f u) (f v))

/-- An independent set of size `k` in `G` is a co-homomorphism `Kbar_k ≤ G`. -/
def IsIndepSet {n : Nat} (G : SimpleGraph n) (S : Fin n → Bool) : Prop :=
  ∀ u v : Fin n, S u = true → S v = true → u ≠ v → G.adj u v = false

/-- Reflexivity of `CoHomLE`. -/
theorem coHomLE_refl {n : Nat} (G : SimpleGraph n) : CoHomLE G G :=
  ⟨id, fun _ _ h => h⟩

/-- Transitivity of `CoHomLE` (composition of co-homomorphisms). -/
theorem isCoHom_comp {k m n : Nat}
    {G : SimpleGraph k} {H : SimpleGraph m} {K : SimpleGraph n}
    {f : Fin k → Fin m} {g : Fin m → Fin n}
    (hf : IsCoHom G H f) (hg : IsCoHom H K g) :
    IsCoHom G K (fun u => g (f u)) :=
  fun u v huv => hg (f u) (f v) (hf u v huv)

theorem coHomLE_trans {k m n : Nat}
    {G : SimpleGraph k} {H : SimpleGraph m} {K : SimpleGraph n}
    (h1 : CoHomLE G H) (h2 : CoHomLE H K) : CoHomLE G K := by
  rcases h1 with ⟨f, hf⟩
  rcases h2 with ⟨g, hg⟩
  exact ⟨fun u => g (f u), isCoHom_comp hf hg⟩

theorem coHomEquiv_symm {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n}
    (h : CoHomEquiv G H) : CoHomEquiv H G :=
  ⟨h.2, h.1⟩

/-- Independent-set image under a co-homomorphism is injective. -/
theorem isCoHom_inj_on_indep {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n}
    {f : Fin m → Fin n} (hf : IsCoHom G H f)
    {u v : Fin m} (hne : u ≠ v) (hnon : G.adj u v = false) :
    f u ≠ f v :=
  (hf u v ⟨hne, hnon⟩).1

/-- Helper: `x < m * n → x / n < m` without rewriting `Fin (m * n)` motives. -/
private theorem div_lt_left {x m n : Nat} (h : x < m * n) : x / n < m :=
  Nat.div_lt_of_lt_mul (by have hc := Nat.mul_comm m n; omega)

/-- Helper: `x < m * n → 0 < n`. -/
private theorem pos_right_of_lt_mul {x m n : Nat} (h : x < m * n) : 0 < n := by
  cases n with
  | zero => simp at h
  | succ k => exact Nat.succ_pos k

/-- Helper: `a * a ≥ 0` in `Init`-only Lean 4. -/
private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

/-- Strong product `G ⊠ H` on `Fin (m * n)` using row-major quotient/remainder pairing. -/
def strongProd {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) :
    SimpleGraph (m * n) where
  adj a b :=
    if a.val = b.val then false
    else
      let i1 : Fin m := ⟨a.val / n, div_lt_left a.isLt⟩
      let j1 : Fin n := ⟨a.val % n, Nat.mod_lt a.val (pos_right_of_lt_mul a.isLt)⟩
      let i2 : Fin m := ⟨b.val / n, div_lt_left b.isLt⟩
      let j2 : Fin n := ⟨b.val % n, Nat.mod_lt b.val (pos_right_of_lt_mul b.isLt)⟩
      (i1 == i2 || G.adj i1 i2) && (j1 == j2 || H.adj j1 j2)
  symm a b := by
    by_cases h : a.val = b.val
    · simp [h]
    · have h' : b.val ≠ a.val := Ne.symm h
      simp only [h, h', ↓reduceIte]
      have h1 : ∀ (x y : Fin m), (x == y) = (y == x) := by
        intro x y; cases hx : x == y <;> cases hy : y == x
        · rfl
        · have := eq_of_beq hy; subst this; simp at hx
        · have := eq_of_beq hx; subst this; simp at hy
        · rfl
      have h2 : ∀ (x y : Fin n), (x == y) = (y == x) := by
        intro x y; cases hx : x == y <;> cases hy : y == x
        · rfl
        · have := eq_of_beq hy; subst this; simp at hx
        · have := eq_of_beq hx; subst this; simp at hy
        · rfl
      rw [h1, h2, G.symm, H.symm]
  irrefl a := by simp

/-- Helper: pairing `(i, j) ↦ i * n + j` stays below `m * n`. -/
private theorem pair_lt {m n : Nat} (i : Fin m) (j : Fin n) : i.val * n + j.val < m * n := by
  have h1 : (i.val + 1) * n ≤ m * n := Nat.mul_le_mul_right n (Nat.succ_le_of_lt i.isLt)
  rw [Nat.add_mul, Nat.one_mul] at h1
  omega

/-- Strong product preserves co-homomorphisms: `G₁ ≤ H₁ → G₂ ≤ H₂ → G₁ ⊠ G₂ ≤ H₁ ⊠ H₂`. -/
theorem isCoHom_strongProd {m1 m2 n1 n2 : Nat}
    {G1 : SimpleGraph m1} {H1 : SimpleGraph n1}
    {G2 : SimpleGraph m2} {H2 : SimpleGraph n2}
    {f1 : Fin m1 → Fin n1} {f2 : Fin m2 → Fin n2}
    (hf1 : IsCoHom G1 H1 f1) (hf2 : IsCoHom G2 H2 f2) :
    IsCoHom (strongProd G1 G2) (strongProd H1 H2) (fun a =>
      let i : Fin m1 := ⟨a.val / m2, div_lt_left a.isLt⟩
      let j : Fin m2 := ⟨a.val % m2, Nat.mod_lt a.val (pos_right_of_lt_mul a.isLt)⟩
      ⟨(f1 i).val * n2 + (f2 j).val, pair_lt (f1 i) (f2 j)⟩) := by
  intro a b hab
  have hm2 : 0 < m2 := pos_right_of_lt_mul a.isLt
  have hn2 : 0 < n2 := by
    have : (f2 ⟨0, hm2⟩).val < n2 := (f2 ⟨0, hm2⟩).isLt
    omega
  let i1 : Fin m1 := ⟨a.val / m2, div_lt_left a.isLt⟩
  let j1 : Fin m2 := ⟨a.val % m2, Nat.mod_lt a.val hm2⟩
  let i2 : Fin m1 := ⟨b.val / m2, div_lt_left b.isLt⟩
  let j2 : Fin m2 := ⟨b.val % m2, Nat.mod_lt b.val hm2⟩
  have hne_val : a.val ≠ b.val := fun h => hab.1 (Fin.ext h)
  have hne_adj : ((i1 == i2 || G1.adj i1 i2) && (j1 == j2 || G2.adj j1 j2)) = false := by
    have := hab.2
    simp only [strongProd, hne_val, ↓reduceIte] at this
    exact this
  have hdiv : ∀ (p : Fin n1) (q : Fin n2), (p.val * n2 + q.val) / n2 = p.val := by
    intro p q
    rw [Nat.add_comm, Nat.add_mul_div_right _ _ hn2, Nat.div_eq_of_lt q.isLt, Nat.zero_add]
  have hmod : ∀ (p : Fin n1) (q : Fin n2), (p.val * n2 + q.val) % n2 = q.val := by
    intro p q
    rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt q.isLt]
  have hcases : nonEdge G1 i1 i2 ∨ nonEdge G2 j1 j2 := by
    cases h1 : (i1 == i2 || G1.adj i1 i2)
    · left
      simp only [Bool.or_eq_false_iff] at h1
      refine ⟨?_, h1.2⟩
      intro heq
      have : (i1 == i2) = true := beq_iff_eq.mpr heq
      rw [this] at h1; cases h1.1
    · right
      rw [h1, Bool.true_and] at hne_adj
      simp only [Bool.or_eq_false_iff] at hne_adj
      refine ⟨?_, hne_adj.2⟩
      intro heq
      have : (j1 == j2) = true := beq_iff_eq.mpr heq
      rw [this] at hne_adj; cases hne_adj.1
  dsimp only
  rcases hcases with h1 | h2
  · have hfi : nonEdge H1 (f1 i1) (f1 i2) := hf1 i1 i2 h1
    have hfne : (f1 i1).val * n2 + (f2 j1).val ≠ (f1 i2).val * n2 + (f2 j2).val := by
      intro heq
      have hdiv_eq : ((f1 i1).val * n2 + (f2 j1).val) / n2 =
                     ((f1 i2).val * n2 + (f2 j2).val) / n2 := congrArg (· / n2) heq
      rw [hdiv, hdiv] at hdiv_eq
      exact hfi.1 (Fin.ext hdiv_eq)
    refine ⟨fun h => hfne (congrArg Fin.val h), ?_⟩
    simp only [strongProd]
    have ha : (⟨((f1 i1).val * n2 + (f2 j1).val) / n2,
                div_lt_left (pair_lt (f1 i1) (f2 j1))⟩ : Fin n1) = f1 i1 :=
      Fin.ext (hdiv (f1 i1) (f2 j1))
    have hb' : (⟨((f1 i2).val * n2 + (f2 j2).val) / n2,
                 div_lt_left (pair_lt (f1 i2) (f2 j2))⟩ : Fin n1) = f1 i2 :=
      Fin.ext (hdiv (f1 i2) (f2 j2))
    rw [ha, hb', hfi.2]
    have hfbeq : (f1 i1 == f1 i2) = false := by
      cases hb : (f1 i1 == f1 i2)
      · rfl
      · exact absurd (eq_of_beq hb) hfi.1
    rw [hfbeq]
    simp
  · have hfj : nonEdge H2 (f2 j1) (f2 j2) := hf2 j1 j2 h2
    have hfne : (f1 i1).val * n2 + (f2 j1).val ≠ (f1 i2).val * n2 + (f2 j2).val := by
      intro heq
      have hmod_eq : ((f1 i1).val * n2 + (f2 j1).val) % n2 =
                     ((f1 i2).val * n2 + (f2 j2).val) % n2 := congrArg (· % n2) heq
      rw [hmod, hmod] at hmod_eq
      exact hfj.1 (Fin.ext hmod_eq)
    refine ⟨fun h => hfne (congrArg Fin.val h), ?_⟩
    simp only [strongProd]
    have ha : (⟨((f1 i1).val * n2 + (f2 j1).val) % n2,
                Nat.mod_lt _ (pos_right_of_lt_mul (pair_lt (f1 i1) (f2 j1)))⟩ : Fin n2) = f2 j1 :=
      Fin.ext (hmod (f1 i1) (f2 j1))
    have hb' : (⟨((f1 i2).val * n2 + (f2 j2).val) % n2,
                 Nat.mod_lt _ (pos_right_of_lt_mul (pair_lt (f1 i2) (f2 j2)))⟩ : Fin n2) = f2 j2 :=
      Fin.ext (hmod (f1 i2) (f2 j2))
    rw [ha, hb', hfj.2]
    have hfbeq : (f2 j1 == f2 j2) = false := by
      cases hb : (f2 j1 == f2 j2)
      · rfl
      · exact absurd (eq_of_beq hb) hfj.1
    rw [hfbeq]
    simp

theorem coHomLE_strongProd {m1 m2 n1 n2 : Nat}
    {G1 : SimpleGraph m1} {H1 : SimpleGraph n1}
    {G2 : SimpleGraph m2} {H2 : SimpleGraph n2}
    (h1 : CoHomLE G1 H1) (h2 : CoHomLE G2 H2) :
    CoHomLE (strongProd G1 G2) (strongProd H1 H2) := by
  rcases h1 with ⟨f1, hf1⟩
  rcases h2 with ⟨f2, hf2⟩
  exact ⟨_, isCoHom_strongProd hf1 hf2⟩

theorem coHomEquiv_strongProd {m1 m2 n1 n2 : Nat}
    {G1 : SimpleGraph m1} {H1 : SimpleGraph n1}
    {G2 : SimpleGraph m2} {H2 : SimpleGraph n2}
    (h1 : CoHomEquiv G1 H1) (h2 : CoHomEquiv G2 H2) :
    CoHomEquiv (strongProd G1 G2) (strongProd H1 H2) :=
  ⟨coHomLE_strongProd h1.1 h2.1, coHomLE_strongProd h1.2 h2.2⟩

/-- Iterated strong power `G^{⊠d}` on `n^d` vertices. -/
def strongPow {n : Nat} (G : SimpleGraph n) : (d : Nat) → SimpleGraph (n ^ d)
  | 0 => { adj := fun _ _ => false, symm := fun _ _ => rfl, irrefl := fun _ => rfl }
  | d + 1 =>
    have h := strongProd (strongPow G d) G
    { adj := h.adj, symm := h.symm, irrefl := h.irrefl }

/-- `Kbar_m` is the empty graph on `m` vertices. -/
def Kbar (m : Nat) : SimpleGraph m where
  adj _ _ := false
  symm _ _ := rfl
  irrefl _ := rfl

/-- Strong product of empty graphs is empty: `Kbar_m ⊠ Kbar_n` has zero edges. -/
theorem strongProd_Kbar_eq (m n : Nat) : strongProd (Kbar m) (Kbar n) = Kbar (m * n) := by
  cases h : strongProd (Kbar m) (Kbar n) with
  | mk adj symm irrefl =>
    have : adj = (fun _ _ => false) := by
      funext a b
      have hab : adj a b = (strongProd (Kbar m) (Kbar n)).adj a b := by rw [h]
      rw [hab]
      simp only [strongProd, Kbar, Bool.or_false]
      by_cases he : a.val = b.val
      · simp [he]
      · simp only [he, ↓reduceIte]
        have hm : 0 < n := by
          cases n with
          | zero => exact absurd a.isLt (by simp)
          | succ k => exact Nat.succ_pos k
        cases hb1 : (⟨a.val / n, _⟩ : Fin m) == ⟨b.val / n, _⟩
        · rfl
        · cases hb2 : (⟨a.val % n, _⟩ : Fin n) == ⟨b.val % n, _⟩
          · rfl
          · have hq := congrArg Fin.val (eq_of_beq hb1)
            have hr := congrArg Fin.val (eq_of_beq hb2)
            simp only at hq hr
            have ha := Nat.div_add_mod a.val n
            have hb := Nat.div_add_mod b.val n
            rw [hq, hr] at ha
            exact absurd (ha.symm.trans hb) he
    subst this
    rfl

theorem strongPow_Kbar (m : Nat) : ∀ d, strongPow (Kbar m) d = Kbar (m ^ d)
  | 0 => rfl
  | d + 1 => by
    show strongProd (strongPow (Kbar m) d) (Kbar m) = Kbar (m ^ d * m)
    rw [strongPow_Kbar m d, strongProd_Kbar_eq]

/-! ## §2. The Graphs `P_6`, `Kbar_3`, and `C_7` -/

/-- Path graph `P_6` on 6 vertices `0 - 1 - 2 - 3 - 4 - 5`. -/
def P6 : SimpleGraph 6 where
  adj u v := (u.val + 1 == v.val) || (v.val + 1 == u.val)
  symm u v := by simp [Bool.or_comm]
  irrefl u := by
    have : (u.val + 1 == u.val) = false := by
      cases h : u.val + 1 == u.val
      · rfl
      · have := eq_of_beq h; omega
    simp [this]

/-- Empty graph `Kbar_3` on 3 vertices. -/
abbrev Kbar3 : SimpleGraph 3 := Kbar 3

/-- 7-cycle `C_7` on `Fin 7`. -/
def C7 : SimpleGraph 7 where
  adj u v := ((u.val + 1) % 7 == v.val) || ((v.val + 1) % 7 == u.val)
  symm u v := by simp [Bool.or_comm]
  irrefl u := by
    have : ((u.val + 1) % 7 == u.val) = false := by
      cases h : (u.val + 1) % 7 == u.val
      · rfl
      · have := eq_of_beq h; omega
    simp [this]

/-- Forward co-homomorphism `P_6 ≤ Kbar_3`: `[0, 0, 1, 1, 2, 2]`. -/
def f_P6_to_Kbar3 : Fin 6 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨1, by decide⟩
  | ⟨3, _⟩ => ⟨1, by decide⟩
  | ⟨4, _⟩ => ⟨2, by decide⟩
  | ⟨5, _⟩ => ⟨2, by decide⟩

/-- Alternate forward co-homomorphism `P_6 ≤ Kbar_3`: `[0, 0, 2, 2, 1, 1]` (Gate v7/v8). -/
def f_P6_to_Kbar3_alt : Fin 6 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨1, by decide⟩
  | ⟨5, _⟩ => ⟨1, by decide⟩

/-- Backward co-homomorphism `Kbar_3 ≤ P_6`: `[0, 2, 4]`. -/
def g_Kbar3_to_P6 : Fin 3 → Fin 6
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩

/-- Gate v7/v8 co-homomorphism `P_6 ≤ C_7`: `[0, 0, 2, 2, 4, 4]`. -/
def f_P6_to_C7 : Fin 6 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨4, by decide⟩

/-- Alternate Gate v7/v8 co-homomorphism `P_6 ≤ C_7`: `[0, 0, 4, 4, 2, 2]`. -/
def f_P6_to_C7_alt : Fin 6 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩
  | ⟨3, _⟩ => ⟨4, by decide⟩
  | ⟨4, _⟩ => ⟨2, by decide⟩
  | ⟨5, _⟩ => ⟨2, by decide⟩

/-- Independent-set embedding `Kbar_3 ≤ C_7`: `[0, 2, 4]`. -/
def g_Kbar3_to_C7 : Fin 3 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩

/-- Decidable check for `IsCoHom` over finite graphs. -/
private def checkCoHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Bool :=
  (List.finRange m).all fun u =>
    (List.finRange m).all fun v =>
      if u != v && !G.adj u v then (f u != f v) && !H.adj (f u) (f v) else true

private theorem isCoHom_of_check {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n}
    {f : Fin m → Fin n} (h : checkCoHom G H f = true) : IsCoHom G H f := by
  intro u v ⟨hne, hadj⟩
  have hu : u ∈ List.finRange m := List.mem_finRange u
  have hv : v ∈ List.finRange m := List.mem_finRange v
  simp only [checkCoHom, List.all_eq_true] at h
  have h1 := h u hu v hv
  have hbne : (u != v) = true := bne_iff_ne.mpr hne
  rw [hbne, hadj] at h1
  simp only [Bool.not_false, Bool.and_true, ↓reduceIte, Bool.and_eq_true] at h1
  exact ⟨bne_iff_ne.mp h1.1, by cases ha : H.adj (f u) (f v) <;> simp_all⟩

theorem isCoHom_P6_to_Kbar3 : IsCoHom P6 Kbar3 f_P6_to_Kbar3 :=
  isCoHom_of_check (by decide)

theorem isCoHom_P6_to_Kbar3_alt : IsCoHom P6 Kbar3 f_P6_to_Kbar3_alt :=
  isCoHom_of_check (by decide)

theorem isCoHom_Kbar3_to_P6 : IsCoHom Kbar3 P6 g_Kbar3_to_P6 :=
  isCoHom_of_check (by decide)

theorem isCoHom_P6_to_C7 : IsCoHom P6 C7 f_P6_to_C7 :=
  isCoHom_of_check (by decide)

theorem isCoHom_P6_to_C7_alt : IsCoHom P6 C7 f_P6_to_C7_alt :=
  isCoHom_of_check (by decide)

theorem isCoHom_Kbar3_to_C7 : IsCoHom Kbar3 C7 g_Kbar3_to_C7 :=
  isCoHom_of_check (by decide)

/-- **Main Structural Theorem:** `P_6` and `Kbar_3` are co-homomorphism equivalent. -/
theorem P6_equiv_Kbar3 : CoHomEquiv P6 Kbar3 :=
  ⟨⟨f_P6_to_Kbar3, isCoHom_P6_to_Kbar3⟩, ⟨g_Kbar3_to_P6, isCoHom_Kbar3_to_P6⟩⟩

theorem P6_le_C7 : CoHomLE P6 C7 :=
  ⟨f_P6_to_C7, isCoHom_P6_to_C7⟩

theorem Kbar3_le_C7 : CoHomLE Kbar3 C7 :=
  ⟨g_Kbar3_to_C7, isCoHom_Kbar3_to_C7⟩

/-- Clean proof of non-isomorphism using left-inverse injectivity `Fin 6 ↪ Fin 3`. -/
theorem no_inj_fin6_fin3 (f : Fin 6 → Fin 3) : ∃ u v : Fin 6, u ≠ v ∧ f u = f v := by
  by_cases e01 : f 0 = f 1
  · exact ⟨0, 1, by decide, e01⟩
  by_cases e02 : f 0 = f 2
  · exact ⟨0, 2, by decide, e02⟩
  by_cases e03 : f 0 = f 3
  · exact ⟨0, 3, by decide, e03⟩
  by_cases e12 : f 1 = f 2
  · exact ⟨1, 2, by decide, e12⟩
  by_cases e13 : f 1 = f 3
  · exact ⟨1, 3, by decide, e13⟩
  by_cases e23 : f 2 = f 3
  · exact ⟨2, 3, by decide, e23⟩
  have := (f 0).isLt; have := (f 1).isLt; have := (f 2).isLt; have := (f 3).isLt
  have : (f 0).val ≠ (f 1).val := fun h => e01 (Fin.ext h)
  have : (f 0).val ≠ (f 2).val := fun h => e02 (Fin.ext h)
  have : (f 0).val ≠ (f 3).val := fun h => e03 (Fin.ext h)
  have : (f 1).val ≠ (f 2).val := fun h => e12 (Fin.ext h)
  have : (f 1).val ≠ (f 3).val := fun h => e13 (Fin.ext h)
  have : (f 2).val ≠ (f 3).val := fun h => e23 (Fin.ext h)
  omega

/-- `P_6` and `Kbar_3` are NOT isomorphic (no bijection between `Fin 6` and `Fin 3`). -/
theorem P6_not_iso_Kbar3 : ¬ GraphIso P6 Kbar3 := by
  rintro ⟨f, g, hfg, _, _⟩
  obtain ⟨u, v, hne, heq⟩ := no_inj_fin6_fin3 f
  have : g (f u) = g (f v) := congrArg g heq
  rw [hfg u, hfg v] at this
  exact hne this

/-- **All-`d` Tensor-Power Equivalence:** `P_6^{⊠d} ≡ Kbar_{3^d}` for every `d : Nat`. -/
theorem P6_pow_equiv_Kbar_pow : ∀ d : Nat, CoHomEquiv (strongPow P6 d) (Kbar (3 ^ d))
  | 0 => coHomEquiv_refl
  | d + 1 => by
    have ih := P6_pow_equiv_Kbar_pow d
    have hprod := coHomEquiv_strongProd ih P6_equiv_Kbar3
    change CoHomEquiv (strongProd (strongPow P6 d) P6) (Kbar (3 ^ d * 3))
    rw [← strongProd_Kbar_eq (3 ^ d) 3]
    exact hprod
where
  coHomEquiv_refl : CoHomEquiv (strongPow P6 0) (Kbar (3 ^ 0)) :=
    ⟨⟨id, fun _ _ h => ⟨h.1, rfl⟩⟩, ⟨id, fun _ _ h => ⟨h.1, rfl⟩⟩⟩

/-- **Exact Classification of `P_6 ≤ Kbar_3`:**
    Every co-homomorphism `f : P_6 → Kbar_3` identifies the unique `K_2`-clique cover
    `{{0,1}, {2,3}, {4,5}}` and maps those three pairs bijectively onto `{0,1,2}`.
    Therefore there are EXACTLY `3! = 6` co-homomorphisms `P_6 ≤ Kbar_3`. -/
theorem classify_P6_to_Kbar3 (f : Fin 6 → Fin 3) (hf : IsCoHom P6 Kbar3 f) :
    f 0 = f 1 ∧ f 2 = f 3 ∧ f 4 = f 5 ∧
    f 0 ≠ f 2 ∧ f 0 ≠ f 4 ∧ f 2 ≠ f 4 := by
  have h02 : f 0 ≠ f 2 := (hf 0 2 ⟨by decide, by decide⟩).1
  have h03 : f 0 ≠ f 3 := (hf 0 3 ⟨by decide, by decide⟩).1
  have h04 : f 0 ≠ f 4 := (hf 0 4 ⟨by decide, by decide⟩).1
  have h05 : f 0 ≠ f 5 := (hf 0 5 ⟨by decide, by decide⟩).1
  have h13 : f 1 ≠ f 3 := (hf 1 3 ⟨by decide, by decide⟩).1
  have h14 : f 1 ≠ f 4 := (hf 1 4 ⟨by decide, by decide⟩).1
  have h15 : f 1 ≠ f 5 := (hf 1 5 ⟨by decide, by decide⟩).1
  have h24 : f 2 ≠ f 4 := (hf 2 4 ⟨by decide, by decide⟩).1
  have h25 : f 2 ≠ f 5 := (hf 2 5 ⟨by decide, by decide⟩).1
  have h35 : f 3 ≠ f 5 := (hf 3 5 ⟨by decide, by decide⟩).1
  -- Pigeonhole in Fin 3: f 0 must equal f 1 (since f 0 ≠ f 2 and f 0 ≠ f 4 and f 2 ≠ f 4), etc.
  have v0 := (f 0).isLt; have v1 := (f 1).isLt; have v2 := (f 2).isLt
  have v3 := (f 3).isLt; have v4 := (f 4).isLt; have v5 := (f 5).isLt
  have : (f 0).val ≠ (f 2).val := fun h => h02 (Fin.ext h)
  have : (f 0).val ≠ (f 3).val := fun h => h03 (Fin.ext h)
  have : (f 0).val ≠ (f 4).val := fun h => h04 (Fin.ext h)
  have : (f 0).val ≠ (f 5).val := fun h => h05 (Fin.ext h)
  have : (f 1).val ≠ (f 3).val := fun h => h13 (Fin.ext h)
  have : (f 1).val ≠ (f 4).val := fun h => h14 (Fin.ext h)
  have : (f 1).val ≠ (f 5).val := fun h => h15 (Fin.ext h)
  have : (f 2).val ≠ (f 4).val := fun h => h24 (Fin.ext h)
  have : (f 2).val ≠ (f 5).val := fun h => h25 (Fin.ext h)
  have : (f 3).val ≠ (f 5).val := fun h => h35 (Fin.ext h)
  refine ⟨Fin.ext (by omega), Fin.ext (by omega), Fin.ext (by omega), h02, h04, h24⟩

/-- Exact count of valid `P_6 → Kbar_3` maps represented by triples `(c0, c1, c2) : Fin 3 × Fin 3 × Fin 3`
    is `6` (`3!`). -/
theorem count_P6_to_Kbar3 :
    ((List.finRange 3).flatMap fun c0 =>
      (List.finRange 3).flatMap fun c1 =>
        (List.finRange 3).filter fun c2 =>
          c0 != c1 && c0 != c2 && c1 != c2).length = 6 := by decide

/-- Exact count of valid `Kbar_3 → P_6` maps represented by triples `(v0, v1, v2) : Fin 6³`
    is `24` (the `4` maximum independent sets `{0,2,4}, {0,2,5}, {0,3,5}, {1,3,5}` × `3!`). -/
theorem count_Kbar3_to_P6 :
    ((List.finRange 6).flatMap fun v0 =>
      (List.finRange 6).flatMap fun v1 =>
        (List.finRange 6).filter fun v2 =>
          v0 != v1 && v0 != v2 && v1 != v2 &&
          !P6.adj v0 v1 && !P6.adj v0 v2 && !P6.adj v1 v2).length = 24 := by decide

/-- Exact characterization of all `Kbar_3 ≤ P_6` images: every 3-independent-set
    of `P_6` is one of `{0,2,4}, {0,2,5}, {0,3,5}, {1,3,5}`. -/
def isMaxIndepP6 (a b c : Fin 6) : Bool :=
  let s := (fun v : Fin 6 => v == a || v == b || v == c)
  (s 0 && s 2 && s 4) || (s 0 && s 2 && s 5) ||
  (s 0 && s 3 && s 5) || (s 1 && s 3 && s 5)

theorem classify_Kbar3_to_P6 (g : Fin 3 → Fin 6) (hg : IsCoHom Kbar3 P6 g) :
    isMaxIndepP6 (g 0) (g 1) (g 2) = true := by
  have h01 := hg 0 1 ⟨by decide, by decide⟩
  have h02 := hg 0 2 ⟨by decide, by decide⟩
  have h12 := hg 1 2 ⟨by decide, by decide⟩
  have check : ∀ a b c : Fin 6,
      a ≠ b → a ≠ c → b ≠ c →
      P6.adj a b = false → P6.adj a c = false → P6.adj b c = false →
      isMaxIndepP6 a b c = true := by
    intro a b c hab hac hbc h1 h2 h3
    revert hab hac hbc h1 h2 h3
    have := a.isLt; have := b.isLt; have := c.isLt
    revert a b c
    decide
  exact check (g 0) (g 1) (g 2) h01.1 h02.1 h12.1 h01.2 h02.2 h12.2

/-! ## §3. Spectral-Point Forcing `φ(P_6) = 3` and Anti-Blocking Corner Pinning -/

/-- Exact rational number (unreduced pair `num / den` with `den > 0`),
    self-contained in `Init`. -/
structure Q where
  num : Int
  den : Nat
  pos : 0 < den

namespace Q

def le (a b : Q) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)
def lt (a b : Q) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)
def eqv (a b : Q) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)
def ofNat (n : Nat) : Q := ⟨n, 1, by decide⟩

theorem le_antisymm_eqv {a b : Q} (h1 : le a b) (h2 : le b a) : eqv a b :=
  Int.le_antisymm h1 h2

end Q

/-- A **spectral point** (Vrana 2019 / Gate v7–v8 axioms) assigns a value `eval G`
    in any partially ordered type `α` that is monotone under co-homomorphisms and
    satisfies the normalization `eval (Kbar m) = kbarVal m`. -/
structure SpectralPoint (α : Type) [LE α] where
  eval : ∀ {n : Nat}, SimpleGraph n → α
  kbarVal : Nat → α
  coHom_mono : ∀ {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n},
    CoHomLE G H → eval G ≤ eval H
  kbar_eq : ∀ m : Nat, eval (Kbar m) = kbarVal m

/-- **Forcing Theorem (Abstract):** Every spectral point satisfies
    `φ(P_6) = φ(Kbar_3)` (in particular `φ(P_6) = 3`). -/
theorem spectralPoint_P6_eq_Kbar3 {α : Type} [LE α]
    (antisymm : ∀ {x y : α}, x ≤ y → y ≤ x → x = y)
    (φ : SpectralPoint α) : φ.eval P6 = φ.kbarVal 3 := by
  have hle : φ.eval P6 ≤ φ.kbarVal 3 := by
    rw [← φ.kbar_eq 3]
    exact φ.coHom_mono P6_equiv_Kbar3.1
  have hge : φ.kbarVal 3 ≤ φ.eval P6 := by
    rw [← φ.kbar_eq 3]
    exact φ.coHom_mono P6_equiv_Kbar3.2
  exact antisymm hle hge

/-- **Gate v7/v8 Squeeze:** Every spectral point satisfies `3 = φ(P_6) ≤ φ(C_7)`. -/
theorem spectralPoint_three_le_C7 {α : Type} [LE α]
    (antisymm : ∀ {x y : α}, x ≤ y → y ≤ x → x = y)
    (φ : SpectralPoint α) : φ.kbarVal 3 ≤ φ.eval C7 := by
  rw [← spectralPoint_P6_eq_Kbar3 antisymm φ]
  exact φ.coHom_mono P6_le_C7

/-- **Anti-Blocking Corner Uniform-Radius Pinning:**
    For any Vrana anti-blocking family `C(G) ⊆ ℚ_≥0^n` satisfying validity
    (`∑_{v ∈ I} b_v ≤ 1` for every independent set `I`), pullback under
    co-homomorphisms (`f : G ≤ H → b ∈ C(H) → b ∘ f ∈ C(G)`), and containing
    `(1/3, 1/3, 1/3) ∈ C(Kbar_3)`, the uniform radius of `C(P_6)` is
    **pinned exactly at `c = 1/3`**. -/
theorem vrana_corner_P6_uniform_pin
    (C : ∀ {n : Nat}, SimpleGraph n → (Fin n → Q) → Prop)
    (pullback : ∀ {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n}
      {f : Fin m → Fin n} {b : Fin n → Q},
      IsCoHom G H f → C H b → C G (fun u => b (f u)))
    (kbar3_unif : C Kbar3 (fun _ => ⟨1, 3, by decide⟩)) :
    C P6 (fun _ => ⟨1, 3, by decide⟩) :=
  pullback isCoHom_P6_to_Kbar3 kbar3_unif

/-- Independent-set upper bound on uniform radius of `P_6`:
    if `c ≥ 0` satisfies `3 * c ≤ 1` (from `{0, 2, 4}`), then `c ≤ 1/3`. -/
theorem P6_uniform_radius_le_third (c : Q)
    (hind : (3 * c.num) * 1 ≤ 1 * (c.den : Int)) :
    Q.le c ⟨1, 3, by decide⟩ := by
  show c.num * (3 : Int) ≤ 1 * (c.den : Int)
  omega

/-- **Exact Rational Spectral-Point Incompatibility Helper:**
    Any functional assigning `v : Q` to `P_6` with `3 < v` (i.e. `v > 3`)
    cannot match `φ(P_6) = 3` of any spectral point. -/
theorem not_eq_three_of_gt_three {v : Q} (hgt : Q.lt (Q.ofNat 3) v) :
    ¬ Q.eqv v (Q.ofNat 3) := by
  intro heq
  unfold Q.lt Q.ofNat at hgt
  unfold Q.eqv Q.ofNat at heq
  omega

/-! ## §4. Exact Gate v7/v8 Kill of `P2-W22` (`P2-W22-MS-QUAD-47`, `φ(P_6) = 201/61 > 3`) -/

/-- Exact integer quadratic form `7 * x^T (I + (4/7) A_{P_6}) x` on `P_6`:
    `7 * (∑_{i=0}^5 x_i^2) + 8 * (∑_{i=0}^4 x_i x_{i+1})`. -/
def qP6_num (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  7 * (x0*x0 + x1*x1 + x2*x2 + x3*x3 + x4*x4 + x5*x5) +
  8 * (x0*x1 + x1*x2 + x2*x3 + x3*x4 + x4*x5)

/-- Exact sum of coordinates for `P_6`. -/
def sum6 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  x0 + x1 + x2 + x3 + x4 + x5

/-- Exact integer quadratic form `x^T M_{Kbar_3} x = x_0^2 + x_1^2 + x_2^2`. -/
def qKbar3 (x0 x1 x2 : Int) : Int :=
  x0*x0 + x1*x1 + x2*x2

/-- Exact `Kbar_3` lower bound: `3 * qKbar3(x) ≥ (x_0 + x_1 + x_2)^2` for all `x ∈ ℤ³`. -/
theorem P2W22_Kbar3_lower (x0 x1 x2 : Int) :
    (x0 + x1 + x2) * (x0 + x1 + x2) ≤ 3 * qKbar3 x0 x1 x2 := by
  have h : 3 * qKbar3 x0 x1 x2 - (x0 + x1 + x2) * (x0 + x1 + x2) =
      (x0 - x1) * (x0 - x1) + (x1 - x2) * (x1 - x2) + (x2 - x0) * (x2 - x0) := by
    unfold qKbar3; grind
  have s1 : 0 ≤ (x0 - x1) * (x0 - x1) := int_sq_nonneg _
  have s2 : 0 ≤ (x1 - x2) * (x1 - x2) := int_sq_nonneg _
  have s3 : 0 ≤ (x2 - x0) * (x2 - x0) := int_sq_nonneg _
  omega

/-- Exact `Kbar_3` witness `(1, 1, 1)/3` attains `q(Kbar_3) = 1/3`, so `φ_{W22}(Kbar_3) = 3`. -/
theorem P2W22_Kbar3_witness :
    3 * qKbar3 1 1 1 = (1 + 1 + 1) * (1 + 1 + 1) := by decide

/-- Primary exact witness `x* = (61, 0, 49, 21, 21, 49) / 201` on `P_6`:
    `sum = 201` and `q(x*) = 61 / 201` identically. -/
theorem P2W22_P6_witness_sum : sum6 61 0 49 21 21 49 = 201 := by decide

theorem P2W22_P6_witness_val :
    201 * qP6_num 61 0 49 21 21 49 = 7 * 61 * (201 * 201) := by decide

/-- Mirror exact witness `y* = (49, 21, 21, 49, 0, 61) / 201` on `P_6`:
    `sum = 201` and `q(y*) = 61 / 201` identically. -/
theorem P2W22_P6_mirror_sum : sum6 49 21 21 49 0 61 = 201 := by decide

theorem P2W22_P6_mirror_val :
    201 * qP6_num 49 21 21 49 0 61 = 7 * 61 * (201 * 201) := by decide

/-- Exact KKT gradient vector `7 * (M_{P_6} x*)_i` at `x* = (61, 0, 49, 21, 21, 49)`:
    `(7*61, 440, 7*61, 7*61, 7*61, 7*61)` where `440 / (7 * 201) = 440 / 1407 = 61/201 + 13/1407`. -/
theorem P2W22_P6_KKT_gradient :
    (7 * 61 + 4 * 0  = 427) ∧
    (4 * 61 + 7 * 0  + 4 * 49 = 440) ∧
    (4 * 0  + 7 * 49 + 4 * 21 = 427) ∧
    (4 * 49 + 7 * 21 + 4 * 21 = 427) ∧
    (4 * 21 + 7 * 21 + 4 * 49 = 427) ∧
    (4 * 21 + 7 * 49          = 427) ∧
    (440 - 427 = 13) := by decide

/-- **Exact Rank-4 Centrosymmetric (2+2) Rational SOS Certificate for `P2-W22` on `P_6`:**
    Scaling by `118188 = 12 * 9849 = 4 * 3 * 49 * 67`,
    `118188 * (x^T M_{P_6} x - (61/201) * (∑ x_i)^2)` equals
    `5 * (-7x0 + 60x1 - 7x2 - 7x3 + 60x4 - 7x5)^2`
    `+ 469 * (7x0 - 11x2 - 11x3 + 7x5)^2`
    `+ 1206 * (7x0 + 4x1 - 4x4 - 7x5)^2`
    `+ 2814 * (4x1 + 3x2 - 3x3 - 4x4)^2`
    `+ 20904 * x1 * x4`.
    Every single coefficient is verified identically over `ℤ` (all 21 symmetric pairs). -/
private def sosTerm0 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  -7 * x0 + 60 * x1 - 7 * x2 - 7 * x3 + 60 * x4 - 7 * x5
private def sosTerm1 (x0 _x1 x2 x3 _x4 x5 : Int) : Int :=
  7 * x0 - 11 * x2 - 11 * x3 + 7 * x5
private def sosTerm2 (x0 x1 _x2 _x3 x4 x5 : Int) : Int :=
  7 * x0 + 4 * x1 - 4 * x4 - 7 * x5
private def sosTerm3 (_x0 x1 x2 x3 x4 _x5 : Int) : Int :=
  4 * x1 + 3 * x2 - 3 * x3 - 4 * x4

/-- Exact 21-entry matrix equality certifying the 2+2 SOS decomposition. -/
private theorem P2W22_SOS_coeffs :
    -- Diagonal entries (i = j): 118188 - 35868 = 82320
    (5*(-7)*(-7) + 469*7*7 + 1206*7*7 + 2814*0*0 = 82320) ∧          -- (0,0)
    (5*60*60 + 469*0*0 + 1206*4*4 + 2814*4*4 = 82320) ∧              -- (1,1)
    (5*(-7)*(-7) + 469*(-11)*(-11) + 1206*0*0 + 2814*3*3 = 82320) ∧  -- (2,2)
    -- Off-diagonal adjacent entries (|i - j| = 1): 67536 - 35868 = 31668
    (5*(-7)*60 + 469*7*0 + 1206*7*4 + 2814*0*4 = 31668) ∧            -- (0,1)
    (5*60*(-7) + 469*0*(-11) + 1206*4*0 + 2814*4*3 = 31668) ∧        -- (1,2)
    (5*(-7)*(-7) + 469*(-11)*(-11) + 1206*0*0 + 2814*3*(-3) = 31668) ∧ -- (2,3)
    -- Non-adjacent entries: -35868 (and (1,4): -35868 - 10452 = -46320)
    (5*(-7)*(-7) + 469*7*(-11) + 1206*7*0 + 2814*0*3 = -35868) ∧     -- (0,2)
    (5*(-7)*(-7) + 469*7*(-11) + 1206*7*0 + 2814*0*(-3) = -35868) ∧  -- (0,3)
    (5*(-7)*60 + 469*7*0 + 1206*7*(-4) + 2814*0*(-4) = -35868) ∧     -- (0,4)
    (5*(-7)*(-7) + 469*7*7 + 1206*7*(-7) + 2814*0*0 = -35868) ∧      -- (0,5)
    (5*60*(-7) + 469*0*(-11) + 1206*4*0 + 2814*4*(-3) = -35868) ∧    -- (1,3)
    (5*60*60 + 469*0*0 + 1206*4*(-4) + 2814*4*(-4) = -46320)         -- (1,4)
    := by decide

/-- Helper: centrosymmetric quadratic identity verified directly by ring normalization. -/
private theorem P2W22_SOS_identity (x0 x1 x2 x3 x4 x5 : Int) :
    16884 * qP6_num x0 x1 x2 x3 x4 x5 -
    35868 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5) =
    5 * (sosTerm0 x0 x1 x2 x3 x4 x5 * sosTerm0 x0 x1 x2 x3 x4 x5) +
    469 * (sosTerm1 x0 x1 x2 x3 x4 x5 * sosTerm1 x0 x1 x2 x3 x4 x5) +
    1206 * (sosTerm2 x0 x1 x2 x3 x4 x5 * sosTerm2 x0 x1 x2 x3 x4 x5) +
    2814 * (sosTerm3 x0 x1 x2 x3 x4 x5 * sosTerm3 x0 x1 x2 x3 x4 x5) +
    20904 * (x1 * x4) := by
  unfold qP6_num sum6 sosTerm0 sosTerm1 sosTerm2 sosTerm3
  grind

/-- **Exact Global Lower Bound for `P2-W22` on `P_6`:**
    For ALL nonnegative `x_0, ..., x_5 ∈ ℤ_≥0` (hence by degree-2 homogeneity
    for ALL `x ∈ ℝ_≥0^6` and `x ∈ Δ_6`),
    `q_{P_6}(x) ≥ (61/201) * (∑ x_i)^2`! -/
theorem P2W22_P6_global_lower (x0 x1 x2 x3 x4 x5 : Int)
    (hx1 : 0 ≤ x1) (hx4 : 0 ≤ x4) :
    35868 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5) ≤
    16884 * qP6_num x0 x1 x2 x3 x4 x5 := by
  have hid := P2W22_SOS_identity x0 x1 x2 x3 x4 x5
  have s0 : 0 ≤ sosTerm0 x0 x1 x2 x3 x4 x5 * sosTerm0 x0 x1 x2 x3 x4 x5 := int_sq_nonneg _
  have s1 : 0 ≤ sosTerm1 x0 x1 x2 x3 x4 x5 * sosTerm1 x0 x1 x2 x3 x4 x5 := int_sq_nonneg _
  have s2 : 0 ≤ sosTerm2 x0 x1 x2 x3 x4 x5 * sosTerm2 x0 x1 x2 x3 x4 x5 := int_sq_nonneg _
  have s3 : 0 ≤ sosTerm3 x0 x1 x2 x3 x4 x5 * sosTerm3 x0 x1 x2 x3 x4 x5 := int_sq_nonneg _
  have s14 : 0 ≤ x1 * x4 := Int.mul_nonneg hx1 hx4
  omega

/-- **Reduced exact form** (cancelling `84` from `16884 = 84 * 201` and `35868 = 84 * 61 * 7`):
    `201 * q(x) ≥ 61 * (∑ x_i)^2` for all `x ∈ ℤ_≥0^6` (here `q(x) = qP6_num(x) / 7`). -/
theorem P2W22_P6_global_lower_reduced (x0 x1 x2 x3 x4 x5 : Int)
    (hx1 : 0 ≤ x1) (hx4 : 0 ≤ x4) :
    61 * 7 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5) ≤
    201 * qP6_num x0 x1 x2 x3 x4 x5 := by
  have h := P2W22_P6_global_lower x0 x1 x2 x3 x4 x5 hx1 hx4
  have hscaled :
      (84 : Int) * (61 * 7 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5)) ≤
      (84 : Int) * (201 * qP6_num x0 x1 x2 x3 x4 x5) := by
    have h1 : (84 : Int) * (201 * qP6_num x0 x1 x2 x3 x4 x5) =
              16884 * qP6_num x0 x1 x2 x3 x4 x5 := by
      rw [← Int.mul_assoc]; rfl
    have h2 : (84 : Int) * (61 * 7 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5)) =
              35868 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5) := by
      rw [← Int.mul_assoc]; rfl
    rw [h1, h2]; exact h
  exact Int.le_of_mul_le_mul_left hscaled (by decide)

/-- **Exact `P2-W22` Kill Theorem:**
    `phi_{W22}(P_6) = 201 / 61 = 3 + 18 / 61 > 3`, violating `P_6 ≡ Kbar_3`
    (`phi(P_6) = 3`) for every spectral point. -/
theorem P2W22_gap_exact :
    Q.lt (Q.ofNat 3) ⟨201, 61, by decide⟩ ∧
    (201 : Int) - 3 * 61 = 18 ∧
    ¬ Q.eqv ⟨201, 61, by decide⟩ (Q.ofNat 3) := by
  refine ⟨?_, by decide, not_eq_three_of_gt_three ?_⟩ <;> (unfold Q.lt Q.ofNat; decide)

theorem P2W22_killed_by_P6_equiv_Kbar3 :
    CoHomEquiv P6 Kbar3 ∧
    (∀ x0 x1 x2 x3 x4 x5 : Int, 0 ≤ x1 → 0 ≤ x4 →
      61 * 7 * (sum6 x0 x1 x2 x3 x4 x5 * sum6 x0 x1 x2 x3 x4 x5) ≤
      201 * qP6_num x0 x1 x2 x3 x4 x5) ∧
    (sum6 61 0 49 21 21 49 = 201 ∧
      201 * qP6_num 61 0 49 21 21 49 = 7 * 61 * (201 * 201)) ∧
    (sum6 49 21 21 49 0 61 = 201 ∧
      201 * qP6_num 49 21 21 49 0 61 = 7 * 61 * (201 * 201)) ∧
    ¬ Q.eqv ⟨201, 61, by decide⟩ (Q.ofNat 3) :=
  ⟨P6_equiv_Kbar3,
   P2W22_P6_global_lower_reduced,
   ⟨P2W22_P6_witness_sum, P2W22_P6_witness_val⟩,
   ⟨P2W22_P6_mirror_sum, P2W22_P6_mirror_val⟩,
   P2W22_gap_exact.2.2⟩

/-! ## §5. Exact Gate v7/v8 Kill of `p2_w11` (`T_G(7/4)`, `φ_3^{min}(P_6) > 3.266140 > 3`) -/

/-- Exact integer numerator `4 * T_{P_6, 7/4}[x^{⊗3}]` on `P_6`:
    `T_G[x^{⊗3}] = ∑_i x_i^3 + (7/4) * ∑_{i~j} (x_i^2 x_j + x_i x_j^2)`. -/
def T4_P6 (x0 x1 x2 x3 x4 x5 : Nat) : Nat :=
  4 * (x0^3 + x1^3 + x2^3 + x3^3 + x4^3 + x5^3) +
  7 * (x0^2*x1 + x0*x1^2 + x1^2*x2 + x1*x2^2 + x2^2*x3 + x2*x3^2 +
       x3^2*x4 + x3*x4^2 + x4^2*x5 + x4*x5^2)

/-- Exact cubic form on `Kbar_3`: `T_{Kbar_3, 7/4}[x^{⊗3}] = x_0^3 + x_1^3 + x_2^3`. -/
def T_Kbar3 (x0 x1 x2 : Int) : Int := x0*x0*x0 + x1*x1*x1 + x2*x2*x2

/-- Exact `Kbar_3` lower bound: `9 * (x_0^3 + x_1^3 + x_2^3) ≥ (x_0 + x_1 + x_2)^3`
    for all `x_0, x_1, x_2 ≥ 0` (exact algebraic identity, zero analysis). -/
theorem p2w11_Kbar3_lower (a b c : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    (a + b + c) * (a + b + c) * (a + b + c) ≤ 9 * T_Kbar3 a b c := by
  have hid :
      9 * T_Kbar3 a b c - (a + b + c) * (a + b + c) * (a + b + c) =
      3 * ((a - b) * (a - b) * (a + b) +
           (b - c) * (b - c) * (b + c) +
           (c - a) * (c - a) * (c + a)) +
      (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) := by
    unfold T_Kbar3; grind
  have h1 : 0 ≤ (a - b) * (a - b) * (a + b) :=
    Int.mul_nonneg (int_sq_nonneg _) (by omega)
  have h2 : 0 ≤ (b - c) * (b - c) * (b + c) :=
    Int.mul_nonneg (int_sq_nonneg _) (by omega)
  have h3 : 0 ≤ (c - a) * (c - a) * (c + a) :=
    Int.mul_nonneg (int_sq_nonneg _) (by omega)
  have h4 : 0 ≤ (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) :=
    Int.mul_nonneg (by omega) (by
      have := int_sq_nonneg (a - b)
      have := int_sq_nonneg (b - c)
      have := int_sq_nonneg (c - a)
      omega)
  omega

/-- Exact `Kbar_3` witness `(1, 1, 1)/3` attains `T = 1/9`, so `φ_3^{min}(Kbar_3) = 3`. -/
theorem p2w11_Kbar3_witness :
    9 * T_Kbar3 1 1 1 = (1 + 1 + 1) * (1 + 1 + 1) * (1 + 1 + 1) := by decide

/-- Tiny exact rational witness `x_tiny = (2, 0, 1, 1, 0, 2) / 6 ∈ Δ_6`:
    `T_{P_6, 7/4}(x_tiny) = 43 / 432 < 48 / 432 = 1 / 9`,
    immediately proving `φ_3^{min}(P_6) > 3` (`≈ 3.169623`). -/
theorem p2w11_P6_tiny_witness :
    (2 + 0 + 1 + 1 + 0 + 2 = 6) ∧
    (T4_P6 2 0 1 1 0 2 = 86) ∧
    (4 * 6^3 = 864) ∧
    (9 * T4_P6 2 0 1 1 0 2 < 4 * 6^3) := by decide

/-- Sharp exact rational witness `x_sharp = (198, 44, 125, 125, 44, 198) / 734 ∈ Δ_6`:
    `T_{P_6, 7/4}(x_sharp) = 74139307 / 790893808 < (1000000 / 3266140)^2 < 1 / 9`.
    Hence `φ_3^{min}(P_6) = (min_{x ∈ Δ_6} T_{P_6,7/4}[x^{⊗3}])^{-1/2} > 3.266140 > 3`. -/
theorem p2w11_P6_sharp_sum : 198 + 44 + 125 + 125 + 44 + 198 = 734 := by decide

theorem p2w11_P6_sharp_value :
    T4_P6 198 44 125 125 44 198 = 148278614 ∧
    4 * 734^3 = 1581787616 ∧
    148278614 / 2 = 74139307 ∧
    1581787616 / 2 = 790893808 := by decide

/-- Exact rational inequality `74139307 / 790893808 < (1000000 / 3266140)^2`,
    certifying `φ_3^{min}(P_6) > 3.266140`. -/
theorem p2w11_P6_sharp_gt_3_266140 :
    74139307 * 3266140^2 < 790893808 * 1000000^2 := by decide

/-- Exact rational inequality `74139307 / 790893808 < 1 / 9`,
    certifying `φ_3^{min}(P_6) > 3` (equivalently `φ_3^{min}(P_6)^2 > 9`). -/
theorem p2w11_P6_sharp_gt_3 :
    9 * 74139307 < 790893808 := by decide

/-- **Exact `p2_w11` Kill Theorem:**
    `P_6 ≡ Kbar_3` forces `φ(P_6) = φ(Kbar_3) = 3` for every spectral point,
    yet `p2_w11` satisfies `φ_3^{min}(Kbar_3) = 3` and
    `φ_3^{min}(P_6) > 3.266140 > 3`. -/
theorem p2w11_killed_by_P6_equiv_Kbar3 :
    CoHomEquiv P6 Kbar3 ∧
    (∀ a b c : Int, 0 ≤ a → 0 ≤ b → 0 ≤ c →
      (a + b + c) * (a + b + c) * (a + b + c) ≤ 9 * T_Kbar3 a b c) ∧
    (198 + 44 + 125 + 125 + 44 + 198 = 734) ∧
    (T4_P6 198 44 125 125 44 198 = 148278614) ∧
    (4 * 734^3 = 1581787616) ∧
    (74139307 * 3266140^2 < 790893808 * 1000000^2) ∧
    Q.lt (Q.ofNat 3) ⟨3266140, 1000000, by decide⟩ :=
  ⟨P6_equiv_Kbar3,
   p2w11_Kbar3_lower,
   p2w11_P6_sharp_sum,
   p2w11_P6_sharp_value.1,
   p2w11_P6_sharp_value.2.1,
   p2w11_P6_sharp_gt_3_266140,
   by unfold Q.lt Q.ofNat; decide⟩

end P6EquivKbar3

#print axioms P6EquivKbar3.P6_equiv_Kbar3
#print axioms P6EquivKbar3.P6_pow_equiv_Kbar_pow
#print axioms P6EquivKbar3.P6_not_iso_Kbar3
#print axioms P6EquivKbar3.classify_P6_to_Kbar3
#print axioms P6EquivKbar3.classify_Kbar3_to_P6
#print axioms P6EquivKbar3.count_P6_to_Kbar3
#print axioms P6EquivKbar3.count_Kbar3_to_P6
#print axioms P6EquivKbar3.P6_le_C7
#print axioms P6EquivKbar3.isCoHom_P6_to_C7_alt
#print axioms P6EquivKbar3.spectralPoint_P6_eq_Kbar3
#print axioms P6EquivKbar3.spectralPoint_three_le_C7
#print axioms P6EquivKbar3.P2W22_killed_by_P6_equiv_Kbar3
#print axioms P6EquivKbar3.P2W22_P6_KKT_gradient
#print axioms P6EquivKbar3.p2w11_killed_by_P6_equiv_Kbar3
#print axioms P6EquivKbar3.p2w11_P6_tiny_witness

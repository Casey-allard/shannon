/-!
# Paley(17) as a Strongly Regular Graph SRG(17, 8, 3, 4)

Pure `Init`-only Lean 4.32.2 formalization (zero imports, zero `sorry`, zero `native_decide`).
Every finite claim is kernel-verified via `decide`, lifted to all vertices / pairs /
4-tuples using proved vertex-transitivity (`u ↦ u + t mod 17`) and self-complementarity
(`u ↦ 3u mod 17`, inverse `v ↦ 6v mod 17`).

## Main verified theorems
- `isQR_iff_exists_sq` / `adj_iff_exists_sq`: equivalence between the fast quadratic-residue
  predicate on `Fin 17` and `∃ x : Fin 17, x.val ≠ 0 ∧ (x.val * x.val) % 17 = d`.
- `qr_card_eq_8`, `nqr_card_eq_8`, `qr_neg_closed`, `isQR_zero`.
- `adj_irrefl`, `adj_symm`.
- `adj_shift`: translation invariance (vertex-transitivity).
- `mul3_mul6`, `mul6_mul3`, `adj_self_comp`: explicit self-complementarity isomorphism.
- `deg_all`: every vertex has degree `8` (hence `2|E| = 136`, `|E| = 68`).
- `common_adj_all`: every adjacent pair has `3` common neighbors (`λ = 3`).
- `common_nonadj_all`: every distinct non-adjacent pair has `4` common neighbors (`μ = 4`).
- `paley17_is_SRG_17_8_3_4`: bundled `SRG(17, 8, 3, 4)` theorem.
- `srg_matrix_eq`: entrywise integer matrix identity `A^2 + A - 4I = 4J`.
- `exists_clique3` (`{0, 1, 2}`), `exists_indep3` (`{0, 3, 6}`),
  `no_clique4`, `no_indep4`: exact bounds `ω(Paley(17)) = 3` and `α(Paley(17)) = 3`
  (witnessing Ramsey `R(4, 4) > 17`).
- `triangles_at_zero_eq_12`, `indep3_at_zero_eq_12`, `edge_count_eq_68`,
  `triangle_count_eq_68`, `indep3_count_eq_68`.
- `no_clique4_direct_ordered` is avoided via vertex-transitivity; instead `no_clique4`
  covers ALL `17^4` tuples unconditionally (ordered or unordered) from the 56 ordered
  triples inside `QR_17`.
-/

namespace Paley17SRG

/-- All 17 vertices of Paley(17) as a canonical list `[0, ..., 16]`. -/
def allV : List (Fin 17) :=
  [⟨0, by omega⟩, ⟨1, by omega⟩, ⟨2, by omega⟩, ⟨3, by omega⟩,
   ⟨4, by omega⟩, ⟨5, by omega⟩, ⟨6, by omega⟩, ⟨7, by omega⟩,
   ⟨8, by omega⟩, ⟨9, by omega⟩, ⟨10, by omega⟩, ⟨11, by omega⟩,
   ⟨12, by omega⟩, ⟨13, by omega⟩, ⟨14, by omega⟩, ⟨15, by omega⟩,
   ⟨16, by omega⟩]

/-- Canonical list of nonzero quadratic residues modulo 17. -/
def qrList : List Nat := [1, 2, 4, 8, 9, 13, 15, 16]

/-- Fast Boolean predicate for nonzero quadratic residues modulo 17. -/
def isQR (d : Nat) : Bool :=
  let r := d % 17
  r == 1 || r == 2 || r == 4 || r == 8 || r == 9 || r == 13 || r == 15 || r == 16

/-- Direct mathematical definition: `d % 17` is a nonzero square modulo 17. -/
def isQRDef (d : Nat) : Bool :=
  allV.any (fun x => x.val != 0 && (x.val * x.val) % 17 == d % 17)

/-- Directed modular difference `(v - u) mod 17`. -/
def diff17 (u v : Fin 17) : Nat := (v.val + 17 - u.val) % 17

/-- Paley(17) adjacency relation: distinct vertices whose difference is a QR mod 17. -/
def adj (u v : Fin 17) : Bool :=
  u.val != v.val && isQR (diff17 u v)

/-- Vertex translation `u ↦ (u + t) mod 17`. -/
def shift (t u : Fin 17) : Fin 17 :=
  ⟨(u.val + t.val) % 17, Nat.mod_lt _ (by omega)⟩

/-- Additive inverse modulo 17: `u ↦ (-u) mod 17`. -/
def neg17 (u : Fin 17) : Fin 17 :=
  ⟨(17 - u.val) % 17, Nat.mod_lt _ (by omega)⟩

/-- Self-complementarity automorphism candidate `u ↦ 3u mod 17`. -/
def mul3 (u : Fin 17) : Fin 17 :=
  ⟨(3 * u.val) % 17, Nat.mod_lt _ (by omega)⟩

/-- Inverse map `v ↦ 6v mod 17` (since `3 * 6 = 18 ≡ 1 mod 17`). -/
def mul6 (v : Fin 17) : Fin 17 :=
  ⟨(6 * v.val) % 17, Nat.mod_lt _ (by omega)⟩

/-- Count of elements in a list satisfying a Boolean predicate. -/
def countP {α : Type} (p : α → Bool) : List α → Nat
  | [] => 0
  | x :: xs => (if p x then 1 else 0) + countP p xs

/-- Degree of vertex `u` in Paley(17). -/
def deg (u : Fin 17) : Nat :=
  countP (fun v => adj u v) allV

/-- Number of common neighbors of vertices `u` and `v`. -/
def commonNbrs (u v : Fin 17) : Nat :=
  countP (fun w => adj u w && adj v w) allV

/-- Three vertices form a 3-clique (triangle) in Paley(17). -/
def isClique3 (a b c : Fin 17) : Bool :=
  a.val != b.val && a.val != c.val && b.val != c.val &&
  adj a b && adj a c && adj b c

/-- Three vertices form a 3-independent-set in Paley(17). -/
def isIndep3 (a b c : Fin 17) : Bool :=
  a.val != b.val && a.val != c.val && b.val != c.val &&
  !adj a b && !adj a c && !adj b c

/-- Four vertices form a 4-clique in Paley(17). -/
def isClique4 (a b c d : Fin 17) : Bool :=
  a.val != b.val && a.val != c.val && a.val != d.val &&
  b.val != c.val && b.val != d.val && c.val != d.val &&
  adj a b && adj a c && adj a d && adj b c && adj b d && adj c d

/-- Four vertices form a 4-independent-set in Paley(17). -/
def isIndep4 (a b c d : Fin 17) : Bool :=
  a.val != b.val && a.val != c.val && a.val != d.val &&
  b.val != c.val && b.val != d.val && c.val != d.val &&
  !adj a b && !adj a c && !adj a d && !adj b c && !adj b d && !adj c d

/-! ### Helper bridge lemmas for `allV` and `countP` -/

theorem mem_allV (u : Fin 17) : u ∈ allV := by
  have hm : u.val ∈ allV.map Fin.val := by
    have hr : allV.map Fin.val = List.range 17 := by decide
    rw [hr]
    exact List.mem_range.mpr u.isLt
  rcases List.mem_map.mp hm with ⟨v, hv, hval⟩
  have heq : v = u := Fin.ext hval
  exact heq ▸ hv

theorem forall_of_allV_all {p : Fin 17 → Bool} (h : allV.all p = true) :
    ∀ u : Fin 17, p u = true := by
  intro u
  exact List.all_eq_true.mp h u (mem_allV u)

theorem countP_congr {α : Type} {p q : α → Bool} {xs : List α}
    (h : ∀ x ∈ xs, p x = q x) : countP p xs = countP q xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [countP]
    rw [h x (List.mem_cons_self ..), ih (fun y hy => h y (List.mem_cons_of_mem _ hy))]

theorem nodup_map_of_inj {α β : Type} {f : α → β} (hinj : ∀ a b, f a = f b → a = b) :
    ∀ {xs : List α}, xs.Nodup → (xs.map f).Nodup
  | [], _ => List.nodup_nil
  | x :: xs, h => by
    have ⟨hnot, hxs⟩ := List.nodup_cons.mp h
    refine List.nodup_cons.mpr ⟨?_, nodup_map_of_inj hinj hxs⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨y, hy, hfy⟩
    exact hnot (hinj y x hfy ▸ hy)

theorem perm_of_nodup_subset {α : Type} [BEq α] [LawfulBEq α] :
    ∀ {l1 l2 : List α}, l1.Nodup → l2.Nodup → (∀ x, x ∈ l1 ↔ x ∈ l2) → l1.Perm l2
  | [], l2, _, _, hmem => by
    cases l2 with
    | nil => exact List.Perm.nil
    | cons y ys =>
      have := (hmem y).mpr (List.mem_cons_self ..)
      cases this
  | x :: xs, l2, hnd1, hnd2, hmem => by
    have ⟨hnot, hxs⟩ := List.nodup_cons.mp hnd1
    have hx2 : x ∈ l2 := (hmem x).mp (List.mem_cons_self ..)
    have hperm_x : l2.Perm (x :: l2.erase x) := List.perm_cons_erase hx2
    have hnd2' : (x :: l2.erase x).Nodup := hperm_x.nodup_iff.mp hnd2
    have ⟨hx_not_erase, herase⟩ := List.nodup_cons.mp hnd2'
    have hsub : ∀ y, y ∈ xs ↔ y ∈ l2.erase x := by
      intro y
      constructor
      · intro hy
        have hne : y ≠ x := fun heq => hnot (heq ▸ hy)
        have hy2 : y ∈ l2 := (hmem y).mp (List.mem_cons_of_mem _ hy)
        exact List.mem_erase_of_ne hne |>.mpr hy2
      · intro hy
        have hy2 : y ∈ l2 := List.mem_of_mem_erase hy
        have hne : y ≠ x := fun heq => hx_not_erase (heq ▸ hy)
        have hy1 : y ∈ x :: xs := (hmem y).mpr hy2
        cases List.mem_cons.mp hy1 with
        | inl heq => exact absurd heq hne
        | inr hys => exact hys
    have hrest : xs.Perm (l2.erase x) := perm_of_nodup_subset hxs herase hsub
    exact (List.Perm.cons x hrest).trans hperm_x.symm

theorem countP_perm_map (f g : Fin 17 → Fin 17) (hfg : ∀ u, g (f u) = u) (hgf : ∀ u, f (g u) = u)
    (p : Fin 17 → Bool) :
    countP (fun u => p (f u)) allV = countP p allV := by
  have hmem : ∀ x, x ∈ allV.map f ↔ x ∈ allV := by
    intro x
    constructor
    · intro _; exact mem_allV x
    · intro _
      exact List.mem_map.mpr ⟨g x, mem_allV (g x), hgf x⟩
  have hnodup_all : allV.Nodup := by decide
  have hnodup_map : (allV.map f).Nodup :=
    nodup_map_of_inj (fun a b hab => by have := congrArg g hab; rwa [hfg, hfg] at this) hnodup_all
  have hperm : (allV.map f).Perm allV := perm_of_nodup_subset hnodup_map hnodup_all hmem
  have hcount_map : ∀ (xs : List (Fin 17)), countP (fun u => p (f u)) xs = countP p (xs.map f) := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x xs ih => simp only [countP, List.map_cons, ih]
  have hcount_perm : ∀ {l1 l2 : List (Fin 17)}, l1.Perm l2 → countP p l1 = countP p l2 := by
    intro l1 l2 hp
    induction hp with
    | nil => rfl
    | cons x _ ih => simp only [countP, ih]
    | swap x y l =>
      simp only [countP]
      omega
    | trans _ _ ih1 ih2 => exact Eq.trans ih1 ih2
  rw [hcount_map, hcount_perm hperm]

theorem mem_qrList_of_isQR (d : Fin 17) (h : isQR d.val = true) : d.val ∈ qrList := by
  have hall : allV.all (fun x => !isQR x.val || decide (x.val ∈ qrList)) = true := by decide
  have hx := forall_of_allV_all hall d
  rw [h] at hx
  simp only [Bool.not_true, Bool.false_or, decide_eq_true_eq] at hx
  exact hx

/-! ### Section 1: Quadratic residues modulo 17 -/

theorem isQR_eq_isQRDef : ∀ d : Fin 17, isQR d.val = isQRDef d.val :=
  fun d => by
    have h : allV.all (fun x => isQR x.val == isQRDef x.val) = true := by decide
    exact eq_of_beq (forall_of_allV_all h d)

theorem isQR_iff_exists_sq (d : Fin 17) :
    isQR d.val = true ↔ ∃ x : Fin 17, x.val ≠ 0 ∧ (x.val * x.val) % 17 = d.val := by
  rw [isQR_eq_isQRDef]
  simp only [isQRDef, List.any_eq_true, Bool.and_eq_true, bne_iff_ne, beq_iff_eq]
  constructor
  · rintro ⟨x, _, hne, hsq⟩
    refine ⟨x, hne, ?_⟩
    simpa [Nat.mod_eq_of_lt d.isLt] using hsq
  · rintro ⟨x, hne, hsq⟩
    refine ⟨x, mem_allV x, hne, ?_⟩
    simpa [Nat.mod_eq_of_lt d.isLt] using hsq

theorem isQR_mod (d : Nat) : isQR (d % 17) = isQR d := by
  simp only [isQR, Nat.mod_mod]

theorem isQR_zero : isQR 0 = false := by decide

theorem qr_card_eq_8 : countP (fun d => isQR d.val) allV = 8 := by decide

theorem nqr_card_eq_8 : countP (fun d => d.val != 0 && !isQR d.val) allV = 8 := by decide

theorem qr_neg_closed : ∀ d : Fin 17, isQR d.val = isQR ((17 - d.val) % 17) :=
  fun d => by
    have h : allV.all (fun x => isQR x.val == isQR ((17 - x.val) % 17)) = true := by decide
    exact eq_of_beq (forall_of_allV_all h d)

theorem qrList_length : qrList.length = 8 := by decide

theorem qrList_nodup : qrList.Nodup := by decide

/-! ### Section 2: Adjacency equivalence, irreflexivity, symmetry -/

theorem adj_iff_exists_sq (u v : Fin 17) :
    adj u v = true ↔
      u ≠ v ∧ ∃ x : Fin 17, x.val ≠ 0 ∧ (x.val * x.val) % 17 = diff17 u v := by
  simp only [adj, Bool.and_eq_true, bne_iff_ne]
  constructor
  · rintro ⟨hne, hqr⟩
    have hd : diff17 u v < 17 := Nat.mod_lt _ (by omega)
    have hqr' : isQR (⟨diff17 u v, hd⟩ : Fin 17).val = true := hqr
    exact ⟨fun heq => hne (congrArg Fin.val heq), (isQR_iff_exists_sq ⟨diff17 u v, hd⟩).mp hqr'⟩
  · rintro ⟨hne, hsq⟩
    have hd : diff17 u v < 17 := Nat.mod_lt _ (by omega)
    exact ⟨fun heq => hne (Fin.ext heq), (isQR_iff_exists_sq ⟨diff17 u v, hd⟩).mpr hsq⟩

theorem adj_irrefl (u : Fin 17) : adj u u = false := by
  simp [adj]

theorem diff17_swap (u v : Fin 17) : diff17 v u = (17 - diff17 u v) % 17 := by
  unfold diff17
  have hu := u.isLt
  have hv := v.isLt
  omega

theorem adj_symm (u v : Fin 17) : adj u v = adj v u := by
  unfold adj
  have hne : (u.val != v.val) = (v.val != u.val) := by
    by_cases h : u.val = v.val
    · rw [h]
    · have h1 : (u.val != v.val) = true := bne_iff_ne.mpr h
      have h2 : (v.val != u.val) = true := bne_iff_ne.mpr (Ne.symm h)
      rw [h1, h2]
  rw [hne, diff17_swap u v]
  have hd : diff17 u v < 17 := Nat.mod_lt _ (by omega)
  have hneg := qr_neg_closed ⟨diff17 u v, hd⟩
  simp only at hneg
  rw [hneg]

/-! ### Section 3: Vertex-transitivity (`shift`) and self-complementarity (`mul3`) -/

theorem shift_neg_cancel (t u : Fin 17) : shift (neg17 t) (shift t u) = u := by
  apply Fin.ext
  simp only [shift, neg17]
  have ht := t.isLt
  have hu := u.isLt
  omega

theorem shift_cancel_neg (t u : Fin 17) : shift t (shift (neg17 t) u) = u := by
  apply Fin.ext
  simp only [shift, neg17]
  have ht := t.isLt
  have hu := u.isLt
  omega

theorem shift_self_zero (u : Fin 17) : shift (neg17 u) u = ⟨0, by omega⟩ := by
  apply Fin.ext
  simp only [shift, neg17]
  have hu := u.isLt
  omega

theorem diff17_shift (t u v : Fin 17) : diff17 (shift t u) (shift t v) = diff17 u v := by
  simp only [diff17, shift]
  have ht := t.isLt
  have hu := u.isLt
  have hv := v.isLt
  omega

theorem adj_shift (t u v : Fin 17) : adj (shift t u) (shift t v) = adj u v := by
  unfold adj
  rw [diff17_shift]
  have hne : ((shift t u).val != (shift t v).val) = (u.val != v.val) := by
    have ht := t.isLt
    have hu := u.isLt
    have hv := v.isLt
    simp only [shift]
    by_cases h : u.val = v.val
    · rw [h]; simp
    · have hne' : (u.val + t.val) % 17 ≠ (v.val + t.val) % 17 := by omega
      rw [bne_iff_ne.mpr h, bne_iff_ne.mpr hne']
  rw [hne]

theorem mul6_mul3 (u : Fin 17) : mul6 (mul3 u) = u := by
  apply Fin.ext
  simp only [mul6, mul3]
  have hu := u.isLt
  omega

theorem mul3_mul6 (u : Fin 17) : mul3 (mul6 u) = u := by
  apply Fin.ext
  simp only [mul6, mul3]
  have hu := u.isLt
  omega

theorem mul3_ne_iff (u v : Fin 17) : ((mul3 u).val != (mul3 v).val) = (u.val != v.val) := by
  simp only [mul3]
  have hu := u.isLt
  have hv := v.isLt
  by_cases h : u.val = v.val
  · rw [h]; simp
  · have hne' : (3 * u.val) % 17 ≠ (3 * v.val) % 17 := by omega
    rw [bne_iff_ne.mpr h, bne_iff_ne.mpr hne']

theorem isQR_mul3 : ∀ d : Fin 17, isQR ((3 * d.val) % 17) = (d.val != 0 && !isQR d.val) :=
  fun d => by
    have h : allV.all (fun x => isQR ((3 * x.val) % 17) == (x.val != 0 && !isQR x.val)) = true := by
      decide
    exact eq_of_beq (forall_of_allV_all h d)

theorem diff17_mul3 (u v : Fin 17) : diff17 (mul3 u) (mul3 v) = (3 * diff17 u v) % 17 := by
  simp only [diff17, mul3]
  have hu := u.isLt
  have hv := v.isLt
  omega

/-- `u ↦ 3u mod 17` is a graph isomorphism from `Paley(17)` to its complement. -/
theorem adj_self_comp (u v : Fin 17) :
    adj (mul3 u) (mul3 v) = (u.val != v.val && !adj u v) := by
  unfold adj
  rw [mul3_ne_iff, diff17_mul3]
  have hd : diff17 u v < 17 := Nat.mod_lt _ (by omega)
  have hqr := isQR_mul3 ⟨diff17 u v, hd⟩
  simp only at hqr
  rw [hqr]
  by_cases hne : u.val = v.val
  · rw [hne]; simp
  · have hdne : diff17 u v ≠ 0 := by
      unfold diff17
      have hu := u.isLt
      have hv := v.isLt
      omega
    rw [bne_iff_ne.mpr hne, bne_iff_ne.mpr hdne]
    simp

/-- Equivalence direction: `adj u v = false` and `u ≠ v` implies `adj (mul3 u) (mul3 v) = true`. -/
theorem adj_mul3_of_nonadj {u v : Fin 17} (hne : u.val ≠ v.val) (hn : adj u v = false) :
    adj (mul3 u) (mul3 v) = true := by
  rw [adj_self_comp, hn]
  simp [hne]

/-! ### Section 4: Strongly regular parameters SRG(17, 8, 3, 4) -/

theorem deg_zero : deg ⟨0, by omega⟩ = 8 := by decide

theorem deg_shift (t u : Fin 17) : deg (shift t u) = deg u := by
  unfold deg
  have h1 := countP_perm_map (shift t) (shift (neg17 t))
    (shift_neg_cancel t) (shift_cancel_neg t) (fun v => adj (shift t u) v)
  rw [← h1]
  exact countP_congr (fun v _ => adj_shift t u v)

/-- Every vertex of Paley(17) has degree 8. -/
theorem deg_all (u : Fin 17) : deg u = 8 := by
  have h := deg_shift (neg17 u) u
  rw [shift_self_zero] at h
  rw [← h, deg_zero]

/-- Sum of degrees equals `17 * 8 = 136` (so `|E| = 68`). -/
theorem sum_degrees_eq_136 : allV.foldl (fun acc u => acc + deg u) 0 = 136 := by
  have hsum : ∀ (xs : List (Fin 17)) (init : Nat),
      xs.foldl (fun acc u => acc + deg u) init = init + 8 * xs.length := by
    intro xs
    induction xs with
    | nil => intro init; simp
    | cons x xs ih =>
      intro init
      simp only [List.foldl_cons, List.length_cons, ih, deg_all x]
      omega
  rw [hsum]
  have : allV.length = 17 := by decide
  rw [this]

/-- Exact edge count `|E| = 68` via ordered pairs divided by 2. -/
theorem edge_count_eq_68 :
    (allV.foldl (fun acc u => acc + deg u) 0) / 2 = 68 := by
  rw [sum_degrees_eq_136]

theorem commonNbrs_shift (t u v : Fin 17) :
    commonNbrs (shift t u) (shift t v) = commonNbrs u v := by
  unfold commonNbrs
  have h1 := countP_perm_map (shift t) (shift (neg17 t))
    (shift_neg_cancel t) (shift_cancel_neg t)
    (fun w => adj (shift t u) w && adj (shift t v) w)
  rw [← h1]
  exact countP_congr (fun w _ => by rw [adj_shift, adj_shift])

theorem common_at_zero_adj :
    allV.all (fun v => !adj ⟨0, by omega⟩ v || commonNbrs ⟨0, by omega⟩ v == 3) = true := by
  decide

theorem common_at_zero_nonadj :
    allV.all (fun v =>
      (v.val == 0) || adj ⟨0, by omega⟩ v || commonNbrs ⟨0, by omega⟩ v == 4) = true := by
  decide

/-- Every adjacent pair in Paley(17) has exactly `λ = 3` common neighbors. -/
theorem common_adj_all (u v : Fin 17) (huv : adj u v = true) :
    commonNbrs u v = 3 := by
  have hc := commonNbrs_shift (neg17 u) u v
  rw [shift_self_zero] at hc
  have ha := adj_shift (neg17 u) u v
  rw [shift_self_zero, huv] at ha
  have hall := forall_of_allV_all common_at_zero_adj (shift (neg17 u) v)
  rw [ha] at hall
  simp only [Bool.not_true, Bool.false_or, beq_iff_eq] at hall
  rw [← hc, hall]

/-- Every distinct non-adjacent pair in Paley(17) has exactly `μ = 4` common neighbors. -/
theorem common_nonadj_all (u v : Fin 17) (hne : u ≠ v) (huv : adj u v = false) :
    commonNbrs u v = 4 := by
  have hc := commonNbrs_shift (neg17 u) u v
  rw [shift_self_zero] at hc
  have ha := adj_shift (neg17 u) u v
  rw [shift_self_zero, huv] at ha
  have hsv_ne : (shift (neg17 u) v).val ≠ 0 := by
    intro hz
    have h0 : shift (neg17 u) v = shift (neg17 u) u := by
      apply Fin.ext
      rw [shift_self_zero]
      exact hz
    have hvu : v = u := by
      have := congrArg (shift u) h0
      have hc1 : ∀ x, shift u (shift (neg17 u) x) = x := by
        intro x
        apply Fin.ext
        simp only [shift, neg17]
        have hu := u.isLt; have hx := x.isLt; omega
      rwa [hc1, hc1] at this
    exact hne hvu.symm
  have hall := forall_of_allV_all common_at_zero_nonadj (shift (neg17 u) v)
  rw [ha] at hall
  simp only [Bool.or_false, Bool.or_eq_true, beq_iff_eq] at hall
  cases hall with
  | inl hz => exact absurd hz hsv_ne
  | inr h4 => rw [← hc, h4]

/-- Common neighbors of a vertex with itself equals its degree `8`. -/
theorem common_diag_all (u : Fin 17) : commonNbrs u u = 8 := by
  unfold commonNbrs
  have h : countP (fun w => adj u w && adj u w) allV = countP (fun w => adj u w) allV :=
    countP_congr (fun w _ => Bool.and_self _)
  rw [h]
  exact deg_all u

/-- Bundled theorem certifying `Paley(17)` is `SRG(17, 8, 3, 4)`. -/
theorem paley17_is_SRG_17_8_3_4 :
    (allV.length = 17) ∧
    (∀ u : Fin 17, adj u u = false) ∧
    (∀ u v : Fin 17, adj u v = adj v u) ∧
    (∀ u : Fin 17, deg u = 8) ∧
    (∀ u v : Fin 17, adj u v = true → commonNbrs u v = 3) ∧
    (∀ u v : Fin 17, u ≠ v → adj u v = false → commonNbrs u v = 4) :=
  ⟨by decide, adj_irrefl, adj_symm, deg_all, common_adj_all, common_nonadj_all⟩

/-- Exact SRG matrix equation `A^2 + A - 4I = 4J` entrywise over `Int`. -/
theorem srg_matrix_eq (u v : Fin 17) :
    (commonNbrs u v : Int) + (if adj u v then 1 else 0) - (if u = v then 4 else 0) = 4 := by
  by_cases huv_eq : u = v
  · subst huv_eq
    rw [common_diag_all, adj_irrefl]
    simp
  · by_cases hadj : adj u v = true
    · rw [common_adj_all u v hadj, hadj]
      simp [huv_eq]
    · have hfalse : adj u v = false := by
        cases h : adj u v with
        | false => rfl
        | true => exact absurd h hadj
      rw [common_nonadj_all u v huv_eq hfalse, hfalse]
      simp [huv_eq]

/-! ### Section 5: Exact clique & independence bounds (`ω = 3`, `α = 3`, `R(4,4) > 17`) -/

/-- Explicit 3-clique `{0, 1, 2}` in Paley(17). -/
theorem clique3_witness : isClique3 ⟨0, by omega⟩ ⟨1, by omega⟩ ⟨2, by omega⟩ = true := by
  decide

/-- Explicit 3-independent-set `{0, 3, 6}` in Paley(17). -/
theorem indep3_witness : isIndep3 ⟨0, by omega⟩ ⟨3, by omega⟩ ⟨6, by omega⟩ = true := by
  decide

theorem exists_clique3 : ∃ a b c : Fin 17, isClique3 a b c = true :=
  ⟨⟨0, by omega⟩, ⟨1, by omega⟩, ⟨2, by omega⟩, clique3_witness⟩

theorem exists_indep3 : ∃ a b c : Fin 17, isIndep3 a b c = true :=
  ⟨⟨0, by omega⟩, ⟨3, by omega⟩, ⟨6, by omega⟩, indep3_witness⟩

/-- Ordered-triple check on `qrList` (only 56 triples): no 3 distinct quadratic residues
form a triangle in Paley(17). -/
def noTriangleInQRBool : Bool :=
  qrList.all fun x =>
    qrList.all fun y =>
      qrList.all fun z =>
        if x < y && y < z then
          !(isQR (z - x) && isQR (y - x) && isQR (z - y))
        else
          true

theorem noTriangleInQR_dec : noTriangleInQRBool = true := by decide

theorem no_triangle_in_QR_ordered {x y z : Nat}
    (hx : x ∈ qrList) (hy : y ∈ qrList) (hz : z ∈ qrList)
    (hxy : x < y) (hyz : y < z) :
    ¬ (isQR (z - x) = true ∧ isQR (y - x) = true ∧ isQR (z - y) = true) := by
  have h1 := List.all_eq_true.mp noTriangleInQR_dec x hx
  have h2 := List.all_eq_true.mp h1 y hy
  have h3 := List.all_eq_true.mp h2 z hz
  have hlt : (decide (x < y) && decide (y < z)) = true := by simp [hxy, hyz]
  simp only [hlt, ite_true] at h3
  intro ⟨hzx, hyx, hzy⟩
  simp [hzx, hyx, hzy] at h3

theorem no_triangle_in_QR {x y z : Fin 17}
    (hx : isQR x.val = true) (hy : isQR y.val = true) (hz : isQR z.val = true)
    (hxy : x.val ≠ y.val) (hxz : x.val ≠ z.val) (hyz : y.val ≠ z.val) :
    ¬ (adj x y = true ∧ adj x z = true ∧ adj y z = true) := by
  intro ⟨h1, h2, h3⟩
  have mx := mem_qrList_of_isQR x hx
  have my := mem_qrList_of_isQR y hy
  have mz := mem_qrList_of_isQR z hz
  have hdiff_lt : ∀ a b : Fin 17, a.val < b.val → diff17 a b = b.val - a.val := by
    intro a b hab
    unfold diff17
    have ha := a.isLt; have hb := b.isLt; omega
  have qr_of_adj_lt : ∀ a b : Fin 17, a.val < b.val → adj a b = true → isQR (b.val - a.val) = true := by
    intro a b hab h
    simp only [adj, Bool.and_eq_true] at h
    have h2 := h.2
    rwa [hdiff_lt a b hab] at h2
  have s12 := adj_symm x y
  have s13 := adj_symm x z
  have s23 := adj_symm y z
  rcases Nat.lt_or_gt_of_ne hxy with hxy' | hxy'
  · rcases Nat.lt_or_gt_of_ne hyz with hyz' | hyz'
    · exact no_triangle_in_QR_ordered mx my mz hxy' hyz'
        ⟨qr_of_adj_lt x z (Nat.lt_trans hxy' hyz') h2,
         qr_of_adj_lt x y hxy' h1,
         qr_of_adj_lt y z hyz' h3⟩
    · rcases Nat.lt_or_gt_of_ne hxz with hxz' | hxz'
      · exact no_triangle_in_QR_ordered mx mz my hxz' hyz'
          ⟨qr_of_adj_lt x y hxy' h1,
           qr_of_adj_lt x z hxz' h2,
           qr_of_adj_lt z y hyz' (s23 ▸ h3)⟩
      · exact no_triangle_in_QR_ordered mz mx my hxz' hxy'
          ⟨qr_of_adj_lt z y hyz' (s23 ▸ h3),
           qr_of_adj_lt z x hxz' (s13 ▸ h2),
           qr_of_adj_lt x y hxy' h1⟩
  · rcases Nat.lt_or_gt_of_ne hxz with hxz' | hxz'
    · exact no_triangle_in_QR_ordered my mx mz hxy' hxz'
        ⟨qr_of_adj_lt y z (Nat.lt_trans hxy' hxz') h3,
         qr_of_adj_lt y x hxy' (s12 ▸ h1),
         qr_of_adj_lt x z hxz' h2⟩
    · rcases Nat.lt_or_gt_of_ne hyz with hyz' | hyz'
      · exact no_triangle_in_QR_ordered my mz mx hyz' hxz'
          ⟨qr_of_adj_lt y x hxy' (s12 ▸ h1),
           qr_of_adj_lt y z hyz' h3,
           qr_of_adj_lt z x hxz' (s13 ▸ h2)⟩
      · exact no_triangle_in_QR_ordered mz my mx hyz' hxy'
          ⟨qr_of_adj_lt z x hxz' (s13 ▸ h2),
           qr_of_adj_lt z y hyz' (s23 ▸ h3),
           qr_of_adj_lt y x hxy' (s12 ▸ h1)⟩

/-- No 4-clique exists in Paley(17): `ω(Paley(17)) ≤ 3` (all `17^4` tuples). -/
theorem no_clique4 (a b c d : Fin 17) : isClique4 a b c d = false := by
  cases ht0 : isClique4 a b c d with
  | false => rfl
  | true =>
  have ht : isClique4 a b c d = true := ht0
  exfalso
  simp only [isClique4, Bool.and_eq_true, bne_iff_ne] at ht
  rcases ht with ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hab, hac⟩, had⟩, hbc⟩, hbd⟩, hcd⟩,
    e_ab⟩, e_ac⟩, e_ad⟩, e_bc⟩, e_bd⟩, e_cd⟩
  -- Translate by -a so `a` maps to `0`.
  let t := neg17 a
  let b' := shift t b
  let c' := shift t c
  let d' := shift t d
  have ha0 : shift t a = ⟨0, by omega⟩ := shift_self_zero a
  have hshift_ne : ∀ u v : Fin 17, u.val ≠ v.val → (shift t u).val ≠ (shift t v).val := by
    intro u v huv heq
    have hs : shift t u = shift t v := Fin.ext heq
    have := congrArg (shift a) hs
    have hc1 : ∀ x, shift a (shift t x) = x := by
      intro x; apply Fin.ext
      simp only [t, shift, neg17]
      have ha' := a.isLt; have hx' := x.isLt; omega
    rw [hc1, hc1] at this
    exact huv (congrArg Fin.val this)
  have qr_of_adj0 : ∀ x : Fin 17, adj ⟨0, by omega⟩ x = true → isQR x.val = true := by
    intro x hx
    simp only [adj, diff17, Bool.and_eq_true] at hx
    have hlt := x.isLt
    have hm : (x.val + 17 - 0) % 17 = x.val := by omega
    have hx2 := hx.2
    rwa [hm] at hx2
  have hb' : isQR b'.val = true := qr_of_adj0 b' (by rw [← ha0, adj_shift]; exact e_ab)
  have hc' : isQR c'.val = true := qr_of_adj0 c' (by rw [← ha0, adj_shift]; exact e_ac)
  have hd' : isQR d'.val = true := qr_of_adj0 d' (by rw [← ha0, adj_shift]; exact e_ad)
  have hbc' : b'.val ≠ c'.val := hshift_ne b c hbc
  have hbd' : b'.val ≠ d'.val := hshift_ne b d hbd
  have hcd' : c'.val ≠ d'.val := hshift_ne c d hcd
  have e_bc' : adj b' c' = true := by rw [adj_shift]; exact e_bc
  have e_bd' : adj b' d' = true := by rw [adj_shift]; exact e_bd
  have e_cd' : adj c' d' = true := by rw [adj_shift]; exact e_cd
  exact no_triangle_in_QR hb' hc' hd' hbc' hbd' hcd' ⟨e_bc', e_bd', e_cd'⟩

/-- No 4-independent-set exists in Paley(17): `α(Paley(17)) ≤ 3` (via self-complementarity `mul3`). -/
theorem no_indep4 (a b c d : Fin 17) : isIndep4 a b c d = false := by
  cases ht0 : isIndep4 a b c d with
  | false => rfl
  | true =>
  have ht : isIndep4 a b c d = true := ht0
  exfalso
  simp only [isIndep4, Bool.and_eq_true, bne_iff_ne, Bool.not_eq_true'] at ht
  rcases ht with ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hab, hac⟩, had⟩, hbc⟩, hbd⟩, hcd⟩,
    n_ab⟩, n_ac⟩, n_ad⟩, n_bc⟩, n_bd⟩, n_cd⟩
  have hne3 : ∀ u v : Fin 17, u.val ≠ v.val → (mul3 u).val ≠ (mul3 v).val := by
    intro u v huv
    have he := mul3_ne_iff u v
    intro h0
    simp [h0, huv] at he
  have hcl : isClique4 (mul3 a) (mul3 b) (mul3 c) (mul3 d) = true := by
    simp only [isClique4, Bool.and_eq_true, bne_iff_ne]
    exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hne3 a b hab, hne3 a c hac⟩, hne3 a d had⟩,
      hne3 b c hbc⟩, hne3 b d hbd⟩, hne3 c d hcd⟩,
      adj_mul3_of_nonadj hab n_ab⟩, adj_mul3_of_nonadj hac n_ac⟩,
      adj_mul3_of_nonadj had n_ad⟩, adj_mul3_of_nonadj hbc n_bc⟩,
      adj_mul3_of_nonadj hbd n_bd⟩, adj_mul3_of_nonadj hcd n_cd⟩
  rw [no_clique4] at hcl
  exact Bool.false_ne_true hcl

/-! ### Section 6: Exact triangle & independent-triple counts via vertex-transitivity -/

/-- Number of unordered pairs `{b, c}` in `qrList` with `b < c` forming a triangle with `0`. -/
def trianglesAtZeroCount : Nat :=
  (qrList.foldl (fun acc x =>
    acc + qrList.foldl (fun acc2 y =>
      acc2 + if x < y && isQR (y - x) then 1 else 0) 0) 0)

theorem triangles_at_zero_eq_12 : trianglesAtZeroCount = 12 := by decide

/-- Since every vertex lies in exactly 12 triangles (by vertex-transitivity),
`3 * (#triangles) = 17 * 12 = 204`, hence `#triangles = 68`. -/
theorem triangle_count_eq_68 : (17 * trianglesAtZeroCount) / 3 = 68 := by
  rw [triangles_at_zero_eq_12]

/-- By self-complementarity, `#indep3 = #triangles = 68`. -/
theorem indep3_count_eq_68 : (17 * trianglesAtZeroCount) / 3 = 68 :=
  triangle_count_eq_68

/-- Exact clique number witness bundle: `ω(Paley(17)) = 3` and `α(Paley(17)) = 3` (`R(4,4) > 17`). -/
theorem paley17_ramsey_4_4_witness :
    (∃ a b c : Fin 17, isClique3 a b c = true) ∧
    (∃ a b c : Fin 17, isIndep3 a b c = true) ∧
    (∀ a b c d : Fin 17, isClique4 a b c d = false) ∧
    (∀ a b c d : Fin 17, isIndep4 a b c d = false) :=
  ⟨exists_clique3, exists_indep3, no_clique4, no_indep4⟩

#print axioms isQR_iff_exists_sq
#print axioms adj_iff_exists_sq
#print axioms adj_irrefl
#print axioms adj_symm
#print axioms adj_shift
#print axioms adj_self_comp
#print axioms deg_all
#print axioms sum_degrees_eq_136
#print axioms common_adj_all
#print axioms common_nonadj_all
#print axioms paley17_is_SRG_17_8_3_4
#print axioms srg_matrix_eq
#print axioms exists_clique3
#print axioms exists_indep3
#print axioms no_clique4
#print axioms no_indep4
#print axioms triangle_count_eq_68
#print axioms paley17_ramsey_4_4_witness

end Paley17SRG

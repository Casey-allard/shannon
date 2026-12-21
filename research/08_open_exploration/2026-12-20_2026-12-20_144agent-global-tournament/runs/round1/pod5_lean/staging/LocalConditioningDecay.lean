/-
  LocalConditioningDecay.lean

  Standalone pure Lean 4.32.2 formalization (core/Init only, zero external
  imports, zero `sorry`) of the Bucket 27 exact `(3/7)^d` local-conditioning
  decay theorem for the strong powers `C_7^{⊠ d}` of the 7-cycle `C_7`.

  Summary of proved results:
  1. `C_7` closed adjacency (`c7ClosedAdj`), cyclic shift vertex-transitivity,
     exact closed neighborhood size `|N[u]| = 3` for all `u : Fin 7`,
     non-neighborhood size `|V \ N[u]| = 4`, and exact induced `P_4` structure
     on `V(C_7) \ N[0] = {2, 3, 4, 5}`.
  2. Strong product `C_7^{⊠ d}` (`Vert7 d`) with exact bijection to coordinate
     functions `Fin d → Fin 7` (`toFn`/`ofFn` preserving closed adjacency),
     cyclic shift vertex-transitivity, complete duplicate-free vertex
     enumeration `allVert7 d` of length `7^d`, duplicate-free closed
     neighborhood list `closedNbrList x` of length `3^d`, and exact filter
     count `|(allVert7 d).filter (closedAdj x)| = 3^d` for every `x : Vert7 d`.
  3. Union bound for deleting `S.length` closed neighborhoods in `C_7^{⊠ d}`:
     `|(allVert7 d).filter (inAnyClosedNbr S)| ≤ S.length * 3^d`, and
     remaining vertex count lower bounds in both `Nat` and truncation-free
     `Int`:
       `7^d - (k - 1) * 3^d ≤ |(remainingVerts S)|`   (whenever `S.length ≤ k - 1`),
     plus exact equality `|(remainingVerts [zeroVert d])| = 7^d - 3^d` for
     single-vertex conditioning (`k = 2`).
  4. Cleared-denominator fraction inequality representing
       `remaining / 7^d ≥ 1 - (k - 1) * (3 / 7)^d`
     in exact `Int` arithmetic, strict monotonicity in `d` for `k ≥ 2`, and
     the vertex-transitive averaging implication for any relaxation ratio
     bounded between `remaining / 7^d` and `1`.
  5. Exact Archimedean `ε-D` convergence theorem (pure `Nat`/`Int`, zero
     `Real`/`log`/Mathlib) proving that for every fixed level `k : Nat` and
     every positive rational `p / q` (`p > 0`, `q > 0`), there exists `D : Nat`
     such that for all `d ≥ D`, `(k - 1) * 3^d * q < p * 7^d`, hence
       `1 - p / q < (7^d - (k - 1) * 3^d) / 7^d ≤ |V_rem| / 7^d ≤ 1`,
     and for every strict sub-`ϑ` target rate `(b - a) / b < 1` (`0 < a < b`),
     there exists `D : Nat` such that for all `d ≥ D`,
       `((b - a) / b)^d < 1 - (k - 1) * (3 / 7)^d ≤ |V_rem| / 7^d`
     (cleared denominators in exact `Int`), formally establishing why every
     fixed-level `k` hierarchy bound converges to `1` (root rate `ϑ(C_7)`).
  6. Exact finite-dimension certificates for `d = 1..7` (`k = 2, 3, 4`) and
     exact positivity thresholds.

  Bucket reference: MASTER_OBSTRUCTION_MAP_2026-12-20.md, Bucket 27 & §6 E1.
-/

namespace LocalConditioningDecay

/-! ## Section 1: Pure `Init` list & arithmetic helper lemmas -/

theorem length_flatMap_eq {α β : Type} (l : List α) (f : α → List β) (m : Nat)
    (hm : ∀ a, a ∈ l → (f a).length = m) :
    (l.flatMap f).length = l.length * m := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have ha : (f a).length = m := hm a (List.mem_cons_self ..)
    have hrest : (as.flatMap f).length = as.length * m :=
      ih (fun x hx => hm x (List.mem_cons_of_mem a hx))
    simp only [List.flatMap_cons, List.length_append, List.length_cons, ha, hrest]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem length_filter_or_le {α : Type} (l : List α) (p q : α → Bool) :
    (l.filter (fun x => p x || q x)).length ≤
    (l.filter p).length + (l.filter q).length := by
  induction l with
  | nil => simp
  | cons a as ih =>
    simp only [List.filter_cons]
    cases hp : p a <;> cases hq : q a <;> simp only [Bool.false_or, Bool.true_or,
      ↓reduceIte, Bool.false_eq_true, List.length_cons] <;> omega

theorem length_filter_false_add_true {α : Type} (l : List α) (p : α → Bool) :
    (l.filter (fun x => !p x)).length + (l.filter p).length = l.length := by
  induction l with
  | nil => simp
  | cons a as ih =>
    simp only [List.filter_cons]
    cases hp : p a <;> simp only [Bool.not_false, Bool.not_true,
      ↓reduceIte, Bool.false_eq_true, List.length_cons] <;> omega

theorem length_filter_mono {α : Type} (l : List α) (p q : α → Bool)
    (h : ∀ x, x ∈ l → p x = true → q x = true) :
    (l.filter p).length ≤ (l.filter q).length := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have hrest := ih (fun x hx => h x (List.mem_cons_of_mem a hx))
    simp only [List.filter_cons]
    cases hp : p a with
    | false =>
      cases hq : q a <;> simp only [Bool.false_eq_true, ↓reduceIte, List.length_cons] <;> omega
    | true =>
      have hq : q a = true := h a (List.mem_cons_self ..) hp
      rw [hq]
      simp only [↓reduceIte, List.length_cons]
      omega

theorem length_filter_congr {α : Type} (l : List α) (p q : α → Bool)
    (h : ∀ x, x ∈ l → p x = q x) :
    (l.filter p).length = (l.filter q).length := by
  have h1 := length_filter_mono l p q (fun x hx hp => by rw [← h x hx]; exact hp)
  have h2 := length_filter_mono l q p (fun x hx hq => by rw [h x hx]; exact hq)
  omega

theorem length_filter_const_false {α : Type} (l : List α) (b : Bool) (hb : b = false) :
    (l.filter (fun _ => b)).length = 0 := by
  subst hb
  induction l with
  | nil => simp
  | cons _ as ih => simp [ih]

theorem length_filter_const_true {α : Type} (l : List α) :
    (l.filter (fun _ => true)).length = l.length := by
  induction l with
  | nil => simp
  | cons _ as ih => simp [ih]

theorem length_filter_map_prod {α β : Type} (l : List β) (a : α) (p : α → Bool) (q : β → Bool) :
    ((l.map (fun b => (a, b))).filter (fun x => p x.1 && q x.2)).length =
    if p a then (l.filter q).length else 0 := by
  cases hp : p a with
  | false =>
    simp only [Bool.false_eq_true, ↓reduceIte]
    induction l with
    | nil => simp
    | cons b bs ih =>
      simp only [List.map_cons, List.filter_cons, hp, Bool.false_and,
        Bool.false_eq_true, ↓reduceIte, ih]
  | true =>
    simp only [↓reduceIte]
    induction l with
    | nil => simp
    | cons b bs ih =>
      simp only [List.map_cons, List.filter_cons, hp, Bool.true_and]
      cases hq : q b <;> simp only [Bool.false_eq_true, ↓reduceIte, List.length_cons, ih]

theorem length_filter_flatMap_prod {α β : Type} (la : List α) (lb : List β)
    (p : α → Bool) (q : β → Bool) :
    ((la.flatMap (fun a => lb.map (fun b => (a, b)))).filter (fun x => p x.1 && q x.2)).length =
    (la.filter p).length * (lb.filter q).length := by
  induction la with
  | nil => simp
  | cons a as ih =>
    simp only [List.flatMap_cons, List.filter_append, List.length_append,
      length_filter_map_prod, ih, List.filter_cons]
    cases hp : p a with
    | false => simp
    | true =>
      simp only [↓reduceIte, List.length_cons]
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem nodup_map_of_inj {α β : Type} {f : α → β} {l : List α}
    (hinj : ∀ x y, f x = f y → x = y) (hnd : l.Nodup) :
    (l.map f).Nodup := by
  induction hnd with
  | nil => exact List.Pairwise.nil
  | cons hnot _ ih =>
    apply List.Pairwise.cons
    · intro y hy
      rw [List.mem_map] at hy
      rcases hy with ⟨x, hx, hfx⟩
      intro heq
      exact hnot x hx (hinj _ _ (heq.trans hfx.symm))
    · exact ih

theorem nodup_flatMap_pair {α β : Type} (la : List α) (f : α → List β)
    (hda : la.Nodup)
    (hdf : ∀ a, a ∈ la → (f a).Nodup)
    (hdisj : ∀ a₁ a₂, a₁ ∈ la → a₂ ∈ la → a₁ ≠ a₂ → ∀ b, b ∈ f a₁ → b ∈ f a₂ → False) :
    (la.flatMap f).Nodup := by
  induction la with
  | nil => exact List.Pairwise.nil
  | cons a as ih =>
    rw [List.nodup_cons] at hda
    rcases hda with ⟨hnot, hnd_as⟩
    simp only [List.flatMap_cons]
    have hnd_a : (f a).Nodup := hdf a (List.mem_cons_self ..)
    have hnd_rest : (as.flatMap f).Nodup :=
      ih hnd_as
         (fun x hx => hdf x (List.mem_cons_of_mem a hx))
         (fun x y hx hy hne => hdisj x y (List.mem_cons_of_mem a hx) (List.mem_cons_of_mem a hy) hne)
    rw [List.nodup_append]
    refine ⟨hnd_a, hnd_rest, ?_⟩
    intro b₁ hb₁ b₂ hb₂ heq
    rw [List.mem_flatMap] at hb₂
    rcases hb₂ with ⟨a', ha', hb₂'⟩
    have hne : a ≠ a' := fun h => hnot (h ▸ ha')
    exact hdisj a a' (List.mem_cons_self ..) (List.mem_cons_of_mem a ha') hne b₁ hb₁ (heq ▸ hb₂')

/-- Strict exponential beats linear: `d < 2^d` for all `d : Nat`. -/
theorem lt_two_pow (d : Nat) : d < 2 ^ d := by
  induction d with
  | zero => decide
  | succ n ih =>
    have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
      rw [Nat.pow_succ]; omega
    omega

/-- Elementary Bernoulli inequality in `Nat`:
    `a^d + d * a^(d - 1) * b ≤ (a + b)^d` (written without subtraction as
    `a^d + d * c * a^(d-1) ≤ (a + c)^d` for `d ≥ 1`, and for all `d`:
    `a^d + d * c ≤ (a + c)^d` whenever `a ≥ 1`). -/
theorem bernoulli_nat (a c d : Nat) (ha : 1 ≤ a) :
    a ^ d + d * c ≤ (a + c) ^ d := by
  induction d with
  | zero => simp
  | succ n ih =>
    have hpow_a : 1 ≤ a ^ n := Nat.one_le_pow n a ha
    have h1 : (a + c) ^ (n + 1) = (a + c) ^ n * (a + c) := Nat.pow_succ ..
    have h2 : a ^ (n + 1) = a ^ n * a := Nat.pow_succ ..
    have hmul : (a ^ n + n * c) * (a + c) ≤ (a + c) ^ n * (a + c) :=
      Nat.mul_le_mul_right (a + c) ih
    have hexp : (a ^ n + n * c) * (a + c) = a ^ n * a + a ^ n * c + n * c * (a + c) := by
      rw [Nat.add_mul, Nat.mul_add]
    have hterm1 : c ≤ a ^ n * c := by
      simpa [Nat.one_mul] using Nat.mul_le_mul_right c hpow_a
    have hterm2 : n * c ≤ n * c * (a + c) := by
      have hac : 1 ≤ a + c := by omega
      simpa [Nat.mul_one] using Nat.mul_le_mul_left (n * c) hac
    have hsucc : (n + 1) * c = n * c + c := by
      rw [Nat.add_mul, Nat.one_mul]
    omega

/-- Geometric growth separation: for any `a, b, m : Nat` with `0 < a` and `a < b`,
    there exists `D : Nat` such that for all `d ≥ D`, `m * (b - a)^d < b^d`. -/
theorem pow_ratio_lt_inv (a b m : Nat) (ha : 0 < a) (hab : a < b) :
    ∃ D : Nat, ∀ d, D ≤ d → m * (b - a) ^ d < b ^ d := by
  have hsum : (b - a) + a = b := by omega
  refine ⟨m * (b - a) + 1, ?_⟩
  intro d hd
  have hbern : ∀ n : Nat, (b - a) ^ (n + 1) + (n + 1) * a * (b - a) ^ n ≤ b ^ (n + 1) := by
    intro n
    induction n with
    | zero =>
      simp only [Nat.pow_zero, Nat.mul_one]
      have h1 : (b - a) ^ 1 = b - a := Nat.pow_one _
      have h2 : b ^ 1 = b := Nat.pow_one _
      rw [h1, h2]
      omega
    | succ r ihr =>
      let c := b - a
      change (c ^ (r + 1) + (r + 1) * a * c ^ r) ≤ b ^ (r + 1) at ihr
      change c ^ (r + 2) + (r + 2) * a * c ^ (r + 1) ≤ b ^ (r + 2)
      have hstep_le : (c ^ (r + 1) + (r + 1) * a * c ^ r) * b ≤ b ^ (r + 2) := by
        rw [Nat.pow_succ b (r + 1)]
        exact Nat.mul_le_mul_right b ihr
      have hdist :
          (c ^ (r + 1) + (r + 1) * a * c ^ r) * b
          = c ^ (r + 2) + (r + 2) * a * c ^ (r + 1) + (r + 1) * a * a * c ^ r := by
        have hb_eq : b = c + a := hsum.symm
        calc
          (c ^ (r + 1) + (r + 1) * a * c ^ r) * b
            = (c ^ (r + 1) + (r + 1) * a * c ^ r) * (c + a) := by rw [hb_eq]
          _ = c ^ (r + 1) * c + c ^ (r + 1) * a
              + ((r + 1) * a * c ^ r * c + (r + 1) * a * c ^ r * a) := by
                rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
          _ = c ^ (r + 2) + a * c ^ (r + 1)
              + (r + 1) * a * c ^ (r + 1) + (r + 1) * a * a * c ^ r := by
                have p1 : c ^ (r + 1) * c = c ^ (r + 2) := (Nat.pow_succ c (r + 1)).symm
                have p2 : c ^ (r + 1) * a = a * c ^ (r + 1) := Nat.mul_comm ..
                have p3 : (r + 1) * a * c ^ r * c = (r + 1) * a * c ^ (r + 1) := by
                  rw [Nat.mul_assoc ((r + 1) * a) (c ^ r) c, ← Nat.pow_succ c r]
                have p4 : (r + 1) * a * c ^ r * a = (r + 1) * a * a * c ^ r := by
                  rw [Nat.mul_assoc ((r + 1) * a) (c ^ r) a, Nat.mul_comm (c ^ r) a,
                      ← Nat.mul_assoc ((r + 1) * a) a (c ^ r)]
                rw [p1, p2, p3, p4, ← Nat.add_assoc]
          _ = c ^ (r + 2) + (r + 2) * a * c ^ (r + 1) + (r + 1) * a * a * c ^ r := by
                have hcomb : a * c ^ (r + 1) + (r + 1) * a * c ^ (r + 1)
                    = (r + 2) * a * c ^ (r + 1) := by
                  rw [show r + 2 = 1 + (r + 1) by omega]
                  rw [Nat.add_mul 1 (r + 1) a, Nat.one_mul a, Nat.add_mul a ((r + 1) * a) (c ^ (r + 1))]
                rw [Nat.add_assoc (c ^ (r + 2)), hcomb]
      have hdrop : c ^ (r + 2) + (r + 2) * a * c ^ (r + 1)
          ≤ (c ^ (r + 1) + (r + 1) * a * c ^ r) * b := by
        rw [hdist]
        exact Nat.le_add_right _ _
      exact Nat.le_trans hdrop hstep_le
  cases d with
  | zero => omega
  | succ n =>
    have hb := hbern n
    have hcoeff : m * (b - a) < (n + 1) * a := by
      have h1 : m * (b - a) < n + 1 := by omega
      have h2 : n + 1 ≤ (n + 1) * a := by
        simpa [Nat.mul_one] using Nat.mul_le_mul_left (n + 1) ha
      omega
    have hpos_pow : 0 < (b - a) ^ n := Nat.pow_pos (by omega)
    have hlt : m * (b - a) * (b - a) ^ n < (n + 1) * a * (b - a) ^ n :=
      Nat.mul_lt_mul_of_pos_right hcoeff hpos_pow
    have hpow_eq : m * (b - a) ^ (n + 1) = m * (b - a) * (b - a) ^ n := by
      rw [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm ((b - a) ^ n) (b - a), ← Nat.mul_assoc]
    omega


/-! ## Section 2: Exact `C_7` geometry, vertex-transitivity, and `N[0]` / `P_4` -/

/-- All 7 vertices of `C_7` in canonical cyclic order `0, 1, ..., 6`. -/
def allFin7 : List (Fin 7) := [0, 1, 2, 3, 4, 5, 6]

theorem length_allFin7 : allFin7.length = 7 := by decide
theorem nodup_allFin7 : allFin7.Nodup := by decide
theorem mem_allFin7 (u : Fin 7) : u ∈ allFin7 := by
  revert u; decide

/-- Closed adjacency in `C_7`: `u = v` or `{u, v}` is an edge of `C_7`. -/
def c7ClosedAdj (u v : Fin 7) : Bool :=
  (u.val == v.val) || ((u.val + 1) % 7 == v.val) || ((v.val + 1) % 7 == u.val)

/-- Strict adjacency in `C_7`: distinct vertices with cyclic distance 1. -/
def c7Adj (u v : Fin 7) : Bool :=
  (u.val != v.val) && c7ClosedAdj u v

/-- Cyclic shift automorphism of `C_7`: `u ↦ (u + s) mod 7`. -/
def shift7 (s u : Fin 7) : Fin 7 :=
  ⟨(u.val + s.val) % 7, Nat.mod_lt _ (by decide)⟩

theorem c7ClosedAdj_refl (u : Fin 7) : c7ClosedAdj u u = true := by
  revert u; decide

theorem c7ClosedAdj_symm (u v : Fin 7) : c7ClosedAdj u v = c7ClosedAdj v u := by
  revert u v; decide

theorem c7ClosedAdj_diff_iff (u v : Fin 7) :
    c7ClosedAdj u v = true ↔
      (v.val + 7 - u.val) % 7 = 0 ∨
      (v.val + 7 - u.val) % 7 = 1 ∨
      (v.val + 7 - u.val) % 7 = 6 := by
  revert u v; decide

theorem shift7_preserves_c7ClosedAdj (s u v : Fin 7) :
    c7ClosedAdj (shift7 s u) (shift7 s v) = c7ClosedAdj u v := by
  revert s u v; decide

theorem shift7_inverse (s u : Fin 7) :
    shift7 ⟨(7 - s.val) % 7, Nat.mod_lt _ (by decide)⟩ (shift7 s u) = u := by
  revert s u; decide

/-- Explicit closed neighborhood of `u` in `C_7`: `{u - 1, u, u + 1} mod 7`. -/
def c7ClosedNbr (u : Fin 7) : List (Fin 7) :=
  [shift7 ⟨6, by decide⟩ u, u, shift7 ⟨1, by decide⟩ u]

theorem length_c7ClosedNbr (u : Fin 7) : (c7ClosedNbr u).length = 3 := by
  revert u; decide

theorem nodup_c7ClosedNbr (u : Fin 7) : (c7ClosedNbr u).Nodup := by
  revert u; decide

theorem mem_c7ClosedNbr_iff (u v : Fin 7) :
    v ∈ c7ClosedNbr u ↔ c7ClosedAdj u v = true := by
  revert u v; decide

/-- Exact count: every vertex `u ∈ V(C_7)` has `|N[u]| = 3`. -/
theorem c7_closedNbr_card (u : Fin 7) :
    (allFin7.filter (c7ClosedAdj u)).length = 3 := by
  revert u; decide

/-- Exact count: every vertex `u ∈ V(C_7)` has `|V(C_7) \ N[u]| = 4`. -/
theorem c7_nonClosedNbr_card (u : Fin 7) :
    (allFin7.filter (fun v => !c7ClosedAdj u v)).length = 4 := by
  revert u; decide

/-- Explicit closed neighborhood of `0` in `C_7` is `{6, 0, 1}`. -/
theorem c7_closedNbr_zero : c7ClosedNbr 0 = [6, 0, 1] := by decide

/-- Explicit non-neighborhood of `0` in `C_7` is `{2, 3, 4, 5}`. -/
def c7NonNbrZero : List (Fin 7) :=
  allFin7.filter (fun v => !c7ClosedAdj 0 v)

theorem c7_nonNbrZero_eq : c7NonNbrZero = [2, 3, 4, 5] := by decide
theorem c7_nonNbrZero_card : c7NonNbrZero.length = 4 := by decide

/-- The induced subgraph on `V(C_7) \ N[0] = {2, 3, 4, 5}` is exactly `P_4`:
    two distinct vertices in `{2, 3, 4, 5}` are adjacent iff `|u - v| = 1`. -/
theorem c7_nonNbrZero_is_P4 (u v : Fin 7)
    (hu : u ∈ c7NonNbrZero) (hv : v ∈ c7NonNbrZero) :
    c7Adj u v = true ↔ (u.val + 1 = v.val ∨ v.val + 1 = u.val) := by
  revert u v hu hv; decide


/-! ## Section 3: Strong product `C_7^{⊠ d}` and exact `|N[x]| = 3^d` out of `7^d` -/

/-- Vertices of the strong power `C_7^{⊠ d}`, defined inductively so enumeration
    and cardinality proofs are completely constructive and axiom-free. -/
abbrev Vert7 : Nat → Type
  | 0     => Unit
  | d + 1 => Fin 7 × Vert7 d

/-- Origin vertex `0 = (0, ..., 0)` in `C_7^{⊠ d}`. -/
def zeroVert : (d : Nat) → Vert7 d
  | 0     => ()
  | d + 1 => (0, zeroVert d)

/-- Closed adjacency in `C_7^{⊠ d}`: coordinate-wise closed adjacency in `C_7`. -/
def closedAdj : {d : Nat} → Vert7 d → Vert7 d → Bool
  | 0,     _,       _       => true
  | _ + 1, (u, us), (v, vs) => c7ClosedAdj u v && closedAdj us vs

/-- Strict adjacency in `C_7^{⊠ d}`: distinct vertices that are closed-adjacent. -/
def strictAdj : {d : Nat} → Vert7 d → Vert7 d → Bool
  | 0,     _,       _       => false
  | _ + 1, (u, us), (v, vs) =>
      (c7ClosedAdj u v && closedAdj us vs) && ((u.val != v.val) || strictAdj us vs)

/-- Coordinate projection `Vert7 d → (Fin d → Fin 7)`. -/
def toFn : {d : Nat} → Vert7 d → (Fin d → Fin 7)
  | 0,     _,       i => Fin.elim0 i
  | _ + 1, (u, us), i => Fin.cases u (toFn us) i

/-- Inverse coordinate packing `(Fin d → Fin 7) → Vert7 d`. -/
def ofFn : {d : Nat} → (Fin d → Fin 7) → Vert7 d
  | 0,     _ => ()
  | _ + 1, f => (f 0, ofFn (fun i => f i.succ))

theorem ofFn_toFn : ∀ {d : Nat} (x : Vert7 d), ofFn (toFn x) = x
  | 0,     ()      => rfl
  | _ + 1, (u, us) => by
      simp only [toFn, ofFn, Fin.cases_zero, Fin.cases_succ]
      rw [ofFn_toFn us]

theorem toFn_ofFn : ∀ {d : Nat} (f : Fin d → Fin 7) (i : Fin d), toFn (ofFn f) i = f i
  | 0,     _, i => Fin.elim0 i
  | _ + 1, f, i => by
      refine Fin.cases ?_ ?_ i
      · simp [ofFn, toFn]
      · intro j
        simp only [ofFn, toFn, Fin.cases_succ]
        exact toFn_ofFn (fun k => f k.succ) j

/-- `closedAdj` on `Vert7 d` agrees identically with coordinate-wise `c7ClosedAdj`
    on `Fin d → Fin 7` (the standard definition of the strong power `C_7^{⊠ d}`). -/
theorem closedAdj_iff_coordwise : ∀ {d : Nat} (x y : Vert7 d),
    closedAdj x y = true ↔ ∀ i : Fin d, c7ClosedAdj (toFn x i) (toFn y i) = true
  | 0,     (),      ()      => by
      constructor
      · intro _ i; exact Fin.elim0 i
      · intro _; rfl
  | _ + 1, (u, us), (v, vs) => by
      simp only [closedAdj, Bool.and_eq_true, closedAdj_iff_coordwise us vs]
      constructor
      · rintro ⟨hhead, htail⟩ i
        refine Fin.cases ?_ ?_ i
        · simpa [toFn] using hhead
        · intro j; simpa [toFn] using htail j
      · intro hall
        refine ⟨?_, ?_⟩
        · simpa [toFn] using hall 0
        · intro j; simpa [toFn] using hall j.succ

/-- Cyclic shift automorphism on `C_7^{⊠ d}` proving vertex-transitivity. -/
def shiftVert : {d : Nat} → Vert7 d → Vert7 d → Vert7 d
  | 0,     _,       _       => ()
  | _ + 1, (s, ss), (u, us) => (shift7 s u, shiftVert ss us)

/-- Coordinate-wise additive inverse in `ℤ_7^d`. -/
def negVert : {d : Nat} → Vert7 d → Vert7 d
  | 0,     _       => ()
  | _ + 1, (s, ss) => (⟨(7 - s.val) % 7, Nat.mod_lt _ (by decide)⟩, negVert ss)

theorem shiftVert_preserves_closedAdj : ∀ {d : Nat} (s x y : Vert7 d),
    closedAdj (shiftVert s x) (shiftVert s y) = closedAdj x y
  | 0,     (),      (),      ()      => rfl
  | _ + 1, (s, ss), (u, us), (v, vs) => by
      simp only [shiftVert, closedAdj, shift7_preserves_c7ClosedAdj,
        shiftVert_preserves_closedAdj ss us vs]

theorem shiftVert_inverse : ∀ {d : Nat} (s x : Vert7 d),
    shiftVert (negVert s) (shiftVert s x) = x
  | 0,     (),      ()      => rfl
  | _ + 1, (s, ss), (u, us) => by
      simp only [negVert, shiftVert, shift7_inverse, shiftVert_inverse ss us]

theorem closedAdj_refl : ∀ {d : Nat} (x : Vert7 d), closedAdj x x = true
  | 0,     ()      => rfl
  | _ + 1, (u, us) => by simp [closedAdj, c7ClosedAdj_refl, closedAdj_refl us]

theorem closedAdj_symm : ∀ {d : Nat} (x y : Vert7 d), closedAdj x y = closedAdj y x
  | 0,     (),      ()      => rfl
  | _ + 1, (u, us), (v, vs) => by
      simp [closedAdj, c7ClosedAdj_symm, closedAdj_symm us vs]

/-- Complete duplicate-free enumeration of all vertices of `C_7^{⊠ d}`. -/
def allVert7 : (d : Nat) → List (Vert7 d)
  | 0     => [()]
  | d + 1 => allFin7.flatMap (fun u => (allVert7 d).map (fun vs => (u, vs)))

theorem mem_allVert7 : ∀ {d : Nat} (v : Vert7 d), v ∈ allVert7 d
  | 0,     ()      => by simp [allVert7]
  | _ + 1, (u, us) => by
      simp only [allVert7, List.mem_flatMap, List.mem_map]
      exact ⟨u, mem_allFin7 u, us, mem_allVert7 us, rfl⟩

theorem nodup_allVert7 : ∀ (d : Nat), (allVert7 d).Nodup
  | 0     => by simp [allVert7]
  | d + 1 => by
      simp only [allVert7]
      apply nodup_flatMap_pair allFin7 _ nodup_allFin7
      · intro u _
        exact nodup_map_of_inj (fun _ _ h => (Prod.mk.inj h).2) (nodup_allVert7 d)
      · intro u₁ u₂ _ _ hne _ hb₁ hb₂
        rw [List.mem_map] at hb₁ hb₂
        rcases hb₁ with ⟨_, _, h1⟩
        rcases hb₂ with ⟨_, _, h2⟩
        exact hne (Prod.mk.inj (h1.trans h2.symm)).1

/-- Exact vertex count: `|V(C_7^{⊠ d})| = 7^d`. -/
theorem length_allVert7 : ∀ (d : Nat), (allVert7 d).length = 7 ^ d
  | 0     => by simp [allVert7]
  | d + 1 => by
      simp only [allVert7]
      rw [length_flatMap_eq allFin7 _ (7 ^ d)]
      · rw [length_allFin7, Nat.pow_succ, Nat.mul_comm]
      · intro u _
        rw [List.length_map, length_allVert7 d]

/-- Explicit duplicate-free enumeration of the closed neighborhood `N[x]` in `C_7^{⊠ d}`. -/
def closedNbrList : {d : Nat} → Vert7 d → List (Vert7 d)
  | 0,     _       => [()]
  | _ + 1, (u, us) => (c7ClosedNbr u).flatMap (fun v => (closedNbrList us).map (fun vs => (v, vs)))

theorem mem_closedNbrList_iff : ∀ {d : Nat} (x y : Vert7 d),
    y ∈ closedNbrList x ↔ closedAdj x y = true
  | 0,     (),      ()      => by simp [closedNbrList, closedAdj]
  | _ + 1, (u, us), (v, vs) => by
      simp only [closedNbrList, List.mem_flatMap, List.mem_map, closedAdj, Bool.and_eq_true]
      constructor
      · rintro ⟨v', hv', vs', hvs', heq⟩
        rcases Prod.mk.inj heq with ⟨rfl, rfl⟩
        exact ⟨(mem_c7ClosedNbr_iff u v').mp hv', (mem_closedNbrList_iff us vs').mp hvs'⟩
      · rintro ⟨hv, hvs⟩
        exact ⟨v, (mem_c7ClosedNbr_iff u v).mpr hv, vs, (mem_closedNbrList_iff us vs).mpr hvs, rfl⟩

theorem nodup_closedNbrList : ∀ {d : Nat} (x : Vert7 d), (closedNbrList x).Nodup
  | 0,     ()      => by simp [closedNbrList]
  | _ + 1, (u, us) => by
      simp only [closedNbrList]
      apply nodup_flatMap_pair (c7ClosedNbr u) _ (nodup_c7ClosedNbr u)
      · intro v _
        exact nodup_map_of_inj (fun _ _ h => (Prod.mk.inj h).2) (nodup_closedNbrList us)
      · intro v₁ v₂ _ _ hne _ hb₁ hb₂
        rw [List.mem_map] at hb₁ hb₂
        rcases hb₁ with ⟨_, _, h1⟩
        rcases hb₂ with ⟨_, _, h2⟩
        exact hne (Prod.mk.inj (h1.trans h2.symm)).1

/-- Exact cardinality of the explicit closed neighborhood list: `|N[x]| = 3^d`. -/
theorem length_closedNbrList : ∀ {d : Nat} (x : Vert7 d), (closedNbrList x).length = 3 ^ d
  | 0,     ()      => by simp [closedNbrList]
  | d + 1, (u, us) => by
      simp only [closedNbrList]
      rw [length_flatMap_eq (c7ClosedNbr u) _ (3 ^ d)]
      · rw [length_c7ClosedNbr u, Nat.pow_succ, Nat.mul_comm]
      · intro v _
        rw [List.length_map, length_closedNbrList us]

/-- Exact filtered count over `allVert7 d`: for every vertex `x ∈ V(C_7^{⊠ d})`,
    the closed neighborhood `N[x]` contains exactly `3^d` vertices out of `7^d`. -/
theorem closedNbr_filter_length : ∀ {d : Nat} (x : Vert7 d),
    ((allVert7 d).filter (fun v => closedAdj x v)).length = 3 ^ d
  | 0,     ()      => by simp [allVert7, closedAdj]
  | d + 1, (u, us) => by
      simp only [allVert7, closedAdj]
      rw [length_filter_flatMap_prod allFin7 (allVert7 d) (c7ClosedAdj u) (closedAdj us)]
      rw [c7_closedNbr_card u, closedNbr_filter_length us, Nat.pow_succ, Nat.mul_comm]

/-- Specialization to the origin: `|N[0]| = 3^d` in `C_7^{⊠ d}`. -/
theorem closedNbr_zero_card (d : Nat) :
    ((allVert7 d).filter (fun v => closedAdj (zeroVert d) v)).length = 3 ^ d :=
  closedNbr_filter_length (zeroVert d)

/-- Exact count of non-neighbors of any vertex `x` in `C_7^{⊠ d}`:
    `|V(C_7^{⊠ d}) \ N[x]| = 7^d - 3^d`. -/
theorem nonClosedNbr_filter_length {d : Nat} (x : Vert7 d) :
    ((allVert7 d).filter (fun v => !closedAdj x v)).length = 7 ^ d - 3 ^ d := by
  have hsum := length_filter_false_add_true (allVert7 d) (fun v => closedAdj x v)
  rw [closedNbr_filter_length x, length_allVert7 d] at hsum
  omega

/-- Exact count in `Int` (no subtraction truncation):
    `|V(C_7^{⊠ d}) \ N[x]| = 7^d - 3^d`. -/
theorem nonClosedNbr_filter_length_int {d : Nat} (x : Vert7 d) :
    (((allVert7 d).filter (fun v => !closedAdj x v)).length : Int) =
      (7 : Int) ^ d - (3 : Int) ^ d := by
  have hsum := length_filter_false_add_true (allVert7 d) (fun v => closedAdj x v)
  rw [closedNbr_filter_length x, length_allVert7 d] at hsum
  have hsum_int :
      (((allVert7 d).filter (fun v => !closedAdj x v)).length : Int) + ((3 ^ d : Nat) : Int)
      = ((7 ^ d : Nat) : Int) := by
    exact_mod_cast hsum
  have h3 : ((3 ^ d : Nat) : Int) = (3 : Int) ^ d := by exact_mod_cast rfl
  have h7 : ((7 ^ d : Nat) : Int) = (7 : Int) ^ d := by exact_mod_cast rfl
  omega


/-! ## Section 4: Deleting `k - 1` closed neighborhoods (union bound) -/

/-- Predicate: `v` belongs to the union `⋃_{x ∈ S} N[x]` of closed neighborhoods. -/
def inAnyClosedNbr {d : Nat} (S : List (Vert7 d)) (v : Vert7 d) : Bool :=
  S.any (fun x => closedAdj x v)

/-- Remaining vertices after deleting the closed neighborhoods of all vertices in `S`. -/
def remainingVerts {d : Nat} (S : List (Vert7 d)) : List (Vert7 d) :=
  (allVert7 d).filter (fun v => !inAnyClosedNbr S v)

/-- Every remaining vertex is non-adjacent (and distinct) from every conditioned vertex in `S`. -/
theorem mem_remainingVerts_iff {d : Nat} (S : List (Vert7 d)) (v : Vert7 d) :
    v ∈ remainingVerts S ↔ ∀ x, x ∈ S → closedAdj x v = false := by
  simp only [remainingVerts, List.mem_filter, Bool.not_eq_true', inAnyClosedNbr]
  constructor
  · rintro ⟨_, hnone⟩ x hx
    cases hcx : closedAdj x v with
    | false => rfl
    | true =>
      have : S.any (fun y => closedAdj y v) = true :=
        List.any_eq_true.mpr ⟨x, hx, hcx⟩
      rw [this] at hnone
      cases hnone
  · intro hall
    refine ⟨mem_allVert7 v, ?_⟩
    cases hany : S.any (fun y => closedAdj y v) with
    | false => rfl
    | true =>
      rcases List.any_eq_true.mp hany with ⟨x, hx, hcx⟩
      rw [hall x hx] at hcx
      cases hcx

/-- Union bound: deleting `S.length` closed neighborhoods removes at most `S.length * 3^d`
    vertices from `C_7^{⊠ d}`. -/
theorem length_union_closedNbr_le {d : Nat} (S : List (Vert7 d)) :
    ((allVert7 d).filter (inAnyClosedNbr S)).length ≤ S.length * 3 ^ d := by
  induction S with
  | nil =>
    simp only [List.length_nil, Nat.zero_mul]
    exact Nat.le_of_eq (length_filter_const_false (allVert7 d) false rfl)
  | cons x xs ih =>
    have hstep :
        ((allVert7 d).filter (inAnyClosedNbr (x :: xs))).length ≤
        ((allVert7 d).filter (fun v => closedAdj x v)).length +
        ((allVert7 d).filter (inAnyClosedNbr xs)).length := by
      have heq : inAnyClosedNbr (x :: xs) = fun v => closedAdj x v || inAnyClosedNbr xs v := by
        funext v
        simp [inAnyClosedNbr, List.any_cons]
      rw [heq]
      exact length_filter_or_le (allVert7 d) (fun v => closedAdj x v) (inAnyClosedNbr xs)
    rw [closedNbr_filter_length x] at hstep
    simp only [List.length_cons]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
    omega

/-- Subtraction-free exact lower bound:
    `7^d ≤ |V_rem(S)| + S.length * 3^d`. -/
theorem remaining_add_deleted_ge {d : Nat} (S : List (Vert7 d)) :
    7 ^ d ≤ (remainingVerts S).length + S.length * 3 ^ d := by
  have hpart := length_filter_false_add_true (allVert7 d) (inAnyClosedNbr S)
  have hdel := length_union_closedNbr_le S
  rw [length_allVert7 d] at hpart
  change (remainingVerts S).length + ((allVert7 d).filter (inAnyClosedNbr S)).length = 7 ^ d at hpart
  omega

/-- Exact `Nat` lower bound on remaining vertices after deleting `S.length ≤ k - 1`
    closed neighborhoods in `C_7^{⊠ d}`:
      `7^d - (k - 1) * 3^d ≤ |V_rem(S)|`. -/
theorem remaining_after_k_minus_1_nat {d k : Nat} (S : List (Vert7 d))
    (hS : S.length ≤ k - 1) :
    7 ^ d - (k - 1) * 3 ^ d ≤ (remainingVerts S).length := by
  have h1 := remaining_add_deleted_ge S
  have h2 : S.length * 3 ^ d ≤ (k - 1) * 3 ^ d := Nat.mul_le_mul_right (3 ^ d) hS
  omega

/-- Truncation-free exact `Int` lower bound on remaining vertices after deleting
    `S.length ≤ k - 1` closed neighborhoods in `C_7^{⊠ d}` (holds for ALL `d, k : Nat`,
    even when `(k - 1) * 3^d > 7^d`):
      `7^d - (k - 1) * 3^d ≤ |V_rem(S)|`. -/
theorem remaining_after_k_minus_1_int {d k : Nat} (S : List (Vert7 d))
    (hS : S.length ≤ k - 1) :
    (7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d ≤ ((remainingVerts S).length : Int) := by
  have h1 : 7 ^ d ≤ (remainingVerts S).length + (k - 1) * 3 ^ d := by
    have hrem := remaining_add_deleted_ge S
    have hmul : S.length * 3 ^ d ≤ (k - 1) * 3 ^ d := Nat.mul_le_mul_right (3 ^ d) hS
    omega
  have h1_int :
      ((7 ^ d : Nat) : Int) ≤ ((remainingVerts S).length : Int) + (((k - 1) * 3 ^ d : Nat) : Int) := by
    exact_mod_cast h1
  have h7 : ((7 ^ d : Nat) : Int) = (7 : Int) ^ d := by exact_mod_cast rfl
  have hk3 : (((k - 1) * 3 ^ d : Nat) : Int) = ((k - 1 : Nat) : Int) * (3 : Int) ^ d := by
    push_cast; rfl
  omega

/-- Exact upper bound: remaining vertices never exceed `7^d`. -/
theorem remaining_le_total {d : Nat} (S : List (Vert7 d)) :
    (remainingVerts S).length ≤ 7 ^ d := by
  have hpart := length_filter_false_add_true (allVert7 d) (inAnyClosedNbr S)
  rw [length_allVert7 d] at hpart
  change (remainingVerts S).length + ((allVert7 d).filter (inAnyClosedNbr S)).length = 7 ^ d at hpart
  omega

/-- Exact equality for single-vertex conditioning (`k = 2`, Terwilliger `ϑ_3`):
    deleting `N[0]` leaves exactly `7^d - 3^d` vertices. -/
theorem remaining_single_zero_eq (d : Nat) :
    (remainingVerts [zeroVert d]).length = 7 ^ d - 3 ^ d := by
  have heq : remainingVerts [zeroVert d] = (allVert7 d).filter (fun v => !closedAdj (zeroVert d) v) := by
    simp [remainingVerts, inAnyClosedNbr, List.any_cons, List.any_nil]
  rw [heq]
  exact nonClosedNbr_filter_length (zeroVert d)


/-! ## Section 5: Cleared-denominator `(1 - (k - 1) * (3 / 7)^d)` fraction bounds -/

/-- Exact numerator `7^d - (k - 1) * 3^d` of the fraction `1 - (k - 1) * (3 / 7)^d`. -/
def remNumer (k d : Nat) : Int :=
  (7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d

/-- Exact denominator `7^d` of the fraction `1 - (k - 1) * (3 / 7)^d`. -/
def remDenom (d : Nat) : Int :=
  (7 : Int) ^ d

theorem remDenom_pos (d : Nat) : 0 < remDenom d := by
  unfold remDenom
  have h : 0 < 7 ^ d := Nat.pow_pos (by decide)
  exact_mod_cast h

/-- Exact algebraic identity confirming `remNumer k d / remDenom d = 1 - (k - 1) * (3 / 7)^d`
    with cleared denominators. -/
theorem remNumer_add_deleted (k d : Nat) :
    remNumer k d + ((k - 1 : Nat) : Int) * (3 : Int) ^ d = remDenom d := by
  unfold remNumer remDenom
  omega

/-- Cleared-denominator fraction sandwich for the remaining vertex set after
    conditioning on `S.length ≤ k - 1` vertices:
      `1 - (k - 1) * (3 / 7)^d ≤ |V_rem(S)| / 7^d ≤ 1`
    multiplied through by any positive scale `B > 0`:
      `remNumer k d * B ≤ |V_rem(S)| * B ≤ remDenom d * B`. -/
theorem remaining_fraction_sandwich {d k : Nat} (S : List (Vert7 d))
    (hS : S.length ≤ k - 1) (B : Int) (hB : 0 ≤ B) :
    remNumer k d * B ≤ ((remainingVerts S).length : Int) * B ∧
    ((remainingVerts S).length : Int) * B ≤ remDenom d * B := by
  constructor
  · exact Int.mul_le_mul_of_nonneg_right (remaining_after_k_minus_1_int S hS) hB
  · have hle : ((remainingVerts S).length : Int) ≤ remDenom d := by
      unfold remDenom
      have := remaining_le_total S
      exact_mod_cast this
    exact Int.mul_le_mul_of_nonneg_right hle hB

/-- Monotonicity in `d`: the remaining fraction `1 - (k - 1) * (3 / 7)^d` is
    non-decreasing with `d` (cleared denominators:
    `remNumer k d * 7^(d+1) ≤ remNumer k (d+1) * 7^d`). -/
theorem remNumer_ratio_monotone (k d : Nat) :
    remNumer k d * remDenom (d + 1) ≤ remNumer k (d + 1) * remDenom d := by
  unfold remNumer remDenom
  have h7d_nonneg : (0 : Int) ≤ (7 : Int) ^ d := by
    have : 0 ≤ 7 ^ d := Nat.zero_le _
    exact_mod_cast this
  have h3d_nonneg : (0 : Int) ≤ (3 : Int) ^ d := by
    have : 0 ≤ 3 ^ d := Nat.zero_le _
    exact_mod_cast this
  have hk_nonneg : (0 : Int) ≤ ((k - 1 : Nat) : Int) := Int.natCast_nonneg _
  have hdiff_gen :
      ((7 : Int) ^ (d + 1) - ((k - 1 : Nat) : Int) * (3 : Int) ^ (d + 1)) * (7 : Int) ^ d
      - ((7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d) * (7 : Int) ^ (d + 1)
      = 4 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
    let T : Int := ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d
    rw [Int.pow_succ (7 : Int) d, Int.pow_succ (3 : Int) d]
    have e1 :
        ((7 : Int) ^ d * 7 - ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3)) * (7 : Int) ^ d
        = (7 : Int) ^ d * 7 * (7 : Int) ^ d - 3 * T := by
      rw [Int.sub_mul]
      have : ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3) * (7 : Int) ^ d = 3 * T := by
        dsimp only [T]
        calc
          ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3) * (7 : Int) ^ d
            = ((k - 1 : Nat) : Int) * (3 * (3 : Int) ^ d) * (7 : Int) ^ d := by
                rw [Int.mul_comm ((3 : Int) ^ d) 3]
          _ = 3 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d) * (7 : Int) ^ d := by
                rw [← Int.mul_assoc ((k - 1 : Nat) : Int) 3 ((3 : Int) ^ d),
                    Int.mul_comm ((k - 1 : Nat) : Int) 3,
                    Int.mul_assoc 3 ((k - 1 : Nat) : Int) ((3 : Int) ^ d)]
          _ = 3 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) :=
                Int.mul_assoc ..
      rw [this]
    have e2 :
        ((7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d) * ((7 : Int) ^ d * 7)
        = (7 : Int) ^ d * 7 * (7 : Int) ^ d - 7 * T := by
      rw [Int.sub_mul]
      have ha : (7 : Int) ^ d * ((7 : Int) ^ d * 7) = (7 : Int) ^ d * 7 * (7 : Int) ^ d := by
        rw [Int.mul_comm ((7 : Int) ^ d) 7, ← Int.mul_assoc, Int.mul_comm ((7 : Int) ^ d) 7]
      have hb : ((k - 1 : Nat) : Int) * (3 : Int) ^ d * ((7 : Int) ^ d * 7) = 7 * T := by
        dsimp only [T]
        calc
          ((k - 1 : Nat) : Int) * (3 : Int) ^ d * ((7 : Int) ^ d * 7)
            = ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 * (7 : Int) ^ d) := by
                rw [Int.mul_comm ((7 : Int) ^ d) 7]
          _ = 7 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
                rw [← Int.mul_assoc, Int.mul_comm (((k - 1 : Nat) : Int) * (3 : Int) ^ d) 7,
                    Int.mul_assoc]
      rw [ha, hb]
    rw [e1, e2]
    change _ = 4 * T
    omega
  have hnonneg : 0 ≤ 4 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
    apply Int.mul_nonneg
    · decide
    · apply Int.mul_nonneg
      · exact Int.mul_nonneg hk_nonneg h3d_nonneg
      · exact h7d_nonneg
  omega

/-- Strict monotonicity in `d` whenever `k ≥ 2` (so at least one closed neighborhood is deleted). -/
theorem remNumer_ratio_strict_mono {k : Nat} (hk : 2 ≤ k) (d : Nat) :
    remNumer k d * remDenom (d + 1) < remNumer k (d + 1) * remDenom d := by
  unfold remNumer remDenom
  have h7d_pos : (0 : Int) < (7 : Int) ^ d := by
    have : 0 < 7 ^ d := Nat.pow_pos (by decide)
    exact_mod_cast this
  have h3d_pos : (0 : Int) < (3 : Int) ^ d := by
    have : 0 < 3 ^ d := Nat.pow_pos (by decide)
    exact_mod_cast this
  have hk_pos : (0 : Int) < ((k - 1 : Nat) : Int) := by
    have : 0 < k - 1 := by omega
    exact_mod_cast this
  have hdiff_gen :
      ((7 : Int) ^ (d + 1) - ((k - 1 : Nat) : Int) * (3 : Int) ^ (d + 1)) * (7 : Int) ^ d
      - ((7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d) * (7 : Int) ^ (d + 1)
      = 4 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
    let T : Int := ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d
    rw [Int.pow_succ (7 : Int) d, Int.pow_succ (3 : Int) d]
    have e1 :
        ((7 : Int) ^ d * 7 - ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3)) * (7 : Int) ^ d
        = (7 : Int) ^ d * 7 * (7 : Int) ^ d - 3 * T := by
      rw [Int.sub_mul]
      have : ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3) * (7 : Int) ^ d = 3 * T := by
        dsimp only [T]
        calc
          ((k - 1 : Nat) : Int) * ((3 : Int) ^ d * 3) * (7 : Int) ^ d
            = ((k - 1 : Nat) : Int) * (3 * (3 : Int) ^ d) * (7 : Int) ^ d := by
                rw [Int.mul_comm ((3 : Int) ^ d) 3]
          _ = 3 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d) * (7 : Int) ^ d := by
                rw [← Int.mul_assoc ((k - 1 : Nat) : Int) 3 ((3 : Int) ^ d),
                    Int.mul_comm ((k - 1 : Nat) : Int) 3,
                    Int.mul_assoc 3 ((k - 1 : Nat) : Int) ((3 : Int) ^ d)]
          _ = 3 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) :=
                Int.mul_assoc ..
      rw [this]
    have e2 :
        ((7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d) * ((7 : Int) ^ d * 7)
        = (7 : Int) ^ d * 7 * (7 : Int) ^ d - 7 * T := by
      rw [Int.sub_mul]
      have ha : (7 : Int) ^ d * ((7 : Int) ^ d * 7) = (7 : Int) ^ d * 7 * (7 : Int) ^ d := by
        rw [Int.mul_comm ((7 : Int) ^ d) 7, ← Int.mul_assoc, Int.mul_comm ((7 : Int) ^ d) 7]
      have hb : ((k - 1 : Nat) : Int) * (3 : Int) ^ d * ((7 : Int) ^ d * 7) = 7 * T := by
        dsimp only [T]
        calc
          ((k - 1 : Nat) : Int) * (3 : Int) ^ d * ((7 : Int) ^ d * 7)
            = ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 * (7 : Int) ^ d) := by
                rw [Int.mul_comm ((7 : Int) ^ d) 7]
          _ = 7 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
                rw [← Int.mul_assoc, Int.mul_comm (((k - 1 : Nat) : Int) * (3 : Int) ^ d) 7,
                    Int.mul_assoc]
      rw [ha, hb]
    rw [e1, e2]
    change _ = 4 * T
    omega
  have hpos : 0 < 4 * (((k - 1 : Nat) : Int) * (3 : Int) ^ d * (7 : Int) ^ d) := by
    apply Int.mul_pos
    · decide
    · apply Int.mul_pos
      · exact Int.mul_pos hk_pos h3d_pos
      · exact h7d_pos
  omega


/-! ## Section 6: Exact `ε-D` convergence to `1` for every fixed level `k` -/

/-- Core exponential decay theorem (exact `Nat` arithmetic, cleared denominators):
    for every fixed level `k : Nat` and every positive rational `p / q` (`0 < p`, `0 < q`),
    taking `D = (k - 1) * q + 1`, for all `d ≥ D`:
      `(k - 1) * 3^d * q < p * 7^d`
    (equivalently, `(k - 1) * (3 / 7)^d < p / q`). -/
theorem fixed_k_decay_lt (k p q : Nat) (hp : 0 < p) :
    ∃ D : Nat, ∀ d, D ≤ d → (k - 1) * 3 ^ d * q < p * 7 ^ d := by
  refine ⟨(k - 1) * q + 1, ?_⟩
  intro d hd
  have hlin : (k - 1) * q < 2 ^ d := by
    have h1 : (k - 1) * q < d := by omega
    have h2 : d < 2 ^ d := lt_two_pow d
    omega
  have h3pos : 0 < 3 ^ d := Nat.pow_pos (by decide)
  have hmul : (k - 1) * q * 3 ^ d < 2 ^ d * 3 ^ d :=
    Nat.mul_lt_mul_of_pos_right hlin h3pos
  have h6eq : 2 ^ d * 3 ^ d = 6 ^ d := by
    rw [← Nat.mul_pow]
  have h6le7 : 6 ^ d ≤ 7 ^ d := Nat.pow_le_pow_left (by decide) d
  have h7le_p7 : 7 ^ d ≤ p * 7 ^ d := by
    simpa [Nat.one_mul] using Nat.mul_le_mul_right (7 ^ d) hp
  have hlhs : (k - 1) * 3 ^ d * q = (k - 1) * q * 3 ^ d := by
    rw [Nat.mul_assoc (k - 1) (3 ^ d) q, Nat.mul_comm (3 ^ d) q, ← Nat.mul_assoc (k - 1) q (3 ^ d)]
  omega

/-- Positivity threshold: for every fixed `k`, there exists `D` such that for all `d ≥ D`,
    `(k - 1) * 3^d < 7^d`, so `remNumer k d > 0` (non-vacuous surviving fraction). -/
theorem fixed_k_positivity_threshold (k : Nat) :
    ∃ D : Nat, ∀ d, D ≤ d → 0 < remNumer k d := by
  rcases fixed_k_decay_lt k 1 1 (by decide) with ⟨D, hD⟩
  refine ⟨D, ?_⟩
  intro d hd
  have hlt : (k - 1) * 3 ^ d < 7 ^ d := by
    simpa [Nat.mul_one, Nat.one_mul] using hD d hd
  have hlt_int : ((k - 1 : Nat) : Int) * (3 : Int) ^ d < (7 : Int) ^ d := by
    exact_mod_cast hlt
  unfold remNumer
  omega

/-- Exact cleared-denominator `ε-D` convergence of `1 - (k - 1) * (3 / 7)^d` to `1`:
    for every fixed level `k : Nat` and every positive rational `ε = p / q` (`0 < p`, `0 < q`),
    there exists `D : Nat` such that for all `d ≥ D`:
      `(q - p) * 7^d < q * (7^d - (k - 1) * 3^d) ≤ q * 7^d`. -/
theorem fixed_k_fraction_tendsto_one (k p q : Nat) (hp : 0 < p) :
    ∃ D : Nat, ∀ d, D ≤ d →
      ((q : Int) - (p : Int)) * remDenom d < (q : Int) * remNumer k d ∧
      (q : Int) * remNumer k d ≤ (q : Int) * remDenom d := by
  rcases fixed_k_decay_lt k p q hp with ⟨D, hD⟩
  refine ⟨D, ?_⟩
  intro d hd
  have hlt_nat : (k - 1) * 3 ^ d * q < p * 7 ^ d := hD d hd
  have hlt_int : ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (q : Int) < (p : Int) * (7 : Int) ^ d := by
    exact_mod_cast hlt_nat
  unfold remNumer remDenom
  have hq_nonneg : (0 : Int) ≤ (q : Int) := Int.natCast_nonneg q
  have hk3_nonneg : (0 : Int) ≤ ((k - 1 : Nat) : Int) * (3 : Int) ^ d :=
    Int.mul_nonneg (Int.natCast_nonneg _) (by exact_mod_cast Nat.zero_le (3 ^ d))
  constructor
  · have hlhs : ((q : Int) - (p : Int)) * (7 : Int) ^ d =
        (q : Int) * (7 : Int) ^ d - (p : Int) * (7 : Int) ^ d := Int.sub_mul ..
    have hrhs : (q : Int) * ((7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d) =
        (q : Int) * (7 : Int) ^ d - ((k - 1 : Nat) : Int) * (3 : Int) ^ d * (q : Int) := by
      rw [Int.mul_sub, Int.mul_comm (q : Int) (((k - 1 : Nat) : Int) * (3 : Int) ^ d)]
    rw [hlhs, hrhs]
    omega
  · have : 0 ≤ (q : Int) * (((k - 1 : Nat) : Int) * (3 : Int) ^ d) :=
      Int.mul_nonneg hq_nonneg hk3_nonneg
    rw [Int.mul_sub]
    omega

/-- Full asymptotic squeeze for any fixed-level `k` relaxation `ϑ_k(C_7^{⊠ d})`:
    if for every `d`, the ratio `r(d) / B(d) = ϑ_k(C_7^{⊠ d}) / ϑ(C_7)^d` (with `B(d) > 0`)
    satisfies
      `1 - (k - 1) * (3 / 7)^d ≤ r(d) / B(d) ≤ 1`
    (cleared denominators: `remNumer k d * B(d) ≤ r(d) * remDenom d` and `r(d) ≤ B(d)`),
    then for every rational tolerance `ε = p / q > 0`, there exists `D : Nat` such that
    for all `d ≥ D`:
      `1 - p / q < r(d) / B(d) ≤ 1`
    (cleared denominators: `(q - p) * B(d) < q * r(d) ≤ q * B(d)`). -/
theorem fixed_k_hierarchy_ratio_tendsto_one
    (k : Nat) (r B : Nat → Int)
    (hB_pos : ∀ d, 0 < B d)
    (hLB : ∀ d, remNumer k d * B d ≤ r d * remDenom d)
    (hUB : ∀ d, r d ≤ B d)
    (p q : Nat) (hp : 0 < p) (hq : 0 < q) :
    ∃ D : Nat, ∀ d, D ≤ d →
      ((q : Int) - (p : Int)) * B d < (q : Int) * r d ∧
      (q : Int) * r d ≤ (q : Int) * B d := by
  rcases fixed_k_fraction_tendsto_one k p q hp with ⟨D, hD⟩
  refine ⟨D, ?_⟩
  intro d hd
  rcases hD d hd with ⟨hfrac_lt, _⟩
  have hBd : 0 < B d := hB_pos d
  have hqd : (0 : Int) < (q : Int) := by exact_mod_cast hq
  have hden_pos : 0 < remDenom d := remDenom_pos d
  have hstep1 : ((q : Int) - (p : Int)) * remDenom d * B d < (q : Int) * remNumer k d * B d :=
    Int.mul_lt_mul_of_pos_right hfrac_lt hBd
  have hstep2 : (q : Int) * (remNumer k d * B d) ≤ (q : Int) * (r d * remDenom d) :=
    Int.mul_le_mul_of_nonneg_left (hLB d) (Int.le_of_lt hqd)
  have hcombined :
      ((q : Int) - (p : Int)) * B d * remDenom d < (q : Int) * r d * remDenom d := by
    have hlhs : ((q : Int) - (p : Int)) * remDenom d * B d =
        ((q : Int) - (p : Int)) * B d * remDenom d := by
      rw [Int.mul_assoc, Int.mul_comm (remDenom d) (B d), ← Int.mul_assoc]
    have hmid : (q : Int) * remNumer k d * B d = (q : Int) * (remNumer k d * B d) :=
      Int.mul_assoc ..
    have hrhs : (q : Int) * (r d * remDenom d) = (q : Int) * r d * remDenom d :=
      (Int.mul_assoc ..).symm
    omega
  constructor
  · exact Int.lt_of_mul_lt_mul_right hcombined (Int.le_of_lt hden_pos)
  · exact Int.mul_le_mul_of_nonneg_left (hUB d) (Int.le_of_lt hqd)

/-- Root-rate separation theorem: for every fixed level `k : Nat` and every strict
    sub-`ϑ` target fraction `(b - a) / b < 1` (with `0 < a < b`, representing
    `ρ / ϑ(C_7) < 1`), there exists `D : Nat` such that for all `d ≥ D`:
      `((b - a) / b)^d < 1 - (k - 1) * (3 / 7)^d`
    (cleared denominators in exact `Int`:
      `(b - a)^d * 7^d < (7^d - (k - 1) * 3^d) * b^d`).

    Consequence: no fixed-level `k` hierarchy bound obeying the local-conditioning
    lower bound `ϑ_k(C_7^{⊠ d}) ≥ (1 - (k - 1) * (3 / 7)^d) * ϑ(C_7)^d` can prove
    `Θ(C_7) ≤ ρ` for ANY `ρ < ϑ(C_7)`! -/
theorem fixed_k_beats_any_sub_theta_rate (k a b : Nat) (ha : 0 < a) (hab : a < b) :
    ∃ D : Nat, ∀ d, D ≤ d →
      ((b - a : Nat) : Int) ^ d * remDenom d < remNumer k d * (b : Int) ^ d := by
  -- Step 1: pick D1 so `1/2 < 1 - (k-1)*(3/7)^d`, i.e., `7^d < 2 * remNumer k d`.
  rcases fixed_k_fraction_tendsto_one k 1 2 (by decide) with ⟨D1, hD1⟩
  -- Step 2: pick D2 so `2 * (b - a)^d < b^d`, i.e., `((b - a)/b)^d < 1/2`.
  rcases pow_ratio_lt_inv a b 2 ha hab with ⟨D2, hD2⟩
  refine ⟨max D1 D2, ?_⟩
  intro d hd
  have hd1 : D1 ≤ d := Nat.le_trans (Nat.le_max_left D1 D2) hd
  have hd2 : D2 ≤ d := Nat.le_trans (Nat.le_max_right D1 D2) hd
  have hhalf_lb : remDenom d < 2 * remNumer k d := by
    have h := (hD1 d hd1).1
    have hsub : ((2 : Nat) : Int) - ((1 : Nat) : Int) = 1 := by decide
    rw [hsub, Int.one_mul] at h
    exact h
  have hhalf_ub_nat : 2 * (b - a) ^ d < b ^ d := hD2 d hd2
  have hhalf_ub : 2 * ((b - a : Nat) : Int) ^ d < (b : Int) ^ d := by
    exact_mod_cast hhalf_ub_nat
  have hden_pos : 0 < remDenom d := remDenom_pos d
  have hbpow_pos : (0 : Int) < (b : Int) ^ d := by
    have : 0 < b ^ d := Nat.pow_pos (by omega)
    exact_mod_cast this
  have h1 : 2 * ((b - a : Nat) : Int) ^ d * remDenom d < (b : Int) ^ d * remDenom d :=
    Int.mul_lt_mul_of_pos_right hhalf_ub hden_pos
  have h2 : remDenom d * (b : Int) ^ d < 2 * remNumer k d * (b : Int) ^ d :=
    Int.mul_lt_mul_of_pos_right hhalf_lb hbpow_pos
  have hcomm1 : (b : Int) ^ d * remDenom d = remDenom d * (b : Int) ^ d := Int.mul_comm ..
  have hcomm2 : 2 * ((b - a : Nat) : Int) ^ d * remDenom d =
      2 * (((b - a : Nat) : Int) ^ d * remDenom d) := Int.mul_assoc ..
  have hcomm3 : 2 * remNumer k d * (b : Int) ^ d =
      2 * (remNumer k d * (b : Int) ^ d) := Int.mul_assoc ..
  omega

/-- Vertex-transitive averaging step (exact cleared-denominator algebra):
    if `H` is any induced subgraph with `R` vertices inside a `7^d`-vertex graph `G`,
    and `ϑ(H) / ϑ(G) ≥ R / 7^d` (written as `ϑ_H * 7^d ≥ R * ϑ_G` with `ϑ_G ≥ 0`),
    and `R = |V_rem(S)|` for `S.length ≤ k - 1`, then
      `ϑ_H * 7^d ≥ (7^d - (k - 1) * 3^d) * ϑ_G`. -/
theorem vartheta_sub_bound_from_remaining {d k : Nat} (S : List (Vert7 d))
    (hS : S.length ≤ k - 1) (vH vG : Int) (hvG : 0 ≤ vG)
    (havg : ((remainingVerts S).length : Int) * vG ≤ vH * remDenom d) :
    remNumer k d * vG ≤ vH * remDenom d := by
  have hrem := (remaining_fraction_sandwich S hS vG hvG).1
  exact Int.le_trans hrem havg


/-! ## Section 7: Exact finite-dimension certificates (`d = 1..7`, Bucket 27 & §6 E1) -/

-- Exact single-vertex conditioning (`k = 2`, Terwilliger `ϑ_3`): `(7^d - 3^d) / 7^d`.
theorem rem_k2_d1 : remNumer 2 1 = 4 ∧ remDenom 1 = 7 := by decide
theorem rem_k2_d2 : remNumer 2 2 = 40 ∧ remDenom 2 = 49 := by decide
theorem rem_k2_d3 : remNumer 2 3 = 316 ∧ remDenom 3 = 343 := by decide
theorem rem_k2_d4 : remNumer 2 4 = 2320 ∧ remDenom 4 = 2401 := by decide
theorem rem_k2_d5 : remNumer 2 5 = 16564 ∧ remDenom 5 = 16807 := by decide
theorem rem_k2_d6 : remNumer 2 6 = 116920 ∧ remDenom 6 = 117649 := by decide
theorem rem_k2_d7 : remNumer 2 7 = 821356 ∧ remDenom 7 = 823543 := by decide

-- Exact 2-vertex conditioning (`k = 3`, Lasserre-3 / 4-point): `(7^d - 2 * 3^d) / 7^d`.
theorem rem_k3_d1 : remNumer 3 1 = 1 ∧ remDenom 1 = 7 := by decide
theorem rem_k3_d2 : remNumer 3 2 = 31 ∧ remDenom 2 = 49 := by decide
theorem rem_k3_d3 : remNumer 3 3 = 289 ∧ remDenom 3 = 343 := by decide
theorem rem_k3_d4 : remNumer 3 4 = 2239 ∧ remDenom 4 = 2401 := by decide
theorem rem_k3_d5 : remNumer 3 5 = 16321 ∧ remDenom 5 = 16807 := by decide
theorem rem_k3_d6 : remNumer 3 6 = 116191 ∧ remDenom 6 = 117649 := by decide
theorem rem_k3_d7 : remNumer 3 7 = 819169 ∧ remDenom 7 = 823543 := by decide

-- Exact 3-vertex conditioning (`k = 4`): negative at `d = 1` (`7 - 9 = -2`),
-- strictly positive for all `d ≥ 2` (`49 - 27 = 22 > 0`).
theorem rem_k4_d1 : remNumer 4 1 = -2 ∧ remDenom 1 = 7 := by decide
theorem rem_k4_d2 : remNumer 4 2 = 22 ∧ remDenom 2 = 49 := by decide
theorem rem_k4_d3 : remNumer 4 3 = 262 ∧ remDenom 3 = 343 := by decide
theorem rem_k4_d4 : remNumer 4 4 = 2158 ∧ remDenom 4 = 2401 := by decide

-- Exact concrete witness check in `C_7^{⊠ 1}` and `C_7^{⊠ 2}`:
-- `|N[0]| = 3` out of `7`, `|N[0]| = 9` out of `49`, remaining `4` and `40`.
theorem concrete_remaining_d1 : (remainingVerts [zeroVert 1]).length = 4 :=
  remaining_single_zero_eq 1

theorem concrete_remaining_d2 : (remainingVerts [zeroVert 2]).length = 40 :=
  remaining_single_zero_eq 2

theorem concrete_remaining_d3 : (remainingVerts [zeroVert 3]).length = 316 :=
  remaining_single_zero_eq 3

theorem concrete_remaining_d4 : (remainingVerts [zeroVert 4]).length = 2320 :=
  remaining_single_zero_eq 4

-- Sharp small-`k` positivity thresholds.
theorem sharp_pos_k2 (d : Nat) (hd : 1 ≤ d) : 0 < remNumer 2 d := by
  unfold remNumer
  have hlt : 3 ^ d < 7 ^ d := Nat.pow_lt_pow_left (by decide) (by omega)
  have hlt_int : (3 : Int) ^ d < (7 : Int) ^ d := by exact_mod_cast hlt
  change 0 < (7 : Int) ^ d - ((1 : Nat) : Int) * (3 : Int) ^ d
  rw [Int.natCast_one, Int.one_mul]
  omega

theorem sharp_pos_k3 (d : Nat) (hd : 1 ≤ d) : 0 < remNumer 3 d := by
  unfold remNumer
  have h2le : 2 * 3 ^ d ≤ 6 ^ d := by
    cases d with
    | zero => omega
    | succ n =>
      have h1 : 2 ≤ 2 ^ (n + 1) := by
        have := Nat.pow_le_pow_right (n := 2) (by decide) hd
        simpa using this
      have hmul : 2 * 3 ^ (n + 1) ≤ 2 ^ (n + 1) * 3 ^ (n + 1) :=
        Nat.mul_le_mul_right _ h1
      rw [← Nat.mul_pow] at hmul
      exact hmul
  have h6lt7 : 6 ^ d < 7 ^ d := Nat.pow_lt_pow_left (by decide) (by omega)
  have hlt : 2 * 3 ^ d < 7 ^ d := Nat.lt_of_le_of_lt h2le h6lt7
  have hlt_int : ((2 : Nat) : Int) * (3 : Int) ^ d < (7 : Int) ^ d := by exact_mod_cast hlt
  change 0 < (7 : Int) ^ d - ((2 : Nat) : Int) * (3 : Int) ^ d
  omega

theorem sharp_pos_k4 (d : Nat) (hd : 2 ≤ d) : 0 < remNumer 4 d := by
  unfold remNumer
  have h3lt : 3 * 3 ^ d < 7 ^ d := by
    have hsplit : d = (d - 2) + 2 := by omega
    rw [hsplit, Nat.pow_add 3 (d - 2) 2, Nat.pow_add 7 (d - 2) 2]
    have hbase : 3 * 3 ^ 2 < 7 ^ 2 := by decide
    have htail : 3 ^ (d - 2) ≤ 7 ^ (d - 2) := Nat.pow_le_pow_left (by decide) (d - 2)
    have hpos : 0 < 3 ^ (d - 2) := Nat.pow_pos (by decide)
    calc
      3 * (3 ^ (d - 2) * 3 ^ 2)
        = 3 ^ (d - 2) * (3 * 3 ^ 2) := by
            rw [← Nat.mul_assoc, Nat.mul_comm 3 (3 ^ (d - 2)), Nat.mul_assoc]
      _ < 3 ^ (d - 2) * 7 ^ 2 := Nat.mul_lt_mul_of_pos_left hbase hpos
      _ ≤ 7 ^ (d - 2) * 7 ^ 2 := Nat.mul_le_mul_right (7 ^ 2) htail
  have hlt_int : ((3 : Nat) : Int) * (3 : Int) ^ d < (7 : Int) ^ d := by exact_mod_cast h3lt
  change 0 < (7 : Int) ^ d - ((3 : Nat) : Int) * (3 : Int) ^ d
  omega

/-! ## Section 8: Axiom audit (`#print axioms`) -/

#print axioms c7_closedNbr_card
#print axioms c7_nonNbrZero_is_P4
#print axioms closedAdj_iff_coordwise
#print axioms shiftVert_preserves_closedAdj
#print axioms shiftVert_inverse
#print axioms length_allVert7
#print axioms nodup_allVert7
#print axioms mem_allVert7
#print axioms length_closedNbrList
#print axioms nodup_closedNbrList
#print axioms mem_closedNbrList_iff
#print axioms closedNbr_filter_length
#print axioms nonClosedNbr_filter_length
#print axioms nonClosedNbr_filter_length_int
#print axioms length_union_closedNbr_le
#print axioms remaining_after_k_minus_1_nat
#print axioms remaining_after_k_minus_1_int
#print axioms remaining_single_zero_eq
#print axioms remaining_fraction_sandwich
#print axioms remNumer_ratio_monotone
#print axioms remNumer_ratio_strict_mono
#print axioms fixed_k_decay_lt
#print axioms fixed_k_positivity_threshold
#print axioms fixed_k_fraction_tendsto_one
#print axioms fixed_k_hierarchy_ratio_tendsto_one
#print axioms fixed_k_beats_any_sub_theta_rate
#print axioms vartheta_sub_bound_from_remaining
#print axioms rem_k2_d7
#print axioms rem_k3_d7
#print axioms sharp_pos_k2
#print axioms sharp_pos_k3
#print axioms sharp_pos_k4

end LocalConditioningDecay

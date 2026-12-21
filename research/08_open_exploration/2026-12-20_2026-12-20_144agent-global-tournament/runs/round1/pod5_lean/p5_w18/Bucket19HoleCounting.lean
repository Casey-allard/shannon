/-!
# Bucket 19: `2^d`-Cube Hole-Counting & Parity Defect in `Z_7^d`

Standalone pure Lean 4.32.2 module (core / `Init` only; zero external imports;
zero `sorry`; zero custom axioms).

Formalizes the exact finite-packing theorems and asymptotic kill of Bucket 19
from `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (line 38):

1. **Exact Cube-Packing Equivalence (`isIndependent_iff_covered_nodup`):**
   For any duplicate-free list `I` of vertices in `Z_7^d`, `I` is an independent
   set of the strong product `C_7^{⊠ d}` if and only if the `2^d`-cubes
   `x + {0,1}^d` (`x ∈ I`) are pairwise disjoint inside `Z_7^d`.

2. **Exact Hole-Count Identity (`holes_length_add`, `holes_length_eq`):**
   For any independent set `I` of `C_7^{⊠ d}`, the hole set
   `U := Z_7^d \ (I + {0,1}^d)` satisfies
   `|U| + 2^d * |I| = 7^d`, i.e., `|U| = 7^d - 2^d * |I|` with `2^d * |I| ≤ 7^d`.

3. **1D Line-Parity Defect Lemma (`holes_ge_pow7`):**
   For every dimension `D = d + 1 ≥ 1`, partitioning `Z_7^{d+1}` into `7^d`
   disjoint 1D lines parallel to the first coordinate yields an even number of
   covered vertices (`2 * m ≤ 6`) on every line, hence at least `1` hole per line.
   Summing over all lines proves `|U| ≥ 7^d = 7^{D-1}`.

4. **Exact `d = 2` Bound and Tightness (`alpha_c7_sq_le_10`, `alpha_c7_sq_eq_10_witness`):**
   At `D = 2`, line parity gives `|U| ≥ 7`, and `|U| = 49 - 4 * |I| ≡ 1 (mod 4)`
   upgrades this to `|U| ≥ 9` (`holes_ge_9_d2`). Since `4 * 11 + 9 = 53 > 49`
   (and already `4 * 11 + 7 = 51 > 49`), every independent set satisfies `|I| ≤ 10`.
   An explicit verified 10-element independent set shows `10` is attained.

5. **Finite-`d` Packing Bound (`cube_packing_bound`):**
   For every `D = d + 1 ≥ 1` and every independent set `I` of `C_7^{⊠ (d+1)}`:
   `2^{d+1} * |I| ≤ 7^{d+1} - 7^d = 6 * 7^d`, equivalently `2^d * |I| ≤ 3 * 7^d`
   (in reals: `|I| ≤ 3 * (7/2)^d = 3 * 3.5^{D-1}`).

6. **Asymptotic Kills (pure exact `Nat` arithmetic, zero floats):**
   - `defect_bound_cannot_beat_3_5`: For any rational `p / q < 7 / 2`
     (`2 * p < 7 * q`, `q > 0`), there exists `d₀` such that for all `d ≥ d₀`,
     `(p / q)^d < 3 * (7 / 2)^{d-1}` (cleared denominators).
   - `constant_defect_cannot_beat_3_5`: Even a constant-fraction hole bound
     `|U| ≥ (a / b) * 7^d` (`a < b`, `b > 0`) cannot beat `7 / 2 = 3.5` asymptotically.
   - `covered_fraction_decays_to_zero`: For any `θ = p / q` with `2 * p < 7 * q`
     (e.g. `ϑ(C_7) < 3318 / 1000`), `(2 * θ / 7)^d → 0`, i.e. for every `K ≥ 1`
     there exists `d₀` such that for all `d ≥ d₀`, `K * (2 * p)^d < (7 * q)^d`.
   - `theta_c7_upper_covered_decays`: Concrete instantiation with
     `θ = 3318 / 1000 > ϑ(C_7) = 3.3176672073940954` (`2θ/7 = 1659/1750 < 1`),
     plus exact comparison at `d = 1..7` showing `3 * 3.5^{d-1}` beats `ϑ(C_7)^d`
     only at `d = 1, 2` and strictly exceeds `ϑ(C_7)^d` for `d ≥ 3`.
-/

namespace Bucket19HoleCounting

/-! ## Section 1: Elementary List & Combinatorial Helpers -/

section Helpers

variable {α β : Type}

/-- Membership in a `flatMap` via existential witness. -/
theorem mem_flatMap_iff {xs : List α} {f : α → List β} {y : β} :
    y ∈ xs.flatMap f ↔ ∃ x ∈ xs, y ∈ f x := by
  exact List.mem_flatMap

/-- Length of `flatMap` equals sum of mapped lengths. -/
theorem length_flatMap_eq_sum (xs : List α) (f : α → List β) :
    (xs.flatMap f).length = (xs.map (fun x => (f x).length)).sum := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    simp [List.flatMap_cons, List.length_append, ih]

/-- Filtering commutes with `flatMap`. -/
theorem filter_flatMap_eq (xs : List α) (f : α → List β) (p : β → Bool) :
    (xs.flatMap f).filter p = xs.flatMap (fun x => (f x).filter p) := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    simp [List.flatMap_cons, List.filter_append, ih]

/-- `Nodup` is preserved by `append` when lists are disjoint. -/
theorem nodup_append_of_disjoint {l₁ l₂ : List α}
    (h₁ : l₁.Nodup) (h₂ : l₂.Nodup)
    (hd : ∀ x, x ∈ l₁ → x ∉ l₂) : (l₁ ++ l₂).Nodup := by
  induction l₁ with
  | nil => simpa using h₂
  | cons a t ih =>
    rw [List.cons_append, List.nodup_cons]
    rw [List.nodup_cons] at h₁
    refine ⟨?_, ih h₁.2 (fun x hx => hd x (List.mem_cons_of_mem a hx))⟩
    intro hmem
    rcases List.mem_append.mp hmem with ha | ha
    · exact h₁.1 ha
    · exact hd a (List.mem_cons_self ..) ha

/-- `Nodup` for `map` under injectivity. -/
theorem nodup_map_of_inj {xs : List α} {f : α → β}
    (hnd : xs.Nodup) (hinj : ∀ x y, f x = f y → x = y) :
    (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons a t ih =>
    rw [List.map_cons, List.nodup_cons]
    rw [List.nodup_cons] at hnd
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
    have : b = a := hinj b a hfb
    exact hnd.1 (this ▸ hb)

/-- `Nodup` for `flatMap` when outer list is `Nodup`, each block is `Nodup`,
    and distinct outer elements produce disjoint blocks. -/
theorem nodup_flatMap_of_disjoint {xs : List α} {f : α → List β}
    (hxs : xs.Nodup)
    (hblock : ∀ x ∈ xs, (f x).Nodup)
    (hdisj : ∀ x ∈ xs, ∀ y ∈ xs, x ≠ y → ∀ z, z ∈ f x → z ∉ f y) :
    (xs.flatMap f).Nodup := by
  induction xs with
  | nil => simp
  | cons a t ih =>
    rw [List.flatMap_cons]
    rw [List.nodup_cons] at hxs
    apply nodup_append_of_disjoint
    · exact hblock a (List.mem_cons_self ..)
    · exact ih hxs.2
        (fun x hx => hblock x (List.mem_cons_of_mem a hx))
        (fun x hx y hy hne z hz =>
          hdisj x (List.mem_cons_of_mem a hx) y (List.mem_cons_of_mem a hy) hne z hz)
    · intro z hza hzt
      rcases List.mem_flatMap.mp hzt with ⟨b, hb, hzb⟩
      have hne : a ≠ b := fun heq => hxs.1 (heq ▸ hb)
      exact hdisj a (List.mem_cons_self ..) b (List.mem_cons_of_mem a hb) hne z hza hzb

/-- `Nodup` is preserved by `filter`. -/
theorem nodup_filter_of_nodup {xs : List α} (p : α → Bool) (hnd : xs.Nodup) :
    (xs.filter p).Nodup := by
  induction xs with
  | nil => simp
  | cons a t ih =>
    rw [List.nodup_cons] at hnd
    by_cases hp : p a = true
    · simp only [List.filter_cons_of_pos hp, List.nodup_cons]
      refine ⟨?_, ih hnd.2⟩
      intro hmem
      exact hnd.1 (List.mem_filter.mp hmem).1
    · have hpf : p a = false := by cases h : p a <;> simp_all
      rw [List.filter_cons_of_neg (by simp [hpf])]
      exact ih hnd.2

/-- Length of `filter p` plus length of `filter (!p)` equals total length. -/
theorem length_filter_add_not (xs : List α) (p : α → Bool) :
    (xs.filter p).length + (xs.filter (fun x => !(p x))).length = xs.length := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    cases h : p a <;> simp [h] <;> omega

/-- Length bound between two `Nodup` lists when `l₁ ⊆ l₂`. -/
theorem nodup_length_le_of_subset [DecidableEq α] {l₁ l₂ : List α}
    (h₁ : l₁.Nodup) (hsub : ∀ x ∈ l₁, x ∈ l₂) : l₁.length ≤ l₂.length := by
  induction l₁ generalizing l₂ with
  | nil => simp
  | cons a t ih =>
    rw [List.nodup_cons] at h₁
    have ha : a ∈ l₂ := hsub a (List.mem_cons_self ..)
    have hsub' : ∀ x ∈ t, x ∈ l₂.erase a := by
      intro x hx
      have hne : x ≠ a := fun heq => h₁.1 (heq ▸ hx)
      exact (List.mem_erase_of_ne hne).mpr (hsub x (List.mem_cons_of_mem a hx))
    have hle := ih h₁.2 hsub'
    have hlen : (l₂.erase a).length = l₂.length - 1 := List.length_erase_of_mem ha
    have hpos : 0 < l₂.length := List.length_pos_of_mem ha
    simp only [List.length_cons]
    omega

/-- Two `Nodup` lists with identical membership have equal length. -/
theorem nodup_length_eq_of_iff [DecidableEq α] {l₁ l₂ : List α}
    (h₁ : l₁.Nodup) (h₂ : l₂.Nodup)
    (hiff : ∀ x, x ∈ l₁ ↔ x ∈ l₂) : l₁.length = l₂.length := by
  have h12 : l₁.length ≤ l₂.length := nodup_length_le_of_subset h₁ (fun x hx => (hiff x).mp hx)
  have h21 : l₂.length ≤ l₁.length := nodup_length_le_of_subset h₂ (fun x hx => (hiff x).mpr hx)
  omega

/-- Lower bound on the sum of a list of natural numbers bounded below by `c`. -/
theorem sum_ge_mul_length {xs : List α} {f : α → Nat} {c : Nat}
    (h : ∀ x ∈ xs, c ≤ f x) : xs.length * c ≤ (xs.map f).sum := by
  induction xs with
  | nil => simp
  | cons a t ih =>
    have ha : c ≤ f a := h a (List.mem_cons_self ..)
    have ht : t.length * c ≤ (t.map f).sum := ih (fun x hx => h x (List.mem_cons_of_mem a hx))
    simp only [List.length_cons, List.map_cons, List.sum_cons, Nat.add_mul, Nat.one_mul]
    omega

/-- Sum of fiber lengths equals length of list when every element maps to a bucket. -/
theorem length_eq_sum_fiber_lengths [DecidableEq β] (buckets : List β) (xs : List α)
    (key : α → β) (hb : buckets.Nodup) (hmem : ∀ x ∈ xs, key x ∈ buckets) :
    xs.length = (buckets.map (fun b => (xs.filter (fun x => decide (key x = b))).length)).sum := by
  induction xs with
  | nil =>
    have hzero : ∀ (bs : List β), (bs.map (fun _ => (0 : Nat))).sum = 0 := by
      intro bs
      induction bs with
      | nil => rfl
      | cons _ t iht => simp [iht]
    simpa using (hzero buckets).symm
  | cons a t ih =>
    have ha : key a ∈ buckets := hmem a (List.mem_cons_self ..)
    have ht := ih (fun x hx => hmem x (List.mem_cons_of_mem a hx))
    have hstep : ∀ (bs : List β), bs.Nodup →
        (bs.map (fun b => ((a :: t).filter (fun x => decide (key x = b))).length)).sum =
        (bs.map (fun b => (t.filter (fun x => decide (key x = b))).length)).sum +
        (if key a ∈ bs then 1 else 0) := by
      intro bs hbs
      induction bs with
      | nil => simp
      | cons b rest ihr =>
        rw [List.nodup_cons] at hbs
        by_cases heq : key a = b
        · have hnot : key a ∉ rest := heq ▸ hbs.1
          have hno : (rest.map (fun c => ((a :: t).filter (fun x => decide (key x = c))).length)).sum =
                     (rest.map (fun c => (t.filter (fun x => decide (key x = c))).length)).sum := by
            have h := ihr hbs.2
            simp [hnot] at h
            exact h
          simp only [List.map_cons, List.sum_cons, heq, List.mem_cons_self, ↓reduceIte]
          have hhead : ((a :: t).filter (fun x => decide (key x = b))).length =
              (t.filter (fun x => decide (key x = b))).length + 1 := by
            rw [List.filter_cons_of_pos (by simp [heq])]
            simp
          have htail' : (rest.map (fun c => ((a :: t).filter (fun x => decide (key x = c))).length)).sum =
              (rest.map (fun c => (t.filter (fun x => decide (key x = c))).length)).sum := by
            simpa [heq] using hno
          rw [hhead, htail']
          omega
        · have hrec := ihr hbs.2
          have hiff : (key a ∈ b :: rest) ↔ (key a ∈ rest) := by
            simp [List.mem_cons, heq]
          simp only [List.map_cons, List.sum_cons, hiff]
          have hhead : ((a :: t).filter (fun x => decide (key x = b))).length =
              (t.filter (fun x => decide (key x = b))).length := by
            rw [List.filter_cons_of_neg (by simp [heq])]
          rw [hhead, hrec]
          omega
    have := hstep buckets hb
    simp [ha] at this
    simp only [List.length_cons]
    omega

end Helpers

/-! ## Section 2: `Z_7^d`, `{0,1}^d` Cubes, and `C_7^{⊠ d}` Independence -/

abbrev Z7 := Fin 7

/-- Coordinate shift by `0` (`false`) or `+1 mod 7` (`true`). -/
def shift1 (a : Z7) (b : Bool) : Z7 :=
  if b then ⟨(a.val + 1) % 7, Nat.mod_lt _ (by decide)⟩ else a

/-- `shift1 a` is injective in the bit `b ∈ {false, true}`. -/
theorem shift1_inj_right : ∀ (a : Z7) (b₁ b₂ : Bool), shift1 a b₁ = shift1 a b₂ → b₁ = b₂ := by
  decide

/-- Closed neighborhood relation of `C_7` (equal or distance 1 mod 7). -/
def c7Close (a b : Z7) : Bool :=
  (a == b) || ((a.val + 1) % 7 == b.val) || ((b.val + 1) % 7 == a.val)

/-- Two vertices in `Z_7` are `C_7`-close iff their `{0,1}`-intervals intersect. -/
theorem c7Close_iff_common_shift :
    ∀ (a b : Z7), c7Close a b = true ↔ ∃ r s : Bool, shift1 a r = shift1 b s := by
  decide

/-- `Z_7^d` represented inductively for clean structural recursion. -/
inductive Vec : Nat → Type where
  | nil  : Vec 0
  | cons : Z7 → Vec d → Vec (d + 1)
  deriving DecidableEq, Repr

/-- `{0,1}^d` cube offsets represented inductively. -/
inductive BitVec : Nat → Type where
  | nil  : BitVec 0
  | cons : Bool → BitVec d → BitVec (d + 1)
  deriving DecidableEq, Repr

/-- Translate `x ∈ Z_7^d` by `b ∈ {0,1}^d` mod 7 coordinatewise. -/
def shift : {d : Nat} → Vec d → BitVec d → Vec d
  | _, .nil, .nil => .nil
  | _, .cons a x, .cons b r => .cons (shift1 a b) (shift x r)

/-- `shift x` is injective in the cube offset `b`. -/
theorem shift_inj_right : {d : Nat} → (x : Vec d) → (b₁ b₂ : BitVec d) →
    shift x b₁ = shift x b₂ → b₁ = b₂
  | 0, .nil, .nil, .nil, _ => rfl
  | _ + 1, .cons a x, .cons b₁ r₁, .cons b₂ r₂, h => by
    simp only [shift, Vec.cons.injEq] at h
    have hb : b₁ = b₂ := shift1_inj_right a b₁ b₂ h.1
    have hr : r₁ = r₂ := shift_inj_right x r₁ r₂ h.2
    rw [hb, hr]

/-- Closed neighborhood relation of the strong product `C_7^{⊠ d}`. -/
def c7dClose : {d : Nat} → Vec d → Vec d → Bool
  | _, .nil, .nil => true
  | _, .cons a x, .cons b y => c7Close a b && c7dClose x y

/-- Exact strong-product cube-overlap lemma:
    `x` and `y` are equal or adjacent in `C_7^{⊠ d}` iff `(x + {0,1}^d) ∩ (y + {0,1}^d) ≠ ∅`. -/
theorem c7dClose_iff_common_shift :
    {d : Nat} → (x y : Vec d) →
    c7dClose x y = true ↔ ∃ b₁ b₂ : BitVec d, shift x b₁ = shift y b₂
  | 0, .nil, .nil => by
    exact ⟨fun _ => ⟨.nil, .nil, rfl⟩, fun _ => rfl⟩
  | _ + 1, .cons a x, .cons b y => by
    simp only [c7dClose, Bool.and_eq_true]
    constructor
    · rintro ⟨hab, hxy⟩
      rcases (c7Close_iff_common_shift a b).mp hab with ⟨r, s, hrs⟩
      rcases (c7dClose_iff_common_shift x y).mp hxy with ⟨b₁, b₂, hbb⟩
      exact ⟨.cons r b₁, .cons s b₂, by simp [shift, hrs, hbb]⟩
    · rintro ⟨b₁', b₂', h⟩
      cases b₁' with
      | cons r b₁ =>
        cases b₂' with
        | cons s b₂ =>
          simp only [shift, Vec.cons.injEq] at h
          exact ⟨(c7Close_iff_common_shift a b).mpr ⟨r, s, h.1⟩,
                 (c7dClose_iff_common_shift x y).mpr ⟨b₁, b₂, h.2⟩⟩

/-! ## Section 3: Complete Enumerations and Exact Cardinalities `7^d` and `2^d` -/

/-- Complete list of all `7^d` vectors in `Z_7^d`. -/
def allVecs : (d : Nat) → List (Vec d)
  | 0 => [.nil]
  | d + 1 => (List.finRange 7).flatMap (fun a => (allVecs d).map (fun x => .cons a x))

/-- Complete list of all `2^d` offsets in `{0,1}^d`. -/
def allBits : (d : Nat) → List (BitVec d)
  | 0 => [.nil]
  | d + 1 => [false, true].flatMap (fun b => (allBits d).map (fun r => .cons b r))

theorem allVecs_length : (d : Nat) → (allVecs d).length = 7 ^ d
  | 0 => rfl
  | d + 1 => by
    simp only [allVecs, length_flatMap_eq_sum, List.length_map, allVecs_length d]
    have hconst : ∀ (xs : List Z7), (xs.map (fun _ => 7 ^ d)).sum = xs.length * 7 ^ d := by
      intro xs
      induction xs with
      | nil => simp
      | cons _ t ih => simp [List.map_cons, List.sum_cons, ih, Nat.add_mul, Nat.one_mul]; omega
    rw [hconst, List.length_finRange, Nat.pow_succ, Nat.mul_comm]

theorem allVecs_mem : {d : Nat} → (v : Vec d) → v ∈ allVecs d
  | 0, .nil => by simp [allVecs]
  | d + 1, .cons a x => by
    rw [allVecs, List.mem_flatMap]
    exact ⟨a, List.mem_finRange a, List.mem_map.mpr ⟨x, allVecs_mem x, rfl⟩⟩

theorem nodup_finRange7 : (List.finRange 7).Nodup := by
  decide

theorem allVecs_nodup : (d : Nat) → (allVecs d).Nodup
  | 0 => by simp [allVecs]
  | d + 1 => by
    rw [allVecs]
    apply nodup_flatMap_of_disjoint
    · exact nodup_finRange7
    · intro a _
      exact nodup_map_of_inj (allVecs_nodup d) (fun x y h => by
        simp only [Vec.cons.injEq] at h; exact h.2)
    · intro a _ b _ hne z hza hzb
      rcases List.mem_map.mp hza with ⟨x, _, rfl⟩
      rcases List.mem_map.mp hzb with ⟨y, _, hy⟩
      simp only [Vec.cons.injEq] at hy
      exact hne hy.1.symm

theorem allBits_length : (d : Nat) → (allBits d).length = 2 ^ d
  | 0 => rfl
  | d + 1 => by
    simp [allBits, List.flatMap_cons, List.length_append, List.length_map, allBits_length d,
          Nat.pow_succ]
    omega

theorem allBits_mem : {d : Nat} → (b : BitVec d) → b ∈ allBits d
  | 0, .nil => by simp [allBits]
  | d + 1, .cons b r => by
    rw [allBits, List.mem_flatMap]
    refine ⟨b, ?_, List.mem_map.mpr ⟨r, allBits_mem r, rfl⟩⟩
    cases b <;> simp

theorem allBits_nodup : (d : Nat) → (allBits d).Nodup
  | 0 => by simp [allBits]
  | d + 1 => by
    rw [allBits]
    apply nodup_flatMap_of_disjoint
    · decide
    · intro b _
      exact nodup_map_of_inj (allBits_nodup d) (fun x y h => by
        simp only [BitVec.cons.injEq] at h; exact h.2)
    · intro b₁ _ b₂ _ hne z hz₁ hz₂
      rcases List.mem_map.mp hz₁ with ⟨x, _, rfl⟩
      rcases List.mem_map.mp hz₂ with ⟨y, _, hy⟩
      simp only [BitVec.cons.injEq] at hy
      exact hne hy.1.symm

/-! ## Section 4: `2^d`-Cube Packing, Independence, and Exact Hole Count -/

/-- The `2^d`-cube `x + {0,1}^d` inside `Z_7^d`. -/
def cube {d : Nat} (x : Vec d) : List (Vec d) :=
  (allBits d).map (shift x)

theorem cube_length {d : Nat} (x : Vec d) : (cube x).length = 2 ^ d := by
  simp [cube, List.length_map, allBits_length]

theorem cube_nodup {d : Nat} (x : Vec d) : (cube x).Nodup :=
  nodup_map_of_inj (allBits_nodup d) (shift_inj_right x)

theorem mem_cube_iff {d : Nat} {x v : Vec d} :
    v ∈ cube x ↔ ∃ b : BitVec d, shift x b = v := by
  simp only [cube, List.mem_map]
  constructor
  · rintro ⟨b, _, hb⟩; exact ⟨b, hb⟩
  · rintro ⟨b, hb⟩; exact ⟨b, allBits_mem b, hb⟩

/-- Exact cube disjointness criterion: two cubes are disjoint iff their bases
    are non-equal and non-adjacent in `C_7^{⊠ d}`. -/
theorem cubes_disjoint_iff {d : Nat} (x y : Vec d) :
    (∀ v, v ∈ cube x → v ∉ cube y) ↔ c7dClose x y = false := by
  constructor
  · intro hdisj
    cases h : c7dClose x y with
    | false => rfl
    | true =>
      rcases (c7dClose_iff_common_shift x y).mp h with ⟨b₁, b₂, heq⟩
      exact absurd (mem_cube_iff.mpr ⟨b₂, heq.symm⟩) (hdisj _ (mem_cube_iff.mpr ⟨b₁, rfl⟩))
  · intro hfalse v hvx hvy
    rcases mem_cube_iff.mp hvx with ⟨b₁, hb₁⟩
    rcases mem_cube_iff.mp hvy with ⟨b₂, hb₂⟩
    have htrue : c7dClose x y = true :=
      (c7dClose_iff_common_shift x y).mpr ⟨b₁, b₂, hb₁.trans hb₂.symm⟩
    simp [hfalse] at htrue

/-- Covered set `I + {0,1}^d` as a flat list (duplicate-free iff cubes are disjoint). -/
def covered {d : Nat} (I : List (Vec d)) : List (Vec d) :=
  I.flatMap cube

theorem covered_length {d : Nat} (I : List (Vec d)) :
    (covered I).length = I.length * 2 ^ d := by
  induction I with
  | nil => simp [covered]
  | cons x t ih =>
    change (cube x ++ covered t).length = (t.length + 1) * 2 ^ d
    rw [List.length_append, cube_length, ih, Nat.add_mul, Nat.one_mul]
    omega

/-- Independent set in `C_7^{⊠ d}`: duplicate-free with no two distinct vertices
    equal or adjacent in the strong product `C_7^{⊠ d}`. -/
def isIndependent {d : Nat} (I : List (Vec d)) : Prop :=
  I.Nodup ∧ ∀ x ∈ I, ∀ y ∈ I, x ≠ y → c7dClose x y = false

/-- Equivalence: for a duplicate-free set `I`, `I` is independent in `C_7^{⊠ d}`
    if and only if its `2^d`-cubes `x + {0,1}^d` are pairwise disjoint. -/
theorem isIndependent_iff_covered_nodup {d : Nat} (I : List (Vec d)) (hnd : I.Nodup) :
    isIndependent I ↔ (covered I).Nodup := by
  constructor
  · rintro ⟨_, hpair⟩
    apply nodup_flatMap_of_disjoint hnd
    · intro x _; exact cube_nodup x
    · intro x hx y hy hne
      exact (cubes_disjoint_iff x y).mpr (hpair x hx y hy hne)
  · intro hcov
    refine ⟨hnd, ?_⟩
    induction I with
    | nil => intro x hx; cases hx
    | cons a t ih =>
      rw [List.nodup_cons] at hnd
      have hcov_app : (cube a ++ covered t).Nodup := by
        simpa [covered, List.flatMap_cons] using hcov
      have htail_nodup : (covered t).Nodup := by
        have h : ∀ (l₁ l₂ : List (Vec d)), (l₁ ++ l₂).Nodup → l₂.Nodup := by
          intro l₁ l₂ hl
          induction l₁ with
          | nil => simpa using hl
          | cons _ r ihr =>
            rw [List.cons_append, List.nodup_cons] at hl
            exact ihr hl.2
        exact h (cube a) (covered t) hcov_app
      have hdisj_at : ∀ z, z ∈ cube a → z ∉ covered t := by
        have h : ∀ (l₁ l₂ : List (Vec d)), (l₁ ++ l₂).Nodup → ∀ z, z ∈ l₁ → z ∉ l₂ := by
          intro l₁ l₂ hl
          induction l₁ with
          | nil => intro z hz; cases hz
          | cons u r ihr =>
            rw [List.cons_append, List.nodup_cons] at hl
            intro z hz hz2
            rcases List.mem_cons.mp hz with rfl | hzr
            · exact hl.1 (List.mem_append_right r hz2)
            · exact ihr hl.2 z hzr hz2
        exact h (cube a) (covered t) hcov_app
      have htail := ih hnd.2 htail_nodup
      intro x hx y hy hne
      rcases List.mem_cons.mp hx with rfl | hxt <;> rcases List.mem_cons.mp hy with rfl | hyt
      · exact absurd rfl hne
      · apply (cubes_disjoint_iff x y).mp
        intro v hvx hvy
        exact hdisj_at v hvx (List.mem_flatMap.mpr ⟨y, hyt, hvy⟩)
      · apply (cubes_disjoint_iff x y).mp
        intro v hvx hvy
        exact hdisj_at v hvy (List.mem_flatMap.mpr ⟨x, hxt, hvx⟩)
      · exact htail x hxt y hyt hne

theorem covered_nodup_of_ind {d : Nat} {I : List (Vec d)} (hI : isIndependent I) :
    (covered I).Nodup :=
  (isIndependent_iff_covered_nodup I hI.1).mp hI

/-- Boolean membership test for `v ∈ I + {0,1}^d`. -/
def isCovered {d : Nat} (I : List (Vec d)) (v : Vec d) : Bool :=
  decide (v ∈ covered I)

/-- The hole set `U := Z_7^d \ (I + {0,1}^d)`. -/
def holes {d : Nat} (I : List (Vec d)) : List (Vec d) :=
  (allVecs d).filter (fun v => !(isCovered I v))

theorem holes_nodup {d : Nat} (I : List (Vec d)) : (holes I).Nodup :=
  nodup_filter_of_nodup _ (allVecs_nodup d)

/-- The covered vertices inside `allVecs d` have the exact same length as `covered I`. -/
theorem filter_covered_length {d : Nat} {I : List (Vec d)} (hI : isIndependent I) :
    ((allVecs d).filter (isCovered I)).length = I.length * 2 ^ d := by
  have h1 : ((allVecs d).filter (isCovered I)).Nodup :=
    nodup_filter_of_nodup _ (allVecs_nodup d)
  have h2 : (covered I).Nodup := covered_nodup_of_ind hI
  have heq := nodup_length_eq_of_iff h1 h2 (fun v => by
    simp [List.mem_filter, isCovered, allVecs_mem])
  rw [heq, covered_length]

/-- **Exact Hole-Count Partition Identity:**
    For any independent set `I` of `C_7^{⊠ d}`, `|U| + 2^d * |I| = 7^d`. -/
theorem holes_length_add {d : Nat} {I : List (Vec d)} (hI : isIndependent I) :
    (holes I).length + I.length * 2 ^ d = 7 ^ d := by
  have hpart := length_filter_add_not (allVecs d) (isCovered I)
  have hcov := filter_covered_length hI
  rw [allVecs_length d] at hpart
  unfold holes
  omega

/-- Trivial packing inequality `2^d * |I| ≤ 7^d`. -/
theorem covered_le_pow7 {d : Nat} {I : List (Vec d)} (hI : isIndependent I) :
    I.length * 2 ^ d ≤ 7 ^ d := by
  have := holes_length_add hI
  omega

/-- **Exact Hole-Count Formula:** `|U| = 7^d - 2^d * |I|`. -/
theorem holes_length_eq {d : Nat} {I : List (Vec d)} (hI : isIndependent I) :
    (holes I).length = 7 ^ d - I.length * 2 ^ d := by
  have := holes_length_add hI
  omega

/-! ## Section 5: 1D Line-Parity Defect Lemma (`|U| ≥ 7^{D-1}` for `D ≥ 1`) -/

/-- Projection onto the last `d` coordinates (`Z_7^{d+1} → Z_7^d`). -/
def tail {d : Nat} : Vec (d + 1) → Vec d
  | .cons _ t => t

/-- Boolean predicate selecting the 1D line `{ (a, t) | a ∈ Z_7 }` for fixed `t ∈ Z_7^d`. -/
def inLine {d : Nat} (t : Vec d) (v : Vec (d + 1)) : Bool :=
  decide (tail v = t)

/-- A single `(d+1)`-cube intersects every 1D line in an even number of vertices
    (either `0` if `t` misses the projected `d`-cube, or `2` if it hits it). -/
theorem cube_line_count_even {d : Nat} (x : Vec (d + 1)) (t : Vec d) :
    ∃ k : Nat, ((cube x).filter (inLine t)).length = 2 * k := by
  cases x with
  | cons a s =>
    refine ⟨((allBits d).filter (fun r => decide (shift s r = t))).length, ?_⟩
    have hcube : cube (.cons a s) =
        ((allBits d).map (fun r => shift (.cons a s) (.cons false r))) ++
        ((allBits d).map (fun r => shift (.cons a s) (.cons true r))) := by
      simp [cube, allBits, List.flatMap_cons, List.map_append, List.map_map]
      rfl
    have hlen_bit : ∀ b : Bool,
        (((allBits d).map (fun r => shift (.cons a s) (.cons b r))).filter (inLine t)).length =
        ((allBits d).filter (fun r => decide (shift s r = t))).length := by
      intro b
      induction (allBits d) with
      | nil => rfl
      | cons r rs ih =>
        simp only [List.map_cons, List.filter_cons, inLine, shift, tail] at ih ⊢
        by_cases h : shift s r = t <;> simp [h, ih]
    rw [hcube, List.filter_append, List.length_append, hlen_bit false, hlen_bit true]
    omega

/-- The total number of covered vertices on any 1D line `t` is even. -/
theorem covered_line_count_even {d : Nat} (I : List (Vec (d + 1))) (t : Vec d) :
    ∃ m : Nat, ((covered I).filter (inLine t)).length = 2 * m := by
  induction I with
  | nil => exact ⟨0, by simp [covered]⟩
  | cons x xs ih =>
    rcases cube_line_count_even x t with ⟨kx, hkx⟩
    rcases ih with ⟨m, hm⟩
    refine ⟨kx + m, ?_⟩
    simp only [covered, List.flatMap_cons, List.filter_append, List.length_append]
    rw [hkx]
    change 2 * kx + ((covered xs).filter (inLine t)).length = 2 * (kx + m)
    rw [hm]
    omega

/-- Every 1D line in `allVecs (d+1)` has exact length `7`. -/
theorem line_length_eq_7 {d : Nat} (t : Vec d) :
    ((allVecs (d + 1)).filter (inLine t)).length = 7 := by
  have h1 : ((allVecs (d + 1)).filter (inLine t)).Nodup :=
    nodup_filter_of_nodup _ (allVecs_nodup (d + 1))
  let explicitLine : List (Vec (d + 1)) := (List.finRange 7).map (fun a => .cons a t)
  have h2 : explicitLine.Nodup :=
    nodup_map_of_inj nodup_finRange7 (fun a b h => by
      simp only [Vec.cons.injEq] at h; exact h.1)
  have hlen := nodup_length_eq_of_iff h1 h2 (fun v => by
    cases v with
    | cons a s =>
      simp [List.mem_filter, inLine, tail, allVecs_mem, explicitLine, List.mem_map,
            List.mem_finRange, eq_comm])
  rw [hlen]
  simp [explicitLine, List.length_map, List.length_finRange]

/-- **Per-Line Parity Defect:** On every 1D line `t ∈ Z_7^d`, an independent set
    covers at most `6` vertices (even count `≤ 7`), leaving at least `1` hole. -/
theorem line_has_hole {d : Nat} {I : List (Vec (d + 1))} (hI : isIndependent I) (t : Vec d) :
    1 ≤ ((holes I).filter (inLine t)).length := by
  have hcov_line_eq :
      ((allVecs (d + 1)).filter (fun v => inLine t v && isCovered I v)).length =
      ((covered I).filter (inLine t)).length := by
    apply nodup_length_eq_of_iff
    · exact nodup_filter_of_nodup _ (allVecs_nodup (d + 1))
    · exact nodup_filter_of_nodup _ (covered_nodup_of_ind hI)
    · intro v
      simp [List.mem_filter, isCovered, allVecs_mem, Bool.and_eq_true, and_comm]
  have hsplit :
      ((allVecs (d + 1)).filter (fun v => inLine t v && isCovered I v)).length +
      ((holes I).filter (inLine t)).length =
      ((allVecs (d + 1)).filter (inLine t)).length := by
    have h := length_filter_add_not ((allVecs (d + 1)).filter (inLine t)) (isCovered I)
    simp only [List.filter_filter] at h
    have hcomm1 : (fun v => isCovered I v && inLine t v) = (fun v => inLine t v && isCovered I v) := by
      funext v; cases isCovered I v <;> cases inLine t v <;> rfl
    have hcomm2 : (fun v => !isCovered I v && inLine t v) = (fun v => inLine t v && !isCovered I v) := by
      funext v; cases isCovered I v <;> cases inLine t v <;> rfl
    have hh : (holes I).filter (inLine t) =
        (allVecs (d + 1)).filter (fun v => inLine t v && !isCovered I v) := by
      simp [holes, List.filter_filter]
    rw [hcomm1, hcomm2, ← hh] at h
    exact h
  have hline7 := line_length_eq_7 t
  have hle7 : ((covered I).filter (inLine t)).length ≤ 7 := by
    rw [← hcov_line_eq]
    omega
  rcases covered_line_count_even I t with ⟨m, hm⟩
  rw [hm] at hle7 hcov_line_eq
  omega

/-- **1D Line-Parity Defect Theorem (`|U| ≥ 7^{D-1}`):**
    For every dimension `D = d + 1 ≥ 1` and every independent set `I` of `C_7^{⊠ (d+1)}`,
    the hole set `U = Z_7^{d+1} \ (I + {0,1}^{d+1})` satisfies `|U| ≥ 7^d`. -/
theorem holes_ge_pow7 {d : Nat} {I : List (Vec (d + 1))} (hI : isIndependent I) :
    7 ^ d ≤ (holes I).length := by
  have hsum := length_eq_sum_fiber_lengths (allVecs d) (holes I) tail
    (allVecs_nodup d) (fun v _ => allVecs_mem (tail v))
  have hlb : (allVecs d).length * 1 ≤
      ((allVecs d).map (fun t => ((holes I).filter (fun v => decide (tail v = t))).length)).sum :=
    sum_ge_mul_length (fun t _ => line_has_hole hI t)
  rw [allVecs_length d, Nat.mul_one] at hlb
  omega

/-- **Exact `2^d`-Cube Packing Upper Bound (`D = d + 1 ≥ 1`):**
    `2^{d+1} * |I| + 7^d ≤ 7^{d+1}`, hence `2^{d+1} * |I| ≤ 6 * 7^d`,
    equivalently `2^d * |I| ≤ 3 * 7^d` (i.e. `|I| ≤ 3 * 3.5^d = 3 * 3.5^{D-1}`). -/
theorem cube_packing_bound_raw {d : Nat} {I : List (Vec (d + 1))} (hI : isIndependent I) :
    I.length * 2 ^ (d + 1) ≤ 7 ^ (d + 1) - 7 ^ d := by
  have hhole := holes_length_add hI
  have hpar := holes_ge_pow7 hI
  omega

theorem cube_packing_bound_6 {d : Nat} {I : List (Vec (d + 1))} (hI : isIndependent I) :
    I.length * 2 ^ (d + 1) ≤ 6 * 7 ^ d := by
  have hraw := cube_packing_bound_raw hI
  have hpow : 7 ^ (d + 1) = 7 * 7 ^ d := by rw [Nat.pow_succ, Nat.mul_comm]
  omega

theorem cube_packing_bound {d : Nat} {I : List (Vec (d + 1))} (hI : isIndependent I) :
    I.length * 2 ^ d ≤ 3 * 7 ^ d := by
  have h6 := cube_packing_bound_6 hI
  have h2 : I.length * 2 ^ (d + 1) = 2 * (I.length * 2 ^ d) := by
    rw [Nat.pow_succ 2 d]
    ac_rfl
  rw [h2] at h6
  omega

/-- Equivalently, in dimension `D ≥ 1`, `2^D * |I| ≤ 6 * 7^{D-1}` and `2^{D-1} * |I| ≤ 3 * 7^{D-1}`. -/
theorem cube_packing_bound_dim {D : Nat} (hD : 1 ≤ D) {I : List (Vec D)} (hI : isIndependent I) :
    I.length * 2 ^ D ≤ 7 ^ D - 7 ^ (D - 1) ∧
    I.length * 2 ^ D ≤ 6 * 7 ^ (D - 1) ∧
    I.length * 2 ^ (D - 1) ≤ 3 * 7 ^ (D - 1) := by
  cases D with
  | zero => omega
  | succ d =>
    refine ⟨cube_packing_bound_raw hI, cube_packing_bound_6 hI, cube_packing_bound hI⟩

/-! ## Section 6: Exact `d = 2` Result (`α(C_7^{⊠ 2}) = 10` via `|U| ≥ 9` and `4*11+9 > 49`) -/

/-- At `d = 2`, 1D line parity gives `|U| ≥ 7`. -/
theorem holes_ge_7_d2 {I : List (Vec 2)} (hI : isIndependent I) :
    7 ≤ (holes I).length := by
  simpa using holes_ge_pow7 (d := 1) hI

/-- At `d = 2`, combining `|U| ≥ 7` with `|U| = 49 - 4 * |I| ≡ 1 (mod 4)` forces `|U| ≥ 9`. -/
theorem holes_ge_9_d2 {I : List (Vec 2)} (hI : isIndependent I) :
    9 ≤ (holes I).length := by
  have hadd := holes_length_add hI
  have h7 := holes_ge_7_d2 hI
  have h49 : 7 ^ 2 = 49 := rfl
  have h4 : 2 ^ 2 = 4 := rfl
  rw [h49, h4] at hadd
  omega

/-- Because `4 * 11 + 9 = 53 > 49`, no independent set of `C_7^{⊠ 2}` has size `11` or more. -/
theorem no_size_11_c7_sq {I : List (Vec 2)} (hI : isIndependent I) :
    4 * 11 + 9 > 49 ∧ I.length ≠ 11 := by
  have hadd := holes_length_add hI
  have h9 := holes_ge_9_d2 hI
  have h49 : 7 ^ 2 = 49 := rfl
  have h4 : 2 ^ 2 = 4 := rfl
  rw [h49, h4] at hadd
  exact ⟨by decide, by omega⟩

/-- **Exact `d = 2` Independence Upper Bound:** `α(C_7^{⊠ 2}) ≤ 10`. -/
theorem alpha_c7_sq_le_10 {I : List (Vec 2)} (hI : isIndependent I) :
    I.length ≤ 10 := by
  have hadd := holes_length_add hI
  have h9 := holes_ge_9_d2 hI
  have h49 : 7 ^ 2 = 49 := rfl
  have h4 : 2 ^ 2 = 4 := rfl
  rw [h49, h4] at hadd
  omega

/-- Helper to construct a vertex in `Z_7^2`. -/
private def v2 (a b : Z7) : Vec 2 := .cons a (.cons b .nil)

/-- Explicit 10-element independent set in `C_7^{⊠ 2}`. -/
def witnessC7Sq10 : List (Vec 2) :=
  [v2 0 0, v2 0 2, v2 1 4, v2 2 1, v2 2 6,
   v2 3 3, v2 4 0, v2 4 5, v2 5 2, v2 6 4]

/-- Executable pairwise independence check for decidable kernel verification. -/
def checkIndep {d : Nat} (I : List (Vec d)) : Bool :=
  I.Nodup && I.all (fun x => I.all (fun y => (x == y) || !c7dClose x y))

theorem checkIndep_sound {d : Nat} {I : List (Vec d)} (h : checkIndep I = true) :
    isIndependent I := by
  unfold checkIndep at h
  simp only [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, Bool.or_eq_true,
             beq_iff_eq, Bool.not_eq_true'] at h
  refine ⟨h.1, ?_⟩
  intro x hx y hy hne
  rcases h.2 x hx y hy with heq | hfalse
  · exact absurd heq hne
  · exact hfalse

/-- Tightness: `witnessC7Sq10` is a verified 10-element independent set in `C_7^{⊠ 2}`
    (packing `10` disjoint `2×2` cubes with exactly `9` holes in `Z_7^2`). -/
theorem witnessC7Sq10_length : witnessC7Sq10.length = 10 := rfl

theorem witnessC7Sq10_indep : isIndependent witnessC7Sq10 :=
  checkIndep_sound (by decide)

theorem witnessC7Sq10_holes : (holes witnessC7Sq10).length = 9 := by
  have h := holes_length_add witnessC7Sq10_indep
  rw [witnessC7Sq10_length] at h
  omega

/-- Also verify `d = 1` tightness: `α(C_7) ≤ 3` and `{(0), (2), (4)}` achieves `3` (with `1` hole). -/
def witnessC7_3 : List (Vec 1) := [.cons 0 .nil, .cons 2 .nil, .cons 4 .nil]

theorem alpha_c7_le_3 {I : List (Vec 1)} (hI : isIndependent I) : I.length ≤ 3 := by
  have h := cube_packing_bound (d := 0) hI
  omega

theorem witnessC7_3_indep : isIndependent witnessC7_3 :=
  checkIndep_sound (by decide)

theorem witnessC7_3_holes : (holes witnessC7_3).length = 1 := by
  have h := holes_length_add witnessC7_3_indep
  change (holes witnessC7_3).length + 3 * 2 ^ 1 = 7 ^ 1 at h
  omega

/-! ## Section 7: Exact Asymptotic Obstruction (`M ≤ 3 * 3.5^{d-1}`, `(2θ/7)^d → 0`) -/

/-- Elementary Bernoulli inequality in `Nat`:
    `(a + δ)^n ≥ a^n + n * a^{n-1} * δ` (stated with `n = k + 1` to avoid truncation). -/
theorem nat_bernoulli_succ (a δ k : Nat) :
    a ^ (k + 1) + (k + 1) * a ^ k * δ ≤ (a + δ) ^ (k + 1) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hmul : (a ^ (k + 1) + (k + 1) * a ^ k * δ) * (a + δ) ≤ (a + δ) ^ (k + 1) * (a + δ) :=
      Nat.mul_le_mul_right (a + δ) ih
    have hexpand :
        a ^ (k + 2) + (k + 2) * a ^ (k + 1) * δ ≤
        (a ^ (k + 1) + (k + 1) * a ^ k * δ) * (a + δ) := by
      have hp : a ^ (k + 2) = a ^ (k + 1) * a := Nat.pow_succ a (k + 1)
      have hp1 : a ^ (k + 1) = a ^ k * a := Nat.pow_succ a k
      calc
        a ^ (k + 2) + (k + 2) * a ^ (k + 1) * δ
            = a ^ (k + 1) * a + a ^ (k + 1) * δ + (k + 1) * a ^ (k + 1) * δ := by
                have h2 : (k + 2) * a ^ (k + 1) * δ = (k + 1) * a ^ (k + 1) * δ + a ^ (k + 1) * δ := by
                  have : k + 2 = (k + 1) + 1 := rfl
                  rw [this, Nat.add_mul, Nat.one_mul, Nat.add_mul]
                omega
        _ = a ^ (k + 1) * a + a ^ (k + 1) * δ + (k + 1) * a ^ k * δ * a := by
              rw [hp1]
              have : (k + 1) * (a ^ k * a) * δ = (k + 1) * a ^ k * δ * a := by
                simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
              omega
        _ ≤ a ^ (k + 1) * a + a ^ (k + 1) * δ + (k + 1) * a ^ k * δ * a +
            (k + 1) * a ^ k * δ * δ := Nat.le_add_right ..
        _ = (a ^ (k + 1) + (k + 1) * a ^ k * δ) * (a + δ) := by
              simp only [Nat.add_mul, Nat.mul_add]; omega
    calc
      a ^ (k + 2) + (k + 2) * a ^ (k + 1) * δ
          ≤ (a ^ (k + 1) + (k + 1) * a ^ k * δ) * (a + δ) := hexpand
      _ ≤ (a + δ) ^ (k + 1) * (a + δ) := hmul
      _ = (a + δ) ^ (k + 2) := (Nat.pow_succ (a + δ) (k + 1)).symm

/-- **Asymptotic Ratio Kill (Generalized Constant-Fraction Defect):**
    For ANY constant fraction `a / b < 1` (`b > a`) and ANY target base `p / q < 7 / 2`
    (`2 * p < 7 * q`, `q > 0`), the defect bound `((b - a) / b) * (7 / 2)^d` strictly
    exceeds `(p / q)^d` for all sufficiently large `d`.
    Cleared denominators: `p^d * b * 2^d < (b - a) * (7 * q)^d`. -/
theorem constant_defect_cannot_beat_3_5 (a b p q : Nat)
    (hab : a < b) (_hq : 0 < q) (hpq : 2 * p < 7 * q) :
    ∃ d0 : Nat, ∀ d : Nat, d0 ≤ d →
      p ^ d * b * 2 ^ d < (b - a) * (7 * q) ^ d := by
  by_cases hp : p = 0
  · refine ⟨1, fun d hd => ?_⟩
    subst hp
    have h0 : (0 : Nat) ^ d = 0 := Nat.zero_pow (by omega)
    have hpos1 : 0 < b - a := by omega
    have hpos2 : 0 < (7 * q) ^ d := Nat.pow_pos (by omega)
    simp only [h0, Nat.zero_mul]
    exact Nat.mul_pos hpos1 hpos2
  · have hδ : 1 ≤ 7 * q - 2 * p := by omega
    refine ⟨b * (2 * p) + 1, fun d hd => ?_⟩
    cases d with
    | zero => omega
    | succ k =>
      have hbern : (2 * p) ^ (k + 1) + (k + 1) * (2 * p) ^ k * 1 ≤ (7 * q) ^ (k + 1) := by
        have hle : 2 * p + 1 ≤ 7 * q := by omega
        calc
          (2 * p) ^ (k + 1) + (k + 1) * (2 * p) ^ k * 1
              ≤ (2 * p + 1) ^ (k + 1) := nat_bernoulli_succ (2 * p) 1 k
          _ ≤ (7 * q) ^ (k + 1) := Nat.pow_le_pow_left hle (k + 1)
      simp only [Nat.mul_one] at hbern
      have hlhs_eq : p ^ (k + 1) * b * 2 ^ (k + 1) = (b * (2 * p)) * (2 * p) ^ k := by
        rw [Nat.pow_succ p k, Nat.pow_succ 2 k, Nat.mul_pow 2 p k]
        ac_rfl
      have h2p_pos : 0 < (2 * p) ^ k := Nat.pow_pos (by omega)
      have hk_bound : b * (2 * p) < k + 1 := by omega
      have hba : 1 ≤ b - a := by omega
      have hlt : (b * (2 * p)) * (2 * p) ^ k < (k + 1) * (2 * p) ^ k :=
        Nat.mul_lt_mul_of_pos_right hk_bound h2p_pos
      have hstep : (b * (2 * p)) * (2 * p) ^ k < (7 * q) ^ (k + 1) :=
        Nat.lt_of_lt_of_le (by omega) hbern
      rw [hlhs_eq]
      calc
        (b * (2 * p)) * (2 * p) ^ k < (7 * q) ^ (k + 1) := hstep
        _ = 1 * (7 * q) ^ (k + 1) := (Nat.one_mul _).symm
        _ ≤ (b - a) * (7 * q) ^ (k + 1) := Nat.mul_le_mul_right _ hba

/-- **Exact `3 * 3.5^{d-1}` Bound Cannot Beat `3.5` Asymptotically:**
    For ANY rational `p / q < 7 / 2` (`2 * p < 7 * q`, `q > 0`), there exists `d0 ≥ 1`
    such that for all `d ≥ d0`, `(p / q)^d < 3 * (7 / 2)^{d-1}` (exact cleared form:
    `p^d * 2^{d-1} < 3 * 7^{d-1} * q^d`). -/
theorem defect_bound_cannot_beat_3_5 (p q : Nat)
    (hq : 0 < q) (hpq : 2 * p < 7 * q) :
    ∃ d0 : Nat, 1 ≤ d0 ∧ ∀ d : Nat, d0 ≤ d →
      p ^ d * 2 ^ (d - 1) < 3 * 7 ^ (d - 1) * q ^ d := by
  by_cases hp : p = 0
  · refine ⟨1, Nat.le_refl 1, fun d hd => ?_⟩
    subst hp
    have h0 : (0 : Nat) ^ d = 0 := Nat.zero_pow (by omega)
    have hrhs : 0 < 3 * 7 ^ (d - 1) * q ^ d :=
      Nat.mul_pos (Nat.mul_pos (by decide) (Nat.pow_pos (by decide))) (Nat.pow_pos hq)
    simp only [h0, Nat.zero_mul]
    exact hrhs
  · refine ⟨2 * p * p + 2, by omega, fun d hd => ?_⟩
    cases d with
    | zero => omega
    | succ k =>
      cases k with
      | zero => omega
      | succ m =>
        have hle : 2 * p + 1 ≤ 7 * q := by omega
        have hbern : (2 * p) ^ (m + 1) + (m + 1) * (2 * p) ^ m * 1 ≤ (7 * q) ^ (m + 1) :=
          Nat.le_trans (nat_bernoulli_succ (2 * p) 1 m) (Nat.pow_le_pow_left hle (m + 1))
        simp only [Nat.mul_one] at hbern
        have hmul := Nat.mul_le_mul_left (3 * q) hbern
        have hpow_pos : 0 < (2 * p) ^ m := Nat.pow_pos (by omega)
        have hstep1 : p * (2 * p) ^ (m + 1) < 3 * q * ((2 * p) ^ (m + 1) + (m + 1) * (2 * p) ^ m) := by
          have hl : p * (2 * p) ^ (m + 1) = (2 * p * p) * (2 * p) ^ m := by
            rw [Nat.pow_succ (2 * p) m]
            ac_rfl
          have hr : 3 * q * ((2 * p) ^ (m + 1) + (m + 1) * (2 * p) ^ m) =
              (3 * q * (2 * p) + 3 * q * (m + 1)) * (2 * p) ^ m := by
            have h1 : 3 * q * ((2 * p) ^ (m + 1)) = 3 * q * (2 * p) * (2 * p) ^ m := by
              rw [Nat.pow_succ (2 * p) m]; ac_rfl
            have h2 : 3 * q * ((m + 1) * (2 * p) ^ m) = 3 * q * (m + 1) * (2 * p) ^ m := by
              ac_rfl
            rw [Nat.mul_add, h1, h2, Nat.add_mul]
          rw [hl, hr]
          have hcoeff : 2 * p * p < 3 * q * (2 * p) + 3 * q * (m + 1) := by
            have hm : 2 * p * p < m + 1 := by omega
            have hq1 : m + 1 ≤ 3 * q * (m + 1) := by
              have : 1 ≤ 3 * q := by omega
              calc m + 1 = 1 * (m + 1) := (Nat.one_mul _).symm
                _ ≤ 3 * q * (m + 1) := Nat.mul_le_mul_right (m + 1) this
            omega
          exact Nat.mul_lt_mul_of_pos_right hcoeff hpow_pos
        have hlt : p * (2 * p) ^ (m + 1) < 3 * q * (7 * q) ^ (m + 1) :=
          Nat.lt_of_lt_of_le hstep1 hmul
        have hlhs_eq : p ^ (m + 2) * 2 ^ (m + 1) = p * (2 * p) ^ (m + 1) := by
          rw [Nat.pow_succ p (m + 1), Nat.mul_pow 2 p (m + 1)]
          ac_rfl
        have hrhs_eq : 3 * 7 ^ (m + 1) * q ^ (m + 2) = 3 * q * (7 * q) ^ (m + 1) := by
          rw [Nat.pow_succ q (m + 1), Nat.mul_pow 7 q (m + 1)]
          ac_rfl
        change p ^ (m + 2) * 2 ^ (m + 1) < 3 * 7 ^ (m + 1) * q ^ (m + 2)
        rw [hlhs_eq, hrhs_eq]
        exact hlt

/-- **Exponential Decay of Covered Fraction `(2θ / 7)^d → 0`:**
    For any rational `θ = p / q` strictly below `7 / 2` (`2 * p < 7 * q`, `q > 0`)
    and any positive integer `K ≥ 1`, there exists `d0` such that for all `d ≥ d0`,
    `(2 * p / (7 * q))^d < 1 / K` (cleared form: `K * (2 * p)^d < (7 * q)^d`). -/
theorem covered_fraction_decays_to_zero (p q K : Nat)
    (_hq : 0 < q) (_hK : 0 < K) (hpq : 2 * p < 7 * q) :
    ∃ d0 : Nat, ∀ d : Nat, d0 ≤ d →
      K * (2 * p) ^ d < (7 * q) ^ d := by
  by_cases hp : p = 0
  · refine ⟨1, fun d hd => ?_⟩
    subst hp
    have h0 : (0 : Nat) ^ d = 0 := Nat.zero_pow (by omega)
    have hpos : 0 < (7 * q) ^ d := Nat.pow_pos (by omega)
    simpa [h0] using hpos
  · refine ⟨K * (2 * p) + 1, fun d hd => ?_⟩
    cases d with
    | zero => omega
    | succ k =>
      have hle : 2 * p + 1 ≤ 7 * q := by omega
      have hbern : (2 * p) ^ (k + 1) + (k + 1) * (2 * p) ^ k * 1 ≤ (7 * q) ^ (k + 1) :=
        Nat.le_trans (nat_bernoulli_succ (2 * p) 1 k) (Nat.pow_le_pow_left hle (k + 1))
      simp only [Nat.mul_one] at hbern
      have hpow_pos : 0 < (2 * p) ^ k := Nat.pow_pos (by omega)
      have hcoeff : K * (2 * p) < k + 1 := by omega
      have hlt : K * (2 * p) ^ (k + 1) < (2 * p) ^ (k + 1) + (k + 1) * (2 * p) ^ k := by
        have hl : K * (2 * p) ^ (k + 1) = (K * (2 * p)) * (2 * p) ^ k := by
          rw [Nat.pow_succ (2 * p) k]
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
        rw [hl]
        have h1 : (K * (2 * p)) * (2 * p) ^ k < (k + 1) * (2 * p) ^ k :=
          Nat.mul_lt_mul_of_pos_right hcoeff hpow_pos
        omega
      exact Nat.lt_of_lt_of_le hlt hbern

/-- Concrete instantiation for Lovász `ϑ(C_7) = 3.3176672073940954 < 3318 / 1000 = 1659 / 500`:
    The covered fraction `(2 * ϑ / 7)^d ≤ (1659 / 1750)^d → 0` (so hole fraction `|U|/7^d → 1`). -/
theorem theta_c7_covered_fraction_decays (K : Nat) (hK : 0 < K) :
    ∃ d0 : Nat, ∀ d : Nat, d0 ≤ d →
      K * (2 * 1659) ^ d < (7 * 500) ^ d :=
  covered_fraction_decays_to_zero 1659 500 K (by decide) hK (by decide)

/-- Concrete exact finite-`d` comparison table (`θ_hi = 3318 / 1000 > ϑ(C_7)`):
    - At `d = 1`: `3 * (7/2)^0 = 3 < 3.318` (beats `ϑ(C_7)^1`).
    - At `d = 2`: `3 * (7/2)^1 = 21/2 = 10.5 < 11.009124` (beats `ϑ(C_7)^2`).
    - At `d = 3`: `3 * (7/2)^2 = 147/4 = 36.75 > 36.528273` (already loses to `ϑ(C_7)^3`).
    - At `d = 4`: `3 * (7/2)^3 = 1029/8 = 128.625 > 121.200811`.
    - For all `d ≥ 3`, `3 * (7/2)^{d-1}` strictly exceeds `ϑ(C_7)^d` (even using
      the tighter upper bound `θ_tight = 33176673 / 10000000`). -/
theorem finite_d_comparison_tight :
    -- d = 1: 3 < 3.3176672 < ϑ(C_7)
    3 * 7 ^ 0 * 10000000 ^ 1 < 33176672 ^ 1 * 2 ^ 0 ∧
    -- d = 2: 10.5 < (3.3176672)^2 < ϑ(C_7)^2
    3 * 7 ^ 1 * 10000000 ^ 2 < 33176672 ^ 2 * 2 ^ 1 ∧
    -- d = 3: (3.3176673)^3 < 36.75 (3 * 3.5^2)
    33176673 ^ 3 * 2 ^ 2 < 3 * 7 ^ 2 * 10000000 ^ 3 ∧
    -- d = 4: (3.3176673)^4 < 128.625 (3 * 3.5^3)
    33176673 ^ 4 * 2 ^ 3 < 3 * 7 ^ 3 * 10000000 ^ 4 := by
  decide

/-- At `d = 3`, even the exact inequality `ϑ(C_7)^d < 3 * (7/2)^{d-1}` holds for ALL `d ≥ 3`
    (verified directly by induction from the `d = 3` base case since `33176673 / 10000000 < 7 / 2`). -/
theorem theta_c7_below_defect_bound_all_ge_3 (d : Nat) (hd : 3 ≤ d) :
    33176673 ^ d * 2 ^ (d - 1) < 3 * 7 ^ (d - 1) * 10000000 ^ d := by
  induction d with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 2
    · subst hk
      exact finite_d_comparison_tight.2.2.1
    · have hk3 : 3 ≤ k := by omega
      have hprev := ih hk3
      have hstep : 2 * 33176673 ≤ 7 * 10000000 := by decide
      have hl : 33176673 ^ (k + 1) * 2 ^ k =
          (33176673 ^ k * 2 ^ (k - 1)) * (2 * 33176673) := by
        have hksub : k = (k - 1) + 1 := by omega
        have h2 : 2 ^ k = 2 ^ (k - 1) * 2 := by
          calc 2 ^ k = 2 ^ ((k - 1) + 1) := by rw [← hksub]
            _ = 2 ^ (k - 1) * 2 := Nat.pow_succ 2 (k - 1)
        rw [Nat.pow_succ 33176673 k, h2]
        ac_rfl
      have hr : 3 * 7 ^ k * 10000000 ^ (k + 1) =
          (3 * 7 ^ (k - 1) * 10000000 ^ k) * (7 * 10000000) := by
        have hksub : k = (k - 1) + 1 := by omega
        have h7 : 7 ^ k = 7 ^ (k - 1) * 7 := by
          calc 7 ^ k = 7 ^ ((k - 1) + 1) := by rw [← hksub]
            _ = 7 ^ (k - 1) * 7 := Nat.pow_succ 7 (k - 1)
        rw [Nat.pow_succ 10000000 k, h7]
        ac_rfl
      change 33176673 ^ (k + 1) * 2 ^ k < 3 * 7 ^ k * 10000000 ^ (k + 1)
      rw [hl, hr]
      have h1 : (33176673 ^ k * 2 ^ (k - 1)) * (2 * 33176673) <
          (3 * 7 ^ (k - 1) * 10000000 ^ k) * (2 * 33176673) :=
        Nat.mul_lt_mul_of_pos_right hprev (by decide)
      have h2 : (3 * 7 ^ (k - 1) * 10000000 ^ k) * (2 * 33176673) ≤
          (3 * 7 ^ (k - 1) * 10000000 ^ k) * (7 * 10000000) :=
        Nat.mul_le_mul_left _ hstep
      exact Nat.lt_of_lt_of_le h1 h2

end Bucket19HoleCounting

/-! ## Axiom Audit -/
#print axioms Bucket19HoleCounting.isIndependent_iff_covered_nodup
#print axioms Bucket19HoleCounting.holes_length_add
#print axioms Bucket19HoleCounting.holes_length_eq
#print axioms Bucket19HoleCounting.holes_ge_pow7
#print axioms Bucket19HoleCounting.cube_packing_bound
#print axioms Bucket19HoleCounting.cube_packing_bound_dim
#print axioms Bucket19HoleCounting.holes_ge_9_d2
#print axioms Bucket19HoleCounting.no_size_11_c7_sq
#print axioms Bucket19HoleCounting.alpha_c7_sq_le_10
#print axioms Bucket19HoleCounting.witnessC7Sq10_indep
#print axioms Bucket19HoleCounting.witnessC7Sq10_holes
#print axioms Bucket19HoleCounting.constant_defect_cannot_beat_3_5
#print axioms Bucket19HoleCounting.defect_bound_cannot_beat_3_5
#print axioms Bucket19HoleCounting.covered_fraction_decays_to_zero
#print axioms Bucket19HoleCounting.theta_c7_covered_fraction_decays
#print axioms Bucket19HoleCounting.finite_d_comparison_tight
#print axioms Bucket19HoleCounting.theta_c7_below_defect_bound_all_ge_3

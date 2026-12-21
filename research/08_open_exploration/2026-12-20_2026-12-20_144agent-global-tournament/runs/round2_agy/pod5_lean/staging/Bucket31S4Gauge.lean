/-!
# Bucket 31: Ordered `H ≤ S_4` Bipartition Rigidity Lemma

Standalone pure Lean 4.32.2 module (`Init` only, zero external imports, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms).

Formally proves the complete finite algebraic classification of ALL 30 subgroups
`H ≤ S_4` in `K_{4,SOS}` / `J_4` mode (`T = Q + c · J_4`, `Q ⪰ 0`, `T_{ii,ii} = 1`,
`Sym_H(T) = 0` on non-clique 4-tuples) and the exact diagonal-subspace collapse to
Lovász `ϑ(G)` in `D_2` mode (`T = Q + c · q_0 q_0ᵀ`, `q_0 = vec(I_n)`), grounding
Bucket 31 (`p2_w10` / `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8):

1. **Self-Contained Ordered Algebraic Layer (`OrdCommRing`, `OrdCommDomain`)**
   - Minimal ordered commutative ring and domain structures with zero Mathlib
     dependency, plus concrete instances `Int` and `Q` (rationals with `inv8 = 1/8`).
   - Finite sums (`sumList`), quadratic forms (`quadForm2`), and zero-division PSD
     Cauchy–Schwarz (`psd_offdiag_zero_of_diag_zero`): for symmetric PSD `Q` over any
     `OrdCommDomain`, `Q p p = 0 → ∀ q, Q p q = 0` via `v = -(Q q q + 1) e_p + Q p q · e_q`.

2. **`S_4`, Pair Partitions `{A, B, C}`, and Quotient `π : S_4 → S_3`**
   - `Perm4` with all 24 permutations (`s4List`), verified `Nodup` and full group laws.
   - Right action `act4` on 4-tuples and induced right action `actPart` on `{A, B, C}`:
     - `A = {{0,2}, {1,3}}` (matrix entries `((i,j),(i,j))`, `((j,i),(j,i))`),
     - `B = {{0,3}, {1,2}}` (matrix entries `((i,j),(j,i))`, `((j,i),(i,j))`),
     - `C = {{0,1}, {2,3}}` (matrix entries `((i,i),(j,j))`, `((j,j),(i,i))`).
   - `projS3 : Perm4 → S3Elem` is a surjective homomorphism with kernel `V_4` (order 4)
     and order-8 stabilizers `B_2 = Stab(C)`, `Stab_A = Stab(A)`, `Stab_B = Stab(B)`.
   - Rigidity `isRigid H := (H ⊆ B_2) ∨ (H ⊆ Stab_A) ↔ ¬ (∃ g ∈ H, actPart g A = C)`.

3. **Unconditional `J_4` Rigidity Theorem (`isRigid H → c = 0`)**
   - For ANY `IsSubgroup4 H` with `isRigid H`, ANY non-complete graph `G`, and ANY
     `J4Feas H G Q c` over ANY `OrdCommDomain R`: **`c = 0`** (`ψ_4 = +∞`).

4. **Universal Exact `Kbar_2` Witness & Optimality (`¬ isRigid H → c_max(Kbar_2) = 1/8`)**
   - Single universal exact integer PSD matrix
       `Q8 = [[7,-1,-1,-5], [-1,3,-1,-1], [-1,-1,3,-1], [-5,-1,-1,7]]`
          `= 6 w₁ w₁ᵀ + 2 w₂ w₂ᵀ + w₃ w₃ᵀ`,
     with `w₁ = (1,0,0,-1)`, `w₂ = (0,1,-1,0)`, `w₃ = (1,-1,-1,1)`.
   - `T8 = Q8 + J_4` has `T8(00,00) = T8(11,11) = 8`, `0` on all `(3,1)/(1,3)` tuples,
     `+4` on `A`, `0` on `B`, `-4` on `C`.
   - For ALL 15 non-rigid subgroups, `(inv8 · Q8, inv8)` is `J_4`-feasible on `Kbar_2`
     with `c = 1/8 > 0` (`ψ_4(Kbar_2) = 2`), and for ALL subgroups `8 c ≤ 1`.
   - Complete IFF `j4_rigidity_iff`.

5. **Complete Classification of ALL 30 Subgroups of `S_4`**
   - Explicit catalog `allS4Subgroups` (6 images in `S_3`, 5 subgroups each = 30 total).
   - Proved: length 30, all valid `IsSubgroup4`, pairwise distinct, exact counts
     (`15` rigid, `15` non-rigid, `10` in `B_2`, `10` in `Stab_A`, `10` in `Stab_B`,
     `5` in `V_4`), and complete (`all_subgroups_complete`).
   - Named corollaries for `trivH`, `S2xS2`, `B2`, `crossV4`, `V4`, `StabA`, `swap23`,
     `A4`, and `S4`.

6. **Exact `D_2` Diagonal-Subspace Collapse to Lovász `ϑ(G)` (All 15 Rigid Subgroups)**
   - `(∃ Q, D2Feas H G Q c) ↔ (∃ B, LovaszThetaFeas G B c)` over any `OrdCommDomain R`.

NOTE: This module certifies the Bucket 31 algebraic obstruction dichotomy in `J_4` and
the `D_2` collapse to `ϑ(G)` for rigid subgroups. It does NOT certify any upper bound
on `Θ(C_7)` below `ϑ(C_7) = 3.3176672073940954`.
-/

namespace Bucket31S4Gauge

/-! ## Section 0: Small `Init`-Only Helpers -/

private theorem fin2_elim {P : Fin 2 → Prop} (h0 : P 0) (h1 : P 1) (i : Fin 2) : P i := by
  match i with | ⟨0, _⟩ => exact h0 | ⟨1, _⟩ => exact h1

private theorem fin4_elim {P : Fin 4 → Prop} (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3)
    (i : Fin 4) : P i := by
  match i with
  | ⟨0, _⟩ => exact h0 | ⟨1, _⟩ => exact h1 | ⟨2, _⟩ => exact h2 | ⟨3, _⟩ => exact h3

private theorem nodup_map_of_inj {α β : Type} {xs : List α} {f : α → β}
    (hnd : xs.Nodup) (hinj : ∀ a ∈ xs, ∀ b ∈ xs, f a = f b → a = b) : (xs.map f).Nodup := by
  induction xs with
  | nil => exact List.nodup_nil
  | cons x rest ih =>
    have ⟨hnotin, hnd'⟩ := List.nodup_cons.mp hnd
    refine List.nodup_cons.mpr ⟨?_, ih hnd' (fun a ha b hb =>
      hinj a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb))⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨y, hy, hfy⟩
    exact hnotin (hinj y (List.mem_cons_of_mem _ hy) x (List.mem_cons_self ..) hfy ▸ hy)

private theorem perm_of_nodup_equiv {α : Type} [DecidableEq α] {xs ys : List α}
    (hx : xs.Nodup) (hy : ys.Nodup) (hiff : ∀ a, a ∈ xs ↔ a ∈ ys) : xs.Perm ys := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => exact List.Perm.nil
    | cons y _ => exact absurd ((hiff y).mpr (List.mem_cons_self ..)) (List.not_mem_nil)
  | cons x rest ih =>
    have ⟨hnotin, hx'⟩ := List.nodup_cons.mp hx
    have hxin : x ∈ ys := (hiff x).mp (List.mem_cons_self ..)
    have hperm_erase : ys.Perm (x :: ys.erase x) := List.perm_cons_erase hxin
    have hnd_erase : (ys.erase x).Nodup := hy.erase x
    have hiff' : ∀ a, a ∈ rest ↔ a ∈ ys.erase x := fun a => by
      constructor
      · intro ha
        have hne : a ≠ x := fun heq => hnotin (heq ▸ ha)
        have hay : a ∈ ys := (hiff a).mp (List.mem_cons_of_mem _ ha)
        exact List.mem_erase_of_ne hne |>.mpr hay
      · intro ha
        have hne : a ≠ x := (List.mem_of_mem_erase ha |> fun _ => by
          have : a ∈ ys.erase x := ha
          exact fun heq => by subst heq; exact hy.not_mem_erase this)
        have hay : a ∈ ys := List.mem_of_mem_erase ha
        cases (hiff a).mpr hay with
        | head => exact absurd rfl hne
        | tail _ h => exact h
    exact (List.Perm.cons x (ih hx' hnd_erase hiff')).trans hperm_erase.symm

private theorem nodup_of_append {α : Type} {xs ys : List α}
    (hx : xs.Nodup) (hy : ys.Nodup) (hdisj : ∀ a, a ∈ xs → a ∈ ys → False) :
    (xs ++ ys).Nodup := by
  induction xs with
  | nil => simpa using hy
  | cons x rest ih =>
    have ⟨hxn, hx'⟩ := List.nodup_cons.mp hx
    refine List.nodup_cons.mpr ⟨?_, ih hx' (fun a ha => hdisj a (List.mem_cons_of_mem _ ha))⟩
    intro hm
    cases List.mem_append.mp hm with
    | inl h1 => exact hxn h1
    | inr h2 => exact hdisj x (List.mem_cons_self ..) h2

private theorem list_all_iff {α : Type} {xs : List α} {p : α → Bool} :
    xs.all p = true ↔ ∀ x ∈ xs, p x = true := List.all_eq_true

private theorem natCast_mul (m n : Nat) : (↑(m * n) : Int) = (m : Int) * (n : Int) :=
  Int.natCast_mul m n

private theorem length_le_of_nodup_subset {α : Type} [DecidableEq α] {xs ys : List α}
    (hnd : xs.Nodup) (hsub : ∀ a ∈ xs, a ∈ ys) : xs.length ≤ ys.length := by
  induction xs generalizing ys with
  | nil => exact Nat.zero_le _
  | cons x rest ih =>
    have ⟨hxn, hnd'⟩ := List.nodup_cons.mp hnd
    have hxy : x ∈ ys := hsub x (List.mem_cons_self ..)
    have hperm := List.perm_cons_erase hxy
    have hsub' : ∀ a ∈ rest, a ∈ ys.erase x := fun a ha =>
      (List.mem_erase_of_ne (fun heq : a = x => hxn (heq ▸ ha))).mpr (hsub a (List.mem_cons_of_mem _ ha))
    have hle := ih hnd' hsub'
    have hlen : ys.length = (ys.erase x).length + 1 := by
      have := hperm.length_eq; exact this
    change rest.length + 1 ≤ ys.length
    omega

private instance : DecidableEq (Fin 4 → Fin 2) := fun f g =>
  if h0 : f 0 = g 0 then
    if h1 : f 1 = g 1 then
      if h2 : f 2 = g 2 then
        if h3 : f 3 = g 3 then
          isTrue (funext (fin4_elim (P := fun k => f k = g k) h0 h1 h2 h3))
        else isFalse (fun h => h3 (congrFun h 3))
      else isFalse (fun h => h2 (congrFun h 2))
    else isFalse (fun h => h1 (congrFun h 1))
  else isFalse (fun h => h0 (congrFun h 0))

/-! ## Section 1: Self-Contained Ordered Rings, Domains, and `Q` -/

structure OrdCommRing (R : Type) where
  zero : R
  one  : R
  add  : R → R → R
  neg  : R → R
  mul  : R → R → R
  le   : R → R → Prop
  add_assoc    : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm     : ∀ a b, add a b = add b a
  zero_add     : ∀ a, add zero a = a
  add_neg      : ∀ a, add a (neg a) = zero
  mul_assoc    : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm     : ∀ a b, mul a b = mul b a
  one_mul      : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  le_refl      : ∀ a, le a a
  le_trans     : ∀ a b c, le a b → le b c → le a c
  le_antisymm  : ∀ a b, le a b → le b a → a = b
  add_le_add_l : ∀ a b c, le b c → le (add a b) (add a c)
  mul_nonneg   : ∀ a b, le zero a → le zero b → le zero (mul a b)
  zero_le_one  : le zero one

structure OrdCommDomain (R : Type) extends OrdCommRing R where
  zero_ne_one : zero ≠ one
  le_total    : ∀ a b, le a b ∨ le b a
  mul_pos     : ∀ a b, le zero a → a ≠ zero → le zero b → b ≠ zero →
                  le zero (mul a b) ∧ mul a b ≠ zero

section RingLemmas

variable {R : Type} (r : OrdCommRing R)

def nsmulR : Nat → R → R
  | 0, _ => r.zero
  | n + 1, a => r.add a (nsmulR n a)

def ofNatR (n : Nat) : R := nsmulR r n r.one

def ofIntR : Int → R
  | .ofNat n => ofNatR r n
  | .negSucc n => r.neg (ofNatR r (n + 1))

theorem add_zeroR (a : R) : r.add a r.zero = a := by rw [r.add_comm]; exact r.zero_add a
theorem neg_addR (a : R) : r.add (r.neg a) a = r.zero := by rw [r.add_comm]; exact r.add_neg a
theorem mul_oneR (a : R) : r.mul a r.one = a := by rw [r.mul_comm]; exact r.one_mul a

theorem right_distribR (a b c : R) : r.mul (r.add a b) c = r.add (r.mul a c) (r.mul b c) := by
  rw [r.mul_comm, r.left_distrib, r.mul_comm c a, r.mul_comm c b]

theorem zero_mulR (a : R) : r.mul r.zero a = r.zero := by
  have h : r.add (r.mul r.zero a) (r.mul r.zero a) = r.add (r.mul r.zero a) r.zero := by
    rw [← right_distribR r, r.zero_add, add_zeroR r]
  have h2 := congrArg (r.add (r.neg (r.mul r.zero a))) h
  simpa only [← r.add_assoc, neg_addR r, r.zero_add, add_zeroR r] using h2

theorem mul_zeroR (a : R) : r.mul a r.zero = r.zero := by rw [r.mul_comm]; exact zero_mulR r a

theorem neg_mulR (a b : R) : r.mul (r.neg a) b = r.neg (r.mul a b) := by
  have h : r.add (r.mul (r.neg a) b) (r.mul a b) = r.zero := by
    rw [← right_distribR r, neg_addR r, zero_mulR r]
  have h2 := congrArg (fun x => r.add x (r.neg (r.mul a b))) h
  rw [r.add_assoc, r.add_neg, add_zeroR r, r.zero_add] at h2
  exact h2

theorem mul_negR (a b : R) : r.mul a (r.neg b) = r.neg (r.mul a b) := by
  rw [r.mul_comm, neg_mulR r, r.mul_comm]

theorem neg_negR (a : R) : r.neg (r.neg a) = a := by
  have h : r.add (r.neg (r.neg a)) (r.neg a) = r.add a (r.neg a) := by rw [neg_addR r, r.add_neg]
  have h2 := congrArg (fun x => r.add x a) h
  rw [r.add_assoc, r.add_assoc, neg_addR r, add_zeroR r, add_zeroR r] at h2
  exact h2

theorem neg_zeroR : r.neg r.zero = r.zero := by
  have h := r.zero_add (r.neg r.zero); rw [r.add_neg] at h; exact h.symm

theorem neg_add_distribR (a b : R) : r.neg (r.add a b) = r.add (r.neg a) (r.neg b) := by
  have h : r.add (r.add a b) (r.add (r.neg a) (r.neg b)) = r.zero := by
    calc r.add (r.add a b) (r.add (r.neg a) (r.neg b))
        = r.add a (r.add b (r.add (r.neg a) (r.neg b))) := r.add_assoc _ _ _
      _ = r.add a (r.add (r.neg a) (r.add b (r.neg b))) := by
            congr 1; rw [← r.add_assoc, r.add_comm b, r.add_assoc]
      _ = r.add a (r.add (r.neg a) r.zero) := by rw [r.add_neg]
      _ = r.add a (r.neg a) := by rw [add_zeroR r]
      _ = r.zero := r.add_neg a
  have h2 := congrArg (r.add (r.neg (r.add a b))) h
  rw [← r.add_assoc, neg_addR r, r.zero_add, add_zeroR r] at h2
  exact h2.symm

theorem neg_mul_negR (a b : R) : r.mul (r.neg a) (r.neg b) = r.mul a b := by
  rw [neg_mulR r, mul_negR r, neg_negR r]

theorem add_le_add_rR (a b c : R) (h : r.le a b) : r.le (r.add a c) (r.add b c) := by
  rw [r.add_comm a c, r.add_comm b c]; exact r.add_le_add_l c a b h

theorem add_le_addR (a b c d : R) (h1 : r.le a b) (h2 : r.le c d) :
    r.le (r.add a c) (r.add b d) :=
  r.le_trans _ _ _ (add_le_add_rR r a b c h1) (r.add_le_add_l b c d h2)

theorem add_nonnegR (a b : R) (ha : r.le r.zero a) (hb : r.le r.zero b) :
    r.le r.zero (r.add a b) := by
  have h := add_le_addR r r.zero a r.zero b ha hb; rwa [r.zero_add] at h

theorem nsmulR_nonneg (n : Nat) (a : R) (ha : r.le r.zero a) :
    r.le r.zero (nsmulR r n a) := by
  induction n with
  | zero => exact r.le_refl _
  | succ _ ih => exact add_nonnegR r a _ ha ih

theorem nsmulR_mul (n : Nat) (a b : R) : r.mul (nsmulR r n a) b = nsmulR r n (r.mul a b) := by
  induction n with
  | zero => exact zero_mulR r b
  | succ _ ih => simp only [nsmulR, right_distribR r, ih]

theorem ofNatR_mul (n : Nat) (a : R) : r.mul (ofNatR r n) a = nsmulR r n a := by
  simp only [ofNatR, nsmulR_mul r, r.one_mul]

theorem nsmulR_add (n : Nat) (a b : R) :
    nsmulR r n (r.add a b) = r.add (nsmulR r n a) (nsmulR r n b) := by
  induction n with
  | zero => exact (r.zero_add r.zero).symm
  | succ k ih =>
    simp only [nsmulR, ih]
    calc r.add (r.add a b) (r.add (nsmulR r k a) (nsmulR r k b))
        = r.add a (r.add b (r.add (nsmulR r k a) (nsmulR r k b))) := r.add_assoc _ _ _
      _ = r.add a (r.add (nsmulR r k a) (r.add b (nsmulR r k b))) := by
            congr 1; rw [← r.add_assoc, r.add_comm b, r.add_assoc]
      _ = r.add (r.add a (nsmulR r k a)) (r.add b (nsmulR r k b)) := (r.add_assoc _ _ _).symm

theorem nsmulR_add_left (a b : Nat) (x : R) :
    nsmulR r (a + b) x = r.add (nsmulR r a x) (nsmulR r b x) := by
  induction a with
  | zero => simp [nsmulR, r.zero_add]
  | succ k ih => rw [Nat.succ_add]; simp only [nsmulR, ih, r.add_assoc]

theorem nsmulR_neg (n : Nat) (a : R) : nsmulR r n (r.neg a) = r.neg (nsmulR r n a) := by
  induction n with
  | zero => exact (neg_zeroR r).symm
  | succ _ ih => simp only [nsmulR, ih, neg_add_distribR r]

theorem eq_zero_pair_of_nonneg {a b : R} (ha : r.le r.zero a) (hb : r.le r.zero b)
    (h : r.add a b = r.zero) : a = r.zero ∧ b = r.zero := by
  have ha0 : r.le a r.zero := by
    have := r.add_le_add_l a r.zero b hb; rw [add_zeroR r, h] at this; exact this
  have hb0 : r.le b r.zero := by
    have := add_le_add_rR r r.zero a b ha; rw [r.zero_add, h] at this; exact this
  exact ⟨r.le_antisymm a r.zero ha0 ha, r.le_antisymm b r.zero hb0 hb⟩

theorem le_zero_of_neg_nonnegR {a : R} (h : r.le r.zero (r.neg a)) : r.le a r.zero := by
  have := r.add_le_add_l a r.zero (r.neg a) h; rwa [add_zeroR r, r.add_neg] at this

theorem nonneg_of_le_zero_negR {a : R} (h : r.le a r.zero) : r.le r.zero (r.neg a) := by
  have := r.add_le_add_l (r.neg a) a r.zero h; rwa [neg_addR r, add_zeroR r] at this

theorem ofNatR_add (m n : Nat) : ofNatR r (m + n) = r.add (ofNatR r m) (ofNatR r n) :=
  nsmulR_add_left r m n r.one

theorem ofNatR_mul_ofNatR (m n : Nat) : ofNatR r (m * n) = r.mul (ofNatR r m) (ofNatR r n) := by
  induction m with
  | zero => simp [ofNatR, nsmulR, zero_mulR r]
  | succ k ih =>
    rw [Nat.succ_mul, ofNatR_add r, ih]
    simp only [ofNatR, nsmulR, right_distribR r, r.one_mul, r.add_comm]

theorem ofIntR_zero : ofIntR r 0 = r.zero := rfl
theorem ofIntR_one  : ofIntR r 1 = r.one  := by simp [ofIntR, ofNatR, nsmulR, add_zeroR r]

theorem ofIntR_neg (a : Int) : ofIntR r (-a) = r.neg (ofIntR r a) := by
  cases a with
  | ofNat n =>
    cases n with
    | zero => simp [ofIntR, ofNatR, nsmulR, neg_zeroR r]
    | succ _ => rfl
  | negSucc k => exact (neg_negR r (ofNatR r (k + 1))).symm

theorem ofIntR_add (a b : Int) : ofIntR r (a + b) = r.add (ofIntR r a) (ofIntR r b) := by
  have hsub : ∀ m n : Nat, ofIntR r ((m : Int) - (n : Int)) = r.add (ofNatR r m) (r.neg (ofNatR r n)) := by
    intro m n
    by_cases h : n ≤ m
    · have hm : m = (m - n) + n := (Nat.sub_add_cancel h).symm
      have hcast : (m : Int) - (n : Int) = Int.ofNat (m - n) := by
        show Int.ofNat m - Int.ofNat n = Int.ofNat (m - n)
        exact (Int.ofNat_sub h).symm
      rw [hcast]
      show ofNatR r (m - n) = r.add (ofNatR r m) (r.neg (ofNatR r n))
      have heq_m : ofNatR r m = r.add (ofNatR r (m - n)) (ofNatR r n) := by
        calc ofNatR r m = ofNatR r ((m - n) + n) := congrArg (ofNatR r) hm
          _ = r.add (ofNatR r (m - n)) (ofNatR r n) := ofNatR_add r (m - n) n
      rw [heq_m, r.add_assoc, r.add_neg, add_zeroR r]
    · have hn : n = (n - m) + m := (Nat.sub_add_cancel (by omega : m ≤ n)).symm
      have hcast : (m : Int) - (n : Int) = -Int.ofNat (n - m) := by
        have h1 : Int.ofNat (n - m) = Int.ofNat n - Int.ofNat m := Int.ofNat_sub (by omega : m ≤ n)
        rw [h1, Int.neg_sub]; rfl
      rw [hcast, ofIntR_neg r]
      show r.neg (ofNatR r (n - m)) = r.add (ofNatR r m) (r.neg (ofNatR r n))
      have heq_n : ofNatR r n = r.add (ofNatR r (n - m)) (ofNatR r m) := by
        calc ofNatR r n = ofNatR r ((n - m) + m) := congrArg (ofNatR r) hn
          _ = r.add (ofNatR r (n - m)) (ofNatR r m) := ofNatR_add r (n - m) m
      rw [heq_n, neg_add_distribR r, ← r.add_assoc, r.add_comm (ofNatR r m), r.add_assoc,
          r.add_neg, add_zeroR r]
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n => exact ofNatR_add r m n
    | negSucc n =>
      have : Int.ofNat m + Int.negSucc n = (m : Int) - ((n + 1 : Nat) : Int) := by
        rw [Int.negSucc_eq]; rfl
      rw [this]; exact hsub m (n + 1)
  | negSucc m =>
    cases b with
    | ofNat n =>
      have : Int.negSucc m + Int.ofNat n = (n : Int) - ((m + 1 : Nat) : Int) := by
        rw [Int.negSucc_eq, Int.add_comm]; rfl
      rw [this, hsub n (m + 1), r.add_comm]; rfl
    | negSucc n =>
      have : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
      rw [this]
      show r.neg (ofNatR r (m + n + 1 + 1)) = r.add (r.neg (ofNatR r (m + 1))) (r.neg (ofNatR r (n + 1)))
      have heq : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
      rw [heq, ofNatR_add r, neg_add_distribR r]

theorem ofIntR_mul (a b : Int) : ofIntR r (a * b) = r.mul (ofIntR r a) (ofIntR r b) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n => exact ofNatR_mul_ofNatR r m n
    | negSucc n =>
      have : Int.ofNat m * Int.negSucc n = -Int.ofNat (m * (n + 1)) := by
        rw [Int.negSucc_eq]; exact Int.mul_neg _ _
      rw [this, ofIntR_neg r]
      show r.neg (ofNatR r (m * (n + 1))) = r.mul (ofNatR r m) (r.neg (ofNatR r (n + 1)))
      rw [mul_negR r, ofNatR_mul_ofNatR r]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have : Int.negSucc m * Int.ofNat n = -Int.ofNat ((m + 1) * n) := by
        rw [Int.negSucc_eq]; exact Int.neg_mul _ _
      rw [this, ofIntR_neg r]
      show r.neg (ofNatR r ((m + 1) * n)) = r.mul (r.neg (ofNatR r (m + 1))) (ofNatR r n)
      rw [neg_mulR r, ofNatR_mul_ofNatR r]
    | negSucc n =>
      have : Int.negSucc m * Int.negSucc n = Int.ofNat ((m + 1) * (n + 1)) := by
        rw [Int.negSucc_eq, Int.negSucc_eq, Int.neg_mul_neg]; rfl
      rw [this]
      show ofNatR r ((m + 1) * (n + 1)) = r.mul (r.neg (ofNatR r (m + 1))) (r.neg (ofNatR r (n + 1)))
      rw [neg_mul_negR r, ofNatR_mul_ofNatR r]

end RingLemmas

section DomainLemmas

variable {R : Type} (d : OrdCommDomain R)

theorem sq_nonnegD (a : R) : d.le d.zero (d.mul a a) := by
  cases d.le_total d.zero a with
  | inl h => exact d.mul_nonneg a a h h
  | inr h =>
    have hn : d.le d.zero (d.neg a) := nonneg_of_le_zero_negR d.toOrdCommRing h
    rw [← neg_mul_negR d.toOrdCommRing a a]
    exact d.mul_nonneg _ _ hn hn

theorem sq_posD {a : R} (ha : a ≠ d.zero) :
    d.le d.zero (d.mul a a) ∧ d.mul a a ≠ d.zero := by
  cases d.le_total d.zero a with
  | inl h => exact d.mul_pos a a h ha h ha
  | inr h =>
    have hn : d.le d.zero (d.neg a) := nonneg_of_le_zero_negR d.toOrdCommRing h
    have hna : d.neg a ≠ d.zero := fun heq => ha (by
      have := congrArg d.neg heq
      simpa [neg_negR d.toOrdCommRing, neg_zeroR d.toOrdCommRing] using this)
    rw [← neg_mul_negR d.toOrdCommRing a a]
    exact d.mul_pos _ _ hn hna hn hna

theorem ofNatD_pos {k : Nat} (hk : 0 < k) :
    d.le d.zero (ofNatR d.toOrdCommRing k) ∧ ofNatR d.toOrdCommRing k ≠ d.zero := by
  cases k with
  | zero => omega
  | succ m =>
    have hnn := nsmulR_nonneg d.toOrdCommRing (m + 1) d.one d.zero_le_one
    have hne : ofNatR d.toOrdCommRing (m + 1) ≠ d.zero := by
      intro heq
      simp only [ofNatR, nsmulR] at heq
      have ⟨h1, _⟩ := eq_zero_pair_of_nonneg d.toOrdCommRing
        d.zero_le_one (nsmulR_nonneg d.toOrdCommRing m d.one d.zero_le_one) heq
      exact d.zero_ne_one h1.symm
    exact ⟨hnn, hne⟩

theorem nsmulD_eq_zero_of_nonneg {k : Nat} (hk : 0 < k) {x : R}
    (hx : d.le d.zero x) (h : nsmulR d.toOrdCommRing k x = d.zero) : x = d.zero := by
  cases k with
  | zero => omega
  | succ m =>
    simp only [nsmulR] at h
    exact (eq_zero_pair_of_nonneg d.toOrdCommRing hx (nsmulR_nonneg d.toOrdCommRing m x hx) h).1

theorem nsmulD_eq_zero_any {k : Nat} (hk : 0 < k) {x : R}
    (h : nsmulR d.toOrdCommRing k x = d.zero) : x = d.zero := by
  rw [← ofNatR_mul d.toOrdCommRing k x] at h
  by_cases hx : x = d.zero
  · exact hx
  · have ⟨hk0, hkne⟩ := ofNatD_pos d hk
    cases d.le_total d.zero x with
    | inl hx0 => exact absurd h (d.mul_pos _ _ hk0 hkne hx0 hx).2
    | inr hx0 =>
      have hnx0 : d.le d.zero (d.neg x) := nonneg_of_le_zero_negR d.toOrdCommRing hx0
      have hnxne : d.neg x ≠ d.zero := fun heq => hx (by
        have := congrArg d.neg heq
        simpa [neg_negR d.toOrdCommRing, neg_zeroR d.toOrdCommRing] using this)
      have hneg : d.mul (ofNatR d.toOrdCommRing k) (d.neg x) = d.zero := by
        rw [mul_negR d.toOrdCommRing, h, neg_zeroR d.toOrdCommRing]
      exact absurd hneg (d.mul_pos _ _ hk0 hkne hnx0 hnxne).2

theorem le_of_nsmulD_le {k : Nat} (hk : 0 < k) {a b : R}
    (h : d.le (nsmulR d.toOrdCommRing k a) (nsmulR d.toOrdCommRing k b)) : d.le a b := by
  cases d.le_total a b with
  | inl hab => exact hab
  | inr hba =>
    have hge_all : ∀ n : Nat, d.le (nsmulR d.toOrdCommRing n b) (nsmulR d.toOrdCommRing n a) := by
      intro n; induction n with
      | zero => exact d.le_refl _
      | succ _ ih => exact add_le_addR d.toOrdCommRing b a _ _ hba ih
    have heq := d.le_antisymm _ _ h (hge_all k)
    have hsub : nsmulR d.toOrdCommRing k (d.add a (d.neg b)) = d.zero := by
      rw [nsmulR_add d.toOrdCommRing, nsmulR_neg d.toOrdCommRing, heq, d.add_neg]
    have hab0 := nsmulD_eq_zero_any d hk hsub
    have hab : a = b := by
      have := congrArg (fun x => d.add x b) hab0
      simpa only [d.add_assoc, neg_addR d.toOrdCommRing, add_zeroR d.toOrdCommRing, d.zero_add] using this
    rw [hab]; exact d.le_refl b

end DomainLemmas

def intDomain : OrdCommDomain Int where
  zero := 0; one := 1; add := (· + ·); neg := (- ·); mul := (· * ·); le := (· ≤ ·)
  add_assoc := Int.add_assoc; add_comm := Int.add_comm; zero_add := Int.zero_add
  add_neg := Int.add_right_neg; mul_assoc := Int.mul_assoc; mul_comm := Int.mul_comm
  one_mul := Int.one_mul; left_distrib := Int.mul_add
  le_refl := Int.le_refl; le_trans := fun _ _ _ => Int.le_trans
  le_antisymm := fun _ _ => Int.le_antisymm
  add_le_add_l := fun _ _ _ h => Int.add_le_add_left h _
  mul_nonneg := fun _ _ ha hb => Int.mul_nonneg ha hb
  zero_le_one := by decide
  zero_ne_one := by decide
  le_total := Int.le_total
  mul_pos := fun a b ha hna hb hnb => by
    have hp : 0 < a * b := Int.mul_pos (by omega) (by omega)
    exact ⟨Int.le_of_lt hp, by omega⟩

structure RatQ where
  num : Int
  den : Nat
  den_pos : 0 < den

namespace RatQ

def equiv (x y : RatQ) : Prop := x.num * y.den = y.num * x.den

theorem equiv_refl (x : RatQ) : equiv x x := rfl
theorem equiv_symm {x y : RatQ} (h : equiv x y) : equiv y x := h.symm
theorem equiv_trans {x y z : RatQ} (h1 : equiv x y) (h2 : equiv y z) : equiv x z := by
  have hd : (y.den : Int) ≠ 0 := by have := y.den_pos; omega
  have hmul : (y.den : Int) * (x.num * z.den) = (y.den : Int) * (z.num * x.den) := by
    calc (y.den : Int) * (x.num * z.den)
        = (x.num * y.den) * z.den := by rw [← Int.mul_assoc, Int.mul_comm (y.den : Int) x.num]
      _ = (y.num * x.den) * z.den := by rw [h1]
      _ = (y.num * z.den) * x.den := by rw [Int.mul_assoc, Int.mul_comm (x.den : Int) z.den, ← Int.mul_assoc]
      _ = (z.num * y.den) * x.den := by rw [h2]
      _ = (y.den : Int) * (z.num * x.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  exact Int.eq_of_mul_eq_mul_left hd hmul

def setoid : Setoid RatQ := ⟨equiv, ⟨equiv_refl, equiv_symm, equiv_trans⟩⟩

end RatQ

abbrev Q := Quotient RatQ.setoid

namespace Q

def mk' (num : Int) (den : Nat) (h : 0 < den) : Q := Quotient.mk RatQ.setoid ⟨num, den, h⟩
def zero : Q := mk' 0 1 (by decide)
def one  : Q := mk' 1 1 (by decide)
def inv8 : Q := mk' 1 8 (by decide)

def add : Q → Q → Q :=
  Quotient.lift₂
    (fun x y => mk' (x.num * y.den + y.num * x.den) (x.den * y.den) (Nat.mul_pos x.den_pos y.den_pos))
    (fun x₁ y₁ x₂ y₂ hx hy => by
      apply Quotient.sound
      change (x₁.num * y₁.den + y₁.num * x₁.den) * ↑(x₂.den * y₂.den) =
             (x₂.num * y₂.den + y₂.num * x₂.den) * ↑(x₁.den * y₁.den)
      rw [natCast_mul, natCast_mul, Int.add_mul, Int.add_mul]
      have hx' : x₁.num * ↑x₂.den = x₂.num * ↑x₁.den := hx
      have hy' : y₁.num * ↑y₂.den = y₂.num * ↑y₁.den := hy
      have t1 : x₁.num * ↑y₁.den * (↑x₂.den * ↑y₂.den) = x₂.num * ↑y₂.den * (↑x₁.den * ↑y₁.den) := by
        calc x₁.num * ↑y₁.den * (↑x₂.den * ↑y₂.den)
            = (x₁.num * ↑x₂.den) * (↑y₁.den * ↑y₂.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
          _ = (x₂.num * ↑x₁.den) * (↑y₁.den * ↑y₂.den) := by rw [hx']
          _ = x₂.num * ↑y₂.den * (↑x₁.den * ↑y₁.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      have t2 : y₁.num * ↑x₁.den * (↑x₂.den * ↑y₂.den) = y₂.num * ↑x₂.den * (↑x₁.den * ↑y₁.den) := by
        calc y₁.num * ↑x₁.den * (↑x₂.den * ↑y₂.den)
            = (y₁.num * ↑y₂.den) * (↑x₁.den * ↑x₂.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
          _ = (y₂.num * ↑y₁.den) * (↑x₁.den * ↑x₂.den) := by rw [hy']
          _ = y₂.num * ↑x₂.den * (↑x₁.den * ↑y₁.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      rw [t1, t2])

def neg : Q → Q :=
  Quotient.lift (fun x => mk' (-x.num) x.den x.den_pos) (fun x y h => by
    apply Quotient.sound
    change (-x.num) * y.den = (-y.num) * x.den
    rw [Int.neg_mul, Int.neg_mul]; exact congrArg (- ·) h)

def mul : Q → Q → Q :=
  Quotient.lift₂
    (fun x y => mk' (x.num * y.num) (x.den * y.den) (Nat.mul_pos x.den_pos y.den_pos))
    (fun x₁ y₁ x₂ y₂ hx hy => by
      apply Quotient.sound
      change (x₁.num * y₁.num) * ↑(x₂.den * y₂.den) = (x₂.num * y₂.num) * ↑(x₁.den * y₁.den)
      rw [natCast_mul, natCast_mul]
      have hx' : x₁.num * ↑x₂.den = x₂.num * ↑x₁.den := hx
      have hy' : y₁.num * ↑y₂.den = y₂.num * ↑y₁.den := hy
      calc x₁.num * y₁.num * (↑x₂.den * ↑y₂.den)
          = (x₁.num * ↑x₂.den) * (y₁.num * ↑y₂.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (x₂.num * ↑x₁.den) * (y₂.num * ↑y₁.den) := by rw [hx', hy']
        _ = x₂.num * y₂.num * (↑x₁.den * ↑y₁.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm])

def le : Q → Q → Prop :=
  Quotient.lift₂ (fun x y => x.num * y.den ≤ y.num * x.den) (fun x₁ y₁ x₂ y₂ hx hy => by
    apply propext
    have hx' : x₁.num * ↑x₂.den = x₂.num * ↑x₁.den := hx
    have hy' : y₁.num * ↑y₂.den = y₂.num * ↑y₁.den := hy
    have h12 : 0 < (↑x₂.den * ↑y₂.den : Int) := by
      have := x₂.den_pos; have := y₂.den_pos; exact Int.mul_pos (by omega) (by omega)
    have h11 : 0 < (↑x₁.den * ↑y₁.den : Int) := by
      have := x₁.den_pos; have := y₁.den_pos; exact Int.mul_pos (by omega) (by omega)
    have lhs_eq : x₁.num * ↑y₁.den * (↑x₂.den * ↑y₂.den) = x₂.num * ↑y₂.den * (↑x₁.den * ↑y₁.den) := by
      calc x₁.num * ↑y₁.den * (↑x₂.den * ↑y₂.den)
          = (x₁.num * ↑x₂.den) * (↑y₁.den * ↑y₂.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (x₂.num * ↑x₁.den) * (↑y₁.den * ↑y₂.den) := by rw [hx']
        _ = x₂.num * ↑y₂.den * (↑x₁.den * ↑y₁.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    have rhs_eq : y₁.num * ↑x₁.den * (↑x₂.den * ↑y₂.den) = y₂.num * ↑x₂.den * (↑x₁.den * ↑y₁.den) := by
      calc y₁.num * ↑x₁.den * (↑x₂.den * ↑y₂.den)
          = (y₁.num * ↑y₂.den) * (↑x₁.den * ↑x₂.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (y₂.num * ↑y₁.den) * (↑x₁.den * ↑x₂.den) := by rw [hy']
        _ = y₂.num * ↑x₂.den * (↑x₁.den * ↑y₁.den) := by simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    constructor
    · intro h
      have hm := Int.mul_le_mul_of_nonneg_right h (Int.le_of_lt h12)
      rw [lhs_eq, rhs_eq] at hm; exact Int.le_of_mul_le_mul_right hm h11
    · intro h
      have hm := Int.mul_le_mul_of_nonneg_right h (Int.le_of_lt h11)
      rw [← lhs_eq, ← rhs_eq] at hm; exact Int.le_of_mul_le_mul_right hm h12)

def domain : OrdCommDomain Q where
  zero := zero; one := one; add := add; neg := neg; mul := mul; le := le
  add_assoc := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change ((x.num * ↑y.den + y.num * ↑x.den) * ↑z.den + z.num * ↑(x.den * y.den)) * ↑(x.den * (y.den * z.den)) =
           (x.num * ↑(y.den * z.den) + (y.num * ↑z.den + z.num * ↑y.den) * ↑x.den) * ↑(x.den * y.den * z.den)
    simp only [natCast_mul, Int.add_mul]
    rw [Int.add_assoc]
    congr 1
    · simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    · congr 1 <;> simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  add_comm := fun a b => Quotient.inductionOn₂ a b fun x y => by
    apply Quotient.sound
    change (x.num * ↑y.den + y.num * ↑x.den) * ↑(y.den * x.den) =
           (y.num * ↑x.den + x.num * ↑y.den) * ↑(x.den * y.den)
    rw [Int.add_comm (x.num * ↑y.den), Nat.mul_comm y.den x.den]
  zero_add := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change (0 * ↑x.den + x.num * 1) * ↑x.den = x.num * ↑(1 * x.den)
    simp [Nat.one_mul]
  add_neg := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change (x.num * ↑x.den + (-x.num) * ↑x.den) * 1 = 0 * ↑(x.den * x.den)
    rw [← Int.add_mul, Int.add_right_neg, Int.zero_mul, Int.zero_mul, Int.zero_mul]
  mul_assoc := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change (x.num * y.num * z.num) * ↑(x.den * (y.den * z.den)) =
           (x.num * (y.num * z.num)) * ↑(x.den * y.den * z.den)
    simp only [natCast_mul, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  mul_comm := fun a b => Quotient.inductionOn₂ a b fun x y => by
    apply Quotient.sound
    change (x.num * y.num) * ↑(y.den * x.den) = (y.num * x.num) * ↑(x.den * y.den)
    rw [Int.mul_comm x.num y.num, Nat.mul_comm y.den x.den]
  one_mul := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change (1 * x.num) * ↑x.den = x.num * ↑(1 * x.den)
    simp [Nat.one_mul]
  left_distrib := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change (x.num * (y.num * ↑z.den + z.num * ↑y.den)) * ↑(x.den * y.den * (x.den * z.den)) =
           (x.num * y.num * ↑(x.den * z.den) + x.num * z.num * ↑(x.den * y.den)) * ↑(x.den * (y.den * z.den))
    simp only [natCast_mul, Int.mul_add, Int.add_mul]
    congr 1 <;> simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  le_refl := fun a => Quotient.inductionOn a fun _ => Int.le_refl _
  le_trans := fun a b c => Quotient.inductionOn₃ a b c fun x y z h1 h2 => by
    change x.num * ↑z.den ≤ z.num * ↑x.den
    have hd : 0 < (↑y.den : Int) := by have := y.den_pos; omega
    have m1 := Int.mul_le_mul_of_nonneg_right h1 (by have := z.den_pos; omega : (0 : Int) ≤ ↑z.den)
    have m2 := Int.mul_le_mul_of_nonneg_right h2 (by have := x.den_pos; omega : (0 : Int) ≤ ↑x.den)
    have e1 : y.num * ↑x.den * ↑z.den = y.num * ↑z.den * ↑x.den := by
      rw [Int.mul_assoc, Int.mul_comm (↑x.den : Int), ← Int.mul_assoc]
    rw [e1] at m1
    have h13 := Int.le_trans m1 m2
    have l : x.num * ↑y.den * ↑z.den = (x.num * ↑z.den) * ↑y.den := by
      rw [Int.mul_assoc, Int.mul_comm (↑y.den : Int), ← Int.mul_assoc]
    have r' : z.num * ↑y.den * ↑x.den = (z.num * ↑x.den) * ↑y.den := by
      rw [Int.mul_assoc, Int.mul_comm (↑y.den : Int), ← Int.mul_assoc]
    rw [l, r'] at h13
    exact Int.le_of_mul_le_mul_right h13 hd
  le_antisymm := fun a b => Quotient.inductionOn₂ a b fun x y h1 h2 =>
    Quotient.sound (Int.le_antisymm h1 h2)
  add_le_add_l := fun a b c => Quotient.inductionOn₃ a b c fun x y z h => by
    change (x.num * ↑y.den + y.num * ↑x.den) * ↑(x.den * z.den) ≤
           (x.num * ↑z.den + z.num * ↑x.den) * ↑(x.den * y.den)
    simp only [natCast_mul, Int.add_mul]
    have hx1 : x.num * ↑y.den * (↑x.den * ↑z.den) = x.num * ↑z.den * (↑x.den * ↑y.den) := by
      rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm (↑y.den : Int),
          Int.mul_comm (↑y.den : Int) (↑z.den : Int), Int.mul_left_comm (↑x.den : Int)]
    rw [hx1]
    apply Int.add_le_add_left
    have hmul := Int.mul_le_mul_of_nonneg_right h (by
      have := x.den_pos; exact Int.mul_nonneg (by omega) (by omega) : (0 : Int) ≤ ↑x.den * ↑x.den)
    have l : y.num * ↑x.den * (↑x.den * ↑z.den) = y.num * ↑z.den * (↑x.den * ↑x.den) := by
      rw [Int.mul_assoc, Int.mul_assoc, Int.mul_comm (↑x.den : Int) (↑z.den : Int),
          Int.mul_left_comm (↑x.den : Int)]
    have r' : z.num * ↑x.den * (↑x.den * ↑y.den) = z.num * ↑y.den * (↑x.den * ↑x.den) := by
      rw [Int.mul_assoc, Int.mul_assoc, Int.mul_comm (↑x.den : Int) (↑y.den : Int),
          Int.mul_left_comm (↑x.den : Int)]
    rwa [l, r']
  mul_nonneg := fun a b => Quotient.inductionOn₂ a b fun x y ha hb => by
    have hxa : 0 ≤ x.num := by
      have : (0 : Int) * ↑x.den ≤ x.num * 1 := ha; simpa [Int.zero_mul, Int.mul_one] using this
    have hyb : 0 ≤ y.num := by
      have : (0 : Int) * ↑y.den ≤ y.num * 1 := hb; simpa [Int.zero_mul, Int.mul_one] using this
    change (0 : Int) * ↑(x.den * y.den) ≤ (x.num * y.num) * 1
    simp only [Int.zero_mul, Int.mul_one]; exact Int.mul_nonneg hxa hyb
  zero_le_one := by change (0 : Int) * 1 ≤ 1 * 1; decide
  zero_ne_one := fun h => by
    have : (0 : Int) * 1 = 1 * 1 := Quotient.exact h; omega
  le_total := fun a b => Quotient.inductionOn₂ a b fun x y =>
    Int.le_total (x.num * ↑y.den) (y.num * ↑x.den)
  mul_pos := fun a b => Quotient.inductionOn₂ a b fun x y ha hna hb hnb => by
    have hxa : 0 < x.num := by
      have hge : 0 ≤ x.num := by
        have : (0 : Int) * ↑x.den ≤ x.num * 1 := ha; simpa [Int.zero_mul, Int.mul_one] using this
      have hne : x.num ≠ 0 := fun hz => hna (Quotient.sound (by change x.num * 1 = 0 * ↑x.den; simp [hz]))
      omega
    have hyb : 0 < y.num := by
      have hge : 0 ≤ y.num := by
        have : (0 : Int) * ↑y.den ≤ y.num * 1 := hb; simpa [Int.zero_mul, Int.mul_one] using this
      have hne : y.num ≠ 0 := fun hz => hnb (Quotient.sound (by change y.num * 1 = 0 * ↑y.den; simp [hz]))
      omega
    have hp : 0 < x.num * y.num := Int.mul_pos hxa hyb
    refine ⟨?_, ?_⟩
    · change (0 : Int) * ↑(x.den * y.den) ≤ x.num * y.num * 1
      simp only [Int.zero_mul, Int.mul_one]; omega
    · intro hz
      have : x.num * y.num * 1 = (0 : Int) * ↑(x.den * y.den) := Quotient.exact hz; omega

theorem inv8_nonneg : domain.le domain.zero inv8 := by change (0 : Int) * 8 ≤ 1 * 1; decide
theorem eight_mul_inv8 : domain.mul (ofNatR domain.toOrdCommRing 8) inv8 = domain.one := by
  apply Quotient.sound; change (8 * 1) * 1 = 1 * 8; decide

end Q

/-! ## Section 2: Finite Sums and PSD Quadratic Forms -/

section FinSums

variable {R : Type} (r : OrdCommRing R)

def sumList {α : Type} (xs : List α) (f : α → R) : R :=
  match xs with
  | [] => r.zero
  | x :: rest => r.add (f x) (sumList rest f)

theorem sumList_const {α : Type} (xs : List α) (c : R) :
    sumList r xs (fun _ => c) = nsmulR r xs.length c := by
  induction xs with | nil => rfl | cons _ _ ih => simp [sumList, ih, nsmulR]

theorem sumList_add {α : Type} (xs : List α) (f g : α → R) :
    sumList r xs (fun x => r.add (f x) (g x)) = r.add (sumList r xs f) (sumList r xs g) := by
  induction xs with
  | nil => exact (r.zero_add r.zero).symm
  | cons x rest ih =>
    simp only [sumList, ih]
    calc r.add (r.add (f x) (g x)) (r.add (sumList r rest f) (sumList r rest g))
        = r.add (f x) (r.add (g x) (r.add (sumList r rest f) (sumList r rest g))) := r.add_assoc _ _ _
      _ = r.add (f x) (r.add (sumList r rest f) (r.add (g x) (sumList r rest g))) := by
            congr 1; rw [← r.add_assoc, r.add_comm (g x), r.add_assoc]
      _ = r.add (r.add (f x) (sumList r rest f)) (r.add (g x) (sumList r rest g)) := (r.add_assoc _ _ _).symm

theorem sumList_mul_left {α : Type} (xs : List α) (a : R) (f : α → R) :
    r.mul a (sumList r xs f) = sumList r xs (fun x => r.mul a (f x)) := by
  induction xs with | nil => exact mul_zeroR r a | cons _ _ ih => simp only [sumList, r.left_distrib, ih]

theorem sumList_mul_right {α : Type} (xs : List α) (f : α → R) (a : R) :
    r.mul (sumList r xs f) a = sumList r xs (fun x => r.mul (f x) a) := by
  induction xs with | nil => exact zero_mulR r a | cons _ _ ih => simp only [sumList, right_distribR r, ih]

theorem sumList_nonneg {α : Type} (xs : List α) (f : α → R) (hf : ∀ x ∈ xs, r.le r.zero (f x)) :
    r.le r.zero (sumList r xs f) := by
  induction xs with
  | nil => exact r.le_refl _
  | cons x rest ih =>
    exact add_nonnegR r _ _ (hf x (List.mem_cons_self ..)) (ih fun y hy => hf y (List.mem_cons_of_mem _ hy))

theorem sumList_eq_zero {α : Type} (xs : List α) (f : α → R) (hf : ∀ x ∈ xs, f x = r.zero) :
    sumList r xs f = r.zero := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    simp only [sumList, hf x (List.mem_cons_self ..), r.zero_add]
    exact ih fun y hy => hf y (List.mem_cons_of_mem _ hy)

theorem sumList_single {α : Type} [DecidableEq α] (xs : List α) (hnd : xs.Nodup)
    (a : α) (f : α → R) (hf : ∀ x ∈ xs, x ≠ a → f x = r.zero) :
    sumList r xs f = if a ∈ xs then f a else r.zero := by
  induction xs with
  | nil => simp [sumList]
  | cons x rest ih =>
    have ⟨hnotin, hnd'⟩ := List.nodup_cons.mp hnd
    by_cases hxa : x = a
    · subst hxa
      simp only [sumList, List.mem_cons_self, ↓reduceIte]
      have hrest := sumList_eq_zero r rest f fun y hy =>
        hf y (List.mem_cons_of_mem _ hy) (fun heq => hnotin (heq ▸ hy))
      rw [hrest, add_zeroR r]
    · have hfx := hf x (List.mem_cons_self ..) hxa
      have hmem : (a ∈ x :: rest) ↔ (a ∈ rest) := by simp [List.mem_cons, Ne.symm hxa]
      simp only [sumList, hfx, r.zero_add, hmem]
      exact ih hnd' (fun y hy hne => hf y (List.mem_cons_of_mem _ hy) hne)

theorem sumList_congr {α : Type} (xs : List α) (f g : α → R) (h : ∀ x ∈ xs, f x = g x) :
    sumList r xs f = sumList r xs g := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    simp only [sumList, h x (List.mem_cons_self ..), ih (fun y hy => h y (List.mem_cons_of_mem _ hy))]

theorem sumList_append {α : Type} (xs ys : List α) (f : α → R) :
    sumList r (xs ++ ys) f = r.add (sumList r xs f) (sumList r ys f) := by
  induction xs with
  | nil => simp [sumList, r.zero_add]
  | cons _ _ ih => simp only [List.cons_append, sumList, ih, r.add_assoc]

theorem sumList_map {α β : Type} (xs : List α) (g : α → β) (f : β → R) :
    sumList r (xs.map g) f = sumList r xs (fun x => f (g x)) := by
  induction xs with | nil => rfl | cons _ _ ih => simp only [List.map_cons, sumList, ih]

theorem sumList_filter_split {α : Type} (xs : List α) (p : α → Bool) (f : α → R) :
    sumList r xs f =
      r.add (sumList r (xs.filter p) f) (sumList r (xs.filter (fun x => !p x)) f) := by
  induction xs with
  | nil => exact (r.zero_add r.zero).symm
  | cons x rest ih =>
    cases hp : p x with
    | true => simp only [List.filter_cons, hp, Bool.not_true, ↓reduceIte, Bool.false_eq_true, sumList, ih, r.add_assoc]
    | false =>
      simp only [List.filter_cons, hp, Bool.not_false, Bool.false_eq_true, ↓reduceIte, sumList, ih]
      rw [← r.add_assoc, r.add_comm (f x), r.add_assoc]

theorem sumList_perm {α : Type} {xs ys : List α} (h : xs.Perm ys) (f : α → R) :
    sumList r xs f = sumList r ys f := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp only [sumList, ih]
  | swap x y _ => simp only [sumList]; rw [← r.add_assoc, r.add_comm (f y) (f x), r.add_assoc]
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

theorem sumList_perm_bij {α β : Type} [DecidableEq α] [DecidableEq β]
    (xs : List α) (ys : List β) (g : α → β) (hndX : xs.Nodup) (hndY : ys.Nodup)
    (hmem : ∀ x ∈ xs, g x ∈ ys) (hsurj : ∀ y ∈ ys, ∃ x ∈ xs, g x = y)
    (hinj : ∀ x₁ ∈ xs, ∀ x₂ ∈ xs, g x₁ = g x₂ → x₁ = x₂) (f : β → R) :
    sumList r xs (fun x => f (g x)) = sumList r ys f := by
  have hndMap := nodup_map_of_inj hndX hinj
  have hperm := perm_of_nodup_equiv hndMap hndY fun y =>
    ⟨fun hy => by rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩; exact hmem x hx,
     fun hy => by rcases hsurj y hy with ⟨x, hx, rfl⟩; exact List.mem_map.mpr ⟨x, hx, rfl⟩⟩
  rw [← sumList_map]; exact sumList_perm r hperm f

theorem sumList_pair {α : Type} [DecidableEq α] (xs : List α) (hnd : xs.Nodup)
    (p q : α) (hpq : p ≠ q) (hp : p ∈ xs) (hq : q ∈ xs) (f : α → R)
    (hzero : ∀ x ∈ xs, x ≠ p → x ≠ q → f x = r.zero) :
    sumList r xs f = r.add (f p) (f q) := by
  have hsplit : ∀ x ∈ xs, f x = r.add (if x = p then f p else r.zero) (if x = q then f q else r.zero) := by
    intro x hx
    by_cases hxp : x = p
    · subst hxp; simp [hpq, add_zeroR r]
    · by_cases hxq : x = q
      · subst hxq; simp [hxp, r.zero_add]
      · simp [hxp, hxq, hzero x hx hxp hxq, r.zero_add]
  rw [sumList_congr r xs _ _ hsplit, sumList_add]
  rw [sumList_single r xs hnd p _ (fun x _ hx => by simp [hx])]
  rw [sumList_single r xs hnd q _ (fun x _ hx => by simp [hx])]
  simp [hp, hq]

def allFin : (n : Nat) → List (Fin n)
  | 0 => []
  | n + 1 => ⟨0, Nat.zero_lt_succ n⟩ :: (allFin n).map Fin.succ

theorem mem_allFin {n : Nat} (i : Fin n) : i ∈ allFin n := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ _ ih =>
    cases i using Fin.cases with
    | zero => exact List.mem_cons_self ..
    | succ j => exact List.mem_cons_of_mem _ (List.mem_map.mpr ⟨j, ih j, rfl⟩)

theorem nodup_allFin (n : Nat) : (allFin n).Nodup := by
  induction n with
  | zero => exact List.nodup_nil
  | succ _ ih =>
    refine List.nodup_cons.mpr ⟨?_, nodup_map_of_inj ih (fun _ _ _ _ h => Fin.succ_inj.mp h)⟩
    intro h; rcases List.mem_map.mp h with ⟨j, _, hj⟩; exact Fin.succ_ne_zero j hj

def allPairs (n : Nat) : List (Fin n × Fin n) :=
  (allFin n).flatMap (fun i => (allFin n).map (fun j => (i, j)))

theorem mem_allPairs {n : Nat} (p : Fin n × Fin n) : p ∈ allPairs n :=
  List.mem_flatMap.mpr ⟨p.1, mem_allFin p.1, List.mem_map.mpr ⟨p.2, mem_allFin p.2, rfl⟩⟩

theorem nodup_allPairs (n : Nat) : (allPairs n).Nodup := by
  unfold allPairs
  have haux : ∀ (xs : List (Fin n)), xs.Nodup →
      (xs.flatMap (fun i => (allFin n).map (fun j => (i, j)))).Nodup := by
    intro xs hxs; induction xs with
    | nil => exact List.nodup_nil
    | cons i rest ih =>
      have ⟨hin, hrest⟩ := List.nodup_cons.mp hxs
      refine nodup_of_append
        (nodup_map_of_inj (nodup_allFin n) fun _ _ _ _ h => (Prod.mk.inj h).2)
        (ih hrest) ?_
      intro p hp1 hp2
      rcases List.mem_map.mp hp1 with ⟨j1, _, rfl⟩
      rcases List.mem_flatMap.mp hp2 with ⟨i2, hi2, hp2'⟩
      rcases List.mem_map.mp hp2' with ⟨j2, _, h2⟩
      exact hin ((Prod.mk.inj h2).1 ▸ hi2)
  exact haux (allFin n) (nodup_allFin n)

def quadForm2 {n : Nat} (Q : (Fin n × Fin n) → (Fin n × Fin n) → R)
    (v : (Fin n × Fin n) → R) : R :=
  sumList r (allPairs n) fun p => sumList r (allPairs n) fun q => r.mul (v p) (r.mul (Q p q) (v q))

def IsPSD2 {n : Nat} (Q : (Fin n × Fin n) → (Fin n × Fin n) → R) : Prop :=
  ∀ v : (Fin n × Fin n) → R, r.le r.zero (quadForm2 r Q v)

def indVec {n : Nat} (p : Fin n × Fin n) : (Fin n × Fin n) → R :=
  fun x => if x = p then r.one else r.zero

def twoVec {n : Nat} (a : R) (p : Fin n × Fin n) (b : R) (q : Fin n × Fin n) :
    (Fin n × Fin n) → R :=
  fun x => r.add (if x = p then a else r.zero) (if x = q then b else r.zero)

theorem quadForm2_ind {n : Nat} (Q : (Fin n × Fin n) → (Fin n × Fin n) → R)
    (p : Fin n × Fin n) : quadForm2 r Q (indVec r p) = Q p p := by
  unfold quadForm2
  rw [sumList_single r (allPairs n) (nodup_allPairs n) p _
        (fun x _ hx => sumList_eq_zero r _ _ fun y _ => by simp [indVec, hx, zero_mulR r])]
  simp only [mem_allPairs p, ↓reduceIte]
  rw [sumList_single r (allPairs n) (nodup_allPairs n) p _
        (fun y _ hy => by simp [indVec, hy, mul_zeroR r])]
  simp [indVec, mem_allPairs p, r.one_mul, mul_oneR r]

theorem quadForm2_twoVec {n : Nat} (Q : (Fin n × Fin n) → (Fin n × Fin n) → R)
    (a b : R) (p q : Fin n × Fin n) (hpq : p ≠ q) :
    quadForm2 r Q (twoVec r a p b q) =
      r.add (r.mul a (r.mul (Q p p) a))
        (r.add (r.mul a (r.mul (Q p q) b))
          (r.add (r.mul b (r.mul (Q q p) a))
                 (r.mul b (r.mul (Q q q) b)))) := by
  let v := twoVec r a p b q
  have hvp : v p = a := by simp [v, twoVec, hpq, add_zeroR r]
  have hvq : v q = b := by simp [v, twoVec, hpq.symm, r.zero_add]
  have hvo : ∀ x, x ≠ p → x ≠ q → v x = r.zero := fun x h1 h2 => by
    change r.add (if x = p then a else r.zero) (if x = q then b else r.zero) = r.zero
    rw [if_neg h1, if_neg h2, r.zero_add]
  unfold quadForm2
  rw [sumList_pair r (allPairs n) (nodup_allPairs n) p q hpq (mem_allPairs p) (mem_allPairs q) _
        (fun x _ h1 h2 => sumList_eq_zero r _ _ fun y _ => by
          change r.mul (v x) (r.mul (Q x y) (v y)) = r.zero
          rw [hvo x h1 h2, zero_mulR r])]
  have hrow : ∀ x, sumList r (allPairs n) (fun y => r.mul (v x) (r.mul (Q x y) (v y))) =
      r.add (r.mul (v x) (r.mul (Q x p) a)) (r.mul (v x) (r.mul (Q x q) b)) := fun x => by
    rw [sumList_pair r (allPairs n) (nodup_allPairs n) p q hpq (mem_allPairs p) (mem_allPairs q) _
          (fun y _ h1 h2 => by rw [hvo y h1 h2, mul_zeroR r, mul_zeroR r])]
    have ep : r.mul (v x) (r.mul (Q x p) (v p)) = r.mul (v x) (r.mul (Q x p) a) := by rw [hvp]
    have eq' : r.mul (v x) (r.mul (Q x q) (v q)) = r.mul (v x) (r.mul (Q x q) b) := by rw [hvq]
    rw [ep, eq']
  rw [hrow p, hrow q, hvp, hvq, r.add_assoc]

theorem psd_diag_nonneg {n : Nat} {Q : (Fin n × Fin n) → (Fin n × Fin n) → R}
    (hQ : IsPSD2 r Q) (p : Fin n × Fin n) : r.le r.zero (Q p p) := by
  rw [← quadForm2_ind r Q p]; exact hQ (indVec r p)

/-- Zero-division PSD Cauchy–Schwarz over any `OrdCommDomain`. -/
theorem psd_offdiag_zero_of_diag_zero (d : OrdCommDomain R) {n : Nat}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R}
    (hSym : ∀ p q, Q p q = Q q p) (hQ : IsPSD2 d.toOrdCommRing Q)
    (p q : Fin n × Fin n) (hdiag : Q p p = d.zero) : Q p q = d.zero := by
  let r := d.toOrdCommRing
  by_cases hpq : p = q
  · subst hpq; exact hdiag
  · let a := Q q q
    let b := Q p q
    let t := r.neg (r.add a r.one)
    let b2 := r.mul b b
    have ha : r.le r.zero a := psd_diag_nonneg r hQ q
    have hv := hQ (twoVec r t p b q)
    rw [quadForm2_twoVec r Q t b p q hpq, hdiag, zero_mulR r, mul_zeroR r,
        r.zero_add, hSym q p] at hv
    have heq :
        r.add (r.mul t (r.mul b b)) (r.add (r.mul b (r.mul b t)) (r.mul b (r.mul a b))) =
        r.neg (r.mul (r.add a (r.add r.one r.one)) b2) := by
      have s2 : r.mul b (r.mul b t) = r.mul t b2 := by
        rw [r.mul_comm b (r.mul b t), r.mul_assoc, r.mul_comm t b, ← r.mul_assoc, r.mul_comm b2]
      have s3 : r.mul b (r.mul a b) = r.mul a b2 := by
        rw [← r.mul_assoc, r.mul_comm b a, r.mul_assoc]
      rw [s2, s3, ← r.add_assoc, ← right_distribR r, ← right_distribR r]
      have hcoeff : r.add (r.add t t) a = r.neg (r.add a (r.add r.one r.one)) := by
        dsimp only [t]
        rw [neg_add_distribR r, neg_add_distribR r]
        have hstep : r.add (r.add (r.neg a) (r.neg r.one)) (r.add (r.neg a) (r.neg r.one)) =
                     r.add (r.neg a) (r.add (r.neg a) (r.add (r.neg r.one) (r.neg r.one))) := by
          rw [r.add_assoc]
          congr 1
          rw [← r.add_assoc, r.add_comm (r.neg r.one), r.add_assoc]
        rw [hstep, r.add_comm _ a, ← r.add_assoc, r.add_neg, r.zero_add, ← neg_add_distribR r r.one r.one]
      rw [hcoeff, neg_mulR r]
    rw [heq] at hv
    have hle : r.le (r.mul (r.add a (r.add r.one r.one)) b2) r.zero := le_zero_of_neg_nonnegR r hv
    have h11 : r.le r.zero (r.add r.one r.one) := add_nonnegR r r.one r.one r.zero_le_one r.zero_le_one
    have h2nn : r.le r.zero (r.add a (r.add r.one r.one)) := add_nonnegR r a _ ha h11
    have h2ne : r.add a (r.add r.one r.one) ≠ d.zero := by
      intro hz
      have ⟨_, h2z⟩ := eq_zero_pair_of_nonneg r ha h11 hz
      have ⟨h1z, _⟩ := eq_zero_pair_of_nonneg r r.zero_le_one r.zero_le_one h2z
      exact d.zero_ne_one h1z.symm
    by_cases hb : b = d.zero
    · exact hb
    · have hb2 := sq_posD d hb
      have hprod := d.mul_pos _ _ h2nn h2ne hb2.1 hb2.2
      exact absurd (r.le_antisymm _ _ hle hprod.1) hprod.2

end FinSums

/-! ## Section 3: `S_4`, Pair Partitions `{A, B, C}`, and Quotient `π : S_4 → S_3` -/

@[ext]
structure Perm4 where
  p0 : Fin 4
  p1 : Fin 4
  p2 : Fin 4
  p3 : Fin 4
deriving DecidableEq, Repr

namespace Perm4

def apply (p : Perm4) : Fin 4 → Fin 4
  | ⟨0, _⟩ => p.p0 | ⟨1, _⟩ => p.p1 | ⟨2, _⟩ => p.p2 | ⟨3, _⟩ => p.p3

def id4 : Perm4 := ⟨0, 1, 2, 3⟩

def comp (p q : Perm4) : Perm4 :=
  ⟨p.apply q.p0, p.apply q.p1, p.apply q.p2, p.apply q.p3⟩

def inv (p : Perm4) : Perm4 :=
  let find (k : Fin 4) : Fin 4 :=
    if p.p0 = k then 0 else if p.p1 = k then 1 else if p.p2 = k then 2 else 3
  ⟨find 0, find 1, find 2, find 3⟩

def s4List : List Perm4 := [
  ⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨0,2,1,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨0,3,2,1⟩,
  ⟨1,0,2,3⟩, ⟨1,0,3,2⟩, ⟨1,2,0,3⟩, ⟨1,2,3,0⟩, ⟨1,3,0,2⟩, ⟨1,3,2,0⟩,
  ⟨2,0,1,3⟩, ⟨2,0,3,1⟩, ⟨2,1,0,3⟩, ⟨2,1,3,0⟩, ⟨2,3,0,1⟩, ⟨2,3,1,0⟩,
  ⟨3,0,1,2⟩, ⟨3,0,2,1⟩, ⟨3,1,0,2⟩, ⟨3,1,2,0⟩, ⟨3,2,0,1⟩, ⟨3,2,1,0⟩
]

theorem s4List_length : s4List.length = 24 := rfl
theorem s4List_nodup : s4List.Nodup := by decide

theorem apply_comp (p q : Perm4) (i : Fin 4) : (comp p q).apply i = p.apply (q.apply i) := by
  exact fin4_elim (P := fun k => (comp p q).apply k = p.apply (q.apply k)) rfl rfl rfl rfl i

theorem comp_id (p : Perm4) : comp p id4 = p := by cases p; rfl

theorem id_comp (p : Perm4) : comp id4 p = p := by
  have hid_app : ∀ i : Fin 4, id4.apply i = i := fin4_elim rfl rfl rfl rfl
  cases p; simp only [comp, hid_app]

theorem comp_assoc (p q r : Perm4) : comp (comp p q) r = comp p (comp q r) := by
  apply Perm4.ext <;> exact apply_comp p q _

private theorem check_comp_inv : s4List.all (fun p => comp p (inv p) == id4) = true := by decide
private theorem check_inv_comp : s4List.all (fun p => comp (inv p) p == id4) = true := by decide
private theorem check_inv_mem  : s4List.all (fun p => s4List.contains (inv p)) = true := by decide
private theorem check_comp_mem : s4List.all (fun p => s4List.all (fun q => s4List.contains (comp p q))) = true := by decide

theorem comp_inv_mem (p : Perm4) (hp : p ∈ s4List) : comp p (inv p) = id4 :=
  eq_of_beq (list_all_iff.mp check_comp_inv p hp)

theorem inv_comp_mem (p : Perm4) (hp : p ∈ s4List) : comp (inv p) p = id4 :=
  eq_of_beq (list_all_iff.mp check_inv_comp p hp)

theorem inv_mem (p : Perm4) (hp : p ∈ s4List) : inv p ∈ s4List :=
  List.contains_iff_mem.mp (list_all_iff.mp check_inv_mem p hp)

theorem comp_mem (p : Perm4) (hp : p ∈ s4List) (q : Perm4) (hq : q ∈ s4List) : comp p q ∈ s4List :=
  List.contains_iff_mem.mp (list_all_iff.mp (list_all_iff.mp check_comp_mem p hp) q hq)

def act4 {α : Type} (p : Perm4) (t : Fin 4 → α) : Fin 4 → α := fun i => t (p.apply i)

theorem act4_comp {α : Type} (p q : Perm4) (t : Fin 4 → α) :
    act4 (comp p q) t = act4 q (act4 p t) := by
  funext i; simp only [act4, apply_comp]

theorem act4_id {α : Type} (t : Fin 4 → α) : act4 id4 t = t := by
  funext i; exact congrArg t (fin4_elim (P := fun k => id4.apply k = k) rfl rfl rfl rfl i)

end Perm4

inductive PairPart | A | B | C
deriving DecidableEq, Repr

def PairPart.all : List PairPart := [.A, .B, .C]

def canonTuple : PairPart → (Fin 4 → Fin 2)
  | .A => fun | 0 => 0 | 1 => 1 | 2 => 0 | 3 => 1
  | .B => fun | 0 => 0 | 1 => 1 | 2 => 1 | 3 => 0
  | .C => fun | 0 => 0 | 1 => 0 | 2 => 1 | 3 => 1

def pairOfTuple {α : Type} [DecidableEq α] (t : Fin 4 → α) : PairPart :=
  if t 0 = t 2 then .A else if t 0 = t 3 then .B else .C

def actPart (p : Perm4) (pt : PairPart) : PairPart :=
  pairOfTuple (Perm4.act4 p (canonTuple pt))

theorem actPart_id (pt : PairPart) : actPart Perm4.id4 pt = pt := by cases pt <;> decide

private theorem check_actPart_comp :
    Perm4.s4List.all (fun p => Perm4.s4List.all (fun q =>
      PairPart.all.all (fun pt => actPart (Perm4.comp p q) pt == actPart q (actPart p pt)))) = true := by decide

theorem actPart_comp (p : Perm4) (hp : p ∈ Perm4.s4List) (q : Perm4) (hq : q ∈ Perm4.s4List) (pt : PairPart) :
    actPart (Perm4.comp p q) pt = actPart q (actPart p pt) := by
  have hpt : pt ∈ PairPart.all := by cases pt <;> simp [PairPart.all]
  exact eq_of_beq (list_all_iff.mp (list_all_iff.mp (list_all_iff.mp check_actPart_comp p hp) q hq) pt hpt)

theorem actPart_inv_cancel (p : Perm4) (hp : p ∈ Perm4.s4List) (pt : PairPart) :
    actPart (Perm4.inv p) (actPart p pt) = pt := by
  rw [← actPart_comp p hp (Perm4.inv p) (Perm4.inv_mem p hp) pt, Perm4.comp_inv_mem p hp, actPart_id]

inductive S3Elem | e | tAB | tBC | tAC | cABC | cACB
deriving DecidableEq, Repr

def S3Elem.all : List S3Elem := [.e, .tAB, .tBC, .tAC, .cABC, .cACB]

def projS3 (p : Perm4) : S3Elem :=
  match actPart p .A, actPart p .B, actPart p .C with
  | .A, .B, .C => .e    | .B, .A, .C => .tAB  | .A, .C, .B => .tBC
  | .C, .B, .A => .tAC  | .B, .C, .A => .cABC | .C, .A, .B => .cACB
  | _, _, _    => .e

def s3Mul : S3Elem → S3Elem → S3Elem
  | .e, y => y | x, .e => x
  | .tAB, .tAB => .e | .tBC, .tBC => .e | .tAC, .tAC => .e
  | .cABC, .cACB => .e | .cACB, .cABC => .e
  | .cABC, .cABC => .cACB | .cACB, .cACB => .cABC
  | .tAB, .tBC => .cABC | .tBC, .tAC => .cABC | .tAC, .tAB => .cABC
  | .tBC, .tAB => .cACB | .tAC, .tBC => .cACB | .tAB, .tAC => .cACB
  | .tAB, .cABC => .tBC | .cABC, .tBC => .tAB | .tBC, .cABC => .tAC
  | .cABC, .tAC => .tBC | .tAC, .cABC => .tAB | .cABC, .tAB => .tAC
  | .tAB, .cACB => .tAC | .cACB, .tAC => .tAB | .tBC, .cACB => .tAB
  | .cACB, .tAB => .tBC | .tAC, .cACB => .tBC | .cACB, .tBC => .tAC

def s3Inv : S3Elem → S3Elem | .cABC => .cACB | .cACB => .cABC | x => x

def s3Act : S3Elem → PairPart → PairPart
  | .e, x => x
  | .tAB, .A => .B | .tAB, .B => .A | .tAB, .C => .C
  | .tBC, .A => .A | .tBC, .B => .C | .tBC, .C => .B
  | .tAC, .A => .C | .tAC, .B => .B | .tAC, .C => .A
  | .cABC, .A => .B | .cABC, .B => .C | .cABC, .C => .A
  | .cACB, .A => .C | .cACB, .B => .A | .cACB, .C => .B

private theorem check_actPart_s3 :
    Perm4.s4List.all (fun p => PairPart.all.all (fun pt => actPart p pt == s3Act (projS3 p) pt)) = true := by decide
private theorem check_projS3_comp :
    Perm4.s4List.all (fun p => Perm4.s4List.all (fun q => projS3 (Perm4.comp p q) == s3Mul (projS3 q) (projS3 p))) = true := by decide
private theorem check_projS3_inv :
    Perm4.s4List.all (fun p => projS3 (Perm4.inv p) == s3Inv (projS3 p)) = true := by decide

theorem actPart_eq_s3Act (p : Perm4) (hp : p ∈ Perm4.s4List) (pt : PairPart) :
    actPart p pt = s3Act (projS3 p) pt := by
  have hpt : pt ∈ PairPart.all := by cases pt <;> simp [PairPart.all]
  exact eq_of_beq (list_all_iff.mp (list_all_iff.mp check_actPart_s3 p hp) pt hpt)

theorem projS3_comp (p : Perm4) (hp : p ∈ Perm4.s4List) (q : Perm4) (hq : q ∈ Perm4.s4List) :
    projS3 (Perm4.comp p q) = s3Mul (projS3 q) (projS3 p) :=
  eq_of_beq (list_all_iff.mp (list_all_iff.mp check_projS3_comp p hp) q hq)

theorem projS3_inv (p : Perm4) (hp : p ∈ Perm4.s4List) :
    projS3 (Perm4.inv p) = s3Inv (projS3 p) :=
  eq_of_beq (list_all_iff.mp check_projS3_inv p hp)

structure IsSubgroup4 (H : List Perm4) : Prop where
  nodup      : H.Nodup
  mem_s4     : ∀ p ∈ H, p ∈ Perm4.s4List
  mem_id     : Perm4.id4 ∈ H
  mul_closed : ∀ p ∈ H, ∀ q ∈ H, Perm4.comp p q ∈ H
  inv_closed : ∀ p ∈ H, Perm4.inv p ∈ H

def sameSet {α : Type} [DecidableEq α] (xs ys : List α) : Prop := ∀ x, x ∈ xs ↔ x ∈ ys

def v4List : List Perm4 := [⟨0,1,2,3⟩, ⟨1,0,3,2⟩, ⟨2,3,0,1⟩, ⟨3,2,1,0⟩]
def B2 : List Perm4 := [
  ⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨1,0,2,3⟩, ⟨1,0,3,2⟩,
  ⟨2,3,0,1⟩, ⟨2,3,1,0⟩, ⟨3,2,0,1⟩, ⟨3,2,1,0⟩
]
def StabA : List Perm4 := [
  ⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨1,0,3,2⟩, ⟨1,2,3,0⟩,
  ⟨2,1,0,3⟩, ⟨2,3,0,1⟩, ⟨3,0,1,2⟩, ⟨3,2,1,0⟩
]
def StabB : List Perm4 := [
  ⟨0,1,2,3⟩, ⟨0,2,1,3⟩, ⟨1,0,3,2⟩, ⟨1,3,0,2⟩,
  ⟨2,0,3,1⟩, ⟨2,3,0,1⟩, ⟨3,1,2,0⟩, ⟨3,2,1,0⟩
]
def trivH   : List Perm4 := [⟨0,1,2,3⟩]
def S2xS2   : List Perm4 := [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨1,0,2,3⟩, ⟨1,0,3,2⟩]
def crossV4 : List Perm4 := [⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨2,1,0,3⟩, ⟨2,3,0,1⟩]
def swap23  : List Perm4 := [⟨0,1,2,3⟩, ⟨0,2,1,3⟩]
def A4 : List Perm4 := [
  ⟨0,1,2,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨1,0,3,2⟩, ⟨1,2,0,3⟩, ⟨1,3,2,0⟩,
  ⟨2,0,1,3⟩, ⟨2,1,3,0⟩, ⟨2,3,0,1⟩, ⟨3,0,2,1⟩, ⟨3,1,0,2⟩, ⟨3,2,1,0⟩
]

private theorem check_mem_B2    : Perm4.s4List.all (fun p => B2.contains p == (actPart p .C == .C)) = true := by decide
private theorem check_mem_StabA : Perm4.s4List.all (fun p => StabA.contains p == (actPart p .A == .A)) = true := by decide
private theorem check_mem_StabB : Perm4.s4List.all (fun p => StabB.contains p == (actPart p .B == .B)) = true := by decide
private theorem check_mem_v4    : Perm4.s4List.all (fun p => v4List.contains p == (projS3 p == .e)) = true := by decide

theorem mem_B2_iff (p : Perm4) (hp : p ∈ Perm4.s4List) : p ∈ B2 ↔ actPart p .C = .C := by
  have h := eq_of_beq (list_all_iff.mp check_mem_B2 p hp)
  constructor <;> intro hm
  · rw [← beq_iff_eq, ← h]; exact List.contains_iff_mem.mpr hm
  · exact List.contains_iff_mem.mp (by rw [h]; exact beq_iff_eq.mpr hm)

theorem mem_StabA_iff (p : Perm4) (hp : p ∈ Perm4.s4List) : p ∈ StabA ↔ actPart p .A = .A := by
  have h := eq_of_beq (list_all_iff.mp check_mem_StabA p hp)
  constructor <;> intro hm
  · rw [← beq_iff_eq, ← h]; exact List.contains_iff_mem.mpr hm
  · exact List.contains_iff_mem.mp (by rw [h]; exact beq_iff_eq.mpr hm)

theorem mem_v4_iff (p : Perm4) (hp : p ∈ Perm4.s4List) : p ∈ v4List ↔ projS3 p = .e := by
  have h := eq_of_beq (list_all_iff.mp check_mem_v4 p hp)
  constructor <;> intro hm
  · rw [← beq_iff_eq, ← h]; exact List.contains_iff_mem.mpr hm
  · exact List.contains_iff_mem.mp (by rw [h]; exact beq_iff_eq.mpr hm)

def isRigid (H : List Perm4) : Prop := (∀ g ∈ H, g ∈ B2) ∨ (∀ g ∈ H, g ∈ StabA)

theorem isRigid_iff_no_AC {H : List Perm4} (hH : IsSubgroup4 H) :
    isRigid H ↔ ¬ (∃ g ∈ H, actPart g .A = .C) := by
  constructor
  · intro hr ⟨g, hg, hAC⟩
    have hgs4 := hH.mem_s4 g hg
    cases hr with
    | inl hB2 =>
      have hCC := (mem_B2_iff g hgs4).mp (hB2 g hg)
      have hno : ∀ s : S3Elem, ¬ (s3Act s .C = .C ∧ s3Act s .A = .C) := by
        intro s; cases s <;> decide
      exact hno (projS3 g) ⟨by rwa [← actPart_eq_s3Act g hgs4 .C], by rwa [← actPart_eq_s3Act g hgs4 .A]⟩
    | inr hA =>
      have hAA := (mem_StabA_iff g hgs4).mp (hA g hg)
      rw [hAA] at hAC; cases hAC
  · intro hno
    by_cases hA : ∀ g ∈ H, actPart g .A = .A
    · right; intro g hg; exact (mem_StabA_iff g (hH.mem_s4 g hg)).mpr (hA g hg)
    · have hex : ∃ g₀ ∈ H, actPart g₀ .A = .B := by
        have hfind : ∀ xs : List Perm4, (∀ g ∈ xs, g ∈ H) →
            (∀ g ∈ xs, actPart g .A = .A) ∨ (∃ g ∈ xs, actPart g .A ≠ .A) := by
          intro xs hsub; induction xs with
          | nil => left; intro _ h; cases h
          | cons x rest ih =>
            by_cases hx : actPart x .A = .A
            · cases ih (fun y hy => hsub y (List.mem_cons_of_mem _ hy)) with
              | inl hr =>
                left; intro y hy
                cases hy with
                | head => exact hx
                | tail _ h => exact hr y h
              | inr hne =>
                rcases hne with ⟨y, hy, hny⟩
                right; exact ⟨y, List.mem_cons_of_mem _ hy, hny⟩
            · right; exact ⟨x, List.mem_cons_self .., hx⟩
        cases hfind H (fun _ h => h) with
        | inl hall => exact absurd hall hA
        | inr hres =>
          rcases hres with ⟨g₀, hg₀, hne⟩
          refine ⟨g₀, hg₀, ?_⟩
          cases hpt : actPart g₀ .A with
          | A => exact absurd hpt hne
          | B => rfl
          | C => exact absurd ⟨g₀, hg₀, hpt⟩ hno
      rcases hex with ⟨g₀, hg₀, hg₀AB⟩
      left; intro g hg
      have hgs4 := hH.mem_s4 g hg
      have hg₀s4 := hH.mem_s4 g₀ hg₀
      have hg_not_AC : actPart g .A ≠ .C := fun h => hno ⟨g, hg, h⟩
      refine (mem_B2_iff g hgs4).mpr ?_
      have hcomb : ∀ x y : S3Elem,
          s3Act x .A = .B → s3Act y .C = .B → s3Act y .A ≠ .C →
          s3Act (s3Mul y x) .A = .C ∨ s3Act (s3Mul x y) .A = .C ∨
          s3Act (s3Mul y (s3Inv x)) .A = .C ∨ s3Act (s3Mul (s3Inv y) x) .A = .C ∨
          s3Act (s3Inv y) .A = .C := by
        intro x y; cases x <;> cases y <;> decide
      cases hC : actPart g .C with
      | C => rfl
      | A =>
        have hinvAC : actPart (Perm4.inv g) .A = .C := by
          have := actPart_inv_cancel g hgs4 .C; rwa [hC] at this
        exact absurd ⟨Perm4.inv g, hH.inv_closed g hg, hinvAC⟩ hno
      | B =>
        have hxB : s3Act (projS3 g₀) .A = .B := by rwa [← actPart_eq_s3Act g₀ hg₀s4 .A]
        have hyB : s3Act (projS3 g) .C = .B := by rwa [← actPart_eq_s3Act g hgs4 .C]
        have hyA : s3Act (projS3 g) .A ≠ .C := by rwa [← actPart_eq_s3Act g hgs4 .A]
        rcases hcomb (projS3 g₀) (projS3 g) hxB hyB hyA with h | h | h | h | h
        · exact absurd ⟨Perm4.comp g₀ g, hH.mul_closed g₀ hg₀ g hg, by
            rw [actPart_eq_s3Act _ (Perm4.comp_mem _ hg₀s4 _ hgs4), projS3_comp _ hg₀s4 _ hgs4]; exact h⟩ hno
        · exact absurd ⟨Perm4.comp g g₀, hH.mul_closed g hg g₀ hg₀, by
            rw [actPart_eq_s3Act _ (Perm4.comp_mem _ hgs4 _ hg₀s4), projS3_comp _ hgs4 _ hg₀s4]; exact h⟩ hno
        · exact absurd ⟨Perm4.comp (Perm4.inv g₀) g, hH.mul_closed _ (hH.inv_closed g₀ hg₀) g hg, by
            rw [actPart_eq_s3Act _ (Perm4.comp_mem _ (Perm4.inv_mem _ hg₀s4) _ hgs4),
                projS3_comp _ (Perm4.inv_mem _ hg₀s4) _ hgs4, projS3_inv _ hg₀s4]; exact h⟩ hno
        · exact absurd ⟨Perm4.comp g₀ (Perm4.inv g), hH.mul_closed g₀ hg₀ _ (hH.inv_closed g hg), by
            rw [actPart_eq_s3Act _ (Perm4.comp_mem _ hg₀s4 _ (Perm4.inv_mem _ hgs4)),
                projS3_comp _ hg₀s4 _ (Perm4.inv_mem _ hgs4), projS3_inv _ hgs4]; exact h⟩ hno
        · exact absurd ⟨Perm4.inv g, hH.inv_closed g hg, by
            rw [actPart_eq_s3Act _ (Perm4.inv_mem _ hgs4), projS3_inv _ hgs4]; exact h⟩ hno

/-! ## Section 4: `J_4` Rigidity Theorem (`isRigid H → c = 0`) -/

structure SimpleGraph (n : Nat) where
  adj    : Fin n → Fin n → Bool
  symm   : ∀ i j, adj i j = adj j i
  irrefl : ∀ i, adj i i = false

def NonComplete {n : Nat} (G : SimpleGraph n) : Prop :=
  ∃ i j : Fin n, i ≠ j ∧ G.adj i j = false

def isClique4 {n : Nat} (G : SimpleGraph n) (t : Fin 4 → Fin n) : Prop :=
  ∀ a b : Fin 4, t a = t b ∨ G.adj (t a) (t b) = true

def pair1 {α : Type} (t : Fin 4 → α) : α × α := (t 0, t 1)
def pair2 {α : Type} (t : Fin 4 → α) : α × α := (t 2, t 3)

structure J4Feas {R : Type} (r : OrdCommRing R) {n : Nat}
    (H : List Perm4) (G : SimpleGraph n)
    (Q : (Fin n × Fin n) → (Fin n × Fin n) → R) (c : R) : Prop where
  psd            : IsPSD2 r Q
  c_nonneg       : r.le r.zero c
  diag_one       : ∀ i : Fin n, r.add (Q (i, i) (i, i)) c = r.one
  nonclique_zero : ∀ t : Fin 4 → Fin n, ¬ isClique4 G t →
    sumList r H (fun g => r.add (Q (pair1 (Perm4.act4 g t)) (pair2 (Perm4.act4 g t))) c) = r.zero

def tupleOf {n : Nat} (i j : Fin n) (pt : PairPart) : Fin 4 → Fin n :=
  fun k => if canonTuple pt k = 0 then i else j

theorem not_isClique4_tupleOf {n : Nat} {G : SimpleGraph n} {i j : Fin n}
    (hne : i ≠ j) (hadj : G.adj i j = false) (pt : PairPart) :
    ¬ isClique4 G (tupleOf i j pt) := by
  intro hc; cases pt with
  | A => have h := hc 0 1; simp [tupleOf, canonTuple, hne, hadj] at h
  | B => have h := hc 0 1; simp [tupleOf, canonTuple, hne, hadj] at h
  | C => have h := hc 0 2; simp [tupleOf, canonTuple, hne, hadj] at h

theorem entry_sum_StabA {R : Type} (r : OrdCommRing R) {n : Nat}
    (Q : (Fin n × Fin n) → (Fin n × Fin n) → R) (i j : Fin n)
    (g : Perm4) (hg : g ∈ StabA) :
    Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))) = Q (i, j) (i, j) ∨
    Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))) = Q (j, i) (j, i) := by
  have hcheck : ∀ p ∈ StabA,
      (canonTuple .A (p.apply 0) = 0 ∧ canonTuple .A (p.apply 1) = 1 ∧
       canonTuple .A (p.apply 2) = 0 ∧ canonTuple .A (p.apply 3) = 1) ∨
      (canonTuple .A (p.apply 0) = 1 ∧ canonTuple .A (p.apply 1) = 0 ∧
       canonTuple .A (p.apply 2) = 1 ∧ canonTuple .A (p.apply 3) = 0) := by decide
  cases hcheck g hg with
  | inl h => left; simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; rfl
  | inr h => right; simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; rfl

theorem entry_pair_sum_B2 {R : Type} (r : OrdCommRing R) {n : Nat}
    (Q : (Fin n × Fin n) → (Fin n × Fin n) → R) (i j : Fin n)
    (g : Perm4) (hg : g ∈ B2) :
    (actPart g .A = .A →
      r.add (Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))))
            (Q (pair1 (Perm4.act4 g (tupleOf j i .A))) (pair2 (Perm4.act4 g (tupleOf j i .A)))) =
      r.add (Q (i, j) (i, j)) (Q (j, i) (j, i))) ∧
    (actPart g .A = .B →
      r.add (Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))))
            (Q (pair1 (Perm4.act4 g (tupleOf j i .A))) (pair2 (Perm4.act4 g (tupleOf j i .A)))) =
      r.add (Q (i, j) (j, i)) (Q (j, i) (i, j))) := by
  have hcheck : ∀ p ∈ B2,
      (actPart p .A = .A →
        (canonTuple .A (p.apply 0) = 0 ∧ canonTuple .A (p.apply 1) = 1 ∧
         canonTuple .A (p.apply 2) = 0 ∧ canonTuple .A (p.apply 3) = 1) ∨
        (canonTuple .A (p.apply 0) = 1 ∧ canonTuple .A (p.apply 1) = 0 ∧
         canonTuple .A (p.apply 2) = 1 ∧ canonTuple .A (p.apply 3) = 0)) ∧
      (actPart p .A = .B →
        (canonTuple .A (p.apply 0) = 0 ∧ canonTuple .A (p.apply 1) = 1 ∧
         canonTuple .A (p.apply 2) = 1 ∧ canonTuple .A (p.apply 3) = 0) ∨
        (canonTuple .A (p.apply 0) = 1 ∧ canonTuple .A (p.apply 1) = 0 ∧
         canonTuple .A (p.apply 2) = 0 ∧ canonTuple .A (p.apply 3) = 1)) := by decide
  have ⟨hA, hB⟩ := hcheck g hg
  constructor
  · intro hp; cases hA hp with
    | inl h => simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; rfl
    | inr h => simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; exact r.add_comm _ _
  · intro hp; cases hB hp with
    | inl h => simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; rfl
    | inr h => simp only [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; exact r.add_comm _ _

theorem b2_count_diag_ge_off {H : List Perm4} (hH : IsSubgroup4 H) (hB2 : ∀ g ∈ H, g ∈ B2) :
    let hA := H.filter (fun g => actPart g .A == .A)
    let hB := H.filter (fun g => actPart g .A == .B)
    hA.length + hB.length = H.length ∧ hB.length ≤ hA.length := by
  let hA := H.filter (fun g => actPart g .A == .A)
  let hB := H.filter (fun g => actPart g .A == .B)
  have hpart : ∀ g ∈ H, actPart g .A = .A ∨ actPart g .A = .B := fun g hg => by
    have hgs4 := hH.mem_s4 g hg
    have hC := (mem_B2_iff g hgs4).mp (hB2 g hg)
    have : ∀ s : S3Elem, s3Act s .C = .C → s3Act s .A = .A ∨ s3Act s .A = .B := by intro s; cases s <;> decide
    have := this (projS3 g) (by rwa [← actPart_eq_s3Act g hgs4 .C])
    simpa only [← actPart_eq_s3Act g hgs4 .A] using this
  have hsum : hA.length + hB.length = H.length := by
    have heq : hB = H.filter (fun g => !(actPart g .A == .A)) :=
      List.filter_congr fun g hg => by cases hpart g hg with | inl h => simp [h] | inr h => simp [h]
    rw [heq]
    have hlen : ∀ (xs : List Perm4) (p : Perm4 → Bool),
        (xs.filter p).length + (xs.filter fun x => !p x).length = xs.length := by
      intro xs p; induction xs with
      | nil => rfl
      | cons x rest ih =>
        cases hp : p x with
        | true =>
          simp only [List.filter_cons, hp, Bool.not_true, ↓reduceIte, Bool.false_eq_true, List.length_cons]
          omega
        | false =>
          simp only [List.filter_cons, hp, Bool.not_false, ↓reduceIte, Bool.false_eq_true, List.length_cons]
          omega
    exact hlen H _
  refine ⟨hsum, ?_⟩
  cases hb : hB with
  | nil =>
    have : hB.length = 0 := by rw [hb]; rfl
    rw [this]; exact Nat.zero_le _
  | cons b0 _ =>
    have hb0_mem : b0 ∈ hB := by rw [hb]; exact List.mem_cons_self ..
    have hb0_H : b0 ∈ H := (List.mem_filter.mp hb0_mem).1
    have hb0_B : actPart b0 .A = .B := eq_of_beq (List.mem_filter.mp hb0_mem).2
    have hb0_s4 := hH.mem_s4 b0 hb0_H
    let mapped := hB.map (fun g => Perm4.comp g (Perm4.inv b0))
    have hnd_mapped : mapped.Nodup := nodup_map_of_inj (hH.nodup.filter _) fun g₁ _ g₂ _ heq => by
      have h2 := congrArg (fun x => Perm4.comp x b0) heq
      change Perm4.comp (Perm4.comp g₁ (Perm4.inv b0)) b0 = Perm4.comp (Perm4.comp g₂ (Perm4.inv b0)) b0 at h2
      rw [Perm4.comp_assoc, Perm4.comp_assoc, Perm4.inv_comp_mem b0 hb0_s4, Perm4.comp_id, Perm4.comp_id] at h2
      exact h2
    have hsub : ∀ x ∈ mapped, x ∈ hA := fun x hx => by
      rcases List.mem_map.mp hx with ⟨g, hg, rfl⟩
      have hgH := (List.mem_filter.mp hg).1
      have hgB : actPart g .A = .B := eq_of_beq (List.mem_filter.mp hg).2
      have hgS4 := hH.mem_s4 g hgH
      refine List.mem_filter.mpr ⟨hH.mul_closed g hgH _ (hH.inv_closed b0 hb0_H), ?_⟩
      have hBA : ∀ sx sy : S3Elem, s3Act sx .A = .B → s3Act sy .A = .B →
          s3Act sx .C = .C → s3Act sy .C = .C → s3Act (s3Mul (s3Inv sy) sx) .A = .A := by
        intro sx sy; cases sx <;> cases sy <;> decide
      have hxC := (mem_B2_iff g hgS4).mp (hB2 g hgH)
      have hyC := (mem_B2_iff b0 hb0_s4).mp (hB2 b0 hb0_H)
      have hres := hBA (projS3 g) (projS3 b0)
        (by rwa [← actPart_eq_s3Act g hgS4 .A]) (by rwa [← actPart_eq_s3Act b0 hb0_s4 .A])
        (by rwa [← actPart_eq_s3Act g hgS4 .C]) (by rwa [← actPart_eq_s3Act b0 hb0_s4 .C])
      have heqA : actPart (Perm4.comp g (Perm4.inv b0)) .A = .A := by
        rw [actPart_eq_s3Act _ (Perm4.comp_mem _ hgS4 _ (Perm4.inv_mem _ hb0_s4)),
            projS3_comp _ hgS4 _ (Perm4.inv_mem _ hb0_s4), projS3_inv _ hb0_s4]; exact hres
      simp [heqA]
    have hlen : mapped.length ≤ hA.length := length_le_of_nodup_subset hnd_mapped hsub
    simpa [mapped] using hlen

theorem j4_rigid_of_subset_StabA {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R}
    (hH : IsSubgroup4 H) (hSub : ∀ g ∈ H, g ∈ StabA)
    (hNC : NonComplete G) (hF : J4Feas d.toOrdCommRing H G Q c) : c = d.zero := by
  let r := d.toOrdCommRing
  rcases hNC with ⟨i, j, hij, hadj⟩
  have hzero := hF.nonclique_zero (tupleOf i j .A) (not_isClique4_tupleOf hij hadj .A)
  rw [sumList_add, sumList_const] at hzero
  have hQ_nn := sumList_nonneg r H (fun g => Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))))
    fun g hg => by
      cases entry_sum_StabA r Q i j g (hSub g hg) with
      | inl h => rw [h]; exact psd_diag_nonneg r hF.psd (i, j)
      | inr h => rw [h]; exact psd_diag_nonneg r hF.psd (j, i)
  have ⟨_, hcz⟩ := eq_zero_pair_of_nonneg r hQ_nn (nsmulR_nonneg r H.length c hF.c_nonneg) hzero
  exact nsmulD_eq_zero_of_nonneg d (List.length_pos_of_mem hH.mem_id) hF.c_nonneg hcz

theorem j4_rigid_of_subset_B2 {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R}
    (hH : IsSubgroup4 H) (hSub : ∀ g ∈ H, g ∈ B2)
    (hNC : NonComplete G) (hF : J4Feas d.toOrdCommRing H G Q c) : c = d.zero := by
  let r := d.toOrdCommRing
  rcases hNC with ⟨i, j, hij, hadj⟩
  have hz1 := hF.nonclique_zero (tupleOf i j .A) (not_isClique4_tupleOf hij hadj .A)
  have hz2 := hF.nonclique_zero (tupleOf j i .A) (not_isClique4_tupleOf hij.symm (by rw [G.symm]; exact hadj) .A)
  rw [sumList_add, sumList_const] at hz1 hz2
  let f := fun g => r.add (Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A))))
                          (Q (pair1 (Perm4.act4 g (tupleOf j i .A))) (pair2 (Perm4.act4 g (tupleOf j i .A))))
  have hsum : r.add (sumList r H f) (r.add (nsmulR r H.length c) (nsmulR r H.length c)) = r.zero := by
    rw [show sumList r H f = _ from sumList_add r H _ _]
    have h12' : r.add
        (r.add (sumList r H (fun g => Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A)))))
               (nsmulR r H.length c))
        (r.add (sumList r H (fun g => Q (pair1 (Perm4.act4 g (tupleOf j i .A))) (pair2 (Perm4.act4 g (tupleOf j i .A)))))
               (nsmulR r H.length c)) = r.zero := by rw [hz1, hz2, r.zero_add]
    calc _ = r.add (r.add (sumList r H (fun g => Q (pair1 (Perm4.act4 g (tupleOf i j .A))) (pair2 (Perm4.act4 g (tupleOf i j .A)))))
                          (nsmulR r H.length c))
                   (r.add (sumList r H (fun g => Q (pair1 (Perm4.act4 g (tupleOf j i .A))) (pair2 (Perm4.act4 g (tupleOf j i .A)))))
                          (nsmulR r H.length c)) := by
              rw [r.add_assoc, r.add_assoc]
              congr 1
              rw [← r.add_assoc (nsmulR r H.length c) _ _,
                  r.add_comm (nsmulR r H.length c) (sumList r H _),
                  r.add_assoc]
      _ = r.zero := h12'
  let hA := H.filter (fun g => actPart g .A == .A)
  let hB := H.filter (fun g => actPart g .A == .B)
  have ⟨_, hcnt_le⟩ := b2_count_diag_ge_off hH hSub
  have hpart : ∀ g ∈ H, actPart g .A = .A ∨ actPart g .A = .B := fun g hg => by
    have hgs4 := hH.mem_s4 g hg
    have hC := (mem_B2_iff g hgs4).mp (hSub g hg)
    have : ∀ s : S3Elem, s3Act s .C = .C → s3Act s .A = .A ∨ s3Act s .A = .B := by intro s; cases s <;> decide
    have := this (projS3 g) (by rwa [← actPart_eq_s3Act g hgs4 .C])
    simpa only [← actPart_eq_s3Act g hgs4 .A] using this
  have hfilter_not : hB = H.filter (fun g => !(actPart g .A == .A)) :=
    List.filter_congr fun g hg => by cases hpart g hg with | inl h => simp [h] | inr h => simp [h]
  let D := r.add (Q (i, j) (i, j)) (Q (j, i) (j, i))
  let O := r.add (Q (i, j) (j, i)) (Q (j, i) (i, j))
  have hf_eq : sumList r H f = r.add (nsmulR r hA.length D) (nsmulR r hB.length O) := by
    rw [sumList_filter_split r H (fun g => actPart g .A == .A) f, ← hfilter_not]
    have eA : sumList r hA f = nsmulR r hA.length D := by
      rw [← sumList_const]
      exact sumList_congr r hA f (fun _ => D) fun g hg =>
        (entry_pair_sum_B2 r Q i j g (hSub g (List.mem_filter.mp hg).1)).1 (eq_of_beq (List.mem_filter.mp hg).2)
    have eB : sumList r hB f = nsmulR r hB.length O := by
      rw [← sumList_const]
      exact sumList_congr r hB f (fun _ => O) fun g hg =>
        (entry_pair_sum_B2 r Q i j g (hSub g (List.mem_filter.mp hg).1)).2 (eq_of_beq (List.mem_filter.mp hg).2)
    rw [eA, eB]
  have hD_nn := add_nonnegR r _ _ (psd_diag_nonneg r hF.psd (i, j)) (psd_diag_nonneg r hF.psd (j, i))
  have hDO_nn : r.le r.zero (r.add D O) := by
    have hpair : quadForm2 r Q (twoVec r r.one (i, j) r.one (j, i)) = r.add D O := by
      rw [quadForm2_twoVec r Q r.one r.one (i, j) (j, i) (fun h => hij (Prod.mk.inj h).1)]
      simp only [r.one_mul, mul_oneR r, D, O, r.add_assoc]
      congr 1
      rw [← r.add_assoc (Q (i, j) (j, i)) (Q (j, i) (i, j)) (Q (j, i) (j, i)),
          r.add_comm (r.add (Q (i, j) (j, i)) (Q (j, i) (i, j))) (Q (j, i) (j, i))]
    rw [← hpair]; exact hF.psd _
  have hQ_nn : r.le r.zero (sumList r H f) := by
    rw [hf_eq]
    have hrewrite : r.add (nsmulR r hA.length D) (nsmulR r hB.length O) =
        r.add (nsmulR r (hA.length - hB.length) D) (nsmulR r hB.length (r.add D O)) := by
      have hlen_eq : hA.length = (hA.length - hB.length) + hB.length := (Nat.sub_add_cancel hcnt_le).symm
      calc r.add (nsmulR r hA.length D) (nsmulR r hB.length O)
          = r.add (nsmulR r ((hA.length - hB.length) + hB.length) D) (nsmulR r hB.length O) := by
              rw [← hlen_eq]
        _ = r.add (r.add (nsmulR r (hA.length - hB.length) D) (nsmulR r hB.length D)) (nsmulR r hB.length O) := by
              rw [nsmulR_add_left r]
        _ = r.add (nsmulR r (hA.length - hB.length) D) (r.add (nsmulR r hB.length D) (nsmulR r hB.length O)) :=
              r.add_assoc _ _ _
        _ = r.add (nsmulR r (hA.length - hB.length) D) (nsmulR r hB.length (r.add D O)) := by
              rw [← nsmulR_add r hB.length D O]
    rw [hrewrite]
    exact add_nonnegR r _ _ (nsmulR_nonneg r _ D hD_nn) (nsmulR_nonneg r _ _ hDO_nn)
  have hc_nn1 := nsmulR_nonneg r H.length c hF.c_nonneg
  have ⟨_, hccz⟩ := eq_zero_pair_of_nonneg r hQ_nn (add_nonnegR r _ _ hc_nn1 hc_nn1) hsum
  have ⟨hcz, _⟩ := eq_zero_pair_of_nonneg r hc_nn1 hc_nn1 hccz
  exact nsmulD_eq_zero_of_nonneg d (List.length_pos_of_mem hH.mem_id) hF.c_nonneg hcz

theorem j4_rigid_forces_c_zero {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R}
    (hH : IsSubgroup4 H) (hrigid : isRigid H)
    (hNC : NonComplete G) (hF : J4Feas d.toOrdCommRing H G Q c) : c = d.zero := by
  cases hrigid with
  | inl hB2 => exact j4_rigid_of_subset_B2 d hH hB2 hNC hF
  | inr hA  => exact j4_rigid_of_subset_StabA d hH hA hNC hF

/-! ## Section 5: Universal Exact `Kbar_2` Witness (`¬ isRigid H → c_max = 1/8`) -/

def Kbar2 : SimpleGraph 2 where
  adj := fun _ _ => false; symm := fun _ _ => rfl; irrefl := fun _ => rfl

theorem Kbar2_nonComplete : NonComplete Kbar2 := ⟨0, 1, by decide, rfl⟩

def Q8 (p q : Fin 2 × Fin 2) : Int :=
  match p, q with
  | (0, 0), (0, 0) => 7  | (1, 1), (1, 1) => 7
  | (0, 0), (1, 1) => -5 | (1, 1), (0, 0) => -5
  | (0, 1), (0, 1) => 3  | (1, 0), (1, 0) => 3
  | _, _           => -1

def w1 : Fin 2 × Fin 2 → Int | (0, 0) => 1 | (1, 1) => -1 | _ => 0
def w2 : Fin 2 × Fin 2 → Int | (0, 1) => 1 | (1, 0) => -1 | _ => 0
def w3 : Fin 2 × Fin 2 → Int | (0, 0) => 1 | (1, 1) => 1  | _ => -1

theorem Q8_symm (p q : Fin 2 × Fin 2) : Q8 p q = Q8 q p := by
  have h : (allPairs 2).all (fun a => (allPairs 2).all fun b => Q8 a b == Q8 b a) = true := by decide
  exact eq_of_beq (list_all_iff.mp (list_all_iff.mp h p (mem_allPairs p)) q (mem_allPairs q))

theorem Q8_gram_eq (p q : Fin 2 × Fin 2) :
    Q8 p q = 6 * (w1 p * w1 q) + 2 * (w2 p * w2 q) + (w3 p * w3 q) := by
  have h : (allPairs 2).all (fun a => (allPairs 2).all fun b =>
      Q8 a b == 6 * (w1 a * w1 b) + 2 * (w2 a * w2 b) + (w3 a * w3 b)) = true := by decide
  exact eq_of_beq (list_all_iff.mp (list_all_iff.mp h p (mem_allPairs p)) q (mem_allPairs q))

def Q8R {R : Type} (r : OrdCommRing R) (p q : Fin 2 × Fin 2) : R := ofIntR r (Q8 p q)

theorem rank1_quadForm_eq_sq {R : Type} (r : OrdCommRing R) {n : Nat}
    (w v : Fin n × Fin n → R) :
    quadForm2 r (fun p q => r.mul (w p) (w q)) v =
      let s := sumList r (allPairs n) (fun p => r.mul (v p) (w p))
      r.mul s s := by
  let s := sumList r (allPairs n) (fun p => r.mul (v p) (w p))
  show sumList r (allPairs n) (fun p => sumList r (allPairs n) (fun q => r.mul (v p) (r.mul (r.mul (w p) (w q)) (v q)))) =
       r.mul s s
  have hinner : ∀ p,
      sumList r (allPairs n) (fun q => r.mul (v p) (r.mul (r.mul (w p) (w q)) (v q))) =
      r.mul (r.mul (v p) (w p)) s := fun p => by
    rw [show r.mul (r.mul (v p) (w p)) s = sumList r (allPairs n) (fun q => r.mul (r.mul (v p) (w p)) (r.mul (v q) (w q)))
          from sumList_mul_left r (allPairs n) _ _]
    refine sumList_congr r (allPairs n) _ _ fun q _ => ?_
    calc r.mul (v p) (r.mul (r.mul (w p) (w q)) (v q))
        = r.mul (v p) (r.mul (w p) (r.mul (w q) (v q))) := by rw [r.mul_assoc (w p)]
      _ = r.mul (r.mul (v p) (w p)) (r.mul (w q) (v q)) := (r.mul_assoc _ _ _).symm
      _ = r.mul (r.mul (v p) (w p)) (r.mul (v q) (w q)) := by rw [r.mul_comm (w q) (v q)]
  rw [sumList_congr r (allPairs n) _ _ (fun p _ => hinner p), ← sumList_mul_right]

theorem Q8R_psd {R : Type} (d : OrdCommDomain R) : IsPSD2 d.toOrdCommRing (Q8R d.toOrdCommRing) := by
  intro v
  let r := d.toOrdCommRing
  let w1R := fun p => ofIntR r (w1 p)
  let w2R := fun p => ofIntR r (w2 p)
  let w3R := fun p => ofIntR r (w3 p)
  have hQ8 : ∀ p q, Q8R r p q =
      r.add (r.mul (ofNatR r 6) (r.mul (w1R p) (w1R q)))
            (r.add (r.mul (ofNatR r 2) (r.mul (w2R p) (w2R q))) (r.mul (w3R p) (w3R q))) := by
    intro p q
    simp only [Q8R, Q8_gram_eq p q, ofIntR_add r, ofIntR_mul r, w1R, w2R, w3R, r.add_assoc]
    rfl
  have hpull : ∀ (k : R) (w : Fin 2 × Fin 2 → R),
      sumList r (allPairs 2) (fun p => sumList r (allPairs 2) (fun q => r.mul (v p) (r.mul (r.mul k (r.mul (w p) (w q))) (v q)))) =
      r.mul k (quadForm2 r (fun p q => r.mul (w p) (w q)) v) := by
    intro k w
    unfold quadForm2
    rw [sumList_mul_left]
    refine sumList_congr r _ _ _ fun p _ => ?_
    rw [sumList_mul_left]
    refine sumList_congr r _ _ _ fun q _ => ?_
    calc r.mul (v p) (r.mul (r.mul k (r.mul (w p) (w q))) (v q))
        = r.mul (v p) (r.mul k (r.mul (r.mul (w p) (w q)) (v q))) := by rw [r.mul_assoc k]
      _ = r.mul k (r.mul (v p) (r.mul (r.mul (w p) (w q)) (v q))) := by
            rw [← r.mul_assoc (v p) k, r.mul_comm (v p) k, r.mul_assoc]
  have hsplit : quadForm2 r (Q8R r) v =
      r.add (r.mul (ofNatR r 6) (quadForm2 r (fun p q => r.mul (w1R p) (w1R q)) v))
        (r.add (r.mul (ofNatR r 2) (quadForm2 r (fun p q => r.mul (w2R p) (w2R q)) v))
               (quadForm2 r (fun p q => r.mul (w3R p) (w3R q)) v)) := by
    unfold quadForm2
    have hstep : ∀ p,
        sumList r (allPairs 2) (fun q => r.mul (v p) (r.mul (Q8R r p q) (v q))) =
        r.add (sumList r (allPairs 2) (fun q => r.mul (v p) (r.mul (r.mul (ofNatR r 6) (r.mul (w1R p) (w1R q))) (v q))))
          (r.add (sumList r (allPairs 2) (fun q => r.mul (v p) (r.mul (r.mul (ofNatR r 2) (r.mul (w2R p) (w2R q))) (v q))))
                 (sumList r (allPairs 2) (fun q => r.mul (v p) (r.mul (r.mul (w3R p) (w3R q)) (v q))))) := fun p => by
      simp only [hQ8, right_distribR r, r.left_distrib, sumList_add]
    rw [sumList_congr r _ _ _ (fun p _ => hstep p), sumList_add, hpull (ofNatR r 6) w1R]
    congr 1
    rw [sumList_add, hpull (ofNatR r 2) w2R]
    rfl
  rw [hsplit, rank1_quadForm_eq_sq r w1R v, rank1_quadForm_eq_sq r w2R v, rank1_quadForm_eq_sq r w3R v,
      ofNatR_mul r, ofNatR_mul r]
  exact add_nonnegR r _ _ (nsmulR_nonneg r 6 _ (sq_nonnegD d _))
    (add_nonnegR r _ _ (nsmulR_nonneg r 2 _ (sq_nonnegD d _)) (sq_nonnegD d _))

def T8 (p q : Fin 2 × Fin 2) : Int := Q8 p q + 1
def T8Tuple (t : Fin 4 → Fin 2) : Int := T8 (pair1 t) (pair2 t)
def partWeight : PairPart → Int | .A => 4 | .B => 0 | .C => -4

theorem T8Tuple_31_zero (t : Fin 4 → Fin 2)
    (h : (t 0 = t 1 ∧ t 1 = t 2 ∧ t 2 ≠ t 3) ∨ (t 0 = t 1 ∧ t 1 = t 3 ∧ t 3 ≠ t 2) ∨
         (t 0 = t 2 ∧ t 2 = t 3 ∧ t 3 ≠ t 1) ∨ (t 1 = t 2 ∧ t 2 = t 3 ∧ t 3 ≠ t 0)) :
    T8Tuple t = 0 := by
  have hcheck : ∀ (a b c d : Fin 2),
      ((a = b ∧ b = c ∧ c ≠ d) ∨ (a = b ∧ b = d ∧ d ≠ c) ∨
       (a = c ∧ c = d ∧ d ≠ b) ∨ (b = c ∧ c = d ∧ d ≠ a)) →
      T8 (a, b) (c, d) = 0 := by decide
  exact hcheck (t 0) (t 1) (t 2) (t 3) h

theorem sum_partWeight_eq_zero {H : List Perm4} (hH : IsSubgroup4 H)
    (hnonrigid : ∃ g₀ ∈ H, actPart g₀ .A = .C) (pt : PairPart) :
    sumList intDomain.toOrdCommRing H (fun g => partWeight (actPart g pt)) = 0 := by
  rcases hnonrigid with ⟨g₀, hg₀, hg₀AC⟩
  have hg₀s4 := hH.mem_s4 g₀ hg₀
  let r := intDomain.toOrdCommRing
  let cnt (target : PairPart) : Nat := (H.filter (fun g => actPart g pt == target)).length
  have hsplit : ∀ xs : List Perm4,
      sumList r xs (fun g => partWeight (actPart g pt)) =
      4 * ((xs.filter (fun g => actPart g pt == .A)).length : Int) -
      4 * ((xs.filter (fun g => actPart g pt == .C)).length : Int) := by
    intro xs; induction xs with
    | nil => simp [sumList, r, intDomain]
    | cons x rest ih =>
      cases hx : actPart x pt <;>
        simp only [sumList, List.filter_cons, hx, partWeight, r, intDomain, reduceCtorEq, beq_self_eq_true,
                   beq_iff_eq, ↓reduceIte, Bool.false_eq_true, List.length_cons] <;>
        (change _ + sumList r rest (fun g => partWeight (actPart g pt)) = _; rw [ih]; omega)
  rw [hsplit H]
  have hcnt_eq : ∀ s t : PairPart, (∃ u ∈ H, actPart u s = t) → cnt s = cnt t := by
    intro s t ⟨u, hu, hust⟩
    have hus4 := hH.mem_s4 u hu
    have hle : ∀ a b : PairPart, (∃ w ∈ H, actPart w a = b) → cnt a ≤ cnt b := by
      intro a b ⟨w, hw, hwab⟩
      have hws4 := hH.mem_s4 w hw
      let fA := H.filter (fun g => actPart g pt == a)
      let fB := H.filter (fun g => actPart g pt == b)
      let m := fA.map (fun g => Perm4.comp g w)
      have hndm : m.Nodup := nodup_map_of_inj (hH.nodup.filter _) fun g₁ _ g₂ _ heq => by
        have h := congrArg (fun x => Perm4.comp x (Perm4.inv w)) heq
        change Perm4.comp (Perm4.comp g₁ w) (Perm4.inv w) = Perm4.comp (Perm4.comp g₂ w) (Perm4.inv w) at h
        rw [Perm4.comp_assoc, Perm4.comp_assoc, Perm4.comp_inv_mem w hws4, Perm4.comp_id, Perm4.comp_id] at h
        exact h
      have hsub : ∀ x ∈ m, x ∈ fB := fun x hx => by
        rcases List.mem_map.mp hx with ⟨g, hg, rfl⟩
        have hgH := (List.mem_filter.mp hg).1
        have hga : actPart g pt = a := eq_of_beq (List.mem_filter.mp hg).2
        refine List.mem_filter.mpr ⟨hH.mul_closed g hgH w hw, ?_⟩
        rw [actPart_comp g (hH.mem_s4 g hgH) w hws4 pt, hga, hwab]; simp
      have hl := length_le_of_nodup_subset hndm hsub
      simpa [m, fA, fB, cnt] using hl
    have hinv_st : actPart (Perm4.inv u) t = s := by
      have := actPart_inv_cancel u hus4 s; rwa [hust] at this
    exact Nat.le_antisymm (hle s t ⟨u, hu, hust⟩) (hle t s ⟨Perm4.inv u, hH.inv_closed u hu, hinv_st⟩)
  have hAC_of_g0 : projS3 g₀ = .tAC ∨ projS3 g₀ = .cACB := by
    have : ∀ s : S3Elem, s3Act s .A = .C → s = .tAC ∨ s = .cACB := by intro s; cases s <;> decide
    exact this (projS3 g₀) (by rwa [← actPart_eq_s3Act g₀ hg₀s4 .A])
  cases hAC_of_g0 with
  | inl _ =>
    have heq := hcnt_eq .A .C ⟨g₀, hg₀, hg₀AC⟩
    change 4 * (cnt .A : Int) - 4 * (cnt .C : Int) = 0; rw [heq]; omega
  | inr hcACB =>
    have hg₀CB : actPart g₀ .C = .B := by rw [actPart_eq_s3Act g₀ hg₀s4 .C, hcACB]; rfl
    have hg2CA : actPart (Perm4.comp g₀ g₀) .C = .A := by
      rw [actPart_comp g₀ hg₀s4 g₀ hg₀s4 .C, hg₀CB, actPart_eq_s3Act g₀ hg₀s4 .B, hcACB]; rfl
    have heq := hcnt_eq .C .A ⟨Perm4.comp g₀ g₀, hH.mul_closed g₀ hg₀ g₀ hg₀, hg2CA⟩
    change 4 * (cnt .A : Int) - 4 * (cnt .C : Int) = 0; rw [heq]; omega

private def is31Bool (a b c d : Fin 2) : Bool :=
  (a == b && b == c && c != d) || (a == b && b == d && d != c) ||
  (a == c && c == d && d != b) || (b == c && c == d && d != a)

private def allFin2 : List (Fin 2) := [0, 1]

private theorem check_31_pres :
    Perm4.s4List.all (fun p =>
      allFin2.all fun x0 => allFin2.all fun x1 => allFin2.all fun x2 => allFin2.all fun x3 =>
        let t : Fin 4 → Fin 2 := fun | 0 => x0 | 1 => x1 | 2 => x2 | 3 => x3
        let u := Perm4.act4 p t
        !(is31Bool x0 x1 x2 x3) || is31Bool (u 0) (u 1) (u 2) (u 3)) = true := by decide

private theorem check_22_T8 :
    Perm4.s4List.all (fun p =>
      PairPart.all.all fun u => [false, true].all fun fl =>
        T8Tuple (Perm4.act4 p (fun k => if fl then (if canonTuple u k = 0 then 1 else 0) else canonTuple u k)) ==
        partWeight (actPart p u)) = true := by decide

theorem kbar2_nonclique_T8_zero {H : List Perm4} (hH : IsSubgroup4 H)
    (hnonrigid : ¬ isRigid H) (t : Fin 4 → Fin 2) (hnc : ¬ isClique4 Kbar2 t) :
    sumList intDomain.toOrdCommRing H (fun g => T8Tuple (Perm4.act4 g t)) = 0 := by
  have hAC : ∃ g₀ ∈ H, actPart g₀ .A = .C := by
    by_cases h : ∃ g₀ ∈ H, actPart g₀ .A = .C
    · exact h
    · exact absurd ((isRigid_iff_no_AC hH).mpr h) hnonrigid
  let a := t 0; let b := t 1; let c := t 2; let d := t 3
  have hteq : t = fun | 0 => a | 1 => b | 2 => c | 3 => d := funext (fin4_elim rfl rfl rfl rfl)
  have hnotconst : ¬ (a = b ∧ b = c ∧ c = d) := by
    intro ⟨h1, h2, h3⟩; apply hnc; intro x y; left
    have hconst : ∀ z : Fin 4, t z = a := fin4_elim rfl h1.symm (h2.symm.trans h1.symm) (h3.symm.trans (h2.symm.trans h1.symm))
    rw [hconst x, hconst y]
  have hcase :
      is31Bool a b c d = true ∨
      ∃ pt : PairPart, ∃ flip : Bool,
        t = fun k => if flip then (if canonTuple pt k = 0 then 1 else 0) else canonTuple pt k := by
    have hall : ∀ x0 x1 x2 x3 : Fin 2, ¬ (x0 = x1 ∧ x1 = x2 ∧ x2 = x3) →
        is31Bool x0 x1 x2 x3 = true ∨
        ∃ pt : PairPart, ∃ flip : Bool,
          (fun | 0 => x0 | 1 => x1 | 2 => x2 | 3 => x3 : Fin 4 → Fin 2) =
          (fun k => if flip then (if canonTuple pt k = 0 then 1 else 0) else canonTuple pt k) := by
      intro x0 x1 x2 x3 hnc'
      revert x0 x1 x2 x3 hnc'
      refine fin2_elim ?_ ?_ <;> refine fin2_elim ?_ ?_ <;> refine fin2_elim ?_ ?_ <;> refine fin2_elim ?_ ?_ <;> intro hnc'
      · exact absurd ⟨rfl, rfl, rfl⟩ hnc'
      · left; decide
      · left; decide
      · right; exact ⟨.C, false, funext (fin4_elim rfl rfl rfl rfl)⟩
      · left; decide
      · right; exact ⟨.A, false, funext (fin4_elim rfl rfl rfl rfl)⟩
      · right; exact ⟨.B, false, funext (fin4_elim rfl rfl rfl rfl)⟩
      · left; decide
      · left; decide
      · right; exact ⟨.B, true, funext (fin4_elim rfl rfl rfl rfl)⟩
      · right; exact ⟨.A, true, funext (fin4_elim rfl rfl rfl rfl)⟩
      · left; decide
      · right; exact ⟨.C, true, funext (fin4_elim rfl rfl rfl rfl)⟩
      · left; decide
      · left; decide
      · exact absurd ⟨rfl, rfl, rfl⟩ hnc'
    cases hall a b c d hnotconst with
    | inl h => exact Or.inl h
    | inr hpair =>
      rcases hpair with ⟨pt, fl, h⟩
      exact Or.inr ⟨pt, fl, hteq.trans h⟩
  cases hcase with
  | inl h31 =>
    refine sumList_eq_zero intDomain.toOrdCommRing H _ fun g hg => ?_
    have hmem2 : ∀ x : Fin 2, x ∈ allFin2 := fin2_elim (by simp [allFin2]) (by simp [allFin2])
    have hb := list_all_iff.mp (list_all_iff.mp (list_all_iff.mp (list_all_iff.mp
      (list_all_iff.mp check_31_pres g (hH.mem_s4 g hg)) a (hmem2 a)) b (hmem2 b)) c (hmem2 c)) d (hmem2 d)
    have h31u : is31Bool (Perm4.act4 g t 0) (Perm4.act4 g t 1) (Perm4.act4 g t 2) (Perm4.act4 g t 3) = true := by
      have : is31Bool (Perm4.act4 g (fun | 0 => a | 1 => b | 2 => c | 3 => d) 0)
                      (Perm4.act4 g (fun | 0 => a | 1 => b | 2 => c | 3 => d) 1)
                      (Perm4.act4 g (fun | 0 => a | 1 => b | 2 => c | 3 => d) 2)
                      (Perm4.act4 g (fun | 0 => a | 1 => b | 2 => c | 3 => d) 3) = true := by
        simpa [h31] using hb
      rwa [← hteq] at this
    apply T8Tuple_31_zero
    have hdec : ∀ x0 x1 x2 x3 : Fin 2, is31Bool x0 x1 x2 x3 = true →
        (x0 = x1 ∧ x1 = x2 ∧ x2 ≠ x3) ∨ (x0 = x1 ∧ x1 = x3 ∧ x3 ≠ x2) ∨
        (x0 = x2 ∧ x2 = x3 ∧ x3 ≠ x1) ∨ (x1 = x2 ∧ x2 = x3 ∧ x3 ≠ x0) := by decide
    exact hdec _ _ _ _ h31u
  | inr hpair =>
    rcases hpair with ⟨pt, flip, ht_eq⟩
    have hcongr : sumList intDomain.toOrdCommRing H (fun g => T8Tuple (Perm4.act4 g t)) =
        sumList intDomain.toOrdCommRing H (fun g => partWeight (actPart g pt)) := by
      refine sumList_congr intDomain.toOrdCommRing H _ _ fun g hg => ?_
      have hpt : pt ∈ PairPart.all := by cases pt <;> simp [PairPart.all]
      have hfl : flip ∈ [false, true] := by cases flip <;> simp
      have heq := eq_of_beq (list_all_iff.mp (list_all_iff.mp (list_all_iff.mp
        check_22_T8 g (hH.mem_s4 g hg)) pt hpt) flip hfl)
      rw [ht_eq]; exact heq
    rw [hcongr]
    exact sum_partWeight_eq_zero hH hAC pt

theorem kbar2_universal_witness {R : Type} (d : OrdCommDomain R)
    (inv8 : R) (hinv8_nn : d.le d.zero inv8)
    (hinv8 : d.mul (ofNatR d.toOrdCommRing 8) inv8 = d.one)
    {H : List Perm4} (hH : IsSubgroup4 H) (hnonrigid : ¬ isRigid H) :
    J4Feas d.toOrdCommRing H Kbar2 (fun p q => d.mul inv8 (Q8R d.toOrdCommRing p q)) inv8 ∧
    inv8 ≠ d.zero := by
  let r := d.toOrdCommRing
  have hne : inv8 ≠ d.zero := fun hz => by rw [hz, mul_zeroR r] at hinv8; exact d.zero_ne_one hinv8
  refine ⟨⟨?_, hinv8_nn, ?_, ?_⟩, hne⟩
  · intro v
    have hqeq : quadForm2 r (fun p q => r.mul inv8 (Q8R r p q)) v =
        r.mul inv8 (quadForm2 r (Q8R r) v) := by
      unfold quadForm2; rw [sumList_mul_left]
      refine sumList_congr r _ _ _ fun p _ => ?_
      rw [sumList_mul_left]
      refine sumList_congr r _ _ _ fun q _ => ?_
      change r.mul (v p) (r.mul (r.mul inv8 (Q8R r p q)) (v q)) =
             r.mul inv8 (r.mul (v p) (r.mul (Q8R r p q) (v q)))
      rw [r.mul_assoc inv8, ← r.mul_assoc (v p) inv8, r.mul_comm (v p) inv8, r.mul_assoc]
    rw [hqeq]; exact r.mul_nonneg inv8 _ hinv8_nn (Q8R_psd d v)
  · intro i
    have hQ : Q8 (i, i) (i, i) = 7 := fin2_elim (P := fun k => Q8 (k, k) (k, k) = 7) rfl rfl i
    simp only [Q8R, hQ]
    calc r.add (r.mul inv8 (ofIntR r 7)) inv8
        = r.mul (r.add (ofNatR r 7) r.one) inv8 := by
            rw [r.mul_comm inv8, right_distribR r, r.one_mul]; rfl
      _ = r.mul (ofNatR r 8) inv8 := by
            congr 1; show r.add (ofNatR r 7) r.one = ofNatR r 8
            rw [r.add_comm]; rfl
      _ = r.one := hinv8
  · intro t hnc
    have hfac : sumList r H (fun g => r.add (r.mul inv8 (Q8R r (pair1 (Perm4.act4 g t)) (pair2 (Perm4.act4 g t)))) inv8) =
        r.mul inv8 (ofIntR r (sumList intDomain.toOrdCommRing H (fun g => T8Tuple (Perm4.act4 g t)))) := by
      have hterm : ∀ g, r.add (r.mul inv8 (Q8R r (pair1 (Perm4.act4 g t)) (pair2 (Perm4.act4 g t)))) inv8 =
          r.mul inv8 (ofIntR r (T8Tuple (Perm4.act4 g t))) := fun g => by
        simp only [T8Tuple, T8, Q8R, ofIntR_add r, ofIntR_one r, r.left_distrib, mul_oneR r]
      rw [sumList_congr r H _ _ (fun g _ => hterm g), ← sumList_mul_left]
      congr 1
      have hmap : ∀ xs : List Perm4,
          sumList r xs (fun g => ofIntR r (T8Tuple (Perm4.act4 g t))) =
          ofIntR r (sumList intDomain.toOrdCommRing xs (fun g => T8Tuple (Perm4.act4 g t))) := by
        intro xs; induction xs with
        | nil => rfl
        | cons x rest ih =>
          change r.add (ofIntR r (T8Tuple (Perm4.act4 x t))) (sumList r rest (fun g => ofIntR r (T8Tuple (Perm4.act4 g t)))) =
                 ofIntR r (T8Tuple (Perm4.act4 x t) + sumList intDomain.toOrdCommRing rest (fun g => T8Tuple (Perm4.act4 g t)))
          rw [ofIntR_add r, ih]
      exact hmap H
    rw [hfac, kbar2_nonclique_T8_zero hH hnonrigid t hnc, ofIntR_zero r, mul_zeroR r]

theorem kbar2_c_le_one_eighth {R : Type} (d : OrdCommDomain R)
    {H : List Perm4} (hH : IsSubgroup4 H)
    {Q : (Fin 2 × Fin 2) → (Fin 2 × Fin 2) → R} {c : R}
    (hF : J4Feas d.toOrdCommRing H Kbar2 Q c) :
    d.le (nsmulR d.toOrdCommRing 8 c) d.one := by
  let r := d.toOrdCommRing
  let T (t : Fin 4 → Fin 2) : R := r.add (Q (pair1 t) (pair2 t)) c
  let mk4 (p q : Fin 2 × Fin 2) : Fin 4 → Fin 2 := fun | 0 => p.1 | 1 => p.2 | 2 => q.1 | 3 => q.2
  let allT : List (Fin 4 → Fin 2) := (allPairs 2).flatMap fun p => (allPairs 2).map (mk4 p)
  have hQ1 : r.le r.zero (quadForm2 r Q (fun _ => r.one)) := hF.psd (fun _ => r.one)
  have htot_eq : sumList r allT T = r.add (quadForm2 r Q (fun _ => r.one)) (nsmulR r 16 c) := by
    have hsplit : ∀ xs : List (Fin 2 × Fin 2),
        sumList r (xs.flatMap fun p => (allPairs 2).map (mk4 p)) T =
        sumList r xs fun p => sumList r (allPairs 2) fun q => r.add (Q p q) c := fun xs => by
      induction xs with
      | nil => rfl
      | cons p rest ih =>
        simp only [List.flatMap_cons, sumList_append, sumList_map, sumList]
        exact congrArg (r.add _) ih
    rw [show sumList r allT T = _ from hsplit (allPairs 2)]
    simp only [sumList_add, sumList_const]
    have hlen4 : (allPairs 2).length = 4 := rfl
    rw [hlen4]; unfold quadForm2
    have hqsimp : sumList r (allPairs 2) (fun p => sumList r (allPairs 2) (fun q => r.mul r.one (r.mul (Q p q) r.one))) =
                  sumList r (allPairs 2) (fun p => sumList r (allPairs 2) (fun q => Q p q)) := by
      simp only [r.one_mul, mul_oneR r]
    rw [hqsimp]; congr 1
    simp only [nsmulR, add_zeroR r, r.add_assoc]
  have hnd : allT.Nodup := by
    have haux : ∀ xs : List (Fin 2 × Fin 2), xs.Nodup →
        (xs.flatMap fun p => (allPairs 2).map (mk4 p)).Nodup := fun xs hxs => by
      induction xs with
      | nil => exact List.nodup_nil
      | cons p rest ih =>
        have ⟨hpn, hrest⟩ := List.nodup_cons.mp hxs
        refine nodup_of_append
          (nodup_map_of_inj (nodup_allPairs 2) fun q1 _ q2 _ heq =>
            Prod.ext (congrFun heq 2) (congrFun heq 3))
          (ih hrest) ?_
        intro t ht1 ht2
        rcases List.mem_map.mp ht1 with ⟨q1, _, rfl⟩
        rcases List.mem_flatMap.mp ht2 with ⟨p2, hp2, ht2'⟩
        rcases List.mem_map.mp ht2' with ⟨q2, _, h2⟩
        have hp_eq : p2 = p := Prod.ext (congrFun h2 0) (congrFun h2 1)
        exact hpn (hp_eq ▸ hp2)
    exact haux (allPairs 2) (nodup_allPairs 2)
  have hmem_allT : ∀ t : Fin 4 → Fin 2, t ∈ allT := fun t =>
    List.mem_flatMap.mpr ⟨(t 0, t 1), mem_allPairs _, List.mem_map.mpr ⟨(t 2, t 3), mem_allPairs _,
      funext (fin4_elim rfl rfl rfl rfl)⟩⟩
  have hperm_allT : ∀ g ∈ Perm4.s4List, sumList r allT (fun t => T (Perm4.act4 g t)) = sumList r allT T :=
    fun g hg => sumList_perm_bij r allT allT (Perm4.act4 g) hnd hnd
      (fun _ _ => hmem_allT _)
      (fun t _ => ⟨Perm4.act4 (Perm4.inv g) t, hmem_allT _, by
        rw [← Perm4.act4_comp, Perm4.inv_comp_mem g hg, Perm4.act4_id]⟩)
      (fun _ _ _ _ heq => by
        have := congrArg (Perm4.act4 (Perm4.inv g)) heq
        simpa only [← Perm4.act4_comp, Perm4.comp_inv_mem g hg, Perm4.act4_id] using this) T
  have hswap : ∀ xs : List Perm4,
      sumList r allT (fun t => sumList r xs (fun g => T (Perm4.act4 g t))) =
      sumList r xs (fun g => sumList r allT (fun t => T (Perm4.act4 g t))) := fun xs => by
    induction xs with
    | nil => exact sumList_eq_zero r allT _ (fun _ _ => rfl)
    | cons _ _ ih => simp only [sumList, sumList_add, ih]
  have hlhs : sumList r allT (fun t => sumList r H (fun g => T (Perm4.act4 g t))) =
      nsmulR r H.length (r.add r.one r.one) := by
    let z0 : Fin 4 → Fin 2 := fun _ => 0
    let z1 : Fin 4 → Fin 2 := fun _ => 1
    have hz01 : z0 ≠ z1 := fun h => absurd (congrFun h 0) (by decide)
    rw [sumList_pair r allT hnd z0 z1 hz01 (hmem_allT z0) (hmem_allT z1) _
          (fun t _ h0 h1 => hF.nonclique_zero t fun hcl => by
            have h01 := hcl 0 1; have h02 := hcl 0 2; have h03 := hcl 0 3
            simp [Kbar2] at h01 h02 h03
            have hconst_t : ∀ z : Fin 4, t z = t 0 := fin4_elim rfl h01.symm h02.symm h03.symm
            cases hv : t 0 using fin2_elim with
            | h0 => exact h0 (funext fun k => (hconst_t k).trans hv)
            | h1 => exact h1 (funext fun k => (hconst_t k).trans hv))]
    have e0 : sumList r H (fun g => T (Perm4.act4 g z0)) = nsmulR r H.length r.one := by
      rw [← sumList_const]; exact sumList_congr r H _ _ fun _ _ => hF.diag_one 0
    have e1 : sumList r H (fun g => T (Perm4.act4 g z1)) = nsmulR r H.length r.one := by
      rw [← sumList_const]; exact sumList_congr r H _ _ fun _ _ => hF.diag_one 1
    rw [e0, e1, ← nsmulR_add r]
  have hrhs : sumList r allT (fun t => sumList r H (fun g => T (Perm4.act4 g t))) =
      nsmulR r H.length (sumList r allT T) := by
    rw [hswap, sumList_congr r H _ (fun _ => sumList r allT T) (fun g hg => hperm_allT g (hH.mem_s4 g hg)),
        sumList_const]
  have htot_2 : sumList r allT T = r.add r.one r.one := by
    have heq_tot : nsmulR r H.length (sumList r allT T) = nsmulR r H.length (r.add r.one r.one) := by
      rw [← hrhs, hlhs]
    have hsub : nsmulR r H.length (r.add (sumList r allT T) (r.neg (r.add r.one r.one))) = r.zero := by
      rw [nsmulR_add r, nsmulR_neg r, heq_tot, r.add_neg]
    have hz := nsmulD_eq_zero_any d (List.length_pos_of_mem hH.mem_id) hsub
    have h := congrArg (fun x => r.add x (r.add r.one r.one)) hz
    rw [r.add_assoc, neg_addR r, add_zeroR r, r.zero_add] at h
    exact h
  have h16le2 : d.le (nsmulR r 16 c) (r.add r.one r.one) := by
    rw [← htot_2, htot_eq]
    have := add_le_add_rR r r.zero (quadForm2 r Q (fun _ => r.one)) (nsmulR r 16 c) hQ1
    rwa [r.zero_add] at this
  have h2eq : nsmulR r 2 (nsmulR r 8 c) = nsmulR r 16 c := by
    have h := nsmulR_add_left r 8 8 c
    change r.add (nsmulR r 8 c) (r.add (nsmulR r 8 c) r.zero) = nsmulR r 16 c
    rw [add_zeroR r]; exact h.symm
  have h2one : nsmulR r 2 d.one = r.add r.one r.one := by
    change r.add r.one (r.add r.one r.zero) = r.add r.one r.one
    rw [add_zeroR r]
  rw [← h2eq, ← h2one] at h16le2
  exact le_of_nsmulD_le d (by decide : 0 < 2) h16le2

theorem j4_rigidity_iff {R : Type} (d : OrdCommDomain R)
    (inv8 : R) (hinv8_nn : d.le d.zero inv8)
    (hinv8 : d.mul (ofNatR d.toOrdCommRing 8) inv8 = d.one)
    {H : List Perm4} (hH : IsSubgroup4 H) :
    (∀ n (G : SimpleGraph n), NonComplete G →
      ∀ Q c, J4Feas d.toOrdCommRing H G Q c → c = d.zero) ↔ isRigid H := by
  constructor
  · intro hall
    by_cases hr : isRigid H
    · exact hr
    · have ⟨hF, hne⟩ := kbar2_universal_witness d inv8 hinv8_nn hinv8 hH hr
      exact absurd (hall 2 Kbar2 Kbar2_nonComplete _ inv8 hF) hne
  · intro hr _ _ hNC _ _ hF; exact j4_rigid_forces_c_zero d hH hr hNC hF

/-! ## Section 6: Complete Classification of ALL 30 Subgroups of `S_4` -/

structure NamedSubgroup where
  name  : String
  elems : List Perm4
  rigid : Bool
deriving Repr

def allS4Subgroups : List NamedSubgroup := [
  -- Image {e} (5 subgroups, all ⊆ V_4 = B_2 ∩ Stab_A ∩ Stab_B, all rigid)
  ⟨"triv",         [⟨0,1,2,3⟩], true⟩,
  ⟨"V4_a",         [⟨0,1,2,3⟩, ⟨1,0,3,2⟩], true⟩,
  ⟨"V4_b",         [⟨0,1,2,3⟩, ⟨2,3,0,1⟩], true⟩,
  ⟨"V4_c",         [⟨0,1,2,3⟩, ⟨3,2,1,0⟩], true⟩,
  ⟨"V4",           [⟨0,1,2,3⟩, ⟨1,0,3,2⟩, ⟨2,3,0,1⟩, ⟨3,2,1,0⟩], true⟩,
  -- Image ⟨(B,C)⟩ (5 subgroups, all ⊆ Stab_A, all rigid)
  ⟨"swap_13",      [⟨0,1,2,3⟩, ⟨0,3,2,1⟩], true⟩,
  ⟨"swap_02",      [⟨0,1,2,3⟩, ⟨2,1,0,3⟩], true⟩,
  ⟨"cross_V4",     [⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨2,1,0,3⟩, ⟨2,3,0,1⟩], true⟩,
  ⟨"C4_A",         [⟨0,1,2,3⟩, ⟨1,2,3,0⟩, ⟨2,3,0,1⟩, ⟨3,0,1,2⟩], true⟩,
  ⟨"Stab_A",       [⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨1,0,3,2⟩, ⟨1,2,3,0⟩, ⟨2,1,0,3⟩, ⟨2,3,0,1⟩, ⟨3,0,1,2⟩, ⟨3,2,1,0⟩], true⟩,
  -- Image ⟨(A,B)⟩ (5 subgroups, all ⊆ B_2, all rigid)
  ⟨"swap_23_slot", [⟨0,1,2,3⟩, ⟨0,1,3,2⟩], true⟩,
  ⟨"swap_01_slot", [⟨0,1,2,3⟩, ⟨1,0,2,3⟩], true⟩,
  ⟨"S2xS2",        [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨1,0,2,3⟩, ⟨1,0,3,2⟩], true⟩,
  ⟨"C4_C",         [⟨0,1,2,3⟩, ⟨1,0,3,2⟩, ⟨2,3,1,0⟩, ⟨3,2,0,1⟩], true⟩,
  ⟨"B2",           [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨1,0,2,3⟩, ⟨1,0,3,2⟩, ⟨2,3,0,1⟩, ⟨2,3,1,0⟩, ⟨3,2,0,1⟩, ⟨3,2,1,0⟩], true⟩,
  -- Image ⟨(A,C)⟩ (5 subgroups, all ⊆ Stab_B, all non-rigid: c_max(Kbar_2) = 1/8)
  ⟨"swap_23",      [⟨0,1,2,3⟩, ⟨0,2,1,3⟩], false⟩,
  ⟨"swap_03",      [⟨0,1,2,3⟩, ⟨3,1,2,0⟩], false⟩,
  ⟨"V4_B",         [⟨0,1,2,3⟩, ⟨0,2,1,3⟩, ⟨3,1,2,0⟩, ⟨3,2,1,0⟩], false⟩,
  ⟨"C4_B",         [⟨0,1,2,3⟩, ⟨1,3,0,2⟩, ⟨2,0,3,1⟩, ⟨3,2,1,0⟩], false⟩,
  ⟨"Stab_B",       [⟨0,1,2,3⟩, ⟨0,2,1,3⟩, ⟨1,0,3,2⟩, ⟨1,3,0,2⟩, ⟨2,0,3,1⟩, ⟨2,3,0,1⟩, ⟨3,1,2,0⟩, ⟨3,2,1,0⟩], false⟩,
  -- Image A_3 (5 subgroups, all non-rigid: c_max(Kbar_2) = 1/8)
  ⟨"C3_fix0",      [⟨0,1,2,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩], false⟩,
  ⟨"C3_fix3",      [⟨0,1,2,3⟩, ⟨1,2,0,3⟩, ⟨2,0,1,3⟩], false⟩,
  ⟨"C3_fix2",      [⟨0,1,2,3⟩, ⟨1,3,2,0⟩, ⟨3,0,2,1⟩], false⟩,
  ⟨"C3_fix1",      [⟨0,1,2,3⟩, ⟨2,1,3,0⟩, ⟨3,1,0,2⟩], false⟩,
  ⟨"A4",           [⟨0,1,2,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨1,0,3,2⟩, ⟨1,2,0,3⟩, ⟨1,3,2,0⟩, ⟨2,0,1,3⟩, ⟨2,1,3,0⟩, ⟨2,3,0,1⟩, ⟨3,0,2,1⟩, ⟨3,1,0,2⟩, ⟨3,2,1,0⟩], false⟩,
  -- Image S_3 (5 subgroups, all non-rigid: c_max(Kbar_2) = 1/8)
  ⟨"S3_fix0",      [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨0,2,1,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨0,3,2,1⟩], false⟩,
  ⟨"S3_fix1",      [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨2,1,0,3⟩, ⟨2,1,3,0⟩, ⟨3,1,0,2⟩, ⟨3,1,2,0⟩], false⟩,
  ⟨"S3_fix3",      [⟨0,1,2,3⟩, ⟨0,2,1,3⟩, ⟨1,0,2,3⟩, ⟨1,2,0,3⟩, ⟨2,0,1,3⟩, ⟨2,1,0,3⟩], false⟩,
  ⟨"S3_fix2",      [⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨1,0,2,3⟩, ⟨1,3,2,0⟩, ⟨3,0,2,1⟩, ⟨3,1,2,0⟩], false⟩,
  ⟨"S4",           [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨0,2,1,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨0,3,2,1⟩, ⟨1,0,2,3⟩, ⟨1,0,3,2⟩, ⟨1,2,0,3⟩, ⟨1,2,3,0⟩, ⟨1,3,0,2⟩, ⟨1,3,2,0⟩, ⟨2,0,1,3⟩, ⟨2,0,3,1⟩, ⟨2,1,0,3⟩, ⟨2,1,3,0⟩, ⟨2,3,0,1⟩, ⟨2,3,1,0⟩, ⟨3,0,1,2⟩, ⟨3,0,2,1⟩, ⟨3,1,0,2⟩, ⟨3,1,2,0⟩, ⟨3,2,0,1⟩, ⟨3,2,1,0⟩], false⟩
]

theorem allS4Subgroups_length : allS4Subgroups.length = 30 := rfl

theorem allS4Subgroups_valid : ∀ s ∈ allS4Subgroups, IsSubgroup4 s.elems := by
  have hcheck : allS4Subgroups.all (fun s =>
      s.elems.all (fun p => Perm4.s4List.contains p) &&
      s.elems.contains Perm4.id4 &&
      s.elems.all (fun p => s.elems.all fun q => s.elems.contains (Perm4.comp p q)) &&
      s.elems.all (fun p => s.elems.contains (Perm4.inv p))) = true := by decide
  have hnd_all : ∀ s ∈ allS4Subgroups, s.elems.Nodup := by decide
  intro s hs
  have hb := list_all_iff.mp hcheck s hs
  simp only [Bool.and_eq_true] at hb
  rcases hb with ⟨⟨⟨hmem, hid⟩, hmul⟩, hinv⟩
  exact ⟨hnd_all s hs,
    fun p hp => List.contains_iff_mem.mp (list_all_iff.mp hmem p hp),
    List.contains_iff_mem.mp hid,
    fun p hp q hq => List.contains_iff_mem.mp (list_all_iff.mp (list_all_iff.mp hmul p hp) q hq),
    fun p hp => List.contains_iff_mem.mp (list_all_iff.mp hinv p hp)⟩

theorem allS4Subgroups_pairwise_distinct :
    (allS4Subgroups.map (fun s => s.elems)).Nodup := by decide

theorem allS4Subgroups_rigid_label_exact : ∀ s ∈ allS4Subgroups,
    (s.rigid = true ↔ isRigid s.elems) := by
  have hcheck : allS4Subgroups.all (fun s =>
      s.rigid == (s.elems.all (fun g => B2.contains g) || s.elems.all (fun g => StabA.contains g))) = true := by decide
  intro s hs
  have h := eq_of_beq (list_all_iff.mp hcheck s hs)
  rw [h, Bool.or_eq_true, list_all_iff, list_all_iff]
  simp only [isRigid, List.contains_iff_mem]

theorem allS4Subgroups_counts :
    (allS4Subgroups.filter (fun s => s.rigid)).length = 15 ∧
    (allS4Subgroups.filter (fun s => !s.rigid)).length = 15 ∧
    (allS4Subgroups.filter (fun s => s.elems.all (fun p => B2.contains p))).length = 10 ∧
    (allS4Subgroups.filter (fun s => s.elems.all (fun p => StabA.contains p))).length = 10 ∧
    (allS4Subgroups.filter (fun s => s.elems.all (fun p => StabB.contains p))).length = 10 ∧
    (allS4Subgroups.filter (fun s => s.elems.all (fun p => v4List.contains p))).length = 5 := by decide

def fixedPt (p : Perm4) : Fin 4 :=
  if p.p0 = 0 then 0 else if p.p1 = 1 then 1 else if p.p2 = 2 then 2 else 3

def c3Of : Fin 4 → List Perm4
  | 0 => [⟨0,1,2,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩]
  | 1 => [⟨0,1,2,3⟩, ⟨2,1,3,0⟩, ⟨3,1,0,2⟩]
  | 2 => [⟨0,1,2,3⟩, ⟨1,3,2,0⟩, ⟨3,0,2,1⟩]
  | 3 => [⟨0,1,2,3⟩, ⟨1,2,0,3⟩, ⟨2,0,1,3⟩]

def s3Of : Fin 4 → List Perm4
  | 0 => [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨0,2,1,3⟩, ⟨0,2,3,1⟩, ⟨0,3,1,2⟩, ⟨0,3,2,1⟩]
  | 1 => [⟨0,1,2,3⟩, ⟨0,1,3,2⟩, ⟨2,1,0,3⟩, ⟨2,1,3,0⟩, ⟨3,1,0,2⟩, ⟨3,1,2,0⟩]
  | 2 => [⟨0,1,2,3⟩, ⟨0,3,2,1⟩, ⟨1,0,2,3⟩, ⟨1,3,2,0⟩, ⟨3,0,2,1⟩, ⟨3,1,2,0⟩]
  | 3 => [⟨0,1,2,3⟩, ⟨0,2,1,3⟩, ⟨1,0,2,3⟩, ⟨1,2,0,3⟩, ⟨2,0,1,3⟩, ⟨2,1,0,3⟩]

private theorem check_c3_in_all : ∀ k : Fin 4, ∃ s ∈ allS4Subgroups, s.elems = c3Of k := by decide
private theorem check_s3_in_all : ∀ k : Fin 4, ∃ s ∈ allS4Subgroups, s.elems = s3Of k := by decide

private def v1P : Perm4 := ⟨1,0,3,2⟩
private def v2P : Perm4 := ⟨2,3,0,1⟩
private def v3P : Perm4 := ⟨3,2,1,0⟩

private def boolEqSet (xs ys : List Perm4) : Bool :=
  xs.all (fun p => ys.contains p) && ys.all (fun p => xs.contains p)

private def isInAll (L : List Perm4) : Bool :=
  allS4Subgroups.any (fun s => boolEqSet L s.elems)

private theorem isInAll_spec {L : List Perm4} (h : isInAll L = true) :
    ∃ s ∈ allS4Subgroups, ∀ p, p ∈ L ↔ p ∈ s.elems := by
  rcases List.any_eq_true.mp h with ⟨s, hs, hbq⟩
  simp only [boolEqSet, Bool.and_eq_true, list_all_iff, List.contains_iff_mem] at hbq
  exact ⟨s, hs, fun p => ⟨fun hp => hbq.1 p hp, fun hp => hbq.2 p hp⟩⟩

/-- **Completeness helper**: every subgroup `S = K ∪ K·t` with `K ⊆ V_4` and `t ∈ π⁻¹(τ)`
    (for `τ ∈ {tAB, tBC, tAC}`) appears in `allS4Subgroups`! -/
private def v4Subgroups : List (List Perm4) := [
  [Perm4.id4],
  [Perm4.id4, v1P],
  [Perm4.id4, v2P],
  [Perm4.id4, v3P],
  [Perm4.id4, v1P, v2P, v3P]
]

private def isV4SubClosed (K : List Perm4) (p : Perm4) : Bool :=
  K.contains (Perm4.comp p p) &&
  K.all (fun u => K.contains (Perm4.comp p (Perm4.comp u (Perm4.inv p))))

private theorem check_ord2_ext :
    v4Subgroups.all (fun K =>
      Perm4.s4List.all fun p =>
        let τ := projS3 p
        !((τ == .tAB) || (τ == .tBC) || (τ == .tAC)) ||
        !(isV4SubClosed K p) ||
        isInAll (K ++ K.map (fun u => Perm4.comp u p))) = true := by decide

private theorem check_v4_in_all : v4Subgroups.all isInAll = true := by decide

private theorem check_c3_ext :
    Perm4.s4List.all (fun p =>
      !(projS3 p == .cABC) ||
      isInAll [Perm4.id4, p, Perm4.comp p p]) = true := by decide

private theorem check_s3_ext :
    Perm4.s4List.all (fun p =>
      Perm4.s4List.all fun q =>
        !(projS3 p == .cABC && projS3 q == .tAB &&
          (Perm4.comp q (Perm4.comp p (Perm4.inv q)) == Perm4.comp p p)) ||
        isInAll [Perm4.id4, p, Perm4.comp p p, q, Perm4.comp q p, Perm4.comp q (Perm4.comp p p)]) = true := by decide

/-- **Completeness of the 30-subgroup classification**: EVERY valid subgroup `H ≤ S_4`
    coincides as a set with one of the 30 entries in `allS4Subgroups`. -/
theorem all_subgroups_complete (H : List Perm4) (hH : IsSubgroup4 H) :
    ∃ s ∈ allS4Subgroups, sameSet H s.elems := by
  let inH (p : Perm4) : Bool := H.contains p
  have hmem : ∀ p, inH p = true ↔ p ∈ H := fun _ => List.contains_iff_mem
  have hid : inH Perm4.id4 = true := (hmem _).mpr hH.mem_id
  have hmul : ∀ p q, inH p = true → inH q = true → inH (Perm4.comp p q) = true :=
    fun p q hp hq => (hmem _).mpr (hH.mul_closed p ((hmem _).mp hp) q ((hmem _).mp hq))
  have hinv : ∀ p, inH p = true → inH (Perm4.inv p) = true :=
    fun p hp => (hmem _).mpr (hH.inv_closed p ((hmem _).mp hp))
  have hs4 : ∀ p, inH p = true → p ∈ Perm4.s4List := fun p hp => hH.mem_s4 p ((hmem _).mp hp)
  have hV4_mem : ∀ x ∈ v4List, x ∈ Perm4.s4List := by decide
  let K : List Perm4 := v4List.filter inH
  have hK_in_v4Sub : K ∈ v4Subgroups := by
    have h12 : inH v1P = true → inH v2P = true → inH v3P = true := fun h1 h2 => hmul v1P v2P h1 h2
    have h13 : inH v1P = true → inH v3P = true → inH v2P = true := fun h1 h3 => hmul v1P v3P h1 h3
    have h23 : inH v2P = true → inH v3P = true → inH v1P = true := fun h2 h3 => hmul v2P v3P h2 h3
    have hKe : K = Perm4.id4 :: [v1P, v2P, v3P].filter inH := by
      change (Perm4.id4 :: [v1P, v2P, v3P]).filter inH = _
      rw [List.filter_cons, hid]; rfl
    rw [hKe]
    cases b1 : inH v1P <;> cases b2 : inH v2P <;> cases b3 : inH v3P
    · simp [List.filter_cons, b1, b2, b3, v4Subgroups]
    · simp [List.filter_cons, b1, b2, b3, v4Subgroups]
    · simp [List.filter_cons, b1, b2, b3, v4Subgroups]
    · have := h23 b2 b3; rw [b1] at this; cases this
    · simp [List.filter_cons, b1, b2, b3, v4Subgroups]
    · have := h13 b1 b3; rw [b2] at this; cases this
    · have := h12 b1 b2; rw [b3] at this; cases this
    · simp [List.filter_cons, b1, b2, b3, v4Subgroups]
  have hcoset : ∀ p q, inH p = true → inH q = true → projS3 p = projS3 q →
      Perm4.comp q (Perm4.inv p) ∈ K := fun p q hp hq heq => by
    have hcomp := hmul q (Perm4.inv p) hq (hinv p hp)
    refine List.mem_filter.mpr ⟨(mem_v4_iff _ (hs4 _ hcomp)).mpr ?_, hcomp⟩
    rw [projS3_comp q (hs4 q hq) (Perm4.inv p) (Perm4.inv_mem p (hs4 p hp)), projS3_inv p (hs4 p hp), heq]
    cases projS3 q <;> rfl
  let gAB : Bool := H.any (fun p => projS3 p == .tAB)
  let gBC : Bool := H.any (fun p => projS3 p == .tBC)
  let gAC : Bool := H.any (fun p => projS3 p == .tAC)
  let g3  : Bool := H.any (fun p => projS3 p == .cABC)
  have hproj_closed : ∀ p q, inH p = true → inH q = true →
      H.any (fun x => projS3 x == s3Mul (projS3 q) (projS3 p)) = true := fun p q hp hq =>
    List.any_eq_true.mpr ⟨Perm4.comp p q, (hmem _).mp (hmul p q hp hq), by
      rw [projS3_comp p (hs4 p hp) q (hs4 q hq)]; simp⟩
  have hproj_inv : ∀ p, inH p = true →
      H.any (fun x => projS3 x == s3Inv (projS3 p)) = true := fun p hp =>
    List.any_eq_true.mpr ⟨Perm4.inv p, (hmem _).mp (hinv p hp), by
      rw [projS3_inv p (hs4 p hp)]; simp⟩
  have hg3_of_two : (gAB = true ∧ gBC = true) ∨ (gBC = true ∧ gAC = true) ∨ (gAC = true ∧ gAB = true) →
      g3 = true := by
    intro h; rcases h with ⟨ha, hb⟩ | ⟨hb, hc⟩ | ⟨hc, ha⟩
    · rcases List.any_eq_true.mp ha with ⟨p, hp, hpa⟩; rcases List.any_eq_true.mp hb with ⟨q, hq, hqb⟩
      have hpr := hproj_closed q p ((hmem q).mpr hq) ((hmem p).mpr hp)
      rw [eq_of_beq hpa, eq_of_beq hqb] at hpr; exact hpr
    · rcases List.any_eq_true.mp hb with ⟨p, hp, hpb⟩; rcases List.any_eq_true.mp hc with ⟨q, hq, hqc⟩
      have hpr := hproj_closed q p ((hmem q).mpr hq) ((hmem p).mpr hp)
      rw [eq_of_beq hpb, eq_of_beq hqc] at hpr; exact hpr
    · rcases List.any_eq_true.mp hc with ⟨p, hp, hpc⟩; rcases List.any_eq_true.mp ha with ⟨q, hq, hqa⟩
      have hpr := hproj_closed q p ((hmem q).mpr hq) ((hmem p).mpr hp)
      rw [eq_of_beq hpc, eq_of_beq hqa] at hpr; exact hpr
  have hS3_closure : g3 = true → (gAB = true ∨ gBC = true ∨ gAC = true) →
      (gAB = true ∧ gBC = true ∧ gAC = true) := by
    intro hg3 hτ
    rcases List.any_eq_true.mp hg3 with ⟨r, hrH, hrr⟩
    have hr := (hmem r).mpr hrH; have hr3 : projS3 r = .cABC := eq_of_beq hrr
    have hstep : ∀ x, H.any (fun p => projS3 p == x) = true →
        H.any (fun p => projS3 p == s3Mul .cABC x) = true := fun x hx => by
      rcases List.any_eq_true.mp hx with ⟨q, hqH, hqx⟩
      have := hproj_closed q r ((hmem q).mpr hqH) hr; rwa [hr3, eq_of_beq hqx] at this
    rcases hτ with hab | hbc | hac
    · have h1 : gAC = true := hstep .tAB hab
      have h2 : gBC = true := hstep .tAC h1
      exact ⟨hab, h2, h1⟩
    · have h1 : gAB = true := hstep .tBC hbc
      have h2 : gAC = true := hstep .tAB h1
      exact ⟨h1, hbc, h2⟩
    · have h1 : gBC = true := hstep .tAC hac
      have h2 : gAB = true := hstep .tBC h1
      exact ⟨h2, h1, hac⟩
  cases hg3 : g3 with
  | true =>
    rcases List.any_eq_true.mp hg3 with ⟨r, hrH, hrr⟩
    have hr := (hmem r).mpr hrH; have hrs4 := hs4 r hr; have hr3 : projS3 r = .cABC := eq_of_beq hrr
    have hr2 := hmul r r hr hr
    have hr2_proj : projS3 (Perm4.comp r r) = .cACB := by
      rw [projS3_comp r hrs4 r hrs4, hr3]; rfl
    by_cases hk : inH v1P = true ∨ inH v2P = true ∨ inH v3P = true
    · -- `K = V_4` (`A_4` or `S_4`)
      have hconjV : ∀ p ∈ Perm4.s4List, projS3 p = .cABC →
          (Perm4.comp p (Perm4.comp v1P (Perm4.inv p)) = v3P ∧
           Perm4.comp p (Perm4.comp v2P (Perm4.inv p)) = v1P ∧
           Perm4.comp p (Perm4.comp v3P (Perm4.inv p)) = v2P) ∨
          (Perm4.comp p (Perm4.comp v1P (Perm4.inv p)) = v2P ∧
           Perm4.comp p (Perm4.comp v2P (Perm4.inv p)) = v3P ∧
           Perm4.comp p (Perm4.comp v3P (Perm4.inv p)) = v1P) := by decide
      have h1 : ∀ u, inH u = true → inH (Perm4.comp r (Perm4.comp u (Perm4.inv r))) = true :=
        fun u hu => hmul r _ hr (hmul u _ hu (hinv r hr))
      have ⟨hv1, hv2, hv3⟩ : inH v1P = true ∧ inH v2P = true ∧ inH v3P = true := by
        cases hconjV r hrs4 hr3 with
        | inl hcyc =>
          rcases hcyc with ⟨e1, e2, e3⟩
          rcases hk with h | h | h
          · have h3 := e1 ▸ h1 v1P h; exact ⟨h, e3 ▸ h1 v3P h3, h3⟩
          · have h1' := e2 ▸ h1 v2P h; exact ⟨h1', h, e1 ▸ h1 v1P h1'⟩
          · have h2 := e3 ▸ h1 v3P h; exact ⟨e2 ▸ h1 v2P h2, h2, h⟩
        | inr hcyc =>
          rcases hcyc with ⟨e1, e2, e3⟩
          rcases hk with h | h | h
          · have h2 := e1 ▸ h1 v1P h; exact ⟨h, h2, e2 ▸ h1 v2P h2⟩
          · have h3 := e2 ▸ h1 v2P h; exact ⟨e3 ▸ h1 v3P h3, h, h3⟩
          · have h1' := e3 ▸ h1 v3P h; exact ⟨h1', e1 ▸ h1 v1P h1', h⟩
      have hfull_v4 : ∀ v ∈ v4List, inH v = true := fun v hv => by
        simp [v4List] at hv; rcases hv with rfl | rfl | rfl | rfl <;> assumption
      have hfiber : ∀ p ∈ Perm4.s4List, ∀ q, inH q = true → projS3 q = projS3 p → inH p = true := by
        intro p hp q hq heq
        have hd : Perm4.comp p (Perm4.inv q) ∈ v4List :=
          (mem_v4_iff _ (Perm4.comp_mem p hp _ (Perm4.inv_mem q (hs4 q hq)))).mpr (by
            rw [projS3_comp p hp _ (Perm4.inv_mem q (hs4 q hq)), projS3_inv q (hs4 q hq), heq]
            cases projS3 p <;> rfl)
        have hcomp := hmul _ q (hfull_v4 _ hd) hq
        have hre : Perm4.comp (Perm4.comp p (Perm4.inv q)) q = p := by
          rw [Perm4.comp_assoc, Perm4.inv_comp_mem q (hs4 q hq), Perm4.comp_id]
        rwa [hre] at hcomp
      have hS4_mem : ⟨"S4", Perm4.s4List, false⟩ ∈ allS4Subgroups := by
        have hc : allS4Subgroups.any (fun u => u.name == "S4") = true := by decide
        rcases List.any_eq_true.mp hc with ⟨s, hs, hnm⟩
        have hck : allS4Subgroups.all (fun u => !(u.name == "S4") || (u.elems == Perm4.s4List && u.rigid == false)) = true := by decide
        have hu := list_all_iff.mp hck s hs
        simp only [eq_of_beq hnm, beq_self_eq_true, Bool.not_true, Bool.false_or, Bool.and_eq_true, beq_iff_eq] at hu
        have h1 : s = ⟨"S4", Perm4.s4List, false⟩ := by cases s; simp_all [eq_of_beq hnm]
        exact h1 ▸ hs
      by_cases hτ : gAB = true ∨ gBC = true ∨ gAC = true
      · have ⟨hab, hbc, hac⟩ := hS3_closure hg3 hτ
        refine ⟨⟨"S4", Perm4.s4List, false⟩, hS4_mem, fun p => ⟨hH.mem_s4 p, fun hp => (hmem p).mp ?_⟩⟩
        cases hsp : projS3 p with
        | e => exact hfull_v4 p ((mem_v4_iff p hp).mpr hsp)
        | cABC => exact hfiber p hp r hr (hr3.trans hsp.symm)
        | cACB => exact hfiber p hp (Perm4.comp r r) hr2 (hr2_proj.trans hsp.symm)
        | tAB => rcases List.any_eq_true.mp hab with ⟨q, hq, hqq⟩; exact hfiber p hp q ((hmem q).mpr hq) ((eq_of_beq hqq).trans hsp.symm)
        | tBC => rcases List.any_eq_true.mp hbc with ⟨q, hq, hqq⟩; exact hfiber p hp q ((hmem q).mpr hq) ((eq_of_beq hqq).trans hsp.symm)
        | tAC => rcases List.any_eq_true.mp hac with ⟨q, hq, hqq⟩; exact hfiber p hp q ((hmem q).mpr hq) ((eq_of_beq hqq).trans hsp.symm)
      · have hA4_mem : ⟨"A4", A4, false⟩ ∈ allS4Subgroups := by
          have hc : allS4Subgroups.any (fun u => u.name == "A4") = true := by decide
          rcases List.any_eq_true.mp hc with ⟨s, hs, hnm⟩
          have hck : allS4Subgroups.all (fun u => !(u.name == "A4") || (u.elems == A4 && u.rigid == false)) = true := by decide
          have hu := list_all_iff.mp hck s hs
          simp only [eq_of_beq hnm, beq_self_eq_true, Bool.not_true, Bool.false_or, Bool.and_eq_true, beq_iff_eq] at hu
          have h1 : s = ⟨"A4", A4, false⟩ := by cases s; simp_all [eq_of_beq hnm]
          exact h1 ▸ hs
        refine ⟨⟨"A4", A4, false⟩, hA4_mem, fun p => ⟨?_, ?_⟩⟩
        · intro hp
          have hA4_iff : ∀ q ∈ Perm4.s4List,
              (projS3 q = .e ∨ projS3 q = .cABC ∨ projS3 q = .cACB) → q ∈ A4 := by decide
          refine hA4_iff p (hH.mem_s4 p hp) ?_
          cases hsp : projS3 p with
          | e => left; rfl
          | cABC => right; left; rfl
          | cACB => right; right; rfl
          | tAB => exact absurd (Or.inl (List.any_eq_true.mpr ⟨p, hp, by simp [hsp]⟩)) hτ
          | tBC => exact absurd (Or.inr (Or.inl (List.any_eq_true.mpr ⟨p, hp, by simp [hsp]⟩))) hτ
          | tAC => exact absurd (Or.inr (Or.inr (List.any_eq_true.mpr ⟨p, hp, by simp [hsp]⟩))) hτ
        · intro hp
          have hA4_s4 : ∀ q ∈ A4, q ∈ Perm4.s4List := by decide
          have hA4_p  : ∀ q ∈ A4, projS3 q = .e ∨ projS3 q = .cABC ∨ projS3 q = .cACB := by decide
          apply (hmem p).mp
          rcases hA4_p p hp with hsp | hsp | hsp
          · exact hfull_v4 p ((mem_v4_iff p (hA4_s4 p hp)).mpr hsp)
          · exact hfiber p (hA4_s4 p hp) r hr (hr3.trans hsp.symm)
          · exact hfiber p (hA4_s4 p hp) (Perm4.comp r r) hr2 (hr2_proj.trans hsp.symm)
    · -- `K = {e}` (`C_3` or `S_3`)
      have hk_triv : ∀ v ∈ K, v = Perm4.id4 := fun v hv => by
        have ⟨hv4, hvin⟩ := List.mem_filter.mp hv
        simp [v4List] at hv4
        rcases hv4 with rfl | rfl | rfl | rfl
        · rfl
        · exact absurd (Or.inl hvin) hk
        · exact absurd (Or.inr (Or.inl hvin)) hk
        · exact absurd (Or.inr (Or.inr hvin)) hk
      have huniq : ∀ p q, inH p = true → inH q = true → projS3 p = projS3 q → p = q := fun p q hp hq heq => by
        have hcomp := congrArg (fun x => Perm4.comp x p) (hk_triv _ (hcoset p q hp hq heq))
        change Perm4.comp (Perm4.comp q (Perm4.inv p)) p = Perm4.comp Perm4.id4 p at hcomp
        rw [Perm4.comp_assoc, Perm4.inv_comp_mem p (hs4 p hp), Perm4.comp_id, Perm4.id_comp] at hcomp
        exact hcomp.symm
      by_cases hτ : gAB = true ∨ gBC = true ∨ gAC = true
      · have ⟨hab, _, _⟩ := hS3_closure hg3 hτ
        rcases List.any_eq_true.mp hab with ⟨t, htH, htt⟩
        have ht := (hmem t).mpr htH; have hts4 := hs4 t ht; have htAB : projS3 t = .tAB := eq_of_beq htt
        have hconj : Perm4.comp t (Perm4.comp r (Perm4.inv t)) = Perm4.comp r r :=
          huniq _ _ (hmul t _ ht (hmul r _ hr (hinv t ht))) hr2 (by
            rw [projS3_comp t hts4 _ (Perm4.comp_mem r hrs4 _ (Perm4.inv_mem t hts4)),
                projS3_comp r hrs4 _ (Perm4.inv_mem t hts4), projS3_inv t hts4, htAB, hr3, hr2_proj]; rfl)
        let L := [Perm4.id4, r, Perm4.comp r r, t, Perm4.comp t r, Perm4.comp t (Perm4.comp r r)]
        have hL_in : isInAll L = true := by
          have hb := list_all_iff.mp (list_all_iff.mp check_s3_ext r hrs4) t hts4
          simpa [hr3, htAB, hconj, L] using hb
        rcases isInAll_spec hL_in with ⟨s, hs, hseq⟩
        have hinL : ∀ w ∈ L, inH w = true := fun w hw => by
          simp [L] at hw; rcases hw with rfl | rfl | rfl | rfl | rfl | rfl
          · exact hid
          · exact hr
          · exact hr2
          · exact ht
          · exact hmul t r ht hr
          · exact hmul t _ ht hr2
        have hcov : ∀ sp : S3Elem, ∃ y ∈ L, projS3 y = sp := fun sp => by
          cases sp with
          | e => exact ⟨Perm4.id4, by simp [L], rfl⟩
          | cABC => exact ⟨r, by simp [L], hr3⟩
          | cACB => exact ⟨Perm4.comp r r, by simp [L], hr2_proj⟩
          | tAB => exact ⟨t, by simp [L], htAB⟩
          | tBC => exact ⟨Perm4.comp t (Perm4.comp r r), by simp [L], by
              rw [projS3_comp t hts4 _ (Perm4.comp_mem r hrs4 r hrs4), hr2_proj, htAB]; rfl⟩
          | tAC => exact ⟨Perm4.comp t r, by simp [L], by rw [projS3_comp t hts4 r hrs4, hr3, htAB]; rfl⟩
        exact ⟨s, hs, fun p => ⟨fun hp => by
          rcases hcov (projS3 p) with ⟨y, hyL, hyp⟩
          have := huniq p y ((hmem p).mpr hp) (hinL y hyL) hyp.symm
          exact (hseq p).mp (this ▸ hyL),
          fun hp => (hmem p).mp (hinL p ((hseq p).mpr hp))⟩⟩
      · let L := [Perm4.id4, r, Perm4.comp r r]
        have hL_in : isInAll L = true := by
          have hb := list_all_iff.mp check_c3_ext r hrs4; simpa [hr3, L] using hb
        rcases isInAll_spec hL_in with ⟨s, hs, hseq⟩
        have hinL : ∀ w ∈ L, inH w = true := fun w hw => by
          simp [L] at hw; rcases hw with rfl | rfl | rfl
          · exact hid
          · exact hr
          · exact hr2
        exact ⟨s, hs, fun p => ⟨fun hp => by
          have hpin := (hmem p).mpr hp
          apply (hseq p).mp
          cases hsp : projS3 p with
          | e => rw [huniq p Perm4.id4 hpin hid hsp]; simp [L]
          | cABC => rw [huniq p r hpin hr (hsp.trans hr3.symm)]; simp [L]
          | cACB => rw [huniq p (Perm4.comp r r) hpin hr2 (hsp.trans hr2_proj.symm)]; simp [L]
          | tAB => exact absurd (Or.inl (List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩)) hτ
          | tBC => exact absurd (Or.inr (Or.inl (List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩))) hτ
          | tAC => exact absurd (Or.inr (Or.inr (List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩))) hτ,
          fun hp => (hmem p).mp (hinL p ((hseq p).mpr hp))⟩⟩
  | false =>
    have hno_cACB : ∀ p, inH p = true → projS3 p ≠ .cACB := fun p hp hcb => by
      have hinvp := hproj_inv p hp
      rw [hcb] at hinvp; simp only [s3Inv] at hinvp
      change g3 = true at hinvp
      rw [hg3] at hinvp; cases hinvp
    have hno_cABC : ∀ p, inH p = true → projS3 p ≠ .cABC := fun p hp hcb => by
      have h1 : H.any (fun x => projS3 x == .cABC) = true :=
        List.any_eq_true.mpr ⟨p, (hmem p).mp hp, by rw [hcb]; rfl⟩
      rw [show H.any (fun x => projS3 x == .cABC) = g3 from rfl, hg3] at h1; cases h1
    have hcases :
        (gAB = false ∧ gBC = false ∧ gAC = false) ∨
        (gAB = true  ∧ gBC = false ∧ gAC = false) ∨
        (gAB = false ∧ gBC = true  ∧ gAC = false) ∨
        (gAB = false ∧ gBC = false ∧ gAC = true) := by
      cases hab : gAB <;> cases hbc : gBC <;> cases hac : gAC
      · exact Or.inl ⟨rfl, rfl, rfl⟩
      · exact Or.inr (Or.inr (Or.inr ⟨rfl, rfl, rfl⟩))
      · exact Or.inr (Or.inr (Or.inl ⟨rfl, rfl, rfl⟩))
      · have := hg3_of_two (Or.inr (Or.inl ⟨hbc, hac⟩)); rw [hg3] at this; cases this
      · exact Or.inr (Or.inl ⟨rfl, rfl, rfl⟩)
      · have := hg3_of_two (Or.inr (Or.inr ⟨hac, hab⟩)); rw [hg3] at this; cases this
      · have := hg3_of_two (Or.inl ⟨hab, hbc⟩); rw [hg3] at this; cases this
      · have := hg3_of_two (Or.inl ⟨hab, hbc⟩); rw [hg3] at this; cases this
    have handle_ord2 (τ : S3Elem) (hτ : τ = .tAB ∨ τ = .tBC ∨ τ = .tAC)
        (honly : ∀ p, inH p = true → projS3 p = .e ∨ projS3 p = τ)
        (hexτ : H.any (fun p => projS3 p == τ) = true) :
        ∃ s ∈ allS4Subgroups, sameSet H s.elems := by
      rcases List.any_eq_true.mp hexτ with ⟨t, htH, htt⟩
      have ht := (hmem t).mpr htH; have hts4 := hs4 t ht; have htp : projS3 t = τ := eq_of_beq htt
      have hsq_K : Perm4.comp t t ∈ K := by
        have ht2 := hmul t t ht ht
        refine List.mem_filter.mpr ⟨(mem_v4_iff _ (hs4 _ ht2)).mpr ?_, ht2⟩
        rw [projS3_comp t hts4 t hts4, htp]; rcases hτ with rfl | rfl | rfl <;> rfl
      have hconj_K : ∀ u ∈ K, Perm4.comp t (Perm4.comp u (Perm4.inv t)) ∈ K := fun u hu => by
        have ⟨huv4, huH⟩ := List.mem_filter.mp hu
        have hu_s4 := hV4_mem u huv4
        have hcomp := hmul t _ ht (hmul u _ huH (hinv t ht))
        refine List.mem_filter.mpr ⟨(mem_v4_iff _ (hs4 _ hcomp)).mpr ?_, hcomp⟩
        rw [projS3_comp t hts4 _ (Perm4.comp_mem u hu_s4 _ (Perm4.inv_mem t hts4)),
            projS3_comp u hu_s4 _ (Perm4.inv_mem t hts4), projS3_inv t hts4,
            (mem_v4_iff u hu_s4).mp huv4, htp]
        rcases hτ with rfl | rfl | rfl <;> rfl
      have hcl : isV4SubClosed K t = true := by
        simp only [isV4SubClosed, Bool.and_eq_true, List.contains_iff_mem, list_all_iff]
        exact ⟨hsq_K, hconj_K⟩
      have hτb : ((projS3 t == .tAB) || (projS3 t == .tBC) || (projS3 t == .tAC)) = true := by
        rw [htp]; rcases hτ with rfl | rfl | rfl <;> rfl
      have hL_in : isInAll (K ++ K.map (fun u => Perm4.comp u t)) = true := by
        have hb := list_all_iff.mp (list_all_iff.mp check_ord2_ext K hK_in_v4Sub) t hts4
        simpa [hτb, hcl] using hb
      rcases isInAll_spec hL_in with ⟨s, hs, hseq⟩
      refine ⟨s, hs, fun p => ⟨fun hp => (hseq p).mp ?_, fun hp => ?_⟩⟩
      · have hpin := (hmem p).mpr hp
        cases honly p hpin with
        | inl he => exact List.mem_append_left _ (List.mem_filter.mpr ⟨(mem_v4_iff p (hs4 p hpin)).mpr he, hpin⟩)
        | inr ht' =>
          refine List.mem_append_right _ (List.mem_map.mpr ⟨Perm4.comp p (Perm4.inv t), hcoset t p ht hpin (htp.trans ht'.symm), ?_⟩)
          rw [Perm4.comp_assoc, Perm4.inv_comp_mem t hts4, Perm4.comp_id]
      · rcases List.mem_append.mp ((hseq p).mpr hp) with hK | hKt
        · exact (hmem p).mp (List.mem_filter.mp hK).2
        · rcases List.mem_map.mp hKt with ⟨u, huK, rfl⟩
          exact (hmem _).mp (hmul u t (List.mem_filter.mp huK).2 ht)
    rcases hcases with ⟨hab, hbc, hac⟩ | ⟨hab, hbc, hac⟩ | ⟨hab, hbc, hac⟩ | ⟨hab, hbc, hac⟩
    · rcases isInAll_spec (list_all_iff.mp check_v4_in_all K hK_in_v4Sub) with ⟨s, hs, hseq⟩
      refine ⟨s, hs, fun p => ⟨fun hp => (hseq p).mp ?_, fun hp => (hmem p).mp (List.mem_filter.mp ((hseq p).mpr hp)).2⟩⟩
      have hpin := (hmem p).mpr hp
      refine List.mem_filter.mpr ⟨(mem_v4_iff p (hs4 p hpin)).mpr ?_, hpin⟩
      cases hsp : projS3 p with
      | e => rfl
      | tAB => have h1 : gAB = true := List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩; rw [hab] at h1; cases h1
      | tBC => have h1 : gBC = true := List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩; rw [hbc] at h1; cases h1
      | tAC => have h1 : gAC = true := List.any_eq_true.mpr ⟨p, hp, by rw [hsp]; rfl⟩; rw [hac] at h1; cases h1
      | cABC => exact absurd hsp (hno_cABC p hpin)
      | cACB => exact absurd hsp (hno_cACB p hpin)
    · exact handle_ord2 .tAB (Or.inl rfl) (fun p hpin => by
        cases hsp : projS3 p with
        | e => left; rfl | tAB => right; rfl
        | tBC => have h1 : gBC = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hbc] at h1; cases h1
        | tAC => have h1 : gAC = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hac] at h1; cases h1
        | cABC => exact absurd hsp (hno_cABC p hpin) | cACB => exact absurd hsp (hno_cACB p hpin)) hab
    · exact handle_ord2 .tBC (Or.inr (Or.inl rfl)) (fun p hpin => by
        cases hsp : projS3 p with
        | e => left; rfl | tBC => right; rfl
        | tAB => have h1 : gAB = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hab] at h1; cases h1
        | tAC => have h1 : gAC = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hac] at h1; cases h1
        | cABC => exact absurd hsp (hno_cABC p hpin) | cACB => exact absurd hsp (hno_cACB p hpin)) hbc
    · exact handle_ord2 .tAC (Or.inr (Or.inr rfl)) (fun p hpin => by
        cases hsp : projS3 p with
        | e => left; rfl | tAC => right; rfl
        | tAB => have h1 : gAB = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hab] at h1; cases h1
        | tBC => have h1 : gBC = true := List.any_eq_true.mpr ⟨p, (hmem p).mp hpin, by rw [hsp]; rfl⟩; rw [hbc] at h1; cases h1
        | cABC => exact absurd hsp (hno_cABC p hpin) | cACB => exact absurd hsp (hno_cACB p hpin)) hac

/-! ## Section 7: Exact `D_2` Diagonal-Subspace Collapse to Lovász `ϑ(G)` -/

structure D2Feas {R : Type} (r : OrdCommRing R) {n : Nat}
    (H : List Perm4) (G : SimpleGraph n)
    (Q : (Fin n × Fin n) → (Fin n × Fin n) → R) (c : R) : Prop where
  symm           : ∀ p q, Q p q = Q q p
  psd            : IsPSD2 r Q
  c_nonneg       : r.le r.zero c
  diag_one       : ∀ i : Fin n, r.add (Q (i, i) (i, i)) c = r.one
  nonclique_zero : ∀ t : Fin 4 → Fin n, ¬ isClique4 G t →
    sumList r H (fun g =>
      let p := pair1 (Perm4.act4 g t)
      let q := pair2 (Perm4.act4 g t)
      r.add (Q p q) (if p.1 = p.2 ∧ q.1 = q.2 then c else r.zero)) = r.zero

structure LovaszThetaFeas {R : Type} (r : OrdCommRing R) {n : Nat}
    (G : SimpleGraph n) (B : Fin n → Fin n → R) (c : R) : Prop where
  symm         : ∀ i j, B i j = B j i
  c_nonneg     : r.le r.zero c
  diag_one     : ∀ i : Fin n, B i i = r.one
  nonedge_zero : ∀ i j : Fin n, i ≠ j → G.adj i j = false → B i j = r.zero
  slack_psd    : ∀ u : Fin n → R,
    r.le r.zero (sumList r (allFin n) fun i =>
      sumList r (allFin n) fun j => r.mul (u i) (r.mul (r.add (B i j) (r.neg c)) (u j)))

private theorem d2_diag_block_psd {R : Type} (r : OrdCommRing R) {n : Nat}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R} (hQ : IsPSD2 r Q) :
    ∀ u : Fin n → R, r.le r.zero (sumList r (allFin n) fun i =>
      sumList r (allFin n) fun k => r.mul (u i) (r.mul (r.add (r.add (Q (i, i) (k, k)) c) (r.neg c)) (u k))) := by
  intro u
  let v : (Fin n × Fin n) → R := fun p => if p.1 = p.2 then u p.1 else r.zero
  have hflat : ∀ (xs : List (Fin n)) (g : Fin n × Fin n → R),
      sumList r (xs.flatMap fun a => (allFin n).map fun b => (a, b)) g =
      sumList r xs (fun a => sumList r ((allFin n).map fun b => (a, b)) g) := fun xs g => by
    induction xs with | nil => rfl | cons _ _ ih => simp [List.flatMap_cons, sumList_append, sumList, ih]
  have heq : quadForm2 r Q v =
      sumList r (allFin n) fun i =>
        sumList r (allFin n) fun k => r.mul (u i) (r.mul (r.add (r.add (Q (i, i) (k, k)) c) (r.neg c)) (u k)) := by
    unfold quadForm2 allPairs; rw [hflat]
    refine sumList_congr r (allFin n) _ _ fun i _ => ?_
    rw [sumList_map, sumList_single r (allFin n) (nodup_allFin n) i _ (fun j _ hj =>
      sumList_eq_zero r _ _ fun q _ => by simp [v, hj.symm, zero_mulR r])]
    simp only [mem_allFin i, ↓reduceIte, v, hflat]
    refine sumList_congr r (allFin n) _ _ fun k _ => ?_
    rw [sumList_map, sumList_single r (allFin n) (nodup_allFin n) k _ (fun l _ hl => by
      simp [hl.symm, mul_zeroR r])]
    simp [mem_allFin k, r.add_assoc, r.add_neg, add_zeroR r]
  rw [← heq]; exact hQ v

theorem d2_forward_B2 {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R}
    (hH : IsSubgroup4 H) (hSub : ∀ g ∈ H, g ∈ B2)
    (hF : D2Feas d.toOrdCommRing H G Q c) :
    LovaszThetaFeas d.toOrdCommRing G (fun i k => d.add (Q (i, i) (k, k)) c) c := by
  let r := d.toOrdCommRing
  refine ⟨fun i k => by rw [hF.symm (i, i) (k, k)], hF.c_nonneg, hF.diag_one, ?_, d2_diag_block_psd r hF.psd⟩
  intro i k hik hadj
  have hz := hF.nonclique_zero (tupleOf i k .C) (not_isClique4_tupleOf hik hadj .C)
  have hconst : ∀ g ∈ H,
      let p := pair1 (Perm4.act4 g (tupleOf i k .C))
      let q := pair2 (Perm4.act4 g (tupleOf i k .C))
      r.add (Q p q) (if p.1 = p.2 ∧ q.1 = q.2 then c else r.zero) = r.add (Q (i, i) (k, k)) c := fun g hg => by
    have hcheck : ∀ p ∈ B2,
        (canonTuple .C (p.apply 0) = 0 ∧ canonTuple .C (p.apply 1) = 0 ∧
         canonTuple .C (p.apply 2) = 1 ∧ canonTuple .C (p.apply 3) = 1) ∨
        (canonTuple .C (p.apply 0) = 1 ∧ canonTuple .C (p.apply 1) = 1 ∧
         canonTuple .C (p.apply 2) = 0 ∧ canonTuple .C (p.apply 3) = 0) := by decide
    cases hcheck g (hSub g hg) with
    | inl h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]
    | inr h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2]; rw [hF.symm (k, k) (i, i)]
  rw [sumList_congr r H _ _ hconst, sumList_const] at hz
  exact nsmulD_eq_zero_any d (List.length_pos_of_mem hH.mem_id) hz

theorem d2_forward_StabA {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n}
    {Q : (Fin n × Fin n) → (Fin n × Fin n) → R} {c : R}
    (hH : IsSubgroup4 H) (hSub : ∀ g ∈ H, g ∈ StabA)
    (hF : D2Feas d.toOrdCommRing H G Q c) :
    LovaszThetaFeas d.toOrdCommRing G (fun i k => d.add (Q (i, i) (k, k)) c) c := by
  let r := d.toOrdCommRing
  refine ⟨fun i k => by rw [hF.symm (i, i) (k, k)], hF.c_nonneg, hF.diag_one, ?_, d2_diag_block_psd r hF.psd⟩
  intro i k hik hadj
  have hdiag0 : Q (i, k) (i, k) = r.zero := by
    have hz := hF.nonclique_zero (tupleOf i k .A) (not_isClique4_tupleOf hik hadj .A)
    have hterm : ∀ g ∈ H,
        let p := pair1 (Perm4.act4 g (tupleOf i k .A))
        let q := pair2 (Perm4.act4 g (tupleOf i k .A))
        r.add (Q p q) (if p.1 = p.2 ∧ q.1 = q.2 then c else r.zero) = Q p q := fun g hg => by
      have hcheck : ∀ p ∈ StabA,
          (canonTuple .A (p.apply 0) = 0 ∧ canonTuple .A (p.apply 1) = 1 ∧
           canonTuple .A (p.apply 2) = 0 ∧ canonTuple .A (p.apply 3) = 1) ∨
          (canonTuple .A (p.apply 0) = 1 ∧ canonTuple .A (p.apply 1) = 0 ∧
           canonTuple .A (p.apply 2) = 1 ∧ canonTuple .A (p.apply 3) = 0) := by decide
      cases hcheck g (hSub g hg) with
      | inl h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hik, add_zeroR r]
      | inr h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hik.symm, add_zeroR r]
    rw [sumList_congr r H _ _ hterm] at hz
    have hnn : ∀ g ∈ H, r.le r.zero (Q (pair1 (Perm4.act4 g (tupleOf i k .A))) (pair2 (Perm4.act4 g (tupleOf i k .A)))) :=
      fun g hg => by
        cases entry_sum_StabA r Q i k g (hSub g hg) with
        | inl h => rw [h]; exact psd_diag_nonneg r hF.psd (i, k)
        | inr h => rw [h]; exact psd_diag_nonneg r hF.psd (k, i)
    have hid_zero : ∀ xs : List Perm4,
        (∀ g ∈ xs, r.le r.zero (Q (pair1 (Perm4.act4 g (tupleOf i k .A))) (pair2 (Perm4.act4 g (tupleOf i k .A))))) →
        sumList r xs (fun g => Q (pair1 (Perm4.act4 g (tupleOf i k .A))) (pair2 (Perm4.act4 g (tupleOf i k .A)))) = r.zero →
        ∀ g ∈ xs, Q (pair1 (Perm4.act4 g (tupleOf i k .A))) (pair2 (Perm4.act4 g (tupleOf i k .A))) = r.zero := by
      intro xs; induction xs with
      | nil => intro _ _ _ h; cases h
      | cons x rest ih =>
        intro hpos hsz g hg; simp only [sumList] at hsz
        have ⟨hxz, hrz⟩ := eq_zero_pair_of_nonneg r (hpos x (List.mem_cons_self ..))
          (sumList_nonneg r rest _ fun y hy => hpos y (List.mem_cons_of_mem _ hy)) hsz
        cases hg with
        | head => exact hxz
        | tail _ h => exact ih (fun y hy => hpos y (List.mem_cons_of_mem _ hy)) hrz g h
    simpa [pair1, pair2, Perm4.act4_id, tupleOf, canonTuple] using hid_zero H hnn hz Perm4.id4 hH.mem_id
  have hq_off1 := psd_offdiag_zero_of_diag_zero d hF.symm hF.psd (i, k) (k, i) hdiag0
  have hq_off2 : Q (k, i) (i, k) = r.zero := by rw [hF.symm]; exact hq_off1
  have hz5 := hF.nonclique_zero (tupleOf i k .C) (not_isClique4_tupleOf hik hadj .C)
  let hC := H.filter (fun g => actPart g .C == .C)
  have hposC : 0 < hC.length := List.length_pos_of_mem (List.mem_filter.mpr ⟨hH.mem_id, by simp [actPart_id]⟩)
  have hterm5 : ∀ g ∈ H,
      let p := pair1 (Perm4.act4 g (tupleOf i k .C))
      let q := pair2 (Perm4.act4 g (tupleOf i k .C))
      r.add (Q p q) (if p.1 = p.2 ∧ q.1 = q.2 then c else r.zero) =
      if actPart g .C == .C then r.add (Q (i, i) (k, k)) c else r.zero := fun g hg => by
    have hcheck : ∀ p ∈ StabA,
        (actPart p .C = .C ∧
          ((canonTuple .C (p.apply 0) = 0 ∧ canonTuple .C (p.apply 1) = 0 ∧
            canonTuple .C (p.apply 2) = 1 ∧ canonTuple .C (p.apply 3) = 1) ∨
           (canonTuple .C (p.apply 0) = 1 ∧ canonTuple .C (p.apply 1) = 1 ∧
            canonTuple .C (p.apply 2) = 0 ∧ canonTuple .C (p.apply 3) = 0))) ∨
        (actPart p .C = .B ∧
          ((canonTuple .C (p.apply 0) = 0 ∧ canonTuple .C (p.apply 1) = 1 ∧
            canonTuple .C (p.apply 2) = 1 ∧ canonTuple .C (p.apply 3) = 0) ∨
           (canonTuple .C (p.apply 0) = 1 ∧ canonTuple .C (p.apply 1) = 0 ∧
            canonTuple .C (p.apply 2) = 0 ∧ canonTuple .C (p.apply 3) = 1))) := by decide
    cases hcheck g (hSub g hg) with
    | inl hL =>
      rcases hL with ⟨hCp, hAB⟩
      cases hAB with
      | inl h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hCp]
      | inr h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hCp]; rw [hF.symm (k, k) (i, i)]
    | inr hR =>
      rcases hR with ⟨hBp, hAB⟩
      cases hAB with
      | inl h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hBp, hik, hq_off1, add_zeroR r]; rfl
      | inr h => simp [pair1, pair2, Perm4.act4, tupleOf, h.1, h.2.1, h.2.2.1, h.2.2.2, hBp, hik.symm, hq_off2, add_zeroR r]
  rw [sumList_congr r H _ _ hterm5, sumList_filter_split r H (fun g => actPart g .C == .C)] at hz5
  have hrest0 : sumList r (H.filter fun g => !(actPart g .C == .C))
      (fun g => if actPart g .C == .C then r.add (Q (i, i) (k, k)) c else r.zero) = r.zero :=
    sumList_eq_zero r _ _ fun g hg => by
      have hf : (actPart g .C == .C) = false := by
        have := (List.mem_filter.mp hg).2; cases h : (actPart g .C == .C) <;> simp_all
      simp [hf]
  have hmain : sumList r hC (fun g => if actPart g .C == .C then r.add (Q (i, i) (k, k)) c else r.zero) =
      nsmulR r hC.length (r.add (Q (i, i) (k, k)) c) := by
    rw [← sumList_const]
    exact sumList_congr r hC _ _ fun g hg => by simp [(List.mem_filter.mp hg).2]
  rw [hmain, hrest0, add_zeroR r] at hz5
  exact nsmulD_eq_zero_any d hposC hz5

theorem d2_backward_all {R : Type} (r : OrdCommRing R) {n : Nat}
    {H : List Perm4} (hH : IsSubgroup4 H) {G : SimpleGraph n} {B : Fin n → Fin n → R} {c : R}
    (hB : LovaszThetaFeas r G B c) :
    D2Feas r H G
      (fun p q => if p.1 = p.2 ∧ q.1 = q.2 then r.add (B p.1 q.1) (r.neg c) else r.zero) c := by
  refine ⟨?_, ?_, hB.c_nonneg, ?_, ?_⟩
  · intro p q
    by_cases h1 : p.1 = p.2 ∧ q.1 = q.2
    · rw [if_pos h1, if_pos ⟨h1.2, h1.1⟩, hB.symm p.1 q.1]
    · have h2 : ¬ (q.1 = q.2 ∧ p.1 = p.2) := fun h => h1 ⟨h.2, h.1⟩
      rw [if_neg h1, if_neg h2]
  · intro v
    have hflat : ∀ (xs : List (Fin n)) (g : Fin n × Fin n → R),
        sumList r (xs.flatMap fun a => (allFin n).map fun b => (a, b)) g =
        sumList r xs (fun a => sumList r ((allFin n).map fun b => (a, b)) g) := fun xs g => by
      induction xs with | nil => rfl | cons _ _ ih => simp [List.flatMap_cons, sumList_append, sumList, ih]
    have heq : quadForm2 r (fun p q => if p.1 = p.2 ∧ q.1 = q.2 then r.add (B p.1 q.1) (r.neg c) else r.zero) v =
        sumList r (allFin n) fun i => sumList r (allFin n) fun k =>
          r.mul (v (i, i)) (r.mul (r.add (B i k) (r.neg c)) (v (k, k))) := by
      unfold quadForm2 allPairs; rw [hflat]
      refine sumList_congr r (allFin n) _ _ fun i _ => ?_
      rw [sumList_map, sumList_single r (allFin n) (nodup_allFin n) i _ (fun j _ hj =>
        sumList_eq_zero r _ _ fun q _ => by
          change r.mul (v (i, j)) (r.mul (if i = j ∧ q.1 = q.2 then r.add (B i q.1) (r.neg c) else r.zero) (v q)) = r.zero
          rw [if_neg (fun hh => hj hh.1.symm), zero_mulR r, mul_zeroR r])]
      simp only [mem_allFin i, ↓reduceIte, hflat]
      refine sumList_congr r (allFin n) _ _ fun k _ => ?_
      rw [sumList_map, sumList_single r (allFin n) (nodup_allFin n) k _ (fun l _ hl => by
        rw [if_neg (fun hh => hl hh.2.symm), zero_mulR r, mul_zeroR r])]
      simp [mem_allFin k]
    rw [heq]; exact hB.slack_psd (fun i => v (i, i))
  · intro i; simp [hB.diag_one i, r.add_assoc, neg_addR r, add_zeroR r]
  · intro t hnc
    refine sumList_eq_zero r H _ fun g hg => ?_
    have hgs4 := hH.mem_s4 g hg
    let u := Perm4.act4 g t
    have htu : ∀ x : Fin 4, t x = u (g.inv.apply x) := fun x => by
      dsimp only [u, Perm4.act4]
      have hap : g.apply (g.inv.apply x) = x := by
        have := congrArg (fun p => p.apply x) (Perm4.comp_inv_mem g hgs4)
        rw [Perm4.apply_comp] at this
        exact this.trans (fin4_elim (P := fun k => Perm4.id4.apply k = k) rfl rfl rfl rfl x)
      rw [hap]
    by_cases h : u 0 = u 1 ∧ u 2 = u 3
    · change r.add (if u 0 = u 1 ∧ u 2 = u 3 then r.add (B (u 0) (u 2)) (r.neg c) else r.zero)
                   (if u 0 = u 1 ∧ u 2 = u 3 then c else r.zero) = r.zero
      rw [if_pos h, if_pos h, r.add_assoc, neg_addR r, add_zeroR r]
      have hu_val : ∀ x : Fin 4, u x = u 0 ∨ u x = u 2 :=
        fin4_elim (Or.inl rfl) (Or.inl h.1.symm) (Or.inr rfl) (Or.inr h.2.symm)
      by_cases heq : u 0 = u 2
      · exfalso; apply hnc; intro a b; left
        have hconst : ∀ x : Fin 4, u x = u 0 := fun x => by
          cases hu_val x with | inl h1 => exact h1 | inr h2 => exact h2.trans heq.symm
        rw [htu a, htu b, hconst (g.inv.apply a), hconst (g.inv.apply b)]
      · have hno : G.adj (u 0) (u 2) = false := by
          cases ha : G.adj (u 0) (u 2) with
          | false => rfl
          | true =>
            exfalso; apply hnc; intro a b; rw [htu a, htu b]
            cases hu_val (g.inv.apply a) with
            | inl h1 => cases hu_val (g.inv.apply b) with
              | inl h2 => left; rw [h1, h2] | inr h2 => right; rw [h1, h2]; exact ha
            | inr h1 => cases hu_val (g.inv.apply b) with
              | inl h2 => right; rw [h1, h2, G.symm]; exact ha | inr h2 => left; rw [h1, h2]
        exact hB.nonedge_zero (u 0) (u 2) heq hno
    · change r.add (if u 0 = u 1 ∧ u 2 = u 3 then r.add (B (u 0) (u 2)) (r.neg c) else r.zero)
                   (if u 0 = u 1 ∧ u 2 = u 3 then c else r.zero) = r.zero
      rw [if_neg h, if_neg h, add_zeroR r]

theorem d2_collapse_iff_lovasz {R : Type} (d : OrdCommDomain R) {n : Nat}
    {H : List Perm4} {G : SimpleGraph n} {c : R}
    (hH : IsSubgroup4 H) (hrigid : isRigid H) :
    (∃ Q, D2Feas d.toOrdCommRing H G Q c) ↔ (∃ B, LovaszThetaFeas d.toOrdCommRing G B c) := by
  constructor
  · rintro ⟨Q, hQ⟩
    cases hrigid with
    | inl hB2 => exact ⟨_, d2_forward_B2 d hH hB2 hQ⟩
    | inr hA  => exact ⟨_, d2_forward_StabA d hH hA hQ⟩
  · rintro ⟨B, hB⟩; exact ⟨_, d2_backward_all d.toOrdCommRing hH hB⟩

/-! ## Section 8: Named Subgroups from Bucket 31 / `p2_w10` -/

private theorem mk_sub (L : List Perm4) (hnd : L.Nodup)
    (hb : (L.all (fun p => Perm4.s4List.contains p) && L.contains Perm4.id4 &&
           L.all (fun p => L.all fun q => L.contains (Perm4.comp p q)) &&
           L.all (fun p => L.contains (Perm4.inv p))) = true) : IsSubgroup4 L := by
  simp only [Bool.and_eq_true] at hb
  rcases hb with ⟨⟨⟨hmem, hid⟩, hmul⟩, hinv⟩
  exact ⟨hnd,
    fun p hp => List.contains_iff_mem.mp (list_all_iff.mp hmem p hp),
    List.contains_iff_mem.mp hid,
    fun p hp q hq => List.contains_iff_mem.mp (list_all_iff.mp (list_all_iff.mp hmul p hp) q hq),
    fun p hp => List.contains_iff_mem.mp (list_all_iff.mp hinv p hp)⟩

theorem trivH_rigid   : IsSubgroup4 trivH   ∧ isRigid trivH   := ⟨mk_sub _ (by decide) (by decide), Or.inl (by decide)⟩
theorem S2xS2_rigid   : IsSubgroup4 S2xS2   ∧ isRigid S2xS2   := ⟨mk_sub _ (by decide) (by decide), Or.inl (by decide)⟩
theorem B2_rigid      : IsSubgroup4 B2      ∧ isRigid B2      := ⟨mk_sub _ (by decide) (by decide), Or.inl (fun _ h => h)⟩
theorem crossV4_rigid : IsSubgroup4 crossV4 ∧ isRigid crossV4 := ⟨mk_sub _ (by decide) (by decide), Or.inr (by decide)⟩
theorem V4_rigid      : IsSubgroup4 v4List  ∧ isRigid v4List  := ⟨mk_sub _ (by decide) (by decide), Or.inl (by decide)⟩
theorem StabA_rigid   : IsSubgroup4 StabA   ∧ isRigid StabA   := ⟨mk_sub _ (by decide) (by decide), Or.inr (fun _ h => h)⟩

theorem swap23_nonrigid : IsSubgroup4 swap23 ∧ ¬ isRigid swap23 := by
  have hsub := mk_sub swap23 (by decide) (by decide)
  exact ⟨hsub, fun hr => (isRigid_iff_no_AC hsub).mp hr ⟨⟨0,2,1,3⟩, by decide, by decide⟩⟩

theorem A4_nonrigid : IsSubgroup4 A4 ∧ ¬ isRigid A4 := by
  have hsub := mk_sub A4 (by decide) (by decide)
  exact ⟨hsub, fun hr => (isRigid_iff_no_AC hsub).mp hr ⟨⟨0,2,3,1⟩, by decide, by decide⟩⟩

theorem S4_nonrigid : IsSubgroup4 Perm4.s4List ∧ ¬ isRigid Perm4.s4List := by
  have hsub : IsSubgroup4 Perm4.s4List :=
    ⟨Perm4.s4List_nodup, fun _ h => h, by decide, Perm4.comp_mem, Perm4.inv_mem⟩
  exact ⟨hsub, fun hr => (isRigid_iff_no_AC hsub).mp hr ⟨⟨0,2,1,3⟩, by decide, by decide⟩⟩

theorem swap23_kbar2_witness_Q :
    J4Feas Q.domain.toOrdCommRing swap23 Kbar2
      (fun p q => Q.domain.mul Q.inv8 (Q8R Q.domain.toOrdCommRing p q)) Q.inv8 ∧ Q.inv8 ≠ Q.zero :=
  kbar2_universal_witness Q.domain Q.inv8 Q.inv8_nonneg Q.eight_mul_inv8 swap23_nonrigid.1 swap23_nonrigid.2

theorem S4_kbar2_witness_Q :
    J4Feas Q.domain.toOrdCommRing Perm4.s4List Kbar2
      (fun p q => Q.domain.mul Q.inv8 (Q8R Q.domain.toOrdCommRing p q)) Q.inv8 ∧ Q.inv8 ≠ Q.zero :=
  kbar2_universal_witness Q.domain Q.inv8 Q.inv8_nonneg Q.eight_mul_inv8 S4_nonrigid.1 S4_nonrigid.2

end Bucket31S4Gauge

/-! ## Axiom Audit -/
#print axioms Bucket31S4Gauge.isRigid_iff_no_AC
#print axioms Bucket31S4Gauge.j4_rigid_forces_c_zero
#print axioms Bucket31S4Gauge.kbar2_universal_witness
#print axioms Bucket31S4Gauge.kbar2_c_le_one_eighth
#print axioms Bucket31S4Gauge.j4_rigidity_iff
#print axioms Bucket31S4Gauge.allS4Subgroups_valid
#print axioms Bucket31S4Gauge.allS4Subgroups_pairwise_distinct
#print axioms Bucket31S4Gauge.allS4Subgroups_counts
#print axioms Bucket31S4Gauge.all_subgroups_complete
#print axioms Bucket31S4Gauge.d2_collapse_iff_lovasz
#print axioms Bucket31S4Gauge.swap23_kbar2_witness_Q
#print axioms Bucket31S4Gauge.S4_kbar2_witness_Q

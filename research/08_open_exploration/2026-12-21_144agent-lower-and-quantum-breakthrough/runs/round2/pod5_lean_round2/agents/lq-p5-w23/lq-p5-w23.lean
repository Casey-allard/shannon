import Init
import Init.Omega

/-!
# Independent red-team proof of the Pod-5 floor-map arithmetic lemma

File: `lq-p5-w23.lean` (worker `lq-p5-w23`, Pod 5, 2026-12-21 campaign).

The canonical cyclic distance on `Z/n` is `p5Cyc n a b`.  The main result is the
"floor map" lemma used to send a resolution-`q` rational torus packing in
`(R/(7/2)Z)^d` injectively to a `Z_7^d` packing of the same size.

This file gives an independent proof strategy, different from the direct
quotient-decomposition/modular proof: it first characterizes `p5Cyc n a b` as
`min |a-b| (n-|a-b|)`, classifies the 7*7=49 pairs of floor values in `Fin 7`
by a kernel-checked `decide` on cyclic adjacency, and then closes all five
adjacency cases by generic linear/"omega" inequalities.  Only core `Init` is
used; all proofs are checked by the kernel, and no extra axioms or VM decision
principles are used (see the `#print axioms` lines at the bottom).
-/

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`.
This is the canonical definition from `WORKER_BRIEF.md` §3. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- For `a,b < n`, the cyclic distance equals `min |a-b| (n-|a-b|)`, written
in the ordered form `min (b-a) (n-(b-a))` when `a ≤ b` and similarly with
`a-b` when `b ≤ a`.  Proved using only `Nat.mod_eq_of_lt` and
`Nat.mod_eq_sub_mod`. -/
theorem p5Cyc_eq_min_dist {n a b : Nat} (ha : a < n) (hb : b < n) :
    p5Cyc n a b =
      if a ≤ b then min (b - a) (n - (b - a))
      else min (a - b) (n - (a - b)) := by
  unfold p5Cyc
  by_cases h : a ≤ b
  · simp only [if_pos h]
    by_cases heq : a = b
    · subst b
      have hn : 0 < n := by omega
      have h1 : a + n - a = n := by omega
      rw [h1, Nat.mod_self]
      simp
    · have hlt : a < b := by omega
      have h1 : a + n - b = n - (b - a) := by omega
      have h2 : n - (b - a) < n := by omega
      have h3 : n - (n - (b - a)) = b - a := by omega
      rw [h1, Nat.mod_eq_of_lt h2, h3, Nat.min_comm]
  · simp only [if_neg h]
    have hlt : b < a := by omega
    have h1 : a + n - b = n + (a - b) := by omega
    have h2 : a - b < n := by omega
    have h3 : n ≤ n + (a - b) := by omega
    have h4 : n + (a - b) - n = a - b := by omega
    rw [h1, Nat.mod_eq_sub_mod h3, h4, Nat.mod_eq_of_lt h2]

/-- Self-distance vanishes: `p5Cyc n a a = 0`. -/
theorem p5Cyc_self {n a : Nat} (ha : a < n) : p5Cyc n a a = 0 := by
  rw [p5Cyc_eq_min_dist ha ha]
  simp

/-- If `a ≤ b < n` and `b - a < k`, then `p5Cyc n a b < k`. -/
theorem p5Cyc_lt_of_le_diff {n a b k : Nat} (ha : a < n) (hb : b < n)
    (hab : a ≤ b) (hd : b - a < k) : p5Cyc n a b < k := by
  have hcyc : p5Cyc n a b ≤ b - a := by
    rw [p5Cyc_eq_min_dist ha hb]
    simp only [if_pos hab]
    exact Nat.min_le_left _ _
  exact Nat.lt_of_le_of_lt hcyc hd

/-- If `a ≤ b < n` and `n - (b - a) < k`, then `p5Cyc n a b < k`. -/
theorem p5Cyc_lt_of_le_compl {n a b k : Nat} (ha : a < n) (hb : b < n)
    (hab : a ≤ b) (hc : n - (b - a) < k) : p5Cyc n a b < k := by
  have hcyc : p5Cyc n a b ≤ n - (b - a) := by
    rw [p5Cyc_eq_min_dist ha hb]
    simp only [if_pos hab]
    exact Nat.min_le_right _ _
  exact Nat.lt_of_le_of_lt hcyc hc

/-- If `b ≤ a < n` and `a - b < k`, then `p5Cyc n a b < k`. -/
theorem p5Cyc_lt_of_ge_diff {n a b k : Nat} (ha : a < n) (hb : b < n)
    (hba : b ≤ a) (hd : a - b < k) : p5Cyc n a b < k := by
  by_cases heq : a = b
  · subst b
    rw [p5Cyc_self ha]
    omega
  · have hcyc : p5Cyc n a b ≤ a - b := by
      rw [p5Cyc_eq_min_dist ha hb]
      have hnot : ¬ a ≤ b := by omega
      simp only [if_neg hnot]
      exact Nat.min_le_left _ _
    exact Nat.lt_of_le_of_lt hcyc hd

/-- If `b ≤ a < n` and `n - (a - b) < k`, then `p5Cyc n a b < k`. -/
theorem p5Cyc_lt_of_ge_compl {n a b k : Nat} (ha : a < n) (hb : b < n)
    (hba : b ≤ a) (hc : n - (a - b) < k) : p5Cyc n a b < k := by
  by_cases heq : a = b
  · subst b
    rw [p5Cyc_self ha]
    omega
  · have hcyc : p5Cyc n a b ≤ n - (a - b) := by
      rw [p5Cyc_eq_min_dist ha hb]
      have hnot : ¬ a ≤ b := by omega
      simp only [if_neg hnot]
      exact Nat.min_le_right _ _
    exact Nat.lt_of_le_of_lt hcyc hc

/-- Finite 7*7 classification of the floor pair: if `p5Cyc 7 A B < 2`, then
`A=B`, the two values are non-wrapping adjacent integers, or they are the
wrapping adjacency `{0,6}`.  Kernel-checked by `decide` via kernel reduction. -/
theorem cases7 (a b : Fin 7) (h : p5Cyc 7 a.val b.val < 2) :
    a.val = b.val ∨ a.val + 1 = b.val ∨ b.val + 1 = a.val ∨
    (a.val = 0 ∧ b.val = 6) ∨ (b.val = 0 ∧ a.val = 6) := by
  revert a b
  decide

/-- Generic upper bound: for `A < 7` and `r < q`, `q*A + r < 7*q`. -/
theorem qmul_add_lt_seven {q A r : Nat} (hA : A < 7) (hr : r < q) :
    q * A + r < 7 * q := by
  have hA6 : A ≤ 6 := by omega
  have hle : q * A ≤ q * 6 := Nat.mul_le_mul_left q hA6
  have h1 : q * A + r < q * 6 + q := by omega
  have h2 : q * 6 + q = q * 7 := (Nat.mul_succ q 6).symm
  rw [h2] at h1
  rw [Nat.mul_comm q 7] at h1
  exact h1

/-- Core of the independent floor lemma, phrased for decomposed coordinates
`q*A + r` and `q*B + s` with `A,B < 7` and `r,s < q`. -/
theorem p5FloorLemma_core {q A B r s : Nat} (hq : 0 < q)
    (hA : A < 7) (hB : B < 7) (hr : r < q) (hs : s < q)
    (h : p5Cyc 7 A B < 2) :
    p5Cyc (7*q) (q*A + r) (q*B + s) < 2*q := by
  have hU : q*A + r < 7*q := qmul_add_lt_seven hA hr
  have hV : q*B + s < 7*q := qmul_add_lt_seven hB hs
  rcases cases7 ⟨A, hA⟩ ⟨B, hB⟩ h with hEq | hNext | hPrev | hWrap1 | hWrap2
  · change A = B at hEq
    have hqB : q * B = q * A := by rw [hEq]
    by_cases hrs : r ≤ s
    · apply p5Cyc_lt_of_le_diff hU hV <;> omega
    · have hsr : s ≤ r := by omega
      apply p5Cyc_lt_of_ge_diff hU hV <;> omega
  · change A + 1 = B at hNext
    have hqB : q * B = q * A + q := by
      rw [← hNext]
      exact Nat.mul_succ q A
    apply p5Cyc_lt_of_le_diff hU hV <;> omega
  · change B + 1 = A at hPrev
    have hqA : q * A = q * B + q := by
      rw [← hPrev]
      exact Nat.mul_succ q B
    apply p5Cyc_lt_of_ge_diff hU hV <;> omega
  · change A = 0 ∧ B = 6 at hWrap1
    rcases hWrap1 with ⟨hA0, hB6⟩
    have hqA0 : q * A = 0 := by rw [hA0, Nat.mul_zero]
    have hqB6 : q * B = q * 6 := by rw [hB6]
    apply p5Cyc_lt_of_le_compl hU hV <;> omega
  · change B = 0 ∧ A = 6 at hWrap2
    rcases hWrap2 with ⟨hB0, hA6⟩
    have hqB0 : q * B = 0 := by rw [hB0, Nat.mul_zero]
    have hqA6 : q * A = q * 6 := by rw [hA6]
    apply p5Cyc_lt_of_ge_compl hU hV <;> omega

/-- Required floor-map lemma (independently proved): if the floor values are
within cyclic distance `< 2` in `C_7`, then the `7*q`-cyclic distance of the
rescaled integer numerators is `< 2*q`. -/
theorem p5FloorLemma_indep {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7*q) u.val v.val < 2*q := by
  have hU' : u.val = q * (u.val / q) + u.val % q := (Nat.div_add_mod u.val q).symm
  have hV' : v.val = q * (v.val / q) + v.val % q := (Nat.div_add_mod v.val q).symm
  rw [hU', hV']
  exact p5FloorLemma_core hq
    ((Nat.div_lt_iff_lt_mul hq).2 u.isLt)
    ((Nat.div_lt_iff_lt_mul hq).2 v.isLt)
    (Nat.mod_lt u.val hq) (Nat.mod_lt v.val hq) h

/-- Equivalent contrapositive form of `p5FloorLemma_indep`. -/
theorem p5FloorLemma_indep' {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : 2*q ≤ p5Cyc (7*q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q) := by
  by_cases hlt : p5Cyc 7 (u.val / q) (v.val / q) < 2
  · have h2 := p5FloorLemma_indep hq u v hlt
    omega
  · omega

/-- Evaluation of the extremal residue quotient: `(2q-1)/q = 1` for `q > 0`. -/
theorem sharp_div (q : Nat) (hq : 0 < q) : (2*q - 1) / q = 1 := by
  apply Nat.div_eq_of_lt_le
  · omega
  · omega

/-- Sharpness observation: the bound `2*q` cannot be lowered to `2*q - 1`.
For every `q > 0`, the adjacent-floor numerator pair `u = 0` (floor `0`,
residue `0`) and `v = 2*q - 1` (floor `1`, maximal residue `q - 1`) has
`p5Cyc (7*q) u v = 2*q - 1`. -/
theorem p5FloorSharp (q : Nat) (hq : 0 < q) :
    ∃ u v : Fin (7*q),
      u.val / q + 1 = v.val / q ∧
      p5Cyc (7*q) u.val v.val = 2*q - 1 := by
  have h0 : 0 < 7*q := by omega
  have hv : 2*q - 1 < 7*q := by omega
  refine ⟨⟨0, h0⟩, ⟨2*q - 1, hv⟩, ?_, ?_⟩
  · have hdiv : (2*q - 1) / q = 1 := sharp_div q hq
    rw [Nat.zero_div, hdiv]
  · have hcyc := p5Cyc_eq_min_dist (n := 7*q) (a := 0) (b := 2*q - 1) h0 hv
    rw [hcyc]
    simp only [if_pos (Nat.zero_le _), Nat.sub_zero]
    have hle : 2*q - 1 ≤ 7*q - (2*q - 1) := by omega
    exact Nat.min_eq_left hle

#print axioms p5Cyc_eq_min_dist
#print axioms p5Cyc_self
#print axioms p5Cyc_lt_of_le_diff
#print axioms p5Cyc_lt_of_le_compl
#print axioms p5Cyc_lt_of_ge_diff
#print axioms p5Cyc_lt_of_ge_compl
#print axioms cases7
#print axioms qmul_add_lt_seven
#print axioms p5FloorLemma_core
#print axioms p5FloorLemma_indep
#print axioms p5FloorLemma_indep'
#print axioms sharp_div
#print axioms p5FloorSharp

end Pod5

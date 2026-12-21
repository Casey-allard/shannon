import Init
import Init.Omega
example (q e r : Nat) (hr : r < 1) (hge : q * 1 + r ≥ e * 1) (hlt : q * 1 + r - e * 1 < 1) : q = e := by omega
example (q e r : Nat) (hr : r < 7) (hge : q * 7 + r ≥ e * 7) (hlt : q * 7 + r - e * 7 < 7) : q = e := by omega
example (q e r w : Nat) (hw : w = 1) (hr : r < w) (hge : q * w + r ≥ e * w) (hlt : q * w + r - e * w < w) : q = e := by omega
example (q e r : Nat) (hr : r < 7) (hge : q * 7 + r ≥ e * 7) (hlt : q * 7 + r - e * 7 < 7) : q = e := by
  have h1 : q * 7 + r - e * 7 = (q - e) * 7 + r := by
    rw [Nat.sub_mul, Nat.add_sub_assoc (by omega : e*7 ≤ q*7)]
    omega
  rw [h1] at hlt
  by_cases hqe : q = e
  · exact hqe
  · exfalso
    have hle : e ≤ q := by omega
    have : q - e ≥ 1 := by omega
    have := Nat.mul_le_mul_right 7 this
    omega

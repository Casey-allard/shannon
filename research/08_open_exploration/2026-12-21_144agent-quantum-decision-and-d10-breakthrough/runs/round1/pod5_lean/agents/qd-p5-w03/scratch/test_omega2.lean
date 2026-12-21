import Init
import Init.Omega
example (m : Nat) (q e r w : Nat) (hw : w = 1) (hr : r < w)
    (hm : ∀ t, m.testBit t = true → t < w)
    (hge : q * w + r ≥ e * w) (hlt : q * w + r - e * w < w) : q = e := by
  rw [hw] at hr hge hlt
  omega
example (m : Nat) (q e r w : Nat) (hw : w = 1) (hr : r < w)
    (hm : ∀ t, m.testBit t = true → t < w)
    (hge : q * w + r ≥ e * w) (hlt : q * w + r - e * w < w) : q = e := by
  subst w
  omega

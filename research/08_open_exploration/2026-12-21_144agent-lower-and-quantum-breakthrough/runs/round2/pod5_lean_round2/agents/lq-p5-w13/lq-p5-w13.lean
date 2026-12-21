import Init

/-!
# p5Threshold — exact integer certified-baseline threshold table (d = 5..16)

Certified baseline:
    B = 32588407547461085 / 10^16 = 3.2588407547461085.

For dimension `d`, the minimal integer `M_d` that beats `B` in the
`M_d^(1/d)` lower-bound scale is the least integer `M` with
    M > (32588407547461085 / 10^16)^d,
equivalently the exact integer inequality
    M * 10^(16*d) > 32588407547461085^d.

Each theorem below is a closed `Nat` inequality checked purely by the Lean
kernel via `decide` (no external oracle).  The two facts per dimension are:

  lower: (M_d - 1) * 10^(16*d) < Bnum^d   (M_d - 1 does NOT beat the baseline)
  upper: Bnum^d < M_d * 10^(16*d)         (M_d DOES beat the baseline)

so `M_d - 1 < B^d < M_d`, i.e. `M_d` is exactly the least integer above `B^d`.

Note on the task message: the displayed inequalities there carried an extra
`^d` on `M_d` (`(M_d - 1)^d * 10^(16d) < Bnum^d` and
`Bnum^d < M_d^d * 10^(16d)`).  Those reduce to `M_d - 1 < B` and `B < M_d`, 
which are not the threshold statement; the first is false for every `d`
(e.g. `d = 5: 367^5 * 10^80 > 32588407547461085^5`).  The true statements
are the un-exponentiated ones above; the mis-typed literal forms are
refuted at the bottom as diagnostics.
-/

/-- Numerator of the certified baseline `B = 32588407547461085 / 10^16`. -/
def p5BaselineNum : Nat := 32588407547461085

/-- Denominator of the certified baseline, `10^16`. -/
def p5BaselineDen : Nat := 10000000000000000

/-- d = 5: 367 does not beat the baseline (`367 * 10^80 < B^5`). -/
theorem p5Threshold_d5_lower :
    (368 - 1) * 10 ^ (16 * 5) < 32588407547461085 ^ 5 := by decide

/-- d = 5: 368 beats the baseline (`B^5 < 368 * 10^80`). -/
theorem p5Threshold_d5_upper :
    32588407547461085 ^ 5 < 368 * 10 ^ (16 * 5) := by decide

/-- d = 6: 1197 does not beat the baseline (`1197 * 10^96 < B^6`). -/
theorem p5Threshold_d6_lower :
    (1198 - 1) * 10 ^ (16 * 6) < 32588407547461085 ^ 6 := by decide

/-- d = 6: 1198 beats the baseline (`B^6 < 1198 * 10^96`). -/
theorem p5Threshold_d6_upper :
    32588407547461085 ^ 6 < 1198 * 10 ^ (16 * 6) := by decide

/-- d = 7: 3903 does not beat the baseline (`3903 * 10^112 < B^7`). -/
theorem p5Threshold_d7_lower :
    (3904 - 1) * 10 ^ (16 * 7) < 32588407547461085 ^ 7 := by decide

/-- d = 7: 3904 beats the baseline (`B^7 < 3904 * 10^112`). -/
theorem p5Threshold_d7_upper :
    32588407547461085 ^ 7 < 3904 * 10 ^ (16 * 7) := by decide

/-- d = 8: 12720 does not beat the baseline (`12720 * 10^128 < B^8`). -/
theorem p5Threshold_d8_lower :
    (12721 - 1) * 10 ^ (16 * 8) < 32588407547461085 ^ 8 := by decide

/-- d = 8: 12721 beats the baseline (`B^8 < 12721 * 10^128`). -/
theorem p5Threshold_d8_upper :
    32588407547461085 ^ 8 < 12721 * 10 ^ (16 * 8) := by decide

/-- d = 9: 41454 does not beat the baseline (`41454 * 10^144 < B^9`). -/
theorem p5Threshold_d9_lower :
    (41455 - 1) * 10 ^ (16 * 9) < 32588407547461085 ^ 9 := by decide

/-- d = 9: 41455 beats the baseline (`B^9 < 41455 * 10^144`). -/
theorem p5Threshold_d9_upper :
    32588407547461085 ^ 9 < 41455 * 10 ^ (16 * 9) := by decide

/-- d = 10: 135092 does not beat the baseline (`135092 * 10^160 < B^10`). -/
theorem p5Threshold_d10_lower :
    (135093 - 1) * 10 ^ (16 * 10) < 32588407547461085 ^ 10 := by decide

/-- d = 10: 135093 beats the baseline (`B^10 < 135093 * 10^160`). -/
theorem p5Threshold_d10_upper :
    32588407547461085 ^ 10 < 135093 * 10 ^ (16 * 10) := by decide

/-- d = 11: 440245 does not beat the baseline (`440245 * 10^176 < B^11`). -/
theorem p5Threshold_d11_lower :
    (440246 - 1) * 10 ^ (16 * 11) < 32588407547461085 ^ 11 := by decide

/-- d = 11: 440246 beats the baseline (`B^11 < 440246 * 10^176`). -/
theorem p5Threshold_d11_upper :
    32588407547461085 ^ 11 < 440246 * 10 ^ (16 * 11) := by decide

/-- d = 12: 1434688 does not beat the baseline (`1434688 * 10^192 < B^12`). -/
theorem p5Threshold_d12_lower :
    (1434689 - 1) * 10 ^ (16 * 12) < 32588407547461085 ^ 12 := by decide

/-- d = 12: 1434689 beats the baseline (`B^12 < 1434689 * 10^192`). -/
theorem p5Threshold_d12_upper :
    32588407547461085 ^ 12 < 1434689 * 10 ^ (16 * 12) := by decide

/-- d = 13: 4675421 does not beat the baseline (`4675421 * 10^208 < B^13`). -/
theorem p5Threshold_d13_lower :
    (4675422 - 1) * 10 ^ (16 * 13) < 32588407547461085 ^ 13 := by decide

/-- d = 13: 4675422 beats the baseline (`B^13 < 4675422 * 10^208`). -/
theorem p5Threshold_d13_upper :
    32588407547461085 ^ 13 < 4675422 * 10 ^ (16 * 13) := by decide

/-- d = 14: 15236455 does not beat the baseline (`15236455 * 10^224 < B^14`). -/
theorem p5Threshold_d14_lower :
    (15236456 - 1) * 10 ^ (16 * 14) < 32588407547461085 ^ 14 := by decide

/-- d = 14: 15236456 beats the baseline (`B^14 < 15236456 * 10^224`). -/
theorem p5Threshold_d14_upper :
    32588407547461085 ^ 14 < 15236456 * 10 ^ (16 * 14) := by decide

/-- d = 15: 49653181 does not beat the baseline (`49653181 * 10^240 < B^15`). -/
theorem p5Threshold_d15_lower :
    (49653182 - 1) * 10 ^ (16 * 15) < 32588407547461085 ^ 15 := by decide

/-- d = 15: 49653182 beats the baseline (`B^15 < 49653182 * 10^240`). -/
theorem p5Threshold_d15_upper :
    32588407547461085 ^ 15 < 49653182 * 10 ^ (16 * 15) := by decide

/-- d = 16: 161811812 does not beat the baseline (`161811812 * 10^256 < B^16`). -/
theorem p5Threshold_d16_lower :
    (161811813 - 1) * 10 ^ (16 * 16) < 32588407547461085 ^ 16 := by decide

/-- d = 16: 161811813 beats the baseline (`B^16 < 161811813 * 10^256`). -/
theorem p5Threshold_d16_upper :
    32588407547461085 ^ 16 < 161811813 * 10 ^ (16 * 16) := by decide

/-- The full 24-fact threshold table for `d = 5..16` (pairs lower/upper). -/
theorem p5Threshold_table :
    ((368 - 1) * 10 ^ (16 * 5) < 32588407547461085 ^ 5) ∧
    (32588407547461085 ^ 5 < 368 * 10 ^ (16 * 5)) ∧
    ((1198 - 1) * 10 ^ (16 * 6) < 32588407547461085 ^ 6) ∧
    (32588407547461085 ^ 6 < 1198 * 10 ^ (16 * 6)) ∧
    ((3904 - 1) * 10 ^ (16 * 7) < 32588407547461085 ^ 7) ∧
    (32588407547461085 ^ 7 < 3904 * 10 ^ (16 * 7)) ∧
    ((12721 - 1) * 10 ^ (16 * 8) < 32588407547461085 ^ 8) ∧
    (32588407547461085 ^ 8 < 12721 * 10 ^ (16 * 8)) ∧
    ((41455 - 1) * 10 ^ (16 * 9) < 32588407547461085 ^ 9) ∧
    (32588407547461085 ^ 9 < 41455 * 10 ^ (16 * 9)) ∧
    ((135093 - 1) * 10 ^ (16 * 10) < 32588407547461085 ^ 10) ∧
    (32588407547461085 ^ 10 < 135093 * 10 ^ (16 * 10)) ∧
    ((440246 - 1) * 10 ^ (16 * 11) < 32588407547461085 ^ 11) ∧
    (32588407547461085 ^ 11 < 440246 * 10 ^ (16 * 11)) ∧
    ((1434689 - 1) * 10 ^ (16 * 12) < 32588407547461085 ^ 12) ∧
    (32588407547461085 ^ 12 < 1434689 * 10 ^ (16 * 12)) ∧
    ((4675422 - 1) * 10 ^ (16 * 13) < 32588407547461085 ^ 13) ∧
    (32588407547461085 ^ 13 < 4675422 * 10 ^ (16 * 13)) ∧
    ((15236456 - 1) * 10 ^ (16 * 14) < 32588407547461085 ^ 14) ∧
    (32588407547461085 ^ 14 < 15236456 * 10 ^ (16 * 14)) ∧
    ((49653182 - 1) * 10 ^ (16 * 15) < 32588407547461085 ^ 15) ∧
    (32588407547461085 ^ 15 < 49653182 * 10 ^ (16 * 15)) ∧
    ((161811813 - 1) * 10 ^ (16 * 16) < 32588407547461085 ^ 16) ∧
    (32588407547461085 ^ 16 < 161811813 * 10 ^ (16 * 16)) := by
  refine ⟨p5Threshold_d5_lower, p5Threshold_d5_upper, p5Threshold_d6_lower, p5Threshold_d6_upper, p5Threshold_d7_lower, p5Threshold_d7_upper,
          p5Threshold_d8_lower, p5Threshold_d8_upper, p5Threshold_d9_lower, p5Threshold_d9_upper, p5Threshold_d10_lower, p5Threshold_d10_upper,
          p5Threshold_d11_lower, p5Threshold_d11_upper, p5Threshold_d12_lower, p5Threshold_d12_upper, p5Threshold_d13_lower, p5Threshold_d13_upper,
          p5Threshold_d14_lower, p5Threshold_d14_upper, p5Threshold_d15_lower, p5Threshold_d15_upper, p5Threshold_d16_lower, p5Threshold_d16_upper⟩

/-- d = 4: 112 does **not** beat the baseline (`112 * 10^64 < B^4`).  The
    literal extra-`^d` form `112^4 * 10^64 < B^4` from the task message is
    false; the true non-improvement statement is un-exponentiated in `112`. -/
theorem p5Threshold_d4_lower :
    (113 - 1) * 10 ^ (16 * 4) < 32588407547461085 ^ 4 := by decide

/-- d = 4: `113` is the minimal integer that would beat the baseline
    (`B^4 < 113 * 10^64`). -/
theorem p5Threshold_d4_upper :
    32588407547461085 ^ 4 < 113 * 10 ^ (16 * 4) := by decide

/-- d = 4: compact restatement that `112` does not beat the baseline. -/
theorem p5Threshold_d4_noImprove :
    112 * 10 ^ 64 < 32588407547461085 ^ 4 := p5Threshold_d4_lower

/-- d = 4: the current seed `108` also does not beat the baseline. -/
theorem p5Threshold_d4_seed108 :
    108 * 10 ^ 64 < 32588407547461085 ^ 4 := by decide

/-- d = 4 facts: 112 fails, 113 suffices, the 108 seed fails. -/
theorem p5Threshold_d4_facts :
    (112 * 10 ^ 64 < 32588407547461085 ^ 4) ∧
    (32588407547461085 ^ 4 < 113 * 10 ^ 64) ∧
    (108 * 10 ^ 64 < 32588407547461085 ^ 4) := by
  exact ⟨p5Threshold_d4_noImprove, p5Threshold_d4_upper, p5Threshold_d4_seed108⟩

/-- Diagnostic (erratum): the task message's literal lower inequality with the
    extra `^d` on `M_d` is FALSE at `d = 5`: `367^5 * 10^80 > B^5`. -/
theorem p5Threshold_literal_d5_lower_refuted :
    ¬ ((368 - 1) ^ 5 * 10 ^ (16 * 5) < 32588407547461085 ^ 5) := by decide

/-- Diagnostic (erratum): the task message's literal d=4 inequality
    `112^4 * 10^64 < B^4` is FALSE. -/
theorem p5Threshold_literal_d4_refuted :
    ¬ (112 ^ 4 * 10 ^ 64 < 32588407547461085 ^ 4) := by decide

/-! ## Axiom audit: exact `#print axioms` output for every exported theorem -/

#print axioms p5Threshold_d5_lower
#print axioms p5Threshold_d5_upper
#print axioms p5Threshold_d6_lower
#print axioms p5Threshold_d6_upper
#print axioms p5Threshold_d7_lower
#print axioms p5Threshold_d7_upper
#print axioms p5Threshold_d8_lower
#print axioms p5Threshold_d8_upper
#print axioms p5Threshold_d9_lower
#print axioms p5Threshold_d9_upper
#print axioms p5Threshold_d10_lower
#print axioms p5Threshold_d10_upper
#print axioms p5Threshold_d11_lower
#print axioms p5Threshold_d11_upper
#print axioms p5Threshold_d12_lower
#print axioms p5Threshold_d12_upper
#print axioms p5Threshold_d13_lower
#print axioms p5Threshold_d13_upper
#print axioms p5Threshold_d14_lower
#print axioms p5Threshold_d14_upper
#print axioms p5Threshold_d15_lower
#print axioms p5Threshold_d15_upper
#print axioms p5Threshold_d16_lower
#print axioms p5Threshold_d16_upper
#print axioms p5Threshold_table
#print axioms p5Threshold_d4_lower
#print axioms p5Threshold_d4_upper
#print axioms p5Threshold_d4_noImprove
#print axioms p5Threshold_d4_seed108
#print axioms p5Threshold_d4_facts
#print axioms p5Threshold_literal_d5_lower_refuted
#print axioms p5Threshold_literal_d4_refuted


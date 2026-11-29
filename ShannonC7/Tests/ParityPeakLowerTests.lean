import ShannonC7.ParityPeakLower

namespace ShannonC7.Tests

-- Verify numerical targets and constants
example : c7_lower_num_parity_peak = 3258838085571675 := rfl
example : c7_lower_den_parity_peak = 1000000000000000 := rfl
example : (c7_lower_num_parity_peak : ℚ) / (c7_lower_den_parity_peak : ℚ) =
    3258838085571675 / 1000000000000000 := by
  norm_num [c7_lower_num_parity_peak, c7_lower_den_parity_peak]

-- Verify T4 automorphism, uniform T₅ / non-uniform C5, and C3 certificates
#check ShannonC7.T4_iso
#check ShannonC7.T45_nonunif_iso
#check ShannonC7.T45_pp_iso
example : (strongPowPi C7 45).IsIndepSet (J45pp_out : Set (Fin 45 → ZMod 7)) := J45pp_out_indep
example : J10pp_out.card = 27488 := J10pp_out_card
example : J10pp_in_notX1.card = 104781 := J10pp_in_notX1_card
example : J10pp_in.card = 107265 := J10pp_in_card
example : J45pp.card = 121947917749163375722991 := J45pp_card
example : J45pp_out.card = 44533418777857086691200 := J45pp_out_card
example : J45pp_in.card = 77414498971306289031791 := J45pp_in_card
example : X15.card = 49433743 := X15_card
example : X15_out_sub.card = 14046705 := X15_out_sub_card

-- Verify key intermediate layer weights
example : R15_JJ.w .B = 46990439 ∧ R15_JJ.w .N = 35275258 := ⟨R15_JJ_w.1, R15_JJ_w.2.1⟩
example : sb30_JJ_JJ.w .B = 2278775073866497 ∧ sb30_JJ_JJ.w .N = 1426756654801331 :=
  ⟨sb30_JJ_JJ_w.1, sb30_JJ_JJ_w.2.1⟩
example : sb30_JX_JX15.w .B = 2278775073866497 ∧ sb30_JX_JX15.w .N = 1434936534346585 :=
  ⟨sb30_JX_JX15_w.1, sb30_JX_JX15_w.2.1⟩
example : sb30_JX_JJ15.w .B = 2278775073866497 ∧ sb30_JX_JJ15.w .N = 1427757441424219 :=
  ⟨sb30_JX_JJ15_w.1, sb30_JX_JJ15_w.2.1⟩
example : R35_B.w .B = 834016390090402087 := R35_B_w.1
example : sb45_2.w .B = 112077037888678605433895 := sb45_2_w.1
example : sb45_3.w .B = 112077037888678605433895 := sb45_3_w.1
example : R70_B.w .B = 748904237324878412207057931629077313 := R70_B_w.1
example : R60_B.w .B = 5545626971717559029474668820641 := R60_B_w.1
example : R165.w .B = 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479 :=
  R165_w.1

-- Verify final d=660 lower bound, cardinality, strict improvements, and sharpness
example : m660Card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 660).indepNum :=
  c7_lower_parity_peak_card
example : c7_lower_num_parity_peak ^ 660 ≤ c7_lower_den_parity_peak ^ 660 * m660Card :=
  c7_lower_parity_peak_pow_le
example : (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ≤
    shannonCapacity (SimpleGraph.cycleGraph 7) :=
  shannon_capacity_c7_lower_parity_peak
example : (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) :=
  c7_lower_parity_peak_gt_m1
example : (3258838060196527 : ℝ) / (1000000000000000 : ℝ) <
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) :=
  c7_lower_parity_peak_gt_bundle_m660
example : c7_lower_den_parity_peak ^ 660 * m660Card < (c7_lower_num_parity_peak + 1) ^ 660 :=
  c7_lower_parity_peak_sharp

-- Verify axioms on core certificates and final theorems
#print axioms ShannonC7.J45pp_out_card
#print axioms ShannonC7.X15_out_sub_card
#print axioms ShannonC7.m660Card_le_pi
#print axioms ShannonC7.c7_lower_parity_peak_card
#print axioms ShannonC7.c7_lower_parity_peak_pow_le
#print axioms ShannonC7.shannon_capacity_c7_lower_parity_peak
#print axioms ShannonC7.c7_lower_parity_peak_gt_m1
#print axioms ShannonC7.c7_lower_parity_peak_gt_bundle_m660
#print axioms ShannonC7.c7_lower_parity_peak_sharp

end ShannonC7.Tests

import ShannonC7.W2BLower

/-!
  Unit & theorem regression tests for the pure-kernel `d = 660` Wave 2 Track B (`W2-B`)
  certification (`ShannonC7/W2BLower.lean`).
-/

namespace ShannonC7.Tests

#check ShannonC7.J10w2b_out_card
#check ShannonC7.J10w2b_in_notX1_card
#check ShannonC7.J10w2b_in_card
#check ShannonC7.W2BJ15Data.J15_w2b_card
#check ShannonC7.W2BJ15Data.J15_w2b_out_card
#check ShannonC7.W2BJ15Data.J15_w2b_in_card
#check ShannonC7.X15_w2b_card
#check ShannonC7.X15_out_sub_w2b_card
#check ShannonC7.J30_w2b_out_card
#check ShannonC7.J45_w2b_out_card
#check ShannonC7.c7_lower_w2b_card
#check ShannonC7.c7_lower_w2b_pow_le
#check ShannonC7.shannon_capacity_c7_lower_w2b
#check ShannonC7.c7_lower_w2b_gt_parity_peak
#check ShannonC7.c7_lower_w2b_sharp

example : ShannonC7.J10w2b_out.card = 27488 := ShannonC7.J10w2b_out_card
example : ShannonC7.J10w2b_in_notX1.card = 104785 := ShannonC7.J10w2b_in_notX1_card
example : ShannonC7.J10w2b_in.card = 107265 := ShannonC7.J10w2b_in_card
example : ShannonC7.W2BJ15Data.J15_w2b.card = 49496279 := ShannonC7.W2BJ15Data.J15_w2b_card
example : ShannonC7.W2BJ15Data.J15_w2b_out.card = 12843088 := ShannonC7.W2BJ15Data.J15_w2b_out_card
example : ShannonC7.W2BJ15Data.J15_w2b_in.card = 36653191 := ShannonC7.W2BJ15Data.J15_w2b_in_card
example : ShannonC7.X15_out_sub_w2b.card = 14046885 := ShannonC7.X15_out_sub_w2b_card
example : ShannonC7.J30_w2b_out.card = 842153256554016 := ShannonC7.J30_w2b_out_card
example : ShannonC7.J45_w2b_out.card = 44533437908687626600716 := ShannonC7.J45_w2b_out_card

example :
    (3258838151461088 : ℝ) / 1000000000000000 ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  ShannonC7.shannon_capacity_c7_lower_w2b

example :
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) :=
  ShannonC7.c7_lower_w2b_gt_parity_peak

example :
    ShannonC7.c7_lower_den_w2b ^ 660 * ShannonC7.m660Card_w2b <
      (ShannonC7.c7_lower_num_w2b + 1) ^ 660 :=
  ShannonC7.c7_lower_w2b_sharp

#print axioms ShannonC7.shannon_capacity_c7_lower_w2b
#print axioms ShannonC7.c7_lower_w2b_gt_parity_peak
#print axioms ShannonC7.c7_lower_w2b_sharp

end ShannonC7.Tests

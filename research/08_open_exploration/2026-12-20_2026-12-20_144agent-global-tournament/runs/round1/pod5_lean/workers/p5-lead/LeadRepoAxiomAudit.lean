import ShannonC7.Fekete
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.Haemers
import ShannonC7.NonPerronBarrier
import ShannonC7.SmallPowers
import ShannonC7.StructuralBounds
import ShannonC7.ComplementDuality

/-!
# Pod 5 lead axiom audit of staged copies of read-only repository modules

This module imports ONLY staged copies of read-only `ShannonC7/` modules (built by
the lead in `pod5_lean/staging` with `lake build`) and prints kernel axiom
dependencies and types for representative public theorems. It adds no new theorem
and modifies no repository file.
-/

open ShannonC7

#check shannonCapacity_tendsto
#check shannonCapacity_le_of_orthonormalRep
#check lovaszThetaC7
#check c7_upper_lovasz
#check c7_upper_rational
#check shannonCapacity_le_haemers_rank
#check haemers_minrank_c7_ge_four
#check lovaszThetaC7_not_perron
#check lovaszThetaC7_pow_not_perron
#check alpha_c7_pow1
#check alpha_c7_pow2
#check c7_upper_fracCliqueCover
#check c7_compl_upper_fracCliqueCover
#check lovaszThetaC7_mul_compl
#check card_le_prod_compl_indepNum
#check complement_duality_bottleneck
#check no_functional_le_lovasz_beats_c7

#print axioms shannonCapacity_tendsto
#print axioms shannonCapacity_le_of_orthonormalRep
#print axioms c7_upper_lovasz
#print axioms c7_upper_rational
#print axioms shannonCapacity_le_haemers_rank
#print axioms haemers_minrank_c7_ge_four
#print axioms lovaszThetaC7_not_perron
#print axioms lovaszThetaC7_pow_not_perron
#print axioms alpha_c7_pow1
#print axioms alpha_c7_pow2
#print axioms c7_upper_fracCliqueCover
#print axioms c7_compl_upper_fracCliqueCover
#print axioms lovaszThetaC7_mul_compl
#print axioms card_le_prod_compl_indepNum
#print axioms complement_duality_bottleneck
#print axioms no_functional_le_lovasz_beats_c7

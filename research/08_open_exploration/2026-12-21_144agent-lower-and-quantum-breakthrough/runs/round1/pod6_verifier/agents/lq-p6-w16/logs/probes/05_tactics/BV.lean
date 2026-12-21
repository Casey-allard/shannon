import Init
theorem t_bv : (0x0F : BitVec 8) &&& 0xF0 = 0 := by bv_decide
#print axioms t_bv

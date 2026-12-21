theorem trie_check : checkTrie trie = true := by decide

theorem flat0_valid : (flat0 trie).all valid3B = true := by decide

theorem trie_valid : ∀ a b c s, s ∈ trie a b c → Valid3 s := by
  intro a b c s hs
  have hmem : s ∈ flat0 trie := mem_flat0 hs
  have h := (List.all_eq_true.mp flat0_valid) s hmem
  exact (valid3B_iff s).mp h

theorem ann0_valid : ∀ p ∈ ann0 trie, Valid3 p.2.2.2 := by
  intro p hp
  have hm := (mem_ann0.mp hp).2
  have hm1 := (mem_ann1.mp hm).2
  have hm2 := (mem_ann2.mp hm1).2
  exact trie_valid p.1 p.2.1 p.2.2.1 p.2.2.2 hm2

theorem ann0_length : (ann0 trie).length = 1120 := by decide

theorem annPoint_pairwise :
    ((ann0 trie).map annPoint).Pairwise (fun x y => ¬ p5Z7Conflict 6 x y) := by
  have hpair : (ann0 trie).Pairwise rel0 := checkTrie_sound trie trie_valid trie_check
  exact pairwise_map_of_forall_mem hpair (fun p hp q hq hrel =>
    rel0_noConflict p q (ann0_valid p hp) (ann0_valid q hq) hrel)

theorem qdP5W05_d6_M1120_packing :
    p5Z7Packing 6 ((ann0 trie).map annPoint) ∧ ((ann0 trie).map annPoint).length = 1120 :=
  ⟨pairwise_to_packing annPoint_pairwise, ann0_length⟩

theorem qdP5W05_d6_M1120_exists :
    ∃ S : List (Z7Point 6), p5Z7Packing 6 S ∧ S.length = 1120 :=
  ⟨_, qdP5W05_d6_M1120_packing⟩

end Pod5

#print axioms Pod5.close3_enc3
#print axioms Pod5.close3_comm_valid
#print axioms Pod5.checkSame2_sound
#print axioms Pod5.checkCross2_sound
#print axioms Pod5.checkSame1_sound
#print axioms Pod5.checkCross1_sound
#print axioms Pod5.checkTrie_sound
#print axioms Pod5.rel0_noConflict
#print axioms Pod5.pairwise_to_packing
#print axioms Pod5.trie_check
#print axioms Pod5.flat0_valid
#print axioms Pod5.trie_valid
#print axioms Pod5.ann0_valid
#print axioms Pod5.ann0_length
#print axioms Pod5.annPoint_pairwise
#print axioms Pod5.qdP5W05_d6_M1120_packing
#print axioms Pod5.qdP5W05_d6_M1120_exists

"""Generate lead master Lean module: d10 M134705 full packing certificate
via 5-rectangle decomposition + w03 bitset d5 factor checker.
Usage: python3 gen_lead_master.py [--skeleton] [--out PATH]"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
AG = os.path.abspath(os.path.join(HERE, '..'))
POD = os.path.abspath(os.path.join(AG, '..'))
AG = os.path.abspath(os.path.join(HERE, '..'))
W03 = os.path.join(POD, 'qd-p5-w03', 'qd-p5-w03.lean')

skel = '--skeleton' in sys.argv
out = os.path.join(AG, 'Pod5LeadMaster.lean')
for i,a in enumerate(sys.argv):
    if a == '--out': out = sys.argv[i+1]

with open(W03) as f:
    w03 = f.read()
idx = w03.index('#print axioms')
w03body = w03[:idx].rstrip()
assert 'end QdP5W03' not in w03body.split('\n')[-1] or True
# ensure namespace closed: w03body ends with 'end QdP5W03'
if not w03body.rstrip().endswith('end QdP5W03'):
    w03body = w03body.rstrip() + '\n\nend QdP5W03'
if skel:
    w03body = w03body.replace('theorem p5Seed367_check : p5FastCheck p5Seed367 = true := by decide', 'theorem p5Seed367_check : p5FastCheck p5Seed367 = true := by sorry')

with open(os.path.join(HERE, 'd10_factors.json')) as f:
    D = json.load(f)
def enc(x): return 2401*x[0] + 343*x[1] + 49*x[2] + 7*x[3] + x[4]
names = {'H':'LH','E':'LE','B0':'LB0','C1':'LC1','F':'LF','G':'LG','Gp':'LGp'}
lists = {}
for k, ln in names.items():
    pts = sorted(D['factor_lists'][k], key=enc)
    lists[ln] = pts

def lemma_list(ln, pts):
    body = ',\n    '.join('p5Pt5 %d %d %d %d %d' % tuple(p) for p in pts)
    return 'def %s : List (Z7Point 5) :=\n  [%s]\n\ntheorem %s_length : %s.length = %d := rfl\n' % (ln, body, ln, ln, len(pts))

factor_defs = '\n'.join(lemma_list(ln, lists[ln]) for ln in ['LH','LE','LB0','LC1','LF','LG','LGp'])

chk = '{thm} : {expr} := by {tac}'
def dec(thm, expr, ind=''):
    if skel:
        return 'theorem %s : %s := by sorry' % (thm, expr)
    return 'theorem %s : %s := by decide' % (thm, expr)

factor_pack = []
for ln in ['LH','LE','LB0','LC1','LF','LG','LGp']:
    chkname = ln + '_check'
    factor_pack.append(dec(chkname, 'p5FastCheck %s = true' % ln))
    factor_pack.append('theorem %s_packing : p5Z7Packing 5 %s := p5FastCheck_sound %s %s' % (ln, ln, ln, chkname))
factor_pack_s = '\n'.join(factor_pack)

cross_specs = [
    ('cross_HE', 'LH', 'LE'),
    ('cross_HF', 'LH', 'LF'),
    ('cross_EB0', 'LE', 'LB0'),
    ('cross_C1G', 'LC1', 'LG'),
    ('cross_C1F', 'LC1', 'LF'),
    ('cross_EG', 'LE', 'LG'),
    ('cross_B0Gp', 'LB0', 'LGp'),
    ('cross_FGp', 'LF', 'LGp'),
]
cross_defs = '\n'.join(dec(nm, 'crossOK %s %s = true' % (a,b)) for nm,a,b in cross_specs)

LEAN_APPEND = r'''
namespace QdLead

open QdP5W03

/-! ### Exact rational-free Bool conflict test and list helpers -/

def adjB (a b : Nat) : Bool := decide (p5Cyc 7 a b < 2)

theorem adjB_iff (a b : Nat) : adjB a b = true ↔ p5Cyc 7 a b < 2 := by
  simp [adjB]

def confB (x y : Z7Point 5) : Bool :=
  adjB (x 0).val (y 0).val && adjB (x 1).val (y 1).val &&
  adjB (x 2).val (y 2).val && adjB (x 3).val (y 3).val &&
  adjB (x 4).val (y 4).val

theorem confB_iff (x y : Z7Point 5) :
    confB x y = true ↔ p5Z7Conflict 5 x y := by
  rw [p5Z7Conflict_five]
  simp [confB, adjB_iff, Bool.and_eq_true, and_assoc]

theorem confB_eq_false_iff (x y : Z7Point 5) :
    confB x y = false ↔ ¬ p5Z7Conflict 5 x y := by
  constructor
  · intro h hc
    have h1 : confB x y = true := (confB_iff x y).mpr hc
    rw [h] at h1
    exact Bool.noConfusion h1
  · intro hc
    cases h : confB x y with
    | false => rfl
    | true => exact absurd ((confB_iff x y).mp h) hc

def allB5 {α : Type} (p : α → Bool) : List α → Bool
  | [] => true
  | a :: as => p a && allB5 p as

theorem allB5_iff {α : Type} (p : α → Bool) (l : List α) :
    allB5 p l = true ↔ ∀ x ∈ l, p x = true := by
  induction l with
  | nil => simp [allB5]
  | cons a as ih =>
      constructor
      · intro h x hx
        rw [allB5] at h
        have h2 := (Bool.and_eq_true _ _).mp h
        rcases List.mem_cons.mp hx with rfl | hmem
        · exact h2.1
        · exact (ih.mp h2.2) x hmem
      · intro h
        rw [allB5]
        refine (Bool.and_eq_true _ _).mpr ⟨h a ?_, ?_⟩
        · simp
        · exact ih.mpr (fun x hx => h x (List.mem_cons_of_mem a hx))

def crossOK (S T : List (Z7Point 5)) : Bool :=
  allB5 (fun x => allB5 (fun y => !confB x y) T) S

theorem crossOK_iff (S T : List (Z7Point 5)) :
    crossOK S T = true ↔ ∀ x ∈ S, ∀ y ∈ T, ¬ p5Z7Conflict 5 x y := by
  simp [crossOK, allB5_iff, confB_eq_false_iff]

theorem p5Cyc_comm_fin (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5Z7Conflict_comm {d : Nat} (x y : Z7Point d) :
    p5Z7Conflict d x y ↔ p5Z7Conflict d y x := by
  constructor
  · intro h i
    rw [← p5Cyc_comm_fin (x i) (y i)]
    exact h i
  · intro h i
    rw [p5Cyc_comm_fin (x i) (y i)]
    exact h i

theorem p5Z7Conflict_self {d : Nat} (x : Z7Point d) : p5Z7Conflict d x x := by
  intro i
  exact p5Cyc7_self (x i)

/-! ### Concatenation of Z7^5 points into Z7^10 -/

def catZ {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) : Z7Point (d1 + d2) :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

theorem catZ_left {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d1) :
    catZ x y (Fin.castAdd d2 j) = x j := by
  unfold catZ
  exact Fin.addCases_left j

theorem catZ_right {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d2) :
    catZ x y (Fin.natAdd d1 j) = y j := by
  unfold catZ
  exact Fin.addCases_right j

theorem catZ_inj {d1 d2 : Nat} {x x' : Z7Point d1} {y y' : Z7Point d2}
    (h : catZ x y = catZ x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj : catZ x y (Fin.castAdd d2 j) = catZ x' y' (Fin.castAdd d2 j) := by rw [h]
    rw [catZ_left, catZ_left] at hj
    exact hj
  · funext j
    have hj : catZ x y (Fin.natAdd d1 j) = catZ x' y' (Fin.natAdd d1 j) := by rw [h]
    rw [catZ_right, catZ_right] at hj
    exact hj

theorem conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (catZ x y) (catZ x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have := h (Fin.castAdd d2 j)
      simpa [catZ, Fin.addCases_left] using this
    · intro j
      have := h (Fin.natAdd d1 j)
      simpa [catZ, Fin.addCases_right] using this
  · intro h i
    exact Fin.addCases
      (motive := fun i => p5Cyc 7 ((catZ x y) i).val ((catZ x' y') i).val < 2)
      (fun j => by simpa [catZ, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [catZ, Fin.addCases_right] using h.2 j) i

/-! ### Cartesian product rectangles in Z7^10 -/

def rectList (X Y : List (Z7Point 5)) : List (Z7Point 10) :=
  X.flatMap (fun x => Y.map (fun y => catZ x y))

theorem mem_rectList {X Y : List (Z7Point 5)} {z : Z7Point 10} :
    z ∈ rectList X Y ↔ ∃ x ∈ X, ∃ y ∈ Y, z = catZ x y := by
  simp [rectList, List.mem_flatMap, List.mem_map]
  constructor
  · rintro ⟨x, hx, y, hy, h⟩
    exact ⟨x, hx, y, hy, h.symm⟩
  · rintro ⟨x, hx, y, hy, rfl⟩
    exact ⟨x, hx, y, hy, rfl⟩

theorem length_rectList (X Y : List (Z7Point 5)) :
    (rectList X Y).length = X.length * Y.length := by
  induction X with
  | nil => simp [rectList]
  | cons a as ih =>
      simp only [rectList] at ih ⊢
      rw [List.flatMap_cons, List.length_append, List.length_map, ih, List.length_cons, Nat.succ_mul]
      omega

theorem nodup_rectList {X Y : List (Z7Point 5)} (hX : X.Nodup) (hY : Y.Nodup) :
    (rectList X Y).Nodup := by
  induction X with
  | nil => simp [rectList]
  | cons a as ih =>
      rw [List.nodup_cons] at hX
      rw [rectList]
      rw [List.flatMap_cons]
      rw [List.nodup_append]
      refine ⟨?_, ih hX.2, ?_⟩
      · exact List.Pairwise.map (fun y => catZ a y)
          (fun u v hne heq => hne (catZ_inj heq).2) hY
      · intro p hp q hq hpq
        rcases List.mem_map.mp hp with ⟨u, hu, rfl⟩
        rcases mem_rectList.mp hq with ⟨x, hx, v, hv, hqv⟩
        have hax : a = x := (catZ_inj (by rw [← hqv]; exact hpq)).1
        exact hX.1 (hax ▸ hx)

theorem rectPacking {X Y : List (Z7Point 5)}
    (hX : p5Z7Packing 5 X) (hY : p5Z7Packing 5 Y) :
    p5Z7Packing 10 (rectList X Y) := by
  constructor
  · exact nodup_rectList hX.1 hY.1
  · intro z hz w hw hzw hconf
    rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
    rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
    have hc := (conflict_cat_iff x x' y y').mp hconf
    by_cases hxx : x = x'
    · subst hxx
      have hyy : y ≠ y' := fun h => hzw (by rw [h])
      exact hY.2 y hy y' hy' hyy hc.2
    · exact hX.2 x hx x' hx' hxx hc.1

theorem rectCross {X1 Y1 X2 Y2 : List (Z7Point 5)}
    (h : crossOK X1 X2 = true ∨ crossOK Y1 Y2 = true) :
    ∀ z ∈ rectList X1 Y1, ∀ w ∈ rectList X2 Y2,
      ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
  have hc := (conflict_cat_iff x x' y y').mp hconf
  rcases h with hx12 | hy12
  · exact (crossOK_iff X1 X2).mp hx12 x hx x' hx' hc.1
  · exact (crossOK_iff Y1 Y2).mp hy12 y hy y' hy' hc.2

theorem unionPacking {S T : List (Z7Point 10)}
    (hS : p5Z7Packing 10 S) (hT : p5Z7Packing 10 T)
    (hcross : ∀ z ∈ S, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w) :
    p5Z7Packing 10 (S ++ T) := by
  constructor
  · rw [List.nodup_append]
    refine ⟨hS.1, hT.1, ?_⟩
    intro z hz w hw heq
    subst heq
    exact hcross z hz z hw (p5Z7Conflict_self z)
  · intro z hz w hw hzw hconf
    rcases List.mem_append.mp hz with hz | hz <;>
      rcases List.mem_append.mp hw with hw | hw
    · exact hS.2 z hz w hw hzw hconf
    · exact hcross z hz w hw hconf
    · exact hcross w hw z hz ((p5Z7Conflict_comm w z).mpr hconf)
    · exact hT.2 z hz w hw hzw hconf

theorem cross_append_left {S1 S2 T : List (Z7Point 10)}
    (h1 : ∀ z ∈ S1, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w)
    (h2 : ∀ z ∈ S2, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ S1 ++ S2, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  rcases List.mem_append.mp hz with hz | hz
  · exact h1 z hz w hw
  · exact h2 z hz w hw

theorem cross_append_right {S T1 T2 : List (Z7Point 10)}
    (h1 : ∀ z ∈ S, ∀ w ∈ T1, ¬ p5Z7Conflict 10 z w)
    (h2 : ∀ z ∈ S, ∀ w ∈ T2, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ S, ∀ w ∈ T1 ++ T2, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  rcases List.mem_append.mp hw with hw | hw
  · exact h1 z hz w hw
  · exact h2 z hz w hw

/-! ### Concrete exact factor sets from the d10 M=134705 seed -/

FACTOR_DEFS

/-! ### Kernel-checked factor packings -/

FACTOR_PACK

/-! ### Kernel-checked cross-nonconflict facts -/

CROSS_DEFS

/-! ### Five-rectangle assembly -/

def rectHH : List (Z7Point 10) := rectList LH LH
def rectEC1 : List (Z7Point 10) := rectList LE LC1
def rectB0E : List (Z7Point 10) := rectList LB0 LE
def rectFG : List (Z7Point 10) := rectList LF LG
def rectGpF : List (Z7Point 10) := rectList LGp LF

theorem rectHH_packing : p5Z7Packing 10 rectHH :=
  rectPacking LH_packing LH_packing
theorem rectEC1_packing : p5Z7Packing 10 rectEC1 :=
  rectPacking LE_packing LC1_packing
theorem rectB0E_packing : p5Z7Packing 10 rectB0E :=
  rectPacking LB0_packing LE_packing
theorem rectFG_packing : p5Z7Packing 10 rectFG :=
  rectPacking LF_packing LG_packing
theorem rectGpF_packing : p5Z7Packing 10 rectGpF :=
  rectPacking LGp_packing LF_packing

theorem rc_1_2 : ∀ z ∈ rectHH, ∀ w ∈ rectEC1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_HE)
theorem rc_1_3 : ∀ z ∈ rectHH, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_HE)
theorem rc_1_4 : ∀ z ∈ rectHH, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_HF)
theorem rc_1_5 : ∀ z ∈ rectHH, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_HF)
theorem rc_2_3 : ∀ z ∈ rectEC1, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_EB0)
theorem rc_2_4 : ∀ z ∈ rectEC1, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_C1G)
theorem rc_2_5 : ∀ z ∈ rectEC1, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_C1F)
theorem rc_3_4 : ∀ z ∈ rectB0E, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_EG)
theorem rc_3_5 : ∀ z ∈ rectB0E, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_B0Gp)
theorem rc_4_5 : ∀ z ∈ rectFG, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_FGp)

def U12 : List (Z7Point 10) := rectHH ++ rectEC1
theorem U12_packing : p5Z7Packing 10 U12 :=
  unionPacking rectHH_packing rectEC1_packing rc_1_2

theorem U12_cross_3 : ∀ z ∈ U12, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  cross_append_left rc_1_3 rc_2_3
def U123 : List (Z7Point 10) := U12 ++ rectB0E
theorem U123_packing : p5Z7Packing 10 U123 :=
  unionPacking U12_packing rectB0E_packing U12_cross_3

theorem U123_cross_4 : ∀ z ∈ U123, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  have hz' : z ∈ (rectHH ++ rectEC1) ++ rectB0E := hz
  rcases List.mem_append.mp hz' with hz12 | hz3
  · rcases List.mem_append.mp hz12 with hz1 | hz2
    · exact rc_1_4 z hz1 w hw
    · exact rc_2_4 z hz2 w hw
  · exact rc_3_4 z hz3 w hw
def U1234 : List (Z7Point 10) := U123 ++ rectFG
theorem U1234_packing : p5Z7Packing 10 U1234 :=
  unionPacking U123_packing rectFG_packing U123_cross_4

theorem U1234_cross_5 : ∀ z ∈ U1234, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  have hz' : z ∈ ((rectHH ++ rectEC1) ++ rectB0E) ++ rectFG := hz
  rcases List.mem_append.mp hz' with hz123 | hz4
  · rcases List.mem_append.mp hz123 with hz12 | hz3
    · rcases List.mem_append.mp hz12 with hz1 | hz2
      · exact rc_1_5 z hz1 w hw
      · exact rc_2_5 z hz2 w hw
    · exact rc_3_5 z hz3 w hw
  · exact rc_4_5 z hz4 w hw
def d10List : List (Z7Point 10) := U1234 ++ rectGpF
theorem d10_packing : p5Z7Packing 10 d10List :=
  unionPacking U1234_packing rectGpF_packing U1234_cross_5

theorem d10List_length : d10List.length = 134705 := by
  simp [d10List, U1234, U123, U12, rectHH, rectEC1, rectB0E, rectFG, rectGpF,
    length_rectList, List.length_append,
    LH_length, LE_length, LB0_length, LC1_length, LF_length, LG_length, LGp_length]

theorem d10_M134705_exists :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 134705 :=
  ⟨d10List, d10_packing, d10List_length⟩

/-! ### Axiom audit for lead-selected declarations -/

#print axioms QdLead.crossOK_iff
#print axioms QdLead.conflict_cat_iff
#print axioms QdLead.rectPacking
#print axioms QdLead.rectCross
#print axioms QdLead.unionPacking
#print axioms QdLead.LH_check
#print axioms QdLead.LE_check
#print axioms QdLead.LB0_check
#print axioms QdLead.LC1_check
#print axioms QdLead.LF_check
#print axioms QdLead.LG_check
#print axioms QdLead.LGp_check
#print axioms QdLead.LH_packing
#print axioms QdLead.LE_packing
#print axioms QdLead.LB0_packing
#print axioms QdLead.LC1_packing
#print axioms QdLead.LF_packing
#print axioms QdLead.LG_packing
#print axioms QdLead.LGp_packing
#print axioms QdLead.cross_HE
#print axioms QdLead.cross_HF
#print axioms QdLead.cross_EB0
#print axioms QdLead.cross_C1G
#print axioms QdLead.cross_C1F
#print axioms QdLead.cross_EG
#print axioms QdLead.cross_B0Gp
#print axioms QdLead.cross_FGp
#print axioms QdLead.rectHH_packing
#print axioms QdLead.rectEC1_packing
#print axioms QdLead.rectB0E_packing
#print axioms QdLead.rectFG_packing
#print axioms QdLead.rectGpF_packing
#print axioms QdLead.U12_packing
#print axioms QdLead.U123_packing
#print axioms QdLead.U1234_packing
#print axioms QdLead.d10_packing
#print axioms QdLead.d10List_length
#print axioms QdLead.d10_M134705_exists

end QdLead
'''

app = LEAN_APPEND.replace('FACTOR_DEFS', factor_defs).replace('FACTOR_PACK', factor_pack_s).replace('CROSS_DEFS', cross_defs)
src = w03body + '\n' + app
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, 'w') as f:
    f.write(src)
print('wrote', out, len(src), 'skeleton' if skel else 'full')

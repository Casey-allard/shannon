#!/usr/bin/env python3
"""Generate the fast-compiling scoped primary qd-p5-w08.lean.

It contains:
- QdP5W03 bitset checker definitions/soundness (no full 367 kernel check),
- Pod5Comp composition library,
- explicit exact five-rectangle factor lists and lengths (rfl),
- kernel checks of the small factors E,F,G,Gp and small cross pairs E-G,F-Gp,
- a conditional reduction theorem: assuming the remaining factor packings and
  cross pairs, the five-rectangle union is a 134705-point Z7^10 packing.
The full-concrete attempt is preserved in analysis/full_d10_attempt.lean.txt and
documented honestly in README/submission.
"""
import json, os, collections, hashlib
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
POD=os.path.abspath(os.path.join(HERE,'..'))
def load(p):
    with open(p,encoding='utf-8') as f: return f.read()
with open(os.path.join(CAMP,'seeds','d5_M367.txt')) as f:
    d5=[tuple(map(int,l.split())) for l in f if l.strip()]
with open(os.path.join(CAMP,'seeds','d10_M134705.json')) as f:
    d10=json.load(f)
with open(os.path.join(CAMP,'seeds','d10_M134705.json'),'rb') as f:
    seedsha=hashlib.sha256(f.read()).hexdigest()
A=set(d5); pts=[tuple(p) for p in d10['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
H={a for a in A if len(rows[a])==363}; E=A-H
C1=rows[next(iter(E))]; assert all(rows[e]==C1 for e in E)
B0={r for r in rows if rows[r]==E}
F={r for r in rows if len(rows[r])==9}; G=rows[next(iter(F))]; assert all(rows[f]==G for f in F)
Gp={r for r in rows if len(rows[r])==4 and rows[r]!=E}
assert (len(H),len(E),len(C1),len(B0),len(F),len(G),len(Gp))==(363,4,358,358,4,9,9)
U=set()
for A1,A2 in [(H,H),(E,C1),(B0,E),(F,G),(Gp,F)]:
    for a in A1:
        for b in A2: U.add(a+b)
assert U==set(pts)
w03src=load(os.path.join(POD,'qd-p5-w03','qd-p5-w03.lean'))
w06src=load(os.path.join(POD,'qd-p5-w06','qd-p5-w06.lean'))
def strip_imports(s):
    lines=s.splitlines(); out=[]; started=False
    for ln in lines:
        if not started and (ln.startswith('import ') or ln.strip()==''): continue
        started=True; out.append(ln)
    return '\n'.join(out)
# w03 prefix up to full seed data
marker3='/-! ## The full seed'
i3=w03src.index(marker3)
w03_code=strip_imports(w03src[:i3]).rstrip()+'\n\nend QdP5W03\n'
i6=w06src.index('#print axioms')
w06_code=strip_imports(w06src[:i6]).split('-- Axiom audit')[0].rstrip()+'\n'
prints6=[ln for ln in w06src.splitlines() if ln.startswith('#print axioms')]
def lit(p): return f"QdP5W03.p5Pt5 {p[0]} {p[1]} {p[2]} {p[3]} {p[4]}"
def emit(name,S):
    xs=sorted(S); body=',\n    '.join(lit(x) for x in xs)
    return f"def {name} : List Z5 :=\n  [\n    {body}\n  ]\n"
data='\n'.join(emit(n,S) for n,S in [('sH',H),('sE',E),('sC1',C1),('sB0',B0),('sF',F),('sG',G),('sGp',Gp)])
header='''import Init
import Init.Omega

/-!
qd-p5-w08.lean — scoped fast-compiling Lean 4.32.2 primary.

The full five-rectangle decomposition
  S = (H x H) u (E x C1) u (B0 x E) u (F x G) u (Gp x F)
is exact in Python (union equals all 134705 seed points).  This primary
kernel-checks: the small factors E,F,G,Gp are packings; the small cross pairs
E-G and F-Gp are zero-conflict; lengths of all explicit factor lists; and a
conditional reduction theorem showing the remaining large finite hypotheses
suffice for a full Z7^10 packing of length 134705.

The concrete full-d10 attempt was measured at 312 s wall / 49 s sys without
finishing its last #print axioms collection under extreme shared-machine load
(load average ~250-300); it is preserved under analysis/ and honestly not
claimed in this primary.  Only Init and Init.Omega are imported.
-/

'''
ours=r'''
namespace QdP5W08

abbrev Z5 := Pod5Comp.Z7Point 5

theorem cyc7_eq (a b : Fin 7) :
    QdP5W03.p5Cyc 7 a.val b.val = Pod5Comp.cyc 7 a.val b.val := by
  revert a b
  decide

theorem conflict_iff_comp (d : Nat) (x y : Fin d → Fin 7) :
    QdP5W03.p5Z7Conflict d x y ↔ Pod5Comp.z7Conflict d x y := by
  unfold QdP5W03.p5Z7Conflict Pod5Comp.z7Conflict
  constructor
  · intro h i
    have hi := h i
    rw [cyc7_eq (x i) (y i)] at hi
    exact hi
  · intro h i
    have hi := h i
    rw [← cyc7_eq (x i) (y i)] at hi
    exact hi

theorem packing_of_w03 {d : Nat} {S : List (Fin d → Fin 7)}
    (h : QdP5W03.p5Z7Packing d S) : Pod5Comp.z7Packing d S := by
  refine ⟨h.1, ?_⟩
  intro x hx y hy hne hc
  exact h.2 x hx y hy hne ((conflict_iff_comp d x y).mpr hc)

theorem cross_to_comp {A B : List Z5}
    (h : ∀ x ∈ A, ∀ y ∈ B, ¬ QdP5W03.p5Z7Conflict 5 x y) :
    ∀ x ∈ A, ∀ y ∈ B, ¬ Pod5Comp.z7Conflict 5 x y := by
  intro x hx y hy hc
  exact h x hx y hy ((conflict_iff_comp 5 x y).mpr hc)

def p5CrossOK (A B : List Z5) : Bool :=
  ((QdP5W03.p5Conflicts A &&& QdP5W03.p5Bits B) == 0) &&
  ((QdP5W03.p5Bits A &&& QdP5W03.p5Bits B) == 0)

theorem p5CrossOK_sound {A B : List Z5} (h : p5CrossOK A B = true) :
    ∀ x ∈ A, ∀ y ∈ B, ¬ QdP5W03.p5Z7Conflict 5 x y := by
  unfold p5CrossOK at h
  rw [Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := h
  have hz1 : QdP5W03.p5Conflicts A &&& QdP5W03.p5Bits B = 0 := beq_iff_eq.mp h1
  have hz2 : QdP5W03.p5Bits A &&& QdP5W03.p5Bits B = 0 := beq_iff_eq.mp h2
  intro x hx y hy hconf
  by_cases hxy : x = y
  · subst hxy
    have ha : (QdP5W03.p5Bits A).testBit (QdP5W03.p5Enc x) = true :=
      (QdP5W03.p5Bits_spec A (QdP5W03.p5Enc x)).mpr ⟨x, hx, rfl⟩
    have hb : (QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc x) = true :=
      (QdP5W03.p5Bits_spec B (QdP5W03.p5Enc x)).mpr ⟨x, hy, rfl⟩
    have hand : (QdP5W03.p5Bits A &&& QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc x) = true := by
      rw [Nat.testBit_and, ha, hb]; rfl
    rw [hz2, Nat.zero_testBit] at hand
    exact Bool.noConfusion hand
  · have hb : (QdP5W03.p5Ball x).testBit (QdP5W03.p5Enc y) = true :=
      (QdP5W03.p5Ball_testBit x y).mpr hconf
    have hne : QdP5W03.p5Enc x ≠ QdP5W03.p5Enc y := fun he => hxy (QdP5W03.p5Enc_inj x y he)
    have hc : (QdP5W03.p5Conflicts A).testBit (QdP5W03.p5Enc y) = true :=
      (QdP5W03.p5Conflicts_spec A (QdP5W03.p5Enc y)).mpr ⟨x, hx, hb, hne⟩
    have hbits : (QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc y) = true :=
      (QdP5W03.p5Bits_spec B (QdP5W03.p5Enc y)).mpr ⟨y, hy, rfl⟩
    have hand : (QdP5W03.p5Conflicts A &&& QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc y) = true := by
      rw [Nat.testBit_and, hc, hbits]; rfl
    rw [hz1, Nat.zero_testBit] at hand
    exact Bool.noConfusion hand
'''
tail=r'''
theorem sE_length : sE.length = 4 := rfl
theorem sF_length : sF.length = 4 := rfl
theorem sG_length : sG.length = 9 := rfl
theorem sGp_length : sGp.length = 9 := rfl
theorem sH_length : sH.length = 363 := rfl
theorem sC1_length : sC1.length = 358 := rfl
theorem sB0_length : sB0.length = 358 := rfl

theorem sE_check : QdP5W03.p5FastCheck sE = true := by decide
theorem sF_check : QdP5W03.p5FastCheck sF = true := by decide
theorem sG_check : QdP5W03.p5FastCheck sG = true := by decide
theorem sGp_check : QdP5W03.p5FastCheck sGp = true := by decide

theorem sE_pack : Pod5Comp.z7Packing 5 sE :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sE sE_check)
theorem sF_pack : Pod5Comp.z7Packing 5 sF :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sF sF_check)
theorem sG_pack : Pod5Comp.z7Packing 5 sG :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sG sG_check)
theorem sGp_pack : Pod5Comp.z7Packing 5 sGp :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sGp sGp_check)

theorem EG_check : p5CrossOK sE sG = true := by decide
theorem FGp_check : p5CrossOK sF sGp = true := by decide

theorem EG_cross : ∀ x ∈ sE, ∀ y ∈ sG, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (p5CrossOK_sound EG_check)
theorem FGp_cross : ∀ x ∈ sF, ∀ y ∈ sGp, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (p5CrossOK_sound FGp_check)

def pieces : List (List (Pod5Comp.Z7Point 5) × List (Pod5Comp.Z7Point 5)) :=
  [(sH, sH), (sE, sC1), (sB0, sE), (sF, sG), (sGp, sF)]

theorem flatten_five_length {α : Type} (a b c d e : List α) :
    ([a,b,c,d,e] : List (List α)).flatten.length =
      a.length + b.length + c.length + d.length + e.length := by
  simp [List.flatten]
  omega

theorem rectUnion_five_length (H E C1 B0 F G Gp : List (Pod5Comp.Z7Point 5)) :
    (Pod5Comp.rectUnion [(H,H),(E,C1),(B0,E),(F,G),(Gp,F)]).length =
      H.length * H.length + E.length * C1.length + B0.length * E.length +
      F.length * G.length + Gp.length * F.length := by
  have hm : ([(H,H),(E,C1),(B0,E),(F,G),(Gp,F)].map Pod5Comp.rectList) =
      [Pod5Comp.prodList H H, Pod5Comp.prodList E C1, Pod5Comp.prodList B0 E,
       Pod5Comp.prodList F G, Pod5Comp.prodList Gp F] := rfl
  rw [Pod5Comp.rectUnion, hm, flatten_five_length,
      Pod5Comp.prodList_length H H, Pod5Comp.prodList_length E C1,
      Pod5Comp.prodList_length B0 E, Pod5Comp.prodList_length F G,
      Pod5Comp.prodList_length Gp F]

theorem sD10_length :
    (Pod5Comp.rectUnion pieces).length = 134705 := by
  have h : (Pod5Comp.rectUnion pieces).length =
      sH.length * sH.length + sE.length * sC1.length + sB0.length * sE.length +
      sF.length * sG.length + sGp.length * sF.length :=
    rectUnion_five_length sH sE sC1 sB0 sF sG sGp
  rw [h, sH_length, sE_length, sC1_length, sB0_length, sF_length, sG_length, sGp_length]

/-- Conditional reduction theorem: the remaining large finite obligations
(hH, hC1, hB0 and the six large cross-nonconflict pairs) imply the full
134705-point Z7^10 packing for the exact five-rectangle decomposition. -/
theorem qdP5W08_d10_reduction
    (hH : Pod5Comp.z7Packing 5 sH)
    (hC1 : Pod5Comp.z7Packing 5 sC1)
    (hB0 : Pod5Comp.z7Packing 5 sB0)
    (hHE : ∀ x ∈ sH, ∀ y ∈ sE, ¬ Pod5Comp.z7Conflict 5 x y)
    (hHF : ∀ x ∈ sH, ∀ y ∈ sF, ¬ Pod5Comp.z7Conflict 5 x y)
    (hEB0 : ∀ x ∈ sE, ∀ y ∈ sB0, ¬ Pod5Comp.z7Conflict 5 x y)
    (hC1G : ∀ x ∈ sC1, ∀ y ∈ sG, ¬ Pod5Comp.z7Conflict 5 x y)
    (hC1F : ∀ x ∈ sC1, ∀ y ∈ sF, ¬ Pod5Comp.z7Conflict 5 x y)
    (hB0Gp : ∀ x ∈ sB0, ∀ y ∈ sGp, ¬ Pod5Comp.z7Conflict 5 x y) :
    Pod5Comp.z7Packing 10 (Pod5Comp.rectUnion pieces) ∧
    (Pod5Comp.rectUnion pieces).length = 134705 := by
  have hmeth : ∀ p ∈ pieces, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2 := by
    intro p hp
    simp only [pieces, List.mem_cons, List.not_mem_nil, or_false] at hp
    rcases hp with rfl | rfl | rfl | rfl | rfl
    · exact ⟨hH, hH⟩
    · exact ⟨sE_pack, hC1⟩
    · exact ⟨hB0, sE_pack⟩
    · exact ⟨sF_pack, sG_pack⟩
    · exact ⟨sGp_pack, sF_pack⟩
  have hpair : pieces.Pairwise Pod5Comp.rectNonconflict := by
    rw [show pieces = [(sH,sH),(sE,sC1),(sB0,sE),(sF,sG),(sGp,sF)] from rfl]
    refine List.pairwise_cons.mpr ⟨?_, ?_⟩
    · intro q hq
      simp only [List.mem_cons, List.not_mem_nil, or_false] at hq
      rcases hq with rfl | rfl | rfl | rfl
      · exact Pod5Comp.rectNonconflict_of_left hHE
      · exact Pod5Comp.rectNonconflict_of_right hHE
      · exact Pod5Comp.rectNonconflict_of_left hHF
      · exact Pod5Comp.rectNonconflict_of_right hHF
    · refine List.pairwise_cons.mpr ⟨?_, ?_⟩
      · intro q hq
        simp only [List.mem_cons, List.not_mem_nil, or_false] at hq
        rcases hq with rfl | rfl | rfl
        · exact Pod5Comp.rectNonconflict_of_left hEB0
        · exact Pod5Comp.rectNonconflict_of_right hC1G
        · exact Pod5Comp.rectNonconflict_of_right hC1F
      · refine List.pairwise_cons.mpr ⟨?_, ?_⟩
        · intro q hq
          simp only [List.mem_cons, List.not_mem_nil, or_false] at hq
          rcases hq with rfl | rfl
          · exact Pod5Comp.rectNonconflict_of_right EG_cross
          · exact Pod5Comp.rectNonconflict_of_left hB0Gp
        · refine List.pairwise_cons.mpr ⟨?_, ?_⟩
          · intro q hq
            simp only [List.mem_cons, List.not_mem_nil, or_false] at hq
            rcases hq with rfl
            exact Pod5Comp.rectNonconflict_of_left FGp_cross
          · refine List.pairwise_cons.mpr ⟨?_, ?_⟩
            · intro q hq
              exact (List.not_mem_nil hq).elim
            · exact List.Pairwise.nil
  exact ⟨Pod5Comp.z7Packing_rectUnion pieces hmeth hpair, sD10_length⟩

end QdP5W08
'''
our_prints=['QdP5W08.conflict_iff_comp','QdP5W08.packing_of_w03','QdP5W08.cross_to_comp',
 'QdP5W08.p5CrossOK_sound','QdP5W08.sE_check','QdP5W08.sF_check','QdP5W08.sG_check','QdP5W08.sGp_check',
 'QdP5W08.sE_pack','QdP5W08.sF_pack','QdP5W08.sG_pack','QdP5W08.sGp_pack',
 'QdP5W08.EG_check','QdP5W08.FGp_check','QdP5W08.EG_cross','QdP5W08.FGp_cross',
 'QdP5W08.rectUnion_five_length','QdP5W08.sD10_length','QdP5W08.qdP5W08_d10_reduction']
full=header+w03_code+'\n'+w06_code+'\n'+ours+'\n'+data+'\n'+tail+'\n'
full+='\n'.join('#print axioms '+n for n in our_prints)+'\n'
with open(os.path.join(HERE,'qd-p5-w08.lean'),'w',encoding='utf-8') as f: f.write(full)
print('wrote primary lines',len(full.splitlines()),'bytes',len(full.encode()))

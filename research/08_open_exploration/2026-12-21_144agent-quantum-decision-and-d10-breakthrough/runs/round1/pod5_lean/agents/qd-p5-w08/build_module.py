#!/usr/bin/env python3
"""Generate standalone qd-p5-w08.lean: w03 bitset checker + w06 composition
lemmas + exact 5-rectangle d10 M=134705 certificate."""
import json, os, collections, hashlib, re

HERE = os.path.dirname(os.path.abspath(__file__))
CAMP = os.path.abspath(os.path.join(HERE, '..','..','..','..','..'))
POD = os.path.abspath(os.path.join(HERE, '..'))

def load(p):
    with open(p, 'r', encoding='utf-8') as f: return f.read()

with open(os.path.join(CAMP,'seeds','d5_M367.txt')) as f:
    d5 = [tuple(map(int,l.split())) for l in f if l.strip()]
with open(os.path.join(CAMP,'seeds','d10_M134705.json')) as f:
    d10 = json.load(f)
A = set(d5)
pts = [tuple(p) for p in d10['points']]
assert len(pts)==134705 and len(set(pts))==134705
rows = collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
H = {a for a in A if len(rows[a])==363}
E = A - H
C1 = rows[next(iter(E))]; assert all(rows[e]==C1 for e in E)
B0 = {r for r in rows if rows[r]==E}
F = {r for r in rows if len(rows[r])==9}
G = rows[next(iter(F))]; assert all(rows[f]==G for f in F)
Gp = {r for r in rows if len(rows[r])==4 and rows[r]!=E}
A_ = A
# X = A + (0,0,0,6,0)
X = {tuple((a[i] + (0,0,0,6,0)[i]) % 7 for i in range(5)) for a in A}
assert (len(H),len(E),len(C1),len(B0),len(F),len(G),len(Gp),len(X)) == (363,4,358,358,4,9,9,367)
assert set(G)|set(Gp) <= X and set(C1)<=X and set(B0)<=X
assert H.isdisjoint(E) and C1.isdisjoint(G) and B0.isdisjoint(Gp)
# verify 5-rectangle cover exactly equals seed
U=set()
for A1,A2 in [(H,H),(E,C1),(B0,E),(F,G),(Gp,F)]:
    for a in A1:
        for b in A2: U.add(a+b)
assert U==set(pts), (len(U),len(set(pts)))
# verify cross zero-conflict for the 5 explicit check pairs
def cyc(a,b): return min((a-b)%7,(b-a)%7)
def near(a,b): return all(cyc(a[i],b[i])<=1 for i in range(5))
for nm,S,T in [('HF',H,F),('EB0',E,B0),('C1F',C1,F),('EG',E,G),('FGp',F,Gp),
               ('HE',H,E),('C1G',C1,G),('B0Gp',B0,Gp)]:
    assert all(not near(a,b) for a in S for b in T), nm
with open(os.path.join(CAMP,'seeds','d10_M134705.json'),'rb') as _f: _h=hashlib.sha256(_f.read()).hexdigest()
print('decomposition verified; seed sha256', _h)

# ---- extract w03 / w06 code without imports / print lines ----
w03src = load(os.path.join(POD,'qd-p5-w03','qd-p5-w03.lean'))
w06src = load(os.path.join(POD,'qd-p5-w06','qd-p5-w06.lean'))
def strip_imports(s):
    lines=s.splitlines()
    out=[]; started=False
    for ln in lines:
        if not started and (ln.startswith('import ') or ln.strip()==''):
            continue
        started=True; out.append(ln)
    return '\n'.join(out)
idx3 = w03src.index('#print axioms')
w03_code = strip_imports(w03src[:idx3]).rstrip()+'\n\nend QdP5W03\n'
idx6 = w06src.index('#print axioms')
w06_code = strip_imports(w06src[:idx6]).split('-- Axiom audit')[0].rstrip()+'\n'
# note: w06 Axiom audit comment precedes prints; stripped above with the comment
prints = [ln for ln in w03src.splitlines() if ln.startswith('#print axioms')]
prints += [ln for ln in w06src.splitlines() if ln.startswith('#print axioms')]
# dedupe preserving order
seen=set(); prints=[p for p in prints if not (p in seen or seen.add(p))]

def p5lit(p):
    return f"QdP5W03.p5Pt5 {p[0]} {p[1]} {p[2]} {p[3]} {p[4]}"

def emit_list(name, S):
    xs = sorted(S)
    body = ',\n    '.join(p5lit(x) for x in xs)
    return f"def {name} : List Z5 :=\n  [\n    {body}\n  ]\n"

data = '\n'.join(emit_list(nm,S) for nm,S in [('sH',H),('sE',E),('sC1',C1),('sB0',B0),('sF',F),('sG',G),('sGp',Gp),('sX',X)])

lengths = f"""
theorem sH_length : sH.length = 363 := rfl
theorem sE_length : sE.length = 4 := rfl
theorem sC1_length : sC1.length = 358 := rfl
theorem sB0_length : sB0.length = 358 := rfl
theorem sF_length : sF.length = 4 := rfl
theorem sG_length : sG.length = 9 := rfl
theorem sGp_length : sGp.length = 9 := rfl
theorem sX_length : sX.length = 367 := rfl
"""

ours = r'''
namespace QdP5W08

abbrev Z5 := QdP5W03.Z7Point 5

def sA : List Z5 := QdP5W03.p5Seed367

/-! ## Bridge between the two definitionally equal conflict predicates -/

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

theorem sA_pack : Pod5Comp.z7Packing 5 sA :=
  packing_of_w03 QdP5W03.p5Seed367_packing

/-! ## Bitset subset and disjointness checkers -/

def subsetBits (S T : List Z5) : Bool :=
  ((QdP5W03.p5Bits S &&& QdP5W03.p5Bits T) == QdP5W03.p5Bits S)

theorem subsetBits_sound {S T : List Z5} (h : subsetBits S T = true) :
    ∀ x ∈ S, x ∈ T := by
  unfold subsetBits at h
  have hz : QdP5W03.p5Bits S &&& QdP5W03.p5Bits T = QdP5W03.p5Bits S := beq_iff_eq.mp h
  intro x hx
  have hbitS : (QdP5W03.p5Bits S).testBit (QdP5W03.p5Enc x) = true :=
    (QdP5W03.p5Bits_spec S (QdP5W03.p5Enc x)).mpr ⟨x, hx, rfl⟩
  have hbitAnd : (QdP5W03.p5Bits S &&& QdP5W03.p5Bits T).testBit (QdP5W03.p5Enc x) = true := by
    rw [hz]; exact hbitS
  rw [Nat.testBit_and] at hbitAnd
  have hbitT : (QdP5W03.p5Bits T).testBit (QdP5W03.p5Enc x) = true := by
    rw [hbitS] at hbitAnd
    simpa using hbitAnd
  rcases (QdP5W03.p5Bits_spec T (QdP5W03.p5Enc x)).mp hbitT with ⟨y, hy, he⟩
  have hyx : y = x := QdP5W03.p5Enc_inj y x he
  simpa [hyx] using hy

def disjointBits (S T : List Z5) : Bool :=
  ((QdP5W03.p5Bits S &&& QdP5W03.p5Bits T) == 0)

theorem disjointBits_sound {S T : List Z5} (h : disjointBits S T = true) :
    ∀ x ∈ S, ∀ y ∈ T, x ≠ y := by
  unfold disjointBits at h
  have hz : QdP5W03.p5Bits S &&& QdP5W03.p5Bits T = 0 := beq_iff_eq.mp h
  intro x hx y hy heq
  subst heq
  have hbS : (QdP5W03.p5Bits S).testBit (QdP5W03.p5Enc y) = true :=
    (QdP5W03.p5Bits_spec S (QdP5W03.p5Enc y)).mpr ⟨y, hx, rfl⟩
  have hbT : (QdP5W03.p5Bits T).testBit (QdP5W03.p5Enc y) = true :=
    (QdP5W03.p5Bits_spec T (QdP5W03.p5Enc y)).mpr ⟨y, hy, rfl⟩
  have hand : (QdP5W03.p5Bits S &&& QdP5W03.p5Bits T).testBit (QdP5W03.p5Enc y) = true := by
    rw [Nat.testBit_and, hbS, hbT]; rfl
  rw [hz, Nat.zero_testBit] at hand
  exact Bool.noConfusion hand

/-! ## Bitset cross-nonconflict checker -/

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
    have ha : (QdP5W03.p5Bits A).testBit (QdP5W03.p5Enc y) = true :=
      (QdP5W03.p5Bits_spec A (QdP5W03.p5Enc y)).mpr ⟨y, hx, rfl⟩
    have hb : (QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc y) = true :=
      (QdP5W03.p5Bits_spec B (QdP5W03.p5Enc y)).mpr ⟨y, hy, rfl⟩
    have hand : (QdP5W03.p5Bits A &&& QdP5W03.p5Bits B).testBit (QdP5W03.p5Enc y) = true := by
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

/-! ## Nodup and subset packing lemmas -/

theorem nodup_of_sorted {T : List Z5}
    (h : QdP5W03.p5Sorted (T.map QdP5W03.p5EncSort) = true) : T.Nodup :=
  QdP5W03.nodup_map_inj_sort T (QdP5W03.p5Sorted_nodup (T.map QdP5W03.p5EncSort) h)

theorem z7Packing_of_subset {d : Nat} {S T : List (Fin d → Fin 7)}
    (hS : Pod5Comp.z7Packing d S) (hsub : ∀ x ∈ T, x ∈ S) (hT : T.Nodup) :
    Pod5Comp.z7Packing d T := by
  refine ⟨hT, ?_⟩
  intro x hx y hy hne hc
  exact hS.2 x (hsub x hx) y (hsub y hy) hne hc

theorem cross_of_packing {d : Nat} {S A B : List (Fin d → Fin 7)}
    (hS : Pod5Comp.z7Packing d S)
    (hA : ∀ x ∈ A, x ∈ S) (hB : ∀ x ∈ B, x ∈ S)
    (hdisj : ∀ x ∈ A, ∀ y ∈ B, x ≠ y) :
    ∀ x ∈ A, ∀ y ∈ B, ¬ Pod5Comp.z7Conflict d x y := by
  intro x hx y hy hc
  by_cases hxy : x = y
  · exact hdisj x hx y hy hxy
  · exact hS.2 x (hA x hx) y (hB y hy) hxy hc
'''

# Our theorem/proof block, with generated data inserted
proof = data + lengths + r'''
theorem sF_check : QdP5W03.p5FastCheck sF = true := rfl
theorem sX_check : QdP5W03.p5FastCheck sX = true := rfl
theorem sX_pack : Pod5Comp.z7Packing 5 sX :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sX sX_check)

def structuralChecks : Bool :=
  subsetBits sH sA && (subsetBits sE sA &&
  (subsetBits sG sX && (subsetBits sGp sX &&
  (subsetBits sC1 sX && (subsetBits sB0 sX &&
  (disjointBits sH sE && (disjointBits sC1 sG && disjointBits sB0 sGp)))))))

theorem structuralChecks_true : structuralChecks = true := rfl

theorem structuralChecks_spec (h : structuralChecks = true) :
    (∀ x ∈ sH, x ∈ sA) ∧ (∀ x ∈ sE, x ∈ sA) ∧
    (∀ x ∈ sG, x ∈ sX) ∧ (∀ x ∈ sGp, x ∈ sX) ∧
    (∀ x ∈ sC1, x ∈ sX) ∧ (∀ x ∈ sB0, x ∈ sX) ∧
    (∀ x ∈ sH, ∀ y ∈ sE, x ≠ y) ∧
    (∀ x ∈ sC1, ∀ y ∈ sG, x ≠ y) ∧
    (∀ x ∈ sB0, ∀ y ∈ sGp, x ≠ y) := by
  unfold structuralChecks at h
  simp only [Bool.and_eq_true] at h
  exact ⟨subsetBits_sound h.1, subsetBits_sound h.2.1,
    subsetBits_sound h.2.2.1, subsetBits_sound h.2.2.2.1,
    subsetBits_sound h.2.2.2.2.1, subsetBits_sound h.2.2.2.2.2.1,
    disjointBits_sound h.2.2.2.2.2.2.1,
    disjointBits_sound h.2.2.2.2.2.2.2.1,
    disjointBits_sound h.2.2.2.2.2.2.2.2⟩

def crossChecks : Bool :=
  p5CrossOK sH sF && (p5CrossOK sE sB0 && (p5CrossOK sC1 sF &&
  (p5CrossOK sE sG && p5CrossOK sF sGp)))

theorem crossChecks_true : crossChecks = true := rfl

theorem crossChecks_spec (h : crossChecks = true) :
    (∀ x ∈ sH, ∀ y ∈ sF, ¬ QdP5W03.p5Z7Conflict 5 x y) ∧
    (∀ x ∈ sE, ∀ y ∈ sB0, ¬ QdP5W03.p5Z7Conflict 5 x y) ∧
    (∀ x ∈ sC1, ∀ y ∈ sF, ¬ QdP5W03.p5Z7Conflict 5 x y) ∧
    (∀ x ∈ sE, ∀ y ∈ sG, ¬ QdP5W03.p5Z7Conflict 5 x y) ∧
    (∀ x ∈ sF, ∀ y ∈ sGp, ¬ QdP5W03.p5Z7Conflict 5 x y) := by
  unfold crossChecks at h
  simp only [Bool.and_eq_true] at h
  exact ⟨p5CrossOK_sound h.1, p5CrossOK_sound h.2.1,
    p5CrossOK_sound h.2.2.1, p5CrossOK_sound h.2.2.2.1,
    p5CrossOK_sound h.2.2.2.2⟩

theorem sH_nodup : sH.Nodup :=
  nodup_of_sorted (T := sH) rfl
theorem sE_nodup : sE.Nodup :=
  nodup_of_sorted (T := sE) rfl
theorem sC1_nodup : sC1.Nodup :=
  nodup_of_sorted (T := sC1) rfl
theorem sB0_nodup : sB0.Nodup :=
  nodup_of_sorted (T := sB0) rfl
theorem sG_nodup : sG.Nodup :=
  nodup_of_sorted (T := sG) rfl
theorem sGp_nodup : sGp.Nodup :=
  nodup_of_sorted (T := sGp) rfl
theorem sF_nodup : sF.Nodup :=
  nodup_of_sorted (T := sF) rfl

theorem sH_pack : Pod5Comp.z7Packing 5 sH :=
  z7Packing_of_subset sA_pack (structuralChecks_spec structuralChecks_true).1 sH_nodup
theorem sE_pack : Pod5Comp.z7Packing 5 sE :=
  z7Packing_of_subset sA_pack (structuralChecks_spec structuralChecks_true).2.1 sE_nodup
theorem sG_pack : Pod5Comp.z7Packing 5 sG :=
  z7Packing_of_subset sX_pack (structuralChecks_spec structuralChecks_true).2.2.1 sG_nodup
theorem sGp_pack : Pod5Comp.z7Packing 5 sGp :=
  z7Packing_of_subset sX_pack (structuralChecks_spec structuralChecks_true).2.2.2.1 sGp_nodup
theorem sC1_pack : Pod5Comp.z7Packing 5 sC1 :=
  z7Packing_of_subset sX_pack (structuralChecks_spec structuralChecks_true).2.2.2.2.1 sC1_nodup
theorem sB0_pack : Pod5Comp.z7Packing 5 sB0 :=
  z7Packing_of_subset sX_pack (structuralChecks_spec structuralChecks_true).2.2.2.2.2.1 sB0_nodup
theorem sF_pack : Pod5Comp.z7Packing 5 sF :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sF sF_check)

theorem HE_cross : ∀ x ∈ sH, ∀ y ∈ sE, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_of_packing sA_pack (structuralChecks_spec structuralChecks_true).1
    (structuralChecks_spec structuralChecks_true).2.1
    (structuralChecks_spec structuralChecks_true).2.2.2.2.2.2.1

theorem C1G_cross : ∀ x ∈ sC1, ∀ y ∈ sG, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_of_packing sX_pack (structuralChecks_spec structuralChecks_true).2.2.2.2.1
    (structuralChecks_spec structuralChecks_true).2.2.1
    (structuralChecks_spec structuralChecks_true).2.2.2.2.2.2.2.1

theorem B0Gp_cross : ∀ x ∈ sB0, ∀ y ∈ sGp, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_of_packing sX_pack (structuralChecks_spec structuralChecks_true).2.2.2.2.2.1
    (structuralChecks_spec structuralChecks_true).2.2.2.1
    (structuralChecks_spec structuralChecks_true).2.2.2.2.2.2.2.2

theorem HF_cross : ∀ x ∈ sH, ∀ y ∈ sF, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (crossChecks_spec crossChecks_true).1
theorem EB0_cross : ∀ x ∈ sE, ∀ y ∈ sB0, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (crossChecks_spec crossChecks_true).2.1
theorem C1F_cross : ∀ x ∈ sC1, ∀ y ∈ sF, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (crossChecks_spec crossChecks_true).2.2.1
theorem EG_cross : ∀ x ∈ sE, ∀ y ∈ sG, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (crossChecks_spec crossChecks_true).2.2.2.1
theorem FGp_cross : ∀ x ∈ sF, ∀ y ∈ sGp, ¬ Pod5Comp.z7Conflict 5 x y :=
  cross_to_comp (crossChecks_spec crossChecks_true).2.2.2.2

/-! ## Five-rectangle assembly -/

def pieces : List (List Z5 × List Z5) :=
  [(sH, sH), (sE, sC1), (sB0, sE), (sF, sG), (sGp, sF)]

def p1 : List Z5 × List Z5 := (sH, sH)
def p2 : List Z5 × List Z5 := (sE, sC1)
def p3 : List Z5 × List Z5 := (sB0, sE)
def p4 : List Z5 × List Z5 := (sF, sG)
def p5 : List Z5 × List Z5 := (sGp, sF)

theorem pieces_eq : pieces = [p1, p2, p3, p4, p5] := rfl

theorem pieces_pairwise : pieces.Pairwise Pod5Comp.rectNonconflict := by
  rw [pieces_eq]
  refine List.pairwise_cons.mpr ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro q hq
    simp only [List.mem_cons] at hq
    rcases hq with rfl | rfl | rfl | rfl
    · exact Pod5Comp.rectNonconflict_of_left HE_cross
    · exact Pod5Comp.rectNonconflict_of_right HE_cross
    · exact Pod5Comp.rectNonconflict_of_left HF_cross
    · exact Pod5Comp.rectNonconflict_of_right HF_cross
  · refine List.pairwise_cons.mpr ⟨?_, ?_, ?_, ?_⟩
    · intro q hq
      simp only [List.mem_cons] at hq
      rcases hq with rfl | rfl | rfl
      · exact Pod5Comp.rectNonconflict_of_left EB0_cross
      · exact Pod5Comp.rectNonconflict_of_right C1G_cross
      · exact Pod5Comp.rectNonconflict_of_right C1F_cross
    · refine List.pairwise_cons.mpr ⟨?_, ?_, ?_⟩
      · intro q hq
        simp only [List.mem_cons] at hq
        rcases hq with rfl | rfl
        · exact Pod5Comp.rectNonconflict_of_right EG_cross
        · exact Pod5Comp.rectNonconflict_of_left B0Gp_cross
      · refine List.pairwise_cons.mpr ⟨?_, ?_⟩
        · intro q hq
          simp only [List.mem_cons] at hq
          rcases hq with rfl
          exact Pod5Comp.rectNonconflict_of_left FGp_cross
        · exact List.pairwise_nil

theorem pieces_spec :
    ∀ p ∈ pieces, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2 := by
  intro p hp
  simp only [pieces, List.mem_cons, List.not_mem_nil, false_or] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl
  · exact ⟨sH_pack, sH_pack⟩
  · exact ⟨sE_pack, sC1_pack⟩
  · exact ⟨sB0_pack, sE_pack⟩
  · exact ⟨sF_pack, sG_pack⟩
  · exact ⟨sGp_pack, sF_pack⟩

theorem sD10_pack : Pod5Comp.z7Packing 10 (Pod5Comp.rectUnion pieces) :=
  Pod5Comp.z7Packing_rectUnion pieces pieces_spec pieces_pairwise

theorem sD10_length : (Pod5Comp.rectUnion pieces).length = 134705 := by
  simp only [Pod5Comp.rectUnion, pieces, Pod5Comp.rectList, List.map, List.flatten,
    List.length_append, List.length_nil, Pod5Comp.prodList_length,
    sH_length, sE_length, sC1_length, sB0_length, sF_length, sG_length, sGp_length]
  rfl

/-- Main d10 theorem in the Pod5Comp semantics: the five-rectangle union is a
134705-point packing in Z_7^10. -/
theorem qdP5W08_d10_packing :
    Pod5Comp.z7Packing 10 (Pod5Comp.rectUnion pieces) ∧
    (Pod5Comp.rectUnion pieces).length = 134705 :=
  ⟨sD10_pack, sD10_length⟩

/-- Same theorem in the QdP5W03/p5Z7Packing semantics. -/
theorem qdP5W08_d10_packing_w03 :
    QdP5W03.p5Z7Packing 10 (Pod5Comp.rectUnion pieces) ∧
    (Pod5Comp.rectUnion pieces).length = 134705 := by
  refine ⟨⟨sD10_pack.1, ?_⟩, sD10_length⟩
  intro x hx y hy hne hc
  exact sD10_pack.2 x hx y hy hne ((conflict_iff_comp 10 x y).mp hc)

/-- Existence form. -/
theorem qdP5W08_d10_exists :
    ∃ S : List (Pod5Comp.Z7Point 10),
      Pod5Comp.z7Packing 10 S ∧ S.length = 134705 :=
  ⟨Pod5Comp.rectUnion pieces, sD10_pack, sD10_length⟩

end QdP5W08
'''

# assemble: header + w03 code + w06 code + our namespace parts + print lines
our_prints = [
 'QdP5W08.cyc7_eq','QdP5W08.conflict_iff_comp','QdP5W08.packing_of_w03',
 'QdP5W08.cross_to_comp','QdP5W08.sA_pack','QdP5W08.subsetBits_sound',
 'QdP5W08.disjointBits_sound','QdP5W08.p5CrossOK_sound','QdP5W08.nodup_of_sorted',
 'QdP5W08.z7Packing_of_subset','QdP5W08.cross_of_packing',
 'QdP5W08.sH_length','QdP5W08.sE_length','QdP5W08.sC1_length','QdP5W08.sB0_length',
 'QdP5W08.sF_length','QdP5W08.sG_length','QdP5W08.sGp_length','QdP5W08.sX_length',
 'QdP5W08.sX_check','QdP5W08.sX_pack','QdP5W08.structuralChecks_true',
 'QdP5W08.structuralChecks_spec','QdP5W08.crossChecks_true','QdP5W08.crossChecks_spec',
 'QdP5W08.sH_pack','QdP5W08.sE_pack','QdP5W08.sC1_pack','QdP5W08.sB0_pack',
 'QdP5W08.sF_pack','QdP5W08.sG_pack','QdP5W08.sGp_pack',
 'QdP5W08.HE_cross','QdP5W08.C1G_cross','QdP5W08.B0Gp_cross','QdP5W08.HF_cross',
 'QdP5W08.EB0_cross','QdP5W08.C1F_cross','QdP5W08.EG_cross','QdP5W08.FGp_cross',
 'QdP5W08.pieces_pairwise','QdP5W08.pieces_spec','QdP5W08.sD10_pack',
 'QdP5W08.sD10_length','QdP5W08.qdP5W08_d10_packing',
 'QdP5W08.qdP5W08_d10_packing_w03','QdP5W08.qdP5W08_d10_exists']

header = '''import Init
import Init.Omega

/-!
qd-p5-w08.lean — standalone pure Lean 4.32.2 certificate that the
d10 M=134705 seed is a Z7^10 cyclic-L_infinity packing.

Structure:
- namespace QdP5W03: bitset checker and full d5 M=367 packing proof
  (copied from same-pod agent qd-p5-w03);
- namespace Pod5Comp: generic product / rectangle-union composition
  theorems (copied from same-pod agent qd-p5-w06);
- namespace QdP5W08: explicit five-rectangle decomposition
  S = (H x H) u (E x C1) u (B0 x E) u (F x G) u (Gp x F),
  sizes 363,4,358,358,4,9,9 -> 134705, with all factor packings and
  cross-rectangle checks kernel-verified by bitset reduction.

Only Init and Init.Omega are imported.  No eval/native_decide/sorry/admit.
-/

'''

# remove duplicate set_option or imports? w03/w06 bodies start with set_option etc; fine.
full = header + w03_code + '\n' + w06_code + '\n' + ours + '\n' + proof + '\n'
full += '\n'.join('#print axioms '+n for n in our_prints) + '\n'
out_path = os.path.join(HERE,'qd-p5-w08.lean')
with open(out_path,'w',encoding='utf-8') as f:
    f.write(full)
print('wrote',out_path,'lines',len(full.splitlines()),'bytes',len(full.encode()))

#!/usr/bin/env python3
"""Generate scoped fast Lean primary for d10 M=134753 (9-rectangle decomposition)."""
import json, os, collections, hashlib
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
POD5R1=os.path.abspath(os.path.join(HERE,'..','..','..','..','round1','pod5_lean','agents'))
def load(p):
    with open(p,encoding='utf-8') as f: return f.read()
wpath=os.path.join(CAMP,'runs','round1','pod3_lower_bound','agents','qd-p3-w02','witness_d10_M134753_canonicalPS.json')
with open(wpath) as f: d=json.load(f)
with open(wpath,'rb') as f: seedsha=hashlib.sha256(f.read()).hexdigest()
pts=[tuple(p) for p in d['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
grp=collections.defaultdict(set)
for h,f in rows.items(): grp[frozenset(f)].add(h)
groups=sorted(grp.items(), key=lambda kv:(-len(kv[0]),-len(kv[1]),sorted(kv[1])[0]))
rects=[(sorted(hs),sorted(list(f))) for f,hs in groups]
assert len(rects)==9
assert sum(len(H)*len(F) for H,F in rects)==134753
U=set()
for H,F in rects:
    for a in H:
        for b in F: U.add(a+b)
assert U==set(pts)
# w03/w06 copied source (same pod round1, read-only)
w03src=load(os.path.join(POD5R1,'qd-p5-w03','qd-p5-w03.lean'))
w06src=load(os.path.join(POD5R1,'qd-p5-w06','qd-p5-w06.lean'))
def strip_imports(s):
    lines=s.splitlines(); out=[]; started=False
    for ln in lines:
        if not started and (ln.startswith('import ') or ln.strip()==''): continue
        started=True; out.append(ln)
    return '\n'.join(out)
i3=w03src.index('/-! ## The full seed')
w03_code=strip_imports(w03src[:i3]).rstrip()+'\n\nend QdP5W03\n'
i6=w06src.index('#print axioms')
w06_code=strip_imports(w06src[:i6]).split('-- Axiom audit')[0].rstrip()+'\n'
def lit(p): return f"QdP5W03.p5Pt5 {p[0]} {p[1]} {p[2]} {p[3]} {p[4]}"
def emit(name, S):
    body=',\n    '.join(lit(tuple(x)) for x in S)
    return f"def {name} : List Z5 :=\n  [\n    {body}\n  ]\n"
data='\n'.join(emit(f'sH{i}',H)+emit(f'sF{i}',F) for i,(H,F) in enumerate(rects))
lengths='\n'.join(f"theorem sH{i}_length : sH{i}.length = {len(H)} := rfl\ntheorem sF{i}_length : sF{i}.length = {len(F)} := rfl" for i,(H,F) in enumerate(rects))
header='''import Init
import Init.Omega

/-!
qd-p5-w08.lean — Round-2 scoped fast-compiling Lean 4.32.2 certificate for the
d10 M=134753 canonical-PS seed using its exact 9-rectangle decomposition.

Seed: runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json
sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94.
Exact disjoint cover S = union_i (sHi x sFi), i=0..8, sizes
32*367 + 327*359 + 3*348 + 5*341 + 5*26 + 3*19 + 290*8 + 26*8 + 19*8 = 134753.

Kernel-proved here: all 18 factor lengths, the exact total length 134753, the
small factors (sizes <= 9) are Z7^5 packings via the QdP5W03 bitset checker,
and a conditional reduction theorem: if all 18 factors are packings and all
rectangle pairs are cross-nonconflicting then the five... nine-rectangle union
is a Z7^10 packing of length 134753. Only Init/Init.Omega imported; sorry-free.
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
'''
tail_parts=[]
# small factors size <= 9
small=[i for i,(H,F) in enumerate(rects) if len(H)<=9]
smallF=[i for i,(H,F) in enumerate(rects) if len(F)<=9]
small_names=[f'sH{i}' for i in small]+[f'sF{i}' for i in smallF]
tail_parts.append('\n'.join(f"theorem {n}_check : QdP5W03.p5FastCheck {n} = true := by decide" for n in small_names))
tail_parts.append('\n'.join(f"theorem {n}_pack : Pod5Comp.z7Packing 5 {n} :=\n  packing_of_w03 (QdP5W03.p5FastCheck_sound {n} {n}_check)" for n in small_names))
tail_parts.append('''
theorem flatten_nine_length {α : Type} (a b c d e f g h i : List α) :
    ([a,b,c,d,e,f,g,h,i] : List (List α)).flatten.length =
      a.length + b.length + c.length + d.length + e.length + f.length +
      g.length + h.length + i.length := by
  simp [List.flatten]
  omega

def pieces9 : List (List (Pod5Comp.Z7Point 5) × List (Pod5Comp.Z7Point 5)) :=
  [(sH0,sF0),(sH1,sF1),(sH2,sF2),(sH3,sF3),(sH4,sF4),
   (sH5,sF5),(sH6,sF6),(sH7,sF7),(sH8,sF8)]

theorem rectUnion_nine_length (H0 F0 H1 F1 H2 F2 H3 F3 H4 F4 H5 F5 H6 F6 H7 F7 H8 F8 : List (Pod5Comp.Z7Point 5)) :
    (Pod5Comp.rectUnion
      [(H0,F0),(H1,F1),(H2,F2),(H3,F3),(H4,F4),(H5,F5),(H6,F6),(H7,F7),(H8,F8)]).length =
      H0.length*F0.length + H1.length*F1.length + H2.length*F2.length +
      H3.length*F3.length + H4.length*F4.length + H5.length*F5.length +
      H6.length*F6.length + H7.length*F7.length + H8.length*F8.length := by
  have hm : ([(H0,F0),(H1,F1),(H2,F2),(H3,F3),(H4,F4),(H5,F5),(H6,F6),(H7,F7),(H8,F8)].map Pod5Comp.rectList) =
      [Pod5Comp.prodList H0 F0, Pod5Comp.prodList H1 F1, Pod5Comp.prodList H2 F2,
       Pod5Comp.prodList H3 F3, Pod5Comp.prodList H4 F4, Pod5Comp.prodList H5 F5,
       Pod5Comp.prodList H6 F6, Pod5Comp.prodList H7 F7, Pod5Comp.prodList H8 F8] := rfl
  rw [Pod5Comp.rectUnion, hm, flatten_nine_length,
      Pod5Comp.prodList_length H0 F0, Pod5Comp.prodList_length H1 F1,
      Pod5Comp.prodList_length H2 F2, Pod5Comp.prodList_length H3 F3,
      Pod5Comp.prodList_length H4 F4, Pod5Comp.prodList_length H5 F5,
      Pod5Comp.prodList_length H6 F6, Pod5Comp.prodList_length H7 F7,
      Pod5Comp.prodList_length H8 F8]

theorem sD10_length : (Pod5Comp.rectUnion pieces9).length = 134753 := by
  have h : (Pod5Comp.rectUnion pieces9).length =
      sH0.length*sF0.length + sH1.length*sF1.length + sH2.length*sF2.length +
      sH3.length*sF3.length + sH4.length*sF4.length + sH5.length*sF5.length +
      sH6.length*sF6.length + sH7.length*sF7.length + sH8.length*sF8.length :=
    rectUnion_nine_length sH0 sF0 sH1 sF1 sH2 sF2 sH3 sF3 sH4 sF4 sH5 sF5 sH6 sF6 sH7 sF7 sH8 sF8
  rw [h, sH0_length, sF0_length, sH1_length, sF1_length, sH2_length, sF2_length,
      sH3_length, sF3_length, sH4_length, sF4_length, sH5_length, sF5_length,
      sH6_length, sF6_length, sH7_length, sF7_length, sH8_length, sF8_length]

/-- Conditional reduction theorem for the exact 9-rectangle decomposition. -/
theorem qdP5W08_d10_reduction
    (hpack : ∀ p ∈ pieces9, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2)
    (hcross : pieces9.Pairwise Pod5Comp.rectNonconflict) :
    Pod5Comp.z7Packing 10 (Pod5Comp.rectUnion pieces9) ∧
    (Pod5Comp.rectUnion pieces9).length = 134753 :=
  ⟨Pod5Comp.z7Packing_rectUnion pieces9 hpack hcross, sD10_length⟩

theorem qdP5W08_d10_exists_of
    (hpack : ∀ p ∈ pieces9, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2)
    (hcross : pieces9.Pairwise Pod5Comp.rectNonconflict) :
    ∃ S : List (Pod5Comp.Z7Point 10),
      Pod5Comp.z7Packing 10 S ∧ S.length = 134753 :=
  ⟨Pod5Comp.rectUnion pieces9, qdP5W08_d10_reduction hpack hcross⟩

end QdP5W08
''')
tail='\n'.join(lengths.split('\n'))+'\n'+'\n'.join(tail_parts)
prints=['QdP5W08.conflict_iff_comp','QdP5W08.packing_of_w03','QdP5W08.flatten_nine_length',
 'QdP5W08.rectUnion_nine_length','QdP5W08.sD10_length','QdP5W08.qdP5W08_d10_reduction','QdP5W08.qdP5W08_d10_exists_of']
prints += [f'QdP5W08.{n}_check' for n in small_names]+[f'QdP5W08.{n}_pack' for n in small_names]
full=header+w03_code+'\n'+w06_code+'\n'+ours+'\n'+data+'\n'+tail+'\n'
full+='\n'.join('#print axioms '+n for n in prints)+'\n'
with open(os.path.join(HERE,'qd-p5-w08.lean'),'w',encoding='utf-8') as f: f.write(full)
print('wrote primary lines',len(full.splitlines()),'bytes',len(full.encode()),'small',small_names,'seedsha',seedsha)

"""Analyze verified d10 M=134753 witness, emit certificate_data.json and standalone Lean module."""
import json, os, hashlib, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
AG = os.path.abspath(os.path.join(HERE, '..'))
ROOT2 = os.path.abspath(os.path.join(AG, '..', '..'))
CAMPAIGN = os.path.abspath(os.path.join(ROOT2, '..', '..', '..'))
W = os.path.join(CAMPAIGN, 'runs', 'round1', 'pod3_lower_bound', 'agents', 'qd-p3-w02', 'witness_d10_M134753_canonicalPS.json')
R1LEAD = os.path.join(CAMPAIGN, 'runs', 'round1', 'pod5_lean', 'agents', 'qd-pod5', 'Pod5LeadMaster.lean')

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()

with open(W) as f:
    WD = json.load(f)
pts = [tuple(x) for x in WD['points']]
M = len(pts)
assert M == 134753 and len(set(pts)) == M
rows = defaultdict(set); cols = defaultdict(set)
for x in pts:
    rows[x[:5]].add(x[5:]); cols[x[5:]].add(x[:5])
rfg = defaultdict(set); cfg = defaultdict(set)
for r in rows: rfg[frozenset(rows[r])].add(r)
for c in cols: cfg[frozenset(cols[c])].add(c)
rclasses = sorted(rfg.items(), key=lambda kv: (-len(kv[0]), -len(kv[1])))
cclasses = sorted(cfg.items(), key=lambda kv: (-len(kv[0]), -len(kv[1])))
RC = [set(rs) for f, rs in rclasses]
F = [set(f) for f, rs in rclasses]
CC = [set(cs) for f, cs in cclasses]
assert len(RC) == 9 and len(CC) == 9

def cyc(a, b):
    d = abs(a - b); return min(d, 7 - d)
def conf(p, q): return all(cyc(p[i], q[i]) < 2 for i in range(5))
def ispack(X):
    X = sorted(X)
    for i in range(len(X)):
        for j in range(i):
            if conf(X[i], X[j]): return False, (X[i], X[j])
    return True, None
def crossfree(X, Y):
    return not any(conf(a, b) for a in X for b in Y)

# verify decomposition
Srec = set()
for i in range(9):
    for a in RC[i]:
        for b in F[i]:
            Srec.add(a + b)
assert Srec == set(pts) and len(Srec) == M
packfacts = {}
for i in range(9):
    ok, bad = ispack(RC[i]); assert ok, (i, bad)
    ok2, bad2 = ispack(F[i]); assert ok2, (i, bad2)
    packfacts[f'RC{i}'] = True; packfacts[f'F{i}'] = True
Rm = [[crossfree(RC[i], RC[j]) for j in range(9)] for i in range(9)]
Fm = [[crossfree(F[i], F[j]) for j in range(9)] for i in range(9)]
# row class -> CC class index
perm = []
for i in range(9):
    js = [j for j in range(9) if RC[i] == CC[j]]
    assert len(js) == 1, (i, js)
    perm.append(js[0])
# orientations and checks
pairs = []
for i in range(9):
    for j in range(i):
        cand = []
        if Rm[i][j]: cand.append(('row', len(RC[i]) * len(RC[j])))
        if Fm[i][j]: cand.append(('col', len(F[i]) * len(F[j])))
        assert cand, (i, j)
        kind, cost = min(cand, key=lambda z: z[1])
        pairs.append({'i': i, 'j': j, 'kind': kind, 'cost': cost})

# sorted by p5EncSort: 2401*x0+343*x1+49*x2+7*x3+x4
def encsort(x): return 2401*x[0] + 343*x[1] + 49*x[2] + 7*x[3] + x[4]
Clists = [sorted(CC[i], key=encsort) for i in range(9)]
Flists = [sorted(F[i], key=encsort) for i in range(9)]
for i in range(9):
    assert [encsort(x) for x in Clists[i]] == sorted(encsort(x) for x in CC[i])
    assert [encsort(x) for x in Flists[i]] == sorted(encsort(x) for x in F[i])

cert = {
 'witness': W, 'witness_sha256': sha(W), 'M': M, 'd': 10,
 'decomposition': 'S = disjoint union_{i=0..8} RC_i x F_i',
 'row_class_sizes': [len(x) for x in RC], 'fiber_sizes': [len(x) for x in F],
 'col_class_sizes': [len(x) for x in CC],
 'rowclass_to_colclass_perm': perm,
 'packing_python': packfacts,
 'row_crossfree_matrix': Rm, 'fiber_crossfree_matrix': Fm,
 'rectangle_pair_orientation': pairs,
 'length_check': sum(len(RC[i]) * len(F[i]) for i in range(9)),
 'source_r1lead_sha256': sha(R1LEAD),
}
with open(os.path.join(HERE, 'certificate_data_M134753.json'), 'w') as f:
    json.dump(cert, f, indent=1)

# ---------------- Lean source generation ----------------
with open(R1LEAD) as f:
    src = f.read()
i_qd = src.index('namespace QdLead')
front = src[:i_qd]
a = front.index('/-! ## The full seed')
b = front.index('end QdP5W03')
front = front[:a] + front[b:]
# extract generic QdLead lemmas up to concrete marker
cmark = '/-! ### Concrete exact factor sets'
generic = src[src.index('namespace QdLead'):src.index(cmark)]
# append crossFast machinery to generic
crossfast = r'''
/-! ### Bitset cross-free checker (adds fast zero-conflict tests to the generic layer) -/

def p5BallUnion (X : List (Z7Point 5)) : Nat :=
  X.foldl (fun acc x => acc ||| p5Ball x) 0

theorem p5BallUnion_spec (X : List (Z7Point 5)) (j : Nat) :
    (p5BallUnion X).testBit j = true ↔ ∃ x ∈ X, (p5Ball x).testBit j = true := by
  unfold p5BallUnion
  rw [foldl_or_testBit (fun x => p5Ball x) X 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]

def p5CrossFast (X Y : List (Z7Point 5)) : Bool :=
  (p5BallUnion X &&& p5Bits Y) == 0

theorem p5CrossFast_sound (X Y : List (Z7Point 5))
    (h : p5CrossFast X Y = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hc
  have hz : (p5BallUnion X &&& p5Bits Y) = 0 := by
    unfold p5CrossFast at h
    exact beq_iff_eq.mp h
  have hb : (p5Ball x).testBit (p5Enc y) = true := (p5Ball_testBit x y).mpr hc
  have hu : (p5BallUnion X).testBit (p5Enc y) = true := by
    rw [p5BallUnion_spec]
    exact ⟨x, hx, hb⟩
  have hv : (p5Bits Y).testBit (p5Enc y) = true := by
    rw [p5Bits_spec]
    exact ⟨y, hy, rfl⟩
  have hand : (p5BallUnion X &&& p5Bits Y).testBit (p5Enc y) = true := by
    rw [Nat.testBit_and, hu, hv]
    rfl
  rw [hz] at hand
  rw [Nat.zero_testBit] at hand
  exact Bool.noConfusion hand

theorem rectCrossFast {X1 Y1 X2 Y2 : List (Z7Point 5)}
    (h : p5CrossFast X1 X2 = true ∨ p5CrossFast Y1 Y2 = true) :
    ∀ z ∈ rectList X1 Y1, ∀ w ∈ rectList X2 Y2,
      ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
  have hc := (conflict_cat_iff x x' y y').mp hconf
  rcases h with hx12 | hy12
  · exact p5CrossFast_sound X1 X2 hx12 x hx x' hx' hc.1
  · exact p5CrossFast_sound Y1 Y2 hy12 y hy y' hy' hc.2

theorem crossFlip {A B : List (Z7Point 10)}
    (h : ∀ z ∈ A, ∀ w ∈ B, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ B, ∀ w ∈ A, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  exact h w hw z hz ((p5Z7Conflict_comm w z).mpr hconf)
'''

def lit(ln, ptsl):
    body = ',\n    '.join('p5Pt5 %d %d %d %d %d' % tuple(p) for p in ptsl)
    return 'def %s : List (Z7Point 5) :=\n  [%s]\n\ntheorem %s_length : %s.length = %d := rfl\n' % (ln, body, ln, ln, len(ptsl))

lines = []
for i in range(9):
    lines.append(lit('C%d' % i, Clists[i]))
for i in range(9):
    lines.append(lit('F%d' % i, Flists[i]))
data = '\n'.join(lines)

packcode = []
for i in range(9):
    packcode.append('theorem C%d_check : p5FastCheck C%d = true := by decide' % (i, i))
    packcode.append('theorem C%d_pack : p5Z7Packing 5 C%d := p5FastCheck_sound C%d C%d_check' % (i, i, i, i))
for i in range(9):
    packcode.append('theorem F%d_check : p5FastCheck F%d = true := by decide' % (i, i))
    packcode.append('theorem F%d_pack : p5Z7Packing 5 F%d := p5FastCheck_sound F%d F%d_check' % (i, i, i, i))
# row lists as aliases to class lists
for i in range(9):
    packcode.append('def rowL%d : List (Z7Point 5) := C%d' % (i, perm[i]))
packcode_s = '\n'.join(packcode)

# rectangles, cross checks
crosscode = []
for i in range(9):
    crosscode.append('def R%d : List (Z7Point 10) := rectList rowL%d F%d' % (i+1, i, i))
for i in range(9):
    crosscode.append('theorem R%d_pack : p5Z7Packing 10 R%d := rectPacking C%d_pack F%d_pack' % (i+1, i+1, perm[i], i))
# pair checks indexed k=1..9 for i=k-1, j=0..k-2
for p in pairs:
    i, j, kind = p['i'], p['j'], p['kind']
    # define orient i>j: R_{i+1} -> R_{j+1}
    if kind == 'row':
        crosscode.append('theorem chk_%d_%d : crossOK rowL%d rowL%d = true := by decide' % (i+1, j+1, i, j))
        crosscode.append('theorem x_%d_%d : ∀ z ∈ R%d, ∀ w ∈ R%d, ¬ p5Z7Conflict 10 z w :=\n  rectCross (Or.inl chk_%d_%d)' % (i+1, j+1, i+1, j+1, i+1, j+1))
    else:
        crosscode.append('theorem chk_%d_%d : crossOK F%d F%d = true := by decide' % (i+1, j+1, i, j))
        crosscode.append('theorem x_%d_%d : ∀ z ∈ R%d, ∀ w ∈ R%d, ¬ p5Z7Conflict 10 z w :=\n  rectCross (Or.inr chk_%d_%d)' % (i+1, j+1, i+1, j+1, i+1, j+1))
# prefix unions U1..U9
crosscode.append('def U1 : List (Z7Point 10) := R1')
crosscode.append('theorem U1_pack : p5Z7Packing 10 U1 := R1_pack')
for k in range(2, 10):
    # crossU(j,k): U_j -> R_k for j=1..k-1
    for j in range(1, k):
        if j == 1:
            crosscode.append('theorem crossU_%d_%d : ∀ z ∈ U1, ∀ w ∈ R%d, ¬ p5Z7Conflict 10 z w :=\n  crossFlip x_%d_1' % (j, k, k, k))
        else:
            crosscode.append('theorem crossU_%d_%d : ∀ z ∈ U%d, ∀ w ∈ R%d, ¬ p5Z7Conflict 10 z w :=\n  cross_append_left crossU_%d_%d (crossFlip x_%d_%d)' % (j, k, j, k, j-1, k, k, j))
    crosscode.append('def U%d : List (Z7Point 10) := U%d ++ R%d' % (k, k-1, k))
    crosscode.append('theorem U%d_pack : p5Z7Packing 10 U%d :=\n  unionPacking U%d_pack R%d_pack crossU_%d_%d' % (k, k, k-1, k, k-1, k))
crosscode.append('def d10List : List (Z7Point 10) := U9')
crosscode.append('theorem d10_packing : p5Z7Packing 10 d10List := U9_pack')
lens = ', '.join(['U9'] + ['U%d' % k for k in range(8, 1, -1)] + ['R%d' % k for k in range(9, 0, -1)] +
                 ['C%d_length' % i for i in range(9)] + ['F%d_length' % i for i in range(9)])
crosscode.append('''theorem d10List_length : d10List.length = 134753 := by
  simp [d10List, U1, rowL0, rowL1, rowL2, rowL3, rowL4, rowL5, rowL6, rowL7, rowL8, %s, List.length_append, length_rectList]
''' % lens)
crosscode.append('theorem d10_M134753_exists :\n    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 134753 :=\n  ⟨d10List, d10_packing, d10List_length⟩')
crosscode_s = '\n'.join(crosscode)

prints = ['#print axioms QdLead.p5CrossFast_sound', '#print axioms QdLead.rectCrossFast',
          '#print axioms QdLead.crossFlip']
for i in range(9):
    prints += ['#print axioms QdLead.C%d_check' % i, '#print axioms QdLead.C%d_pack' % i,
               '#print axioms QdLead.F%d_check' % i, '#print axioms QdLead.F%d_pack' % i]
for p in pairs:
    prints += ['#print axioms QdLead.chk_%d_%d' % (p['i']+1, p['j']+1),
               '#print axioms QdLead.x_%d_%d' % (p['i']+1, p['j']+1)]
for k in range(1, 10):
    prints.append('#print axioms QdLead.R%d_pack' % k)
    prints.append('#print axioms QdLead.U%d_pack' % k)
prints += ['#print axioms QdLead.d10_packing', '#print axioms QdLead.d10List_length',
           '#print axioms QdLead.d10_M134753_exists']

out = (front + generic + crossfast + '\n/-! ### Concrete exact M=134753 data: 9 row classes, 9 fibers -/\n\n' + data +
       '\n/-! ### Kernel-checked factor packings -/\n\n' + packcode_s +
       '\n/-! ### Rectangles and 36 kernel-checked cross-free pairs -/\n\n' + crosscode_s +
       '\n/-! ### Axiom audit -/\n\n' + '\n'.join(prints) + '\n\nend QdLead\n')
outpath = os.path.join(AG, 'Pod5LeadR2Master.lean')
with open(outpath, 'w') as f:
    f.write(out)
print('wrote', outpath, len(out), 'bytes; pairs row/col', sum(1 for p in pairs if p['kind']=='row'), sum(1 for p in pairs if p['kind']=='col'), 'total pair checks', sum(p['cost'] for p in pairs))
print('data', len(Clists), len(Flists), 'perm', perm)

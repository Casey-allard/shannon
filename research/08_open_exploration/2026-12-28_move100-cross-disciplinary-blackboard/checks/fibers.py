"""Outward estimates for the two container arguments in FIBERS. Standard library."""
from fractions import Fraction as Q
from itertools import combinations

from history import D, I, dist, u


def entropy(x):
    q = I(x)
    return -q*q.log()-(1-q)*(1-q).log()


def lower(name, value, threshold):
    assert value.l > D(threshold), (name, value.l)
    print(name, "margin above", threshold)


log2, log7 = I(2).log(), I(7).log()
theta = 7/(1+2*u)
loss_min = (1+2*u).log()
loss_max = (I(7)/I("3.25")).log()
lower("Separated binary rows", I(".94")*(log2-entropy(".25"))-I(".06")*log7, ".005")
lower("Small-cut containers",
      I(".94")*I("1.25")*log2-loss_max-I(".03")*(log7-log2), ".008")
delta = I(".268")
v = 2*u/(1+2*u)
tail = delta*(delta/v).log()+(1-delta)*((1-delta)/(1-v)).log()
assert delta.u < v.l
lower("Long distance tail", tail, ".1374")
lower("Global containers", loss_min-delta*u.log()-loss_max, ".1372")
lower("Hamming removal", loss_min-I(".03")*log7-entropy(".14")-I(".14")*I(6).log(), ".032")
lower("Confusable removal", loss_min-I(".03")*log7-entropy(".22")-I(".22")*log2, ".008")
lower("Edge report ambiguity", loss_min-log2-I(".053"), ".0005")
lower("Truncated tail", I(".22")*log2-I(".053"), ".099")
lower("Uniform fibers", I("3.25").log()-I(".06")*log7, "1.06")
lower("Record slack", 1-2*theta/7, ".052")

# UNIFORM and JOINT. Two distinct ten-point supports and a mixed cover.

universe = set("02 12 14 20 21 25 26 33 41 45 52 54 56 62 65".split())
supports = [
    ("21 41 02 12 52 62 33", "45 65 26"),
    ("12 14 20 21 25 26 33", "54 56 62"),
]
parts = [
    (0, "12 20 21 45 54"),
    (1, "02 25 26 41 52 62"),
    (1, "14 33 56 65"),
]


def cut_edge(i, x, y):
    return dist(int(x[i]), int(y[i])) >= 2 and dist(int(x[1-i]), int(y[1-i])) <= 1


seen = set()
for i, labels in parts:
    group = labels.split()
    assert seen.isdisjoint(group)
    assert not any(cut_edge(i, x, y) for x, y in combinations(group, 2))
    seen.update(group)
assert seen == universe and len(seen) == 15

for i, (seven, three) in enumerate(supports):
    cycle, triangle = seven.split(), three.split()
    assert len(set(cycle+triangle)) == 10 and set(cycle+triangle) <= universe
    assert sorted(int(x[i]) for x in cycle) == list(range(7))
    assert all(cut_edge(i, x, y) for x, y in combinations(cycle, 2)
               if dist(int(x[i]), int(y[i])) >= 2)
    assert all(cut_edge(i, x, y) for x, y in combinations(triangle, 2))
    assert all(any(cut_edge(i, x, y) for x, y in combinations(s, 2))
               for s in combinations(cycle+triangle, 4))
assert (1+7/theta).u < I(10).sqrt().l
assert (3*theta).u < D("9.954")
print("15-word mixed cover and both ten-word supports verified")

# G46. The exact finite vacuity bound and the asymptotic active-fiber penalty.
assert (50*I("1.278")-51*(I(7)/2).log()).l > 0
assert (4*(I("1.2782297593")-I("1.06")*theta.log())).l > D(".027")
print("Conditional vacuity and active-fiber exponent verified")

# JOINT. Both one-cut LP witnesses obey all 49 clique inequalities.

joint = "01 02 03 04 05 10 12 14 15 16 20 21 23 26 31 32 34 35 36 40 43 45 46 50 53 56 61 62 63 64 65".split()


def clique(group):
    return all(all(dist(int(a), int(b)) <= 1 for a, b in zip(x, y))
               for x, y in combinations(group, 2))


def independent_bound(i, indices, weights, bound):
    # Exhaust every independent set by its first chosen vertex.
    assert bound >= 0
    if sum(weights[j] for j in indices) <= bound:
        return
    for t, j in enumerate(indices):
        tail = [k for k in indices[t+1:] if not cut_edge(i, joint[j], joint[k])]
        independent_bound(i, tail, weights, bound-weights[j])


witnesses = [
    (6, [2,0,3,0,2,1,3,3,1,3,0,2,3,2,4,0,3,0,4,2,3,2,0,2,3,2,4,0,3,0,4]),
    (2, [1,0,0,0,0,0,1,1,1,1,1,0,1,0,1,1,1,1,1,1,1,0,0,1,0,0,1,0,2,0,2]),
]
assert len(set(joint)) == len(joint) == 31
for i, (denom, weights) in enumerate(witnesses):
    assert len(weights) == len(joint) and min(weights) >= 0
    assert sum(weights) >= 10*denom
    for a in range(7):
        for b in range(7):
            assert sum(w for w, (x, y) in zip(weights, joint)
                       if (int(x)-a) % 7 < 2 and (int(y)-b) % 7 < 2) <= denom
    independent_bound(i, [j for j, w in enumerate(weights) if w], weights, 3*denom)

# Each row is (cut or clique, multiplicity, zero-based indices).
certificate = [
    (0,3,[0,1,2,3,5,6,7,8,9,13]),
    (0,1,[2,3,5,6,7,8,9,10,11,13]),
    (0,2,[5,6,7,8,9,10,11,12,13]),
    (0,2,[10,11,12,14,15,16,17,18,21]),
    (0,1,[10,11,14,15,16,17,18,20,21]),
    (0,3,[14,15,16,17,18,19,20,21,22]),
    (0,3,[4,23,24,26,27,28,29,30]),
    (1,2,[0,5,10,11,14,19,23,26]),
    (1,2,[1,2,6,12,16,20,24,27,28]),
    (1,2,[2,3,7,12,15,20,24,28,29]),
    (1,3,[2,6,12,16,20,24,28,29]),
    (1,3,[3,4,7,8,17,18,21,22,25,30]),
    (1,2,[4,8,9,13,17,18,21,22,25,30]),
    (2,3,[5,9,10,13]),
    (2,3,[11,14,15]),
    (2,6,[19,22,23,25]),
    (2,1,[24,27,28]),
    (2,6,[0,1,26,27]),
    (2,3,[3,4,29,30]),
]
cover = [0]*len(joint)
cost = 0
for i, multiplicity, indices in certificate:
    assert multiplicity > 0 and len(indices) == len(set(indices))
    group = [joint[j] for j in indices]
    if i == 2:
        assert clique(group)
    else:
        assert not any(cut_edge(i, x, y) for x, y in combinations(group, 2))
    cost += multiplicity*(1 if i == 2 else 3)
    for j in indices:
        cover[j] += multiplicity
assert min(cover) == 11 and cost == 109
print("Two feasible cuts separately, joint fractional bound", Q(cost, min(cover)))

packing = "02 14 21 26 33 41 45 65".split()
boxes = ["02 62", "12 21", "14 25", "20 26", "33", "41 52", "45 56", "54 65"]
assert len(packing) == len(boxes) == 8
assert set(packing) <= universe and all(not clique(pair) for pair in combinations(packing, 2))
assert all(clique(box.split()) for box in boxes)
assert set(" ".join(boxes).split()) == universe
print("Eight-word packing and eight boxes verified")

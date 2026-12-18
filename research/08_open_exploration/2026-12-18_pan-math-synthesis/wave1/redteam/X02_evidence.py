import itertools, math
import numpy as np
import cvxpy as cp

# Counterexample: a 27-word independent set in C7^{boxtimes 3} (0-indexed coordinates)
C = [(0,3,3),(0,4,0),(0,4,5),(0,5,2),(0,6,4),(0,6,6),(1,0,2),(1,1,5),(2,1,0),
     (2,3,0),(2,3,2),(2,3,4),(2,5,1),(2,6,6),(3,1,4),(3,6,4),(4,1,1),(4,6,1),
     (4,6,6),(5,0,3),(5,1,5),(5,3,3),(5,3,5),(5,4,1),(5,5,3),(6,0,1),(6,2,1)]
A = np.zeros((7,7), dtype=int)
for i in range(7):
    A[i,(i-1)%7] = A[i,(i+1)%7] = 1

def strong_adj(d):
    verts = list(itertools.product(range(7), repeat=d))
    E = []
    for i in range(len(verts)):
        for j in range(i+1, len(verts)):
            if all(a == b or A[a,b] for a,b in zip(verts[i], verts[j])):
                E.append((i,j))
    return verts, np.array(E)

def Lambda(d, q, solver):
    verts, E = strong_adj(d); n = len(verts); q = np.asarray(q, float)
    Y = cp.Variable((n+1, n+1), symmetric=True); x = cp.diag(Y)[1:]
    cons = [Y >> 0, Y[0,0] == 1, Y[0,1:] == x]
    if len(E): cons.append(Y[E[:,0]+1, E[:,1]+1] == 0)
    pos = q > 0
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos], cp.log(x[pos])))), cons)
    if solver == 'CLARABEL':
        prob.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    else:
        prob.solve(solver=solver, eps=1e-9, max_iters=200000)
    H = float(-(q[pos]*np.log(q[pos])).sum())
    return H, H + float(prob.value), prob.status

bad = sum(1 for i in range(len(C)) for j in range(i+1, len(C))
          if all(a == b or A[a,b] for a,b in zip(C[i], C[j])))
print("27-code: conflicts =", bad, "|C| =", len(C))
qs = [np.bincount([p[c] for p in C], minlength=7)/len(C) for c in range(3)]
qpair = {}
for (i,j) in [(0,1),(0,2),(1,2)]:
    q = np.zeros(49)
    for p in C: q[p[i]*7+p[j]] += 1.0/len(C)
    qpair[(i,j)] = q
for solver in ['CLARABEL', 'SCS']:
    F1 = [Lambda(1, q, solver)[1] for q in qs]
    F2 = {ij: Lambda(2, q, solver)[1] for ij, q in qpair.items()}
    print("==", solver)
    print("  F1 =", F1)
    print("  F(01),F(02),F(12) =", F2[(0,1)], F2[(0,2)], F2[(1,2)])
    print("  submodularity margins (F(01)+F(02)-log27-F(0), etc.) =",
          [F2[(0,1)]+F2[(0,2)]-math.log(27)-F1[0],
           F2[(0,1)]+F2[(1,2)]-math.log(27)-F1[1],
           F2[(0,2)]+F2[(1,2)]-math.log(27)-F1[2]])
    print("  FI-4 all-pair cover margin =", (F2[(0,1)]+F2[(0,2)]+F2[(1,2)])/2 - math.log(27))
print("Note F(123)=Lambda_3(q_123)=H(q_123)=log27 exactly: q_123 is uniform on an independent set.")

# C5 calibration: an 8-word independent set in C5^{boxtimes 3} also breaks submodularity.
C5code = [(1,2,1),(1,2,3),(1,4,0),(1,4,3),(3,0,0),(3,3,2),(3,3,4),(4,0,2)]
A5 = np.zeros((5,5), dtype=int)
for i in range(5):
    A5[i,(i-1)%5] = A5[i,(i+1)%5] = 1

def strong5(d):
    verts = list(itertools.product(range(5), repeat=d)); E = []
    for i in range(len(verts)):
        for j in range(i+1, len(verts)):
            if all(a == b or A5[a,b] for a,b in zip(verts[i], verts[j])): E.append((i,j))
    return verts, np.array(E)

def Lambda5(d, q, solver):
    verts, E = strong5(d); n = len(verts); q = np.asarray(q, float)
    Y = cp.Variable((n+1, n+1), symmetric=True); x = cp.diag(Y)[1:]
    cons = [Y >> 0, Y[0,0] == 1, Y[0,1:] == x]
    if len(E): cons.append(Y[E[:,0]+1, E[:,1]+1] == 0)
    pos = q > 0
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos], cp.log(x[pos])))), cons)
    if solver == 'CLARABEL':
        prob.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    else:
        prob.solve(solver=solver, eps=1e-9, max_iters=100000)
    return float(-(q[pos]*np.log(q[pos])).sum()) + float(prob.value)

bad5 = sum(1 for i in range(8) for j in range(i+1, 8)
           if all(a == b or A5[a,b] for a,b in zip(C5code[i], C5code[j])))
print("C5 8-code conflicts =", bad5)
for solver in ['CLARABEL', 'SCS']:
    F1 = [Lambda5(1, np.bincount([p[c] for p in C5code], minlength=5)/8.0, solver) for c in range(3)]
    F2 = {}
    for (i,j) in [(0,1),(0,2),(1,2)]:
        q = np.zeros(25)
        for p in C5code: q[p[i]*5+p[j]] += 1.0/8.0
        F2[(i,j)] = Lambda5(2, q, solver)
    print("C5", solver, "margins =", [F2[(0,1)]+F2[(0,2)]-math.log(8)-F1[0],
          F2[(0,1)]+F2[(1,2)]-math.log(8)-F1[1], F2[(0,2)]+F2[(1,2)]-math.log(8)-F1[2]])

"""Search for invariant theta duals after deleting the line H from the cube."""
from itertools import product
from pathlib import Path
import sys
import cvxpy as cp
import numpy as np

letters = list(product(range(7), repeat=2))[1:]
nu = {((b-2*a)%7,(c-3*a)%7):a for a,b,c in product((-1,0,1),repeat=3)}


def rotate(i):
    x,y = letters[i]
    return letters.index(((-2*y)%7, (x-3*y)%7))


def orbit(i,j):
    pairs = []
    for _ in range(6):
        pairs.append(tuple(sorted((i,j))))
        i,j = rotate(i),rotate(j)
    return min(pairs)


edges = {(i,j):nu[(u-x)%7,(v-y)%7]
         for i,(x,y) in enumerate(letters) for j,(u,v) in enumerate(letters)
         if i != j and ((u-x)%7,(v-y)%7) in nu}
reps = sorted({orbit(i,j) for i,j in edges})
index = np.zeros((48,48),dtype=int)
angle = np.zeros((48,48))
for (i,j),a in edges.items():
    index[i,j] = reps.index(orbit(i,j))+1
    angle[i,j] = 2*np.pi*a/7
t = cp.Variable()
w = cp.Variable(len(reps)+1)
W = cp.reshape(w[index.flatten()],(48,48),order="C")
M = t*np.eye(48)+W
A = cp.multiply(M,np.cos(angle))
B = cp.multiply(M,np.sin(angle))
constraints = [w[0]==0, M-7*np.ones((48,48)) >> 0]
if 'quotient' not in sys.argv:
    constraints.append(cp.bmat([[A,-B],[B,A]]) >> 0)
p = cp.Problem(cp.Minimize(t),constraints)
print(len(reps),'free weights',flush=True)
if 'clarabel' in sys.argv:
    p.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
else:
    p.solve(solver='SCS',eps=2e-6)
print(p.status,t.value,p.solver_stats.num_iters,flush=True)
weights = np.round(w.value*10**7).astype(int)
weights[0] = 0
for k in range(4):
    trial = weights[index]*1e-7*np.exp(1j*k*angle)
    print('required scalar',k,-np.linalg.eigvalsh(trial-7*(k==0))[0],flush=True)
if 'save' in sys.argv:
    if 'quotient' not in sys.argv:
        raise SystemExit('Only the quotient dual has a certificate target.')
    stem = 'quotient'
    Path(__file__).with_name('data').joinpath(stem+'_weights.txt').write_text(''.join(
        f"{i+1} {j+1} {v}\n" for (i,j),v in zip(reps,weights[1:])))

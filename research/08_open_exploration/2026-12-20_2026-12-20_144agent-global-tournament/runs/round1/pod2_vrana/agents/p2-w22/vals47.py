import sys, os, math, numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "shared")))
import graphlib as gl
import explore4 as e4
G = gl.gate_graphs(); t=4/7
vals={}
for k,A in G.items():
    A=A.astype(float); n=A.shape[0]; M=np.eye(n)+t*A
    q,x=e4.q_min(M,n_starts=96,iters=7000,seed=17)
    p=1/q
    vals[k]=(q,p)
    fq=Fraction(q).limit_denominator(10**8); fp=Fraction(p).limit_denominator(10**8)
    print(f"{k:12s} q={q:.15f} ~{fq}  phi={p:.15f} ~{fp}  err={abs(float(fp)-p):.2e}")
# exact formulas checks
print("C5 7/3=",7/3)
print("C7 201/61=",201/61)
print("Cbar 140/61=",140/61)
print("products:")
for a,b,c in [("C5_sq","C5","C5"),("C7_sq","C7","C7"),("C7_x_Cbar7","C7","Cbar7")]:
    print(a, vals[a][1], "vs", vals[b][1]*vals[c][1], "margin", vals[b][1]*vals[c][1]-vals[a][1])

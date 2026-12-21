import sys, os, json, math
import numpy as np
sys.path.insert(0, os.path.abspath("../../shared"))
import graphlib as gl
from scipy.optimize import milp, LinearConstraint, Bounds

def alpha_ilp(A):
    n=A.shape[0]; c=-np.ones(n); rows=[]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]:
                r=np.zeros(n); r[i]=r[j]=1; rows.append(r)
    if not rows: return n
    res=milp(c=c,integrality=np.ones(n),bounds=Bounds(0,1),
             constraints=LinearConstraint(np.array(rows),-np.inf,np.ones(len(rows))))
    return int(round(-res.fun))

G=gl.gate_graphs(); G["P3"]=gl.path(3); G["C4"]=gl.cycle(4); G["P6"]=gl.path(6); G["C9"]=gl.cycle(9); G["Pet"]=gl.petersen()
order=["Kbar_2","Kbar_3","Kbar_4","P3","C4","P6","C9","Pet","C5","C7","Cbar7","C5_sq","C7_sq","C7_x_Cbar7"]
t=4/7
table={}
for k in order:
    A=G[k]; n=A.shape[0]
    a=alpha_ilp(A); w=alpha_ilp(gl.complement(A))
    cbf=gl.fractional_clique_cover(A); cf=gl.fractional_clique_cover(gl.complement(A))
    alpha_f=gl.fractional_clique_cover(gl.complement(A))  # not used
    table[k]=dict(n=n,edges=int(A.sum()//2),alpha=a,omega=w,chi_f=cf,chibar_f=cbf)
    print(k, table[k], flush=True)
json.dump(table, open('invariants_table.json','w'), indent=2)

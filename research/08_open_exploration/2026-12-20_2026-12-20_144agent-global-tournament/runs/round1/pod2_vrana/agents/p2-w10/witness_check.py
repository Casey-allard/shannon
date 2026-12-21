import importlib.util, json, math, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0,'../../shared')
import graphlib as gl

def load_mod(name, path):
    spec=importlib.util.spec_from_file_location(name, path)
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod

ev=load_mod('ev4','candidates/P2-W10-004_graphdep_omega_power_hole_lp/evaluate.py')

def clique_graph(m):
    A=np.ones((m,m),dtype=bool); np.fill_diagonal(A,False); return A

def disjoint_union(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.zeros((n+m,n+m),dtype=bool); M[:n,:n]=A; M[n:,n:]=B; return M

G=disjoint_union(clique_graph(4), gl.cycle(5))
print("G=K4 disjoint C5: n",G.shape[0],"omega",max(len(C) for C in ev.maximal_cliques(G)),"alpha",ev.alpha_exact(G))
val=ev.solve_lp(G, ev.clique_weight, ev.hole_weight, need_alpha=True)
print("phi_004(K4 disjoint C5) =",repr(val),"alpha =",ev.alpha_exact(G),"deficit",ev.alpha_exact(G)-val)
# also K3 disjoint C7 (n=10)
G2=disjoint_union(clique_graph(3), gl.cycle(7))
print("G2=K3 disjoint C7: n",G2.shape[0],"omega",max(len(C) for C in ev.maximal_cliques(G2)),"alpha",ev.alpha_exact(G2))
val2=ev.solve_lp(G2, ev.clique_weight, ev.hole_weight, need_alpha=True)
print("phi_004(K3 disjoint C7) =",repr(val2),"alpha =",ev.alpha_exact(G2))
# K2 disjoint C7
G3=disjoint_union(clique_graph(2), gl.cycle(7))
print("G3=K2 disjoint C7: n",G3.shape[0],"omega",max(len(C) for C in ev.maximal_cliques(G3)),"alpha",ev.alpha_exact(G3))
val3=ev.solve_lp(G3, ev.clique_weight, ev.hole_weight, need_alpha=True)
print("phi_004(K2 disjoint C7) =",repr(val3))
# K4 disjoint C5 exact theoretical check of q
alpha=3;n=9;om=4
q=max((2.0/om)**(11/10),(alpha/n)/((3/7)*(109/100)))
print("q=",q,"d5=",2*(13/10)*q,"expected phi=",1+min(2.5,2*(13/10)*q))

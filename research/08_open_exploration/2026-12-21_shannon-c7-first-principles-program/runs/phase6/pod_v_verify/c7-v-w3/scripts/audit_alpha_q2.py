#!/usr/bin/env python3
"""Independent phase-3 audit: alpha(Q^2) lower 21-set and upper 23 via row-fibre ILP over all maximal cliques."""
import sys,os,json,itertools,time
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
import scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import qh_core as Q
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
OUT=os.path.join(HERE,'..','outputs')

def bron_kerbosch(adj,P=None,R=None,X=None,out=None):
    if P is None:
        P=set(range(len(adj))); R=set(); X=set(); out=[]
    if not P and not X:
        out.append(sorted(R)); return out
    # pivot
    u=max(P|X,key=lambda v: len(P & adj[v]))
    for v in list(P-adj[u]):
        bron_kerbosch(adj,P & adj[v],R|{v},X & adj[v],out)
        P=P-{v}; X=X|{v}
    return out

def main():
    S,A=Q.build((1,2,3)); Sset=set(S); out={}
    adj=[set(j for j in range(49) if A[i,j]==1) for i in range(49)]
    t0=time.time(); cliques=bron_kerbosch(adj); t=time.time()-t0
    from collections import Counter
    out['num_maximal_cliques']=len(cliques); out['size_distribution']=dict(Counter(len(c) for c in cliques)); out['enumeration_seconds']=round(t,2)
    # ILP max sum m s.t. m>=0 integer, sum_{x in C} m_x <=4 for every maximal clique
    n=49; rows=[]; cols=[]; data=[]
    for r,C in enumerate(cliques):
        for x in C: rows.append(r); cols.append(x); data.append(1.0)
    M=sp.csr_matrix((data,(rows,cols)),shape=(len(cliques),n))
    t0=time.time()
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,4),constraints=LinearConstraint(M,-np.inf,4*np.ones(len(cliques))),options={'time_limit':120})
    out['ilp_status']=int(res.status); out['ilp_message']=str(res.message); out['ilp_optimum']=float(-res.fun) if res.fun is not None else None
    out['ilp_m']=[int(round(v)) for v in res.x] if res.x is not None else None
    out['ilp_seconds']=round(time.time()-t0,2)
    if res.x is not None:
        m=np.array([int(round(v)) for v in res.x])
        out['m_satisfies_all_cliques']=bool(all(m[list(C)].sum()<=4 for C in cliques))
        out['m_sum']=int(m.sum())
    # also only size8 cliques
    C8=[C for C in cliques if len(C)==8]
    rows=[];cols=[];data=[]
    for r,C in enumerate(C8):
        for x in C: rows.append(r); cols.append(x); data.append(1.0)
    M8=sp.csr_matrix((data,(rows,cols)),shape=(len(C8),n))
    res8=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,4),constraints=LinearConstraint(M8,-np.inf,4*np.ones(len(C8))),options={'time_limit':120})
    out['ilp_size8_only']={'status':int(res8.status),'optimum':float(-res8.fun) if res8.fun is not None else None,'m':[int(round(v)) for v in res8.x] if res8.x is not None else None}
    # verify w1 21-set
    p=os.path.join(ROOT,'runs','phase3','pod_l_lower','members','c7-l-w1','outputs','q2_21set.json')
    d=json.load(open(p)); pts=[(tuple(t[0]),tuple(t[1])) for t in d['points']]
    out['w1_21set_size']=len(pts); out['w1_21set_distinct']=len(set(pts))
    def near(u,v): return u==v or ((u[0]-v[0])%7 in (1,6) and (u[1]-v[1])%7 in (1,6)) # wrong? C7 adjacency: diff in {1,6} mod7 in Z7, not both coords; Q is Cayley on F7^2 with S
    def qadj(u,v): return ((u[0]-v[0])%7,(u[1]-v[1])%7) in Sset
    def q2adj(p1,p2):
        x,y=p1; xp,yp=p2
        if x==xp and y==yp: return False
        return (x==xp or qadj(x,xp)) and (y==yp or qadj(y,yp))
    bad=[]
    for i in range(len(pts)):
        for j in range(i+1,len(pts)):
            if q2adj(pts[i],pts[j]): bad.append((i,j))
    out['w1_21set_bad_pairs']=len(bad); out['w1_21set_independent']=len(bad)==0
    # Verify lift to C7^6: Q vertex (a,b) is coset of H=< (1,2,3)>: representatives (t, a+2t, b+3t) for t in F7
    H=(1,2,3)
    def words_of(v):
        a,b=v; return [(t,(a+H[1]*t)%7,(b+H[2]*t)%7) for t in range(7)]
    # lifted vertices of Q^2: (x,y) -> 7x7 words in F7^6
    def adjC7(u,v): d=(u-v)%7; return d in (1,6)
    words=[]
    for (x,y) in pts:
        for u in words_of(x):
            for v in words_of(y): words.append(u+v)
    out['lift_size']=len(words); out['lift_distinct']=len(set(words))
    badlift=0
    for i in range(len(words)):
        for j in range(i+1,len(words)):
            w1=words[i]; w2j=words[j]
            # conflict in C7^6 strong power iff all 6 coords equal-or-adjacent and not all equal
            if w1==w2j: continue
            if all(a==b or adjC7(a,b) for a,b in zip(w1,w2j)): badlift+=1
    out['lift_bad_pairs']=badlift; out['lift_independent']=badlift==0
    out['lift_rate']=float(len(words)**(1/6)) if words else None
    out['theta_Q2']=float(27.214530150240957); out['theta_floor_27_old']=27
    out['finite_only_note']='alpha(Q^2) <= 23 is a finite n=2 upper bound; it does NOT yield an all-n Theta(Q) bound (alpha is supermultiplicative; finite power bounds do not bound Shannon capacity).'
    with open(os.path.join(OUT,'audit_alpha_q2.json'),'w') as fh: json.dump(out,fh,indent=1)
    for k,v in out.items(): print(k,':',str(v)[:450])
if __name__=='__main__': main()

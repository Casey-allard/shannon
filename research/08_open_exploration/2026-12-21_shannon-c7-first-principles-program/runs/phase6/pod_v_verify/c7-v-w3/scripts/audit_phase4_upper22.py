#!/usr/bin/env python3
"""Independent audit of phase-4 upper alpha(Q^2)<=22 chain:
 (1) all integer size23 row-fibre solutions are 0/1 (MILP m0>=2,3,4 maxima);
 (2) 0/1 size23 supports form one Aut(Q)-orbit of size147; no-good cuts infeasible;
 (3) graph homomorphism Q[S0] -> complement(Q) infeasible (own AC/MRV backtracking).
Uses phase-4 representative S0."
"""
import sys,os,json,itertools,time
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
import scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); import qh_core as Q
OUT=os.path.join(HERE,'..','outputs'); ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
R=json.load(open(os.path.join(ROOT,'runs','phase4','pod_l_lower','members','c7-pod-l','outputs','verify_support_orbit.json')))
S0=[Q.VERTS[i] for i in R['rep']]; Sset=set(S0)

def bronk(adj):
    def bk(P,R,X,out):
        if not P and not X: out.append(sorted(R)); return
        u=max(P|X,key=lambda v:len(P&adj[v]))
        for v in list(P-adj[u]):
            bk(P&adj[v],R|{v},X&adj[v],out); P=P-{v}; X=X|{v}
    out=[]; bk(set(range(49)),set(),set(),out); return out

def main():
    S,A=Q.build((1,2,3)); t0=time.time(); out={}
    adj=[set(j for j in range(49) if A[i,j]) for i in range(49)]
    cliques=bronk(adj); out['num_max_cliques']=len(cliques)
    rows=[];cols=[];data=[]
    for r,C in enumerate(cliques):
        for x in C: rows.append(r); cols.append(x); data.append(1.)
    M=sp.csr_matrix((data,(rows,cols)),shape=(len(cliques),49))
    def solve(extra_rows=None,lb0=None,binary=False,obj=None):
        cons=[LinearConstraint(M,-np.inf,4*np.ones(len(cliques)))]
        if extra_rows is not None:
            Me=sp.csr_matrix(np.array(extra_rows)); cons.append(LinearConstraint(Me,-np.inf,22*np.ones(Me.shape[0])))
        if lb0 is not None:
            lb=np.zeros(49); lb[0]=lb0; bnd=Bounds(lb,4)
        else:
            bnd=Bounds(0,1) if binary else Bounds(0,4)
        integ=np.ones(49)
        if extra_rows is not None: # binary support setting
            bnd=Bounds(0,1)
        c=-np.ones(49) if obj is None else obj
        return milp(c=c,integrality=integ,bounds=bnd,constraints=cons,options={'time_limit':120})
    out['m0_constraints']={}
    for lb in [2,3,4]:
        res=solve(lb0=lb); out['m0_constraints'][lb]={'status':int(res.status),'max_sum':float(-res.fun) if res.fun is not None else None}
    out['m0_none_opt']=float(-solve(lb0=0).fun) if solve(lb0=0).fun is not None else None
    # Aut group = translations x linear aut
    lin=[]
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7==0: continue
        if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): lin.append((a,b,c,d))
    orbit=set()
    for tx,ty in Q.VERTS:
        for m in lin:
            a,b,c,d=m
            img=frozenset(((a*x+b*y+tx)%7,(c*x+d*y+ty)%7) for x,y in S0)
            orbit.add(img)
    out['orbit_size']=len(orbit); out['rep_in_orbit']=frozenset(S0) in orbit
    # all supports satisfy clique constraints
    clq_ok=True; sizes=set()
    for O in orbit:
        idx=[Q.IDX[x] for x in O]; sizes.add(len(O))
        if any(sum(1 for x in C if x in set(idx))>4 for C in cliques): clq_ok=False; break
    out['orbit_all_size23']=(sizes=={23}); out['orbit_all_clique_feasible']=clq_ok
    # no-good cuts infeasible
    extra=[[1 if Q.VERTS[x] in O else 0 for x in range(49)] for O in orbit]
    # objective zero, constraints sum m=23 needed; use LinearConstraint equality sum=23 plus no-good cuts
    Me=sp.csr_matrix(np.array(extra)); Msum=sp.csr_matrix(np.ones((1,49)))
    res=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=[LinearConstraint(M,-np.inf,4*np.ones(len(cliques))),LinearConstraint(Msum,23,23),LinearConstraint(Me,-np.inf,22*np.ones(len(extra)))],options={'time_limit':120})
    out['nogood_milp_status']=int(res.status); out['nogood_milp_message']=str(res.message); out['all_supports_covered']= (int(res.status)==2)
    # hom Q[S0] -> Qbar
    S0set=set(S0); idxS={v:i for i,v in enumerate(Q.VERTS)}
    A_list=[tuple(v) for v in Q.VERTS if v!=(0,0) and v not in set(S)]
    out['compl_nonedge_diff_count']=len(A_list)
    edges=[]; deg={v:0 for v in S0}
    for i,x in enumerate(S0):
        for y in S0[i+1:]:
            if A[idxS[x],idxS[y]]: edges.append((x,y)); deg[x]+=1; deg[y]+=1
    out['hom_domain_edges']=len(edges); out['hom_degree_hist']={d:list(deg.values()).count(d) for d in sorted(set(deg.values()))}
    # AC-3 + MRV backtracking; WLOG root->0 (translation target symmetry)
    dom={v:([ (0,0)] if v==S0[0] else [(x,y) for x in range(7) for y in range(7)]) for v in S0}
    # neighbor map
    nb={v:[] for v in S0}
    for x,y in edges: nb[x].append(y); nb[y].append(x)
    def allowed(u,v): # allowed pairs for adjacent domain vertices (targets differ by nonedge A)
        return lambda t,s: ((t[0]-s[0])%7,(t[1]-s[1])%7) in A_list
    def ac3(dom):
        q=[(u,v) for u in S0 for v in nb[u]]; changed=True
        while q:
            u,v=q.pop(0); new=[]
            for tu in dom[u]:
                if any(allowed(u,v)(tu,tv) for tv in dom[v]): new.append(tu)
            if len(new)<len(dom[u]):
                if not new: return False
                dom[u]=new
                for w in nb[u]:
                    if w!=v: q.append((w,u))
        return True
    nodes=0; depth=0
    def dfs(dom):
        nonlocal nodes
        nodes+=1
        if all(len(dom[v])==1 for v in S0): return True
        v=min((v for v in S0 if len(dom[v])>1),key=lambda v:len(dom[v]))
        for t in list(dom[v]):
            nd={w:list(dom[w]) for w in S0}; nd[v]=[t]; ok=True
            for w in nb[v]:
                nd[w]=[tw for tw in nd[w] if allowed(v,w)(t,tw)]
                if not nd[w]: ok=False; break
            if ok and ac3(nd) and dfs(nd): return True
        return False
    ok=ac3(dom); t1=time.time(); sat=dfs(dom) if ok else False; out['hom_unsat']=not sat; out['hom_search_nodes']=nodes; out['hom_seconds']=round(time.time()-t1,2)
    out['total_seconds']=round(time.time()-t0,2)
    with open(os.path.join(OUT,'audit_phase4_upper22.json'),'w') as fh: json.dump(out,fh,indent=1)
    for k,v in out.items(): print(k,':',str(v)[:400])
if __name__=='__main__': main()

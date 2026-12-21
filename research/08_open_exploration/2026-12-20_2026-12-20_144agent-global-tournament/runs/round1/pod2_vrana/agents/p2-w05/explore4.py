import sys, time, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import cvxpy as cp
import gadget_tools as GT

def alpha(A):
    nn=A.shape[0]; rows=[]
    for i,j in GT.edges(A):
        r=np.zeros(nn); r[i]=1; r[j]=1; rows.append(r)
    if rows:
        cons=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows)))
        res=milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0,1), constraints=cons, options={'presolve':True})
    else:
        res=milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0,1))
    return int(round(-res.fun))

def maximal_cliques(A):
    nn=A.shape[0]
    nbr=[0]*nn
    for i in range(nn):
        for j in range(nn):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(nn) if R>>i&1)); return
        ux=P|X; best_u=-1; best_cnt=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1
            cnt=(P&nbr[v]).bit_count()
            if cnt>best_cnt: best_cnt,best_u=cnt,v
            u&=~b
        cand=P&~nbr[best_u] if best_u>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<nn)-1,0); return out

def chibar_f(A, max_cliques=200000):
    nn=A.shape[0]
    if nn==0: return 0.0
    cl=maximal_cliques(A)
    if len(cl)>max_cliques: return None
    M=np.zeros((nn,len(cl)))
    for k,C in enumerate(cl):
        for v in C: M[v,k]=1.0
    res=linprog(np.ones(len(cl)), A_ub=-M, b_ub=-np.ones(nn), bounds=(0,None), method='highs')
    if not res.success: return None
    return float(res.fun)

def theta(A):
    nn=A.shape[0]
    X=cp.Variable((nn,nn), symmetric=True)
    ed=GT.edges(A)
    cons=[X>>0, cp.trace(X)==1]
    if ed:
        r=np.array([i for i,_ in ed]); c=np.array([j for _,j in ed])
        cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    p.solve(solver=cp.CLARABEL, verbose=False)
    if p.status not in ('optimal','optimal_inaccurate'): raise RuntimeError(p.status)
    return float(p.value)

def inv_row(A, do_theta=True, do_cbf=True):
    nn=GT.n(A)
    Ac=GT.complement(A)
    d={'n':nn,'m':int(A.sum()//2)}
    d['alpha']=float(alpha(A)); d['alpha_bar']=float(alpha(Ac))
    d['omega']=float(alpha(Ac))
    d['vt']=bool(GT.is_vt(A))
    if do_cbf:
        d['chibarf']=chibar_f(A)
        d['chibarf_bar']=chibar_f(Ac)
    if do_theta:
        d['theta']=theta(A); d['theta_bar']=theta(Ac)
    return d

def build(name):
    C5=GT.cycle(5); C7=GT.cycle(7); Cb7=GT.complement(C7)
    K1=GT.clique(1); K2=GT.clique(2); K3=GT.clique(3)
    base={'C5':C5,'C7':C7,'Cbar7':Cb7}
    if name=='id': return lambda A:A
    if name=='comp': return GT.complement
    if name=='cone': return GT.cone
    if name=='joinK2': return lambda A:GT.join(A,K2)
    if name=='unionK1': return lambda A:GT.disjoint_union(A,K1)
    if name=='unionK2': return lambda A:GT.disjoint_union(A,K2)
    if name=='lexK2': return lambda A:GT.lex(A,K2)
    if name=='lexKbar2': return lambda A:GT.lex(A,GT.empty(2))
    if name=='mycielski': return GT.mycielski
    if name=='join_comp_self': return lambda A:GT.join(A,GT.complement(A))
    if name=='union_comp_self': return lambda A:GT.disjoint_union(A,GT.complement(A))
    if name=='lex_comp_self': return lambda A:GT.lex(A,GT.complement(A))
    if name=='comp_lex_self': return lambda A:GT.complement(GT.join(A,GT.complement(A)))
    raise KeyError(name)

if __name__=='__main__':
    base_names=['Kbar_2','Kbar_3','C5','C7','Cbar7']
    base={'Kbar_2':GT.empty(2),'Kbar_3':GT.empty(3),'C5':GT.cycle(5),'C7':GT.cycle(7),'Cbar7':GT.complement(GT.cycle(7))}
    ops=['cone','joinK2','unionK1','unionK2','lexK2','lexKbar2','mycielski']
    for op in ops:
        f=build(op)
        print('==========',op)
        for bn in base_names:
            A=f(base[bn])
            if A.shape[0]>30: 
                print(bn,'n=',A.shape[0],'skip big'); continue
            t=time.time(); d=inv_row(A); dt=time.time()-t
            print(f"{bn:7s} n={d['n']:2d} a={d['alpha']:.0f} w={d['omega']:.0f} th={d.get('theta',float('nan')):.6f} cb={d.get('chibarf')} alpha_bar={d['alpha_bar']:.0f} theta_bar={d.get('theta_bar',float('nan')):.6f} cb_bar={d.get('chibarf_bar')} ({dt:.1f}s)")

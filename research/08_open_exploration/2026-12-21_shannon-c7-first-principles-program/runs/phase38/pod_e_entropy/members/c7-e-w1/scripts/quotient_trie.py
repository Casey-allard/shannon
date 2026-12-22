#!/usr/bin/env python3
"""Phase-31 w1: H-periodic quotient trie evaluator for n=9 best-R2 plane K.
K=rows [(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)].
H=Kperp; syndromes s=Kx in F7^3 (343). For q in Delta343:
p_q(x)=q(Kx)/|H|. Offsets d in D9={0,+-1}^9 (19683), W_d=u^wt,
weight q([d])W_d/Z, Z=sum q([d])W_d (=W0 constant for all q), trie DP.
Verifies all343 vertices q=delta_s equal uniform-H values and q uniform =
uniform F7^9; compares single-trie (x in H) vs true coset-average for mixtures."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
# precompute D9, syndrome, W
D9=[]; by_s=[[] for _ in range(343)]; cnt=Counter(); Wsum=np.zeros(343)
pow7=[7**(8-i) for i in range(9)]
for off in itertools.product((0,1,-1),repeat=9):
    vec=np.array([0 if x==0 else x for x in off],dtype=np.int64)%7
    s=(K@vec)%7; code=int(s[0]*49+s[1]*7+s[2]); wt=sum(1 for x in off if x!=0); w=u**wt
    D9.append((off,w,code)); by_s[code].append((off,w)); cnt[code]+=1; Wsum[code]+=w
print('D9',len(D9),'syndrome support',len(cnt),'cnt minmax',min(cnt.values()),max(cnt.values()),'Wsum minmax',Wsum.min(),Wsum.max(),'Z_uniform',Wsum.sum()/343)

def eval_cond(q):
    q=np.asarray(q,float); Z=float((q[None,:]*Wsum[None,:]).sum())
    items=[]
    for s,val in enumerate(q):
        if val>1e-18:
            for off,w in by_s[s]: items.append((off,w*val))
    n=9; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
    def rec(its,depth,den):
        groups={}
        for d,w in its:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; qz={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in qz.values()); H=-sum(v*math.log(v) for v in qz.values() if v>0); ph=phi(C)
        nodes[depth]+=1; EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in its if d[depth]==z]
            rec(sub,depth+1,v)
    rec(items,0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in items)/Z
    target=Ea*ln1u; Cfull=sum((w/Z)**2 for d,w in items)
    return dict(Z=float(Z),Ea=float(Ea),target=float(target),C_full=float(Cfull),EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),nodes=nodes,
                R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))

def eval_q(q):
    """True H-periodic evaluation: average conditional (x-syndrome) tries over
    t with weight q[t]; conditional weights q((t+s) mod7) W_d / Z (Z=W0)."""
    q=np.asarray(q,float)
    if np.max(np.abs(q-1.0/343))<1e-15:
        r=eval_cond(q); r['uniform_fast']=True; r['active']=343; return r
    active=[t for t in range(343) if q[t]>1e-15]
    ECg=np.zeros(9); ELg=np.zeros(9); EHg=np.zeros(9); EPg=np.zeros(9); targetg=0.0; Cfg=0.0; Eag=0.0
    for t in active:
        t0=t//49; t1=(t//7)%7; t2=t%7
        qt=np.zeros(343)
        for s in range(343):
            s0=s//49; s1=(s//7)%7; s2=s%7
            st=(((s0-t0)%7)*49+((s1-t1)%7)*7+((s2-t2)%7)); qt[st]=q[s]
        r=eval_cond(qt); w=q[t]
        ECg+=w*np.array(r['EC']); ELg+=w*np.array(r['EL']); EHg+=w*np.array(r['EH']); EPg+=w*np.array(r['Ephi'])
        targetg+=w*r['target']; Cfg+=w*r['C_full']; Eag+=w*r['Ea']
    return dict(n=9,active=len(active),Z=float(Wsum.mean()),Ea=float(Eag),target=float(targetg),C_full=float(Cfg),EC=ECg.tolist(),EL=ELg.tolist(),EH=EHg.tolist(),Ephi=EPg.tolist(),nodes=None,
                R_J=float(np.sum(-np.log(ECg))-targetg),R2=float(ELg.sum()-targetg),R_phi=float(EPg.sum()-targetg),R_full=float(-math.log(Cfg)-targetg),HminusL=float(EHg.sum()-targetg))

def eval_true_mixture(q):
    q=np.asarray(q,float); active=[t for t in range(343) if q[t]>1e-15]
    # conditional at x in coset t uses weights q((t+s) mod7) W_d; Z=W0 constant
    ER=0.0; EP=0.0; target=0.0; details=[]
    for t in active:
        # shifted syndrome weights q_t(s)=q(t+s) in F7^3
        t0,t1,t2=divmod(t,49)[0],divmod(t,49)[1]//7,divmod(t,49)[1]%7
        qt=np.zeros(343)
        for s in range(343):
            s0,s1,s2=divmod(s,49)[0],divmod(s,49)[1]//7,divmod(s,49)[1]%7
            st=(((t0+s0)%7)*49+((t1+s1)%7)*7+((t2+s2)%7))
            qt[st]=q[s]
        r=eval_cond(qt)
        ER+=q[t]*r['R2']; # r R2 = EL - target_t; need target terms separately
        ER+=q[t]*0.0
        # compute directly ELsum and target_t
        ELsum=r['R2']+r['target']; EPsum=r['R_phi']+r['target']
        details.append((t,q[t],r))
    # redo accumulate properly
    ELsum=0.0; EPsum=0.0; target=0.0
    for t,wt,r in details:
        ELsum+=wt*(r['R2']+r['target']); EPsum+=wt*(r['R_phi']+r['target']); target+=wt*r['target']
    return dict(R2=ELsum-target,R_phi=EPsum-target,active=len(active),details=[(t,float(wt),r['R2'],r['R_phi'],r['target']) for t,wt,r in details])

def uniform_n1():
    # direct n1 uniform: D={0,1,-1}, weights W/Z; same trie depth1
    D=[((0,),1.0),((1,),u),((-1,),u)]; Z=1+2*u
    C=(1+2*u*u)/(Z*Z); H=-((1/Z)*math.log(1/Z)+2*(u/Z)*math.log(u/Z)); ph=phi(C)
    Ea=(2*u)/Z; target=Ea*ln1u
    return dict(RJ=-math.log(C)-target,R2=-math.log(C)-target,Rphi=ph-target,Ea=Ea,target=target,C=C,Ephi=ph)

def main():
    t0=time.time(); out={}
    # all 343 vertices q=delta_s
    vrows=[]; tverts=time.time()
    for s in range(343):
        q=np.zeros(343); q[s]=1.0; r=eval_q(q); r.update(s=s,count=cnt[s],Wsum=float(Wsum[s])); vrows.append(r)
    out['vertices']=dict(count=343,wall=round(time.time()-tverts,3),
        R2_min=min(r['R2'] for r in vrows),R2_max=max(r['R2'] for r in vrows),R_phi_min=min(r['R_phi'] for r in vrows),R_phi_max=max(r['R_phi'] for r in vrows),
        R_J_min=min(r['R_J'] for r in vrows),R_J_max=max(r['R_J'] for r in vrows),R_full_min=min(r['R_full'] for r in vrows),R_full_max=max(r['R_full'] for r in vrows),
        HminusL_min=min(r['HminusL'] for r in vrows),HminusL_max=max(r['HminusL'] for r in vrows),
        Ea_min=min(r['Ea'] for r in vrows),Ea_max=max(r['Ea'] for r in vrows),counts={str(k):int(v) for k,v in sorted(Counter(cnt.values()).items())},
        row0=rrows0 if False else None)
    print('VERTICES wall',out['vertices']['wall'],'R2',out['vertices']['R2_min'],out['vertices']['R2_max'],'Rphi',out['vertices']['R_phi_min'],out['vertices']['R_phi_max'],'RJ',out['vertices']['R_J_min'],out['vertices']['R_J_max'],'Rfull',out['vertices']['R_full_min'],out['vertices']['R_full_max'])
    # uniform q
    qu=np.ones(343)/343; ru=eval_q(qu); n1=uniform_n1()
    out['uniform_q']=dict(result=ru,n1=n1,checks={'R2_minus_9n1R2':ru['R2']-9*n1['R2'],'RJ_minus_9n1RJ':ru['R_J']-9*n1['RJ'],'Rphi_minus_9n1Rphi':ru['R_phi']-9*n1['Rphi'],'Ea_minus_9n1Ea':ru['Ea']-9*n1['Ea'],'target_minus_9n1':ru['target']-9*n1['target'],'HminusL_minus_Hq_6ln7_9lntheta':ru['HminusL']-(math.log(343)+6*math.log(7)-9*math.log(theta))})
    print('UNIFORM q R2',ru['R2'],'RJ',ru['R_J'],'Rphi',ru['R_phi'],'Ea',ru['Ea'],'target',ru['target'],'checks',out['uniform_q']['checks'])
    # sample mixture g: syndrome code for (1,0,0) -> 49; test single vs true at t=.5
    g=49; qm=np.zeros(343); qm[0]=.5; qm[g]=.5
    r_single=eval_cond(qm); r_true=eval_q(qm)
    out['mixture_example']=dict(g=g,t=0.5,q_nonzero=[0,g],cond_xH={k:r_single[k] for k in ['R2','R_phi','R_J','R_full','Ea','target']},true={k:r_true[k] for k in ['R2','R_phi','R_J','R_full','Ea','target']},diff={'R2':r_single['R2']-r_true['R2'],'R_phi':r_single['R_phi']-r_true['R_phi']})
    print('MIX g',g,'cond_xH',out['mixture_example']['cond_xH'],'true',out['mixture_example']['true'],'diff',out['mixture_example']['diff'])
    out['D']={'size':len(D9),'syndrome_support':len(cnt),'cnt_hist':{str(k):int(v) for k,v in sorted(Counter(cnt.values()).items())},'Wsum_min':float(Wsum.min()),'Wsum_max':float(Wsum.max()),'Wsum_avg':float(Wsum.mean()),'Wsum_all_equal':bool(np.max(np.abs(Wsum-Wsum.mean()))<1e-12)}
    out['time_total']=round(time.time()-t0,3)
    with open(OUT/'quotient_trie.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['time_total'])
if __name__=='__main__': main()

"""Phase-5 extended D4-failure screen: new sparse escape supports (P3 & 77),
more coefficients on blocking supports, algebraic coefficient families,
F567 O34, and any enumerated size-7 blocking supports."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts')
P4=os.path.join(ROOT,'phase4','pod_t_tensor','agents','c7-t-w4')
for q in (P2,os.path.join(P4,'scripts')):
    if q not in sys.path: sys.path.insert(0,q)
from lib_p2 import P, rank_mod, flatten_matrix, build_tensor, load_hyperedges, random_max_escape, escape_free
from d4_fail_lib import solve
OUT=os.path.join(HERE,'..','outputs')
P2OUT=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs')
P4OUT=os.path.join(P4,'outputs')
def ranks_mod3(T,primes=(2,3,5,7,101)):
    A=np.zeros((P,P,P),dtype=object)
    for t,v in T.items(): A[t]=v
    out={}
    for m in range(3):
        M=flatten_matrix(A,3,(m,))
        out[str((m,))]={str(p):int(rank_mod(M,p)) for p in primes}
    return out
def to_np(T):
    A=np.zeros((P,P,P))
    for t,v in T.items(): A[t]=float(v)
    return A
def permute_entries(entries,perm):
    return {tuple(t[perm[i]] for i in range(3)):v for t,v in entries.items()}
def main():
    rng=np.random.default_rng(20261223)
    cands=[]
    def add(name,T,group): cands.append({"name":name,"group":group,"T":dict(T)})
    # F567 O34 allones (phase1 O34 permuted by [2,0,1])
    H77=json.load(open(os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','hitting77.json')))
    O34=[tuple(t) for t in H77['O_max_degeneration_free']]
    T34=build_tensor({t:1 for t in O34})
    add('O34_F567_allones',permute_entries(T34,[2,0,1]),'baseline')
    add('O34_F367_allones',permute_entries(T34,[0,2,1]),'baseline')
    # more random coeffs on 30+30 blocking supports
    for which in ('p3','77'):
        d=json.load(open(os.path.join(P4OUT,f'coord_blocking_{which}.json')))
        for si,s in enumerate(d['supports']):
            O=[tuple(t) for t in s['O']]
            for ci in range(3):
                vals=rng.choice([-3,-2,-1,1,2,3],size=len(O))
                add(f'dense2_{which}_{si}_r{ci}',build_tensor({t:int(v) for t,v in zip(O,vals)}),'coordblock_more')
            # algebraic coefficient families on these size7 supports
            for kind in ['prod_linear','poly_ijk','det_moment','paley_char','legendre_sum']:
                def coef(t):
                    i,j,k=t
                    if kind=='prod_linear': return (i+1)*(j+1)*(k+1)
                    if kind=='poly_ijk': return 1+i*j*k
                    if kind=='det_moment': return (j-i)*(k-i)*(k-j)
                    if kind=='paley_char':
                        qr={1,2,4}; chi=lambda x:0 if x%7==0 else (1 if x%7 in qr else -1)
                        return chi(j-i)*chi(k-i)
                    if kind=='legendre_sum':
                        qr={1,2,4}; chi=lambda x:0 if x%7==0 else (1 if x%7 in qr else -1)
                        return chi(i+j+k)
                ents={t:coef(t) for t in O}
                # if some coeff zero, support remains subset (fine); diagonal set 1
                add(f'alg_{which}_{si}_{kind}',build_tensor(ents),'alg_new')
    # random additional P3 maximal escape supports (greedy with fresh seed)
    off,he,sup=load_hyperedges('p3'); off=list(off)
    for i in range(25):
        O=random_max_escape(off,he,rng)
        add(f'new_p3_escape_{i}_ones',build_tensor({t:1 for t in O}),'new_p3')
        add(f'new_p3_escape_{i}_rnd',build_tensor({t:int(rng.choice([-2,-1,1,2])) for t in O}),'new_p3')
    # random additional P3 escape supports via random subsets of full P3 offdiag? use escape_free random greedy
    # additional 77 escape supports by local perturbations of phase2 77 supports
    m77=json.load(open(os.path.join(P2OUT,'escape77_milp.json')))['supports']
    for i,x in enumerate(m77):
        O=set(tuple(t) for t in x['O'])
        # random single swap attempt preserving escape
        for rep in range(2):
            O2=set(O)
            rem=list(O2); addcand=[t for t in off if False]
        # random coefficients on each 77 support (2)
        for rep in range(2):
            add(f'77rec{i}_rnd{rep}',build_tensor({t:int(rng.choice([-2,-1,1,2])) for t in O}),'77_rnd')
    # enumerated size7 blocking supports (if available)
    for which in ('p3','77'):
        p=os.path.join(OUT,f'enum_blocking7_{which}.json')
        if os.path.exists(p):
            d=json.load(open(p))
            for i,s in enumerate(d.get('solutions',[])[:80]):
                O=[tuple(t) for t in s['O']]
                add(f'block7_{which}_{i}_ones',build_tensor({t:1 for t in O}),'block7')
    print('total extended candidates',len(cands),flush=True)
    rows=[]; flagged=[]; t0=time.time()
    for idx,c in enumerate(cands):
        T=c['T']; Anp=to_np(T); mods=ranks_mod3(T)
        rms,X=solve(Anp,starts=2,seed=5000+idx,max_nfev=100)
        r={'name':c['name'],'group':c['group'],'nnz':int((Anp!=0).sum()),
           'offdiag_nnz':int(sum(1 for t,v in T.items() if v!=0 and not(t[0]==t[1]==t[2]))),
           'mod_ranks_min':{k:min(v.values()) for k,v in mods.items()},'d4_rms':rms}
        rows.append(r)
        if rms>1e-11:
            flagged.append(r); print('FLAG',r,flush=True)
        if idx%50==0: print('progress',idx,'/',len(cands),'time',round(time.time()-t0,1),flush=True)
        if idx%20==0:
            with open(os.path.join(OUT,'extend_screen_partial.json'),'w') as pf: json.dump({"done":idx+1,"rows":rows,"flagged":flagged},pf)
    out={"num_candidates":len(cands),"num_flagged":len(flagged),"flagged":flagged,"rows":rows}
    with open(os.path.join(OUT,'extend_screen_full.json'),'w') as fh: json.dump(out,fh,indent=1)
    print('done',len(cands),'flagged',len(flagged),'time',round(time.time()-t0,1),flush=True)
if __name__=='__main__': main()

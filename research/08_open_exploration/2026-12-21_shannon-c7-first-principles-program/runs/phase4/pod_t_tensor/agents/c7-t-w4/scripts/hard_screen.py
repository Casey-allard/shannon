"""Large numerical screen for sparse hard candidates whose D4 restriction may fail.

Generates:
  * 30+30 new coordinate-blocking escape supports (size7, P3 & F357) with
    all-ones and random integer coefficients;
  * Phase2 P3 rank-drop supports (16 records) and 31 77 MILP escape supports
    (all-ones);
  * all diagonal+single-offdiag tensors for P3 (56 triples) with coeff +-1;
  * translation-orbit tensors (P3 8, F357 10 patterns);
  * random subsets of lead O20 / O34 / rank5 supports with random coefficients.
For each: exact/modular flattening ranks and analytic-Jacobian D4 least-squares
RMS residual (diagnostic only).  Candidates with RMS > 1e-11 flagged.
"""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts'))
from lib_p2 import rank_mod, flatten_matrix, P
from d4_fail_lib import solve
OUT=os.path.join(HERE,'..','outputs')
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs')

def ranks_mod3(T, primes=(2,3,5,7,101)):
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

def build(entries,diag=1):
    T={}
    for v in range(P): T[(v,v,v)]=float(diag)
    for t,c in entries.items():
        if c: T[tuple(t)]=float(c)
    return T

def main():
    rng=np.random.default_rng(20261221)
    cands=[]
    def add(name,T,group):
        cands.append({"name":name,"group":group,"T":dict(T)})
    # baseline knowns
    L=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-pod-t','outputs','minimal_hitting.json')))
    lead_O20=[tuple(t) for t in L['O']]
    H77=json.load(open(os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','hitting77.json')))
    O34=[tuple(t) for t in H77['O_max_degeneration_free']]
    q4=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json')))
    Q4=[tuple(t) for t,v in q4['nonzero_entries'] if not(t[0]==t[1]==t[2])]
    add('baseline_lead_O20',build({t:1 for t in lead_O20}),'baseline')
    add('baseline_O34',build({t:1 for t in O34}),'baseline')
    add('baseline_O7_Q4',build({t:1 for t in Q4}),'baseline')
    # coordinate-blocking supports
    for which in ('p3','77'):
        d=json.load(open(os.path.join(OUT,f'coord_blocking_{which}.json')))
        for si,s in enumerate(d['supports']):
            O=[tuple(t) for t in s['O']]
            add(f'coordblock_{which}_{si}_ones',build({t:1 for t in O}),'coordblock')
            # two random coefficient patterns with diagonal 1
            for ci in range(2):
                coeff={t:int(rng.choice([-2,-1,1,2])) for t in O}
                add(f'coordblock_{which}_{si}_rnd{ci}',build(coeff),'coordblock')
    # P3 phase2 records
    p3rec=json.load(open(os.path.join(P2,'escape_search_p3.json')))['rank_drop_records']
    for i,x in enumerate(p3rec):
        add(f'p3rec{i}',build({tuple(t):1 for t in x['O']}),'p3_phase2')
    # 77 phase2 supports
    m77=json.load(open(os.path.join(P2,'escape77_milp.json')))['supports']
    for i,x in enumerate(m77):
        add(f'77rec{i}_rank{tuple(x["ranks_tuple"])}',build({tuple(t):1 for t in x['O']}),'77_phase2')
    # single offdiag P3
    offp3=[t for t in itertools.product(range(P),repeat=3) if not(t[0]==t[1]==t[2])
           and ((t[1]-t[0])%P in (0,1,6)) and ((t[2]-t[0])%P in (0,1,6))]
    for i,t in enumerate(sorted(set(offp3))):
        add(f'single_p3_{i}_plus',build({t:1}),'single')
        add(f'single_p3_{i}_minus',build({t:-1}),'single')
    # translation orbits P3 and F357
    for which,pats in [('p3',[(db,dc) for db in (-1,0,1) for dc in (-1,0,1) if (db,dc)!=(0,0)]),
                       ('77',[(-1,-2),(-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1),(1,2)])]:
        for pi,(db,dc) in enumerate(pats):
            O=[(a%P,(a+db)%P,(a+dc)%P) for a in range(P)]
            add(f'orbit_{which}_{pi}_ones',build({t:1 for t in O}),'orbit')
            add(f'orbit_{which}_{pi}_alt',build({t:((-1)**a) for a,t in enumerate(O)}),'orbit')
    # random subsets/coeffs of lead O20 and O34
    for base_name,base,szs in [('O20',lead_O20,[1,2,3,4,5,6,8,10,12,16,20]),('O34',O34,[1,2,3,5,7,10,14,20,28,34])]:
        for sz in szs:
            for rep in range(2):
                sub=[base[int(j)] for j in rng.choice(len(base),size=min(sz,len(base)),replace=False)]
                coeff={t:int(rng.choice([-2,-1,1,2])) for t in sub}
                add(f'rndsub_{base_name}_sz{sz}_{rep}',build(coeff),'rndsub')
    print('total candidates',len(cands),flush=True)
    rows=[]; flagged=[]
    t0=time.time()
    for idx,c in enumerate(cands):
        T=c['T']; Anp=to_np(T)
        mods=ranks_mod3(T)
        rms,X=solve(Anp,starts=2,seed=1000+idx,max_nfev=100)
        rec={"name":c['name'],"group":c['group'],"nnz":int((Anp!=0).sum()),
             "offdiag_nnz":int(sum(1 for t,v in T.items() if v!=0 and not(t[0]==t[1]==t[2]))),
             "mod_ranks_min":{k:min(v.values()) for k,v in mods.items()},
             "d4_rms":rms}
        rows.append(rec)
        if rms>1e-11:
            flagged.append(rec); print('FLAG',rec,flush=True)
        if idx%40==0: print('progress',idx,'/',len(cands),'time',round(time.time()-t0,1),flush=True)
    with open(os.path.join(OUT,'hard_screen.json'),'w') as fh:
        json.dump({"num_candidates":len(cands),"num_flagged":len(flagged),
                   "flagged":flagged,"rows":rows},fh,indent=1)
    print('done',len(cands),'flagged',len(flagged),'time',round(time.time()-t0,1),flush=True)
if __name__=='__main__': main()

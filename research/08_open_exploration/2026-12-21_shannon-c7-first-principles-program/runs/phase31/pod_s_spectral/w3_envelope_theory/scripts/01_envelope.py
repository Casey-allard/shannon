#!/usr/bin/env python3
"""Phase 31: sharp bounded Jensen-gap envelope G(mu,v), baseline Y_i moments/distributions."""
import itertools,json,math,os,sys
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);LN=math.log(1/U);L=math.log(7)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);ac=np.sum(D9!=0,axis=1);wD=(U**ac).astype(float)

def G(mu,v):
    d=L-mu
    if v<=0:return 0.0
    return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))

def baseline_distributions(K):
    K=np.asarray(K,dtype=np.int64)%P
    mask=np.all((D9@K.T)%P==0,axis=1);idx=np.where(mask)[0]
    ds=D9[idx];wt=wD[idx];Z=float(wt.sum());prob=wt/Z
    levels=[[] for _ in range(9)]
    def rec(ids,level,prefprob):
        # ids indexes into prob; prefprob=sum prob[ids]
        bysym={}
        for ii in ids:
            sym=int(ds[ii,level]);bysym.setdefault(sym,[]).append(ii)
        tot=sum(float(prob[ii]) for ii in ids)
        Cc=sum((sum(float(prob[ii]) for ii in arr)/tot)**2 for arr in bysym.values())
        y=-math.log(Cc)
        levels[level].append({'prob':tot,'C':Cc,'Y':y})
        if level+1<9:
            for sym,arr in bysym.items(): rec(arr,level+1,prefprob)
    rec(list(range(len(idx))),0,1.0)
    stats=[]
    for lev in range(9):
        rows=levels[lev]; tot=sum(r['prob'] for r in rows)
        # compress by rounded Y/C
        comp={}
        for r in rows:
            key=round(r['Y'],13)
            if key not in comp: comp[key]={'C':r['C'],'prob':0.0}
            comp[key]['prob']+=r['prob']
        mu=sum(r['prob']*r['Y'] for r in rows)/tot
        second=sum(r['prob']*r['Y']**2 for r in rows)/tot
        v=second-mu*mu
        EC=sum(r['prob']*r['C'] for r in rows)/tot
        g=mu+math.log(EC);Gv=G(mu,v)
        stats.append({'level':lev+1,'num_prefixes':len(rows),'distribution':sorted([{'C':z['C'],'Y':z['prob'] and math.log(1/z['C']),'prob':z['prob']} for z in comp.values()],key=lambda x:x['C']),
                      'mu_EY':mu,'var_Y':v,'E_C':EC,'g_actual':g,'G_mu_v':Gv,'gap_actual_minus_G':g-Gv,
                      'E_e_minusY_min':math.exp(Gv-mu)})
    return stats

def main():
    K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
    stats=baseline_distributions(K)
    # metrics direct from previous formula / stats
    EC=np.array([s['E_C'] for s in stats]);mu=np.array([s['mu_EY'] for s in stats]);vv=np.array([s['var_Y'] for s in stats]);g=np.array([s['g_actual'] for s in stats]);Gv=np.array([s['G_mu_v'] for s in stats])
    # target / E[a] baseline (from prior phase)
    E=2.8012439555457234;target=E*LN;RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(mu)-target)
    out={'L':L,'baseline':{'mu':mu.tolist(),'var':vv.tolist(),'E_C':EC.tolist(),'g':g.tolist(),'G':Gv.tolist(),
                              'sum_g':float(g.sum()),'sum_G':float(Gv.sum()),'sum_mu':float(mu.sum()),
                              'R_J':RJ,'R2':R2,'target':target,'E_a':E,'c0_R2_over_9':R2/9,
                              'lower_bound_RJ_plus_sumG':RJ+float(Gv.sum()),
                              'actual_R2_minus_lower':R2-(RJ+float(Gv.sum())),
                              'sum_gap_actual_minus_G':float(np.sum(g-Gv))},
           'levels':stats,
           'formula':{'G':'G(mu,v)=ln[(d^2 exp(v/d)+v exp(-d))/(d^2+v)], d=L-mu, 0<=v<=mu*d; extremizer two-point {a=mu-v/d, L} with P(L)=v/(d^2+v), P(a)=d^2/(d^2+v)',
                      'Tsystem':'{1,y,y^2,e^{-y}} Wronskian=-2e^{-y} !=0 on[0,L]; lower moment bound extremal supported at interior contact a (double) and endpoint L (simple); dual quadratic q tangent at a and matches at L with q<=f',
                      'R2_identity':'R2=R_J+sum_i g_i; thus R2>=R_J+sum G_i(mu_i,v_i)'},
           'convexity_checks':{}}
    # sample convexity of G on grid: check Hessian eigenvalues / midpoint convexity
    rng=np.random.default_rng(31);viol=0;maxeig=-1e9
    for _ in range(1000):
        mu1=rng.uniform(.05,L-.05);mu2=rng.uniform(.05,L-.05);vmax1=mu1*(L-mu1);vmax2=mu2*(L-mu2)
        v1=rng.uniform(0,vmax1);v2=rng.uniform(0,vmax2)
        m=.5*(mu1+mu2);v=.5*(v1+v2)
        if v>m*(L-m)+1e-15:continue
        if G(m,v) > .5*(G(mu1,v1)+G(mu2,v2))+1e-10:viol+=1
    out['convexity_checks']={'midpoint_convexity_violations_of_1000':viol,'note':'numeric test only'}
    with open(os.path.join(OUT,'01_envelope.json'),'w') as f:json.dump(out,f,indent=2)
    print('baseline summary',{k:out['baseline'][k] for k in ['sum_g','sum_G','R_J','R2','target','c0_R2_over_9','lower_bound_RJ_plus_sumG','actual_R2_minus_lower','sum_gap_actual_minus_G']})
    for s in stats:
        print('i',s['level'],'mu',s['mu_EY'],'var',s['var_Y'],'EC',s['E_C'],'g',s['g_actual'],'G',s['G_mu_v'],'gap',s['gap_actual_minus_G'],'nprefix',s['num_prefixes'],'dist',[(round(z['C'],6),round(z['prob'],6)) for z in s['distribution']])
    print('convexity',out['convexity_checks'])
if __name__=='__main__':main()

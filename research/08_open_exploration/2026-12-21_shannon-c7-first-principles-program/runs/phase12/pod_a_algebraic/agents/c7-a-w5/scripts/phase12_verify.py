#!/usr/bin/env python3
"""Phase-12 independent verification: Gibbs variational signs/local potentials,
n=3 P3 constraints, Fourier-width samples, w1 dual values, w2 B&B audit.
Outputs outputs/phase12_verification.json."""
import sys, os, json, math, itertools, subprocess
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.abspath(os.path.join(HERE,'..','outputs'))
AG=os.path.abspath(os.path.join(HERE,'..','..')); RUNS=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
Q=7; u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); LN49=math.log(49); LN7=math.log(7)
B=[0,1,6,2,5]
states=[list(x) for x in itertools.product(range(7),repeat=3)]
idx={tuple(x):i for i,x in enumerate(states)}

def load(p):
    with open(p) as f: return json.load(f)

def Rmatrix():
    rows=[]; ar=[]
    for b in itertools.product(B,repeat=3):
        if all(v==0 for v in b): continue
        for typ in ('c','s'):
            row=[]
            for x in states:
                t=2*math.pi*sum(bi*xi for bi,xi in zip(b,x))/7
                row.append(math.cos(t) if typ=='c' else math.sin(t))
            rows.append(row); ar.append((typ,b))
    return np.array(rows), ar

def main():
    out={'constants':{'u1':u1,'theta':th,'ln49':LN49,'ln7':LN7}}
    # ---------- Gibbs variational signs ----------
    rng=np.random.default_rng(123)
    tests=[]
    for trial in range(5):
        n=2; N=49
        p=rng.dirichlet(np.ones(N)); f=rng.normal(size=N)
        H=float(-np.sum(p*np.log(p)))
        fm=f.min(); ex=np.exp(-(f-fm)); Z=float(ex.sum()*math.exp(-fm)); q=ex/ex.sum()
        R=float(p@f+math.log(Z))
        KL=float(np.sum(p*np.log(p/q)))
        tests.append({'trial':trial,'H':H,'R_f':R,'R_minus_H':R-H,'KL_p_q':KL,'diff_R_H_minus_KL':abs((R-H)-KL)})
    # equality f=-log p - const
    p=rng.dirichlet(np.ones(49)); f=-np.log(p)+3.7
    H=float(-np.sum(p*np.log(p))); fm=f.min(); ex=np.exp(-(f-fm)); Z=float(ex.sum()*math.exp(-fm)); R=float(p@f+math.log(Z))
    out['gibbs_variational']={'random_tests':tests,'R_minus_H_nonneg':all(t['R_minus_H']>=-1e-12 for t in tests),
        'identity_R_eq_H_plus_KL_residual':max(t['diff_R_H_minus_KL'] for t in tests),
        'equality_at_f_minus_logp':{'R_minus_H':R-H,'q_equals_p_maxdev':float(np.max(np.abs(ex/ex.sum()-p)))},
        'formula':'q_f=e^{-f}/Z, Z=sum e^{-f}, R_f(p)=E_p[f]+ln Z=H(p)+D(p||q_f)>=H(p); equality f=-ln p-const; H(p)=inf_f R_f(p). Inf over restricted local f gives upper bounds R_f>=H; U(f)=inf_p R_f(p)>=inf_p H; inf_f U(f) is an UPPER bound on min_P H, not a lower bound (finding U(f)<ln49 would give counterexample H(p)<=R_f(p)<ln49).'}
    # w1 results
    w1=load(os.path.join(AG,'c7-a-w1','outputs','01_gibbs_local_dual.json'))
    w1sum={}
    for n in ['2','3']:
        rec={}
        for kind,recs in w1[n].items():
            rec[kind]={'best_D':[r['best']['D'] for r in recs],'best_H':[r['best']['H'] for r in recs],
                       'best_support':[r['best_p_support'] for r in recs]}
        w1sum[n]=rec
    out['w1_gibbs_results']={'n2_n3':w1sum,'n2_p2_local_dual':w1.get('n2_p2_local_dual'),
        'target_n2':2*(2/3)*LN7,'target_n3':LN49,
        'any_D_below_target':any(v['best_D'][i]<(2*(2/3)*LN7 if n=='2' else LN49) for n in ['2','3'] for v in w1sum[n].values() for i in range(len(v['best_D']))),
        'full12_at_p2_equals_H':abs(w1['n2_p2_local_dual']['full12']['D_at_p2_.56']-w1['n2_p2_local_dual']['full12']['H_at_p2'])}
    # ---------- n=3 P3 constraints ----------
    R3,ar=Rmatrix(); sv=np.linalg.svd(R3,compute_uv=False); rank=int(np.sum(sv>1e-8))
    W=np.eye(7)
    for i in range(7): W[i,(i+1)%7]=W[i,(i-1)%7]=u1
    W3=np.kron(np.kron(W,W),W)
    # p1,p2
    den=5-u1-u1*u1
    p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u1)/den; p1[3]=1/den; p1[5]=(1+u1-u1*u1)/den
    n2=load(os.path.join(RUNS,'phase10','pod_e_entropy','members','c7-e-w1','outputs','n2_minimizers.json'))
    p2=None
    for r in n2:
        if abs(r['s']-u1)<1e-12:
            p2=np.array(r['p'],dtype=float); p2=p2/p2.sum(); break
    Hvec=np.array([1 if (x[0]+2*x[1]+3*x[2])%7==0 else 0 for x in states],dtype=float)/49
    p1_3=np.kron(np.kron(p1,p1),p1); p1p2=np.kron(p1,p2)
    samples3={'p1^3':p1_3,'p1xp2':p1p2,'H':Hvec,'uniform':np.ones(343)/343}
    w3=load(os.path.join(AG,'c7-a-w3','outputs','phase12_counterexample.json'))
    pw3=np.array(w3['p'],dtype=float)
    samples3['w3_counterexample']=pw3
    P3={}
    for label,p in samples3.items():
        p=p/p.sum()
        P3[label]={'sum':float(p.sum()),'min':float(p.min()),'support':int(np.sum(p>1e-12)),
                   'R3_residual_max':float(np.max(np.abs(R3@p))),
                   'W3p_minus_theta_m3_max':float(np.max(np.abs(W3@p-th**-3))),
                   'W3p_min':float((W3@p).min()),'W3p_max':float((W3@p).max())}
    out['P3_constraints']={'B':[0,1,6,2,5],'n_zero_fourier_modes':124,'real_rows':int(R3.shape[0]),'rank':rank,
        'kernel_dim':343-rank,'polytope_dim_after_sum':343-rank-1,'singular_min_nonzero':float(sv[sv>1e-8].min()),
        'equivalence':'P3={p in Delta_343: Fourier(p)=0 on B^3\\{0}} = {p: W3 p=theta^-3 1}','samples':P3}
    # ---------- Fourier width samples ----------
    def H2q(p,n):
        F=np.fft.fftn(p.reshape([7]*n)); q=np.abs(F)**2/np.sum(np.abs(F)**2)
        H2p=-math.log(float(np.sum(p*p))); H2Q=-math.log(float(np.sum(q*q)))
        # autocorrelation R: sum_h c(h)^2/(49 S2^2), N=7^n; R=7*sum q^2
        c=np.fft.ifftn(np.abs(F)**2).real; S2=float(np.sum(p*p))
        R=float(np.sum(c*c)/(49*S2*S2))
        return H2p,H2Q,float(np.sum(q*q)),int(np.sum(q>1e-14)),R
    fw={}
    for label,p,n in [('p1',p1,1),('p1^2',np.kron(p1,p1),2),('p2',p2,2),('p1^3',p1_3,3),('p1xp2',p1p2,3),('H',Hvec,3),('uniform',np.ones(343)/343,3),('w3_counterexample',pw3,3)]:
        H2p,H2Q,s2,supp,R=H2q(p,n); target=n/3*LN7
        fw[label]={'n':n,'H2_p':H2p,'H2_q':H2Q,'target_n_over_3_ln7':target,'H2q_minus_target':H2Q-target,
                   'Fourier_width_fails':bool(H2Q>target+1e-9),'sum_q2':s2,'q_support_gt1e-14':supp,
                   'R_autocorr':R,'R_ge_1':bool(R>=1-1e-9),'renyi2_uncertainty_margin':H2p+H2Q-n*LN7}
    out['fourier_width_samples']=fw
    out['w3_notes_inconsistency']={'reported_random_LP_min_R':w3.get('R'),'reported_H2q':w3.get('H2q'),'notes_say_no_counterexample':True,'flag':'w3 output random_LP_vertices has min_R .372 and n_R_below_1=120 plus phase12_counterexample R=.4246 H2q=2.8025>ln7, while notes text says all R>=1/no counterexample; notes stale/inconsistent'}
    # ---------- w2 B&B audit ----------
    w2=load(os.path.join(AG,'c7-a-w2','outputs','bnb_n2.json'))
    repro=load(os.path.join(OUT,'repro_w2_bnb.json'))
    cmp={k:{'w2_LB':w2['cases'][k]['certified_global_LB'],'repro_LB':repro['cases'][k]['certified_global_LB'],
            'w2_open':w2['cases'][k]['open_boxes'],'repro_open':repro['cases'][k]['open_boxes'],
            'w2_nodes':w2['cases'][k]['nodes'],'repro_nodes':repro['cases'][k]['nodes']} for k in w2['cases']}
    out['w2_bnb_audit']={'reproduced':cmp,'all_LB_match_1_16':all(abs(v['w2_LB']-0.0625)<1e-15 and abs(v['repro_LB']-0.0625)<1e-15 for v in cmp.values()),
        'bound_validity':'A=W2(s) entrywise>=0; q(l+d)=l^T A l+2(Al)^T d+d^T A d >= q(l)+2 min_{0<=d<=w,sum d=R}(Al)^T d; minimization over box slice is exact fractional knapsack sorting rational (Al)_i; Fractions only. Splits [l_i,(l_i+u_i)/2],[mid,u_i] exact; boxes cover [0,1]^49 and sum constraints; pruning lb>=mstar exact; safe.',
        'endpoints_enclosure':'rational endpoints l=0,u=1; Rational midpoints; exact Fraction LB; heap uses float only for ordering; certified update float comparison can only understate, not overstate; reported LB 1/16 valid lower bound. No saved open-box tree/certificate file, only rerun reproduces stats.',
        'caveats':'README table says open_boxes 61 vs JSON/repro 12; stale table. No finite global certificate (gap ~.0287-.0308); not claimed closed; budget60 nodes.','README_open_boxes_claim':61,'JSON_open_boxes':w2['cases']['14/25']['open_boxes']}
    print(json.dumps({k:v for k,v in out.items() if k in ('w1_gibbs_results','P3_constraints','w2_bnb_audit','w3_notes_inconsistency')},indent=1,default=str)[:3500])
    with open(os.path.join(OUT,'phase12_verification.json'),'w') as f: json.dump(out,f,indent=2,default=str)
if __name__=='__main__': main()

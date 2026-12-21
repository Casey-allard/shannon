#!/usr/bin/env python3
"""Read-only Phase-10 peer checks, w3 CE identity spot-check on hyperplane,
and definition/constant checks (I_q sign, m_n vs L_n, qx/qnorm)."""
import sys, os, json, math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); AGENTS=os.path.abspath(os.path.join(HERE,'..','..'))
def jl(p):
    try:
        with open(p) as f: return json.load(f)
    except Exception as e: return {'_error':repr(e),'_path':p}
def main():
    out={}
    # peer summaries
    lead_n1=jl(os.path.join(AGENTS,'lead','outputs','entropy_n1.json'))
    lead_n2=jl(os.path.join(AGENTS,'lead','outputs','entropy_n2.json'))
    out['lead']={'n1_rows':len(lead_n1.get('table',[])),'n2_rows':len(lead_n2.get('table',[])),
                 'n1_min_c':min(r.get('c',1e9) for r in lead_n1.get('table',[])) if lead_n1.get('table') else None}
    w2=jl(os.path.join(AGENTS,'c7-a-w2','outputs','entropy_gap_analysis.json'))
    out['c7-a-w2']={'any_c_nonpositive':w2.get('any_c_nonpositive'),'verdict_head':str(w2.get('verdict',''))[:220]}
    w1_03=jl(os.path.join(AGENTS,'c7-a-w1','outputs','03_delsarte_lp_nd.json'))
    out['c7-a-w1']={'files_present':sorted(f for f in os.listdir(os.path.join(AGENTS,'c7-a-w1','outputs')) if f.endswith('.json')),
                    '03_keys':list(w1_03.keys())[:4] if isinstance(w1_03,dict) else None,
                    '03_pass_flags':{k:v.get('passes_floor') for k,v in w1_03.items() if isinstance(v,dict)} if isinstance(w1_03,dict) else None,
                    'note':'w1 LP/Delsarte bounds weaker (passes_floor False is about LP bound not counterexample); no counterexample'}
    w3=jl(os.path.join(AGENTS,'c7-a-w3','outputs','phase10_entropy_attack.json'))
    out['c7-a-w3']={'verdict_head':str(w3.get('verdict',''))[:220],'keys':list(w3.keys())[:8]}
    w4=jl(os.path.join(AGENTS,'c7-a-w4','outputs','phase10_search.json'))
    out['c7-a-w4']={'any_violation':w4.get('any_violation'),'overall_violations':w4.get('overall_violations'),'n_configs':len(w4.get('configs',[]))}
    # w3 CE identity spot-check at hyperplane H
    U1=1/(2*math.cos(math.pi/7)); states=list(__import__('itertools').product(range(7),repeat=3))
    W=np.eye(7)
    for i in range(7): W[i,(i+1)%7]=W[i,(i-1)%7]=U1
    W3=np.kron(np.kron(W,W),W)
    H=[x for x in states if (x[0]+2*x[1]+3*x[2])%7==0]
    idx={x:i for i,x in enumerate(states)}; p=np.zeros(343)
    for x in H: p[idx[x]]=1/49
    m=float(p@W3@p); L=-math.log(m); Hval=math.log(49)
    q=np.outer(p,p)*W3/m
    row=q.sum(axis=1); col=q.sum(axis=0)
    # H(Y|X)= -sum_x p_x sum_y (q_xy/p_x) ln(q_xy/p_x) on support
    HYgX=0.0
    for x in np.where(p>1e-15)[0]:
        for y in np.where(q[x]>1e-300)[0]:
            HYgX -= q[x,y]*math.log(q[x,y]/p[x])
    a=np.zeros((343,343))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            if any(abs(q[i,j])>0 for _ in [0]):
                a[i,j]=sum(1 for u,v in zip(x,y) if (u-v)%7 in (1,6))
    Ea=float((q*a).sum()); nLambda=Ea
    Iq=L-Ea*math.log(1/U1)
    # KL direct
    KL=0.0
    for i in range(343):
        for j in range(343):
            if q[i,j]>1e-300:
                KL+=q[i,j]*math.log(q[i,j]/(p[i]*p[j]))
    # CE sum p_x h(p_x/m)
    def hb(t): return -t*math.log(t)-(1-t)*math.log(1-t)
    CE=sum(px*hb(px/m) for px in p if px>0)-nLambda*math.log(1/U1)
    out['identity_checks']={
        'q_row_marginals_max_dev':float(np.max(np.abs(row-p))),
        'q_col_marginals_max_dev':float(np.max(np.abs(col-p))),
        'q_sum':float(q.sum()),
        'H_minus_L':Hval-L,
        'H_Y_given_X':HYgX,
        'identity_H_minus_L_eq_HYgX_minus_nLam_ln1s':HYgX-nLambda*math.log(1/U1),
        'identity_residual':abs((Hval-L)-(HYgX-nLambda*math.log(1/U1))),
        'I_q_formula':Iq,'I_q_direct_KL':KL,'KL_residual':abs(Iq-KL),
        'I_q_positive':bool(Iq>0),
        'CE_lower_bound_at_H':CE,
        'CE_positive_at_H':bool(CE>0),
        'm_vs_L':{'m':m,'L':L,'exp_minus_L':math.exp(-L),'residual':abs(m-math.exp(-L))},
        'qx_definition':{'norm2':float(p@p),'m':m,'qx':float(p@p)/m,'exp_L_plus_ln1qx':math.exp(L+math.log(m/float(p@p)))},
    }
    print(json.dumps(out,indent=2,default=str)[:3500])
    with open(sys.argv[sys.argv.index('--out')+1],'w') as f: json.dump(out,f,indent=2,default=str)
if __name__=='__main__': main()

"""01_reductions_and_status.py -- Phase 9 collision-bound status, exact constants,
Fourier reduction checks and n=3 hyperplane equality. No heavy runs."""
import itertools,json,math,os
import numpy as np
P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'
P8=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w1_face_fourier/outputs/summary.json')

def main():
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u1=1/(2*math.cos(math.pi/7))
    l7=math.log(7); lth=math.log(theta)
    # W=I+u1 A(C7), eigenvalues 1+2u1 cos(2pi k/7)
    lam=[1+2*u1*math.cos(2*math.pi*k/7) for k in range(7)]
    zero=[k if k<=3 else k-7 for k in range(7) if abs(lam[k])<1e-12]
    # n=3 hyperplane H=K^perp, K=span(1,2,3)
    xs=list(itertools.product(range(P),repeat=3)); B=[0,1,2,5,6]; rows=[]
    for xi in itertools.product(B,repeat=3):
        if not any(xi): continue
        first=next(v for v in xi if v!=0)
        if first in (5,6): continue
        ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/P for x in xs]
        rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
    A=np.array(rows)
    H=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]
    p=np.zeros(len(xs)); p[H]=1/len(H)
    resid=float(np.max(np.abs(A@p)))
    Hval=-sum(v*math.log(v) for v in p if v>0); coll=float(np.sum(p*p))
    # phase8 probe values if present
    probes={}
    if os.path.exists(P8):
        with open(P8) as f: s8=json.load(f)
        probes={'n2_min_H_seen':s8['n2_samples']['min_entropy'],'n2_max_collision_sample':s8['n2_samples']['max_collision_sample'],'n3_random_min_H':s8['n3_samples']['min_entropy'],'n3_random_max_collision':s8['n3_samples']['max_collision_sample'],'hyperplane_n3':s8.get('hyperplane_n3',{})}
    out={
      'worker':'c7-s-w1','phase':'phase9','target':'||p||_2^2 <= 7^{-2n/3} for all p in P_n (sufficient for H>=(2/3)n ln7) or certified counterexample',
      'constants':{'u1':u1,'theta':theta,'ln7':l7,'ln_theta':lth,'floor_per_n':(2/3)*l7,'rho_star':1-lth/l7},
      'W_eigenvalues':lam,'zero_frequency_modes':zero,
      'face_reformulation':'P_n={p>=0,sum1: p_hat supported {0} union Z}, Z=F7^n\\B^n, B={0,+-1,+-2}; constraints Fourier zeros on B^n\\{0}; dim ker R_n=7^n-5^n+1',
      'n3_hyperplane_check':{'support':len(H),'residual_max':resid,'entropy':Hval,'collision':coll,'target_collision':7**(-2.0),'entropy_equals_floor':bool(abs(Hval-2*l7)<1e-10),'collision_equals_target':abs(coll-7**(-2.0))<1e-12},
      'phase8_probe_values':probes,
      'milp_min_support_attempt':{
        'note':'HiGHS MILP min sum z s.t. Aeq p=b, 0<=p<=z, z binary; time-limited; incumbents NOT optimal and cannot give lower bound beyond LP dual; earlier LP vertices show support21 feasible for n2 and hyperplane support49 feasible for n3, so incumbent22/124 are poor warm starts. Not used as proof.',
        'n2':{'time_limit_s':60,'status':1,'incumbent_support':22,'best_bound':10.0,'incumbent_collision':0.0603190560718,'incumbent_entropy':2.91211896504},
        'n3':{'time_limit_s':120,'status':1,'incumbent_support':124,'best_bound':13.0,'incumbent_collision':0.012544930046,'incumbent_entropy':4.54002777346}},
      'obstructions':[
        'Linear max-atom and even positive-definite autocorrelation relaxations give max r0=theta^{-n} > 7^{-2n/3} (Phase8 w4); proof must exploit r=p*p_tilde factorization or entropy.',
        'Alon-Furedi handles linear hitting codes (rate<=1/3) only; n=2 extreme points are nonuniform weighted designs, so not exhaustive.',
        'Support/entropy uncertainty with supp(phi)<=7^n-5^n+1 gives only o(n); max-atom p_x<=theta^{-n} gives collision<=theta^{-n}, weaker than target by factor (theta/7^{2/3})^n~0.9067^n.',
        'Renyi-2 target is stronger than entropy floor: collision violation alone does not refute H>=(2/3)n ln7.'
      ],
      'closed_questions':{'proved_bound':False,'counterexample_found':False,'exact_missing_lemma':'prove ||p||_2^2<=7^{-2n/3} for all p in P_n, or give explicit p in P_n with larger collision; entropy floor H>=(2/3)n ln7 separately open.'},
      'verdict':'No proof and no counterexample; collision target remains the clean sufficient conjecture; n=3 hyperplane attains equality; n=2 probe max .063173<.074680.'
    }
    with open(os.path.join(OUT,'01_reductions_and_status.json'),'w') as f: json.dump(out,f,indent=1)
    print(json.dumps({'zero_modes':zero,'hyperplane':out['n3_hyperplane_check'],'milp':out['milp_min_support_attempt']['n2']},indent=1))
    print('wrote',os.path.join(OUT,'01_reductions_and_status.json'))
if __name__=='__main__': main()

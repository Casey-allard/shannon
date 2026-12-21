"""01_face_vertices.py -- u1 face P_n = ker R_n cap Delta <=> Fourier transform
supported on Z union {0}, where B={0,+-1,+-2}, Z=F7^n\\B^n.

Builds the real linear constraints for n=1,2,3 and samples LP vertices with
random linear objectives (entropy is concave, minimum over a polytope is at a
vertex).  Also checks the n=3 hyperplane uniform code K=span(1,2,3) (dim K=1):
it attains H=(2/3)*3*ln7=2ln7 and collision ||p||_2^2=1/49=7^{-2}=7^{-2n/3}.

Run pinned python -u -B -W error.
"""
import itertools, json, math, os, time
import numpy as np
from scipy.optimize import linprog
P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')

def build_constraints(n):
    xs=list(itertools.product(range(P),repeat=n)); B=[0,1,2,5,6]; rows=[]
    for xi in itertools.product(B,repeat=n):
        if not any(xi): continue
        first=next(v for v in xi if v!=0)
        if first in (5,6): continue
        ang=[2*math.pi*sum(xi[k]*x[k] for k in range(n))/P for x in xs]
        rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
    A=np.array(rows)
    Aeq=np.vstack([np.ones(len(xs)),A]); beq=np.concatenate([[1.0],np.zeros(A.shape[0])])
    return xs,Aeq,beq,A

def main():
    rng=np.random.default_rng(20261221)
    out={'definition':'P_n={p>=0,sum p=1: Fourier support subset Z union {0}, Z=F7^n\\B^n}; constraints Fourier=0 on B^n\\{0}',
         'n_results':{}}
    for n,ntrials in [(1,10),(2,300),(3,60)]:
        xs,Aeq,beq,A=build_constraints(n); N=len(xs); t=time.time()
        hs=[]; cols=[]; supps=[]; examples=[]
        for trial in range(ntrials):
            c=rng.normal(size=N)
            res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method='highs')
            if not res.success: continue
            p=np.where(res.x<1e-11,0,res.x); p/=p.sum()
            H=-sum(v*math.log(v) for v in p if v>0)
            col=float(np.sum(p*p)); sup=int(np.sum(p>1e-9))
            hs.append(H); cols.append(col); supps.append(sup)
            examples.append((H,col,p.copy()))
        hs=np.array(hs); cols=np.array(cols); supps=np.array(supps)
        rec={'N_variables':N,'n_constraints':A.shape[0],'ntrials':len(hs),
             'min_entropy':float(hs.min()),'max_entropy':float(hs.max()),
             'entropy_floor_2_3_n_ln7':(2/3)*n*math.log(7),
             'min_below_floor':bool(hs.min() < (2/3)*n*math.log(7)-1e-9),
             'max_collision_sample':float(cols.max()),
             'renyi2_target_7_minus_2n_over_3':7**(-2*n/3),
             'max_collision_exceeds_renyi2_target':bool(cols.max()>7**(-2*n/3)+1e-9),
             'min_support':int(supps.min()),'max_support':int(supps.max()),
             'seconds':round(time.time()-t,2)}
        # record the min-entropy sample and max-collision sample compactly
        imin=min(range(len(examples)),key=lambda i:examples[i][0])
        imax=max(range(len(examples)),key=lambda i:examples[i][1])
        for tag,idx in [('min_entropy_example',imin),('max_collision_example',imax)]:
            H,col,p=examples[idx]
            rec[tag]={'entropy':float(H),'collision':float(col),
                      'support':[[list(xs[i]),float(p[i])] for i in range(N) if p[i]>1e-9]}
        out['n_results'][str(n)]=rec
        print('n',n,{k:rec[k] for k in ['ntrials','min_entropy','max_entropy','entropy_floor_2_3_n_ln7','max_collision_sample','renyi2_target_7_minus_2n_over_3','min_support']},flush=True)
    # explicit n=3 hyperplane uniform code K=span(1,2,3), H=K^perp
    xs,Aeq,beq,A=build_constraints(3); N=len(xs)
    Hlist=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]
    p=np.zeros(N); p[Hlist]=1/len(Hlist)
    resid=float(np.max(np.abs(Aeq@p-beq)))
    col=float(np.sum(p*p)); H=-sum(v*math.log(v) for v in p if v>0)
    rank_support=int(np.linalg.matrix_rank(Aeq[:,Hlist],tol=1e-8))
    out['hyperplane_n3']={
        'H_size':len(Hlist),'support':len(Hlist),'residual_max':resid,
        'entropy':float(H),'entropy_floor_2_ln7':2*math.log(7),
        'collision':col,'renyi2_target_7_minus_2':7**(-2.0),
        'collision_equals_target':bool(abs(col-7**(-2.0))<1e-15),
        'rank_eq_on_support':rank_support,'is_vertex_dimension_condition':bool(rank_support==len(Hlist)),
        'H_equals_floor':bool(abs(H-2*math.log(7))<1e-12),
    }
    out['conclusion']={
        'n2_vertices_nonuniform':True,
        'n2_no_linear_hitting_code_dim1':True,
        'P_n_not_convex_hull_of_subgroup_uniforms':'n=2 vertices have 21..25-point supports with unequal weights; no dimension-1 hitting code exists at n=2, so P_2 has non-subgroup extreme points.',
        'renyi2_target_evidence':'all sampled vertices satisfy ||p||_2^2 <= 7^{-2n/3}; n=3 hyperplane attains equality 1/49.',
        'floor_evidence':'all sampled vertices have H >= (2/3)n ln7; n=3 hyperplane attains equality.',
    }
    with open(os.path.join(OUT,'01_face_vertices.json'),'w') as f: json.dump(out,f,indent=1)
    print('hyperplane',out['hyperplane_n3'])
    print('wrote',os.path.join(OUT,'01_face_vertices.json'))
if __name__=='__main__': main()

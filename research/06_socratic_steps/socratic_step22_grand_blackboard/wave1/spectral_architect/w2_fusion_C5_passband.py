"""w2_fusion_C5_passband.py (Round 2 fusion: weighted pentagon lambda x H22-006 pass-band).

C5 analogue of the pass-band leakage bound.
  C5: lambda_k = 2cos(2pi k/5): k=0:2, +-1:0.618034, +-2:-1.618034; Lovasz dual h: h(0)=1, h(+-1)=1/(2cos(pi/5)),
  h else 0; hhat_1(0)=sqrt5, hhat_1(+-1)=1.381966, hhat_1(+-2)=0.
  pass band := frequencies with all coords in {0,+-1}  (type m2 = 0 in 3-class type t=(n0,n1,n2)).
  threshold = (1/sqrt5)^d.
Type-LP (q=5, 3 classes) with correct orbit sizes N_t = Mult(d;t) 2^{#nonzero}:
  a_{d,0,0}=1, edge types a=0, Delsarte phi_m.a>=0, maximize sum a  -> must give (sqrt5)^d (G1).
Question: is P_pass >= (1/sqrt5)^d a Delsarte (type-LP) consequence for C5 too?
And: exact P_max over all independent sets at d=1,2 (small, exhaustive).
"""
import itertools, json, math
import numpy as np
from scipy.optimize import linprog

TH=math.sqrt(5.0); SQ5=math.sqrt(5.0)

def types(k,nc=3):
    out=[]
    def rec(pos,rem,cur):
        if pos==nc-1: out.append(tuple(cur+[rem])); return
        for v in range(rem+1): rec(pos+1,rem-v,cur+[v])
    rec(0,k,[]); return out

def multinom(d,t):
    r=math.factorial(d)
    for x in t: r//=math.factorial(x)
    return r

def build(d):
    ts=types(d); idx={t:i for i,t in enumerate(ts)}
    K=np.zeros((len(ts),len(ts)))
    # K_m(t) = coefficient [y^m x^t] (sum_{i,j} lam_i(j) y_i x_j)^d / Mult(d;t)
    # do the polynomial DP in type space (small d<=3)
    # state: polynomial in y (m) and x (t) — do multinomial expansion recursively via DP over coordinates
    # simpler: enumerate all sequences (i_1..i_d, j_1..j_d) weighted? use DP dict
    from collections import defaultdict
    dp={(tuple([0]*3),tuple([0]*3)):1.0}
    lam=np.array([[1.0,1.0,1.0],
                  [2.0,2*math.cos(2*math.pi/5),2*math.cos(4*math.pi/5)],
                  [2.0,2*math.cos(4*math.pi/5),2*math.cos(8*math.pi/5)]])
    for _ in range(d):
        nd=defaultdict(float)
        for (m,t),v in dp.items():
            for i in range(3):
                for j in range(3):
                    mm=list(m); mm[i]+=1; tt=list(t); tt[j]+=1
                    nd[(tuple(mm),tuple(tt))]+=v*lam[i,j]
        dp=nd
    for (m,t),v in dp.items():
        K[idx[m],idx[t]]=v/multinom(d,t)
    N=np.array([multinom(d,t)*2**sum(t[1:]) for t in ts],float)
    phi=K/N[:,None]
    i0=ts.index((d,0,0))
    em=np.array([t[1]>0 and t[2]==0 for t in ts])
    m2=np.array([t[2]==0 for t in ts])
    c=K[m2].sum(axis=0)
    return ts,K,N,phi,i0,em,m2,c

def lp_minPpass(d):
    ts,K,N,phi,i0,em,m2,c=build(d); n=len(ts)
    Drows=[m for m in range(n) if m!=i0]
    E=[np.eye(n)[i0]]; b=[1.0]
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    bounds=[(0,0) if em[i] else (0,None) for i in range(n)]
    r=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=np.array(E),b_eq=np.array(b),bounds=bounds,method='highs')
    val=-linprog(-np.ones(n),A_ub=A_ub,b_ub=b_ub,A_eq=np.array(E),b_eq=np.array(b),bounds=bounds,method='highs').fun
    return r.fun/5**d, val, (1/SQ5)**d

for d in (1,2,3):
    mn,val,thr=lp_minPpass(d)
    print('C5 d',d,'typeLP val',val,'expected',SQ5**d,' min Ppass',mn,' threshold',thr,' ratio',mn/thr)

# exact P_max over all independent sets for d=1,2
def indep_sets(d):
    verts=list(itertools.product(range(5),repeat=d))
    V=len(verts); ws=verts
    def adj(a,b):
        aa=verts[a]; bb=verts[b]
        return all(min((aa[i]-bb[i])%5,(bb[i]-aa[i])%5)<=1 for i in range(d))
    # backtracking all independent sets
    out=[]
    def rec(cand,cur):
        out.append(tuple(cur))
        cand=list(cand)
        while cand:
            v=cand.pop()
            cur.append(v)
            rec([u for u in cand if not adj(v,u)],cur)
            cur.pop()
    rec(list(range(V)),[])
    return out, verts, adj

def passband_of_set(S,d):
    a=np.zeros(tuple([5]*d))
    for w in S: a[w]+=1
    F=np.fft.fftn(a); ab=np.abs(F)**2
    mask=np.ones(tuple([5]*d),bool)
    for ax in range(d):
        idx=np.arange(5); good=(idx==0)|(idx==1)|(idx==4)
        sh=[1]*d; sh[ax]=5
        mask=mask&good.reshape(sh)
    return ab[mask].sum()/(5**d*len(S))

for d in (1,2):
    sets,verts,adj=indep_sets(d)
    print('C5 d',d,'#independent sets',len(sets))
    vals=[]; arg=None
    for S in sets:
        if len(S)==0: continue
        S=[verts[i] for i in S]
        p=passband_of_set(S,d); vals.append((p,len(S),S))
        if arg is None or p<arg[0]: arg=(p,len(S),S)
    print('   min P_pass over all IS',arg[0],'size',arg[1],'S',arg[2],'ratio to thr',arg[0]/((1/SQ5)**d))
    vals.sort()
    print('   top3 smallest',[(round(v[0],5),v[1]) for v in vals[:3]])
    # max P_pass etc.
    print('   max P_pass',max(v[0] for v in vals))

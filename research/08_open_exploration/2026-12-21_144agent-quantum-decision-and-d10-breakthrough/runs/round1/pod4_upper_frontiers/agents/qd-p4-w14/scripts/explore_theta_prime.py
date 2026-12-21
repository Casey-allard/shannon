import itertools, numpy as np
from fractions import Fraction
from scipy.optimize import linprog

def absval(d): return min(d%7, (-d)%7)

def orbits(d):
    """multisets of absolute coordinate values of differences in Z7^d"""
    return sorted(set(tuple(sorted(absval(x) for x in t)) for t in itertools.product(range(7), repeat=d)))

def orbit_size(m):
    return len(set(t for t in set(itertools.permutations(m)) for signs in itertools.product([0,1],repeat=d) for s in [tuple(((-1 if signs[i] and m[i]!=0 else 1)*m[i])%7 for i in range(d))] for t in [tuple(s[i] for i in range(d))]))

def orbit_elems(m):
    d=len(m)
    out=set()
    for perm in set(itertools.permutations(m)):
        for signs in itertools.product([0,1],repeat=d):
            out.add(tuple(((-1 if signs[i] and perm[i]!=0 else 1)*perm[i])%7 for i in range(d)))
    return sorted(out)

def build(d):
    obs=orbits(d)
    idx={m:i for i,m in enumerate(obs)}
    zero=tuple([0]*d)
    edges=[m for m in obs if m!=zero and all(x<=1 for x in m)]
    n=len(obs)
    # S[n,m] = sum_{dd in O_m} exp(2pi i k_n . dd /7), choose representative k with sorted abs n
    reps={m:tuple(m) for m in obs}   # sorted abs values as k (signs irrelevant due to orbit symmetry)
    S=np.zeros((n,n))
    for a,na in enumerate(obs):
        k=np.array(reps[na])
        for b,mb in enumerate(obs):
            s=0j
            for dd in orbit_elems(mb):
                s+=np.exp(2j*np.pi*np.dot(k,np.array(dd))/7)
            S[a,b]=s.real
    sizes=np.array([len(orbit_elems(m)) for m in obs],dtype=float)
    return obs,idx,edges,S,sizes,zero

def solve_lp(d, nonneg=True):
    obs,idx,edges,S,sizes,zero=build(d)
    n=len(obs)
    # variables f_m; f_zero=1/7^d
    free=[m for m in obs if m!=zero]
    nf=len(free)
    # PSD: S @ f >= 0 -> -S_free f <= S_zero/7^d 
    A_psd=-S[:, [idx[m] for m in free]]
    b_psd=S[:, idx[zero]]/(7**d)
    # nonnegativity: f>=0 (only for non-edge free vars; edge vars fixed 0)
    A=[]; b=[]
    bounds=[]
    free_idx=[idx[m] for m in free]
    for m in free:
        if nonneg and m not in edges:
            pass # bounds >=0
    if nonneg:
        bounds=[(0,None) if m not in edges else (0,0) for m in free]
    else:
        bounds=[(0,0) if m in edges else (None,None) for m in free]
    # objective maximize 7^d * sum_m |O_m| f_m (including zero term=1)
    c=np.array([- (7**d)*sizes[idx[m]] for m in free])
    res=linprog(c, A_ub=A_psd, b_ub=b_psd, bounds=bounds, method='highs')
    val=1.0 + (7**d)*sum(sizes[idx[m]]*res.x[i] for i,m in enumerate(free))
    return val,res,obs,idx,edges,S,sizes,free

for d in (1,2,3):
    val,res,obs,idx,edges,S,sizes,free=solve_lp(d, True)
    val0,res0,_,_,_,_,_,_=solve_lp(d, False)
    print(f"d={d}: theta'={val:.15f}  theta={val0:.15f}  diff={val0-val:.3e} status={res.status}")
    print("   orbits:",len(obs),"edges fixed 0:",edges)
    # print f values
    f={m:res.x[i] for i,m in enumerate(free)}
    f[tuple([0]*d)]=1/7**d
    print("   f:", {m:round(v,8) for m,v in f.items() if abs(v)>1e-12})
    print("   min f:", min(f.values()))

#!/usr/bin/env python3
r"""Phase 11: uniform positivity of the CE bound -- rigorous obstruction and
comparison with H2 / conditional R2 bounds.

At u1=1/(2cos(pi/7)) every p in P_n=ker R_n cap Delta (Fourier vanishes on B^n\{0},
B={0,+-1,+-2}) is a global minimizer with m_n=theta^{-n}.  In particular the
uniform distribution on Z7^n lies in P_n and is a global minimizer.  We compute
the CE RHS, H2 bound, and conditional-Renyi2 bound on uniform (n=1,2,3) and
on the u1 hyperplane n=3.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase11_ce_obstruction.py
"""
import itertools, json, math
from pathlib import Path
import numpy as np
OUT=Path(__file__).resolve().parent.parent/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
U1=1.0/(2*math.cos(math.pi/7.0)); THETA=7.0/(1.0+2.0*U1)

def hbin(t):
 t=float(t)
 if t<=0 or t>=1: return 0.0
 return -t*math.log(t)-(1-t)*math.log(1-t)

def analyze(p,s):
 n=p.shape[0] and 0
 N=len(p); n=round(math.log(N,7))
 coords=np.array(list(itertools.product(range(7),repeat=n)),dtype=int)
 diff=np.abs(coords[:,None,:]-coords[None,:,:]); dist=np.minimum(diff,7-diff)
 compat=np.all(dist<=1,axis=2); a=np.sum(dist==1,axis=2).astype(float)
 M=np.where(compat,s**a,0.0)
 m=float(p@M@p); L=-math.log(m); H=-float(np.sum(p[p>0]*np.log(p[p>0])))
 q=p[:,None]*p[None,:]*M/m
 Lam=float(np.sum(q*a))/n
 t=p/m
 A=float(np.sum([p[i]*hbin(t[i]) for i in range(N) if p[i]>0]))
 CE=A-n*Lam*math.log(1/s)
 # H2 bound: H>=H2=L+ln(1/qx); qx=||p||^2/m
 qx=float(np.sum(p*p)/m); H2gap=math.log(1/qx)
 # conditional R2 bound: H(Y|X)>=-ln B/m^2, B=sum p_x p_y^2 M^2
 B=float(np.sum(p[:,None]*p[None,:]**2*(M*M)))
 R2=-math.log(B/m**2)-n*Lam*math.log(1/s)
 return {"n":n,"s":s,"m":m,"theta_minus_n":THETA**(-n),"L":L,"H":H,"gap":H-L,
         "c":(H-L)/n,"Lambda":Lam,"A_sum_p_h":A,"n_Lam_ln1s":n*Lam*math.log(1/s),
         "CE_rhs":CE,"CE_positive":bool(CE>0),"H2_gap_lower":H2gap,"qx":qx,
         "R2_gap_lower":R2,"B":B,"rowsum_dev":float(np.max(np.abs(q.sum(1)-p)))}

def main():
 out={"u1":U1,"theta":THETA,"results":{},"notes":{}}
 # uniform n=1,2,3
 for n in [1,2,3]:
  N=7**n; p=np.ones(N)/N
  out["results"][f"uniform_n{n}"]=analyze(p,U1)
 # hyperplane n=3
 coords=np.array(list(itertools.product(range(7),repeat=3)))
 mask=(coords[:,0]+2*coords[:,1]+3*coords[:,2])%7==0
 p=np.where(mask,1.0/mask.sum(),0.0)
 out["results"]["hyperplane_n3"]=analyze(p,U1)
 out["notes"]={
  "uniform_is_global_minimizer": "uniform on Z7^n has Fourier support {0} subset allowed (vanishes on B^n\\{0}), hence uniform in P_n; at s=u1 every p in P_n has M p = m_n 1 and energy m_n=theta^{-n}. Checked rowsum_dev ~1e-17.",
  "CE_obstruction": "CE RHS is NEGATIVE for the uniform global minimizer at n=2 and n=3 (and positive at n=1); thus CE cannot be uniformly positive on all global minimizers. The weakness is the binary-atom lower bound h(p_x/m), which is small when p_x/m is small; the true conditional entropy and H2 gap are much larger.",
  "H2_bound": "H(p)>=H2(p) gives gap H-L >= ln(1/q_x) with q_x=||p||^2/m. Positive linear gap would follow from any exponential collision bound q_x<=e^{-c n}; no proof obtained (max-atom p_x<=m only gives q_x<=1).",
  "R2_bound": "Conditional Renyi-2 bound: H(Y|X)>=-ln(B/m^2), B=sum p_x p_y^2 M_xy^2. Since M_xy^2=W_{s^2}^{tensor n}_{xy} <= W_s^{tensor n}_{xy} entrywise and (M_s p)_y=m at minimizer, B<=m||p||^2, so -ln(B/m^2)>=ln(1/q_x) >= H2 gap; subtracting n Lambda ln(1/s) makes R2 gap <= H2 gap - n Lambda ln(1/s), so this route is not stronger than H2.",
  "conclusion": "No proof of uniform positive c or H>=(17/16)L_n; CE route rigorously obstructed by explicit uniform minimizers at u1 (n>=2). H2/collision or new structure required."
 }
 out["verdict"]="Phase 11: CE not uniformly positive: uniform n=2 global minimizer at u1 gives CE RHS<0 (exact computation). H2 gives stronger bound on uniform; positive linear entropy gap would follow from q_x<=e^{-c n}, unproved. No counterexample to H>=L+c n found; no proof. Missing lemma: exponential collision decay q_x=||p||^2/m_n(s)<=e^{-c n} (any c>0), or direct H>=L+c n."
 (OUT/"phase11_obstruction.json").write_text(json.dumps(out,indent=2)); print(json.dumps(out["results"],indent=1))
if __name__=="__main__": main()

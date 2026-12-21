#!/usr/bin/env python3
"""Phase-10: test shape of log m_n(s) in t=ln s on window and fixed-p moment identities.
Shows fixed-p log energy is convex (Var>=0) but m_n=min_p has numerically CONCAVE log in t;
so E2 formula via m_n'' is invalid for the envelope."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, pstar_numpy
def load(fn):
    with open(os.path.join(OUT,fn)) as f: return json.load(f)
sets={}
j=load('n1_exact.json'); sets['n1_exact_branchA']=[(r['s'],r['m']) for r in j['rational_grid'] if r['s']<=0.625]
j=load('n2_minimizers.json'); sets['n2_candidate']=[(r['s'],r['m']) for r in j if r['s']<=.9]
j=load('n3_minimizers.json'); sets['n3_candidate']=[(r['s'],r['m']) for r in j['grid']]
j=load('n3_continuation.json'); sets['n3_pstar_branch']=[(r['s'],r['m']) for r in j]
out={'shape':{}}
for name,data in sets.items():
    data=sorted(data); t=[math.log(s) for s,m in data]; y=[math.log(m) for s,m in data]
    slopes=[(y[i+1]-y[i])/(t[i+1]-t[i]) for i in range(len(data)-1)]
    sec=[]
    for i in range(1,len(data)-1):
        h1=t[i]-t[i-1]; h2=t[i+1]-t[i]; secd=((y[i+1]-y[i])/h2-(y[i]-y[i-1])/h1)*2/(h1+h2)
        sec.append((data[i][0],secd))
    out['shape'][name]=dict(points=[(s,m) for s,m in data],slopes=slopes,second_derivative=[(s,v) for s,v in sec],
                            all_second_derivative_negative=all(v<0 for s,v in sec),
                            min_second_derivative=min(v for s,v in sec),max_second_derivative=max(v for s,v in sec))
    print(name,'D_t^2 ln m at points:',[(round(s,4),round(v,4)) for s,v in sec],'all negative',all(v<0 for s,v in sec))
# fixed-p identity check at S62 (solve support p at s=.6)
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
W=tensor_W(.6,3); k=len(S62); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S62,S62)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
sol=np.linalg.solve(M,b); p=np.zeros(343); p[S62]=sol[:k]
f=features(p,.6,3); E=f['E']; Vara=f['Vara']; E2=Vara+E*E
h=1e-4; g0=float(p@tensor_W(.6,3)@p); gp=float(p@tensor_W(.6+h,3)@p); gm=float(p@tensor_W(.6-h,3)@p)
gpp=(gp-2*g0+gm)/h**2; E_fd=.6*(gp-gm)/(2*h)/g0; E2_fd=E_fd+.6**2*gpp/g0
out['fixed_p_identity_S62']=dict(E_features=E,E_fd=E_fd,Vara=Vara,E2_features=E2,E2_fd=E2_fd,gpp=gpp)
print('fixed p S62: E',E,E_fd,'E2',E2,E2_fd,'Var',Vara)
# envelope p* comparison
p=pstar_numpy(); f=features(p,.6,3); E=f['E']; V=f['Vara']; E2=V+E*E
out['envelope_pstar']=dict(E=E,Var=V,E2=E2)
print('p*: E',E,'Var',V,'E2',E2)
# fixed-p logm second derivative vs envelope numerical at p* branch ~.6
# dense n=1 exact derivative of log m1(t), t=ln s
def m1f(s): return (1+s-s*s)/(5-s-s*s)
def d2n1(s):
    h=1e-4; f=lambda x: math.log(m1f(x)); return s*s*(f(s+h)-2*f(s)+f(s-h))/h**2 + s*(f(s+h)-f(s-h))/(2*h)
dense=[(U1+(.6-U1)*i/1000,d2n1(U1+(.6-U1)*i/1000)) for i in range(1001)]
out['shape']['n1_dense_exact_formula']={'min':min(v for s,v in dense),'max':max(v for s,v in dense),'all_negative':all(v<0 for s,v in dense),'endpoints':[dense[0],dense[-1]]}
out['note']='Fixed-p m_p(s)=sum_{a>=0} c_a s^a (c_a>=0) => D_t^2 ln m_p = Var_p(a)>=0. But m_n=min_p m_p is an infimum over p(s); its envelope second derivative includes the p-response term and is NOT E2-E^2. Numerically D_t^2 ln m_n<0 on all tested window branches while Var_p(a)>0 at p*, so log-convexity fails; coefficient positivity cannot bound m_n curvature.'
(OUT/'logm_shape.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'logm_shape.json')

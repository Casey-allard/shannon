import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import *
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W=tensor_W(.6,3)
def solveS(S):
 k=len(S); A=np.zeros((k+1,k+1)); b=np.zeros(k+1); A[:k,:k]=W[np.ix_(S,S)]; A[:k,k]=-1; A[k,:k]=1; b[k]=1
 sol=np.linalg.solve(A,b); p=np.zeros(343); p[S]=sol[:k]; return p
rows=[]
def test(nm,p,n):
 p=np.asarray(p,float); p=p/p.sum(); Wn=tensor_W(.6,n); m=float(p@Wn@p); f=features(p,.6,n); H=f['H']; Iq=f['Iq']; B_req=-7*H-8*math.log(m)
 idx=np.where(p>1e-13)[0]; ps=p[idx]; Wss=Wn[np.ix_(idx,idx)]
 K=Wss*ps[None,:]/m  # K_xy
 coll=(K*K).sum(axis=1)
 B=-float((ps*np.log(coll)).sum())
 # also H(K_x) actual
 HYX=f['HYX']
 rows.append(dict(name=nm,n=n,HYX=HYX,B_req=B_req,Renyi_cond_bound=B,margin=B-B_req,sufficient=bool(B>=B_req)))
 print(nm,'HYX',HYX,'B_req',B_req,'Renyi_cond_bound',B,'margin',B-B_req,'sufficient',B>=B_req)
rows=[]
for nm,p,n in [('n1',p1,1),('n2',np.array(o2['p']),2),('p*',pstar,3),('S62',solveS(S62),3),('S65',solveS(S65),3)]: test(nm,p,n)

(OUT/'conditional_renyi_bound.json').write_text(json.dumps(rows,indent=1)+'\n')
print('wrote',OUT/'conditional_renyi_bound.json')

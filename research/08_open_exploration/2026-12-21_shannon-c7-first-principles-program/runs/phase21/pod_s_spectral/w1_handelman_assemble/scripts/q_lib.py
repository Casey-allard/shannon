"""Cubic tangent polynomial Q_C0(p) for n=3 and product n=6 at u1.
Correct identity from m^2 R_full:
Q_C0(p)=m^2(1-ln C0)-(m^2/C0) sum p_x p_y^2 W_xy^2 - m*ln(1/u1) sum p_x p_y W_xy a(x,y)
(the prompt formula missed the factor m on the last term; derived from target=(1/m)Sa ln).
"""
import math,os,sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import jfull_lib as jf
U1=jf.U1; M=jf.M; LINV=jf.LINV
def build():
 W,K,W0,V=jf.BUILD()
 return W,K,V
def stats3(p):
 r=jf.jfull(p,need_grad=False)
 return {'Cfull':r['C_full'],'target':r['target'],'Rfull':r['R_full'],'R_J':r['R_J'],'m':M}
def Q3(p,C0,need_grad=False):
 W,K,V=build(); p=np.asarray(p,float); A=M*M; B=float(p@(V@(p*p))); Sa=float(p@(K@p))*0 # target already includes M? 
 # direct: target = (LINV/M) p^T K p; m^2 target = M*LINV*p^T K p
 target=float((LINV/M)*(p@(K@p))); Saterm=float(M*LINV*(p@(K@p)))
 Q= A*(1-math.log(C0)) - (1/C0)*B - Saterm
 out={'Q':float(Q),'B':B,'target':target,'Q_over_m2':float(Q/A)}
 if need_grad:
  Vp2=V@(p*p); Vp=V@p
  gB=Vp2+2*p*Vp; gK=2*M*LINV*(K@p)
  out['grad_Q']= -(1/C0)*gB - gK
 return out
def Q6_product(p,q,C0):
 rp=stats3(p); rq=stats3(q); C=rp['Cfull']*rq['Cfull']; target=rp['target']+rq['target']; A=(M*M)**2
 Q=A*(1-math.log(C0)) - (A/C0)*C - A*target
 return {'Q':float(Q),'Cfull':float(C),'target':float(target),'Q_over_m2':float(Q/A)}

def outer_stats():
 # p_outer uniform on H6=ker(1,2,3,1,2,3), N=16807; delta in D6∩H6
 D=jf.np.array(__import__('itertools').__dict__ and list(__import__('itertools').product([-1,0,1],repeat=6)),dtype=int)
 S2=0.0; Sa=0.0; cnt=0
 for d in D:
  if (int(d[0])+2*int(d[1])+3*int(d[2])+int(d[3])+2*int(d[4])+3*int(d[5]))%7!=0: continue
  a=int(np.sum(d!=0)); w=U1**a; S2+=w*w; Sa+=w*a; cnt+=1
 N=7**5; m6=M*M
 Cfull=S2/(N*N*m6*m6); target=Sa*LINV/(m6*N); Rfull=-math.log(Cfull)-target
 return {'N':N,'delta_count':cnt,'S2':float(S2),'Sa':float(Sa),'Cfull':float(Cfull),'target':float(target),'Rfull':float(Rfull),'m6':m6}
def Q_outer(C0):
 o=outer_stats(); A=(o['m6']**2)
 Q=A*(1-math.log(C0)) - (A/C0)*o['Cfull'] - A*o['target']  # B=m^2 Cfull; (A/C0)*B = (m^2^2/C0)*Cfull? m6^2=A yes B=A*Cfull
 return {'Q':float(Q),'Q_over_m2':float(Q/A)}

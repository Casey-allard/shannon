#!/usr/bin/env python3
"""Phase 26 / w4: equality/crystals for R_J, P_n exclusion, arbitrary-p failure."""
import numpy as np,math,json,pathlib
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_equality_theory.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
W1=np.zeros((7,7));D=np.zeros((7,7))
for i in range(7):W1[i,i]=1;W1[i,(i+1)%7]=u;W1[i,(i-1)%7]=u;D[i,(i+1)%7]=u;D[i,(i-1)%7]=u
def eval_n1(p):
 p=np.maximum(np.array(p,float),0);p/=p.sum();m=p@W1@p;E=p@D@p/m;target=E*LN
 Wp=W1@p;K=np.zeros((7,7))
 mask=Wp>0
 K[mask]=(p[None,:]*W1)[mask]/Wp[mask,None]
 Cx=(K*K).sum(axis=1);EC=float(p@Cx)
 return -math.log(EC)-target,EC,E
# verify independent-supported arbitrary-weight equality n1
tests=[]
for S in [[0],[0,2],[0,2,4]]:
 for wts in [np.ones(len(S)),np.array([1,.3,.7][:len(S)])]:
  p=np.zeros(7);p[S]=wts;p/=p.sum();r,ec,E=eval_n1(p);tests.append({'S':S,'weights':[float(x) for x in wts],'R_J':r,'EC':ec,'E':E})
# n2 small independent support (diagonal difference2)
code=[(0,0),(2,2),(4,4)];W2=np.kron(W1,W1);D1=np.zeros((7,7))
for i in range(7):D1[i,(i+1)%7]=u;D1[i,(i-1)%7]=u
M1=np.kron(D1,W1)+np.kron(W1,D1)
def eval_n2_rows(p):
 p=np.maximum(np.array(p,float),0);p/=p.sum();m=p@W2@p;E=p@M1@p/m;target=E*LN;EC=np.zeros(2);digs=np.array([[(x//(7**(1-t)))%7 for t in range(2)] for x in range(49)])
 for x in np.where(p>1e-15)[0]:
  px=p[x];row=[(y,p[y]*W2[x,y]) for y in range(49) if p[y]*W2[x,y]>1e-18];rs=sum(v for y,v in row)
  if rs<=0:continue
  row=[(y,v/rs) for y,v in row]
  for i in range(2):
   byp={}
   for y,v in row:
    pref=tuple(int(t) for t in digs[y][:i]);sym=int(digs[y][i]);byp.setdefault(pref,{}).setdefault(sym,0.0);byp[pref][sym]+=v
   for pref,d in byp.items():
    tot=sum(d.values())
    if tot>0:
     C=sum((v/tot)**2 for v in d.values());EC[i]+=px*tot*C
 return -np.sum(np.log(EC))-target,EC,E
code_ok=True
for a in range(len(code)):
 for b in range(a+1,len(code)):
  if W2[code[a][0]*7+code[a][1],code[b][0]*7+code[b][1]]>0:code_ok=False
p=np.zeros(49);p[[a*7+b for a,b in code]]=[.5,.3,.2];R2,EC2,E2=eval_n2_rows(p)
# Pn known surplus values from Phase25
pn={'H':{'R_J':.081251211,'surplus':.081251211},'p1sq_n2':{'R_J':.410000,'surplus':.205000},'p1cube':{'R_J':.615000,'surplus':.205000},'uniform_n2':{'R_J':1.407199,'surplus':.703599},'HxH':{'R_J':.16250242,'surplus':.08125121},'S62_u1':{'R_J':.173802,'surplus':.067947}}
# arbitrary counterexample p from /tmp if exists
pneg=None
try:
 pneg=np.load('/tmp/pneg.npy');rneg,ecneg,Eneg=eval_n2_rows(pneg)
 arr=pneg.reshape(7,7);w=arr.sum(axis=1);Rs=0
 for a in range(7):
  if w[a]>1e-14:
   ra,_,_=eval_n1(arr[a]/w[a]);Rs+=w[a]*ra
 arb={'R_J':rneg,'weighted_slice_R_J':Rs,'surplus':rneg-Rs,'EC':list(ecneg),'E':float(Eneg)}
except Exception as e:arb={'error':str(e)}
out={'independent_set_tests':tests,'n2_independent_code_test':{'code':code,'code_independent':code_ok,'R_J':float(R2),'EC':list(EC2),'E':float(E2)},
 'equality_proof':'If support S is independent (W_xy=0 for distinct x,y in S), Wp|_S=p_S; rows K_x=delta_x deterministic => C_i=1,E=0,target=0,R_J=0. Any restriction/slice p_a has independent support => R_J(p_a)=0; weights w_a sum1; weighted slice R_J=0; equality D=0 holds for arbitrary positive weights on S.',
 'n1':'R_J(n1)=-ln(EC1)-E ln(1/u); numeric random search min near 0 only at crystal/independent support; uniform R_J=.703599; conjecture/evidence R_J>=0 n1 with equality iff E=0/independent support; no proof for all p.',
 'Pn_exclusion':'No independent-support p in P_n: p in P_n => Wp=m1 with m=theta^-n>0 all entries; if supp independent, Wp supported only S (W_xy=0 distinct S), zero outside S, contradiction m1>0. Hence all crystal equality points are excluded from P_n.',
 'P_n_known_strict_surplus':pn,'P_n_note':'all known P_n points positive R_J and positive slice surplus (Phase25 w2); no equality/proof; H surplus=.081251 because line slices R_J=0 nonface.',
 'arbitrary_p_counterexample':arb,'arbitrary_note':'For unrestricted p (not P_n), R_J can be negative and slicing inequality R_J>=sum w R_J(p_a) fails; e.g. n2 p vector /tmp/pneg.npy (saved in workspace?); so P_n restriction is essential. Equality characterization for arbitrary p includes crystals but other positive gap/negative families may exist; not classified.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2)[:3500]);print('wrote',OUT)

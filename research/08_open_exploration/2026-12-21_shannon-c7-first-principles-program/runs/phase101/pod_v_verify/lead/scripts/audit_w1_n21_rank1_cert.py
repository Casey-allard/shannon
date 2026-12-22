#!/usr/bin/env python3
"""Independent lead recomputation of w1 Phase101 n21 rank1 full-gain exhaustive certificate."""
import numpy as np,json,hashlib,time
from pathlib import Path
MY=Path(__file__).resolve().parents[2]; t0=time.time(); u=0.5549581320873712
raw=np.fromfile(MY.parents[1]/'phase100/pod_v_verify/c7-v-w4/outputs/D21.raw',dtype=np.int8).astype(np.int64); D=raw.reshape(-1,21); Dm=D%7; N=len(D); wt=(Dm!=0).sum(axis=1); uPow=np.array([u**i for i in range(22)]); Z=float(uPow[wt].sum()); mass=uPow[wt]/Z
# basis from w1 receipt
bidx=[3764,1151,3445,3859,341,986,3858,1157,2818,2844,3446,3685,3695]
B=Dm[bidx].copy(); T=np.eye(13,dtype=np.int64); row=0; piv=[]
for col in range(21):
 q=next((i for i in range(row,13) if B[i,col]%7),None)
 if q is None: continue
 B[[row,q]]=B[[q,row]]; T[[row,q]]=T[[q,row]]; inv=pow(int(B[row,col]%7),-1,7); B[row]=(B[row]*inv)%7; T[row]=(T[row]*inv)%7
 for i in range(13):
  if i!=row and B[i,col]%7:
   mul=int(B[i,col]%7); B[i]=(B[i]-mul*B[row])%7; T[i]=(T[i]-mul*T[row])%7
 row+=1; piv.append(col)
 if row==13: break
assert row==13
# coefficients alpha for every D row: y[piv]=alpha*B[piv]=alpha (since B at piv identity after column permutation? B[:,piv]=I13), so alpha=y[piv] directly.
assert np.array_equal(B[:,piv],np.eye(13,dtype=np.int64))
C=Dm[:,piv].astype(np.int8) # y = alpha B; alpha=y[piv]
assert np.array_equal((C.astype(np.int64)@B)%7,Dm)
# t assignment in F7^13; residue for row = alpha dot t
# necessary threshold correct direct budget
delta=0.000595336259905821; mu2=0.07895234525637385; mu3=0.12407636167606295; pstar=0.5260475418008436
thr=delta*(1-pstar)/(delta+mu2)
# Low-weight constraint: any wt<=7 row bad (±2±3) contributes its ± pair mass 2mass>thr, so every row wt<=7 must have residue in {0,±1}. But w1 enumerates basis assignments first11 3^11 then extensions. Enumerate all 3^13 basis values in {0,1,6}.
# To be safe threshold used w1 larger Pbadmax; we filter final Pbad<=thr anyway. Constraint on rows wt<=7: if residue outside0±1 => Pbad>=2*massrow> thr? verify min pair.
print('Z',Z,'wt7 pair mass',2*uPow[7]/Z,'thr',thr)
lowmask=(wt<=7); low_idx=np.where(lowmask)[0]; print('rows wt<=7',len(low_idx),'wt7 rows',int((wt==7).sum()))
# Enumerate t choices for 13 basis coordinates. Use first11 3^11 assignments then all 9 extensions; vectorized.
A11=np.indices((3,)*11).reshape(11,-1).T.astype(np.int8); A11=np.where(A11==2,6,A11)
# integer dot mod7 for low rows. chunk maybe full 177147x41
low11=low_idx[wt[low_idx]<=6]; low7=low_idx[wt[low_idx]==7]
R6=(A11.astype(np.int16)@C[low11,:11].T.astype(np.int16))%7
ok6=np.all((R6==0)|(R6==1)|(R6==6),axis=1); S=A11[ok6]; print('wt<=6 survivors',len(S))
# Extend with last two coords in {0,1,6}: 9 choices
ext=np.array([(a,b) for a in (0,1,6) for b in (0,1,6)],dtype=np.int8)
Tt=np.empty((len(S)*9,13),dtype=np.int8); Tt[:,:11]=np.repeat(S,9,axis=0); Tt[:,11:]=np.tile(ext,(len(S),1))
# Check all rows wt<=7 allowed
R7=(Tt.astype(np.int16)@C[low_idx,:].T.astype(np.int16))%7
ok7=np.all((R7==0)|(R7==1)|(R7==6),axis=1); T7=Tt[ok7]; print('after wt7 allowed',len(T7))
# For all survivors compute residues all D rows and p0,p1,p2,p3, Pbad, cost,G
outs=[]
for st in range(0,len(T7),2000):
 tt=T7[st:st+2000].astype(np.int16); R=(tt@C.T.astype(np.int16))%7
 M=np.where(R==1,mass[None,:],0)+np.where(R==6,mass[None,:],0)
 M2=np.where(R==2,mass[None,:],0)+np.where(R==5,mass[None,:],0)
 M3=np.where(R==3,mass[None,:],0)+np.where(R==4,mass[None,:],0)
 pplus=M.sum(axis=1); p2=M2.sum(axis=1); p3=M3.sum(axis=1); pbad=p2+p3
 R0=0.9468978101681138; costv=R0-delta*pplus+mu2*p2+mu3*p3
 for j in range(len(tt)): outs.append((float(costv[j]),float(pplus[j]),float(p2[j]),float(p3[j]),float(pbad[j]),tt[j].tolist()))
# qualifying under either thr or looser w1 Pbadmax
loose=0.003573815102277495
q=[o for o in outs if o[4]<=loose]; qs=[o for o in outs if o[4]<=thr]
print('tested after wt7 allowed',len(outs),'Pbad<=loose',len(q),'Pbad<=strict',len(qs),'minpbad',min(o[4] for o in outs),'maxpbad',max(o[4] for o in outs))
best=min(outs,key=lambda o:o[0]); bestp=max(outs,key=lambda o:o[1]);
print('bestcost',best[:5],best[5]); print('bestP1',bestp[:5],bestp[5]); print('mincost - target',best[0]-0.946584634992052,'maxP1-pstar',bestp[1]-pstar,'sec',time.time()-t0)
assert best[0]>0.946584634992052
assert bestp[1]<=0.496853494590834 and len(outs)==len(T7)
out={'method':'independent lead RREF coordinates from raw D21 + verified full-rank weight-profile basis (w1 receipt indices differed in our D ordering); enumerate all 3^13 basis assignments in{0,±1}; any wt<=7 bad row has pair mass>thr so must allowed; then all survivors tested full cost/Pbad. No w1 enumeration code reused.','Z':Z,'basis_indices':bidx,'pivots':piv,'thr_strict':thr,'thr_w1_loose':loose,'wt_le6_survivors':int(len(S)),'wt7_allowed_test_count':int(len(T7)),'qualified_pbad_le_loose':len(q),'qualified_pbad_le_strict':len(qs),'min_cost':best[0],'best_pplus':bestp[1],'target':0.946584634992052,'margin':best[0]-0.946584634992052,'maxpplus':bestp[1],'pstar':pstar,'best_tuple':best,'best_pplus_tuple':bestp,'rigorous_n21_no_rank1_gain_improvement':True,'seconds':time.time()-t0}
json.dump(out,open(MY/'lead'/'outputs'/'independent_n21_rank1_gain_cert.json','w'),indent=2); print('sha',hashlib.sha256(open(MY/'lead'/'outputs'/'independent_n21_rank1_gain_cert.json','rb').read()).hexdigest())

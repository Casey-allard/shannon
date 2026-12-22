from decimal import Decimal,getcontext
import numpy as np,json,math,time
getcontext().prec=180
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/'
# exact u
u=Decimal("0.5549581320873711914221948")
for _ in range(160):
 f=u*u*u-2*u*u-u+1; fp=3*u*u-4*u-1; nx=u-f/fp
 if nx==u: break
 u=nx
w=[u**k for k in range(64)]
D21=np.load(ROOT+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_zero_indep.npy'); Dp=np.load(ROOT+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_plus_indep.npy'); Dm=-Dp
arrs={'zero':D21,'plus':Dp,'minus':Dm}
# helper weight stats conditional on coset rows
def stat(arr):
 wt=np.count_nonzero(arr,axis=1); Z=sum((w[int(k)] for k in wt),Decimal(0)); return wt,Z
# exact R21 values from Phase97 atom receipts? compute q only and use exact atom R from Phase97 extended closure atoms? load our phase97 exact atoms from output file phase97 atoms keys?
# Our phase97 exact_closure atoms file includes atom pmax only not R. Use exact known R21_0 from earlier exact closure output all_best 21 R; load it.
p97=json.load(open(ROOT+'phase97/pod_v_verify/c7-v-w2/outputs/phase97_all_record_attrs_10000.json'))
R0=Decimal(p97['21']['R']); Rt=Decimal(p97['42']['R'])-R0  # Wait n42 R not single coset; cannot derive. Use delta exact from known serialization:
R0=Decimal(p97['21']['R'])
# exact delta21 from phase97 asymptotics altcosets? compute R0-R_t using our atom R from earlier Phase97 exact closure? exact_closure file states best 42? n42 not atom.
# Known exact from Phase97 message: delta21=0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570764919519569063570635753387390199447666938515771563691170332205138007
delta=Decimal('0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570764919519569063570635753387390199447666938515771563691170332205138007')
Rt=R0-delta
# exact q vectors for cosets 0,± at all coords; also p value distributions at coordinate10,13 and nonzero
qs={}; p10={}; p13={}
for nm,arr in arrs.items():
 wt,Z=stat(arr); q=[]; p10d={}; p13d={}
 for k in range(21):
  col=arr[:,k]; nz=sum((w[int(i)] for i in wt[col!=0]),Decimal(0))/Z; q.append(nz)
 for v in range(7):
  p10d[v]=sum((w[int(i)] for i in wt[arr[:,10]%7==v]),Decimal(0))/Z
  p13d[v]=sum((w[int(i)] for i in wt[arr[:,13]%7==v]),Decimal(0))/Z
 qs[nm]=q; p10[nm]=p10d; p13[nm]=p13d
 print('coset',nm,'size',len(arr),'p10nz',sum(p10d[v] for v in [1,6]),'p13nz',q[13])
# check values
print('R0',R0); print('delta',delta); print('Rt',Rt)
# n42 cosets (s=0,t=0,+,-): R42=R21(t)+R21(0)-delta*P_t(y10 nonzero) since x target ±t for nonzero y10
P10={nm:sum(p10[nm][v] for v in [1,6]) for nm in arrs}
Q34={nm:(1-P10[nm])*qs['zero'][13]+P10[nm]*qs['plus'][13] for nm in arrs} # x coord13 nonzero; plus/minus q same expected
print('P10',P10); print('Q34',Q34)
R42_0=R0+R0-delta*P10['zero']
R42_minus=Rt+R0-delta*P10['minus']; R42_plus=Rt+R0-delta*P10['plus']
print('R42_0',R42_0,'minus',R42_minus,'plus',R42_plus)
# n63 current outer A=n21 on B=n42 at y34: R63(u,t)=R42(t)+sum_v prob_t(y34=v) R21(u+v t*) ; min u for each t = R42(t)+R0-delta*Q34(t)
R63_0=R42_0+R0-delta*Q34['zero']
R63_minminus=R42_minus+R0-delta*Q34['minus']
R63_minplus=R42_plus+R0-delta*Q34['plus']
print('R63_0',R63_0); print('R63_minminus',R63_minminus); print('R63_minplus',R63_minplus)
R63min=min(R63_minminus,R63_minplus); R63delta=R63_0-R63min
gamma=Decimal('0.0450754588091453278950621047272676807100671097336130334417'); pstar=Decimal('0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417844')
print('R63 ideal rate',R63min/63,'delta63',R63delta,'gamma',gamma)
# effective at pstar & required p
for nm,Rminv in [('current_nested',R63min),('blockdiag_ideal',R42_minus+Rt)]:
 if nm=='blockdiag_ideal': R0v=R42_0+R0
 else: R0v=R63_0
 dv=R0v-Rminv
 eff=R0v-dv*pstar
 reqp=(R0v-gamma*63)/dv
 print(nm,'R0',R0v,'Rmin',Rminv,'delta',dv,'effR',eff,'effrate',eff/63,'reqp',reqp,'idealrate',Rminv/63)
# H63 map coordinate q vectors (full structural)
q0n=qs['zero']; qtn=qs['plus']
q_y2=(1-P10['zero'])*np.array(q0n,dtype=object)+P10['zero']*np.array(qtn,dtype=object) # Decimal objects careful
q_y2=[(Decimal(1)-P10['zero'])*q0n[k]+P10['zero']*qtn[k] for k in range(21)]
q_x63=[(Decimal(1)-Q34['zero'])*q0n[k]+Q34['zero']*qtn[k] for k in range(21)]
q0_63=q0n+q_y2+q_x63
qT_63=qtn+q_y2+q_x63
print('len q',len(q0_63),len(qT_63))
# H(p) envelope roots; compute at pstar
def Hval(p,q0,qT):
 vals=[(Decimal(1)-p)*q0[k]+p*qT[k] for k in range(len(q0))]; mx=max(vals); return (mx if mx>p else p),vals.index(mx),mx
h_p,argk,mx=Hval(pstar,q0_63,qT_63); print('H63(p*)',h_p,'argk',argk,'mx',mx,'pstar',pstar)
roots=[]
for k,(a,b) in enumerate(zip(q0_63,qT_63)):
 den=Decimal(1)-b+a
 if den>0: roots.append((a/den,k,a,b))
roots_sorted=sorted(roots,key=lambda x:x[0],reverse=True)
print('top roots',[(str(r[0])[:45],r[1]) for r in roots_sorted[:8]])
# blockdiag H
q0_bd=[Decimal(x) for x in q0n]+q_y2+q0n  # n42 zero coords (y1 q0n,y2 q_y2) + n21 zero
qT_bd=[Decimal(x) for x in qtn]+q_y2+qtn  # n42 minus (y1 qt,y2 q_y2) + n21 minus (qt)
h_bd,argbd,mxbd=Hval(pstar,q0_bd,qT_bd); print('Hbd(p*)',h_bd,'arg',argbd,'max',mxbd)
roots_bd=[]
for k,(a,b) in enumerate(zip(q0_bd,qT_bd)):
 den=Decimal(1)-b+a
 if den>0: roots_bd.append((a/den,k,a,b))
print('bd top roots',[(str(r[0])[:45],r[1]) for r in sorted(roots_bd,key=lambda x:x[0],reverse=True)[:8]])
# verify R63_0 against Phase97 exact record literal
rec=Decimal(p97['63']['R']); print('Phase97 n63 R literal',rec); print('diff R63 formula - record',R63_0-rec)
# witness rows for current low coset and blockdiag: construct rows
# n63 current low target: y=(y1 in n21 minus, y2 in n21 target=0? choose y1 row with coordinate10=0 so y2 coset0), x in n21 plus? choose x plus -> x target t*; K63 syndrome (u=0? target u should top syndrome a = U*y + K21 x = t*(y34)+t*; y34 is coord34 of y=y2 coord13; need y34=0 to get a=t*? Wait target u=0 low coset requires top K21x+Uy=0; choose y in low n42 coset (K42y=(0,minus)) and x in coset -Uy = t* if y34=1; etc. We'll construct witness via direct search small rows from coset arrays plus n21 cosets.
# construct n42 low row: y1 from n21 minus row with y1_10=0 (so y2 target0), y2 from n21 zero row => y42 K42 syndrome (top U y1+K21y2=0? U col10=-t*, y1_10=0 ->top0; bottom K21y1=-t*) so K42 y42=(0,-t*).
y1=next(r for r in Dm if int(r[10])%7==0); y2=D21[0]; y42=np.concatenate([y1,y2]); K21=np.array(json.load(open(ROOT+'phase92/pod_v_verify/c7-v-w2/outputs/baseline_n21_K21.json')),dtype=np.int64)
w5=json.load(open(ROOT+'phase95/pod_e_entropy/members/c7-e-w5/submission.json')); K42=np.array({int(c['n']):c for c in w5['single_column_candidates']}[42]['K_new_rows'],dtype=np.int64)
syn42=(K42@y42.astype(np.int64))%7; print('witness K42 syn',syn42.tolist())
# current K63 top rows U at col34 -t, outer K21 last; bottom K42. target low (a=0,b=minus) choose x in n21 coset satisfying K21x=0+? U=-tstar; top syndrome Uy+K21x = -t*y34 +K21x; b bottom K42y=minus. Need choose x in coset +t*y34? If y34=0 =>x coset0, top0 => target (0,minus). y42 y2=D21[0] has y34=y2[13] maybe not0; choose y2 row with coord13=0. Let's pick y2=next(r in D21 if r[13]==0); then y34=0; x=D21[0]; y42 syn bottom minus,top0. K63 syndrome top K21x+Uy=0+0=0; bottom K42y=(0,minus). Good.
y2=next(r for r in D21 if int(r[13])%7==0); y42=np.concatenate([y1,y2]); x=D21[0]; row63=np.concatenate([y42,x]); K63=np.zeros((21,63),dtype=np.int64); tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); U=np.zeros((7,42),dtype=np.int64); U[:,34]=(-tstar)%7; K63[:7,:42]=U; K63[:7,42:]=K21; K63[7:,:42]=K42; syn63=(K63@row63.astype(np.int64))%7; print('witness K63 syn top',syn63[:7].tolist(),'bottom',syn63[7:].tolist(),'y34',int(y42[34])%7,'coord34',int(y42[34]))
# verify K63 zero coset direct formula target maybe; save all
out={'R21':{'R0':str(R0),'Rt':str(Rt),'delta':str(delta)},'marginals':{'P10_nz':{k:str(v) for k,v in P10.items()},'Q34_nz':{k:str(v) for k,v in Q34.items()},'q13_zero':str(q0n[13]),'q13_t':str(qtn[13]),'q10_zero':str(q0n[10]),'q10_t':str(qtn[10])},'R42':{'R42_0':str(R42_0),'R42_minus':str(R42_minus),'R42_plus':str(R42_plus)},'R63_current':{'R63_0':str(R63_0),'R63_min_minus':str(R63_minminus),'R63_min_plus':str(R63_minplus),'R63_min':str(R63min),'delta63':str(R63delta),'ideal_rate':str(R63min/63),'phase97_record_R':str(rec),'formula_minus_record':str(R63_0-rec)},'blockdiag':{'R0':str(R42_0+R0),'Rmin_ideal':str(R42_minus+Rt),'delta':str(R42_0+R0-(R42_minus+Rt))},'effective':{},'H63':{'H_at_pstar':str(h_p),'argk':argk,'top_roots':[(str(r[0]),r[1]) for r in roots_sorted[:8]],'q0_max':str(max(q0_63)),'qT_max':str(max(qT_63)),'fixed_pstar':str(pstar)},'Hbd':{'H_at_pstar':str(h_bd),'arg':argbd,'top_roots':[(str(r[0]),r[1]) for r in sorted(roots_bd,key=lambda x:x[0],reverse=True)[:8]]},'witness':{'y1':y1.tolist(),'y2':y2.tolist(),'y42':y42.tolist(),'x':x.tolist(),'K42_syndrome':syn42.tolist(),'K63_syndrome':syn63.tolist(),'row63':row63.tolist()}}
for nm,R0v,Rminv in [('current_nested',R63_0,R63min),('blockdiag_ideal',R42_0+R0,R42_minus+Rt)]:
 dv=R0v-Rminv; eff=R0v-dv*pstar; reqp=(R0v-gamma*63)/dv
 out['effective'][nm]={'R0':str(R0v),'Rmin':str(Rminv),'delta':str(dv),'eff_R_at_pstar':str(eff),'eff_rate_at_pstar':str(eff/63),'required_p_to_beat_gamma':str(reqp),'required_minus_pstar':str(reqp-pstar),'ideal_rate':str(Rminv/63),'gamma21':str(gamma)}
with open('outputs/phase99_n63_independent.json','w') as f: json.dump(out,f,indent=2)
print('SAVED')

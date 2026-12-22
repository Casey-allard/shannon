#!/usr/bin/env python3
import itertools,json,math
import numpy as np
P=7
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def rank_mod(K):
 M=[row[:] for row in K]; rank=0
 for c in range(len(M[0])):
  q=next((r for r in range(rank,len(M)) if M[r][c]%P),None)
  if q is None: continue
  M[rank],M[q]=M[q],M[rank]; inv=pow(M[rank][c],-1,P); M[rank]=[(x*inv)%P for x in M[rank]]
  for r in range(len(M)):
   if r!=rank and M[r][c]%P:
    f=M[r][c]; M[r]=[(M[r][j]-f*M[rank][j])%P for j in range(len(M[0]))]
  rank+=1
 return rank
def hit_brute(K,batch=200000):
 k=len(K); n=len(K[0]); Karr=np.array(K,dtype=np.int16); total=P**k; bad=0; good_nonzero=0; first=True
 # iterate in batches of coefficient tuples index base7
 for start in range(0,total,batch):
  idx=np.arange(start,min(start+batch,total),dtype=np.int64); coeff=np.zeros((len(idx),k),dtype=np.int16)
  z=idx.copy()
  for j in range(k): coeff[:,j]=z%P; z//=P
  words=(coeff@Karr)%P
  hits=((words==3)|(words==4)).any(axis=1)
  if start==0: hits[0]=True; first=False
  bad+=int((~hits).sum()); good_nonzero+=int(hits.sum())-(1 if start==0 else 0)
 return {"coeff_tuples":total,"nonzero":total-1,"hitting_good_nonzero":good_nonzero,"bad_nonzero":bad}
K21=[r+[0]*6 for r in K15]+[[0]*15+r for r in K6]
K24=[r+[0]*9 for r in K15]+[[0]*15+r for r in K9]
F={"n15final_D563":{"rank":5,"D":563,"Rphi":0.6874849560509868,"R2":0.42503544806341464,"RJ":0.30796384157477474,"Rfull":-0.2749749750577508,"HminusL":1.4701731768522612,"Ea":5.228641366336081,"target":3.0789513795739736,"Cfull":0.0605687373390242,"Z":4.349988393135243},"K6min":{"rank":2,"D":11,"Rphi":0.29684740434135826,"R2":0.17195478994956326,"RJ":0.14589101945006488,"Rfull":0.04817111107854677,"HminusL":0.5880692707409045,"Ea":1.7703915576058786,"target":1.0425173858302763,"Cfull":0.33598508935985066,"Z":1.8005087623960396},"n9C1":{"rank":3,"D":41,"Rphi":0.429682791149131,"R2":0.2614514876514813,"RJ":0.20262957313767127,"Rfull":-0.047144442520557384,"HminusL":0.8821039061113567,"Ea":2.9012878582537067,"target":1.7084599282760002,"Cfull":0.18988901942754208,"Z":2.4159773526158603}}
def prod(names):
 r=sum(F[x]["rank"] for x in names); D=1; Z=1; Cf=1; out={}
 for x in names: D*=F[x]["D"]; Z*=F[x]["Z"]; Cf*=F[x]["Cfull"]
 for key,fn in [("Rphi",sum),("R2",sum),("RJ",sum),("Rfull",sum),("HminusL",sum),("Ea",sum),("target",sum)]: out[key]=fn(F[x][key] for x in names)
 out.update({"rank":r,"D":D,"Cfull":Cf,"Z":Z}); return out
out={"factor_values":F,"K15":K15,"K21_rows":K21,"K24_rows":K24,"rank_K15":rank_mod(K15),"rank_K21":rank_mod(K21),"rank_K24":rank_mod(K24),"brute_hit_K15":hit_brute(K15),"brute_hit_K6":hit_brute(K6),"brute_hit_K9":hit_brute(K9),"brute_hit_K21":hit_brute(K21),"K24_hitting":"direct sum theorem: nonzero(a,b), a!=0 hit in K15 coords else b!=0 hit in K9 coords; factors brute-verified hit; rank additive","products":{"n21":prod(["n15final_D563","K6min"]),"n24":prod(["n15final_D563","n9C1"])},"comparisons":{"n21_old_record":0.9887710714387481,"n21_new_improvement":0.9887710714387481-prod(["n15final_D563","K6min"])["Rphi"],"n24_old_record":1.1181765605792329,"n24_new_improvement":1.1181765605792329-prod(["n15final_D563","n9C1"])["Rphi"],"n21_above_n9":prod(["n15final_D563","K6min"])["Rphi"]-0.429682791149,"n24_above_n9":prod(["n15final_D563","n9C1"])["Rphi"]-0.429682791149},"artifact_flag":"S w1/w2/w4 used n15 D451 .7000072712166161 K [[1,0,0,0,0,2...]] NOT final n15 D563 .6874849560509868 K above; their n21 Rphi .996854675558,D4961 and n24 Rphi1.129690062366,D18491 are for wrong D451 factor; REFUTED relative to Phase68 task. Correct D563 products n21 Rphi .984332360392345,D6193 and n24 Rphi1.117167747200117,D23083 are new records beating .9887710714387481/.1.1181765605792329."}
print(json.dumps(out,indent=2))

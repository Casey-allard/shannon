#!/usr/bin/env python3
import json,itertools,math
import numpy as np
P=7
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K21=[r+[0,0,0] for r in K18]+[[0]*18+[1,2,3]]
K24=[r+[0]*6 for r in K18]+[[0]*18+r for r in K6]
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
def brute(K,batch=200000):
 k=len(K); total=P**k; Karr=np.array(K,dtype=np.int16); bad=0; good=0
 for start in range(0,total,batch):
  idx=np.arange(start,min(start+batch,total),dtype=np.int64); coeff=np.zeros((len(idx),k),dtype=np.int16); z=idx.copy()
  for j in range(k): coeff[:,j]=z%P; z//=P
  words=(coeff@Karr)%P; hits=((words==3)|(words==4)).any(axis=1)
  if start==0: hits[0]=True
  bad+=int((~hits).sum()); good+=int(hits.sum())-(1 if start==0 else 0)
 return {"coeff_tuples":total,"nonzero":total-1,"good":good,"bad_nonzero":bad}
F={"n18_D2069":{"rank":6,"D":2069,"Rphi":0.8201487036600299,"R2":0.5210083565049737,"RJ":0.3715502260715797,"Rfull":-0.3661345472349429,"HminusL":1.764207812222712,"Ea":6.359843424194515,"target":3.7450739710074648,"Cfull":0.03408358381113028,"Z":5.836946568352741},"line":{"rank":1,"D":3,"Rphi":0.1524906629536505,"R2":0.08125121108865302,"RJ":0.08125121108865302,"Rfull":0.08125121108865302,"HminusL":0.2940346353704522,"Ea":0.7642479631112007,"target":0.4500370470057176,"Cfull":0.5878471827791364,"Z":1.341830377654359},"K6min":{"rank":2,"D":11,"Rphi":0.29684740434135826,"R2":0.17195478994956326,"RJ":0.14589101945006488,"Rfull":0.04817111107854677,"HminusL":0.5880692707409045,"Ea":1.7703915576058786,"target":1.0425173858302763,"Cfull":0.33598508935985066,"Z":1.8005087623960396}}
def prod(names):
 r=sum(F[x]["rank"] for x in names); D=1;Z=1;Cf=1
 for x in names: D*=F[x]["D"];Z*=F[x]["Z"];Cf*=F[x]["Cfull"]
 out={"factors":names,"rank":r,"D":D,"Z":Z,"Cfull":Cf}
 for k in ("Rphi","R2","RJ","Rfull","HminusL","Ea","target"): out[k]=sum(F[x][k] for x in names)
 return out
out={"factor_values":F,"K18":K18,"K21_rows":K21,"K24_rows":K24,"rank_K18":rank_mod(K18),"rank_K21":rank_mod(K21),"rank_K24":rank_mod(K24),"brute_hit_K18":brute(K18),"brute_hit_K6":brute(K6),"brute_hit_K21":brute(K21),"brute_hit_K24":brute(K24),"products":{"n21":prod(["n18_D2069","line"]),"n24":prod(["n18_D2069","K6min"])}}
out["comparisons"]={"n21_old_record_D563K6":0.9843323603923544,"n21_new_improvement":0.9843323603923544-out["products"]["n21"]["Rphi"],"n21_old_abs_D153C1":0.9887710714387481,"n24_old_record_D563_n9":1.1171677472001766,"n24_new_improvement":1.1171677472001766-out["products"]["n24"]["Rphi"],"n24_old_D153sq":1.1181765605792329,"n21_above_n9":out["products"]["n21"]["Rphi"]-0.429682791149,"n24_above_n9":out["products"]["n24"]["Rphi"]-0.429682791149}
out["artifact_flag"]="Any product built from old n18 .8399756190046381 D1689, intermediate D2101 (.826431/.826775) or D2099 (.832375/.835256) or n15 D563 .6874849560509868 as factor is STALE/WRONG for Phase70; final n18 is D2069 .8201487036600299 K18 above. Old n21 .996854/.984332 and n24 1.12969/1.117167 are old factors; correct new n21 .9726393666136804 D6207,n24 1.116996108001388 D22759."
print(json.dumps(out,indent=2))

#!/opt/homebrew/opt/python@3.15/bin/python3
import importlib.util
from pathlib import Path
import numpy as np
ROOT=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
OLDP=ROOT/"research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
spec=importlib.util.spec_from_file_location("old",str(OLDP)); OLD=importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)
m=11; par=OLD.build_parameterization(m); nold=par["npar"]; N=49; VI=OLD.VERT_INDEX
QIDX=[VI[v] for v in [(0,0),(0,1),(1,0),(1,1)]]
def tau(msgs,verts): return OLD.tval_dense(msgs,verts,par)
for v in [0,10,24]:
  def ch_rel(j):  # cHA1_rel for cat j: sum_p sum_u tau(A0^p A0^u Aj^v)
    o=np.zeros(nold,complex)
    for p in range(N):
      for u in QIDX: o+=tau((0,0,j),(p,u,v))
    return o
  def ca_rel(j):  # cAH1_rel: sum_p sum_u0 tau(Aj^v A0^p A0^u0) = tau((j,0,0),(v,p,u0))
    o=np.zeros(nold,complex)
    for p in range(N):
      for u in QIDX: o+=tau((j,0,0),(v,p,u))
    return o
  def true(j): # tau(H V_Q A_jv)=sum_p sum_i sum_u tau((0,i,j),(p,u,v))
    o=np.zeros(nold,complex)
    for p in range(N):
      for i in range(m):
        for u in QIDX: o+=tau((0,i,j),(p,u,v))
    return o
  ch0,ch1,ca0,ca1=true(0),true(1),None,None
  chrel0,chrel1=ch_rel(0),ch_rel(1); carel0,carel1=ca_rel(0),ca_rel(1)
  print("v",v,"homog j1==j2",np.max(np.abs(true(1)-true(2))), "true1- true?")
  print("  true0 vs chrel0",np.max(np.abs(true(0)-chrel0))," vs carel0",np.max(np.abs(true(0)-carel0)))
  print("  true1 vs chrel1",np.max(np.abs(true(1)-chrel1))," vs carel1",np.max(np.abs(true(1)-carel1)), " vs (m-1)*carel1",np.max(np.abs(true(1)-(m-1)*carel1)))
  print("  chrel1 vs carel1",np.max(np.abs(chrel1-carel1)), "chrel0 vs carel0", np.max(np.abs(chrel0-carel0)))
  # true object tau(A_jv H V_Q) = tau((j,0,0?) hmm)
  def trueL(j): # tau(A_jv H V_Q)=sum_p,i,u tau((j,0,i),(v,p,u))? A_jv A_0^p A_i^u
    o=np.zeros(nold,complex)
    for p in range(N):
      for i in range(m):
        for u in QIDX: o+=tau((j,0,i),(v,p,u))
    return o
  tL0,tL1=trueL(0),trueL(1)
  print("  trueL0 vs carel0",np.max(np.abs(tL0-carel0))," trueL1 vs carel1",np.max(np.abs(tL1-carel1)))

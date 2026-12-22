#!/usr/bin/env python3
"""Exact Decimal80 R_phi for B=n21,n24new,n30new explicit D sets; compare pinned."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
sys.path.insert(0,str(HERE))
import audit_lib as L, p95_lib as P95, dec_fast as F

P=7
def main():
    K21=np.array(P95.K21_ROWS,dtype=np.int64)%P
    K24=np.zeros((8,24),dtype=np.int64); uv=[0,0,4,0,0,1,0]
    for i in range(7): K24[i,0]=uv[i]; K24[i,3:]=K21[i]
    K24[7,0:3]=[1,2,3]
    K9=np.array(P95.K9_KORDER_ROWS,dtype=np.int64)%P
    TSTAR=np.array([0,0,3,0,0,6,0],dtype=np.int64)
    D21=P95.build_coset_mitm(K21,np.zeros(7,dtype=np.int64),split_left=10)
    Dp=P95.build_coset_mitm(K21,TSTAR,split_left=10)
    Dm=P95.build_coset_mitm(K21,(-TSTAR)%P,split_left=10)
    D24=L.build_D_mitm(K24,split_left=12)
    T9=P95.box_chunk(0,3**9,9); D9=T9[(T9.astype(np.int64)@K9.T%P==0).all(axis=1)]
    bl=[]
    for row in D9:
        key="0" if row[5]==0 else ("p" if row[5]==1 else "m")
        Cc=D21 if key=="0" else (Dp if key=="p" else Dm)
        b=np.empty((len(Cc),30),dtype=np.int8); b[:,:9]=row[None,:]; b[:,9:]=Cc; bl.append(b)
    D30=np.vstack(bl)
    known={"n21":"0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517493402052689799205973312655834548107503372442905813473099734154921679470902151405929882440642273066444435949078292453465848080275014631861107657609335621486864910977929813",
           "n24new":"1.0992368116137702827292274094384518782140527388852955470126782117976754348558730738663067189431737037469477481885113764378822598384354669817883471716916737155753324548030958322636671479962575141792660781178237381592915361272461547",
           "n30new":"1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059"}
    res={}; checks=[]
    for name,D in [("n21",D21),("n24new",D24),("n30new",D30)]:
        t0=time.time(); out=F.trie_decimal_fast(D,prec=80)
        rp=out["R_phi"] if isinstance(out,dict) else out[0]
        s=format(rp,'f')
        pref=known[name]
        k=0
        while k<min(len(s),len(pref)) and s[k]==pref[k]: k+=1
        ok=k>=70
        checks.append({"check":f"expr_Rphi_{name}_matches_pinned_70","pass":ok,"detail":f"lcp={k} s={s[:90]}"})
        res[name]={"R_phi":s,"lcp_with_pinned":k,"elapsed":round(time.time()-t0,2)}
        print(name,"lcp",k,"s",s[:50],"time",round(time.time()-t0,2),flush=True)
    (OUT/"03_exact_Rphi.json").write_text(json.dumps({"checks":checks,"result":res},indent=1))
    print("checks",sum(c["pass"] for c in checks),"/",len(checks))
if __name__=="__main__": main()

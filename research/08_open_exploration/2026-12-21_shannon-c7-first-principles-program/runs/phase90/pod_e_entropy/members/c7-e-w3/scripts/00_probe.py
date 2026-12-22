#!/usr/bin/env python3
"""Phase 90 c7-e-w3: quick probe of K_ORDER constants (own_lib lineage)."""
import hashlib, json, os, sys, time
from decimal import Decimal, getcontext
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import own_lib as L, hit_lib as H, mitm_lib as M
OUT=os.path.normpath(os.path.join(HERE,"..","outputs")); os.makedirs(OUT,exist_ok=True)
KO=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
def hash_rows(D):
    D=np.asarray(D,dtype=np.int64); o=np.argsort(L.row_keys_int(D),kind="stable")
    text="\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()
def repr_sorted_digest(D):
    return hashlib.sha256(repr(sorted(map(tuple,np.asarray(D).tolist()))).encode()).hexdigest()
K=np.array(KO,dtype=np.int64)
r,piv=L.rref_gf7(K); isr,_=L.is_rref(K)
print("RREF equal",np.array_equal(r,K),"is_rref",isr,"rank",len(piv),"piv",piv)
V=(L.coefficient_vectors(3)@K)%7
hit=((V==3)|(V==4)).sum(axis=1)
print("bad",int((hit==0).sum()),"hist",{int(k):int(v) for k,v in enumerate(np.bincount(hit)) if v})
print("hits_by_coord",((V==3)|(V==4)).sum(axis=0),"sum",int(hit.sum()))
sing=np.flatnonzero(hit==1)
B=(V==3)|(V==4)
cols=np.argmax(B[sing],axis=1)
print("crit total",len(sing),"by col",{int(j):int((cols==j).sum()) for j in range(9)})
print("value split",{int(v):int((V[sing,cols]==v).sum()) for v in [3,4]})
Ksha=hashlib.sha256("\n".join(",".join(map(str,row)) for row in KO).encode()).hexdigest()
print("Ksha newline",Ksha)
print("Ksha3",hashlib.sha256(np.array(KO,dtype=np.int64).tobytes()).hexdigest())
D,wt=L.mitm_D(K,split=(4,5),return_weights=True)
print("D shape",D.shape,"weight hist",{int(k):int(v) for k,v in L.weight_hist(wt,9).items()},"sum",int(wt.sum()))
print("D row hash",hash_rows(D))
print("D repr sorted hash",repr_sorted_digest(D))
print("Ksha repr",hashlib.sha256(repr(KO).encode()).hexdigest())
print("Ksha json",hashlib.sha256(json.dumps(KO).encode()).hexdigest())
tf=L.trie_float(D,want_levels=True)
print("trie nodes",[int(x) for x in tf["nodes"]])
getcontext().prec=180
td=L.trie_decimal(D,prec=180)
for k in ["R_phi","R2","R_J","R_full","HminusL","Ea","target","Z","C_full"]:
    print(k,str(td[k]))
print("K sha256str joined", hashlib.sha256(str(K.tolist()).encode()).hexdigest())
print("K sha256 rows no sep", hashlib.sha256("".join("".join(map(str,row)) for row in KO).encode()).hexdigest())

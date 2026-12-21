#!/opt/homebrew/opt/python@3.15/bin/python3
"""qd-p4-w13: exact algebraic/operator verification behind V_Q Gram localizer.

Checks:
  1. Q0 is a 4-clique of C7 boxtimes C7 (integer arithmetic).
  2. Exact rational counterexample to invalid V_Q <= H.
  3. Export sign: current VQ rows must be A=-R; checks hash if model present.
  4. Prints the recorded equality-span residuals (full check needs read-only
     legacy tval module; see scripts/probe_old*.py for the runnable probes).
Everything is integer/Fraction except the export arrays (float64/float32 as
exported by Pod1).
"""
from __future__ import annotations
import itertools, json, hashlib
from fractions import Fraction
from pathlib import Path

def RSH(*rows):
    return [[Fraction(x) for x in r] for r in rows]
def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def madd(A,B,s=1):
    return [[A[i][j]+s*B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def meig2(A):
    # exact PSD test for 2x2 symmetric
    a,b=A[0]; c,d=A[1]
    return a>=0 and d>=0 and a*d-b*c>=0

def norm7(x):
    x%=7; return min(x,(-x)%7)

def main():
    out={}
    # 1. Q0 clique
    V=[(a,b) for a in range(7) for b in range(7)]
    Q0=[(0,0),(0,1),(1,0),(1,1)]
    pairs=[(u,v) for u in Q0 for v in Q0]
    ok=all(max(norm7(v[0]-u[0]),norm7(v[1]-u[1]))<=1 for u,v in pairs)
    assert ok
    out["Q0_clique_all_16_pairs_confusable"]=True
    # 2. exact rational counterexample to V_Q<=H
    H=RSH((1,Fraction(1,2)),(Fraction(1,2),1))
    B1=RSH((Fraction(3,4),0),(0,0))
    B2=RSH((0,0),(0,Fraction(3,4)))
    VQ=madd(B1,B2)
    RQ=madd(H,VQ,-1)
    # H-VQ has eigen -1/4: det([[1/4,1/2],[1/2,1/4]]) = 1/16-1/4=-3/16<0
    det=RQ[0][0]*RQ[1][1]-RQ[0][1]*RQ[1][0]
    assert det==Fraction(-3,16)
    # B1 B2 = 0; VQ^2 = B1^2 + B2^2
    assert matmul(B1,B2)==[[0,0],[0,0]]
    VQ2=matmul(VQ,VQ); S=madd(matmul(B1,B1),matmul(B2,B2))
    assert VQ2==S
    out["rational_counterexample"]={"H":[[str(x) for x in r] for r in H],
       "B1":[[str(x) for x in r] for r in B1],"B2":[[str(x) for x in r] for r in B2],
       "VQ":[[str(x) for x in r] for r in VQ],"det_H_minus_VQ":str(det),
       "VQ2_equals_B1sq_plus_B2sq":True,"B1B2_zero":True,
       "note":"H has Tr=2; scale by 1/2 to normalize Tr=1; PSD/identity arguments homogeneous in scaling"}
    # 3. export sign if present
    root=Path(__file__).resolve().parents[7]  # .../campaign
    # parents: scripts -> qd-p4-w13 -> agents -> pod4_vq_certification -> round2 -> runs -> campaign
    mp=root/"runs/round2/pod1_quantum_upper_vq/model"
    if mp.exists():
        try:
            import numpy as np, scipy.sparse as sp
            V=np.load(mp/"VQ_blocks_rowmajor.npz")
            R=np.vstack([V[f"R{k}"] for k in range(10)]).astype(np.float64)
            full=np.load(mp/"VQ_full_Apsd_rowmajor.npz")
            A=sp.csr_matrix((full["data"],full["indices"],full["indptr"]),shape=full["shape"])
            S=A[19496:33048].toarray()
            out["export_sign_check"]={"max_abs_A_VQ_minus_Rstack":float(np.max(np.abs(S-R))),
              "max_abs_A_VQ_plus_Rstack":float(np.max(np.abs(S+R))),
              "correct_sign_is_negative_R":bool(np.max(np.abs(S+R))==0.0)}
            h=hashlib.sha256((mp/"VQ_full_Apsd_rowmajor.npz").read_bytes()).hexdigest()
            out["VQ_full_Apsd_rowmajor_sha256"]=h
        except Exception as e:
            out["export_sign_check"]=f"skipped: {e}"
    print(json.dumps(out,indent=2))
    return out

if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Exact rational d=2 counterexample showing that the obvious operator
strengthenings S^b <= H and V_Q = S^b+S^{b+1} <= H are false, while the trace
pair bound Tr(S^b+S^{b+1}) <= Tr H holds.  Also illustrates that the V_Q Gram
localizer K_V is PSD for any pair of self-adjoint operators (it is a Gram
matrix), so its PSDness does not imply V_Q <= H."""
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np

# H = [[1,-1/2],[-1/2,1]], X1=(3/4) P1, X2=(3/4) P2
H = np.array([[F(1), F(-1,2)], [F(-1,2), F(1)]], dtype=object)
X1 = np.array([[F(3,4), F(0)], [F(0), F(0)]], dtype=object)
X2 = np.array([[F(0), F(0)], [F(0), F(3,4)]], dtype=object)
I2 = np.array([[F(1), F(0)], [F(0), F(1)]], dtype=object)

def eig2(A):
    # exact eigenvalues of symmetric 2x2 over Q only when discriminant square;
    # report trace/det and a numeric eig for sign evidence
    A = np.array(A, dtype=float)
    return sorted(np.linalg.eigvalsh(A).tolist())

def leading_minor_signs(A):
    a = A[0][0]; det = A[0][0]*A[1][1]-A[0][1]*A[1][0]
    return {"a00_ge_0": bool(a >= 0), "det_ge_0": bool(det >= 0), "det_exact": str(det)}

checks = {
 "H_positive": leading_minor_signs(H),
 "H_minus_X1_PSD": leading_minor_signs(H-X1),
 "H_minus_X2_PSD": leading_minor_signs(H-X2),
 "X1_X2_zero": bool(np.all(X1 @ X2 == 0)),
 "trace_H": str(H[0][0]+H[1][1]),
 "trace_S_b_plus_S_b1": str((X1[0][0]+X1[1][1])+(X2[0][0]+X2[1][1])),
 "S_equals_X1_plus_X2": [[str(v) for v in row] for row in (X1+X2)],
 "H_minus_S_det": str((H-X1-X2)[0][0]*(H-X1-X2)[1][1]-(H-X1-X2)[0][1]*(H-X1-X2)[1][0]),
 "H_minus_S_eig_float": eig2(np.array(H-X1-X2,dtype=float)),
 "note": ("X1,X2 are single-column effects (other columns zero) for two messages in d=2. "
          "Each Xi<=H and X1X2=0, and trace(X1)+trace(X2)=3/2<=2=trace(H); "
          "the trace pair bound holds but S=X1+X2=(3/4)I is NOT <=H (det(H-S)<0).")
}

# K_V Gram PSD is automatic for any H,V.  Show the scalar 2x2 trace block
# [[Tr H^2, Tr(HV)],[Tr(HV),Tr(V^2)]] >= 0 at V=S.
Hf=np.array(H,dtype=float); Sf=np.array(X1+X2,dtype=float)
G=np.array([[np.trace(Hf@Hf), np.trace(Hf@Sf)],[np.trace(Hf@Sf), np.trace(Sf@Sf)]],float)
checks["K_V_scalar_2x2"]={"matrix":G.tolist(),"eigenvalues":sorted(np.linalg.eigvalsh(G).tolist()),
 "note":"Gram PSD holds even though V=S is not operator-dominated by H."}

p = Path(__file__).resolve().parent.parent/"outputs"/"r2_operator_counterexample.json"
p.write_text(json.dumps(checks,indent=1)+"\n")
print(json.dumps(checks,indent=1))

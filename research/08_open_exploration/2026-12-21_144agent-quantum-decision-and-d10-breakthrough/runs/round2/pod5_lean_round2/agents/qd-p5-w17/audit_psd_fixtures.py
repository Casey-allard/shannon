#!/usr/bin/env python3
"""Audit checks/verify_rational_farkas.py v1.0.1 PSD decision on the Round-2
fixtures and on the Pod4 qd-p4-w14 prototype blocks; compare with our Lean
checker's kernel results (all pinned to the same rational matrices)."""
import importlib.util, json, pathlib
from fractions import Fraction
HERE=pathlib.Path(__file__).resolve().parent
CAMP=HERE.parents[4]
spec=importlib.util.spec_from_file_location("rf", CAMP/"checks"/"verify_rational_farkas.py")
rf=importlib.util.module_from_spec(spec); spec.loader.exec_module(rf)
w14=json.load(open(CAMP/"runs/round2/pod4_vq_certification/agents/qd-p4-w14/outputs/prototype_pod5_psd_certificate.json"))
by={b['block_id']:b['A'] for b in w14['psd_blocks']}
def mat(rows): return [[Fraction(str(x)) for x in row] for row in rows]
A6=mat(by['proto_VQ_A2std_d6']); A12=mat(by['proto_VQ_A2_std_d12'])
A6asym=[r[:] for r in A6]; A6asym[0][1]=Fraction(7)
ind3=mat([[1,2,0],[2,1,0],[0,0,1]])
rat3=mat([["1/2","1/3",0],["1/3","1/2","1/6"],[0,"1/6","1/4"]])
sp=[[Fraction(0) for _ in range(8)] for _ in range(8)]
for i in range(8): sp[i][i]=Fraction(1,2)
for i in range(7): sp[i][i+1]=sp[i+1][i]=Fraction(-1,4)
spind=[[Fraction(0),Fraction(1)],[Fraction(1),Fraction(0)]]
cases=[("dense6_w14_psd",A6,True),("dense12_w14_psd",A12,True),
       ("dense_rat3_psd",rat3,True),("sparse8_rat_psd",sp,True),
       ("dense_indef3_reject",ind3,False),("dense6_tampered_asym_reject",A6asym,False),
       ("sparse_indef2_reject",spind,False)]
out={"tool":"verify_rational_farkas.py","version":rf.VERSION,"fixtures":[]}
for name,M,expected_psd in cases:
    sym = rf.is_symmetric(M)
    got,ev = rf.symmetric_psd_evidence(M) if sym else (False, {"failure":"non_symmetric_rejected_before_psd"})
    out["fixtures"].append({"name":name,"n":len(M),"expected_psd":expected_psd,"is_symmetric":sym,
                            "got_psd":got,"match":got==expected_psd,"evidence_failure":ev.get("failure")})
out["all_match"]=all(x["match"] for x in out["fixtures"])
# selftest summary
st=rf.run_selftest()
out["verifier_selftest"]={"ok":st.get("ok"),"passed":st.get("passed"),"total":st.get("total"),
  "exhaustive_3x3_tests_ok":st.get("exhaustive_3x3_tests_ok"),
  "exhaustive_3x3_total":st.get("exhaustive_3x3_total")}
(HERE/"audit_psd_fixtures.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
print("audit all_match:",out["all_match"],"fixtures:",len(cases),"selftest:",out["verifier_selftest"])

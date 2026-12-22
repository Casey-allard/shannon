#!/usr/bin/env python3
"""Independently aggregate snapshot of Pod E w1 complete n21 F7^6 Base1 shear scan."""
import json,os
base=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d=json.load(open(os.path.join(base,"outputs","_snapshot_w1_n21_scan.json")))
rows=d["rows"]; S=set(tuple(r[:6]) for r in rows); nz=[s for s in S if s!=(0,)*6]
neg_in=sum(1 for s in nz if tuple((-x)%7 for x in s) in S)
out={"status":d["status"],"rows":len(rows),"unique_s":len(S),"zero_count":sum(1 for r in rows if tuple(r[:6])==(0,)*6),"nonzero":len(nz),"nonzero_neg_also_present":neg_in,"canonical_one_per_pair":(len(S)==58825 and neg_in==0 and len(nz)==58824),"full_via_symmetry":1+2*len(nz),"below_new_n21_best_.998936099358":sum(1 for r in rows if r[8]<.9989360993582488),"below_n18_.859365582298":sum(1 for r in rows if r[8]<.859365582298),"below_n9_.429682791149":sum(1 for r in rows if r[8]<.429682791149),"Rphi_le0":sum(1 for r in rows if r[8]<=0),"R2_le0":sum(1 for r in rows if r[7]<=0),"strictly_above_min_beyond_1e-13":sum(1 for r in rows if r[8]>d["Rphi_min"]+1e-13),"near_min_count":sum(1 for r in rows if abs(r[8]-d["Rphi_min"])<=1e-13),"min_s":d["Rphi_min_s"],"min_Rphi":d["Rphi_min"],"max_Rphi":d["Rphi_max"],"min_R2":d["R2_min"],"min_R2_s":d["R2_min_s"],"min_R2_row":d["R2_min_record"],"Dmin":d["D_min"],"Dmax":d["D_max"],"Ddistinct":d["D_distinct"],"Rphihist":d["histogram_Rphi"],"counts":d["counts"],"baseline_cpp_minus_python":d["baseline_cpp_minus_python"]}
json.dump(out,open(os.path.join(base,"outputs","audit_phase59_fullscan.json"),"w"),indent=2); print(json.dumps(out,indent=2))

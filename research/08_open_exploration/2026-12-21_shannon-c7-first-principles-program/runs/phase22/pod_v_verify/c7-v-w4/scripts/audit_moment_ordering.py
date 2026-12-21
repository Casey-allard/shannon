#!/usr/bin/env python3
"""Audit moment lower bounds vs R_J on Pod E w3 rows: B2 valid for R_J; K2=T2_trunc valid for R2 not necessarily R_J; count violations."""
import json,math
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_e_entropy/members/"
d=json.load(open(base+"c7-e-w3/outputs/01_moment_bounds.json")); rows=d["rows"]
viol=[]; minB2=min(rows,key=lambda r:r["B2"]); minRJ=min(rows,key=lambda r:r["R_J"])
for r in rows:
 if r["K2"]>r["R_J"]+1e-12: viol.append({"name":r["name"],"K2":r["K2"],"R_J":r["R_J"],"K2_minus_RJ":r["K2"]-r["R_J"],"B2":r["B2"]})
badB2=[r["name"] for r in rows if r["B2"]>r["R_J"]+1e-10]
out={"n_rows":len(rows),"definitions":{"B2":"sum(z+z^2/2)-target, z=1-EC; valid <=R_J by -ln x>=z+z^2/2 at x=EC","K2":"B2+0.5 sum Var(C_i)=sum E[(1-C)+(1-C)^2/2]-target; valid <= R2 by pointwise -ln C >= (1-C)+(1-C)^2/2; NOT necessarily <= R_J","TK":"sum E[(1-C)^j]/j truncated -target; valid <= R2; NOT necessarily <=R_J"},
 "min_B2":{"name":minB2["name"],"B2":minB2["B2"],"R_J":minB2["R_J"]},"min_RJ":{"name":minRJ["name"],"R_J":minRJ["R_J"]},
 "B2_gt_RJ_rows":badB2,"K2_gt_RJ_count":len(viol),"K2_gt_RJ_examples":viol[:8],
 "p2_detail":{"B2":next(r["B2"] for r in rows if r["name"]=="p2_n2"),"K2":next(r["K2"] for r in rows if r["name"]=="p2_n2"),"R_J":next(r["R_J"] for r in rows if r["name"]=="p2_n2"),"R2":next(r["R2"] for r in rows if r["name"]=="p2_n2")},
 "note":"B2 is valid for R_J and positive all rows; K2/TK can exceed R_J (p2 K2>RJ) so cannot lower-bound R_J. TK2 is lower bound on R2 only. Verify against w1 collision_moments TK: p2 TK2=.26564849>RJ .23469653."}
print(json.dumps(out,indent=2))

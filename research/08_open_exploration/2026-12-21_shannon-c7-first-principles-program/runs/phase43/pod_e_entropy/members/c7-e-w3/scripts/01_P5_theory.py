#!/usr/bin/env python3
"""Phase 43 (c7-e-w3): P5 polytope/warm-start/IPM theory; known product and vertex values."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
n=5; vars=7**n; rank=5**n; dim=vars-rank; nnz=15**n
# known factor values
Hn3=dict(R2=.0812512111,Rphi=.15249066,RJ=.0812512111,Rfull=.0812512111,support=49)
p2=dict(R2=.311468746,Rphi=.431685354,RJ=.234696531,Rfull=.26091468,support=21)
p1=dict(R2=.263963026,Rphi=.327956932,RJ=.204999903,Rfull=.204999903,support=5)
prod=dict(R2=Hn3["R2"]+p2["R2"],Rphi=Hn3["Rphi"]+p2["Rphi"],RJ=Hn3["RJ"]+p2["RJ"],Rfull=Hn3["Rfull"]+p2["Rfull"],support=Hn3["support"]*p2["support"])
p1pow5=dict(R2=5*p1["R2"],Rphi=5*p1["Rphi"],RJ=5*p1["RJ"],Rfull=5*p1["Rfull"],support=5**5)
out=dict(u1=u,theta=theta,n=n,variables=vars,rank=rank,affine_dim=dim,A_nnz=nnz,A_shape=[rank,vars],BFS_support_bound=rank,support_fraction=rank/vars,
         known=dict(Hn3=Hn3,p2=p2,p1=p1,Hpxp2=prod,p1pow5=p1pow5,
                    lineP5=dict(R2=1.488450033,Rphi=1.632356445,support=2401)),
         theory=dict(polytope="P5={p>=0: W1^{tensor5}p=theta^{-5}1}; W1 rank5; R=W1[:5,:]; A=R^{tensor5} shape3125x16807 full row rank3125; affine dim13682; A nnz15^5=759375; sum p=1 implied; BFS vertices support<=3125. Known product H n3 x p2 n2 support49*21=1029<3125 feasible, R2=.392719957,Rphi=.584176014,RJ=.315947742,Rfull=.342165891; p1^5 support3125 nondegenerate vertex with R2=1.31981513,Rphi=1.63978466; line n5 crystal support7^4=2401 R2=1.488450033,Rphi=1.632356445.",
                     warmstart="Highs.setSolution(p0) warm-starts primal/dual values near a known feasible crystal, but simplex optimal basis still depends on random objective; if p0 is not optimal for c it will pivot away. Warm-start can help convergence/timing and explore vertices adjacent to p0 for objectives aligned with it; no guarantee lower R2/Rphi (LP objective linear random, R2/Rphi nonlinear). A basis (setBasis) warm start stronger than setSolution but highspy exposure/build-dependent. IPM returns an interior point of P5 (all/most vars positive, support>3125 typically) not a basic vertex; do not claim vertex/min from IPM without crossover. Crossover (HiGHS default or highspy run_crossover) converts to basic solution; verify support<=3125 and basis. Dual simplex/presolve directly returns basic vertices; timeouts at25-180s in Phase42 are solver-time not infeasibility.",
                     sampling="Random c.p picks normal-cone-biased vertex, not uniform; generic vertices high support<=3125 and likely high R2/Rphi (P4 random vertices R2 .904-1.042 vs product min .345; Phase39 general G high). No theorem vertices minimize nonlinear R2/Rphi; P5 known product minimum .39272/.58418 is a sparse feasible point (possibly degenerate vertex), far above n9 minima .00629/.42968. Possible lowering by random vertex unknown; no proof impossible; no new LP runs/values in this theory member (w1/w2/w4)."))
with open(OUT/"01_P5_theory.json","w") as f:json.dump(out,f,indent=1)
print("vars",vars,"rank",rank,"dim",dim,"nnz",nnz,"prod",prod,"p1^5",p1pow5)

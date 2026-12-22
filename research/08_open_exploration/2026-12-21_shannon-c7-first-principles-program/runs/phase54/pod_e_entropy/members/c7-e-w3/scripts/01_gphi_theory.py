#!/usr/bin/env python3
"""Phase 54 (c7-e-w3): two-basis g<=phi theory, candidate/LP feasibility, exact Elog/R2+target correction, Rphi-G obstruction, concave-envelope/LP dual."""
import itertools,json,math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize_scalar
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for m in range(1,8):
        if C<1.0/m-1e-12:continue
        for k in range(1,m):
            d2=(C-1.0/m)*m/(k*(m-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); a=1.0/m-k*dl/m; b=a+dl
            if a<-1e-12:continue
            a=max(a,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if H<best:best=H
    return best
alpha0=-.8025; beta0=2.4934
# dense grid incl breakpoints and near endpoints
br=[1.0/m for m in range(1,8)]
xs=np.unique(np.concatenate([np.linspace(1/7,1,200001),br,[b-1e-12 for b in br if b>1/7],[1-1e-10,1-1e-8,1-1e-6,1-1e-4]]))
xs=xs[(xs>=1/7)&(xs<=1)]; ph=np.array([phi(x) for x in xs]); h=-np.log(xs); g=alpha0*h+beta0*(1-xs); marg=ph-g
inter=(xs<1-1e-6); im=int(np.argmin(marg[inter])); Cint=float(xs[inter][im]); mmin=float(marg[inter][im])
print("candidate min margin (C<1)",mmin,"at C",Cint,"at C=1",float(marg[-1]))
# local refinement around min and all interior
res=minimize_scalar(lambda C: (phi(C)-(alpha0*(-math.log(C))+beta0*(1-C))),bounds=(max(1/7,Cint-.01),min(1,Cint+.01)),method='bounded',options={'xatol':1e-14})
print("refined interior margin",res.fun,"at",res.x)
ref_margin=float(res.fun); ref_at=float(res.x)
# boundary beta_max for alpha0 via fine search
vals=(ph[:-1]-alpha0*h[:-1])/(1-xs[:-1]); ib=int(np.argmin(vals)); bmax=float(vals[ib]); print("beta_max alpha0 grid",bmax,"at",xs[ib],"cand beta",beta0,"gap",bmax-beta0)
# LP max worst-case G among known crystal set (EC data from prior runs)
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
crystals=[
 ('n9C1',.26145148765148174,1.708459928276,[0.5332012186611763,0.5596792489068703,0.5953465671298619,0.8593039569545372,0.9688964649833924,1.0,1.0,1.0,1.0],.429682791149),
 ('n9bestR2',.00629075876710283,2.801243955545719*ln1u,[0.6502168169019944,0.8197987732542787,0.6108929883737116,0.8187468071892231,1.0,0.735823056298014,1.0,1.0,1.0],.516431574789006),
 ('D171_witnessA',-.091654324888,2.4308904905821866,[.6101086594,.7361833503,.5564825088,.8770687792,.85823283097,.8217535129,.8149842846,.8144800151,1.0,1.0,1.0,1.0],.631184166760),
 ('D149_witnessB',-.012314902275,2.315123286148564,[.6190995911,.7553591421,.5685254426,.8966021625,.8077908702,.7459630713,.7250743093,1.0,1.0,1.0,1.0,1.0],.658238108061),
 ('D149_base',.040428933614825,2.263053643645233,[.6237926485,.7602380507,.5707627765,.8288118421,.9173312297,.8211295040,.6176377578,1.0,1.0,1.0,1.0,1.0],.661998980405),
]
coeff=[]
for nm,R2,tg,EC,Rphi in crystals:
 A=R2+tg; B=len(EC)-sum(EC); coeff.append((nm,A,B,tg,Rphi))
print("coeffs",coeff)
# LP constraints grid
Aub=np.zeros((len(xs)+len(coeff),3)); bub=np.zeros(len(xs)+len(coeff)); Aub[:len(xs),:2]=np.column_stack([h,1-xs]); Aub[:len(xs),2]=0; bub[:len(xs)]=ph
for i,(nm,A,B,tg,Rphi) in enumerate(coeff):
    Aub[len(xs)+i]=[-A,-B,1]; bub[len(xs)+i]=-tg
res=linprog([0,0,-1],A_ub=Aub,b_ub=bub,bounds=[(None,None),(None,None),(None,None)],method='highs')
print("LP max min G",res.success,res.x if res.success else res.message)
opt=res.x if res.success else None
# evaluate candidate and optimum G
def evalG(al,be):
 rows=[]
 for nm,A,B,tg,Rphi in coeff:
  G=al*A+be*B-tg; rows.append(dict(name=nm,A=A,B=B,target=tg,Rphi=Rphi,G=G,margin=Rphi-G))
 return rows
rows_cand=evalG(alpha0,beta0); rows_lp=evalG(float(opt[0]),float(opt[1])) if opt is not None else None
print("cand G rows",[(r['name'],r['G'],r['margin']) for r in rows_cand]); print("lp rows",[(r['name'],r['G']) for r in rows_lp] if rows_lp else None)
# n9C1 specifics and Elog correction
n9c=coeff[0]; Gc=alpha0*n9c[1]+beta0*n9c[2]-n9c[3]; R2_9=.26145148765148174; target9=1.708459928276
Elog=R2_9+target9; Elog_jan=-sum(math.log(c) for c in crystals[0][3]); print("n9C1 Elog=R2+target",Elog,"wrong -sum ln(EC)",Elog_jan,"G cand",Gc,"Rphi-G",.429682791149-Gc)
# interior min over observed E[C] states for illustration only
margstates=[]
for c in crystals[0][3]:
 pp=phi(c); gg=alpha0*(-math.log(c))+beta0*(1-c); margstates.append(dict(EC=float(c),phi=pp,g=gg,margin=pp-gg))
out=dict(candidate=dict(alpha=alpha0,beta=beta0,min_margin_interior=mmin,min_margin_at_C=Cint,refined_margin=ref_margin,refined_at=ref_at,beta_max_grid=bmax,beta_max_at=float(xs[ib]),beta_gap=bmax-beta0,C1_margin=float(marg[-1])),
         n9C1=dict(R2=R2_9,target=target9,Elog_true=Elog,wrong_jan_sum=Elog_jan,EC=crystals[0][3],G_candidate=Gc,Rphi=.429682791149,margin=.429682791149-Gc,margin_states_EC_illustration=margstates),
         crystals=[dict(name=nm,A=A,B=B,target=tg,Rphi=Rphi,G_candidate=al*0+ (alpha0*A+beta0*B-tg),margin=Rphi-(alpha0*A+beta0*B-tg),G_lp=(float(opt[0])*A+float(opt[1])*B-tg) if opt is not None else None) for (nm,A,B,tg,Rphi),al in zip(coeff,[0]*len(coeff))],
         lp=dict(success=bool(res.success),alpha=float(opt[0]) if opt is not None else None,beta=float(opt[1]) if opt is not None else None,t=float(opt[2]) if opt is not None else None,note="LP max min G over 5 known crystals on dense C grid; candidate alpha=-.8025,beta=2.4934 is rounded LP optimum"),
         theory=dict(pointwise="g(C)=alpha(-lnC)+beta(1-C); feasible iff beta<=beta_max(alpha)=inf_{C<1}[phi(C)-alpha(-lnC)]/(1-C). Candidate alpha-.8025: beta_max~2.49343 at C~.55061, candidate beta2.4934 below by~2.7e-5 (rounded LP optimum feasible on dense grid). phi-g>0 for C<1; at C=1 equality0; near1 phi~.5(1-C)ln(4/(1-C)) >> linear g=(alpha+beta)(1-C), so endpoint not violation. This is dense-grid/numerical evidence (200001 pts+breakpoints+local refinement), NOT a full rigorous interval proof; rigorous route: interval arithmetic/root isolation for each branch/finite constraints.",
                     lp_dual="Two-variable LP max Σweights g(C_j) s.t. g(C_j)<=phi(C_j). Raw objectives alpha or beta are unbounded (feasible rays alpha->+inf,beta=-c alpha with c>=max h/(1-C)=ln7/(6/7)=2.2703, or alpha->-inf,beta=c alpha with c<=min h/(1-C)=1). Aggregate G objectives bounded. LP dual assigns nonnegative weights mu_j to active C constraints; optimum at <=2 active constraints/tangent; dual value=min envelope. Candidate arises as max-min-G LP optimum alpha=-.80258411,beta=2.49353947,t=.40986717; rounded candidate gives G=.40982594 for our n9C1 EC/target.",
                     correction="Elog=ΣE[-lnC_i]=R2+target (exact), NOT Σ[-ln E C_i]=R_J+target. n9C1: R2 .261451487651+target1.708459928276=Elog1.969911415927 (lead1.969911); wrong Jan sum ~.45707. α<0, A≥A_Jan, so αA≤αA_Jan: using Jan overestimates G (prior .457 wrong). True candidate G=.40982594 (lead rounded LP G~.409867), Rphi=.429682791, slack Rphi-G=.01985685.",
                     richer="For ANY pointwise g<=phi, G=ΣE[g(C_i)]-target <=ΣE[phi(C_i)]-target=Rphi. Hence NO valid pointwise lower bound can give G>Rphi; at best equality. Equality requires g(C_i)=phi(C_i) with probability1 for all supported conditional states; two-basis g touches phi only near C*.5506 (and possibly endpoints) and is strictly below elsewhere, so G<Rphi on n9C1 by .019857 and on other crystals by .0925/.1752/.1298/.1351. Adding basis functions (e.g. hinges/piecewise-linear concave minorant, moments C,C^2,sqrt branches) can reduce the gap, and per-crystal interpolation at observed C states can make G=Rphi exactly (tautological, no positivity gain); no fixed finite basis equals non-affine phi on all possible states (φ not concave; concave minorant strictly below on nonconcave regions). Concave envelope/concave minorant gives valid lower bound but equality only where phi concave/contact; cannot exceed Rphi. Thus richer basis cannot yield G>Rphi—negative result/proof obstruction; the only way a pointwise bound certifies positivity is G>0, a weaker lower bound (candidate certifies .4098/.409867 on tested crystals, below Rphi), and a uniform proof needs uniform control of Elog/B/target, not available.",
                     positivity="G=αA+βB-target, A=R2+target, B=n-ΣEC_i. Positivity G>0 iff βB>(1-α)target-αR2; α<0 so positive R2 hurts, negative R2 helps, large B helps. No general bounds on B/target/R2 sufficient; known inequalities B≤(6/7)n; candidate G>0 on all five tested crystals (rows positive). If g<=phi rigorously and G>0 for all crystals then Rphi>=G>0, but proving G>0 uniformly is a separate open problem and gives weaker constant than Rphi. No obstruction to G>0; no proof all-n. No new best/negative; no Θ claim; corridor unchanged."))
with open(OUT/"01_gphi_theory.json","w") as f:json.dump(out,f,indent=1)

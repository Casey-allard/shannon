#!/usr/bin/env python3
"""Phase54/w4: independent phi7, candidate lower bounds, margins on known EC laws."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_phi_margins.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
# ---- independent phi7(C): two-valued collision minimizer over support m=2..7 via KKT midpoint formula ----
def phi7(C,return_args=False):
    C=float(C)
    if C>=1.0-1e-15:
        return (0.0,(1,1,1.0,0.0)) if return_args else 0.0
    if C<=1/7:
        # at C=1/7 uniform7 entropy ln7; for C<1/7 min entropy? formula caps at ln7 for collision<=1/7 (achievable with zero mass?); use ln7
        return (math.log(7),(7,7,1/7,0.0)) if return_args else math.log(7)
    best=1e9;bestarg=None
    for m in range(2,8):
        if m>=2:
            pass
        # include support m; if C=1/m uniform m
        if abs(C-1/m)<1e-14:
            if math.log(m)<best:best=math.log(m);bestarg=(m,0,1/m,0)
        for k in range(1,m):
            # k symbols at b, m-k at a; mean 1/m; variance C/m -1/m^2
            var=C/m-1.0/(m*m)
            if var<-1e-14:continue
            var=max(0.0,var);pm=k/m;den=pm*(1-pm);d=math.sqrt(var/den);b=1.0/m+(1-pm)*d;a=1.0/m-pm*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0.0,a);b=max(0.0,b);H=0.0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            if H<best:best=H;bestarg=(m,k,a,b)
    if return_args:return best,bestarg
    return best
# derivative phi via two-sided finite diff away grid kinks (or envelope derivative)
def dphi(C,eps=1e-6):
    a=C-eps;b=C+eps
    return (phi7(b)-phi7(a))/(2*eps)
# ---- load known EC/target laws ----
# helper to compute EC/target via D-trie recursively for small crystals
Dcache={}
def boxD(n):
    if n not in Dcache:
        D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);Dcache[n]=(D,wt)
    return Dcache[n]
def stats_from_D(D,wt,n):
    Z=float(wt.sum());prob=wt/Z;E=float(np.sum(prob*np.sum(D!=0,axis=1)));target=E*LN;ECi=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n);atoms=[[] for _ in range(n)]
    dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values());C=sum((v/ts)**2 for v in by.values());ECi[lev]+=ts*C;Elog[lev]+=ts*(-math.log(C));Ephi[lev]+=ts*phi7(C);atoms[lev].append((C,ts))
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'EC':ECi.tolist(),'atoms':atoms,'target':target,'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target),'D':len(dl)}
def filterD(n,K):
    D,wt=boxD(n);K=np.asarray(K,dtype=np.int64);mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
K9base=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
K9phi=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]])
K12D141=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]])
K12D141perm=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]])
# D141 perm K rows in Phase47 output can read but construct from output Kperm for correctness
p47=json.loads((ROOT.parents[2]/'phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json').read_text())
K12perm=np.array(p47['n12_seeds']['best_Rphi_phase29']['best']['Kperm'],dtype=np.int64)
D12,w12=boxD(12);D9,w9=boxD(9);D6,w6=boxD(6)
laws={}
def addlaw(name,EC,target,R2=None,Rphi=None,note='',atoms=None):
    laws[name]={'EC':list(map(float,EC)),'target':float(target),'R2':R2,'R_phi':Rphi,'note':note,'atoms':atoms}
# n9 C0, C1
for name,K in [('n9_C0',K9base),('n9_C1',K9phi)]:
    D,wt=filterD(9,K);s=stats_from_D(D,wt,9);addlaw(name,s['EC'],s['target'],s['R2'],s['R_phi'],atoms=s['atoms'])
# n12 D141 identity/perm
for name,K in [('n12_D141_identity',K12D141),('n12_D141_perm_record',K12perm)]:
    D,wt=filterD(12,K);s=stats_from_D(D,wt,12);addlaw(name,s['EC'],s['target'],s['R2'],s['R_phi'],atoms=s['atoms'])
# Phase46 negative witnesses from JSON
p46=json.loads((ROOT.parents[2]/'phase46/pod_s_spectral/w4_independent_search/outputs/02_verify_negative.json').read_text())
for key,name in [('best_perm','n12_D171_negperm_R2neg'),('best_single_edit','n12_D149_edit_R2neg'),('baseline','n12_D171_baseline')]:
    rec=p46[key];D,wt=filterD(12,np.array(rec['K']));ss=stats_from_D(D,wt,12);addlaw(name,ss['EC'],ss['target'],ss['R2'],ss['R_phi'],atoms=ss['atoms'])
# n15 split: n6bestR2 + n9base (factor EC concat); compute n6 EC
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]])
D6b,wt6b=filterD(6,K6best);s6=stats_from_D(D6b,wt6b,6);D9b,wt9b=filterD(9,K9base);s9=stats_from_D(D9b,wt9b,9);D9p,wt9p=filterD(9,K9phi);s9p=stats_from_D(D9p,wt9p,9)
addlaw('n15_n6bestR2_n9base','bogus',0) if False else None
EC15=s6['EC']+s9['EC'];addlaw('n15_split_n6bestR2_n9base',EC15,s6['target']+s9['target'],s6['R2']+s9['R2'],s6['R_phi']+s9['R_phi'],'factor concat block order',atoms=s6['atoms']+s9['atoms'])
EC18=s9['EC']+s9['EC'];addlaw('n18_n9base2',EC18,2*s9['target'],2*s9['R2'],2*s9['R_phi'],atoms=s9['atoms']+s9['atoms'])
EC18b=s9p['EC']+s9p['EC'];addlaw('n18_n9phi2',EC18b,2*s9p['target'],2*s9p['R2'],2*s9p['R_phi'],atoms=s9p['atoms']+s9p['atoms'])
# correct n21 additive using D141 EC + n9phi
law141=laws['n12_D141_perm_record'];EC21=law141['EC']+s9p['EC'];addlaw('n21_D141_n9phi_additive',EC21,law141['target']+s9p['target'],law141['R2']+s9p['R2'],law141['R_phi']+s9p['R_phi'],atoms=law141['atoms']+s9p['atoms'])
print('laws',{k:{'n':len(v['EC']),'R2':v['R2'],'Rphi':v['R_phi']} for k,v in laws.items()},flush=True)
# ---- phi table/derivatives ----
grid=np.linspace(1/3,1,2001);phiv=np.array([phi7(float(c)) for c in grid]);dg=np.array([dphi(float(c)) for c in grid[1:-1]])
table=[{'C':c,'phi':phi7(c),'dphi':dphi(c)} for c in [1/7,1/3,0.4,0.5,0.530629,0.576242,0.6,0.639961,0.7,0.719232,0.75,0.8,0.847322,0.9,0.95,1.0]]
# candidate pointwise bounds
bounds={}
bounds['minus_logC']=lambda c:-math.log(c)
bounds['one_minus_C']=lambda c:1-c
bounds['C2']=lambda c:c*c
bounds['lnC']=lambda c:math.log(c)
bounds['phi']=phi7
# tangents to phi at nodes; only keep valid if min(phi-b)>=0 on grid
tangents=[]
for node in [1/7,1/3,.4,.5,.6,.7,.8,.9,1.0]:
    fc=phi7(node);df=dphi(node);fn=lambda c,fc=fc,df=df,node=node:fc+df*(c-node)
    vals=np.array([phi7(float(c))-fn(float(c)) for c in grid]);minv=vals.min()
    tangents.append({'node':node,'phi':fc,'dphi':df,'min_phi_minus_b':float(minv),'valid_grid':bool(minv>=-1e-10),'b_at_1':fn(1.0)})
# linear lower bound fit maximize? report best valid tangent by min margin maybe later
# quadratic candidate b=C^2? etc not necessarily valid; include validity
margins={}
for bname,bf in bounds.items():
    bgrid=np.array([bf(float(c)) for c in grid]);minvalid=float(np.min(np.array(phiv)-bgrid))
    rows={}
    for lname,l in laws.items():
        val=float(sum(m*bf(c) for lev in l['atoms'] for c,m in lev)-l['target'])
        rows[lname]=val
    margins[bname]={'min_phi_minus_b_grid':minvalid,'valid_pointwise':bool(minvalid>=-1e-10),'margins':rows,'worst_margin':float(min(rows.values())),'worst_crystal':min(rows,key=rows.get)}
# tangents valid margins
tresults=[]
for t in tangents:
    node=t['node'];fc=t['phi'];df=t['dphi'];bf=lambda c,fc=fc,df=df,node=node:fc+df*(c-node)
    rows={lname:float(sum(m*bf(c) for lev in l['atoms'] for c,m in lev)-l['target']) for lname,l in laws.items()}
    tresults.append({**t,'margins':rows,'worst_margin':float(min(rows.values())),'worst_crystal':min(rows,key=rows.get),'valid_pointwise':t['valid_grid']})
# best valid tangent by worst margin
valid_t=[t for t in tresults if t['valid_pointwise']]
best_t=max(valid_t,key=lambda t:t['worst_margin']) if valid_t else None
out={'phi_table':table,'dphi_at_1_left':dphi(1-1e-6),'dphi_at_third_right':dphi(1/3+1e-6),'candidate_bounds':margins,'tangents':tresults,'best_valid_tangent':best_t,'laws':laws,'wall':None}
OUT.write_text(json.dumps(out,indent=2)+'\n')
for b,v in margins.items():print('BOUND',b,'valid',v['valid_pointwise'],'minval',v['min_phi_minus_b_grid'],'worstM',v['worst_margin'],v['worst_crystal'],'n9C0 M',v['margins']['n9_C0'],'negM',v['margins']['n12_D171_negperm_R2neg'])
print('best valid tangent',None if not best_t else (best_t['node'],best_t['dphi'],best_t['worst_margin'],best_t['worst_crystal']))
print('wrote',OUT)

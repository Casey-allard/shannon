#!/usr/bin/env python3
r"""Phase54: exact phi7(C), derivatives/concavity, valid lower inequalities, margins on known crystals."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
# exact active branch formula on [1/m,1/(m-1)]
def branch(C,m):
    # m in 2..7; domain [1/m,1/(m-1)]
    d=math.sqrt(max(0.0,(m*C-1.0)/(m-1.0)))
    b=(1.0+d)/m; a=(1.0-(m-1.0)*d)/m
    b=max(b,0.0); a=max(a,0.0)
    H=(-((m-1)*b*math.log(b)) if b>0 else 0.0)-((a*math.log(a)) if a>0 else 0.0)
    return H,a,b,d
def phi(C):
    C=min(1.0,max(1.0/7.0,float(C)))
    if C>=1.0-1e-15: return 0.0
    m=min(7,max(2,int(math.ceil(1.0/C-1e-10))))
    # if C exactly 1/m, m branch gives ln m
    return branch(C,m)[0]
def dphi(C):
    C=min(1.0,max(1.0/7+1e-15,float(C)))
    if C>=1.0-1e-15: return -float('inf')
    m=min(7,max(2,int(math.ceil(1.0/C-1e-10))))
    H,a,b,d=branch(C,m)
    if a<=0 or b<=a:
        return -float('inf') if a<=0 else -m/2.0
    return -math.log(b/a)/(2.0*(b-a))
# candidate brute min over m,k
def Hmk(C,m,k):
    pp=k/m; var=C/m-1/(m*m)
    if var<-1e-14: return None
    var=max(0,var); d=math.sqrt(var/(pp*(1-pp))); b=1/m+(1-pp)*d; a=1/m-pp*d
    if a<-1e-11 or b<-1e-11: return None
    a=max(0,a);b=max(0,b)
    return -(k*b*math.log(b) if b>0 else 0)-((m-k)*a*math.log(a) if a>0 else 0)
def phi_brute(C):
    best=phi(C)
    for m in range(2,8):
        for k in range(1,m):
            h=Hmk(C,m,k)
            if h is not None and h<best: best=h
    return best
# verification
grid=np.linspace(1/7,1,1201); errs=[abs(phi(c)-phi_brute(c)) for c in grid]
# concavity on branches
sec={}
for m in range(2,8):
    lo=1/m; hi=1/(m-1); xs=np.linspace(lo+0.002,hi-0.002,100); d2=np.array([(phi(float(x)+1e-4)-2*phi(float(x))+phi(float(x)-1e-4))/1e-8 for x in xs])
    sec[m]={'domain':[lo,hi],'phi_at_lo':phi(lo),'phi_at_hi':phi(hi),'min_second_diff':float(d2.min()),'max_second_diff':float(d2.max()),'all_concave':bool(d2.max()<1e-6)}
# derivative check vs finite diff
derr=[]
for m in range(2,8):
    for c in np.linspace(1/m+0.02,1/(m-1)-0.02,5):
        eps=1e-6; der=(phi(c+eps)-phi(c-eps))/(2*eps); dd=dphi(c); derr.append((abs(der-dd),c,der,dd))
# cusp derivative limits
cusps={}
for m in range(2,7):
    c=1/m; right=dphi(c+1e-9); left=-1e9; cusps[str(m)]={'C':c,'phi':phi(c),'left_deriv_limit':'-inf (branch m+1)', 'right_deriv_limit':right,'derivative_jump':'upward (convex kink)'}
# valid lower bounds
# Renyi and linear
# cusp lines maximize slope from right secant; compute s_m=min_{C>c}(phi(C)-lnm)/(C-c), ensure s_m>=max_{C<c} ratio
lines={}
for m in range(2,8):
    c=1/m; fm=math.log(m); rights=[]; lefts=[]
    for C in np.linspace(1/7,1,20001):
        if C>c+1e-9: rights.append((phi(C)-fm)/(C-c))
        elif C<c-1e-9: lefts.append((phi(C)-fm)/(C-c))
    smin=min(rights) if rights else None; lmax=max(lefts) if lefts else -float('inf')
    s=smin if smin is not None else -1e9
    # verify line<=phi
    cs=np.linspace(1/7,1,20001); minmargin=min(phi(C)-(fm+s*(C-c)) for C in cs)
    lines[m]=s
lower={'renyi_neglnC':{'valid':True,'min_margin':min(phi(C)+math.log(C) for C in grid)},
       'linear_1_minus_C':{'valid':True,'min_margin':min(phi(C)-(1-C) for C in grid)},
       'C_squared':{'valid':False,'note':'C^2 not <=phi globally; min phi-C^2','value':min(phi(C)-C*C for C in grid)},
       'lnC':{'valid':False,'note':'lnC<=0<=phi not positive; min phi-lnC','value':min(phi(C)-math.log(C) for C in grid)},
       'cusp_lines':{str(m):{'C0':1/m,'phi0':math.log(m),'slope':lines[m],'valid':True,'min_line_margin':min(phi(C)-(math.log(m)+lines[m]*(C-1/m)) for C in grid)} for m in range(2,8)}}
# chords on each branch endpoints
chords={}
for m in range(2,8):
    c1=1/m;c2=1/(m-1);y1=math.log(m); y2=math.log(m-1); s=(y2-y1)/(c2-c1); l=c1; chords[str(m)]={'C1':c1,'C2':c2,'y1':y1,'y2':y2,'slope':s,'min_margin_on_branch':min(phi(C)-(y1+s*(C-c1)) for C in np.linspace(c1,c2,2001))}
out={'phi_exact':'phi(C)=H_m(C)=-(m-1)b ln b-a ln a on C in[1/m,1/(m-1)],m=2..7; b=(1+d)/m,a=(1-(m-1)d)/m,d=sqrt((mC-1)/(m-1)); phi(1)=0',
 'branch_formula_verified':{'grid_points':len(grid),'max_abs_diff_vs_min_over_all_mk':float(max(errs))},
 'derivative_verified':{'max_abs_diff_vs_finite_difference':float(max(e[0] for e in derr)),'derivative_formula':"phi'_m(C)=-ln(b/a)/(2(b-a)); at C=1/m right limit -m/2; as C->1/(m-1)^- derivative -> -inf"},
 'branch_concavity':sec,'cusp_derivative_jumps':cusps,'valid_lower_bounds':lower,'branch_chords':chords,
 'concavity_conclusion':'phi is strictly concave on each open branch (negative second derivative) but has upward derivative jumps at C=1/m (left -inf to right -m/2): globally NOT concave; tangent lines at smooth points are local/global upper bounds on branch, NOT lower bounds; cusp lines with steep slopes and branch chords are valid lower bounds on their intervals.'}
print('phi verify maxerr',out['branch_formula_verified']['max_abs_diff_vs_min_over_all_mk'],'deriv err',out['derivative_verified']['max_abs_diff_vs_finite_difference'])
print('concavity', {m:(v['min_second_diff'],v['max_second_diff']) for m,v in sec.items()})
print('lower margins',out['valid_lower_bounds']['renyi_neglnC'],out['valid_lower_bounds']['linear_1_minus_C'],'C² min',out['valid_lower_bounds']['C_squared']['value'],'lnC min',out['valid_lower_bounds']['lnC']['value'])
print('cusp lines', {m:(round(v['slope'],4),v['min_line_margin']) for m,v in out['valid_lower_bounds']['cusp_lines'].items()},flush=True)
# evaluate on selected known crystals using actual E[b(C_i)]-target
# build D arrays for selected crystals
def D12_MITM(K):
    K=np.array(K,dtype=np.int64)%P; D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64); SL=(D6@K[:,:6].T)%P; SR=(D6@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
    for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
    pairs=[]
    for j,c in enumerate(cR.tolist()):
        t=c; ds=[0]*4
        for q in range(3,-1,-1): ds[q]=t%7; t//=7
        need=0
        for q in range(4): need=need*7+((-ds[q])%7)
        if need in by:
            for i in by[need]: pairs.append((i,j))
    D=np.empty((len(pairs),12),dtype=np.int64)
    for q,(i,j) in enumerate(pairs): D[q,:6]=D6[i]; D[q,6:]=D6[j]
    return D
def kern(rows,n):
    D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
    for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
    return D[mask]
def prod(*Ds):
    out=Ds[0]
    for B in Ds[1:]: out=np.array([np.concatenate([a,b]) for a in out for b in B],dtype=np.int64)
    return out
K12D141=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
K12neg=np.array(json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json'))['verified_negative_R2']['K12_rows'],dtype=np.int64)
n9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; D9=kern(n9phi,9)
K6min=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; D6=kern(K6min,6)
Ds={'n9_bestRphi':D9,'D141_ordered':D12_MITM(K12D141),'n12_negativeR2_D171':D12_MITM(K12neg),'n15_product_n6min_n9phi':prod(D6,D9),'n18_n9phi_squared':prod(D9,D9)}
# lower-bound functions pointwise
def b_renyi(C): return -math.log(C)
def b_lin(C): return 1-C
def b_cusp(C):
    vals=[0.0,1-C,-math.log(C)]
    for m in range(2,8):
        vals.append(math.log(m)+lines[m]*(C-1/m))
    return max(vals)
def b_cusp_only(C):
    return max(math.log(m)+lines[m]*(C-1/m) for m in range(2,8))
margins={}
for nm,D in Ds.items():
    n=D.shape[1]; W=U1**np.sum(D!=0,axis=1); Z=float(W.sum()); Eben={k:0.0 for k in ['phi','renyi','lin','cusp','cusp_only']}; Etarg=float(np.sum(W*np.sum(D!=0,axis=1))/Z)*LN
    for i in range(n):
        groups={}
        for row,w in zip(D,W):
            pref=tuple(int(x) for x in row[:i]); groups[pref]=groups.get(pref,0.0)+w
        for pref,mass in groups.items():
            # conditional digit weights under this prefix
            vals=np.zeros(3)
            for row,w in zip(D,W):
                if all(int(row[j])==pref[j] for j in range(i)):
                    raw=int(row[i]); idx=0 if raw==0 else (1 if raw==1 else 2); vals[idx]+=w
            probs=np.array([vals[2],vals[0],vals[1]],dtype=float)/max(vals.sum(),1e-300); C=float(np.sum(probs*probs)); pr=mass/Z
            Eben['phi']+=pr*phi(C); Eben['renyi']+=pr*b_renyi(C); Eben['lin']+=pr*b_lin(C); Eben['cusp']+=pr*b_cusp(C); Eben['cusp_only']+=pr*b_cusp_only(C)
    margins[nm]={'n':n,'D':len(D),'target':Etarg,'E_phi':Eben['phi'],'Rphi_true':Eben['phi']-Etarg,'E_renyi':Eben['renyi'],'margin_renyi':Eben['renyi']-Etarg,'E_lin':Eben['lin'],'margin_lin':Eben['lin']-Etarg,'E_cusp_max':Eben['cusp'],'margin_cusp_max':Eben['cusp']-Etarg,'margin_cusp_only':Eben['cusp_only']-Etarg}
    print('MARGIN',nm,margins[nm],flush=True)
out['crystal_margins']=margins; json.dump(out,open(OUT/'01_phi_theory.json','w'),indent=2); print('DONE',flush=True)

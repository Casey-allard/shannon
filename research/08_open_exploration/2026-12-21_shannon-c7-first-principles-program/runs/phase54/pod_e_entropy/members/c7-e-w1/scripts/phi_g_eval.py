#!/usr/bin/env python3
"""Phase-54 w1: accurate phi(C), g=alpha(-lnC)+beta(1-C) margins dense grid,
known crystal Rphi/G/margins, LP alpha-beta optimization and richer bases."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from trie21 import trie_eval
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); ln7=math.log(7)

def phi(C):
    C=float(C)
    if C>=1.0: return 0.0
    if C<=1.0/7.0: return ln7
    best=float('inf')
    for m in range(1,8):
        if C < 1.0/m: continue
        for k in range(1,m):
            l=m-k; val=m*C-1.0
            if val<0:
                if val>-1e-12: val=0.0
                else: continue
            d=math.sqrt(max(0.0,val/(k*l))); a=(1.0-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(0.0,a); b=max(0.0,b); H=0.0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=l*a*math.log(a)
            if H<best: best=H
    if best==float('inf'): return -math.log(C) if C>0 else 0.0
    return max(0.0,best)
def g(C,alpha,beta): return alpha*(-math.log(C))+beta*(1-C)
def margin(C,alpha,beta): return phi(C)-g(C,alpha,beta)
# crystal constructions
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
K12b=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]; order=[0,1,8,4,5,2,3,6,7,9,10,11]; K12=[[r[order[j]] for j in range(12)] for r in K12b]
L3=[1,2,3]
def block(parts):
 n=sum(len(p[0]) for p in parts); rows=[]; off=0
 for K in parts:
  w=len(K[0])
  for r in K: rows.append([0]*off+list(r)+[0]*(n-off-w))
  off+=w
 return rows
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; K6r2=[[1,0,5,6,4,2],[0,1,6,2,4,0]]; Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; Klead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
K9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
K9local=[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]
D171=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
D149=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
CRYSTALS=[
 ('n3_line_L123',[L3]),('n6_Rphimin',K6),('n6_R2min_orbit',K6r2),('n6_Kstar',Kstar),('n6_leadK',Klead),
 ('n9_C1_Rphimin',K9),('n9_bestR2',K9best),('n9_localRphi',K9local),
 ('n12_D141_record',K12),('n12_D171_R2neg',D171),('n12_D149_R2neg',D149),
 ('n15_record_D141line',block([K12,[L3]])),('n18_record_K9sq',block([K9,K9])),
 ('n21_new_record_D141K9',block([K12,K9])),('n21_old_record_K9sqL',block([K9,K9,[L3]])),
]
def main():
 t0=time.time(); alpha=-0.8025; beta=2.4934; out={'phi_alpha_beta_candidate':{'alpha':alpha,'beta':beta}}
 # dense grid margins
 Cs=np.unique(np.concatenate([np.linspace(1/7,1,300001),[1/7+10.0**(-k) for k in range(1,17)],[1-10.0**(-k) for k in range(1,17)],[1/m for m in range(1,8)]]))
 Cs=Cs[(Cs>=1/7)&(Cs<=1)]
 vals=np.array([margin(float(c),alpha,beta) for c in Cs]); idx=int(np.argmin(vals)); out['grid']={'npoints':int(len(Cs)),'min_margin':float(vals[idx]),'argmin':float(Cs[idx]),'max_margin':float(vals.max()),'n_negative_strict':int((vals<-1e-11).sum()),'n_negative_tol':int((vals<-1e-13).sum()),'g_at_endpoints':{'C_1over7':float(g(1/7,alpha,beta)),'phi_1over7':ln7,'C_1':0.0}}
 # exclude endpoints refine interiors by sampling minima local
 mins=[]
 for c in [1/7,1/6,1/5,1/4,1/3,1/2,.6,.7,.8,.9,.95,.99,.999]:
  if 1/7<c<1: mins.append((margin(c,alpha,beta),c))
 out['breakpoints_margins']={('1/%d'%m if m>1 else '1'):float(margin(1.0/m,alpha,beta)) for m in range(1,8)}
 # derivative grid minima local refine around lowest interior sampled excluding near1 artifacts
 ev=np.array([margin(float(c),alpha,beta) for c in np.linspace(1/7,0.999999,100001)]); ii=int(np.argmin(ev)); c0=float(np.linspace(1/7,0.999999,100001)[ii]); rr=minimize_scalar(lambda c: margin(c,alpha,beta),bounds=(max(1/7,c0-.01),min(1-1e-12,c0+.01)),method='bounded',options={'xatol':1e-14}); out['interior_refined_min']={'margin':float(rr.fun),'C':float(rr.x),'success':bool(rr.success)}
 print('CANDIDATE margins min grid',vals[idx],'at',Cs[idx],'interior',out['interior_refined_min'],'neg',out['grid']['n_negative_tol'],flush=True)
 # evaluate crystals
 crist=[]; Gs=[]; print('CRYSTALS',flush=True)
 for name,K in CRYSTALS:
  n=len(K[0]); r=trie_eval(name,K,n,check_hit=False); EC=np.array(r['EC']); target=float(r['target']); R2=float(r['R2']); Rphi=float(r['R_phi']); Elog=R2+target; sumEC=float(EC.sum()); G=alpha*Elog+beta*(n-sumEC)-target; rec={'name':name,'n':n,'D_size':r['D_size'],'R2':R2,'R_phi':Rphi,'target':target,'Elog=R2+target':Elog,'sumEC':sumEC,'sum_1minusEC':float(n-sumEC),'G':float(G),'margin_Rphi_minus_G':float(Rphi-G),'margin_over_Rphi':float((Rphi-G)/Rphi) if Rphi else None,'E_g_times':float(G+target),'R_J':r['R_J'],'R_full':r['R_full'],'EC':[float(x) for x in EC],'sumEC_minus_expected':None}
  crist.append(rec); Gs.append(G); print(name,'Rphi',round(Rphi,9),'G',round(G,9),'margin',Rphi-G,'Elog',Elog,'sumEC',sumEC,flush=True)
 out['crystals']=crist; out['min_G']=float(min(Gs)); out['min_margin']=float(min(c['margin_Rphi_minus_G'] for c in crist)); out['all_G_positive']=bool(all(x['G']>0 for x in crist)); out['any_G_ge_Rphi']=bool(any(x['G']>=x['R_phi']-1e-12 for x in crist))
 # LP setup on grid (dense representative + breakpoints/near)
 sub=np.unique(np.concatenate([np.linspace(1/7,1,20001),[1/7+10.0**(-k) for k in range(1,13)],[1-10.0**(-k) for k in range(1,13)],[1/m for m in range(1,8)]])); sub=sub[(sub>=1/7)&(sub<=1)]
 phis=np.array([phi(float(c)) for c in sub]); x=-np.log(sub); y=1-sub
 # candidate feasibility dense grid
 # LP two basis max sum G at crystals: vars a,b; minimize -sumG; constraints a*x+b*y <= phi
 # G_k = a*Elog_k + b*(n-sumEC)_k - target_k
 Elog=np.array([c['Elog=R2+target'] for c in crist]); Ny=np.array([c['sum_1minusEC'] for c in crist]); tg=np.array([c['target'] for c in crist]); sumG_coef_a=Elog.sum(); sumG_coef_b=Ny.sum(); const=-tg.sum()
 A_ub=np.column_stack([x,y]); b_ub=phis
 res_sum=linprog([-sumG_coef_a,-sumG_coef_b],A_ub=A_ub,b_ub=b_ub,bounds=[(None,None),(None,None)],method='highs')
 out['lp_two_basis_max_sumG']={'success':bool(res_sum.success),'alpha':float(res_sum.x[0]) if res_sum.success else None,'beta':float(res_sum.x[1]) if res_sum.success else None,'objective_sumG':float(-res_sum.fun+const) if res_sum.success else None,'message':str(res_sum.message)}
 # max min G with t: vars a,b,t; constraints G_k>=t -> -Elog a - Ny b + t <= -tg ; grid constraints a x+b y<=phi
 m=len(crist); A1=np.column_stack([-Elog,-Ny,np.ones(m)]); b1=-tg; A2=np.column_stack([x,y,np.zeros(len(sub))]); b2=phis; Aall=np.vstack([A1,A2]); ball=np.concatenate([b1,b2]); res_min=linprog([0,0,-1],A_ub=Aall,b_ub=ball,bounds=[(None,None),(None,None),(None,None)],method='highs')
 out['lp_two_basis_max_minG']={'success':bool(res_min.success),'alpha':float(res_min.x[0]) if res_min.success else None,'beta':float(res_min.x[1]) if res_min.success else None,'t_minG':float(res_min.x[2]) if res_min.success else None,'message':str(res_min.message)}
 print('LP two sumG',out['lp_two_basis_max_sumG'],'maxminG',out['lp_two_basis_max_minG'],flush=True)
 # evaluate LP solutions at crystals
 for key in ['lp_two_basis_max_sumG','lp_two_basis_max_minG']:
  rr=out[key]
  if rr['success']:
   a=rr['alpha']; b=rr['beta']; gvals=(a*Elog+b*Ny-tg).tolist(); rr['crystal_Gs']=dict(zip([c['name'] for c in crist],gvals)); rr['min_G']=float(min(gvals)); rr['max_G']=float(max(gvals)); rr['violations_below_Rphi']=0
 # richer basis: features [-lnC,1-C,(1-C)^2] and maybe [x,y,y^2,y^3]; maximize min G across crystals subject grid constraints, variables a,b,c(,d),t
 for deg in [2,3]:
  # features x, y, y^2,... y^deg
  F=np.column_stack([x]+[y**k for k in range(1,deg+1)]); Fk=np.column_stack([Elog]+[Ny**k for k in range(1,deg+1)])
  A1=np.column_stack([-Fk,np.ones(m)]); A2=np.column_stack([F,np.zeros(len(sub))]); Aall=np.vstack([A1,A2]); ball=np.concatenate([-tg,phis]); nv=deg+2
  res=linprog([0]*(deg+1)+[-1],A_ub=Aall,b_ub=ball,bounds=[(None,None)]*nv,method='highs')
  rec={'success':bool(res.success),'coeffs':[float(v) for v in res.x[:-1]] if res.success else None,'t_minG':float(res.x[-1]) if res.success else None,'features':['-lnC']+['(1-C)^'+str(k) for k in range(1,deg+1)],'message':str(res.message)}
  if res.success:
   gvals=(Fk@res.x[:-1]-tg).tolist(); rec['crystal_Gs']=dict(zip([c['name'] for c in crist],gvals)); rec['min_G']=float(min(gvals))
  out['lp_richer_deg%d_max_minG'%deg]=rec; print('richer',deg,rec['success'],rec['t_minG'],rec['coeffs'],flush=True)
 out['inequality_logic']='For any pointwise g(C)<=phi(C), G=sum E[g]-target <= sum E[phi]-target=Rphi for every crystal; no valid pointwise lower bound can give G>Rphi. G may still exceed R2 (as two-basis does at n9).'
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'phi_g_eval.json','w') as f: json.dump(out,f,indent=1)
 print('wrote wall',out['wall'])
if __name__=='__main__': main()

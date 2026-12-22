#!/usr/bin/env python3
"""Phase64/w4: independent Iq/Rphi table for crystals and additive products."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_ratios.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best
Dc={}
def box(n):
    if n not in Dc:
        D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);Dc[n]=(D,wt)
    return Dc[n]
def filterD(n,K):
    D,wt=box(n);K=np.asarray(K,dtype=np.int64)%P;mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
def stats(D,wt,n):
    Z=float(wt.sum());r=wt/Z;E=float(np.sum(r*np.sum(D!=0,axis=1)));target=E*LN;Cfull=float(np.sum(r*r));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in row) for row in D];pl=r.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values())
        if ts<=0:return
        C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'n':n,'D_size':len(dl),'Z':Z,'E':E,'target':target,'C_full':Cfull,'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':-math.log(Cfull)-target}
t0=time.time()
K3=np.array([[1,2,3]],dtype=np.int64)
K6min=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64)
K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]],dtype=np.int64)
K9C0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K9C1=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
p47=json.loads((ROOT.parents[2]/'phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json').read_text());K12D141=np.array(p47['n12_seeds']['best_Rphi_phase29']['best']['Kperm'],dtype=np.int64)
p29=json.loads((ROOT.parents[2]/'phase29/pod_s_spectral/w4_n12_opt/outputs/01_n12_search.json').read_text());K12D141id=np.array(p29['best_R_phi']['K'],dtype=np.int64)
p63=json.loads((ROOT.parents[2]/'phase63/pod_s_spectral/w4_independent_products/outputs/01_products.json').read_text());K12D153new=np.array(p63['K12'],dtype=np.int64)
K12D153old=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64)
K12D141old=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
D149=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D171=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=np.int64)
p46=json.loads((ROOT.parents[2]/'phase46/pod_s_spectral/w4_independent_search/outputs/02_verify_negative.json').read_text())
K12negperm=np.array(p46['best_perm']['K'],dtype=np.int64);K12D149edit=np.array(p46['best_single_edit']['K'],dtype=np.int64)
K6r2=np.block([[K6min,np.zeros((2,6),dtype=np.int64)],[np.zeros((2,6),dtype=np.int64),K6min]]);Kstarsq=np.block([[K6star,np.zeros((2,6),dtype=np.int64)],[np.zeros((2,6),dtype=np.int64),K6star]])
crystals=[('n3_H3line',K3),('n6_Rphimin',K6min),('n6_Kstar',K6star),('n6_R2min',K6best),('n9_C0_base',K9C0),('n9_C1_Rphibest',K9C1),('n12_D141_gap',K12D141),('n12_D141_old',K12D141old),('n12_D153_new',K12D153new),('n12_D153_old',K12D153old),('n12_D141_identity',K12D141id),('n12_D149_witness',D149),('n12_D171_base',D171),('n12_D171_negperm',K12negperm),('n12_D149_edit',K12D149edit),('n12_K6r2',K6r2),('n12_Kstarsq',Kstarsq)]
rows={}
for name,K in crystals:
    n=K.shape[1];m=int(np.linalg.matrix_rank(K));D,wt=filterD(n,K);st=stats(D,wt,n);M=7**(n-m);Iq=math.log(M)-math.log(st['Z'])-st['target'];st.update({'name':name,'M':M,'logM':math.log(M),'logZ':math.log(st['Z']),'Iq':Iq,'Iq_over_Rphi':Iq/st['R_phi'],'Rphi_over_Iq':st['R_phi']/Iq});rows[name]=st
    print(name,'n',n,'D',st['D_size'],'Iq',Iq,'Rphi',st['R_phi'],'ratio',Iq/st['R_phi'],flush=True)
# products additive
products={
 'n15_new_D153L3':['n12_D153_new','n3_H3line'],
 'n15_old_D141L3':['n12_D141_gap','n3_H3line'],
 'n18_new_D153K6min':['n12_D153_new','n6_Rphimin'],
 'n18_old_n9phi2':['n9_C1_Rphibest','n9_C1_Rphibest'],
 'n18_D141_K6min':['n12_D141_gap','n6_Rphimin'],
 'n21_new_D153n9phi':['n12_D153_new','n9_C1_Rphibest'],
 'n21_old_D141n9phi':['n12_D141_gap','n9_C1_Rphibest'],
 'n21_old_n9base2H3':['n9_C0_base','n9_C0_base','n3_H3line'],
 'n21_old_D141K6line':['n12_D141_gap','n6_Rphimin','n3_H3line'],
 'n15_negR2D171_plus_L3':['n12_D171_negperm','n3_H3line'],
 'n18_negR2D171_plus_K6min':['n12_D171_negperm','n6_Rphimin'],
 'n21_negR2D171_plus_n9phi':['n12_D171_negperm','n9_C1_Rphibest'],
 'n15_D149_plus_L3':['n12_D149_witness','n3_H3line'],
 'n21_D149_plus_n9phi':['n12_D149_witness','n9_C1_Rphibest'],
}
prodrows={}
for name,fs in products.items():
    Iq=sum(rows[f]['Iq'] for f in fs);Rp=sum(rows[f]['R_phi'] for f in fs);R2=sum(rows[f]['R2'] for f in fs);n=sum(rows[f]['n'] for f in fs);prodrows[name]={'n':n,'factors':fs,'Iq':Iq,'R_phi':Rp,'R2':R2,'Iq_over_Rphi':Iq/Rp,'Rphi_over_Iq':Rp/Iq};print('product',name,'n',n,'Iq',Iq,'Rphi',Rp,'ratio',Iq/Rp,flush=True)
allc=dict(rows);allc.update(prodrows);bestratio=max(allc,key=lambda k:allc[k]['Iq_over_Rphi']);minratio=min(allc,key=lambda k:allc[k]['Iq_over_Rphi'])
out={'formula':{'crystal':'Iq=log|Kperp|-logZ-target=logM-logZ-Ea*ln(1/u1); Rphi=sum Ephi(C_i)-target; products additive Iq,Rphi','coset_q':'Iq=logM+H(q)-sum_a q_a H(row_a)'},'crystals':rows,'products':prodrows,'max_ratio':{'name':bestratio,'ratio':allc[bestratio]['Iq_over_Rphi'],'Iq':allc[bestratio]['Iq'],'Rphi':allc[bestratio]['R_phi'],'n':allc[bestratio]['n']},'min_ratio':{'name':minratio,'ratio':allc[minratio]['Iq_over_Rphi'],'Iq':allc[minratio]['Iq'],'Rphi':allc[minratio]['R_phi']},'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('MAX ratio',out['max_ratio'],'MIN',out['min_ratio'],'wall',time.time()-t0);print('wrote',OUT)

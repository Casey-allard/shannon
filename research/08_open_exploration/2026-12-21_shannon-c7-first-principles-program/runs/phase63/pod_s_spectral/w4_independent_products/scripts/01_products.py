#!/usr/bin/env python3
"""Phase63/w4: independent n15/n18/n21 products of new D153 record and factors."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_products.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
Dcache={}
def boxD(n):
    if n not in Dcache:
        D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);Dcache[n]=(D,wt)
    return Dcache[n]
def filterD(n,K):
    D,wt=boxD(n);K=np.asarray(K,dtype=np.int64)%P;mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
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
def statsD(D,wt):
    n=D.shape[1];Z=float(wt.sum());r=wt/Z;E=float(np.sum(r*np.sum(D!=0,axis=1)));target=E*LN;Cfull=float(np.sum(r*r));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in row) for row in D];pl=r.tolist()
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
    return {'D_size':len(dl),'E':E,'target':target,'C_full':Cfull,'R_full':-math.log(Cfull)-target,'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'EC':EC.tolist()}
def cart(D1,D2):
    n=len(D1)*len(D2);return np.concatenate([np.repeat(D1,len(D2),axis=0),np.tile(D2,(len(D1),1))],axis=1),n
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K6min=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64)
K9phi=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64)
t0=time.time();D12,w12=filterD(12,K12);D6,w6=filterD(6,K6min);D9,w9=filterD(9,K9phi);D3,w3=filterD(3,L.reshape(1,3))
print('factor D sizes',len(D12),len(D6),len(D9),len(D3),flush=True)
r12=statsD(D12,w12);r6=statsD(D6,w6);r9=statsD(D9,w9);r3=statsD(D3,w3)
print('factor metrics Rphi',r12['R_phi'],r6['R_phi'],r9['R_phi'],r3['R_phi'],flush=True)
out={'K12':K12.tolist(),'factors':{'K12':r12,'K6min':r6,'K9phi':r9,'L3':r3},'products':{},'additivity_checks':{},'variant_scan':{},'wall':None}
def verify_hitting(K):
    m,n=K.shape;ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),50000):
        kk=(ks[st:st+50000].astype(np.int16)@K.astype(np.int16))%P
        bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'all_hit':bad==0,'rank':int(np.linalg.matrix_rank(K))}
def blockdiag(Kblocks):
    n=sum(b.shape[1] for b in Kblocks);m=sum(b.shape[0] for b in Kblocks);K=np.zeros((m,n),dtype=np.int64);r=0;c=0
    for B in Kblocks:
        K[r:r+B.shape[0],c:c+B.shape[1]]=B;r+=B.shape[0];c+=B.shape[1]
    return K
products=[('n15', [K12,L.reshape(1,3)], [D3]),('n18',[K12,K6min],[D6]),('n21',[K12,K9phi],[D9])]
for name,Kblocks,nextras in products:
    K=blockdiag(Kblocks);D=D12;wt=w12
    for Dext in nextras:
        # weight product needs matching weights; compute via wt arrays
        pass
    # build D and weights explicitly by cart with weight arrays
    if name=='n15':
        D,w=cart(D12,D3);wt=np.repeat(w12,len(D3))*np.tile(w3,len(D12))
    elif name=='n18':
        D,w=cart(D12,D6);wt=np.repeat(w12,len(D6))*np.tile(w6,len(D12))
    else:
        D,w=cart(D12,D9);wt=np.repeat(w12,len(D9))*np.tile(w9,len(D12))
    r=statsD(D,wt);hv=verify_hitting(K);print(name,'K',K.shape,'D',r['D_size'],'hit',hv,'Rphi',r['R_phi'],'R2',r['R2'],flush=True)
    add={'R_phi':r12['R_phi']+(r3['R_phi'] if name=='n15' else (r6['R_phi'] if name=='n18' else r9['R_phi'])),'R2':r12['R2']+(r3['R2'] if name=='n15' else (r6['R2'] if name=='n18' else r9['R2'])),'R_J':r12['R_J']+(r3['R_J'] if name=='n15' else (r6['R_J'] if name=='n18' else r9['R_J'])),'R_full':r12['R_full']+(r3['R_full'] if name=='n15' else (r6['R_full'] if name=='n18' else r9['R_full'])),'E':r12['E']+(r3['E'] if name=='n15' else (r6['E'] if name=='n18' else r9['E'])),'target':r12['target']+(r3['target'] if name=='n15' else (r6['target'] if name=='n18' else r9['target'])),'C_full':r12['C_full']*(r3['C_full'] if name=='n15' else (r6['C_full'] if name=='n18' else r9['C_full']))}
    out['products'][name]={'K':K.tolist(),'D':r['D_size'],'rank':hv['rank'],'hit':hv,'metrics':r};out['additivity_checks'][name]={k:{'product':r[k],'additive':v,'diff':r[k]-v} for k,v in add.items()}
# variant scan other lines/n6/n9 factors using factor Rphi only
line_rows=[]
for kvec in list(itertools.product(range(7),repeat=3)):
    if kvec==(0,0,0):continue
    fn=next(x for x in kvec if x!=0);can=tuple((x*pow(fn,-1,7))%7 for x in kvec)
    if any(x==can for x in [tuple(r['line']) for r in line_rows]):continue
    if all(any((t*kvec[i])%7 in (3,4) for i in range(3)) for t in range(1,7)):
        D,wt=filterD(3,np.array(kvec,dtype=np.int64).reshape(1,3));rr=statsD(D,wt);line_rows.append({'line':list(kvec),'D':D.shape[0],'R_phi':rr['R_phi'],'R2':rr['R2']})
out['variant_scan']['lines3']=line_rows
K6cands={'K6min':K6min,'Kstar':np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]]),'K6bestR2':np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]]),'orbit5':np.array([[0,1,0,1,2,3],[1,2,2,0,5,3]]),'leadK':np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]])}
six=[]
for nm,K6 in K6cands.items():
    D,wt=filterD(6,K6);rr=statsD(D,wt);six.append({'name':nm,'D':D.shape[0],'R_phi':rr['R_phi'],'R2':rr['R2'],'n18_product_Rphi_additive':r12['R_phi']+rr['R_phi']})
out['variant_scan']['n6_factors']=six
K9cands={'n9bestRphi':K9phi,'n9base':np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]),'shear_1_2':np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,0,0],[0,0,0,0,0,0,1,2,3]])}
nine=[]
for nm,K9 in K9cands.items():
    D,wt=filterD(9,K9);rr=statsD(D,wt);nine.append({'name':nm,'D':D.shape[0],'R_phi':rr['R_phi'],'R2':rr['R2'],'n21_product_Rphi_additive':r12['R_phi']+rr['R_phi']})
out['variant_scan']['n9_factors']=nine
out['comparisons']={'old_n15_Rphi':0.7217439711627707,'old_n18_Rphi':0.8593655822778619,'old_n21_Rphi_best':0.9989360993582488,'old_n21_Rphi_D141K6line':1.01185624523,'new_n15_Rphi':next(r['metrics']['R_phi'] for name,r in out['products'].items() if name=='n15'),'new_n18_Rphi':next(r['metrics']['R_phi'] for name,r in out['products'].items() if name=='n18'),'new_n21_Rphi':next(r['metrics']['R_phi'] for name,r in out['products'].items() if name=='n21')}
out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('comparisons',out['comparisons'],'wall',time.time()-t0);print('wrote',OUT)

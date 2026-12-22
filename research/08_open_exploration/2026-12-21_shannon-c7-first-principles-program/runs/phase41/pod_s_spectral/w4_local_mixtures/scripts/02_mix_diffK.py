#!/usr/bin/env python3
"""Phase41/w4: arbitrary-P6 evaluator and mixtures of distinct n6 crystals."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_mix_diffK.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16);a6=np.sum(D6!=0,axis=1);w6=(u**a6).astype(float);D6list=[tuple(int(x) for x in row) for row in D6]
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
def nullspace_mod7(M):
    M=np.array(M,dtype=np.int64)%P;m,n=M.shape;rows=0;pivots=[]
    for col in range(n):
        piv=None
        for r in range(rows,m):
            if M[r,col]%P!=0:piv=r;break
        if piv is None:continue
        M[[rows,piv]]=M[[piv,rows]];inv=pow(int(M[rows,col]),-1,P);M[rows]=(M[rows]*inv)%P
        for r in range(m):
            if r!=rows and M[r,col]%P!=0:M[r]=(M[r]-M[r,col]*M[rows])%P
        pivots.append(col);rows+=1
        if rows==m:break
    free=[c for c in range(n) if c not in pivots];basis=[]
    for f in free:
        x=np.zeros(n,dtype=np.int64);x[f]=1
        for r,pc in enumerate(pivots):x[pc]=(-M[r,f])%P
        basis.append(x)
    return np.array(basis,dtype=np.int64)
pow7=[7**i for i in range(6)]
def encode(vec):return sum(int(vec[i])*pow7[i] for i in range(6))
def decode(code):
    out=[0]*6
    for i in range(6):out[i]=code%7;code//=7
    return out
def kernel_codes(K):
    NS=nullspace_mod7(K);codes=[]
    for coeffs in itertools.product(range(7),repeat=4):
        v=np.zeros(6,dtype=np.int64)
        for a,b in zip(coeffs,NS):v=(v+a*b)%P
        codes.append(encode(v))
    return sorted(set(codes))
def eval_p(pdict):
    # pdict code->probability, normalized
    ss=sum(pdict.values());p={c:v/ss for c,v in pdict.items() if v>1e-18};support=list(p);n=6;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);Cfull=0.0;E=0.0
    # precompute coords of support
    for xc in support:
        px=p[xc];xv=decode(xc);dl=[];wl=[]
        for di in range(len(D6list)):
            dt=D6list[di]
            yc=sum(((xv[i]+dt[i])%7)*pow7[i] for i in range(6))
            py=p.get(yc)
            if py is not None:
                dl.append(dt);wl.append(py*float(w6[di]))
        if not dl:continue
        tot=sum(wl);prob=[w/tot for w in wl]
        ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
        def rec(ids,lev):
            if not ids:return
            by={}
            for ii in ids:
                sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+prob[ii]
            ts=sum(by.values())
            if ts<=0:return
            C=sum((v/ts)**2 for v in by.values());ec[lev]+=ts*C;el[lev]+=ts*(-math.log(C));ep[lev]+=ts*phi(C)
            if lev+1<n:
                for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
        rec(list(range(len(dl))),0)
        EC+=px*ec;El+=px*el;Ep+=px*ep;Cfull+=px*sum(p0*p0 for p0 in prob);E+=px*sum(prob[i]*sum(1 for x in dl[i] if x!=0) for i in range(len(dl)))
    target=E*LN
    return {'support_size':len(support),'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
def main():
    crystals={
    'orbit5_R2min':[[0,1,0,1,2,3],[1,2,2,0,5,3]],
    'Kstar':[[0,2,3,1,1,0],[1,5,3,2,0,2]],
    'leadK':[[1,1,2,4,6,4],[5,3,2,1,5,6]],
    'Rphimin_scan':[[0,2,0,6,4,0],[2,2,6,0,2,4]],
    }
    kc={name:kernel_codes(np.array(K)) for name,K in crystals.items()}
    out={'crystals':{},'pairs':[],'triples':[],'tested':0};t0=time.time()
    # validate single
    for name,C in kc.items():
        pd={c:1.0 for c in C};t=time.time();r=eval_p(pd);out['crystals'][name]={'K':crystals[name],'support_codes':len(C),'metrics':r,'seconds':time.time()-t};print(name,'R2',r['R2'],'Rphi',r['R_phi'],'sec',time.time()-t,flush=True)
    pairs=[('orbit5_R2min','Rphimin_scan'),('orbit5_R2min','Kstar'),('orbit5_R2min','leadK'),('Kstar','Rphimin_scan'),('Kstar','leadK'),('Rphimin_scan','leadK')]
    for a,b in pairs:
        for t in [0.1,0.25,0.5,0.75,0.9]:
            pd={}
            for c in kc[a]:pd[c]=pd.get(c,0.0)+(1-t)/len(kc[a])
            for c in kc[b]:pd[c]=pd.get(c,0.0)+t/len(kc[b])
            tt=time.time();r=eval_p(pd);out['tested']+=1;rec={'pair':[a,b],'t':t,'support':r['support_size'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'E':r['E'],'target':r['target'],'C_full':r['C_full'],'seconds':time.time()-tt};out['pairs'].append(rec);print('pair',a,b,t,'R2',r['R2'],'Rphi',r['R_phi'],'sec',round(time.time()-tt,2),flush=True)
    # one triple equal weights
    a,b,c='orbit5_R2min','Kstar','Rphimin_scan';pd={}
    for k in (a,b,c):
        for cc in kc[k]:pd[cc]=pd.get(cc,0.0)+1/(3*len(kc[k]))
    r=eval_p(pd);out['tested']+=1;out['triples'].append({'triple':[a,b,c],'weights':[1/3]*3,'metrics':r});print('triple R2',r['R2'],'Rphi',r['R_phi'],flush=True)
    out['wall']=time.time()-t0;out['note']='mixtures of known n6 crystals uniform K^perp; arbitrary P6 evaluator q(y|x)=p_y W_xy/theta^-6 normalized per row.'
    OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0)
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Phase41/w4: P6 n6 coset-simplex evaluator and single-coset mixture scan."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n6_coset.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16);a6=np.sum(D6!=0,axis=1);w6=(u**a6).astype(float)
pw2=np.array([1,7],dtype=np.int32)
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
class Coset6:
    def __init__(self,K):
        self.K=np.asarray(K,dtype=np.int64)%P
        syn=((D6@self.K.T)%P).astype(np.int32);codes=(syn*pw2[None,:]).sum(axis=1)
        self.gd={}
        for code,idx in zip(codes.tolist(),range(len(D6))):
            self.gd.setdefault(code,[]).append(idx)
        self.gd={c:(D6[np.array(idx)],w6[np.array(idx)]) for c,idx in self.gd.items()}
    def dec(self,c):return (c%7,(c//7)%7)
    def add(self,a,b):
        aa=self.dec(a);bb=self.dec(b);return (aa[0]+bb[0])%7+7*((aa[1]+bb[1])%7)
    def sub(self,a,b):
        aa=self.dec(a);bb=self.dec(b);return (aa[0]-bb[0])%7+7*((aa[1]-bb[1])%7)
    def evaluate(self,q):
        if isinstance(q,dict):Q=dict(q)
        else:Q={i:float(q[i]) for i in range(49) if q[i]>0}
        ss=sum(Q.values());Q={c:v/ss for c,v in Q.items() if v>0};support=list(Q);n=6;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);Cfull=0.0;E=0.0
        for a in support:
            dl=[];wl=[]
            for b in support:
                res=self.gd.get(self.sub(b,a))
                if res is None:continue
                ds,ws=res
                for j in range(len(ds)):
                    dl.append(tuple(int(x) for x in ds[j]));wl.append(Q[b]*float(ws[j]))
            if not dl:continue
            tot=sum(wl);prob=[w/tot for w in wl];qa=Q[a]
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
            EC+=qa*ec;El+=qa*el;Ep+=qa*ep;Cfull+=qa*sum(p*p for p in prob);E+=qa*sum(prob[i]*sum(1 for x in dl[i] if x!=0) for i in range(len(dl)))
        target=E*LN
        return {'support':support,'weights':[Q[i] for i in support],'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
def main():
    crystals={
    'orbit5_R2min':[[0,1,0,1,2,3],[1,2,2,0,5,3]],
    'Kstar':[[0,2,3,1,1,0],[1,5,3,2,0,2]],
    'leadK':[[1,1,2,4,6,4],[5,3,2,1,5,6]],
    'Rphimin_scan':[[0,2,0,6,4,0],[2,2,6,0,2,4]],
    'R2min_scan':[[2,5,5,1,0,4],[4,1,5,5,6,1]],
    'bestR2_alt':[[1,0,5,5,1,4],[1,1,5,6,3,0]],
    }
    out={'u1':u,'crystals':{},'single_coset_scans':{},'random_q':[]}
    for name,K in crystals.items():
        ev=Coset6(K);base=ev.evaluate({0:1.0});out['crystals'][name]={'K':K,'baseline':base};print(name,'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],flush=True)
    # single-coset scans for main crystals
    epslist=[1e-5,1e-4,1e-3,.01,.05,.2,.5]
    for name in ['orbit5_R2min','Rphimin_scan','Kstar']:
        ev=Coset6(crystals[name]);base=out['crystals'][name]['baseline'];bestR2=dict(base,meta='delta0');bestPhi=dict(base,meta='delta0');cnt=0
        for c in range(1,49):
            for eps in epslist:
                r=ev.evaluate({0:1-eps,c:eps});cnt+=1
                if r['R2']<bestR2['R2']:bestR2=dict(r,c=c,eps=eps)
                if r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,c=c,eps=eps)
        out['single_coset_scans'][name]={'tested':cnt,'base':base,'best_R2':bestR2,'best_R_phi':bestPhi};print('scan',name,'cnt',cnt,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
    # random sparse q for orbit5/Rphimin
    rng=np.random.default_rng(414141)
    for name in ['orbit5_R2min','Rphimin_scan']:
        ev=Coset6(crystals[name]);base=out['crystals'][name]['baseline'];bestR2=base;bestPhi=base;cnt=0
        for s in (2,3,4,6,8,12,20):
            for t in range(8):
                supp=list(rng.choice(49,size=s,replace=False));w=rng.dirichlet(np.ones(s));q={int(c):float(wi) for c,wi in zip(supp,w)};r=ev.evaluate(q);cnt+=1;r['m']=s
                if r['R2']<bestR2['R2']:bestR2=r
                if r['R_phi']<bestPhi['R_phi']:bestPhi=r
        out['random_q'].append({'name':name,'tested':cnt,'base':base,'best_R2':bestR2,'best_R_phi':bestPhi});print('randq',name,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
    OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
if __name__=='__main__':main()

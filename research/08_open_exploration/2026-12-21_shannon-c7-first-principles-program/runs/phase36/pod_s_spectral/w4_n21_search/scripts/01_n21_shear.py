#!/usr/bin/env python3
"""Phase36/w4: n21 7D hitting K = shear of K18 + line; MITM syndrome evaluator."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
pw=np.array([7**i for i in range(6)],dtype=np.int32)
u3=u**3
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

class Base:
    def __init__(self,K):
        self.K=np.asarray(K,dtype=np.int64)%P
        self.KL=self.K[:,:9];self.KR=self.K[:,9:]
        SL=(D9@self.KL.T)%P;SR=(D9@self.KR.T)%P
        self.codesL=(SL.astype(np.int32)*pw[None,:]).sum(axis=1)
        self.codesR=(SR.astype(np.int32)*pw[None,:]).sum(axis=1)
        self.dict={}
        for idx,code in enumerate(self.codesL.tolist()):self.dict.setdefault(code,[]).append(idx)
    def pairs_for_target(self,t):
        # t shape (6,) need SL+SR=t mod7 => SL = t-SR
        # loop over right codes; needed left code encode(t - SR)
        # compute needed codes vectorized
        # t is vector; codes of t - SR: since code encoding linear base7 with digits mod7, difference isn't simple code subtraction; loop by unique right code groups
        # build right code groups once lazily
        if not hasattr(self,'rg'):
            self.rg={}
            for j,code in enumerate(self.codesR.tolist()):self.rg.setdefault(code,[]).append(j)
        li=[];ri=[]
        t=np.asarray(t,dtype=np.int64)%P
        for rcode,js in self.rg.items():
            # decode rcode digits
            rr=rcode; sr=[0]*6
            for k in range(6):sr[k]=rr%7;rr//=7
            needed=tuple((int(t[k])-sr[k])%7 for k in range(6))
            ncode=sum(needed[k]*7**k for k in range(6))
            arr=self.dict.get(ncode)
            if arr:
                for j in js:
                    # all arr with j; build later
                    li.extend(arr);ri.extend([j]*len(arr))
        return li,ri

def getD21(base,s):
    s=np.asarray(s,dtype=np.int64)%7
    all_ds=[];all_w=[]
    targets=[(np.zeros(6,dtype=np.int64),(0,0,0),1.0),((-s)%7,(1,1,6),u3),(s,(6,6,1),u3)]
    for t,d3base,wfac in targets:
        li,ri=base.pairs_for_target(t)
        if not li:continue
        ds18=np.concatenate([D9[np.array(li,dtype=np.int64)],D9[np.array(ri,dtype=np.int64)]],axis=1)
        w=w9[np.array(li,dtype=np.int64)]*w9[np.array(ri,dtype=np.int64)]*wfac
        d3=np.tile(np.array(d3base,dtype=np.int16),(len(ds18),1))
        all_ds.append(np.concatenate([ds18,d3],axis=1));all_w.append(w)
    if not all_ds:return None
    return np.concatenate(all_ds,axis=0),np.concatenate(all_w)

def analyze21(base,s):
    res=getD21(base,s)
    if res is None:return None
    ds,wt=res;Z=float(wt.sum());prob=wt/Z;aa=np.sum(ds!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob))
    n=21;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    dl=[tuple(int(x) for x in row) for row in ds];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        tot=sum(by.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in by.values());EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(ds))),0)
    return {'s':s.tolist(),'D_size':len(ds),'Z':Z,'C_full':Cfull,'E':E,'target':target,'R_full':-math.log(Cfull)-target,
            'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target)}

def makeK21(K18,s):
    # rows (K18 row | phi_i), phi_i=(s_i,0,0) gives phi_i.v=s_i; row last (0_18|1,2,3)
    K=np.zeros((7,21),dtype=np.int64);K[:6,:18]=K18;K[:6,18]=np.asarray(s,dtype=np.int64)%7;K[6,18:]=[1,2,3];return K
if __name__=='__main__':
    K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
    K18=np.zeros((6,18),dtype=np.int64);K18[:3,:9]=K9;K18[3:,9:]=K9
    t=time.time();base=Base(K18);print('base build',time.time()-t)
    t=time.time();r=analyze21(base,np.zeros(6,dtype=np.int64));print('s=0 time',time.time()-t,'D',r['D_size'],'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'Rfull',r['R_full'],'E',r['E'])
    t=time.time();r2=analyze21(base,np.array([1,2,3,4,5,6]));print('srand time',time.time()-t,'D',r2['D_size'],'R2',r2['R2'],'Rphi',r2['R_phi'])

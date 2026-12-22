#!/usr/bin/env python3
"""Phase37/w4: coset-simplex P9 evaluator over K^perp cosets for fixed hitting K."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
pw=np.array([7**i for i in range(3)],dtype=np.int32)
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

class CosetEval:
    def __init__(self,K):
        self.K=np.asarray(K,dtype=np.int64)%P
        # syndrome code for every D9 vector
        syn=((D9@self.K.T)%P).astype(np.int32)
        codes=(syn*pw[None,:]).sum(axis=1)
        self.groups={}
        for code,idx in zip(codes.tolist(),range(len(D9))):
            self.groups.setdefault(code,[]).append(idx)
        self.group_idx={c:np.array(v,dtype=np.int64) for c,v in self.groups.items()}
        # precompute d tuples and weights per syndrome code
        self.gd={c:(D9[idx],w9[idx]) for c,idx in self.group_idx.items()}
        # coset label code digits
        self.codes=[sum(((a%7)*7**i) for i,a in enumerate(x)) for x in itertools.product(range(3),repeat=3)]
    def decode(self,code):
        return (code%7,(code//7)%7,(code//49)%7)
    def add_cosets(self,a,b):
        aa=self.decode(a);bb=self.decode(b);return ((aa[0]+bb[0])%7)+7*((aa[1]+bb[1])%7)+49*((aa[2]+bb[2])%7)
    def sub_cosets(self,a,b):
        aa=self.decode(a);bb=self.decode(b);return ((aa[0]-bb[0])%7)+7*((aa[1]-bb[1])%7)+49*((aa[2]-bb[2])%7)
    def evaluate(self,q,support=None,tol=1e-15):
        # q dict/array length343; support list of nonzero cosets; if None derive
        if isinstance(q,dict):
            if support is None:support=list(q.keys())
            Q=q
        else:
            if support is None:support=[i for i in range(len(q)) if q[i]>tol]
            Q={i:float(q[i]) for i in support}
        support=list(support)
        s=sum(Q.values());Q={i:v/s for i,v in Q.items() if v>tol};support=list(Q)
        n=9;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n);Cfull=0.0;E=0.0
        for a in support:
            # assemble d list for row a
            dl=[];wl=[]
            for b in support:
                delta=self.sub_cosets(b,a) # Kd = b-a? p_y coset b, p_x coset a; d=y-x, Kd=b-a
                ds,ws=self.gd.get(delta,(np.zeros((0,9),dtype=np.int16),np.zeros(0)))
                for j in range(len(ds)):
                    dl.append(tuple(int(x) for x in ds[j]));wl.append(float(Q[b])*float(ws[j]))
            if not dl:continue
            tot=sum(wl);prob=[w/tot for w in wl]
            qa=Q[a]
            # row metrics
            ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
            def rec(ids,lev):
                if not ids:return
                by={}
                for ii in ids:
                    sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+prob[ii]
                tots=sum(by.values())
                if tots<=0:return
                C=sum((v/tots)**2 for v in by.values());ec[lev]+=tots*C;el[lev]+=tots*(-math.log(C));ep[lev]+=tots*phi(C)
                if lev+1<n:
                    for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
            rec(list(range(len(dl))),0)
            EC+=qa*ec;Elog+=qa*el;Ephi+=qa*ep
            # row C and E row
            Cx=sum(p*p for p in prob);Cfull+=qa*Cx
            E+=qa*sum(prob[i]*sum(1 for x in dl[i] if x!=0) for i in range(len(dl)))
        target=E*LN
        return {'support':support,'weights':[Q[i] for i in support],'R2':float(np.sum(Elog)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ephi)-target),
                'R_full':-math.log(Cfull)-target,'target':target,'E':E,'C_full':Cfull,'EC':EC.tolist(),'gap_sum':float(np.sum(Elog+np.log(EC)))}

if __name__=='__main__':
    K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
    ev=CosetEval(K9);t=time.time();r=ev.evaluate({0:1.0});print('baseline',time.time()-t,{k:r[k] for k in ('R2','R_J','R_phi','R_full','E','target','C_full')})
    # test q with two cosets random
    g=list(range(343));rng=np.random.default_rng(1);q={0:.7,5:.3};t=time.time();rr=ev.evaluate(q);print('2coset',time.time()-t,'s',rr['support'],'R2',rr['R2'],'Rphi',rr['R_phi'])

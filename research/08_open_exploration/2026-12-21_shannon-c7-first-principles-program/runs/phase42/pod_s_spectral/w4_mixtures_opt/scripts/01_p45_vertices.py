#!/usr/bin/env python3
"""Phase42/w4: P4/P5 random-objective HiGHS vertices and arbitrary-P evaluation."""
import itertools,json,math,pathlib,time
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_p45_vertices.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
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
Dcache={}
def Dbox(n):
    if n not in Dcache:
        D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int16);wt=np.array([u**int(np.sum(d!=0)) for d in D]);Dcache[n]=(D,[tuple(int(x) for x in r) for r in D],wt)
    return Dcache[n]
pow7=[7**i for i in range(8)]
def decode_ms(code,n):
    out=[0]*n
    for i in range(n-1,-1,-1):out[i]=code%7;code//=7
    return out
def encode_ms(coords,n):
    s=0
    for i,x in enumerate(coords):s=s*7+int(x)
    return s
def eval_p(p,n):
    # p dict code->prob or dense array
    if isinstance(p,dict):pd={int(k):float(v) for k,v in p.items() if v>1e-15}
    else:pd={int(i):float(v) for i,v in enumerate(p) if v>1e-15}
    ss=sum(pd.values());pd={c:v/ss for c,v in pd.items()};support=list(pd);D,Dlist,wt=Dbox(n)
    EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);Cfull=0.0;E=0.0
    for xc in support:
        px=pd[xc];xv=decode_ms(xc,n);dl=[];wl=[]
        for di in range(len(Dlist)):
            dt=Dlist[di]
            yv=[(xv[i]+dt[i])%P for i in range(n)]
            yc=0
            for i in range(n):yc=yc*7+yv[i]
            py=pd.get(yc)
            if py is not None:dl.append(dt);wl.append(py*float(wt[di]))
        if not dl:continue
        tot=sum(wl);prob=[w/tot for w in wl];ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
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
        EC+=px*ec;El+=px*el;Ep+=px*ep;Cfull+=px*sum(p0*p0 for p0 in prob);E+=px*sum(prob[i]*sum(1 for z in dl[i] if z!=0) for i in range(len(dl)))
    target=E*LN
    return {'support_size':len(support),'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
def buildA(n):
    W=np.zeros((7,7))
    for i in range(7):W[i,i]=1;W[i,(i+1)%7]=u;W[i,(i-1)%7]=u
    R=W[:5,:];A=csr_matrix(R)
    for _ in range(n-1):A=kron(A,csr_matrix(R),format='csr')
    return A
def main():
    t0=time.time();out={'u1':u,'theta':TH,'n':{},'mixtures':[]};rng=np.random.default_rng(424242)
    for n in (4,5):
        A=buildA(n);b=np.full(A.shape[0],TH**(-n));N=7**n
        # line H crystal
        line=[1,2,3]+[0]*(n-3);Hcodes=[];p={}
        for x in itertools.product(range(7),repeat=n):
            if sum(line[i]*x[i] for i in range(n))%7==0:
                c=encode_ms(x,n);p[c]=1.0/ (7**(n-1))
        Ap=A@np.array([p.get(i,0.0) for i in range(N)]);res=float(np.max(np.abs(Ap-b)));hv=eval_p(p,n)
        print('n',n,'A',A.shape,'nnz',A.nnz,'line H support',len(p),'res',res,'R2',hv['R2'],'Rphi',hv['R_phi'],'time',round(time.time()-t0,2),flush=True)
        rec={'A_shape':list(A.shape),'A_nnz':int(A.nnz),'line_H':{'residual':res,'metrics':hv},'vertices':[]}
        nverts=8 if n==4 else 3
        b_arr=b
        for it in range(nverts):
            # half Gaussian dense, half sparse random support objective
            if it%2==0:c=rng.normal(size=N)
            else:
                c=np.zeros(N);idx=rng.choice(N,size=min(N,20 if n==4 else 50),replace=False);c[idx]=rng.normal(size=len(idx))
            t1=time.time();reslp=linprog(c,A_eq=A,b_eq=b_arr,bounds=(0,None),method='highs');dt=time.time()-t1
            if reslp.x is None:
                print('n',n,'vertex',it,'FAIL',reslp.message,'time',dt,flush=True);rec['vertices'].append({'status':int(reslp.status),'message':reslp.message,'time':dt});continue
            supp=np.where(reslp.x>1e-9)[0];pd={int(i):float(reslp.x[i]) for i in supp};resid=float(np.max(np.abs(A@reslp.x-b)));metrics=eval_p(pd,n)
            vrec={'it':it,'status':int(reslp.status),'time':dt,'support':int(len(supp)),'residual':resid,'fun':float(reslp.fun),'metrics':metrics,'p_nonzero':[[int(i),float(reslp.x[i])] for i in supp]}
            rec['vertices'].append(vrec);print('n',n,'v',it,'status',reslp.status,'time',round(dt,2),'supp',len(supp),'resid',resid,'R2',metrics['R2'],'Rphi',metrics['R_phi'],flush=True)
        # mixture of line H and best vertex? choose first vertex and random weight; evaluate if support manageable
        v0=next((v for v in rec['vertices'] if 'p_nonzero' in v),None)
        if v0:
            pv={i:p0 for i,p0 in v0['p_nonzero']};pdict={}
            for c,val in p.items():pdict[c]=pdict.get(c,0.0)+0.5*val
            for c,val in pv.items():pdict[c]=pdict.get(c,0.0)+0.5*val
            t1=time.time();mm=eval_p(pdict,n);rec['mix_line_v0']={'t':0.5,'support':len(pdict),'metrics':mm,'seconds':time.time()-t1};print('n',n,'mix line+v0 R2',mm['R2'],'Rphi',mm['R_phi'],'sec',round(time.time()-t1,2),flush=True)
        out['n'][str(n)]=rec
    out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0)
if __name__=='__main__':main()

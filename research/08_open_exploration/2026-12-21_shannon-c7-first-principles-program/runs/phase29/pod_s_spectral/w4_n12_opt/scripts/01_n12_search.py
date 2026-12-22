#!/usr/bin/env python3
"""Phase 29 / w4: n=12 4D hitting planes K; D-trie evaluator; search shears/perms for low R2/Rphi."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n12_search.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
kco4=np.array([k for k in itertools.product(range(P),repeat=4) if k!=(0,0,0,0)],dtype=np.int16)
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
wtab=(u**np.arange(13)).astype(float)

def A_trie(K):
    # K shape 4 x12 mod7; return A list tuples d in {0,1,6}^12 with Kd=0
    cols=[tuple(int(x) for x in (K[:,i]%P)) for i in range(12)]
    # suffix reachable sets S[i] for columns i..11 sums with coeff in {0,1,6}
    S=[None]*13;S[12]={(0,0,0,0)}
    for i in range(11,-1,-1):
        v=cols[i];prev=S[i+1];cur=set(prev)
        for s in prev:
            cur.add(tuple((s[j]+v[j])%P for j in range(4)))
            cur.add(tuple((s[j]-v[j])%P for j in range(4)))
        S[i]=cur
    A=[]
    # DFS choose d_i
    def rec(i,res,ds):
        if i==12:
            if res==(0,0,0,0):A.append(tuple(ds))
            return
        v=cols[i]
        # options 0,+1,-1
        for coeff in (0,1,6):
            nr=tuple((res[j]+coeff*v[j])%P for j in range(4))
            # need -nr reachable by suffix i+1
            target=tuple((-nr[j])%P for j in range(4))
            if target in S[i+1]:
                ds.append(coeff);rec(i+1,nr,ds);ds.pop()
    rec(0,(0,0,0,0),[])
    return A

def analyze(K,do_hit=True):
    K=np.asarray(K,dtype=np.int64)%P
    if do_hit:
        kk=(kco4@K)%P
        if not np.all(np.any((kk==3)|(kk==4),axis=1)):return None
    A=A_trie(K)
    if not A:return None
    ds=np.array(A,dtype=np.int16);ac=np.sum(ds!=0,axis=1);wt=wtab[ac];Z=float(wt.sum());prob=wt/Z
    C=float(np.sum(prob*prob));E=float(np.sum(prob*ac));target=E*LN
    n=12;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    def rec(ids,level):
        if not ids:return
        bysym={}
        for ii in ids:
            sym=int(ds[ii,level]);bysym[sym]=bysym.get(sym,0.0)+float(prob[ii])
        tot=sum(bysym.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in bysym.values());EC[level]+=tot*Cc;Elog[level]+=tot*(-math.log(Cc));Ephi[level]+=tot*phi(Cc)
        if level+1<n:
            for sym in bysym:rec([ii for ii in ids if int(ds[ii,level])==sym],level+1)
    rec(list(range(len(A))),0)
    return {'K':K.tolist(),'A_size':len(A),'Z':Z,'C_full':C,'E':E,'target':target,'R_full':-math.log(C)-target,
            'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist()}

def main():
    t0=time.time();out={'u1':u,'theta':TH,'validations':{}}
    # validate n9 best R2 known
    K9R2=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
    # n9 uses different dim; quick dense validation via phase27 logic omitted? use direct D9 here for n9
    def analyze_n9(K):
        K=np.asarray(K);D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);ac9=np.sum(D9!=0,axis=1);wt=(u**ac9)[np.all((D9@K.T)%7==0,axis=1)];Z=wt.sum();p=wt/Z;C=float(np.sum(p*p));E=float(np.sum(p*ac9[np.all((D9@K.T)%7==0,axis=1)]));target=E*LN
        idx=np.where(np.all((D9@K.T)%7==0,axis=1))[0];ds=D9[idx];n=9;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
        def rec(ids,lev):
            if not ids:return
            by={}
            for ii in ids:
                sy=int(ds[ii,lev]);by[sy]=by.get(sy,0.0)+float(p[ii])
            tot=sum(by.values());Cc=sum((v/tot)**2 for v in by.values());EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc)
            if lev<n-1:
                for sy in by:rec([ii for ii in ids if int(ds[ii,lev])==sy],lev+1)
        rec(list(range(len(idx))),0);return {'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target)}
    v9=analyze_n9(K9R2);out['validations']['n9_best_R2']=v9
    K9Phi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]])
    v9p=analyze_n9(K9Phi);out['validations']['n9_best_Rphi']=v9p
    print('validations',out['validations'],flush=True)
    # baseline n12 direct sums
    h3=[0,0,0,0,0,0,0,0,0,1,2,3]
    bases={}
    Kb=np.zeros((4,12),dtype=np.int64);Kb[:3,:9]=K9R2;Kb[3,9:]=[1,2,3];bases['n9bestR2_plus_line']=Kb
    Kb2=np.zeros((4,12),dtype=np.int64);Kb2[:3,:9]=K9Phi;Kb2[3,9:]=[1,2,3];bases['n9bestRphi_plus_line']=Kb2
    # K6lead+ K6lead direct sum dim4
    K6a=([1,1,2,4,6,4],[5,3,2,1,5,6]);K6b=([1,1,2,4,6,4],[5,3,2,1,5,6])
    Kb3=np.zeros((4,12),dtype=np.int64);Kb3[0,:6]=K6a[0];Kb3[1,:6]=K6a[1];Kb3[2,6:]=K6b[0];Kb3[3,6:]=K6b[1];bases['K6lead_plus_K6lead']=Kb3
    out['baselines']={}
    for name,K in bases.items():
        r=analyze(K);out['baselines'][name]=r;print(name,{k:r[k] for k in ('A_size','R2','R_phi','R_J','R_full')},flush=True)
    # rank-1 shear of n9 best: K12 rows [K9 rows | 0], [u | h3], u random in F7^9
    rng=np.random.default_rng(20261229);bestR2=None;bestPhi=None;neg=[];tested=0;records=[]
    def add(r,meta):
        nonlocal bestR2,bestPhi,tested
        if r is None:return
        tested+=1;r.update(meta)
        if bestR2 is None or r['R2']<bestR2['R2']:bestR2=r.copy()
        if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
        if r['R2']<=0 or r['R_phi']<=0:neg.append(r.copy())
        records.append(r)
    for bname,K9 in [('n9R2',K9R2),('n9Phi',K9Phi)]:
        base=np.zeros((4,12),dtype=np.int64);base[:3,:9]=K9
        for t in range(1200):
            uvec=rng.integers(0,7,size=9)
            K=base.copy();K[3,:9]=uvec;K[3,9:]=[1,2,3]
            add(analyze(K),{'family':'rank1_shear_'+bname,'u':uvec.tolist(),'baseK9':K9.tolist()})
    print('after rank1 cache',tested,time.time()-t0,flush=True)
    # K6 lead + random K6' shear: K rows [v1,phi1],[v2,phi2],[0,w1],[0,w2]
    for t in range(800):
        # choose random hitting K6' by random pair attempt (cheap)
        K6p=None
        for _ in range(200):
            B=rng.integers(0,7,size=(2,6));kk=np.array([k for k in itertools.product(range(7),repeat=2) if k!=(0,0)]);vals=(kk@B)%7
            if np.all(np.any((vals==3)|(vals==4),axis=1)):K6p=B;break
        if K6p is None:continue
        K=np.zeros((4,12),dtype=np.int64);K[0,:6]=K6a[0];K[1,:6]=K6a[1];K[2,6:]=K6p[0];K[3,6:]=K6p[1]
        # random shear mixing first6 to last6: rows (v1,phi1),(v2,phi2)
        K[0,6:]=(K[0,6:]+rng.integers(0,7,size=6))%7;K[1,6:]=(K[1,6:]+rng.integers(0,7,size=6))%7
        add(analyze(K),{'family':'K6lead_plus_randK6_shear'})
    print('after K6 family',tested,time.time()-t0,flush=True)
    # coordinate permutations of best candidates
    for target in ('R2','R_phi'):
        cur=bestR2 if target=='R2' else bestPhi
        best=cur.copy();Kbase=np.array(cur['K'])
        for t in range(1200):
            perm=rng.permutation(12);K=Kbase[:,perm]
            r=analyze(K)
            if r is None:continue
            tested+=1
            if r[target]<best[target]:best=r.copy();best['perm']=perm.tolist();best['family']='permutation'
        if target=='R2':bestR2=best
        else:bestPhi=best
        print('after perm',target,best[target],time.time()-t0,flush=True)
    out.update({'tested':tested,'wall':time.time()-t0,'best_R2':bestR2,'best_R_phi':bestPhi,'negative_count':len(neg),'negative_examples':neg[:10],
                'top_R2':sorted(records,key=lambda r:r['R2'])[:10],'top_Rphi':sorted(records,key=lambda r:r['R_phi'])[:10],
                'note':'n12 evaluator D-trie; rank1 shears of n9 best bases; K6lead+random K6 shears; coordinate permutations.'})
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print('bestR2',{k:bestR2[k] for k in ('R2','R_phi','R_J','R_full','A_size')},'family',bestR2.get('family'))
    print('bestPhi',{k:bestPhi[k] for k in ('R2','R_phi','R_J','R_full','A_size')},'family',bestPhi.get('family'))
    print('tested',tested,'neg',len(neg),'wrote',OUT)
if __name__=='__main__':main()

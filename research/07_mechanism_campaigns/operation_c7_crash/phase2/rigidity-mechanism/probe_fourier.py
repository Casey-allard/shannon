#!/usr/bin/env python3
"""Equality-case rigidity: Fourier statistics of exact optima."""
import numpy as np, json

TH = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
C = 1/(2*np.cos(np.pi/7))
LAM = np.array([1+2*C*np.cos(2*np.pi*k/7) for k in range(7)])
BASE = '/home/callard/shannon/'

def load_d2():
    lines=open(BASE+'research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
    sets=[tuple(map(int,l.split())) for l in lines if l.strip()]
    return [[(i//7, i%7) for i in s] for s in sets]

def load_json(p): return [tuple(w) for w in json.load(open(p))['words']]
def load_txt(p): return [tuple(map(int,l.split())) for l in open(p) if l.strip()]

def grid(d):
    idx = np.indices((7,)*d)
    ab = np.minimum(idx, 7-idx)              # shape (d,7,...,7)
    has3 = (ab==3).any(0)
    nz = (ab>0).sum(0)
    inW = (nz>=2) & has3
    inZ = has3.copy(); inZ[(0,)*d] = True
    zero = np.zeros((7,)*d, bool); zero[(0,)*d]=True
    return ab, has3, nz, inW, inZ, zero

def stats(words, d):
    M=len(words)
    arr=np.zeros((7,)*d)
    for w in words: arr[tuple(w)] += 1
    F=np.fft.fftn(arr)/M
    A=(F.real**2+F.imag**2)
    ab,has3,nz,inW,inZ,zero = grid(d)
    off = (~inW) & (~zero)
    bout = (~inZ)
    D=float(A[off].sum()); eps=float(A[bout].sum())
    flat=np.abs(F).ravel(); flat[0]=0
    bias=float(flat.max())
    kk=np.unravel_index(int(flat.argmax()),(7,)*d)
    tp=tuple(sorted(ab[(slice(None),)+tuple(kk)].tolist(), reverse=True))
    bj=[]
    for j in range(d):
        m=np.zeros(7)
        for w in words: m[w[j]]+=1
        m/=M
        f=np.abs(np.fft.fft(m)); bj.append(float(f[1:4].max()))
    bj=np.array(bj)
    Lg=np.ones((7,)*d)
    for j in range(d):
        sh=[1]*d; sh[j]=7
        Lg=Lg*LAM.reshape(sh)
    delta=1.0-M/TH**d
    Q=float((Lg[~inZ]*A[~inZ]).sum())
    return dict(d=d,M=M,delta=float(delta),bias=bias,top=tp,topk=[int(x) for x in kk],
                D=float(D),eps=eps,Dplus=float(D+eps),
                bj2=float((bj**2).sum()),bjmax=float(bj.max()),
                Q=Q, Qerr=float(abs(Q-delta)),
                massW=float(A[inW].sum()),
                nz_top=int(nz[kk]), inW_top=bool(inW[kk]), inZ_top=bool(inZ[kk]))

def main():
    out={'d2':[], 'witnesses':{}}
    S=load_d2(); assert len(S)==980
    for w in S: out['d2'].append(stats(w,2))
    print('d2 done', flush=True)
    w3=load_json(BASE+'external/c7_proof_bundle/certificates/witness_k3_33.json')
    w4=load_json(BASE+'external/c7_proof_bundle/certificates/witness_k4_108.json')
    w5=load_json(BASE+'external/c7_proof_bundle/certificates/witness_k5_367.json')
    w6=load_txt(BASE+'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt')
    w6b=load_txt(BASE+'research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt')
    w7=load_txt(BASE+'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt')
    w7b=load_txt(BASE+'research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt')
    w7c=load_json(BASE+'external/c7_proof_bundle/certificates/witness_k7_3686.json')
    for name,d,w in [('d3',3,w3),('d4',4,w4),('d5',5,w5),('d6_seed',6,w6),('d6_wa',6,w6b),('d7_seed',7,w7),('d7_wa',7,w7b),('d7_wit',7,w7c)]:
        s=stats(w,d); out['witnesses'][name]=s
        print(name, {k:(round(s[k],5) if isinstance(s[k],float) else s[k]) for k in ['M','delta','bias','top','D','eps','bj2','bjmax','Qerr','inW_top','nz_top']}, flush=True)
    D=np.array([s['D'] for s in out['d2']]); e=np.array([s['eps'] for s in out['d2']])
    b=np.array([s['bias'] for s in out['d2']]); bj=np.array([s['bj2'] for s in out['d2']])
    tops={}
    for s in out['d2']: tops[str(s['top'])]=tops.get(str(s['top']),0)+1
    print('d2 bias set', sorted(set(np.round(b,4))))
    print('d2 top patterns', tops)
    print('d2 D min/avg/max', D.min(), D.mean(), D.max())
    print('d2 eps min/avg/max', e.min(), e.mean(), e.max())
    print('d2 bj2 min/avg/max', bj.min(), bj.mean(), bj.max())
    print('d2 corr D eps', np.corrcoef(D,e)[0,1])
    print('d2 med D/eps', np.median(D/np.maximum(e,1e-30)))
    out['d2_summary']=dict(bias_sorted=[float(x) for x in sorted(set(np.round(b,5)))], tops=tops,
                           Dmin=float(D.min()), Davg=float(D.mean()), Dmax=float(D.max()),
                           epsmin=float(e.min()), epsavg=float(e.mean()), epsmax=float(e.max()),
                           bj2min=float(bj.min()), bj2avg=float(bj.mean()), bj2max=float(bj.max()),
                           corr=float(np.corrcoef(D,e)[0,1]))
    json.dump(out, open(BASE+'research/07_mechanism_campaigns/operation_c7_crash/phase2/rigidity-mechanism/probe_fourier.json','w'), default=str)
    print('saved')

if __name__=='__main__': main()

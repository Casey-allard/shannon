import numpy as np, math, json
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def moments_of_H(p,s,n):
    # c_h = sum_{h(x,y)=h} p_x p_y via evaluation-interpolation? do direct contraction with A/W.
    # use polynomial T(t)=p^T (I+tA)^{otimes n} p at n+1 points
    ts=np.arange(n+1,dtype=float)
    vals=[]
    for t in ts:
        W=np.eye(7)+t*A
        q=p.reshape((7,)*n); out=q.copy()
        for ax in range(n):
            out=np.tensordot(W,out,axes=([1],[ax])); out=np.moveaxis(out,0,ax)
        vals.append(float(np.sum(q*out)))
    cs=np.polyfit(ts,vals,n)[::-1]  # ascending
    # distribution under q_s: w_h = c_h s^h / sum
    w=np.array([cs[h]*s**h for h in range(n+1)]); w/=w.sum()
    H=np.arange(n+1)
    EH=(w*H).sum(); EH2=(w*H*H).sum(); var=EH2-EH*EH
    return EH,var,float(w@(H*(H-1))),w

out={}
for n in [1,2,3,4]:
    for s in [u1,0.56,0.58,0.60,0.62]:
        p=z['p%d_%.6f'%(n,s)]; v=z['v%d_%.6f'%(n,s)]
        EH,var,EHH,w=moments_of_H(p,s,n)
        print(f'n={n} s={s:.6f} EH={EH:.6f} var={var:.6f} var-EH={var-EH:+.6f} lam={float(v[3]):.6f} nlam={n*float(v[3]):.6f} ratio={var/EH:.4f}')
        out[f'{n}_{s}']=dict(EH=EH,var=var,diff=var-EH,w=[float(x) for x in w])
json.dump(out,open('subpoisson_probe.json','w'),indent=1)


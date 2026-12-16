import numpy as np
np.set_printoptions(precision=8, suppress=True)

def class_kernel(q, w):
    # w = (w0,w1,w2,w3) weights by cyclic distance (symmetric circulant)
    W=np.zeros((q,q))
    for x in range(q):
        for d in range(q):
            dd=min(d,q-d)
            if dd<len(w): W[x,(x+d)%q]=w[dd]
    return W

def class_weights(W, q):
    out=[]
    for d in range(q//2+1):
        out.append(np.mean([W[x,(x+d)%q] for x in range(q)]))
    return np.array(out)

def T_square(w, q):
    # decimate one coordinate by summing: W -> W^2, normalized so diag = 1
    W=class_kernel(q,w); W2=W@W
    return class_weights(W2,q)/class_weights(W2,q)[0]

def flow(w0, q, iters=30):
    w=np.array(w0,dtype=float); hist=[w.copy()]
    for _ in range(iters):
        w=T_square(w,q); hist.append(w.copy())
    return np.array(hist)

if __name__=='__main__':
    u1=1/(2*np.cos(np.pi/7))
    print('C7: flow of W -> W^2 normalized (diag=1)')
    for s in [u1,0.6,0.7,0.8,0.9,1.0]:
        w0=np.array([1.0,s,0,0])
        h=flow(w0,7,iters=12)
        print(f'--- s={s:.6f} ---')
        for t in [0,1,2,3,6,12]: print(' t',t,np.round(h[t],8))
        # last few: fixed point?
    print()
    print('C5 flow')
    for s in [0.5,0.61803398875,1.0]:
        w0=np.array([1.0,s,0])
        h=flow(w0,5,iters=12)
        print(f's={s:.6f}'); print(' t1',np.round(h[1],6),' t2',np.round(h[2],6),' t12',np.round(h[12],6))
    print()
    print('eigenvalue directions at s=u1: linearize T_square')
    # numeric Jacobian of T at w=(1,s,0,0) and at iterates
    for s in [u1,1.0]:
        w=np.array([1.0,s,0,0]); eps=1e-6
        J=np.zeros((4,4))
        for j in range(4):
            wp=w.copy(); wp[j]+=eps
            J[:,j]=(T_square(wp,7)-T_square(w,7))/eps
        ev=np.linalg.eigvals(J)
        print('s',s,'w',w,'T(w)',T_square(w,7),'eigs',np.round(ev,6))
    # derivative of flow at fixed point: find fixed point by iteration from various w
    print()
    print('look for nontrivial fixed points of T_square on C7 (Newton from random)')
    rng=np.random.default_rng(0)
    from scipy.optimize import root
    def F(x): return T_square(np.concatenate(([1.0],x)),7)[1:]-x
    for _ in range(20):
        x0=rng.random(3); sol=root(F,x0,method='hybr')
        if sol.success and np.all(sol.x>=-1e-9):
            w=np.concatenate(([1.0],sol.x)); print('fixed',np.round(w,6)); break
    else: print('no nontrivial fixed found from random starts')

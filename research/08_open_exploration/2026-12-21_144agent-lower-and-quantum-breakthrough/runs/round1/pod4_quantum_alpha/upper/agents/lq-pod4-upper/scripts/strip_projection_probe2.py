#!/usr/bin/env python3
"""Check explicit feasible projection families and gradients for sum ranks == 3d vs >3d."""
import numpy as np, json
rng = np.random.default_rng(7)

def project_orth(A):
    Q,_ = np.linalg.qr(A); return Q

def penalty(Xs):
    return sum(float(np.sum((Xs[b].T @ Xs[(b+1)%7])**2)) for b in range(7))

def optimize(ranks, d, iters=15000, restarts=4):
    best=(1e9,None)
    for tr in range(restarts):
        Xs=[project_orth(rng.normal(size=(d,r))) if r>0 else np.zeros((d,0)) for r in ranks]
        step=0.3
        prev=penalty(Xs)
        for it in range(iters):
            grads=[]
            for b in range(7):
                Xp= Xs[(b-1)%7]; Xn=Xs[(b+1)%7]; X=Xs[b]
                G = Xn@(Xn.T@X) + Xp@(Xp.T@X)
                G = G - X@(X.T@G)
                grads.append(G)
            ok=False
            for _ in range(20):
                new=[project_orth(Xs[b]-step*grads[b]) if ranks[b]>0 else Xs[b] for b in range(7)]
                p=penalty(new)
                if p < prev - 1e-18:
                    Xs,prev=new,p; ok=True; break
                step*=0.5
            if not ok:
                step*=0.5
                if step<1e-15: break
            if prev<1e-28: break
        if prev<best[0]: best=(prev,[X.copy() for X in Xs])
    return best

# explicit feasible d=4, ranks [1,2,2,2,1,2,2], sum=12
e=np.eye(4)
subs=[e[:,[3]], e[:,[0,1]], e[:,[2,3]], e[:,[0,1]], e[:,[2]], e[:,[3,0]], e[:,[1,2]]]
print("explicit penalty:", penalty(subs), "ranks", [x.shape[1] for x in subs], "sum", sum(x.shape[1] for x in subs))

tests = [
 ([1,2,2,2,1,2,2],4), ([1,2,2,2,2,2,2],4), ([2,2,2,2,2,2,1],4),
 ([2,3,2,3,2,2,2],5), ([2,3,2,2,3,2,2],5), ([1,2,2,2,2,2,2],4),
 ([1,3,2,2,3,2,2],5),
 ([3,3,2,3,3,2,3],6), ([2,2,2,2,2,2,2],4),
 ([2,2,2,2,2,0,2],4),  # sum 12 ==3d
 ([1,2,2,2,1,2,2],4),
]
out=[]
for ranks,d in tests:
    pen,Xs=optimize(ranks,d)
    rec={"d":d,"ranks":ranks,"sum":sum(ranks),"3d":3*d,"penalty":pen}
    out.append(rec); print(rec, flush=True)
with open("outputs/strip_projection_probe2.json","w") as f: json.dump({"explicit_penalty":penalty(subs),"tests":out},f)
